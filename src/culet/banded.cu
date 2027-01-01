// SPDX-License-Identifier: GPL-3.0-or-later
// CULET local affine SW. CPU groups define the virtual band, masked
// segments and precision. Jobs can change execution order, not geometry.
#include "device.h"
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <mutex>
#include <thread>
#include <vector>

namespace culet::gpu {
namespace {

struct Task {
    Band b;
    int query, m, cap, result;
};
struct Peak { int score, i, j; };

__device__ inline Peak better(Peak a, Peak b) {
    if (a.score != b.score) return a.score > b.score ? a : b;
    if (a.j != b.j) return a.j < b.j ? a : b;
    return a.i >= b.i ? a : b;
}

__device__ inline int signed_sat(int x, int half) {
    return max(-half, min(half - 1, x));
}

// Store two gap ties and two open ties per cell. Adjacent threads
// write separate bytes. Only a backward run of operation codes leaves
// the device. Reconstruct gap runs before subtracting their penalty.
__device__ int walk(const Task& job, Peak p, const int8_t* q, const int8_t* t,
                    const int8_t* sub, const uint8_t* tape, uint8_t* path) {
    const Band& b = job.b;
    int i = p.i, j = p.j, k = 0, sum = 0;
    while (i >= 0 && j >= b.begin && sum < p.score) {
        int c = i - j - b.diagonal;
        if (c < 0 || c >= b.width || k >= job.m + b.n) return -1;
        uint8_t bits = tape[(j - b.begin) * b.width + c];
        if (!(bits & 3)) {
            path[k++] = 0;
            sum += int(sub[int(t[j])*32 + int(q[i])]) + q[job.m+i];
            --i; --j;
            continue;
        }
        const bool vertical = (bits & 1) != 0;
        int first = k;
        do {
            if (k >= job.m + b.n) return -1;
            path[k++] = vertical ? 1 : 2;
            if (vertical) --i;
            else --j;
            if ((vertical ? i : j) <= 0) break;
            c = i - j - b.diagonal;
            if (j < b.begin || c < 0 || c >= b.width) return -1;
            bits = tape[(j - b.begin)*b.width + c];
        } while (!(bits & (vertical ? 4 : 8)));
        path[k-1] |= 4;  // final step of this gap
        sum -= 11 + k - first;
    }
    return sum == p.score ? k : -1;
}

// c = i - j - diagonal. At tick s=2*(j-begin)+c, each lane
// owns one parity of c. H[c] is from s-2, and gap sources c+1
// and c-1 are from s-1. No complete score matrix is materialized.
template<int Threads>
__global__ void align_bands(const Task* jobs, const int8_t* letters,
                            const int8_t* sub, Result* results,
                            uint8_t* tape, uint8_t* paths) {
    constexpr int widthMax = 2*Threads;
    __shared__ int H[widthMax], E[widthMax+1], V[widthMax+1];
    __shared__ Peak partial[Threads/32];
    const int lane = threadIdx.x;
    const Task& task = jobs[blockIdx.x];
    const Band& b = task.b;
    const int8_t* q = letters + task.query;
    const int8_t* t = letters + b.subject;
    const int half = (task.cap + 1) / 2;
    H[lane] = H[lane + Threads] = 0;
    E[lane] = E[lane + Threads] = 0;
    V[lane] = V[lane + Threads] = 0;
    if (!lane) E[widthMax] = V[widthMax] = 0;
    Peak top{0,0,0};
    __syncthreads();
    const int ticks = 2*(b.end - b.begin - 1) + b.width;
    for (int s = 0; s < ticks; ++s) {
        const int c = 2*lane + (s & 1);
        const int j = b.begin + (s >> 1) - lane;
        const int i = j + b.diagonal + c;
        if (c < b.width && j >= b.begin && j < b.end && unsigned(i) < unsigned(task.m)) {
            int vert = V[c], horiz = E[c+1];
            int match = sub[int(t[j])*32 + int(q[i])];
            if (c < b.skip) {
                // STRICT_BAND uses a finite signed minimum, not -infinity.
                horiz = max(0, horiz - half);
                match = signed_sat(match - half, half);
                if ((b.cuts[c>>5] >> (c&31)) & 1u)
                    vert = max(0, vert - half);
            }
            match = signed_sat(match + int(q[task.m+i]), half);
            int h = min(task.cap, max(0, H[c] + match));
            h = max(h, max(vert,horiz));
            H[c] = h;
            const int open = max(0, h - 12);
            E[c] = max(horiz - 1, open);
            V[c+1] = max(vert - 1, open);
            if (b.trace >= 0) {
                tape[b.trace + (j-b.begin)*b.width + c] =
                    (h == vert) | ((h == horiz) << 1) |
                    ((V[c+1] == open) << 2) | ((E[c] == open) << 3);
            }
            top = better(top, Peak{h,i,j});
        }
        // The caller always recomputes saturated jobs at wider precision,
        // never consumes their endpoint or trace. Vote uniformly across
        // the complete block; there must be no divergent early return.
        if ((s&31)==31) {
            const bool saturated=Threads==32
                ? __any_sync(0xffffffffu,top.score==task.cap)
                : __syncthreads_or(top.score==task.cap);
            if (saturated) {
                if (!lane) results[task.result]=Result{task.cap,0,0,0};
                return;
            }
            if constexpr (Threads==32) __syncwarp();
        } else {
            if constexpr (Threads==32) __syncwarp();
            else __syncthreads();
        }
    }
    for (int delta = 16; delta; delta >>= 1) {
        Peak other{__shfl_down_sync(0xffffffffu,top.score,delta),
                   __shfl_down_sync(0xffffffffu,top.i,delta),
                   __shfl_down_sync(0xffffffffu,top.j,delta)};
        if ((lane & 31) < delta) top = better(top, other);
    }
    if ((lane & 31) == 0) partial[lane>>5] = top;
    __syncthreads();
    if (!lane) {
        for (int w = 1; w < Threads/32; ++w) top = better(top,partial[w]);
        int ops = 0;
        if (b.trace >= 0 && top.score > 0 && top.score < task.cap)
            ops = walk(task,top,q,t,sub,tape+b.trace,paths+b.path);
        results[task.result] = Result{top.score,top.i,top.j,ops};
    }
}

template<class T> struct Buffer {
    T* ptr = nullptr;
    size_t capacity = 0;
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    ~Buffer() { if (ptr) cudaFree(ptr); }
    bool reserve(size_t n) {
        if (n <= capacity) return true;
        if (ptr) { cudaFree(ptr); ptr = nullptr; capacity = 0; }
        if (cudaMalloc(reinterpret_cast<void**>(&ptr),n*sizeof(T)) != cudaSuccess) return false;
        capacity = n;
        return true;
    }
};

struct Request {
    Batch* batch;
    bool ready = false;
    bool success = false;
    Request* next = nullptr;
};

// All device buffers belong to one host thread. No CUDA state is
// initialized in CPU mode. Work/trace budgets bound a wave independently.
class Device {
    cudaStream_t stream = nullptr;
    Buffer<int8_t> text, matrix;
    std::array<int8_t,1024> resident{};
    bool uploaded = false;
    Buffer<Task> jobs;
    Buffer<Result> values;
    Buffer<uint8_t> trace, paths;
    std::vector<Task> packed;
    std::vector<int8_t> input;
    std::vector<Result> output;
    std::vector<uint8_t> operations;
public:
    ~Device() { if (stream) cudaStreamDestroy(stream); }
    bool run(Request* head) {
        if (!stream && cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking) != cudaSuccess)
            return false;
        packed.clear();
        input.clear();
        int tape_size = 0, path_size = 0;
        for (auto* r = head; r; r = r->next) {
            auto& b = *r->batch;
            const int start = int(input.size());
            input.insert(input.end(),b.letters.begin(),b.letters.end());
            for (Band band : b.bands) {
                band.subject += start;
                if (band.trace >= 0) {
                    band.trace += tape_size;
                    band.path += path_size;
                }
                packed.push_back(Task{band,start,b.length,b.ceiling,int(packed.size())});
            }
            tape_size += b.trace_bytes;
            path_size += int(b.paths.size());
        }
        if (!jobs.reserve(packed.size()) || !values.reserve(packed.size())
            || !text.reserve(input.size()) || !trace.reserve(tape_size)
            || !paths.reserve(path_size) || !matrix.reserve(1024)) return false;
        output.resize(packed.size());
        operations.resize(path_size);
        // Partition for launch only. The original ordinal is task.result.
        auto mid = std::partition(packed.begin(),packed.end(),[](const Task& a) {return a.b.width <= 64;});
        auto wide = std::partition(mid,packed.end(),[](const Task& a) {return a.b.width <= 128;});
        const int a = int(mid - packed.begin()), b = int(wide - packed.begin()), n = int(packed.size());
        auto send = [&](void* dst,const void* src,size_t bytes) {
            return cudaMemcpyAsync(dst,src,bytes,cudaMemcpyHostToDevice,stream) == cudaSuccess;
        };
        auto receive = [&](void* dst,const void* src,size_t bytes) {
            return cudaMemcpyAsync(dst,src,bytes,cudaMemcpyDeviceToHost,stream) == cudaSuccess;
        };
        const auto* model=head->batch->substitution;
        const bool refresh=!uploaded || std::memcmp(model,resident.data(),resident.size())!=0;
        bool ok = (!refresh || send(matrix.ptr,model,resident.size()))
            && send(text.ptr,input.data(),input.size())
            && send(jobs.ptr,packed.data(),packed.size()*sizeof(Task));
        if (ok && path_size)
            ok = cudaMemsetAsync(paths.ptr,0,path_size,stream) == cudaSuccess;
        if (ok && a) {
            align_bands<32><<<a,32,0,stream>>>(jobs.ptr,text.ptr,matrix.ptr,values.ptr,trace.ptr,paths.ptr);
            ok = cudaGetLastError() == cudaSuccess;
        }
        if (ok && b>a) {
            align_bands<64><<<b-a,64,0,stream>>>(jobs.ptr+a,text.ptr,matrix.ptr,values.ptr,trace.ptr,paths.ptr);
            ok = cudaGetLastError() == cudaSuccess;
        }
        if (ok && n>b) {
            align_bands<128><<<n-b,128,0,stream>>>(jobs.ptr+b,text.ptr,matrix.ptr,values.ptr,trace.ptr,paths.ptr);
            ok = cudaGetLastError() == cudaSuccess;
        }
        ok = ok && receive(output.data(),values.ptr,output.size()*sizeof(Result));
        if (ok && path_size) ok = receive(operations.data(),paths.ptr,path_size);
        if (cudaStreamSynchronize(stream) != cudaSuccess || !ok) {
            uploaded=false;
            return false;
        }
        if (refresh) {
            std::memcpy(resident.data(),model,resident.size());
            uploaded=true;
        }
        size_t oi = 0, pi = 0;
        for (auto* r = head; r; r = r->next) {
            auto& batch = *r->batch;
            std::copy_n(output.begin()+oi,batch.bands.size(),batch.results.begin());
            std::copy_n(operations.begin()+pi,batch.paths.size(),batch.paths.begin());
            oi += batch.bands.size();
            pi += batch.paths.size();
        }
        return true;
    }
};

class Scheduler {
    std::mutex lock;
    std::condition_variable pending, completed;
    Request* front = nullptr;
    Request* tail = nullptr;
    bool stopping = false, offline = false;
    std::thread worker;

    void consume() {
        Device device;
        std::unique_lock<std::mutex> guard(lock);
        for (;;) {
            pending.wait(guard,[&]{return stopping || front;});
            if (!front) return;
            Request* head = front;
            Request* last = head;
            size_t bytes = head->batch->letters.size() + head->batch->paths.size();
            int tape = head->batch->trace_bytes;
            size_t count = head->batch->bands.size();
            while (last->next) {
                auto& item = *last->next->batch;
                if (count + item.bands.size() > 8192
                    || bytes + item.letters.size() + item.paths.size() > (32u<<20)
                    || tape + item.trace_bytes > (64<<20)
                    || item.substitution != head->batch->substitution) break;
                count += item.bands.size();
                bytes += item.letters.size() + item.paths.size();
                tape += item.trace_bytes;
                last = last->next;
            }
            front = last->next;
            last->next = nullptr;
            if (!front) tail = nullptr;
            const bool available = !offline;
            guard.unlock();
            bool success = false;
            if (available) {
                try { success = device.run(head); }
                catch (...) { success = false; }
            }
            guard.lock();
            if (!success && !offline) {
                offline = true;
                std::fputs("CULET: CUDA unavailable or failed. Replaying uncommitted work on CPU.\n",stderr);
            }
            for (auto* r = head; r; r = r->next) {
                r->success = success;
                r->ready = true;
            }
            completed.notify_all();
        }
    }
public:
    Scheduler() : worker([this]{consume();}) {}
    ~Scheduler() {
        {
            std::lock_guard<std::mutex> guard(lock);
            stopping = true;
        }
        pending.notify_one();
        worker.join();
    }
    bool submit(Batch& batch) {
        Request r{&batch};
        std::unique_lock<std::mutex> guard(lock);
        if (offline || stopping) return false;
        if (tail) tail->next = &r;
        else front = &r;
        tail = &r;
        pending.notify_one();
        completed.wait(guard,[&]{return r.ready;});
        return r.success;
    }
};
} // namespace

bool execute(Batch& batch) noexcept {
    try {
        static Scheduler scheduler;
        return scheduler.submit(batch);
    } catch (...) {
        return false;
    }
}
} // namespace culet::gpu
