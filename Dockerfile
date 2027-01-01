FROM ubuntu:latest AS build-culet

ARG DEBIAN_FRONTEND=noninteractive
ENV TZ=Asia/Shanghai
RUN apt-get update && apt-get install -y g++ automake cmake zlib1g-dev git libzstd-dev libsqlite3-dev

WORKDIR /opt/culet
ADD . .
WORKDIR /opt/culet/build
RUN cmake -DCMAKE_BUILD_TYPE=Release ..
RUN make -j $(nproc --all) && make install

FROM ubuntu:latest
RUN apt-get update && apt-get install -y --no-install-recommends libsqlite3-0 zlib1g
COPY --from=build-culet /usr/local/share/doc/culet /usr/local/share/doc/culet
COPY --from=build-culet /usr/local/bin/culet /usr/local/bin/culet

ENTRYPOINT ["culet"]
CMD ["help"]
