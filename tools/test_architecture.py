#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Bounded equivalence checks on local fixtures. No downloaded data or timing runs."""
import argparse
import json
import os
from pathlib import Path
import re
import random
import subprocess as sp
import tempfile

root=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--culet', type=Path,default=root/'build/culet')
ap.add_argument('--reference',type=Path,help='Pre-change CULET. Default uses the new binary with all experiments off.')
ap.add_argument('--gpu',type=Path,help='Optional CUDA build; requires actual task counters.')
ap.add_argument('--report',type=Path)
ap.add_argument('--plan',choices=['1','2'],default='1')
args=ap.parse_args()
exe=args.culet.resolve()
prev=args.reference.resolve() if args.reference else exe
data=root/'src/test/data.faa'
base_env={k:v for k,v in os.environ.items() if not k.startswith(('DIAMOND_', 'CULET_'))}
results=[]
def require(condition,msg):
    if not condition: raise RuntimeError(msg)

def check(label,q,t,flags,env=None,threads=4,gpu=False):
    switches={'CULET_ARCH':args.plan,'CULET_ARCH_STATS':'1','CULET_DP_BOUND_INTERVAL':'2',
              'CULET_LAZY_MIB':'1','CULET_ENGINE':'cuda' if gpu else 'cpu',**(env or {})}
    cmd=['blastp','-q',str(q),'-d',str(t),'-p',str(threads),*flags]
    out=[]
    for number,program in enumerate([prev,args.gpu.resolve() if gpu else exe]):
        dest=folder/(label+str(number)+'.tsv')
        e={**base_env,**(switches if number else {})}
        if not gpu or not number: e.update(CUDA_VISIBLE_DEVICES='')
        run=sp.run([str(program),*cmd,'-o',str(dest)],cwd=folder,env=e,stdin=sp.DEVNULL,
                   stdout=sp.PIPE,stderr=sp.STDOUT,timeout=60)
        log=run.stdout.decode(errors='replace')
        require(run.returncode==0, (label,log[-800:]))
        out.append(dest.read_bytes())
    if out[0]!=out[1]:
        offset=next((i for i,(x,y) in enumerate(zip(*out)) if x!=y),min(map(len,out)))
        raise RuntimeError((label,offset,out[0][offset:offset+120],out[1][offset:offset+120]))
    require(out[0] or label=='empty',label+' unexpectedly empty')
    counts={k:int(v) for k,v in re.findall(r'(\w+)=(\d+)',next((l for l in log.replace("'","").splitlines() if l.startswith('CULET_ARCH_STATS')),''))}
    counters={k:v for k,v in counts.items() if v}
    if gpu:
        jobs=re.search(r'GPU score jobs=(\d+) trace jobs=(\d+) sent to wider bins=(\d+)',log.replace("'",""))
        require(jobs and int(jobs[1])+int(jobs[2])>0,'CUDA builds fell back for every job')
        counters.update(gpu_scores=int(jobs[1]),gpu_traces=int(jobs[2]),gpu_retries=int(jobs[3]))
    results.append({'case':label,'rows':out[0].count(b'\n'),'bytes':len(out[0]),'identical':True,'counters':counters})
    print(label,len(out[0]),counters,flush=True)
    return counts

with tempfile.TemporaryDirectory(prefix='culet-architecture-') as path:
    folder=Path(path)
    cache=folder/'index'
    cache.mkdir()
    opts={'CULET_SEED_DIR':str(cache)}
    flags=['--algo','0','-k','5']
    if args.plan=='1':
        a=check('cold',data,data,flags,opts)
        b=check('reload',data,data,flags,opts)
        require(a.get('csr_builds')==2 and b.get('csr_reloads')==1,'no catalog reuse')
        require(a.get('decoded_anchors',0)>0 and a.get('targets',0)>0,'no deferred coordinates')
        cachefile=next(cache.glob('*.bin'))
        cachefile.write_bytes(cachefile.read_bytes()[:-1])
        c=check('stale',data,data,flags,opts)
        require(c.get('csr_reloads',0)==0 and c['csr_builds']==2,'truncated cache accepted')
    check('normal',data,data,[],threads=1)
    check('variable-chunks',data,data,['--algo','0','-c','2','--masking','none','--ext-chunk-size','4','-k','3'])
    check('query-index',data,data,['--algo','1','-k','1'])
    check('blocks',data,data,['--algo','0','-b','0.00004','-k','2'],threads=2)
    check('sensitive',data,data,['--sensitive','-k','2'])
    check('full-fields',data,data,['--algo','0','-f','6','qseqid','sseqid','qstart','qend','sstart','send','length','score','btop'])
    check('ties',data,data,['--top','10','--query-cover','45','--algo','0'])
    remote=check('remote',data,data,['--remote','-k','10'])
    if args.plan=='2':require(remote.get('shared_scores',0)>0,'no shared scores')
    # Force multi-run candidates, tied targets and non-word-aligned fingerprint tiles.
    protein=''.join((root/'src/test/1.faa').read_text().splitlines()[1:])[:112]
    target=folder/'t.faa'; queries=folder/'q.faa'
    extra=''.join('>gap%d\nXXXXXX\n'%i for i in range(960)) if args.plan=='2' else ''
    target.write_text(''.join('>t%d\n%s\n'%(i,protein) for i in range(144))+extra)
    queries.write_text(''.join('>q%d\n%s\n'%(i,protein) for i in range(21)))
    counts=check('dense',queries,target,['--algo','0','--tile-size','35','-k','3','--ext-chunk-size','4'])
    if args.plan=='1':
        require(counts.get('fp_buckets',0)>0 and counts.get('score_reuses',0)>0,'repeated fingerprint or window not exercised')
    else:
        require(counts.get('ranked_prefix',0)>0,'linked heap not exercised')
    check('bitmap',queries,target,['--algo','0','-k','3'],{'CULET_BITMAP':'1'})
    check('no-ranking',queries,target,['--algo','0','-k','0','-f','6','qseqid','sseqid','score'])
    # Tied scores deliberately do not force early termination. Descending
    # spans exercise the unchanged lookahead and score-drop branch separately.
    target.write_text(''.join('>t%d\n%s\n'%(i,protein[:max(24,112-i)]) for i in range(144))+extra)
    d=check('rank-drop',queries,target,['--algo','0','-k','3','--ext-chunk-size','4'])
    require(0<d['decoded_anchors']<d['anchors'] and d['expanded_targets']<d['targets'],'lazy coordinate branch missing')
    # Sixty-four distinct flanks on a shared four-position key. No true
    # sequences or structure labels participate in selecting this fixture.
    rng=random.Random(1701)
    def flank(n):return ''.join(rng.choice('ARNDCQEGHILKMFPSTWYV') for _ in range(n))
    panel=['>a%d\n%s\n'%(i,flank(19)+'WCHP'+flank(25)) for i in range(64)]
    queries.write_text(''.join(panel))
    target.write_text(''.join(panel))
    p=check('pairs',queries,target,['--remote','--masking','none'])
    if args.plan=='1': require(p.get('pruned_windows',0)>0, 'the inverted pairs filter did not run')
    target.write_text(''.join(panel)+''.join('>b%d\n%s\n'%(i,flank(120)) for i in range(128)))
    check('stream-pairs',queries,target,['--remote','--masking','none'],{'CULET_COMPACT_SEEDS':'1'})
    if args.plan=='2':
        check('stream-ownership',queries,target,['--remote','--masking','none'],{'CULET_BITMAP':'1'})
        check('group-ownership',data,data,['--remote','-k','0'],{'CULET_BITMAP':'1'})
    queries.write_text('>none\nXXXXXXXXXX\n')
    check('empty',queries,target,['--algo','0'])
    if args.gpu:
        check('device',data,data,flags,gpu=True)
    if args.report: args.report.write_text(json.dumps(results,indent=2)+'\n')
    print(f'PASS {len(results)} file comparisons')
