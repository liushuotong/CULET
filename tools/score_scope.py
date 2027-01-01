#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""SCOPe 2.08 ASTRAL40. One query contributes once, even with no reported hits."""
from pathlib import Path
import csv,json,sys,collections,statistics,argparse
import numpy as np

def load_labels(p):
    with p.open() as f:
        return {r['id']:(r['family'],r['family'].rsplit('.',1)[0],r['fold'],r['decoy']=='1') for r in csv.DictReader(f,delimiter='\t')}
def evaluate(p,queries,targets,fa,sf):
    table=collections.defaultdict(list)
    with p.open() as f:
        for r in csv.reader(f,delimiter='\t'):
            if len(r)!=12 or r[0] not in queries or r[1] not in targets: raise ValueError((p,r))
            table[r[0]].append((float(r[10]),-float(r[11]),r[1]))
    counts=collections.Counter({k:0 for k in ('decoy_pairs','different_fold','family_tp','remote_tp','same_fold_unknown','decoy_queries')}); rec=[]
    for q,(a,b,c,_) in queries.items():
        possible_f=fa[a]-int(q in targets and not targets[q][-1])
        possible_r=sf[b]-fa[a]
        f=r=0; fail=False; first=None; dec=False; seen=set()
        for ev,negbit,t in sorted(table[q],key=lambda h:h[:2]):
            if t==q or t in seen:continue
            seen.add(t)
            ta,tb,tc,rev=targets[t]
            if rev:counts['decoy_pairs']+=1;dec=True
            elif tc!=c:counts['different_fold']+=1
            elif a==ta:counts['family_tp']+=1
            elif b==tb:counts['remote_tp']+=1
            else:counts['same_fold_unknown']+=1
            if first is None and (rev or ta!=a):first=not rev and b==tb
            if rev or c!=tc:fail=True
            if not fail:
                if a==ta:f+=1
                if a!=ta and b==tb:r+=1
        counts['decoy_queries']+=int(dec)
        rec.append([f/possible_f if possible_f else np.nan,r/possible_r if possible_r else np.nan,
                    float(bool(first)) if possible_r else np.nan])
    M=np.asarray(rec)
    tp=counts['family_tp']+counts['remote_tp'];fp=counts['decoy_pairs']+counts['different_fold']
    return dict(counts,queries=len(queries),n_family=int(np.isfinite(M[:,0]).sum()),n_remote=int(np.isfinite(M[:,1]).sum()),
                family_auc1=float(np.nanmean(M[:,0])),remote_auc1=float(np.nanmean(M[:,1])),remote_top1=float(np.nanmean(M[:,2])),
                labeled_precision=tp/(tp+fp) if tp+fp else None),M

def interval(arr,labels):
    # Paired cluster bootstrap within the observed SCOPe library.
    sf,idx=np.unique(labels,return_inverse=True); out=[]
    for j in range(arr.shape[1]):
        y=arr[:,j]; mask=np.isfinite(y)
        sums=np.bincount(idx[mask],weights=y[mask],minlength=len(sf))
        den=np.bincount(idx[mask],minlength=len(sf))
        rng=np.random.default_rng(20270101); parts=[]
        for _ in range(20):
            sel=rng.integers(0,len(sf),size=(100,len(sf)))
            parts.extend(sums[sel].sum(axis=1)/den[sel].sum(axis=1))
        out.append(dict(delta=float(np.nanmean(y)),lo=float(np.quantile(parts,.025)),hi=float(np.quantile(parts,.975))))
    return dict(zip(('family_auc1','remote_auc1','remote_top1'),out))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path, help='Parent of the meta/ label directory')
    parser.add_argument('results',nargs='+',metavar='NAME=TSV')
    opts=parser.parse_args()
    base=opts.base
    labels=base/'meta'
    queries=load_labels(labels/'scope-query_labels.tsv');targets=load_labels(labels/'scope-subject_labels.tsv')
    fa=collections.Counter(a for a,b,c,d in targets.values() if not d)
    sf=collections.Counter(b for a,b,c,d in targets.values() if not d)
    out={}; matrices={}
    for spec in opts.results:
        name,rel=spec.split('=',1)
        path=base/rel
        out[name],matrices[name]=evaluate(path,queries,targets,fa,sf)
    for k in matrices:
        if k!='D' and 'D' in matrices and not np.array_equal(matrices[k],matrices['D'],equal_nan=True):
            out[k]['paired_vs_D']=interval(matrices[k]-matrices['D'],[q[1] for q in queries.values()])
    if 'P' in matrices and 'U' in matrices:
        out['P']['paired_vs_U']=interval(matrices['P']-matrices['U'],[q[1] for q in queries.values()])
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
