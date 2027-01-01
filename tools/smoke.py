#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Small local end-to-end tests. Optionally compare to DIAMOND v2.2.8."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TD = ROOT / 'src/test'


def check(ok, what):
    if not ok:
        raise RuntimeError(what)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--culet', type=Path, default=ROOT/'build/culet')
    ap.add_argument('--diamond', type=Path)
    ap.add_argument('--report', type=Path)
    ns = ap.parse_args()
    culet = ns.culet.resolve()
    diamond = ns.diamond.resolve() if ns.diamond else None
    env = {k: v for k, v in os.environ.items() if not k.startswith(('CULET_', 'DIAMOND_'))}
    env.update(LC_ALL='C', CUDA_VISIBLE_DEVICES='')
    passed = []

    def call(program, *args, fail=False, switches=None):
        p = subprocess.run([str(program), *map(str, args)], cwd=work, env={**env, **(switches or {})},
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, timeout=45)
        check(p.returncode > 0 if fail else p.returncode == 0,
              (args, p.returncode, p.stderr.decode(errors='replace')[-600:]))
        return p.stderr if fail else p.stdout

    def compare(label, args, *, remote=False, allow_empty=False):
        output = call(culet, *args, *(['--remote'] if remote else []))
        check(bool(output) or allow_empty, label+' returned empty output')
        if diamond and not remote:
            ref = call(diamond, *args)
            check(output == ref, label+' differs from DIAMOND')
        if remote:
            check(output == call(culet, *args, '--remote', switches={'CULET_BITMAP':'1'}),
                  label+' differs with bitmap enabled')
        passed.append(label)
        return output

    with tempfile.TemporaryDirectory(prefix='culet-smoke-') as tmp:
        work = Path(tmp)
        protein = ''.join((TD/'1.faa').read_text().splitlines()[1:])
        ref = work/'target.fa'
        ref.write_text('>target\n'+protein+'\n')
        query = work/'query.fa'
        query.write_text('>probe\n'+protein+'\n>short\nACD\n')
        db = work/'fixture.dmnd'
        call(culet, 'makedb', '--in', ref, '-d', db, '--quiet', '-p', '2')
        check(db.exists() and db.stat().st_size, 'makedb')
        passed.append('makedb')
        check(b'1' in call(culet, 'dbinfo', '-d', db), 'dbinfo')
        passed.append('dbinfo')
        extracted = work/'extracted.fa'
        call(culet, 'getseq','-d',db,'--quiet','-o',extracted)
        check(''.join(extracted.read_text().splitlines()[1:])==protein, 'getseq')
        passed.append('getseq against original FASTA')
        call(culet, 'makedb', '--in', query, '-d', work/'multi.dmnd', '--quiet', '-p', '2')
        call(culet, 'getseq','-d',work/'multi.dmnd','--seq','2','--quiet','-o',extracted)
        check(extracted.read_text().splitlines()==['>short','ACD'],'getseq --seq 2')
        passed.append('getseq --seq')
        b = ['blastp','-q',query,'-d',db,'-p','2','--quiet']
        seq = compare('blastp default', b)
        check(seq.startswith(b'probe\ttarget\t100\t') and len(seq.rstrip().split(b'\t'))==12, 'default TSV')
        for flag in ('--fast','--mid-sensitive','--sensitive','--more-sensitive','--very-sensitive','--ultra-sensitive','--iterate'):
            compare('blastp '+flag,b+[flag])
        compare('matrix, gaps and masking', b+['--matrix','PAM250','--gapopen','14','--gapextend','2','--masking','none'])
        compare('blocked search and index chunks', b+['-b','0.01','-c','1'])
        custom = ['-e','1e-5','-k','1','--max-hsps','1','--id','90','--query-cover','80',
                  '--subject-cover','80','-f','6','qseqid','sseqid','qlen','slen','score','evalue','bitscore']
        for mode in (False, True):
            label = 'blastp remote' if mode else 'blastp'
            compare(label+' filters and fields', b+custom, remote=mode)
            compare(label+' top', b+['--top','10'], remote=mode)
            compare(label+' JSON', b+['-f','104','qseqid','sseqid','length','bitscore'], remote=mode)
            archive = work/('remote.daa' if mode else 'standard.daa')
            call(culet, *b, *(['--remote'] if mode else []), '-f','100','-o',archive)
            viewed = compare(label+' DAA and view', ['view','-a',archive,'--quiet','-f','6'])
            check(viewed==call(culet,*b,*(['--remote'] if mode else [])), 'DAA round trip')
        gz = work/'q.faa.gz'
        with gzip.open(gz,'wb') as out:
            out.write(query.read_bytes())
        check(compare('gzip input',['blastp','-q',gz,'-d',db,'-p','2','--quiet'])==seq,'gzip input mismatch')
        bad = call(culet,*b,'--remote-fast',fail=True)
        check(b'remote-fast' in bad, 'removed option accepted')
        call(culet,*b,'--remote','--sensitive',fail=True)
        call(culet,'makeidx','--remote','-d',db,fail=True)
        passed.append('reject retired or incompatible options')

        # Use the existing Galaxy mitochondrial test. Padding shifts the reading
        # frame. Reverse complements exercise the signed frame and coordinates.
        dna = ''.join((TD/'galaxy/nucleotide.fasta').read_text().splitlines()[1:]).upper()
        queries = work/'frames.fa'
        with queries.open('w') as f:
            for shift in range(3):
                plus = 'N'*shift+dna
                minus = plus.translate(str.maketrans('ACGT','TGCA'))[::-1]
                f.write(f'>p{shift+1}\n{plus}\n>m{shift+1}\n{minus}\n')
        x = ['blastx','-q',queries,'-d',TD/'galaxy/db.dmnd','-p','2','--quiet',
             '--query-gencode','2','-k','1','-f','6','qseqid','sseqid','qframe','qstart','qend','sstart','send','bitscore']
        for strand in ('both','plus','minus'):
            expected = {s+str(i):i*(1 if s=='p' else -1)
                        for s in {'both':'pm','plus':'p','minus':'m'}[strand] for i in range(1,4)}
            for mode in (False,True):
                tag = 'blastx '+('remote ' if mode else '')+strand
                got = compare(tag,x+['--strand',strand],remote=mode)
                lines = [l.split('\t') for l in got.decode().splitlines()]
                check(len(lines)==len(expected) and {r[0]:int(r[2]) for r in lines}==expected, tag+' frame IDs')
                for key,_,frame,lo,hi,a,z,_ in lines:
                    i=int(frame)
                    check((int(lo),int(hi))==((i,1535+i) if i>0 else (len(dna),len(dna)-1535)),
                          (tag,key,lo,hi))
                    check((int(a),int(z))==(1,512),tag+' subject coordinates')
        for variant in (['-F','15'],['--long-reads']):
            args=x[:]
            if '--long-reads' in variant:
                del args[args.index('-k'):args.index('-k')+2]
            for mode in (False,True):
                compare('blastx '+('remote ' if mode else '')+variant[0],args+variant,remote=mode)
    result = dict(status='pass',tests=len(passed),diamond_reference=bool(diamond),checks=passed)
    if ns.report:
        ns.report.write_text(json.dumps(result, indent=2)+'\n')
    print(f'{len(passed)} smoke checks passed')


if __name__=='__main__':
    main()
