#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check public commands and per-command option documentation against DIAMOND 2.2.8."""
from pathlib import Path
import argparse
import csv
import os
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]


def inspect(exe, args, work):
    # DIAMOND prints the option table before validating required files. No
    # input is supplied here. Diagnostics for missing files go to stderr.
    p = subprocess.run([str(exe), *args], cwd=work, stdin=subprocess.DEVNULL,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=20)
    if p.returncode < 0:
        raise RuntimeError(f'{exe.name} {args} terminated with {p.returncode}')
    return p.stdout.splitlines()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--culet', type=Path, default=root/'build/culet')
    parser.add_argument('--diamond', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    ns = parser.parse_args()
    ns.out.mkdir(parents=True, exist_ok=True)
    spec = (root/'src/basic/config.cpp').read_text()
    forms = re.findall(r'^\s*\("([\w-]+)",\s*(0|\'.\')\s*,', spec, flags=re.M)
    aliases = {name: ('-'+short[1] if short!='0' else '') for name,short in forms}
    names = sorted(aliases, key=len, reverse=True)
    def option(line):
        if not line.startswith('--'):
            return None
        # The upstream CLI uses a fixed column width. Long options can
        # touch the description, so use the registered name here.
        for name in names:
            prefix='--'+name
            if line.startswith(prefix) and (len(prefix)>=25 or line[len(prefix):].startswith(' ')):
                return name
        raise RuntimeError('Unknown help line: '+line)
    with tempfile.TemporaryDirectory(prefix='culet-cli-') as tmp:
        d,c = ns.diamond.resolve(), ns.culet.resolve()
        def commands(exe):
            lines=inspect(exe,['help'],tmp)
            start=lines.index('Commands:')+1
            return dict(line.split(None,1) for line in lines[start:lines.index('',start)])
        cmds=commands(d)
        if cmds!=commands(c):
            raise RuntimeError('Public commands or their descriptions differ')
        roster=[]
        flags={}
        fields={}
        for cmd,desc in cmds.items():
            if cmd in ('version','help','test'):
                roster.append([cmd,desc,'','','command listed'])
                continue
            before,after=(inspect(exe,[cmd],tmp) for exe in (d,c))
            if 'Options:' not in before or 'Options:' not in after:
                raise RuntimeError('Missing option display for '+cmd)
            extra=[line for line in after if line.startswith('--remote ')]
            if len(extra)!=int(cmd in ('blastp','blastx')) or before!=[line for line in after if line not in extra]:
                raise RuntimeError('Help difference for '+cmd)
            n=0
            for line in after:
                name=option(line)
                if name:
                    n+=1
                    flags.setdefault((name,aliases[name],line[len(name)+2:].strip()),[]).append(cmd)
                m=re.match(r'^\s+(\S+) means (.*)',line)
                if m:
                    fields.setdefault(m.groups(),[]).append(cmd)
            roster.append([cmd,desc,n-len(extra),n,'matched' if not extra else 'matched + --remote'])
        def save(name,head,rows):
            with (ns.out/name).open('w',newline='') as f:
                w=csv.writer(f,delimiter='\t',lineterminator='\n')
                w.writerow(head)
                w.writerows(rows)
        save('commands.tsv',['command','description','diamond_options','culet_options','check'],roster)
        save('options.tsv',['long','short','commands','origin','help'],
             (['--'+n,s,','.join(cmd),'CULET' if n=='remote' else 'DIAMOND',helptext]
              for (n,s,helptext),cmd in sorted(flags.items())))
        save('fields.tsv',['field','commands','description'],
             ([key,','.join(cmd),helptext] for (key,helptext),cmd in sorted(fields.items())))
        print(len(cmds),'commands,',len({n for n,*_ in flags})-1,'shared option names,',
              len(fields),'output fields. Only addition: --remote for blastp and blastx.')


if __name__=='__main__':
    main()
