"""Optional source syntax check. This check does not run the mathematical tests."""
from pathlib import Path
import subprocess

root=Path(__file__).resolve().parents[1]

def check_source(path):
    if path.suffix=='.py':
        compile(path.read_bytes(),str(path),'exec')
    elif path.suffix=='.sh':
        shell='sh' if path.read_bytes().startswith(b'#!/bin/sh\n') else 'bash'
        subprocess.run([shell,'-n',path.name],cwd=path.parent,check=True)
    elif path.suffix=='.cpp':
        joint=(path.relative_to(root).as_posix()=='endpoints/nine/joint/bound.cpp')
        variants=[['-std=c++17','-DK=8'],['-std=c++17','-DK=9']] if joint else [['-std=c++20']]
        for flags in variants:
            subprocess.run(['g++',*flags,'-fsyntax-only',path.name],cwd=path.parent,check=True)

if __name__=='__main__':
    for suffix in ('.py','.sh','.cpp'):
        files=sorted(p for p in root.rglob('*'+suffix) if p.is_file()
                     and p.relative_to(root).parts[0] in
                     {'base','endpoints','negative','positive','four','verification','verify.sh','build.py'})
        for path in files:
            check_source(path)
        print(len(files),suffix,'files passed syntax checks.',flush=True)
