"""Eleven-dimensional pencils at 688. See class688.md and pencil11_672.md."""
import json
from pathlib import Path
import subprocess
import sys
from pencil688 import MODELS

def run(binary):
    data=json.loads(Path(__file__).with_name('pencil11_688.json').read_text())
    ids=[i for i,(d,_) in MODELS.items() if d==11]
    assert len(ids)==len(data)==13
    for i in ids:
        gen,parts=data[str(i)]
        assert gen and all(len(g)==9 and min(g)>0 and max(g)<512 for g in gen)
        assert sorted(sum(parts,[]))==[x for x in range(512) if x.bit_count()==2]
        _,T=MODELS[i]
        assert len(T)<100 and all(0<m<2048 for m in T)
        vals=[i,len(T),*T,len(gen),*sum(gen,[]),len(parts)]
        for q in parts:
            vals.extend([len(q),*q])
        result=subprocess.run([binary],input=' '.join(map(str,vals))+'\n',
                              text=True,capture_output=True,check=True)
        j,projs,masks,exact,kept=map(int,result.stderr.split())
        assert i==j and exact==kept==0 and not result.stdout and 0<projs<=masks
        print(i,projs,masks,exact,kept,flush=True)

if __name__=='__main__':
    assert __debug__
    run(sys.argv[1])
