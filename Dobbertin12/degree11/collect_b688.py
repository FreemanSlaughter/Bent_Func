"""Build rows for the phase transcript from completed mask streams in cwd.

Run in a scratch directory with the model, cut, library and stream files
produced by verify_b688.sh. Existing repository files are never changed.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import sys
import numpy as np
import post_b688 as P

def collect(j):
    gen=Path('cnt'+str(j)).read_text().splitlines()[-1].split()
    scr=Path('stats'+str(j)).read_text().splitlines()[-1].split()
    assert gen[:2]==['all','cases'] and scr[0]=='stages' and gen[2]==scr[1]
    stages=list(map(int,scr[1:]))
    assert len(stages)==4
    mode,flag={7:(2,769),8:(2,131),22:(2,769),23:(3,769)}[j]
    tally,keep,slack=P.postbulk(j)
    assert sum(tally.values())+len(keep)==stages[-1]
    codes=('moment','outside','ranks','direct','stationary','volumes','project','fan')
    row=[j,flag,mode,*stages,*[tally[k] for k in codes],len(keep),slack]
    Path('checks'+str(j)+'.txt').write_text(' '.join(map(str,row))+'\n')
    Path('remaining'+str(j)+'.txt').write_text(''.join(' '.join(map(str,(j,*r)))+'\n' for r in keep))
    print(*row,flush=True)

if __name__=='__main__':
    assert __debug__
    P.QF=np.zeros((59049,768),dtype=np.int32)
    for p in combinations_with_replacement(range(5),8):
        k=sum(9**i for i in p)
        P.QF[k,144:]=P.H.E.J(k)[:624]
    for j in map(int,sys.argv[1:]):
        collect(j)
