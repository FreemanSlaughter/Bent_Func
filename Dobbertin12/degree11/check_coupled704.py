"""Coupled high models and the odd-branch certificate in common704.md."""
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from ast import literal_eval
from check_common704 import radius_four
import nineup_check as base


def odd():
    scale,tags=json.loads(Path(__file__).with_name('nineup.json').read_text())['odd-80-1']
    ctx=('odd',172,1)
    terms=[(literal_eval(k),n)for k,n in tags.items()]
    # Count 336 extra units at each inactive point with |Y0|=4.
    for state in base.states('odd'):
        z=sum(n*base.row(k,state,ctx)[0]for k,n in terms)
        charge=336 if state[0]=='a' and abs(state[1])==4 else 0
        assert z>=scale*base.is_T(state)+charge
    b=sum(n*base.row(k,('a',0,1),ctx)[1]for k,n in terms)
    assert b<scale*704+4*336
    print('Odd branch at c=172',b,'required',scale*704+4*336)


def check(exe):
    models=Path(__file__).with_name('high704_models.txt').read_text()
    table=Counter()
    mind={}
    for i,row in enumerate(models.splitlines()):
        d,*m=map(int,row.split())
        if d!=10:continue
        t=[sum(x&a==a for a in m)for x in range(1024)]
        if i!=109:radius_four(t)
        mind[i]=310 if i==109 else 318
    out=subprocess.check_output([exe],text=True,input=models)
    seen=set()
    for line in out.splitlines():
        i,a,w,u,r=map(int,line.split())
        assert i in mind and 1<=a<1024 and (i,a) not in seen
        seen.add((i,a))
        assert u>=136 and u+4*(1+r)>=160 and r>=3
        if w%8:
            assert w%8==4
            table['odd']+=1
            continue
        assert u%8==0
        table['even']+=1
        for v in range(u,194,8):
            x=(256-v)//8
            # Four times the available e and four times the required e.
            cap=4*1664-14*mind[i]-2*((x-2)**2-x%2)
            need=12*(v+4*(1+r))
            assert need>cap,(i,a,v,need,cap)
    assert len(seen)==24*1023
    for c in range(160,170):
        # Rank-two twist. Mean x >= (256-c)/16 on four paired frequencies.
        assert 256*(3*c-509-2)+2*(224-c)**2>0
    print('High models',len(mind),'odd slopes',table['odd'],'even slopes',table['even'])


if __name__=='__main__':
    assert __debug__
    odd()
    check(sys.argv[1])
