"""Pack or check all final candidates independently in the original coordinates.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from functools import reduce
from operator import xor
import families as F
from invariant14 import S, B, orbit, project, bits

def to_original(m):
    # Project each monomial representative from layers with pair index i
    # back to the original 14-cycle. Set bit i and bit i+7 are opposite.
    v=0
    for j in bits(m):
        a=0
        for k in bits(j):
            t=k%7
            a|=1<<(t+7*((k//7)^(t%2)))
        v^=1<<S.index(orbit(a)[0])
    return v

def pack(target,rows,folder):
    F.start_checks()
    gen=[to_original(m) for _,m in F.E.basis_cache]
    with target.open('w') as f:
        print('case Q C D orbit_mask',file=f)
        for i,row in enumerate(rows):
            lines=(folder/f'{i}.out').read_text().splitlines()
            assert len(lines)-1==int(lines[-1].split()[-1])
            for line in lines[:-1]:
                name,s=line.split()
                assert name=='candidate'
                word=F.original(row,int(s))
                mask=reduce(xor,(gen[j] for j in bits(word)),0)
                print(i,row['Q'],row['C'],row['D'],mask,file=f)

def verify(path,rows,report):
    # Each orbit truth table is independently computed by summing the
    # monomial incidence columns in invariant14.B.
    truth=[sum(((v>>j)&1)<<i for i,v in enumerate(B)) for j in range(73)]
    freq=[1,3,5,9,17,33,65,129,7,11,13,19,21,127,16383]
    lin={k:sum(((x&k).bit_count()%2)<<x for x in range(16384)) for k in freq}
    counts=Counter()
    failures=Counter()
    for r in DictReader(path.open(),delimiter=' '):
        i=int(r['case'])
        assert all(rows[i][k]==r[k] for k in 'QCD')
        mask=int(r['orbit_mask'])
        assert project(mask)==sum(int(r[k])<<t for k,t in zip('QCD',(0,3,8)))
        table=reduce(xor,(truth[j] for j in bits(mask)),0)
        assert abs(16384-2*table.bit_count())==128
        counts[i]+=1
        for k in freq:
            if abs(16384-2*(table^lin[k]).bit_count())!=128:
                failures[k]+=1
                break
        else:
            # Compute all Walsh values if none of the short tests failed.
            w=[1-2*(table>>x&1) for x in range(16384)]
            for b in range(14):
                z=1<<b
                for x in range(16384):
                    if not x&z:w[x],w[x+z]=w[x]+w[x+z],w[x]-w[x+z]
            fail=next((k for k,v in enumerate(w) if abs(v)!=128),None)
            assert fail is not None, ('bent',mask)
            failures[fail]+=1
    transcript=report.read_text().splitlines()[1:]
    assert len(transcript)==len(rows)
    for i,r in enumerate(transcript):
        cells=r.split()
        assert cells[:3]==[rows[i][k] for k in 'QCD']
        assert counts[i]==int(cells[12])
    print(len(rows),'families and',sum(counts.values()),'final candidates')
    print('First failures by frequency in original coordinates',dict(sorted(failures.items())))
    print('Bent survivors 0')

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('group',type=int,choices=(48,12))
    p.add_argument('--pack',type=Path,help='Regenerate masks from this folder of C++ outputs first')
    a=p.parse_args()
    rows=[r for r in DictReader(open('remaining.tsv'),delimiter='\t') if r['absolute_sum']==('16' if a.group==48 else '40')]
    assert len(rows)==a.group
    path=Path(f'finalists{a.group}.txt')
    if a.pack:pack(path,rows,a.pack)
    verify(path,rows,Path(f'families{a.group}.txt'))
