"""Cross-check the stored classification, exclusions and remaining work.
This consistency check does not replay the mathematical search.
"""
from collections import Counter
from pathlib import Path
from census704 import models
from summarize_full704 import summary

here=Path(__file__).resolve().parent
def rows(file):
    return (here/file).read_text().splitlines()

def report():
    assert __debug__
    labels={tag:d for tag,(d,_) in models()}
    joint={tag:(int(m),int(d)) for tag,m,d in
           (row.split() for row in rows('census704_checks.txt')[3:-10])}
    assert {k:d for k,(_,d) in joint.items()}==labels
    assert len(labels)==692
    ranks={row.split()[0] for row in rows('rank704_checks.txt')}
    assert ranks=={k for k,d in labels.items() if d==9 and k[0] in 'bh'}
    assert sum(int(row.split()[3])==0 for row in rows('rank704_checks.txt'))==202
    assert rows('exceptional704_checks.txt')[-1]=='phase totals 101972 333 1014984'
    a,b=rows('even704_checks.txt')[-2:]
    even={'h'+i for i in a.split()[3:]}
    only={'h'+i for i in b.split()[3:]}
    assert len(even)==6 and len(only)==18 and not even&only
    assert even|only=={k for k,d in labels.items()if k[0]=='h' and d==10}
    sums=[sum(col) for col in zip(*[list(map(int,r.split()))for r in rows('phase_tri704_checks.txt')])]
    assert sums[1:]==[119132362,105936798,98295,70969,27281,36,9]
    status=Counter()
    left=['model m d remaining']
    for key,d in labels.items():
        m,_=joint[key]
        if key.startswith('p'):result='pencil'
        elif key.startswith('t'):result='triples'
        elif d<=8:result='period'
        elif key in ranks:result='nine'
        elif key in even:result='even'
        else:
            if key in only:result='P512'
            elif d==10:result='coupled'
            else:
                assert d==11
                result='full'
            left.append(f'{key} {m} {d} {result}')
        status[result]+=1
    assert status==dict(pencil=149,triples=65,period=95,nine=221,even=6,
                        P512=18,coupled=109,full=29)
    print(status)
    assert left==rows('previous704.txt')
    assert rows('dc704_checks.txt')[-2].startswith('boundary 109 cores, 111507 slopes,')
    assert rows('factorbound704_checks.txt')[-1]=='No surviving aligned parameters.'
    left=[left[0]]+[line for line in left[1:] if line.endswith(' full')]
    assert len(left)==30 and len(labels)-len(left)+1==663
    assert left==rows('full704_models.txt')
    full, totals=summary()
    assert list(full)==[line.split()[0] for line in left[1:]]
    assert totals==[693739061,49834,5432]
    assert sum(status.values())==len(labels)
    print('Final 29 exclusions cover 27 boundary and two high models.')
    print(len(labels),'excluded and 0 remaining')
    return left[:1]

if __name__=='__main__':
    assert __debug__
    assert report()==rows('remaining704.txt')
