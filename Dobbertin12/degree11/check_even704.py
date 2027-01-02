"""The last all-even spectral case on the high ten-coordinate models."""
from collections import Counter
from pathlib import Path
from subprocess import check_output
import sys

def main(ranks, flats):
    rows=Path(__file__).with_name('high704_models.txt').read_text().splitlines()
    tags=set()
    for i,line in enumerate(rows):
        d,*m=map(int,line.split())
        if d==10:
            tags.add(i)
            data=' '.join(map(str,[d,len(m)]+m))+'\n'
            assert not check_output([flats],input=data,text=True)
    assert len(tags)==24
    print('No seven-flat with at most 28 inactive points in',len(tags),'models')
    for k in range(3):
        # Evaluate the minimum over the individual even magnitudes in a twist.
        values=[768+(1<<(2*k))*(x*x-2*x)-24*(1<<k)*x for x in range(0,34,2)]
        print('polar rank',2*k,'minimum',min(values))
        assert min(values)==[600,576,512][k]
    odd=Counter()
    lines=check_output([ranks],input='\n'.join(rows)+'\n',text=True).splitlines()
    assert len(lines)==24*1023
    for row in lines:
        i,a,w,mu,r=map(int,row.split())
        assert i in tags and mu>=136 and r>=3
        if w%8:odd[i]+=1
        else:
            assert mu+4*(1+r)>=160
            assert 600+12*(1+r)>(680 if i==109 else 640)
    assert set(odd.values())=={512}
    print('zero third power',*sorted(tags-set(odd)))
    print('remaining with P=512',*sorted(odd))

if __name__=='__main__':
    assert __debug__
    main(*sys.argv[1:])
