"""Low-rank bound and the two-fiber obstruction in corr568.md."""
from check_bal10 import arrays, even, odd, comparison, verify, wh
from check_r10pairs import Q, sq, mul, forms, gram, hr
from check_sparse16 import reconstruct

def bounds():
    rows,obj,grp,sz = comparison()
    y = arrays([*even(), *odd(0), *odd(1)])
    P = y['X']*((y['v']-2)//16%2)+y['Z']*(y['l']//16%2)
    E = y['X']*((y['u']-2+8*y['h'])//16%2)
    C = y['Z']*((y['c']-2+8*y['j'])//16%2)
    rows.extend([(obj+P,0),(-C,-20),(-E,-20),(-y['j'],-284)])
    for label,a,limit,den,mult in [
        ('minus correlation',-y['gb'],-29984,64,
         [(1,120),(3,135),(7,476),(15,138240),(16,153344),(17,23040),(18,80384),(19,57600)]),
        ('support sum',C+E,43,8388608,
         [(1,43996),(3,49152),(6,306),(7,175832),(15,50996479),(16,57263493),(18,21724344),(19,20971520)])]:
        upper=verify((rows,a,grp,sz),(den,mult))//den
        assert upper<=limit
        print(label,'upper bound',upper)
    # d<=6, using wt D>=232
    assert 32768-29984+2*(1024-2*232)+1024*8+2*1024 < 32*(1024-2*284)

def ranks():
    pairs=set()
    count=0
    for p in forms():
        count+=1
        if hr(p)<4:
            continue
        if gram(tuple(sorted(mul(sq(Q),p))))<=42:
            pairs.add((2*hr(p), 2*hr(set(p)^set(Q))))
    assert count==512 and pairs=={(8,2)}
    print('Surviving polar ranks', sorted(pairs))

def finish():
    S=[0]+[1<<i for i in range(8)]+[255]
    points=[x+256*y for x in S for y in range(4) if (x in S[:5])==(y==0)]
    assert len(points)==20
    D=reconstruct(points)
    assert D is not None
    norm=int(sum(abs(wh(1-2*D))))
    assert norm==16864<29984
    print('Reconstruction weights',sorted([int(sum(D)),1024-int(sum(D))]),'absolute sum',norm)

if __name__=='__main__':
    bounds()
    ranks()
    finish()
