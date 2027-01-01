"""All ranks for a cubic word with a linear factor and weight at least 512."""
from check_cubicfactor import pair, low, zeroes, budget, light


def candidates():
    # Distinct section polars have distinct divided squares if i>=3.
    for i in range(6):
        for j in range(i+1):
            for meet in range(1 + int(i==j==4)):
                p, upper = budget(i,j,meet)
                base = 225
                limit = (8*upper-p*base)*4//(3*p)
                for a in range(0,limit+1,4):
                    if not low(a):
                        continue
                    vals = [[x for x in range(0,limit-a+1,4)
                             if low(x) and pair(r,a,x)] for r in (i,j)]
                    for d in vals[0]:
                        for e in vals[1]:
                            if d+e>limit-a:
                                break
                            if i==j and d>e:
                                continue
                            z = zeroes(i,d)+zeroes(j,e)
                            if p*(4*base+3*a)+8*(3*(d+e)+4*z)>32*upper:
                                continue
                            if i>=3 and d+e==0:
                                continue
                            yield i,j,meet,a,d,e,z


if __name__=='__main__':
    rows=list(candidates())
    print('Factored T at weight at least 512',rows)
    assert rows==[(4,4,0,160,64,64,30),(4,4,0,184,0,64,55)]
    _,_,_,a,d,e,z=rows[0]
    assert light(a,d) and light(a,e)
    eta=2*(480-225-3*(a+d+e)//4-z)
    assert 56*eta < 1536-3*(d+e)-4*z+3*(d+e)
    print('Coset inequality',56*eta,'below',1536-4*z)
