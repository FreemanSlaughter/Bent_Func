"""Rank inequalities for balanced_one.md. Tuples consist of half-ranks."""
from itertools import combinations_with_replacement, product, combinations

def triangle(i,j,k):
    return abs(i-j)<=k<=i+j

def valid(u,r):
    if not any(all(triangle(x,y,h) for x,y in zip(u,r)) for h in range(5)):
        return False
    for i,j in combinations(range(4),2):
        a,b=sorted(set(range(4))-{i,j})
        if not any(triangle(u[i],u[j],h) and triangle(r[i],r[j],h)
                   and triangle(u[a],r[b],h) and triangle(u[b],r[a],h)
                   for h in range(5)):
            return False
    return True

def scan(n):
    for u in combinations_with_replacement(range(5),4):
        if sum(i>=3 for i in u)!=n:continue
        if n==2 and u[0]==2:continue
        for r in product(range(5),repeat=4):
            if any(u[i]==u[i+1] and r[i]>r[i+1] for i in range(3)):continue
            if not valid(u,r):continue
            room=sum([16,32,64,128,142][j] for j in u)-33-sum([0,56,84,98,105][j] for j in r)
            z=r.count(0)
            low=sum([0,0,24,48,69][j] for j in u)
            vol=sum([24,24,0,36,60][j] for j in u)+24*z+16*max(0,u.count(2)-1)
            other=sum([36,36,24,8,20][j] for j in u)+36*z
            for name,cost in [('zero',low),('volume',vol),('other',other)]:
                if room>=cost: yield u,r,name,room,cost

if __name__=='__main__':
    one=list(scan(1))
    for row in one: print('One large phase',*row)
    assert one==[((1,2,2,3),(3,0,0,1),'zero',101,96),
                 ((2,2,2,3),(1,1,1,0),'volume',119,92),
                 ((2,2,2,3),(1,1,1,0),'other',119,116)]
    two=list(scan(2))
    for row in two: print('Two large phases and one small rank below four',*row)
    assert {row[0] for row in two}=={(1,2,3,3)}
    assert {(r,room) for u,r,name,room,cost in two}=={
        ((1,1,1,1),95), ((2,0,1,1),123), ((2,1,0,1),123), ((2,1,0,0),179)}
    assert all(name=='other' for _,_,name,room,_ in two if room==95)
    assert all(cost==120 for _,_,name,room,cost in two if room==123 and name!='other')
    for _,r,name,room,cost in two:
        if name=='other':
            assert room < min(108+36*r.count(0), 100+48*r.count(0))
