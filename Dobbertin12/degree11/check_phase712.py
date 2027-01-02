"""Defect and correction bounds used in family712.md."""
from pathlib import Path
from collections import defaultdict
from check_full704 import X, gram
from check_high640 import wh


def read(name):
    return [list(map(int, line.split())) for line in
            Path(name + '.txt').read_text().splitlines()]


def caps(r, d):
    k = r//2
    a, b, bound = {2:(7,6,3312), 3:(161,132,78592), 4:(19,16,9472)}[k]
    p = 1024 - (1024 >> k)
    return (2*((bound-a*d)//(2*b)), 2*((3840-7*d-p//2)//12))


def record(word, w, m, extra=0, n1=False):
    dim, *terms = word
    assert dim == 11
    z = sum(((X & u) == u).astype(int) for u in terms)
    t = z & 1
    assert t.sum() == w
    assert w-max(abs(wh(t)[1:])) == 2*m
    r, h, beta, _ = gram(t, z >> 1 & 1)
    assert r in (4,6,8) and beta == 2*h-r
    b = 40 if n1 else beta + extra
    step = 4 if w == 728 and m >= 288 else 2
    d = step*((16+7*w+12*b+16*step-1)//(16*step))
    return d, r, b, w


def output(tag, group):
    d, r, b, w = min(group)
    assert len({v[1] for v in group}) == 1
    odd, even = caps(r,d)
    first = next(v for v in range(712,1000,8)
                 if 4*((16+7*v+12*(r+2)+63)//64) >= d)
    print(tag, len(group), r, w, b, d, odd, even, max(odd,even), first)


def main():
    groups = defaultdict(list)
    low = read('low712_models')
    high = read('high712_models')
    tops = read('lowodd712_tops')
    assert len(tops) == 49 and len(low) == 14 and len(high) == 2
    top = lambda z: sorted(x for x in z[1:] if x.bit_count()==3)
    assert list(map(top,tops[:6])) == list(map(top,low[6:12]))
    for j, (word, (i,w,m,t)) in enumerate(zip(
            read('lowodd712_models'), read('lowodd712_index'), strict=True)):
        assert i == j and 0 <= t < 49 and m in (256,272)
        assert w in range(712,953,16)
        groups[t].append(record(word, w, m, extra=16))
    assert sum(map(len,groups.values())) == 2353
    for i in range(49):
        output('e'+str(i), groups[i])
    for i in range(2):
        output('n'+str(i), [record(low[12+i],712,288,n1=(i==1))])
    for i in range(2):
        output('h'+str(i), [record(high[i],712,296)])
    more = read('net728_models') + read('high728_models')
    assert len(more) == 30
    for i, word in enumerate(more):
        z = sum(((X & u) == u).astype(int) for u in word[1:]) & 1
        m = (728-int(max(abs(wh(z)[1:]))))//2
        assert m >= 288
        output('q'+str(i), [record(word,728,m,extra=16 if i<20 else 0)])


if __name__ == '__main__':
    assert __debug__
    main()
