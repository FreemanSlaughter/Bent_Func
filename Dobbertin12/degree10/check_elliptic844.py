"""Small exterior multiplication tables in elliptic844.md."""
from check_elliptic_one import profile

def volume(forms):
    words = {0}
    for row in forms:
        nxt = set()
        for i in range(8):
            x = 1 << i
            if x & row:
                nxt.symmetric_difference_update(a | x for a in words if not a & x)
        words = nxt
    return words

def gram(words):
    a,b,c = profile(8, words)
    return (a,b,c),4*(2*a+2*b+c)

if __name__=='__main__':
    V,W = {15},{240}
    cross = {51,60,195,204}
    assert gram(cross)==((1,8,18),144)
    for p in range(3):
        row=[]
        for q in range(min(3,4-p)+1):
            forms = ([1<<i for i in range(p)] + [16<<i for i in range(q)]
                    + [(1<<(i+p)) | (16<<(i+q)) for i in range(4-p-q)])
            ranks, floor = gram(V ^ W ^ volume(forms))
            assert ranks[:2] in ((1,7),(1,8))
            assert floor + (120,112,96)[p] >= 232
            row.append(floor)
        print('p',p,'Gram bounds by q',row)
    assert gram(V ^ W ^ {51})==((1,8,16),136)
    for a in (3,5):
        for b in (48,80):
            ranks, floor = gram(cross ^ {a | b})
            assert floor>=136
            print('Two weight-96 corrections, pair masks',a,b,'ranks',ranks,'bound',floor)
