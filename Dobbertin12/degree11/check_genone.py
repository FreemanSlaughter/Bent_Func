"""Moment comparison when the radical differences of F,J are 1,0."""

def patterns(w):
    b = w // 2
    budget = 64704 - 112*w
    rows = []
    # The error set costs at least 12 units of 128.
    for e in range(12, (budget-12*128)//64+1, 2):
        increments = 2*e + 128 - b//2
        if increments < 0:
            continue
        # e <= 49. For S above baseline list S and excess charge / 128.
        vals = [(14,2), (22,1), (30,0), (38,1), (46,2)]
        def go(i, need, room, sq, hist):
            if i == len(vals):
                if need or sq % 1024:
                    return
                m = 2*e - sq//1024
                if m < 12 or m > e or (e-m) % 2:
                    return
                a,b,c,d,f = hist
                if a+b+d+f < 12:
                    return
                rows.append((e, m, tuple(hist)))
                return
            x, extra = vals[i]
            base = -2 if x%16==14 else 6
            step = (x-base)//16
            cap = 0 if e < x else need//step
            if extra:
                cap = min(cap, room//extra)
            for n in range(cap+1):
                go(i+1, need-n*step, room-n*extra, sq+n*(x*x-base*base), hist+[n])
        go(0, increments, (budget-64*e)//128, 4096+32*b, [])
    return rows

if __name__ == '__main__':
    for w in range(536,577,8):
        rows = patterns(w)
        print(w, len(rows), 'moment records')
        assert len(rows) == (55 if w==536 else 0)
        counts = [0]*4
        for e,m,(a,b,c,d,f) in rows:
            if a+b+d+f == 12 and 14*a+22*b+38*d+46*f > 2*e+8*(12+(e-m)//2):
                counts[0] += 1
                continue
            if e%8 == 6 and (a,b,c,d,f)[(e-14)//8] > 1:
                counts[1] += 1
                continue
            assert e<=42
            h = c+d+f
            if h>32:
                counts[2] += 1
                continue
            assert 2*10*(h-16) > (e-30)*c+(e-38)*d+(e-46)*f
            counts[3] += 1
        if rows:
            print('excluded in order', *counts)
