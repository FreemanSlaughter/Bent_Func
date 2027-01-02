"""Check all defect comparisons and print sufficient thresholds across weights."""
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(file):
    for line in (HERE / file).read_text().splitlines():
        yield line.split()


# Lower bounds on b from boundary_ff704, b210_ff704 and h80_ff704.
fibres = {'b102':48, 'b177':64, 'b181':52, 'b265':48, 'b312':52,
          'h80':48, 'b210':48}


def summary():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    runs = {}
    totals = [0, 0, 0]
    for t,mode,d,n,first,second,last in rows('full704_runs.txt'):
        assert t not in runs and mode in ('quick', 'default', 'large', 'dynamic')
        d,n,first,second = map(int, [d,n,first,second])
        assert d%2==0 and d>=310 and n>0 and n>=first>=second>=0
        assert (last=='-')==(second==0)
        stop = d if not second else int(last)+2
        assert stop%2==0 and stop>=d+2*bool(second)
        runs[t] = stop
        totals = [a+b for a,b in zip(totals,[n,first,second])]
    assert len(runs)==28
    runs['b323'] = runs['b190']  # permutation checked in check_full704.py
    extra={k:(int(w),int(d)) for k,w,d in rows('more704_limits.txt')}
    assert len(extra)==13
    out = {}
    for t,*rest in rows('full704_inputs.txt'):
        r,h,beta,cuts,b,d = map(int,rest)
        assert d==2*((1236+3*b+7)//8)
        assert b==beta+16*bool(cuts)+2*(t in ('b190','b280'))
        floor=max(b, fibres.get(t,0))
        d=2*((1236+3*floor+7)//8)
        # For b210 the subsequent phase analysis is uniform for D >= 346.
        stop = 346 if t=='b210' else runs[t]
        assert d>=stop, (t,d,stop)
        # Use only the third divided power after changing the lower terms.
        basic = r+2 if r else 0
        weight = next(w for w in range(704,953,8)
                      if 16+7*w+12*basic>16*(stop-2))
        if t in extra:
            limit,threshold=extra[t]
            assert limit>=weight and threshold==stop
            weight=704
        # Separate proofs in b190_fl704, fl704, b210_fp704 and uniform_fl704.
        if t in ('b190','b323','b279','b210','b362','b363','h101'):
            weight=704
        assert t not in out
        out[t]=(floor,d,stop,weight)
    assert set(out)==set(runs)
    assert sum(x[3]==704 for x in out.values())==20
    return out,totals


if __name__=='__main__':
    results, totals = summary()
    print('model b_min D_min D_excluded uniform_from')
    for tag, data in results.items():
        print(tag,*data)
    print('phase totals',*totals)
