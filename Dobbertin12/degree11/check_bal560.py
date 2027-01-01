"""Integer comparisons for the balanced fixed-radical problem above 552."""
from pathlib import Path
import json
from check_bal10 import arrays, even, odd, comparison, verify

def cases():
    rows,obj,grp,sz=comparison()
    y=arrays([*even(),*odd(0),*odd(1)])
    P=y['X']*((y['v']-2)//16%2)+y['Z']*(y['l']//16%2)
    E=y['X']*((y['u']-2+8*y['h'])//16%2)
    C=y['Z']*((y['c']-2+8*y['j'])//16%2)
    rows.extend([(obj,0),(-E,-12),(-C,-12),(-y['j'],-280)])
    yield 'H+K', (rows,P,grp,sz),128
    rows=rows+[(P,0)]
    for b,c in [(280,20),(284,20),(288,16),(280,42)]:
        r=rows+[(-C,-c),(-y['j'],-b)]
        name='B >= %s, C >= %s, '%(b,c)
        bounds={(280,20):24,(284,20):22,(288,16):20,(280,42):18}
        yield name+'E', (r,E,grp,sz),bounds[b,c]
        if c==42:continue
        yield name+'D', (r,y['h'],grp,sz),560
        yield name+'-D', (r,-y['h'],grp,sz),-232
        yield name+'-D when E >= 16', (r+[(-E,-16)],-y['h'],grp,sz),-348
        if b==280:
            yield name+'-correlation when E >= 18', (r+[(-E,-18)],-y['gb'],grp,sz),-16864
        if b==284:
            yield name+'-D when E >= 20', (r+[(-E,-20)],-y['h'],grp,sz),-500
            yield name+'-correlation when E >= 20', (r+[(-E,-20)],-y['gb'],grp,sz),-29900

if __name__=='__main__':
    data=list(cases())
    terms=json.loads(Path(__file__).with_name("bal560.json").read_text())
    assert len(data)==len(terms)
    for (name,spec,goal),cert in zip(data,terms):
        upper=verify(spec,cert)//cert[0]
        print(name,'<=',upper)
        assert upper<goal
