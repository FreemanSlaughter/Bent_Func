"""Rule out wt V >= 192, wt P >= 216 and U=0. See j8heavy.md."""
from j8base import *

def cases():
    r=[(-tv,-192),(-P,-216),(t['DPX'],0)]
    yield r,tv,250
    yield r+[(W,0)],P,244
    yield r+[(W,128),(-W,-128),(-P,-252)],W*(1-M),64

def run():
    # Costs of changing a minimum y section, allowing any affine part.
    assert b[:256].sum()==46
    signed=wh(1-2*b)[:256]//4
    twisted=wh((1-2*b)*(1-2*L))[:256]//4
    assert signed[0]==164 and abs(signed[1:]).max()==28
    assert abs(twisted).max()==68
    certs=[[24576, [[1, 64], [3, 64], [11, 32768], [15, 3072], [20, 199], [22, 199], [24, 256], [28, 4096], [38, 512]]],
           [1536, [[1, 7], [3, 8], [10, 1], [11, 3840], [20, 32], [23, 4], [28, 1792], [30, 1280], [32, 1280], [53, 1536], [55, 192], [56, 1536]]],
           [3072, [[1, 7], [3, 8], [10, 1], [11, 3840], [14, 1792], [20, 32], [23, 4], [31, 512], [33, 512], [53, 1536], [55, 192], [56, 1536], [58, 1536]]]]
    assert len(certs)==len(list(cases()))
    for (r,obj,lim),cert in zip(cases(),certs):
        h=verify((rows+r,obj,Z,[1024,1024]),cert)
        assert h<cert[0]*lim
        print("upper bound",h//cert[0],"threshold",lim)

if __name__=='__main__':
    run()
