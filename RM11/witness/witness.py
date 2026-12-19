"""Direct affine-distance check for Kavut and Yucel, arXiv:0808.0684, §3.1."""
from collections import Counter

SEED = int('68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DB'
           'B75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12',16)

def table(x):
    return ((SEED >> (x & 511)) & 1) ^ ((x >> 9) & (x >> 10) & 1)

def check():
    for m,target in [(9,242),(11,996)]:
        n = 1<<m
        support = [table(x) for x in range(n)]
        freq = Counter()
        for a in range(n):
            d = sum(v ^ ((x & a).bit_count() & 1) for x,v in enumerate(support))
            freq[d]+=1
            freq[n-d]+=1
        assert min(freq)==target and sum(freq.values())==2*n
        print(m, 'variables, minimum distance', min(freq), 'peak', n-2*min(freq))
        print('distance counts',sorted(freq.items()))

if __name__=='__main__':
    check()
