"""Exhaustive checks for the two examples in bent-designs.pdf.
Run with Python 3.10+ and NumPy. No randomized tests or external data.
"""
import numpy as np


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def add_rows(pivots, rows):
    """Incremental binary elimination with rows packed into Python integers."""
    for packed in np.packbits(rows, axis=1, bitorder="little"):
        row = int.from_bytes(packed.tobytes(), "little")
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]


def check_pair(n, m, q, f, phi, degree):
    """All input bits are packed little-endian. Addition is XOR."""
    N = 1 << n
    u = np.arange(N, dtype=np.int32)
    require(np.array_equal(np.sort(phi), u), "relabeling is not a permutation")
    for name, table, expected in [('q', q, 2), ('f', f, degree)]:
        require(table.shape == (N,) and table.min() >= 0 and table.max() < 1 << m,
                'invalid truth table')
        for mask in range(1, 1 << m):
            parity = np.array([(mask & i).bit_count() % 2 for i in range(1 << m)])
            bits = parity[table]
            anf = bits.copy()
            walsh = 1 - 2 * bits
            for j in range(n):
                low, high = anf.reshape(-1, 2, 1 << j).transpose(1, 0, 2)
                high ^= low
                low, high = walsh.reshape(-1, 2, 1 << j).transpose(1, 0, 2)
                low[:], high[:] = low + high, low - high
            deg = max(int(i).bit_count() for i in np.flatnonzero(anf))
            require(deg == expected, (name, mask, deg))
            require(np.all(np.abs(walsh) == 1 << (n // 2)), (name, mask, "Walsh"))
            print(f"  {name}, mask {mask}: degree {deg}, |Walsh| = {abs(walsh[0])}")
    # For graph incidence the two output labels can be arbitrary:
    # their XOR is unchanged, so checking input pairs suffices.
    pivots = {}
    for start in range(0, N, 32):
        v = u[start:start+32, None]
        rows = f[v ^ u]
        require(np.array_equal(rows, q[phi[v] ^ phi]), f"row group {start}")
        if m == 1:
            add_rows(pivots, rows)
        else:
            polar = rows ^ f[v] ^ f[u] ^ f[0]
            for i in range(m):
                add_rows(pivots, (polar >> i) & 1)
    rank = len(pivots)
    require(rank == (n+2 if m == 1 else n), ("rank", rank))
    matrix = "Support incidence" if m == 1 else "Stacked polar"
    print(f"  {matrix} rank of f = {rank}")
    print(f"  Permutation and identity verified on all {N*N:,} ordered input pairs.")


def vectorial():
    print("V.1   n=12, m=2")
    # Integers 0,1,2,3 represent 0,1,t,t+1 with t^2=t+1.
    mul = np.array([[0,0,0,0], [0,1,2,3], [0,2,3,1], [0,3,1,2]])
    u = np.arange(1 << 12, dtype=np.int32)
    a,b,c,r,s,t = [(u >> (2*i)) & 3 for i in range(6)]
    q = mul[a,r] ^ mul[b,s] ^ mul[c,t]
    f = q ^ mul[mul[r,s],t]
    phi = u ^ mul[s,t] ^ (mul[r,t] << 2) ^ (mul[r,s] << 4)
    check_pair(12, 2, q, f, phi, 3)


def boolean():
    print("V.2   n=14, m=1")
    # Bit S-1 is the coordinate indexed by subset mask S of {1,2,3,4}.
    u = np.arange(1 << 14, dtype=np.int32)
    x = {s: (u >> (s-1)) & 1 for s in range(1, 15)}
    q = np.zeros_like(u)
    for s in range(1, 8):
        q ^= x[s] & x[15 ^ s]
    f = q ^ (x[1] & x[2] & x[4] & x[8])
    for i in (1,2,4,8):
        for j in (1,2,4,8):
            if i < j:
                f ^= x[i] & x[j] & x[15 ^ i ^ j]
    # Independently construct the triangular permutation via partition recursion.
    # The block b containing the least element of S is unique.
    p = {0: np.ones_like(u)}
    phi = np.zeros_like(u)
    for s in range(1, 15):
        p[s] = np.zeros_like(u)
        for b in range(1, s+1):
            if (s & b) == b and b & (s & -s):
                p[s] ^= x[b] & p[s ^ b]
        phi ^= p[s] << (s-1)
    check_pair(14, 1, q, f, phi, 4)


if __name__ == "__main__":
    vectorial()
    boolean()
