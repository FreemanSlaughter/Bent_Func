"""Random-data test of the 16-digit lemma of top11_rigid.md.  This is a test, not a proof: the proof is in the note.

Samples are random balanced functions on twelve bits, normalized by sample() and digits() of
check_top11_lemmas.py (imported, not copied).  Only samples with e=0 are used.  On the ten core bits let
S_X=X0+X1 and S_Z=Z0+Z1, lambda_X=M+q, rho_X=zeta_X+M, lambda_Z=L+q, rho_Z=zeta_Z+L+q, and s16=floor(S/16) mod 2.
For every sample and both sides the script checks:

  (1) the digit formulas  S_X = 4 lambda_X + 8 rho_X  and  S_Z = 2 + 4 lambda_Z + 8 rho_Z  modulo 16, pointwise;
  (2) the numerical normal form (NNF) of S: its coefficient at I is divisible by 2^|I|, since S is the Fourier
      transform of an integer function;
  (3) the identity behind the lemma: for every I with |I|>=5 the algebraic normal form of s16 has at I the parity
      of lambda_I/4 + rho_I/2, where lambda_I and rho_I are NNF coefficients.

(4) For random affine and random quadratic functions on ten bits, the NNF coefficient at J is divisible by
2^(|J|-1) and by 2^(ceil(|J|/2)-1) respectively.

In case I of the cell (5,0), lambda is affine and rho quadratic, so by (4) both terms of (3) are even for |I|>=5,
and s16 has degree at most four.  Random samples are not in that case (there lambda is quadratic and rho quartic),
so (3) is tested in its general form.

Negative controls, each must be seen: (3) without the term rho_I/2 fails in some sample; s16 has degree above
four in some sample; the formula (1) of the X side fails on the Z side.

Run python3 check_top11_rigid_lemma.py [seed] [samples].  Needs NumPy.
"""
import sys

import numpy as np

sys.dont_write_bytecode = True
import check_top11_lemmas as L   # noqa: E402

POP = np.array([bin(i).count('1') for i in range(1024)], dtype=np.int64)


def nnf(v):
    """Integer Moebius transform: coefficients of the numerical normal form of v on ten bits."""
    c = np.asarray(v).astype(np.int64).copy()
    for i in range(10):
        c = c.reshape(-1, 2, 1 << i)
        c[:, 1, :] -= c[:, 0, :]
        c = c.reshape(-1)
    return c


def divisible(c, exps):
    return all(int(c[x]) % (1 << int(exps[x])) == 0 for x in range(1024))


def side_test(S, lam, rho, eps, seen):
    assert np.array_equal(S % 16, 2 * eps + 4 * lam + 8 * rho), '(1) digit formula'
    c = nnf(S)
    assert divisible(c, POP), '(2) NNF of the transform'
    s16 = (S >> 4) & 1
    anf = L.mobius(s16).astype(np.int64)
    cl, cr = nnf(lam), nnf(rho)
    big = POP >= 5
    assert np.all(cl[big] % 4 == 0) and np.all(cr[big] % 2 == 0), 'integrality of lambda_I/4 and rho_I/2'
    pred = ((cl // 4) + (cr // 2)) & 1
    assert np.array_equal(anf[big], pred[big]), '(3) identity for |I|>=5'
    seen['ctrl_rho'] += int(not np.array_equal(anf[big], (cl // 4)[big] & 1))
    deg = int(POP[np.nonzero(anf)[0]].max()) if anf.any() else -1
    seen['ctrl_deg'] += int(deg > 4)
    seen['maxdeg'] = max(seen['maxdeg'], deg)


def nnf_divisibility(rng, trials=200):
    bits = (np.arange(1024)[:, None] >> np.arange(10)) & 1
    need1 = np.maximum(POP - 1, 0)
    need2 = np.maximum((POP + 1) // 2 - 1, 0)
    for _ in range(trials):
        lin = rng.integers(0, 2, 10)
        aff = ((bits @ lin) + rng.integers(0, 2)) % 2
        assert divisible(nnf(aff), need1), 'affine NNF'
        quad = (bits @ lin) % 2
        for a in range(10):
            for b in range(a + 1, 10):
                if rng.integers(0, 2):
                    quad ^= bits[:, a] & bits[:, b]
        quad ^= rng.integers(0, 2)
        assert divisible(nnf(quad), need2), 'quadratic NNF'
    return trials


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2027
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    rng = np.random.default_rng(seed)
    print(f'(4) NNF divisibility of affine and quadratic functions: {nnf_divisibility(rng)} random trials each')
    seen = {'e0': 0, 'ctrl_rho': 0, 'ctrl_deg': 0, 'ctrl_x_on_z': 0, 'maxdeg': -1}
    tries = 0
    while seen['e0'] < count:
        tries += 1
        assert tries < 50 * count, 'too few samples with e=0'
        X0, X1, Z0, Z1, e = L.sample(rng)
        if e:
            continue
        q, fX, uX, M, fZ, uZ, Lz = L.digits(X0, X1, Z0, Z1, e)
        zX, zZ = fX ^ uX ^ (q & M), fZ ^ uZ ^ (q & Lz)
        SX, SZ = (X0 + X1).astype(np.int64), (Z0 + Z1).astype(np.int64)
        side_test(SX, M ^ q, zX ^ M, 0, seen)
        side_test(SZ, Lz ^ q, zZ ^ Lz ^ q, 1, seen)
        seen['ctrl_x_on_z'] += int(not np.array_equal(SZ % 16, 4 * (Lz ^ q) + 8 * (zZ ^ Lz)))
        seen['e0'] += 1
        print(f'sample {seen["e0"]}: (1), (2), (3) hold on both sides; degree of s16 so far at most {seen["maxdeg"]}',
              flush=True)
    print(f'samples with e=0: {seen["e0"]} (of {tries} drawn)')
    print(f'controls: (3) without rho fails in {seen["ctrl_rho"]} side tests, s16 has degree above four in '
          f'{seen["ctrl_deg"]}, the X formula fails on the Z side in {seen["ctrl_x_on_z"]} samples')
    assert seen['ctrl_rho'] > 0 and seen['ctrl_deg'] > 0 and seen['ctrl_x_on_z'] > 0, 'a control was not seen'
    print('all digit-lemma tests passed')


if __name__ == '__main__':
    main()
