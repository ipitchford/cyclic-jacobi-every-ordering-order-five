"""Exact two-sweep counterexample for rotations allowed at scalar blocks.
Each entry is reduced modulo s^2 - 2.
"""
from itertools import product

WORD = ((1,2), (3,4), (1,3), (2,4), (1,4), (2,3))
SIGNS = ((-1,1,-1,1,-1,1), (-1,-1,-1,-1,1,1))


def check(signs=SIGNS, verbose=False):
    # Use Q[s]/(s^2-2), working with actual matrices, without rescaling.
    from flint import fmpq_poly as P
    root = P([0, 1])
    g = root**2 - 2
    a = [[P(int(abs(i-j) == 2)) for j in range(4)] for i in range(4)]
    start = [r[:] for r in a]
    if len(signs) != 2 or any(len(s) != 6 for s in signs):
        raise ValueError('angle count')
    for k, ((v, w), sign) in enumerate(zip(WORD*2, signs[0]+signs[1]), 1):
        i, j = v-1, w-1
        if sign not in (-1, 1) or a[i][j] or a[i][i] != a[j][j]:
            raise ValueError(f'expected a scalar pivot at step {k}')
        r = [[P(int(p == q)) for q in range(4)] for p in range(4)]
        r[i][i] = r[j][j] = root/2
        r[i][j], r[j][i] = sign*root/2, -sign*root/2
        a = [[sum(r[u][p]*a[p][q]*r[h][q] for p, q in product(range(4), repeat=2)) % g
              for h in range(4)] for u in range(4)]
        energy = sum(a[u][h]**2 for u in range(4) for h in range(u+1, 4)) % g
        if a[i][j] or energy != 2 or any(a[u][u] for u in range(4)):
            raise ValueError('annihilation or energy failed')
        if verbose and k % 2 == 0:
            print(k, [(u+1,h+1,str(a[u][h])) for u in range(4)
                      for h in range(u+1, 4) if a[u][h]])
        if k == 6 and a == start:
            raise ValueError('unexpected single-sweep return')
    if a != start:
        raise ValueError('two-sweep return failed')


if __name__ == '__main__':
    check(verbose=True)
    print('PASS cycle')
