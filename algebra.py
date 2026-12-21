"""Exact boundary equations and rank certificates over the positive reciprocal gap."""
from itertools import combinations_with_replacement, product
from collections import Counter
import flint
from flint import fmpq_poly as Poly, fmpq as Q
from schedule import require

flint.ctx.threads = 1
T = Poly([0, 1])
QUADS = tuple(combinations_with_replacement(range(3), 2))
CUBES = tuple(combinations_with_replacement(range(3), 3))
SIGNS = (1, -1)


def add(a, b, multiplier=1):
    return tuple(x + multiplier*y for x, y in zip(a, b))


def mul(a, b):
    return tuple(a[i]*b[j] if i == j else a[i]*b[j]+a[j]*b[i] for i, j in QUADS)


def plane(K, pair, sign):
    # Change from the old coordinates to (x_i+s*x_j, x_j-s*x_i).
    # This is a similarity of the ratio-scaled matrix, not a congruence.
    i, j = pair
    M = {a: dict(row) for a, row in K.items()}
    for a in K:
        M[i][a] = K[i][a]+sign*K[j][a]
        M[j][a] = K[j][a]-sign*K[i][a]
    for row in M.values():
        row[i], row[j] = (row[i]+sign*row[j])/2, (row[j]-sign*row[i])/2
    return M


def partner(K, i):
    matches = [j for j in K if K[i][j]]
    require(len(matches) == 1 and abs(K[i][matches[0]]) == 1, 'invalid matching')
    return matches[0]


def initial(stages, last, relative, unit):
    e, f = stages[1][:2]
    V = sorted(e+f)
    K = {i: {j: Q(int({i, j} in (set(e), set(f)))) for j in V} for i in V}
    # Choose a basis of the allowed initial cross vectors.
    if not unit:
        free = [j for j in V if j != last[0]]
        z = {i: tuple(Poly(int(i == j)) for j in free) for i in V}
        if len(last) == 2:
            z[last[0]] = tuple(relative*x for x in z[last[1]])
    else:
        # K z = -z. Each edge contributes one scalar before the last-star constraint.
        a, b = e
        c, d = f
        if last[0] in (c, d):
            a, b, c, d = c, d, a, b
        v = {c: 1, d: -1}
        if len(last) == 2:
            require(last[1] in v, 'unexpected dependent constraint')
            v[last[0]] = relative*v[last[1]]
            v[partner(K, last[0])] = -v[last[0]]
        else:
            v[a] = v[b] = 0
        z = {i: (Poly(v[i]), Poly(), Poly()) for i in V}
    return K, z


def equations(stages, last, relative, signs, unit):
    K, z = initial(stages, last, relative, unit)
    t = Poly(1) if unit else T
    den = Poly(1) if unit else 1-t*t

    def spectral(i, j):
        if unit:
            return tuple(-v for v in mul(z[i], z[j]))
        # (I+tK)z = r times the leading core part of the r-eigenvector
        # times (1-t^2). Clear the common denominator in C^2-I.
        def w(a):
            b = partner(K, a)
            return add(z[a], z[b], t*K[a][b])
        return add(mul(w(i), w(j)), mul(z[i], z[j]), -den)

    def star(i):
        for h in z:
            if h != i:
                z[h] = add(z[h], z[i], t*K[h][i])
        z[i] = (Poly(),)*3

    def rotate(pair, s):
        i, j = pair
        z[i], z[j] = add(z[i], z[j], s), add(z[j], z[i], -s)

    for step, s in enumerate(signs):
        first, second, inside, after = stages[step % 3]
        i, j = first
        y, u = partner(K, i), partner(K, j)
        require({y, u} == set(second), 'stage does not cross the matching')
        # Difference of the matched sums, measured before the stage.
        tied = add(tuple(K[i][y]*v for v in spectral(i, y)), spectral(j, u), -K[j][u])
        K = plane(K, first, s)
        rotate(first, s)
        # At stage l (1-based), old stores 2**l times the regenerated limit H.
        old = (Poly(),)*6
        for a in inside:
            if a in first:
                old = add(old, mul(z[i], z[j]), -t)
            else:
                tied = add(tied, mul(z[a], z[a]), (-1 if a == y else 1)*den*t)
            star(a)
        if step:
            yield tied
        # Both edges of the next stage's matching must be cleared (rigidity lemma).
        nxt = stages[(step+1) % 3][:2]
        options = [(v, plane(K, second, v)) for v in SIGNS]
        choices = [(v, A) for v, A in options
                   if all(A[e[0]][e[1]] == 0 for e in nxt)]
        require(len(choices) == 1, 'ambiguous second rotation')
        s2, K = choices[0]
        rotate(second, s2)
        # K is again unscaled. z now has an additional common factor sqrt(2).
        h = next(a for a in second if a != partner(K, i))
        require(partner(K, j) == h, 'invalid off-matching entry')
        yield add(spectral(i, h), old, -den*K[j][h])
        for a in after:
            star(a)


def cubic(rows):
    # Multiply each quadratic by each of the three unknowns.
    result = []
    for row in rows:
        for k in range(3):
            target = [Poly()]*10
            for pair, val in zip(QUADS, row):
                target[CUBES.index(tuple(sorted(pair+(k,))))] = val
            result.append(target)
    return result


def clean(p):
    # Remove only roots outside the domain t>0, t!=1.
    require(bool(p), 'zero exceptional polynomial')
    for v in (T, T-1, T+1):
        while not p % v:
            p = p / v
    return p / p.leading_coefficient()


def rank_test(rows, modulus=None):
    """Fraction-free elimination. Return every exceptional polynomial, or None on rank loss."""
    exceptions = []
    if modulus is not None:
        rows = [[x % modulus for x in r] for r in rows]
    for _ in range(len(rows[0])):
        pivot = min(((v.degree(), i, j) for i, r in enumerate(rows)
                     for j, v in enumerate(r) if v), default=None)
        if pivot is None:
            return None
        _, i, j = pivot
        a = rows[i]
        p = a[j]
        if modulus is not None:
            g = p.gcd(modulus)
            if g.degree():
                # Split the set of roots and retest from the original matrix.
                return (g, modulus/g)
        elif p.degree():
            exceptions.append(p)
        new = []
        for l, r in enumerate(rows):
            if i == l:
                continue
            if not r[j]:
                b = r[:j]+r[j+1:]
            else:
                b = [p*x-r[j]*y for m, (x, y) in enumerate(zip(r, a)) if m != j]
                if modulus is not None:
                    b = [x % modulus for x in b]
                elif any(b):
                    d = next(x for x in b if x)
                    for x in b:
                        if not d.degree():
                            break
                        d = d.gcd(x)
                    if d.degree():
                        exceptions.append(d)
                        b = [x/d for x in b]
            if any(b):
                new.append(b)
        rows = new
    return exceptions


def certify(rows, lifted=None):
    require(len(rows) == 9 and all(len(r) == 6 for r in rows), 'equation shape')
    if lifted is None:
        lifted = cubic(rows)
    degree = 2
    exc = rank_test(rows)
    if exc is None:
        degree = 3
        exc = rank_test(lifted)
    require(exc is not None, 'generic rank loss')
    pending = list(exc)
    covered = Poly(1)
    tests = 0
    for p in pending:
        g = clean(p)
        g = g / g.gcd(g.derivative())
        g = g / g.gcd(covered)
        if not g.degree():
            continue
        if all(x >= 0 for x in g):
            continue
        tests += 1
        res = rank_test(rows, g)
        if res is None:
            degree = 3
            res = rank_test(lifted, g)
        require(res is not None, f'unresolved polynomial {g}')
        if res:
            require(all(0 < v.degree() < g.degree() for v in res) and res[0]*res[1] == g,
                    'failed root split')
            pending.extend(res)
        else:
            covered *= g
    return degree, tests


def certify_case(stages, last, word, b):
    from derive import compare, parse
    labels = sorted(set(range(5))-{b})
    require(tuple(labels[x] for x in parse(word,b)[1]) == last, 'last-star disagreement')
    counts = Counter()
    for relative in SIGNS if len(last) == 2 else (1,):
        for signs in product(SIGNS, repeat=5):
            unit = list(equations(stages, last, relative, signs, True))
            require(len(unit) == 9 and any(r[0] for r in unit), 'unit gap survives')
            rows = list(equations(stages, last, relative, signs, False))
            lifted = cubic(rows)
            compare(word, b, relative, signs, unit, rows, lifted)
            degree, tests = certify(rows, lifted)
            counts['compared'] += 1
            counts[degree] += 1
            counts['moduli'] += tests
    return counts
