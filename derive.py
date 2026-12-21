"""Second construction of the equations from physical 5 by 5 congruences.

The input is a raw ten-digit word and an omitted vertex. No imports from
the schedule or elimination code. Work with t times the shifted, normalized
matrix, so the fifth diagonal has constant term 1. Keep e through degree
two, and represent sqrt(2) by s. Unknown second-order core entries are w.
"""
from functools import lru_cache
from itertools import combinations, product
from flint import fmpq_mpoly_ctx, fmpq_poly

C = range(4)
ctx = fmpq_mpoly_ctx.get(('s','e','t') + tuple('z%d'%i for i in C)
                         + tuple('w%d'%p for p in range(10)))
S, E, T, *symbols = ctx.gens()
Z, W = symbols[:4], symbols[4:]
ONE = T**0
ZERO = 0*T
DELTA = 1-T*T
unknown = [[None]*4 for _ in C]
for x, (i,j) in zip(W, ((i,j) for i in C for j in range(i,4))):
    unknown[i][j] = unknown[j][i] = x
target = fmpq_mpoly_ctx.get(('s','t','x','y','z'))
s, t, *basis = target.gens()
zero = 0*t


def need(ok, message):
    if not ok:
        raise ValueError(message)


def jet(p):
    return (p % (E**3)) % (S**2-2)


def coeff(p, k):
    for _ in range(k):
        p = p.derivative('e')
    return p.subs({'e':0}) / (2 if k == 2 else 1)


def congruence(a, i, j, c, b):
    """Apply R on the left and R transposed on the right."""
    m = [v[:] for v in a]
    for h in range(5):
        x, y = a[i][h], a[j][h]
        m[i][h], m[j][h] = jet(c*x+b*y), jet(-b*x+c*y)
    for r in m:
        x, y = r[i], r[j]
        r[i], r[j] = jet(c*x+b*y), jet(-b*x+c*y)
    return m


def star(a, i):
    # Solve the first-order pivot equation. The signed diagonal gap of
    # the scaled matrix is -1 at order zero. The small sine starts at e*b.
    gap = coeff(a[i][i]-a[4][4], 0)
    need(gap == -1, 'star gap')
    b = coeff(a[i][4], 1)/gap
    m = congruence(a, i, 4, ONE-E**2*b*b/2, E*b)
    need(not m[i][4], 'star annihilation')
    return m


def core(a, pair, sign):
    i,j = pair
    m = congruence(a, i, j, S/2, sign*S/2)
    need(not coeff(m[i][j], 0) and not coeff(m[i][j], 1), 'large pivot')
    # For an O(e^2) input pivot an o(1) error in this angle affects
    # its own pivot block by o(e^2). The actual output is exactly zero.
    difference = -2*sign*coeff(m[i][j], 2)/T
    m[i][j] = m[j][i] = ZERO
    return m, difference


def determinant(a):
    if not a:
        return ONE
    return sum((-1)**j * v * determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j,v in enumerate(a[0]) if v)


@lru_cache(None)
def inverse_numerator(k):
    # Compute adj(I-tK) and cancel just one 1-t^2. Verify the inverse.
    a = [[int(i==j)-T*k[i][j] for j in C] for i in C]
    need(determinant(a) == DELTA**2, 'resolvent determinant')
    b = [[(-1)**(i+j)*determinant([r[:i]+r[i+1:] for r in a[:j]+a[j+1:]])
          / DELTA for j in C] for i in C]
    for i,j in product(C, repeat=2):
        need(sum(a[i][v]*b[v][j] for v in C) == (i==j)*DELTA, 'resolvent')
    return b


def residual(k, z, w, i, j):
    # Spectral value minus the full (C^2-I) coefficient. Return the
    # cleared nonunit and the involution residuals separately.
    a = [[k[v][h]+E**2*w[v][h] for h in C] for v in C]
    entry = coeff(jet(sum(a[i][v]*a[v][j] for v in C)-int(i==j)), 2)
    b = inverse_numerator(k)
    u = [sum(b[v][h]*z[h] for h in C) for v in (i,j)]
    common = -z[i]*z[j]-entry
    return jet(u[0]*u[1]+DELTA*common), jet(common)


def leading(a):
    return tuple(tuple(int(coeff(a[i][j],0)/T == 1) -
                       int(coeff(a[i][j],0)/T == -1) for j in C) for i in C)


def checked_matching(a, expected):
    k = leading(a)
    for i,j in product(C,repeat=2):
        need(coeff(a[i][j],0) == T*k[i][j] and k[i][j] == k[j][i]
             and abs(k[i][j]) == int((min(i,j),max(i,j)) in expected),
             'unexpected matching support')
    return k


def cross(a):
    return tuple(coeff(a[i][4],1)/T for i in C)


@lru_cache(None)
def template(k, pair, other, inside, after, upcoming, previous, sign, skip):
    """Generic physical calculation for one stage. Only z and t survive."""
    # At the first cut the preceding edges may be merely o(1).
    # No start residual or inside star uses them in that case.
    need(not skip or not inside, 'inside star in initial stage')
    a = [[T*(k[i][j]+E**2*unknown[i][j]) for j in C]+[T*E*Z[i]] for i in C]
    a.append([T*E*x for x in Z]+[ONE])
    checked_matching(a, upcoming)
    i,j = pair
    a, d1 = core(a, pair, sign)
    for v in inside:
        a = star(a, v)
    candidates = []
    for v in (-1,1):
        b, d2 = core(a, other, v)
        if all(not coeff(b[p][q],0) for p,q in upcoming):
            candidates.append((b,d2))
    need(len(candidates)==1, 'second sign count')
    a,d2 = candidates[0]
    end = checked_matching(a, previous)
    rows = []
    if not skip:
        y,u = other if k[i][other[0]] else other[::-1]
        l = residual(k, Z, unknown, i,y)
        r = residual(k, Z, unknown, j,u)
        # Add the two rotated pivot equations in the required orientations.
        tie = d1 + (d2 if y==other[0] else -d2)
        rows.append(tuple(jet(k[i][y]*p-k[j][u]*q+factor*tie)
                          for p,q,factor in zip(l,r,(DELTA,ONE))))
    # Only the two used edges have tracked order-two outputs. The other
    # entries get independent unknowns, since angular errors can affect them.
    w = [v[:] for v in unknown]
    for p,q in (pair,other):
        value = coeff(a[p][q],2)/T
        need(all(d<=0 for d in value.degrees()[7:]), 'unknown in reset edge')
        w[p][q] = w[q][p] = value
    h, = [v for v in other if (min(i,v),max(i,v)) in upcoming]
    rows.append(residual(end, cross(a), w, i,h))
    for v in after:
        a = star(a,v)
    need(checked_matching(a,previous) == end, 'star changed leading core')
    out = cross(a)
    for p in (*out, *(p for row in rows for p in row)):
        need(all(d <= 0 for n,d in enumerate(p.degrees()) if n==1 or n>=7),
             'uncancelled auxiliary variable')
    return end, rows, out


@lru_cache(None)
def parse(word, b):
    # Independent of schedule.read_case. Number the core in increasing order.
    vertices = sorted(set(range(5))-{b})
    edges = list(combinations(range(5),2))
    groups = []
    stars = []
    for index,digit in enumerate(word):
        p,q = edges[int(digit)]
        if b in (p,q):
            stars.append((index, vertices.index(q if p==b else p)))
        else:
            groups.append((index, (vertices.index(p),vertices.index(q))))
    need(len(groups)==6 and len(stars)==4 and groups[0][0]==0, 'event count')
    ix, v = stars[-1]
    need(ix >= 8, 'last star location')
    last = groups[-1][1] if ix==8 and v in groups[-1][1] else (v,)
    stages = []
    for l in (0,2,4):
        start,p = groups[l]
        mid,q = groups[l+1]
        stop = groups[l+2][0] if l<4 else 10
        need(set(p+q)==set(C), 'invalid core pairs')
        stages.append((p,q,tuple(v for h,v in stars if start<h<mid),
                       tuple(v for h,v in stars if mid<h<stop)))
    k = tuple(tuple(int((min(i,j),max(i,j)) in stages[1][:2]) for j in C) for i in C)
    return k, last, stages


@lru_cache(None)
def vector(k, last, rel, unit):
    if unit:
        # Intersect the signed matching eigenspace with the last-star plane.
        # A line cut out by signed coordinate identifications has a ternary basis.
        sols = [v for v in product((-1,0,1), repeat=4)
                if any(v) and v[last[0]] == (0 if len(last)==1 else rel*v[last[1]])
                and all(sum(k[i][j]*v[j] for j in C)==-v[i] for i in C)]
        need(len(sols)==2 and sols[0]==tuple(-a for a in sols[1]), 'unit line')
        return tuple(c*basis[0] for c in sols[0])
    v = list(basis)
    v.insert(last[0],zero)
    if len(last)==2:
        v[last[0]] = rel*v[last[1]]
    return tuple(v)


def derive(word, b, rel, signs, unit):
    k, last, stages = parse(word,b)
    z = vector(k,last,rel,unit)
    for l,sign in enumerate(signs):
        k,rows,out = template(k,*stages[l%3],stages[(l+1)%3][:2],
                              stages[(l-1)%3][:2],sign,l==0)
        args = (s,zero,t**0 if unit else t,*z,*([zero]*10))
        for r,(p,q) in enumerate(rows):
            # Translate physical units only at the comparison boundary.
            weight = 2**(l+int(r==len(rows)-1))
            value = ((q if unit else p).compose(*args)*weight) % (s*s-2)
            need(value.degrees()[0]<=0, 'radical at boundary')
            yield value
        z = tuple(v.compose(*args) % (s*s-2) for v in out)


def matrix(rows, degree):
    # Descending exponent triples, independent of the index tuple convention.
    powers = [(i,j,degree-i-j) for i in range(degree,-1,-1)
              for j in range(degree-i,-1,-1)]
    result = []
    for p in rows:
        coeffs = [[] for _ in powers]
        for (root,d,i,j,k),c in p.terms():
            need(root == 0 and i+j+k==degree, 'unexpected monomial')
            col = coeffs[powers.index((i,j,k))]
            col.extend([0]*(d+1-len(col)))
            col[d] = c
        result.append([fmpq_poly(col) for col in coeffs])
    return result


def compare(word, b, rel, signs, unit_rows, rows, cubics):
    for name,unit,actual in (('unit',True,unit_rows), ('quadratic',False,rows)):
        physical = list(derive(word,b,rel,signs,unit))
        need(len(physical)==9 and matrix(physical,2)==[list(r) for r in actual],
             name+' coefficient mismatch')
        if not unit:
            lifted = matrix((p*v for p in physical for v in basis),3)
            need(lifted==cubics, 'cubic coefficient mismatch')
