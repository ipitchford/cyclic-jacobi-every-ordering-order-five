"""Finite cyclic orders and zero propagation. Standard library only."""
from itertools import combinations, permutations, product
from math import factorial

V = range(5)
EDGES = tuple(combinations(V, 2))
DIGITS = '0123456789'
PAIR = dict(zip(DIGITS, EDGES))
LABEL = {frozenset(e): k for k, e in PAIR.items()}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def anchor(word):
    i = word.index('0')
    return word[i:] + word[:i]


def rename(p):
    return str.maketrans(DIGITS, ''.join(LABEL[frozenset((p[i], p[j]))] for i, j in EDGES))


GENERATORS = (rename([1, 0, 2, 3, 4]), rename([1, 2, 3, 4, 0]))
DISJOINT = {x+y for x, y in permutations(DIGITS, 2) if set(PAIR[x]).isdisjoint(PAIR[y])}


def orbit(w, relabel):
    first = anchor(w)
    seen = {first}
    todo = [first]
    for u in todo:
        def neighbors():
            if relabel:
                for tr in GENERATORS:
                    yield anchor(u.translate(tr))
            for j in range(9):
                if u[j:j+2] in DISJOINT:
                    v = u[:j]+u[j+1]+u[j]+u[j+2:]
                    yield anchor(v) if j == 0 else v
            if u[-1]+u[0] in DISJOINT:
                yield u[0]+u[-1]+u[1:-1]
        for v in neighbors():
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen


def serial_seeds():
    seeds = set()
    for cols in product(*(tuple(permutations(range(j))) for j in range(1, 5))):
        u = ''.join(LABEL[frozenset((i, j))] for j, col in enumerate(cols, 1) for i in col)
        seeds.update((anchor(u), anchor(u[::-1])))
    return seeds


def classify():
    """Orbit size counted on words starting at 01, then restored by factor ten."""
    seeds = serial_seeds()
    assigned = {}
    classes = {}
    for tail in permutations(DIGITS[1:]):
        w = '0'+''.join(tail)
        if w in assigned:
            continue
        group = orbit(w, True)
        require(w == min(group) and group.isdisjoint(assigned), 'class overlap')
        classes[w] = (10*len(group), int(not group.isdisjoint(seeds)))
        assigned.update(dict.fromkeys(group, w))
    require(len(assigned) == factorial(9), 'incomplete quotient')
    return {w: (*rec, assigned[anchor(w[::-1])]) for w, rec in classes.items()}


def propagate(word, side):
    # Phase k refers to the state just before the kth rotation.
    known = [set() for _ in word]
    links = []
    for k, x in enumerate(word):
        a, b = known[k], known[(k+1) % 10]
        a.add(x)
        b.add(x)
        i, j = PAIR[x]
        fixed = set(DIGITS) if ((i in side) != (j in side)) else {y for y in DIGITS if x+y in DISJOINT}
        moving = [(LABEL[frozenset((i, h))], LABEL[frozenset((j, h))])
                  for h in V if h not in (i, j)]
        links.append((a, b, fixed, moving))
    for depth in range(101):
        size = sum(map(len, known))
        for a, b, fixed, moving in links:
            both = (a | b) & fixed
            a.update(both)
            b.update(both)
            for x, y in moving:
                if (x in a or x in b) and (y in a or y in b):
                    a.update((x, y))
                    b.update((x, y))
        if sum(map(len, known)) == size:
            return set(DIGITS) - set.intersection(*known)
    raise ValueError('propagation did not stabilize')


def residual(w):
    if not propagate(w, ()):
        return 'free', ()
    missing = []
    for k in (1, 2):
        for side in combinations(V, k):
            live = propagate(w, side)
            if not live:
                continue
            require(k == 1 and all(side[0] not in PAIR[x] for x in live),
                    f'unresolved cross term {w}, {side}')
            missing.append(side[0])
    return ('four' if missing else 'split'), tuple(missing)


def read_case(w, b, u):
    require(''.join(sorted(u)) == DIGITS and anchor(u) in orbit(w, False),
            f'wrong labelled weak class {w}, {b}, {u}')
    events = [PAIR[x] for x in u]
    pos = [j for j, e in enumerate(events) if b not in e] + [10]
    require(pos[:2] == [0, 1], 'initial pair must be intact')
    stars = [sum(e)-b if b in e else None for e in events]
    stages = []
    for k in (0, 2, 4):
        i, j, h = pos[k:k+3]
        require(set(events[i]).isdisjoint(events[j]), 'not parallel')
        stages.append((events[i], events[j], stars[i+1:j], stars[j+1:h]))
    last = max(j for j in range(10) if stars[j] is not None)
    trailing = events[last+1:]
    require(len(trailing) <= 1, 'too many rotations after last star')
    zero = stars[last]
    return stages, (trailing[0] if trailing and zero in trailing[0] else (zero,))
