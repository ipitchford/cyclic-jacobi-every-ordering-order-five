"""Prove explicit contraction bounds using only the allowed angle interval."""
import sys
sys.dont_write_bytecode = True
from schedule import DIGITS, V, LABEL, PAIR, orbit, residual
import json
from pathlib import Path
from collections import Counter


def bound(w):
    # Each occurrence of a rotated coordinate receives a distinct wire number.
    cur = dict(zip(DIGITS, range(10)))
    gates = []
    known = set()
    for e in w:
        known.add(cur[e])
        # Both sides of the pivot are bounded by the largest observed pivot.
        i, j = PAIR[e]
        for k in V:
            if k == i or k == j:
                continue
            x = LABEL[frozenset((i, k))]
            y = LABEL[frozenset((j, k))]
            a = 10+2*len(gates)
            gates.append((cur[x], cur[y], a, a+1))
            cur[x], cur[y] = a, a+1
    depth = 0
    while not all(k in known for k in range(10)):
        more = set()
        for x, y, u, v in gates:
            if (x in known or u in known) and (y in known or v in known):
                more.update((x, y, u, v))
        if more <= known:
            return None
        depth += 1
        known.update(more)
    return depth


def contraction(w):
    # A successful single-sweep witness may use a different weakly equivalent word.
    for a in sorted(orbit(w, False)):
        for j in range(10):
            cut = a[j:]+a[:j]
            d = bound(cut)
            if d is not None:
                return cut, 1, d
    for m in range(2, 205):
        d = bound(w*m)
        if d is not None:
            return w, m, d
    raise ValueError(w)


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('cases.json').read_text())
    c = Counter()
    for w, n, serial, rev, cuts in data:
        if residual(w)[0] != 'free':
            continue
        a, m, d = contraction(w)
        c[serial, m] += 1
        print(w, a, m, d)
    print(c, file=sys.stderr)
