"""Auxiliary coverage audit (not part of the proof).

1. Which oriented classes contain an ordering produced by
Nazareth's Procedure P (Linear Algebra Appl. 12 (1975) 151-164, Section 2.1, pp. 154-155; Remark 2 on pp. 156-157).

Usage:  python3.14 -I -B -O coverage.py [cases.json]

Procedure P on an index set G returns the empty word if |G| = 1. Otherwise it
splits G into two blocks G1, G2, recursively orders the pairs inside G1, then
lists the cross pairs (Step C: for each member of one block, in any order, a
contiguous run pairing it with every member of the other block, in any order),
then recursively orders the pairs inside G2. Two readings are generated: the
strict one (G1, G2 consecutive blocks of the sorted index set) and the subset
one (any two-block partition, Nazareth's Remark 2). Each generated word is
mapped to its oriented class (shifts, circular exchanges of adjacent disjoint
pairs, relabellings), the equivalence used in the paper.

The script also classifies all 9! anchored words of order five independently
of schedule.py and compares class sizes with cases.json, and classifies the
order-four words.

2. Parallel orderings of order five: every word that executes the ten pairs
as five consecutive rounds of two disjoint pairs (720 words, taking the pairs
within a round in increasing order, which does not affect the class). It
reports their classes, the class of the Brent-Luk ordering printed in Luk and
Park (SIAM J. Sci. Stat. Comput. 10 (1989), Fig. 11), and that of one
circle-method schedule (six players, player 5 a dummy, the arrangement
rotated by one place per round).

It uses the standard library only and exits nonzero on any
mismatch. It is not part of the proof of the main theorem.
"""
import json
import sys
from itertools import combinations, permutations


def require(ok, msg):
    if not ok:
        raise SystemExit('FAIL ' + msg)


def setup(n):
    edges = tuple(combinations(range(n), 2))
    label = {frozenset(e): i for i, e in enumerate(edges)}
    return edges, label


def cross_lists(G1, G2):
    """All lists L from Step C (i) or (ii); pairs as frozensets."""
    out = set()
    for outer, inner in ((G1, G2), (G2, G1)):
        blocks_per = [list(permutations(inner))]
        for order in permutations(outer):
            # each outer vertex gets its own arbitrary inner order
            def rec(k, acc):
                if k == len(order):
                    out.add(tuple(acc))
                    return
                for inn in permutations(inner):
                    rec(k + 1, acc + [frozenset((order[k], j)) for j in inn])
            rec(0, [])
    return out


def proc(G, subsets, memo):
    key = (tuple(sorted(G)), subsets)
    if key in memo:
        return memo[key]
    G = sorted(G)
    if len(G) == 1:
        memo[key] = {()}
        return memo[key]
    res = set()
    splits = []
    if subsets:
        for r in range(1, len(G)):
            for A in combinations(G, r):
                B = tuple(x for x in G if x not in A)
                splits.append((A, B))
    else:
        for l in range(1, len(G)):
            splits.append((tuple(G[:l]), tuple(G[l:])))
    for A, B in splits:
        Hs, Ts, Ls = proc(A, subsets, memo), proc(B, subsets, memo), cross_lists(A, B)
        for H in Hs:
            for L in Ls:
                for T in Ts:
                    res.add(H + L + T)
    memo[key] = res
    return res


def tools(n):
    edges, label = setup(n)
    N = len(edges)
    disjoint = {(a, b) for a in range(N) for b in range(N)
                if set(edges[a]).isdisjoint(edges[b])}

    def anchor(w):
        i = w.index(0)
        return w[i:] + w[:i]

    def relabel_map(p):
        return tuple(label[frozenset((p[i], p[j]))] for i, j in edges)

    gens = [relabel_map([1, 0] + list(range(2, n))), relabel_map(list(range(1, n)) + [0])]

    def orbit(w, relabel=True):
        first = anchor(w)
        seen = {first}
        todo = [first]
        for u in todo:
            nb = []
            if relabel:
                for g in gens:
                    nb.append(anchor(tuple(g[x] for x in u)))
            for j in range(N - 1):
                if (u[j], u[j + 1]) in disjoint:
                    v = u[:j] + (u[j + 1], u[j]) + u[j + 2:]
                    nb.append(anchor(v) if j == 0 else v)
            if (u[-1], u[0]) in disjoint:
                nb.append((u[0], u[-1]) + u[1:-1])
            for v in nb:
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        return seen

    return edges, label, anchor, orbit


def classify_all(n):
    """Partition all anchored words into classes; return word->rep (rep = min of orbit)."""
    edges, label, anchor, orbit = tools(n)
    N = len(edges)
    assigned = {}
    for tail in permutations(range(1, N)):
        w = (0,) + tail
        if w in assigned:
            continue
        g = orbit(w)
        rep = min(g)
        for u in g:
            assigned[u] = rep
    return assigned


def nazareth_reps(n, subsets, assigned=None):
    edges, label, anchor, orbit = tools(n)
    words = proc(range(n), subsets, {})
    idx = [tuple(label[p] for p in w) for w in words]
    reps = {}
    for w in idx:
        a = anchor(w)
        if assigned is not None:
            reps.setdefault(assigned[a], 0)
            reps[assigned[a]] += 1
        else:
            if any(a in orbit_set for orbit_set in reps.values()):
                continue
            reps[a] = orbit(a)
    return len(words), reps


def enc(w):
    return ''.join(str(x) for x in w)


def classes_hit(n, subsets, assigned):
    edges, label, anchor, orbit = tools(n)
    words = proc(range(n), subsets, {})
    hit = {assigned[anchor(tuple(label[p] for p in w))] for w in words}
    return len(words), hit


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else 'cases.json'
    with open(path, encoding='ascii') as f:
        cases = json.load(f)
    rows = {c[0]: c for c in cases}
    # order four
    a4 = classify_all(4)
    reps4 = sorted(set(a4.values()))
    sizes4 = {enc(r): 6 * sum(1 for v in a4.values() if v == r) for r in reps4}
    require(len(reps4) == 5 and sum(sizes4.values()) == 720, 'order-four census')
    for subsets in (False, True):
        nw, hit = classes_hit(4, subsets, a4)
        missed = [enc(r) for r in reps4 if r not in hit]
        print('n=4', 'subsets' if subsets else 'strict', 'words', nw,
              'classes reached', len(hit), 'of', len(reps4), 'missed', missed,
              'size', [sizes4[m] for m in missed])
        require(len(hit) == 4 and missed == ['014235'], 'order-four coverage')
    # order five: independent census
    a5 = classify_all(5)
    reps5 = sorted(set(a5.values()))
    count = {}
    for v in a5.values():
        count[v] = count.get(v, 0) + 1
    require(len(reps5) == len(rows) == 356, 'number of oriented classes')
    for r in reps5:
        e = enc(r)
        require(e in rows and rows[e][1] == 10 * count[r], 'class size ' + e)
    print('n=5 independent census: 356 classes, sizes agree with', path)
    serial = {k for k, c in rows.items() if c[2] == 1}
    four = {k for k, c in rows.items() if c[4]}
    require(len(serial) == 165 and len(four) == 62, 'flags in cases.json')
    results = []
    for subsets in (False, True):
        nw, hit = classes_hit(5, subsets, a5)
        h = {enc(r) for r in hit}
        rev = {rows[k][3] for k in h}
        words = sum(rows[k][1] for k in h)
        line = (len(h), len(serial & h), len(h - serial), len(four & h), words, h == (h | rev))
        print('n=5', 'subsets' if subsets else 'strict', 'words', nw,
              'classes reached', line[0], 'serial', line[1], 'other', line[2],
              'four-tied', line[3], 'labelled words', line[4],
              'closed under reversal', line[5])
        results.append(h)
        require(line[:5] == (174, 165, 9, 0, 1106880) and line[5], 'order-five coverage')
    require(results[0] == results[1], 'strict and subset readings differ')
    print('outside Procedure P:', 356 - 174, 'classes,', 3628800 - 1106880, 'labelled words')
    edges, label, anchor, orbit = tools(5)
    def rep_of(pairs):
        return enc(a5[anchor(tuple(label[frozenset(p)] for p in pairs))])
    def word(pairs):
        return enc(tuple(label[frozenset(p)] for p in pairs))
    require(rep_of(list(edges)) == '0123456789', 'row-cyclic class')
    parallel = {}
    def rounds(free, seq):
        if not free:
            r = rep_of(seq)
            parallel[r] = parallel.get(r, 0) + 1
            return
        for a, b in combinations(sorted(free, key=lambda e: tuple(sorted(e))), 2):
            if not set(a) & set(b):
                rounds(free - {a, b}, seq + [tuple(sorted(a)), tuple(sorted(b))])
    rounds(frozenset(frozenset(e) for e in edges), [])
    print('parallel words', sum(parallel.values()), 'classes',
          {r: (n, 'serial' if rows[r][2] else 'four-tied' if rows[r][4] else 'other')
           for r, n in sorted(parallel.items())})
    require(parallel == {'0123456789': 120, '0124637589': 600}, 'parallel classes')
    require(rows['0124637589'][4] and rows['0124637589'][2] == 0
            and '0124637589' not in results[0], 'four-tied parallel class')
    luk_park = [(1, 2), (3, 4), (2, 4), (1, 5), (4, 5), (2, 3), (5, 3), (4, 1), (3, 1), (5, 2)]
    lp = [(a - 1, b - 1) for a, b in luk_park]
    print('Brent-Luk (Luk-Park Fig. 11) word', word(lp), 'class', rep_of(lp))
    require(rep_of(lp) == '0123456789', 'Brent-Luk class')
    arr, robin = list(range(6)), []
    for _ in range(5):
        robin += [p for p in ((arr[i], arr[5 - i]) for i in range(3)) if 5 not in p]
        arr = [arr[0], arr[-1]] + arr[1:-1]
    print('circle-method word', word(robin), 'pairs', robin, 'class', rep_of(robin))
    require(word(robin) == '6734281509' and rep_of(robin) == '0124637589', 'circle class')
    print('PASS coverage')


if __name__ == '__main__':
    main()
