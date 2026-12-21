"""Reject bad certificates and singular test families. All mutations are in memory."""
import sys
sys.dont_write_bytecode = True
import json
from pathlib import Path
from copy import deepcopy
from verify import verify, check_bound
from schedule import require, read_case
from algebra import certify, certify_case, T, Poly, equations, cubic
from derive import compare
from cycle import check, SIGNS


def reject(name, reason, fn, *args):
    try:
        fn(*args)
    except ValueError as exc:
        require(reason in str(exc), f'{name} failed for a different reason: {exc}')
        print('REJECT', name)
        return
    raise RuntimeError(f'accepted faulty input: {name}')


def main():
    here = Path(__file__).parent
    data = json.loads((here/'cases.json').read_text())
    bounds = (here/'bounds.txt').read_text().splitlines()
    reject('truncated census', 'class count', verify, data[:-1], bounds)
    bad = deepcopy(data)
    bad[0][1] += 10
    reject('inflated class', 'census mismatch', verify, bad, bounds)
    bad = deepcopy(data)
    row = next(r for r in bad if r[4])
    b, cut = row[4].popitem()
    reject('omitted singleton', 'missing or extra case', verify, bad, bounds)
    reject('wrong weak class', 'wrong labelled', read_case, row[0], int(b), data[0][0])
    w, a, m, d = bounds[0].split()
    reject('smaller exponent', 'invalid bound', check_bound, w, f'{w} {a} {m} {int(d)-1}')
    # Leave the first basis direction unconstrained exactly at t = sqrt(2).
    zeros = [Poly() for _ in range(6)]
    rows = [zeros[:] for _ in range(9)]
    for i in range(6):
        rows[i][i] = Poly(1)
    rows[0][0] = (T*T-2)**2
    reject('positive irrational exceptional gap', 'unresolved polynomial', certify, rows)
    rows[0][0] = Poly()
    reject('free square monomial', 'generic rank loss', certify, rows)
    rows[0][0] = (T-1)**2*T*(T+1)
    certify(rows)
    reject('wrong angle cycle', 'scalar pivot', check, ((1,)+SIGNS[0][1:],SIGNS[1]))
    word, b = '9423587601', 0
    stages, last = read_case('0123458679', b, word)
    signs = (1, -1, 1, -1, 1)
    args = word, b, 1, signs
    unit, original = [list(equations(stages,last,1,signs,u)) for u in (True,False)]
    matrices = [list(map(list, m)) for m in (unit,original,cubic(original))]
    compare(*args, *matrices)
    for ix,name in enumerate(('unit', 'quadratic', 'cubic')):
        m = matrices[ix]
        save = m[-1][-1]
        m[-1][-1] = save + (1 if ix==0 else T**19)
        reject(name+' coefficient', name+' coefficient mismatch', compare, *args, *matrices)
        m[-1][-1] = save
    # A legal but insufficient cut for the unit-gap branch of oriented class 286.
    word = '0124568379'
    from schedule import orbit
    for u in sorted(orbit(word, False)):
        for j in range(10):
            v = u[j:]+u[:j]
            try:
                stages, last = read_case(word, 1, v)
            except ValueError:
                continue
            if not any(r[0] for r in equations(stages, last, 1, (1,)*5, True)):
                reject('insufficient unit-gap cut '+v, 'unit gap survives', certify_case, stages, last, v, 1)
                print('PASS')
                return
    raise ValueError('unit negative control missing')


if __name__ == '__main__':
    main()
