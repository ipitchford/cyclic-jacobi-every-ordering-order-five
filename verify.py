"""Read-only exact replay. Usage: python3 -B -O verify.py [cases.json [bounds.txt]]."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
from collections import Counter
import json
import cycle
import platform
import flint
from schedule import require, classify, residual, read_case, anchor, orbit
from algebra import certify_case
from bounds import bound


def check_bound(w, line):
    word, cut, m, d = line.split()
    require(word == w and m in ('1', '2') and anchor(cut) in orbit(w, False),
            f'invalid contraction word {w}')
    depth = bound(cut * int(m))
    require(depth is not None and int(d) == depth <= 20, f'invalid bound {w}')
    return int(m)


def verify(data, bounds):
    require(flint.__version__ == '0.9.0' and flint.ctx.threads == 1, 'need python-flint 0.9.0, one thread')
    print('runtime', platform.python_implementation(), platform.python_version(),
          'python-flint', flint.__version__, 'FLINT', flint.__FLINT_VERSION__,
          'threads', flint.ctx.threads, flush=True)
    cycle.check()
    print('two-sweep scalar-block cycle verified', flush=True)
    table = classify()
    require(len(data) == len(table) == 356, 'class count')
    totals, algebra = Counter(), Counter()
    tasks = []
    for row, (w, (n, serial, rev)) in zip(data, table.items()):
        require(type(row) is list and len(row) == 5 and row[:4] == [w, n, serial, rev]
                and type(row[1]) is int and type(row[2]) is int, f'census mismatch {w}')
        mode, out = residual(w)
        require(not serial or mode == 'free', 'serial failure')
        if mode == 'free':
            m = check_bound(w, bounds[totals['bounded']])
            totals['bounded'] += 1
            totals[serial, m] += 1
        label = 'serial' if serial else mode
        totals[label, 'oriented'] += 1
        totals[label, 'paired'] += int(w <= rev)
        totals[label, 'words'] += n
        cert = row[4]
        require(type(cert) is dict and set(cert) == set(map(str, out)), f'missing or extra case {w}')
        for b in out:
            tasks.append((w, b, cert[str(b)], *read_case(w, b, cert[str(b)])))
    require(totals['bounded'] == len(bounds) == 287 and totals[1, 1] == 165
            and totals[0, 1] == 107 and totals[0, 2] == 15, 'bound census')
    require(len(tasks) == 72, 'number of four-index reductions')
    for label in ('serial', 'free', 'split', 'four'):
        print(label, *(totals[label, tag] for tag in ('oriented', 'paired', 'words')), flush=True)
    expected = [(165,93,1034880), (122,69,839040), (7,4,30480), (62,34,1724400)]
    for label, record in zip(('serial','free','split','four'), expected):
        require(tuple(totals[label, tag] for tag in ('oriented','paired','words')) == record,
                'unexpected subtotals')
    require(sum(w == rev for w, (_, _, rev) in table.items()) == 44, 'self reversals')
    require(sum(len(last)==1 for _,_,_,_,last in tasks)==58, 'last-star count')
    for w, b, word, stages, last in tasks:
        try:
            algebra.update(certify_case(stages, last, word, b))
        except Exception as e:
            raise ValueError(f'failed at {w}, omitted vertex {b}: {e}') from e
    print('one sweep', totals[0, 1]+totals[1, 1], 'two sweeps', totals[0, 2])
    print('placements', len(tasks), 'quadratic', algebra[2], 'cubic', algebra[3],
          'unit', algebra[2]+algebra[3], 'moduli', algebra['moduli'])
    require(algebra[2] == 0 and algebra[3] == algebra['compared'] == 2752
            and algebra['moduli'] == 15858, 'branch or modulus count')
    print('independent coefficient comparisons', algebra['compared'], 'branches')
    print('PASS')


if __name__ == '__main__':
    if len(sys.argv) > 3:
        sys.exit('usage: python3 -B -O verify.py [cases.json [bounds.txt]]')
    path = Path(sys.argv[1]) if len(sys.argv) >= 2 else Path(__file__).with_name('cases.json')
    bounds = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).with_name('bounds.txt')
    verify(json.loads(path.read_text(encoding='utf-8')), bounds.read_text(encoding='utf-8').splitlines())
