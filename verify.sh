#!/bin/sh
set -eu
if [ "$#" != 1 ]; then echo 'usage: ./verify.sh quick|full' >&2; exit 2; fi
case "$1" in quick|full) ;; *) echo 'usage: ./verify.sh quick|full' >&2; exit 2 ;; esac
CDPATH='' cd -P "$(dirname "$0")"
py=${PYTHON:-python3.14}
"$py" -I -B -O -c '
from pathlib import Path
from hashlib import sha256
items = set("""README.md AI_INDEX.md LICENSE.md .python-version requirements.txt paper.tex paper.pdf
             cases.json bounds.txt verify.sh verify.py schedule.py algebra.py
             bounds.py cycle.py derive.py negative_controls.py coverage.py""".split())
for line in Path("SHA256SUMS").read_text("ascii").splitlines():
    digest, name = line.split("  ")
    if name not in items:
        raise SystemExit("unexpected or repeated manifest entry " + name)
    items.remove(name)
    f = Path(name)
    if f.is_symlink() or not f.is_file() or sha256(f.read_bytes()).hexdigest() != digest:
        raise SystemExit("digest or file type mismatch " + name)
if items:
    raise SystemExit("manifest incomplete " + str(sorted(items)))
print("SHA256SUMS verified")
'
"$py" -E -B -O verify.py
if [ "$1" = full ]; then
    "$py" -E -B -O negative_controls.py
    "$py" -I -B -O coverage.py cases.json
fi
echo "PASS $1"
