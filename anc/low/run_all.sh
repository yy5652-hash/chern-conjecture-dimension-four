#!/bin/sh
# Runs all checks and stops at the first failure.  Usage: sh run_all.sh [python]
set -eu
cd "$(dirname "$0")"
PY="${1:-python3}"
unset PYTHONOPTIMIZE PYTHONPATH || true
"$PY" -I -B - <<'PYEOF'
import hashlib, os, sys
if not __debug__:
    sys.exit("refusing to run with optimisation switched on")
if sys.version_info < (3, 9):
    sys.exit("Python 3.9 or newer is needed")
import flint, numpy, sympy
need = {'README.md', 'run_all.sh', 'certificates.json', 'paper_formulas.py', 'check_triangle.py', 'check_box.py',
        'check_symbolic.py', 'check_examples.py', 'check_theorem1.py'}
seen = set()
for line in open('SHA256SUMS'):
    digest, name = line.split()
    if hashlib.sha256(open(name, 'rb').read()).hexdigest() != digest:
        sys.exit("checksum mismatch: " + name)
    seen.add(name)
if not need <= seen:
    sys.exit("SHA256SUMS is incomplete")
print("checksums of %d files agree" % len(seen))
PYEOF
mkdir -p run_out
for name in check_triangle check_box check_symbolic check_examples check_theorem1
do
  echo "running $name.py"
  if ! "$PY" -I -B "$name.py" > "run_out/$name.txt" 2>&1
  then
    tail -n 5 "run_out/$name.txt"
    echo "FAILED: $name.py"
    exit 1
  fi
  if ! cmp -s "run_out/$name.txt" "out/$name.txt"
  then
    echo "FAILED: the output of $name.py differs from out/$name.txt"
    exit 1
  fi
  tail -n 1 "run_out/$name.txt"
done
echo "ALL CHECKS PASSED; every output agrees with the recorded one"
