#!/bin/sh
set -eu

usage() {
    echo "Usage: $0 [path/to/btbm-lngi/src/rust]" >&2
    exit 2
}

[ "$#" -le 1 ] || usage
if [ "$#" -eq 1 ]; then
    [ -n "$1" ] && [ -d "$1" ] || usage
    for module in types height display compare fs; do
        [ -f "$1/$module.rs" ] || usage
    done
fi

# Ignore PYTHONOPTIMIZE and fail if the interpreter itself forces -O.
here=$(python3 -B -I -S -c '
from pathlib import Path
import sys
if not __debug__:
    sys.exit("Python assertions must be enabled")
print(Path(sys.argv[1]).resolve().parent)
' "$0")

python3 -B -E -S "$here/marked_bms.py"
python3 -B -E -S "$here/check_cut.py"
# Keep a relative Rust source path relative to the caller.
python3 -B -E -S "$here/check_btbms.py" "$@"

cd "$here"
python3 -B -E -S - <<'PY'
from marked_bms import generate, order_key

start = generate(2, 2, (), bo=False)
w = generate(2, 2, ((3, ()), 0, (2, ())), bo=False)
assert order_key(w) < order_key(start)
print('generate example checked')
PY
