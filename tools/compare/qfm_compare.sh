#!/bin/bash
# wqfm-tree --quartets against the wQFM v1.4 jar (github.com/Mahim1997/wQFM-2020) on the same weighted quartets.
#
# usage: tools/compare/qfm_compare.sh <wQFM-v1.4.jar> <input> <out dir> [extra wqfm-tree args, e.g. -t 4]
#
# <input> is either weighted quartets ("((a,b),(c,d)); w" lines) or gene trees; for gene trees wqfm-tree counts
# the embedded quartets and writes them (--write-quartets), and the jar reads that file, so both run on the same
# quartets. The jar needs its lib/ folder next to it. Prints SAME or DIFF <differing splits> and both run times;
# exit status 1 on DIFF. JAVA_MEM sets the jar's heap (default 6g).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
[ $# -ge 3 ] || { echo "usage: $0 <wQFM-v1.4.jar> <input> <out dir> [wqfm-tree args]" >&2; exit 2; }
jar="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; in="$2"; out="$3"; shift 3
mkdir -p "$out"
out="$(cd "$out" && pwd)"

if head -c 4000 "$in" | grep -Eq '\)\); *[0-9.eE+-]+ *$'; then
    q="$in"
    "$repo/build/wqfm-tree" --quartets -i "$in" -o "$out/cpp.tre" "$@" > "$out/cpp.log" 2>&1
else
    q="$out/quartets.wqrts"
    "$repo/build/wqfm-tree" --quartets -i "$in" -o "$out/cpp.tre" --write-quartets "$q" "$@" > "$out/cpp.log" 2>&1
fi
( cd "$out" && /usr/bin/time -p java -Xmx"${JAVA_MEM:-6g}" -jar "$jar" -i "$q" -o java.tre > java.log 2>&1 )
find "$out" -name '._*' -delete 2>/dev/null || true

python3 -I - "$here" "$out" <<'PY'
import re, sys
sys.path.insert(0, sys.argv[1])
import rf
out = sys.argv[2]
a, b = (rf.splits(rf.parse(open(f"{out}/{f}").readline())) for f in ("java.tre", "cpp.tre"))
ct = re.findall(r"([0-9.]+) s$", open(f"{out}/cpp.log").read(), re.M)
jt = re.findall(r"^real\s+([0-9.]+)", open(f"{out}/java.log").read(), re.M)
same = a[1] == b[1] and a[0] == b[0]
print(f"{'SAME' if same else 'DIFF %d' % len(a[0] ^ b[0])}\twqfm-tree {ct[-1] if ct else '?'} s\tjava {jt[-1] if jt else '?'} s")
sys.exit(0 if same else 1)
PY
