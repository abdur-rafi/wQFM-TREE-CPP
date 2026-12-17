#!/usr/bin/env bash
# Correctness checks; each step exits non-zero on any mismatch.
#  1. BruteCheck:    Java score and gains (real + dummy taxa, after swaps) vs explicit quartet enumeration
#  2. CompressCheck: collapsing single-dummy subtrees preserves the score exactly; Phase0Stats counts are right
#  3. compare.sh:    C++ prototype vs Java on random incomplete gene trees with polytomies (bit-identical)
#  4. brute_check:   C++ scorer (score, real and dummy gains, swaps, scores along a sequence of moves) vs explicit
#                    quartet enumeration;
#                    also the weighted scorer (support and hybrid weights, a missing support as 0, 1 or 0.3)
#  5. validate.sh:   full search, C++ replay of a Java trace: same tree, every score and gain within 1e-9
#  6. threads:       byte-identical output with 1 and 4 threads, and with the initial-bipartition candidates scored
#                    through moves or as a batch (--init-moves on / off), unweighted and with hybrid weights (the
#                    search trees with random supports and lengths)
#  7. consensus:     built-in greedy consensus equals PAUP's on the repo's 11-taxon example
# GDL mode (wQFM-GDL-T; needs the wQFM-GDL repository, WQFM_GDL_DIR, default ../../wQFM-GDL):
#  8. gdl_brute_check: GDL scorer (score, gains, swaps, batches; = Scorer on complete single-copy trees) vs explicit
#                      enumeration of speciation-driven quartet classes with locus-aware weights; threaded level-parallel
#                      DAG passes bitwise equal to the serial ones
#  9. gdl_prep_check:  polytomy resolution, DISCO rooting and decomposition equal DendroPy + disco.py on S25
#                      (skipped unless $GDL_PYTHON, default python3, can import dendropy and treeswift)
# 10. Java parity:     every subproblem's score and gains, and the final tree, equal the Java wQFM-GDL with the
#                      tripartition key fixed (build/gdl-java-fixed) on S25
# 11. GDL threads:     byte-identical output with 1 and 4 threads, and with --init-moves on / off
# 12. wgdl_brute_check: class-mean weighted GDL scorer (score, gains, swaps, batches, move sequences, 1 vs 3 threads) vs explicit
#                      enumeration of every member gene quartet; = GdlScorer with supports 1 and lengths 0; = WScorer on
#                      complete single-copy trees; both children set up from the parent's kept anchors (setup_child)
# 13. weighted GDL threads: byte-identical output with 1 and 4 threads, and with --init-moves on / off (S25, --weight hybrid)
set -euo pipefail

HERE="$(cd "$(dirname "$0")/.." && pwd)"
B="$HERE/build"
mkdir -p "$B/tmp"
quiet() { grep -v -E '^(taxon count|Gene trees count|total internal nodes|unique partitions)' || true; }

echo "== C++ scorer vs brute force (incl. subproblems with no real taxa)"
"$B/brute_check" 1 300
"$B/brute_check" 2 300
echo "== weighted C++ scorer vs brute force (support, hybrid)"
"$B/brute_check" 3 300 1 0 1
"$B/brute_check" 4 300 1 0 3 5
echo "== BruteCheck (Java scorer)"
java -cp "$B/java-ref/classes" BruteCheck 1 300 "$B/tmp" | quiet
echo "== CompressCheck"
java -cp "$B/java-ref/classes" CompressCheck 11 300 "$B/tmp" | quiet

echo "== C++ vs Java (incomplete trees with polytomies)"
python3 - "$B/tmp/inc_poly.tre" <<'EOF'
import random, sys
rnd = random.Random(7)
n, k = 60, 40
def rtree(labels):
    parts = list(labels)
    rnd.shuffle(parts)
    while len(parts) > 3:
        m = 3 if rnd.random() < 0.25 and len(parts) > 4 else 2
        kids = [parts.pop(rnd.randrange(len(parts))) for _ in range(m)]
        parts.append('(' + ','.join(kids) + ')')
    return '(' + ','.join(parts) + ');'
with open(sys.argv[1], 'w') as f:
    labels = [f't{i}' for i in range(n)]
    f.write(rtree(labels) + '\n')                      # one complete tree so every taxon appears
    for _ in range(k - 1):
        f.write(rtree([t for t in labels if rnd.random() > 0.15]) + '\n')
EOF
"$HERE/tools/compare/compare.sh" "$B/tmp/inc_poly.tre" "$B/tmp/compare" 4 | grep -E 'identical|RESULT'
echo "== full search: Java trace vs C++ replay (incomplete gene trees with polytomies)"
(cd "$HERE" && python3 tools/sim/gen_only.py 40 40 6 5 "$B/tmp/search.tre" --missing 0.15 --collapse 0.25 --species "$B/tmp/search.sp.tre" > /dev/null)
"$HERE/tools/compare/validate.sh" "$B/tmp/search.tre" "$B/tmp/search.sp.tre" "$B/tmp/validate" | grep -E 'RF|RESULT'
echo "== threads: identical tree with 1 and 4 threads"
"$B/wqfm-tree" -i "$B/tmp/search.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/t1.tre" -t 1 2> /dev/null
"$B/wqfm-tree" -i "$B/tmp/search.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/t4.tre" -t 4 2> /dev/null
cmp "$B/tmp/t1.tre" "$B/tmp/t4.tre" && echo "identical"
echo "== initial bipartitions: identical tree with the candidates scored through moves and as a batch"
"$B/wqfm-tree" -i "$B/tmp/search.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/m_on.tre" --init-moves on 2> /dev/null
"$B/wqfm-tree" -i "$B/tmp/search.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/m_off.tre" --init-moves off 2> /dev/null
cmp "$B/tmp/m_on.tre" "$B/tmp/m_off.tre" && echo "identical"
echo "== the same with hybrid weights (random supports and lengths)"
python3 -I - "$B/tmp/search.tre" "$B/tmp/search.w.tre" <<'EOF'
import random, re, sys
random.seed(7)
out = []
for line in open(sys.argv[1]):
    body = line.strip().rstrip(";")
    if not body:
        continue
    body = re.sub(r"([A-Za-z0-9_]+)(?=[,)])", lambda m: f"{m.group(1)}:{random.uniform(0.01, 0.5):.4f}", body)
    body = re.sub(r"\)(?=[,)])", lambda m: f"){random.uniform(0, 1):.3f}:{random.uniform(0.01, 0.5):.4f}", body)
    out.append(body + ";")
open(sys.argv[2], "w").write("\n".join(out) + "\n")
EOF
"$B/wqfm-tree" -i "$B/tmp/search.w.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/mw_on.tre" --weight hybrid --init-moves on 2> /dev/null
"$B/wqfm-tree" -i "$B/tmp/search.w.tre" -c "$B/tmp/search.sp.tre" -o "$B/tmp/mw_off.tre" --weight hybrid --init-moves off 2> /dev/null
cmp "$B/tmp/mw_on.tre" "$B/tmp/mw_off.tre" && echo "identical"
echo "== built-in greedy consensus vs PAUP (11-taxon example in ../input)"
"$B/wqfm-tree" -i "$HERE/../input/gtree_11tax_est_5genes_R1.tre-cleaned" -o "$B/tmp/c11.tre" --write-consensus "$B/tmp/c11.cons" 2> /dev/null
python3 -I "$HERE/tools/compare/rf.py" "$HERE/../input/gtree_11tax_est_5genes_R1.tre-cleaned-cons.greedy.tree" "$B/tmp/c11.cons"
G="${WQFM_GDL_DIR:-$HERE/../../wQFM-GDL}"
echo "== GDL scorer vs brute force (speciation-driven quartet classes, locus-aware weights)"
"$B/gdl_brute_check" 1 400
"$B/gdl_brute_check" 2 400
echo "== weighted GDL scorer (class-mean) vs brute force"
"$B/wgdl_brute_check" 1 300
"$B/wgdl_brute_check" 2 300
S25="$G/testData/S25_genetrees.newick"
PY="${GDL_PYTHON:-python3}"
if "$PY" -c 'import dendropy, treeswift' 2> /dev/null; then
    echo "== GDL preprocessing vs DendroPy + DISCO (S25)"
    T="$B/tmp/gdlref"
    mkdir -p "$T"
    "$PY" "$G/scripts/uniquify_leaves.py" "$S25" "$T/u.tre" > /dev/null
    "$PY" "$G/scripts/treeCleaner.py" < "$T/u.tre" > "$T/c.tre"
    "$PY" "$G/scripts/arb_resolve_polytomies.py" "$T/c.tre" > /dev/null 2>&1
    "$PY" "$G/scripts/treeCleaner.py" < "$T/c.tre.resolved" > "$T/r.tre"
    "$PY" "$G/scripts/disco.py" -i "$T/r.tre" -o "$T/rooted.tre" -d _ --no-decomp 2> /dev/null
    "$PY" "$G/scripts/disco.py" -i "$T/r.tre" -o "$T/decomp.tre" -d _ 2> /dev/null
    "$PY" "$G/scripts/treeCleaner.py" < "$T/rooted.tre" > "$T/rooted-c.tre"
    "$PY" "$G/scripts/treeCleaner.py" < "$T/decomp.tre" > "$T/decomp-c.tre"
    "$B/gdl_prep_check" "$T/u.tre" --delim _ --resolved "$T/r.tre" --rooted "$T/rooted-c.tre" --decomp "$T/decomp-c.tre"
else
    echo "== GDL preprocessing vs DendroPy + DISCO: skipped ($PY lacks dendropy or treeswift; set GDL_PYTHON)"
fi
echo "== GDL: C++ vs Java wQFM-GDL with the tripartition key fixed (S25)"
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25.tre" --write-rooted "$B/tmp/s25.rooted" --write-consensus "$B/tmp/s25.cons" --quiet 2> /dev/null
java -Dgdl.dump="$B/tmp/s25.dump" -Dgdl.dumpmax=1000 -cp "$B/gdl-java-fixed/classes" src.Main "$B/tmp/s25.rooted" \
    "$B/tmp/s25.cons" "$B/tmp/s25.java.tre" > /dev/null
"$B/gdl_java_check" "$B/tmp/s25.rooted" "$B/tmp/s25.dump" | tail -1
python3 -I "$HERE/tools/compare/rf.py" "$B/tmp/s25.java.tre" "$B/tmp/s25.tre"
echo "== GDL threads: identical tree with 1 and 4 threads (S25)"
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25t4.tre" -t 4 --quiet 2> /dev/null
cmp "$B/tmp/s25.tre" "$B/tmp/s25t4.tre" && echo "identical"
echo "== GDL: identical tree with the initial bipartitions scored through moves and as a batch (S25)"
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25m_on.tre" --init-moves on --quiet 2> /dev/null
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25m_off.tre" --init-moves off --quiet 2> /dev/null
cmp "$B/tmp/s25m_on.tre" "$B/tmp/s25m_off.tre" && echo "identical"
echo "== weighted GDL threads: identical tree with 1 and 4 threads (S25, --weight hybrid)"
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25w1.tre" --weight hybrid -t 1 --quiet 2> /dev/null
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25w4.tre" --weight hybrid -t 4 --quiet 2> /dev/null
cmp "$B/tmp/s25w1.tre" "$B/tmp/s25w4.tre" && echo "identical"
echo "== weighted GDL: identical tree with the initial bipartitions scored through moves and as a batch (S25, --weight hybrid)"
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25wm_on.tre" --weight hybrid --init-moves on --quiet 2> /dev/null
"$B/wqfm-tree" -i "$S25" -o "$B/tmp/s25wm_off.tre" --weight hybrid --init-moves off --quiet 2> /dev/null
cmp "$B/tmp/s25wm_on.tre" "$B/tmp/s25wm_off.tre" && echo "identical"
echo "all checks passed"
