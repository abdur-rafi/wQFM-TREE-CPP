"""Inputs of the original wQFM-TREE (Java) for every replicate of a data folder, as its published pipeline
prepared them: the gene trees as topologies only (gt-cleaned; the Java parser takes no supports or lengths)
and their greedy consensus (cons-greedy.tre; a PAUP-free stand-in for PAUP's, tools/greedy_consensus.py),
both written next to the gene trees. Existing files are kept, so it can be rerun.

usage: python3 -I tools/astral2/java_inputs.py DATA [--gene-file NAME]
  DATA  data folder as for run_methods.py (DATA/estimated-gene-trees/<condition>/<replicate>/<gene file>)
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CONS = os.path.join(HERE, '..', 'greedy_consensus.py')


def write(path, args):
    """Write the output of greedy_consensus.py with args to path, atomically."""
    out = subprocess.run([sys.executable, '-I', CONS] + args, check=True, capture_output=True, text=True).stdout
    tmp = path + '.part'
    with open(tmp, 'w') as f:
        f.write(out)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('data')
    ap.add_argument('--gene-file', default='estimatedgenetre')
    a = ap.parse_args()
    root = os.path.join(a.data, 'estimated-gene-trees')
    made = 0
    for cond in sorted(os.listdir(root)):
        cdir = os.path.join(root, cond)
        if not os.path.isdir(cdir) or cond.startswith('.'):
            continue
        for rep in sorted(r for r in os.listdir(cdir) if r.isdigit()):
            d = os.path.join(cdir, rep)
            genes = os.path.join(d, a.gene_file)
            if not os.path.isfile(genes):
                continue
            clean, cons = os.path.join(d, 'gt-cleaned'), os.path.join(d, 'cons-greedy.tre')
            if not os.path.isfile(clean):
                write(clean, ['--clean', genes])
                made += 1
            if not os.path.isfile(cons):
                raw = cons + '.raw'
                write(raw, [genes])
                write(cons, ['--clean', raw])
                os.remove(raw)
                made += 1
        print(f'{cond}: done', flush=True)
    print(f'{made} files written')


if __name__ == '__main__':
    main()
