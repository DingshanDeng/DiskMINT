#!/usr/bin/env python
"""Compare two baseline model runs produced by ``run_baseline.py``.

Every model file present in either run (RADMC-3D inputs/outputs, VHSE
snapshots, chemistry grids, SED) is parsed into numeric tokens and compared
with a relative tolerance. Non-numeric tokens (headers, labels) must match
exactly. Files that only differ in absolute paths (e.g. the saved parameter
CSV) are compared after replacing each run's root directory with ``<RUN>``.

Usage
-----
    python compare_baseline.py RUN_A RUN_B [--rtol 1e-10] [--atol 0]

Exit status is 0 if all files match within tolerance, 1 otherwise.
"""

import argparse
import fnmatch
import os
import sys

import numpy as np

# files that are compared; everything else (logs, binaries, scratch) is ignored
INCLUDE = ['*.inp', '*.dat', '*.out', '*.chem', '*.csv', '*.txt']
# files whose content legitimately differs between runs
EXCLUDE = ['radmc3d.out', 'run.log', '*.log', 'run_info.json']


def list_files(root):
    """Return the set of relative paths of comparable files under root.

    Args:
        root: run directory (the --out of run_baseline.py).
    Returns:
        set of relative file paths.
    """
    found = set()
    for dirpath, _, files in os.walk(root):
        for name in files:
            if any(fnmatch.fnmatch(name, p) for p in EXCLUDE):
                continue
            if any(fnmatch.fnmatch(name, p) for p in INCLUDE):
                found.add(os.path.relpath(os.path.join(dirpath, name), root))
    return found


def tokenize(path, root):
    """Split a text file into numeric values and non-numeric tokens.

    Args:
        path: file to read.
        root: run root; occurrences are replaced by '<RUN>' before parsing.
    Returns:
        (numbers, words): float64 array of numeric tokens (in order) and list of
        the remaining tokens (in order).
    """
    with open(path, 'r', errors='replace') as f:
        text = f.read().replace(root, '<RUN>')
    numbers, words = [], []
    for tok in text.replace(',', ' ').split():
        try:
            # Fortran-style exponents such as 1.0D+02
            numbers.append(float(tok.replace('D', 'E').replace('d', 'e')))
        except ValueError:
            words.append(tok)
    return np.asarray(numbers, dtype=np.float64), words


def compare_file(rel, root_a, root_b, rtol, atol):
    """Compare one file between two runs.

    Args:
        rel: relative path of the file.
        root_a, root_b: run roots.
        rtol, atol: tolerances for np.isclose (NaN == NaN counts as equal).
    Returns:
        (ok, message) where message summarises the largest difference.
    """
    na, wa = tokenize(os.path.join(root_a, rel), root_a)
    nb, wb = tokenize(os.path.join(root_b, rel), root_b)
    if wa != wb:
        n_diff = sum(x != y for x, y in zip(wa, wb)) + abs(len(wa) - len(wb))
        return False, 'text tokens differ (%d)' % n_diff
    if na.shape != nb.shape:
        return False, 'number of values differs: %d vs %d' % (na.size, nb.size)
    if na.size == 0:
        return True, 'no numbers'
    close = np.isclose(na, nb, rtol=rtol, atol=atol, equal_nan=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        rel_diff = np.abs(na - nb) / np.maximum(np.abs(na), np.abs(nb))
    rel_diff = np.nan_to_num(rel_diff, nan=0.0)
    msg = 'n=%d  max_rel=%.2e  n_bad=%d' % (na.size, rel_diff.max(), (~close).sum())
    return bool(close.all()), msg


def main():
    """Compare two runs and print a per-file report."""
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('run_a')
    ap.add_argument('run_b')
    ap.add_argument('--rtol', type=float, default=1e-10)
    ap.add_argument('--atol', type=float, default=0.0)
    ap.add_argument('--quiet', action='store_true', help='only print failures')
    args = ap.parse_args()

    root_a = os.path.abspath(os.path.expanduser(args.run_a))
    root_b = os.path.abspath(os.path.expanduser(args.run_b))
    files_a, files_b = list_files(root_a), list_files(root_b)

    n_fail = 0
    for rel in sorted(files_a ^ files_b):
        side = 'only in A' if rel in files_a else 'only in B'
        print('MISSING  %-60s %s' % (rel, side))
        n_fail += 1
    for rel in sorted(files_a & files_b):
        ok, msg = compare_file(rel, root_a, root_b, args.rtol, args.atol)
        if not ok:
            n_fail += 1
        if not ok or not args.quiet:
            print('%-8s %-60s %s' % ('ok' if ok else 'DIFF', rel, msg))

    n_total = len(files_a | files_b)
    print('\n%d / %d files match (rtol=%g, atol=%g)'
          % (n_total - n_fail, n_total, args.rtol, args.atol))
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == '__main__':
    main()
