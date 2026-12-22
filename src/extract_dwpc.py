"""
Compute DWPC for every Compound-Disease metapath on one hetnet.

This replaces the six hand-written Cypher metapaths of the first pass. The
original study enumerated all 1206 metapaths of length 2 to 4 and selected
among them using a permuted-network null. To do the same we need DWPC for
every metapath on the real hetnet and on each permuted derivative, which is
what this script produces, one network per run.

Length is capped by --max-length. Length 4 is not feasible here: a number of
those metapaths densify to a 20945 x 20945 gene-by-gene product, which asks
for 3.3 GiB in a single allocation and fails on this machine. Lengths 2 and 3
give 134 metapaths and run in roughly half an hour per network.

Degree weighting uses damping 0.4, the value the original selected, and the
repeated-node corrections come from hetmatpy, the authors' own library, so
paths that revisit a node are discounted the way the original intended.

Usage:
    python -I src/extract_dwpc.py <hetnet.json.bz2> <label> <pairs.csv> <outdir>
"""

import sys
import time
import pathlib

import numpy as np
import pandas as pd

import hetnetpy.readwrite
from hetmatpy.degree_weight import dwpc

DAMPING = 0.4
MIN_LENGTH = 2

# hetmatpy's dwpc defaults to dense_threshold=0, which converts a matrix to
# dense as soon as it has any nonzero at all. On this hetnet that turns the
# gene-by-gene intermediates into 20945 x 20945 dense arrays and asks for
# 3.3 GiB in one allocation, which is what killed the first run partway
# through length 3. Converting only at 70% density keeps them sparse, and
# float32 halves what does go dense. Neither changes the mathematics; both
# were verified against the float64 results before being adopted.
DENSE_THRESHOLD = 0.7
DTYPE = 'float32'


def metapaths(metagraph, max_length):
    """All Compound to Disease metapaths within the length bounds.

    Length 1 is dropped: CtD is the label itself and CpD is its palliative
    sibling. Excluding them is what takes hetnetpy's 1208 down to the 1206
    the paper reports.
    """
    found = metagraph.extract_metapaths('Compound', 'Disease', max_length=max_length)
    return [mp for mp in found if MIN_LENGTH <= len(mp) <= max_length]


def pair_index(pairs, row_names, col_names):
    """Positions of each wanted pair inside the DWPC matrix.

    Node identifiers in the pair file carry a 'Compound::' / 'Disease::'
    prefix that hetnetpy does not use, so strip it before matching. Any pair
    that fails to match is a real error rather than something to skip
    quietly, so this raises instead of dropping rows.
    """
    rpos = {name: i for i, name in enumerate(row_names)}
    cpos = {name: i for i, name in enumerate(col_names)}

    compounds = pairs['compound'].str.replace('Compound::', '', regex=False)
    diseases = pairs['disease'].str.replace('Disease::', '', regex=False)

    missing_c = set(compounds) - set(rpos)
    missing_d = set(diseases) - set(cpos)
    if missing_c or missing_d:
        raise KeyError(
            'identifiers absent from the hetnet: %d compounds %s, %d diseases %s'
            % (len(missing_c), sorted(missing_c)[:3],
               len(missing_d), sorted(missing_d)[:3])
        )

    return ([rpos[c] for c in compounds], [cpos[d] for d in diseases])


def run(src, label, pairs_path, outdir, max_length):
    outdir = pathlib.Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    pairs = pd.read_csv(pairs_path, usecols=['compound', 'disease', 'label'])

    t0 = time.time()
    graph = hetnetpy.readwrite.read_graph(src)
    print('%s: loaded %d nodes in %.0fs' % (label, len(graph.node_dict), time.time() - t0),
          flush=True)

    mps = metapaths(graph.metagraph, max_length)
    print('%s: %d metapaths of length %d-%d' % (label, len(mps), MIN_LENGTH, max_length),
          flush=True)

    out = pairs[['compound', 'disease', 'label']].copy()
    rows = cols = None

    for n, mp in enumerate(mps, 1):
        t = time.time()
        row_names, col_names, matrix = dwpc(
            graph, mp, damping=DAMPING,
            dense_threshold=DENSE_THRESHOLD, dtype=np.dtype(DTYPE))

        # Row and column ordering is a property of the metagraph, not the
        # metapath, so resolve the positions once and reuse them.
        if rows is None:
            rows, cols = pair_index(pairs, row_names, col_names)

        # hetmatpy returns a dense array for some metapaths and a sparse
        # matrix for others; fancy indexing gives np.matrix in the sparse
        # case, so flatten either shape to a plain 1-D array.
        values = matrix[rows, cols]
        values = np.asarray(values).ravel()
        out[str(mp)] = values.astype('float32')

        if n % 10 == 0 or n == len(mps):
            print('  %s: %d/%d  last %s %.1fs  elapsed %.0fs'
                  % (label, n, len(mps), str(mp), time.time() - t, time.time() - t0),
                  flush=True)

    dest = outdir / ('dwpc-%s.csv.gz' % label)
    out.to_csv(dest, index=False, compression='gzip')
    print('%s: wrote %s  shape %s  total %.0fs'
          % (label, dest, out.shape, time.time() - t0), flush=True)


if __name__ == '__main__':
    src, label, pairs_path, outdir = sys.argv[1:5]
    max_length = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    run(src, label, pairs_path, outdir, max_length)
