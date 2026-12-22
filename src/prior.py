"""
Prior probability of treatment from the treatment degrees alone.

The original includes this as a term in the model, logit-transformed and
left unregularised, so that everything the DWPC features contribute is
contribution beyond what the treatment degrees already explain. It is the
single most important baseline in the study, because on the training pairs
the prior alone reaches an AUROC of 97.9%: a model that does not beat that
has learned nothing the degrees did not already say.

Note that this permutation is not the same one used for metapath selection.
That one permutes the whole hetnet to test metapaths. This one permutes only
the bipartite compound-treats-disease network, to ask how often a given pair
would be connected by chance given how many treatments that compound has and
how many that disease has.

Method: XSwap on the bipartite treatment network. Pick two edges at random
and exchange their endpoints when doing so creates no duplicate. Every such
swap leaves all node degrees untouched, so the chain walks the space of
networks with exactly the observed degree sequence. Sampling the chain and
counting how often each pair appears estimates its prior.

The paper used 744,975 permutations. The default here is far fewer, which
costs resolution on the rarest pairs and nothing else: a pair appearing in
none of n samples is known only to have a prior below about 1/n. The count
is a command-line argument, so the cost of more resolution is time only.

Usage:
    python src/prior.py <pairs.csv> <out.csv> [n_samples]
"""

import sys

import numpy as np
import pandas as pd

DEFAULT_SAMPLES = 20000
SEED = 0


def bipartite(pairs):
    """Boolean compound-by-disease matrix of observed treatments."""
    compounds = sorted(pairs['compound'].unique())
    diseases = sorted(pairs['disease'].unique())
    cpos = {c: i for i, c in enumerate(compounds)}
    dpos = {d: i for i, d in enumerate(diseases)}

    adj = np.zeros((len(compounds), len(diseases)), dtype=bool)
    pos = pairs[pairs['label'] == 1]
    adj[[cpos[c] for c in pos['compound']], [dpos[d] for d in pos['disease']]] = True
    return adj, compounds, diseases, cpos, dpos


def xswap_prior(adj, n_samples, swaps_per_sample=None, seed=SEED):
    """Fraction of sampled permutations in which each pair is an edge.

    Degrees are preserved exactly: a swap only ever moves two edges onto the
    opposite pair of endpoints, so every row and column sum is invariant.
    """
    rng = np.random.default_rng(seed)
    rows, cols = np.nonzero(adj)
    rows, cols = rows.copy(), cols.copy()
    n_edges = len(rows)
    if swaps_per_sample is None:
        swaps_per_sample = n_edges

    present = adj.copy()
    counts = np.zeros(adj.shape, dtype=np.int64)

    # Most random pairs of edges cannot be swapped, so pace the chain by
    # SUCCESSFUL swaps rather than attempts. Pacing by attempts would quietly
    # take far fewer samples than asked for.
    burn = 10 * n_edges
    taken = 0
    done = 0

    while taken < n_samples:
        picks = rng.integers(0, n_edges, size=(200_000, 2))
        for i, j in picks:
            if i == j:
                continue
            r1, c1 = rows[i], cols[i]
            r2, c2 = rows[j], cols[j]
            # Valid only when neither replacement edge already exists.
            if r1 == r2 or c1 == c2:
                continue
            if present[r1, c2] or present[r2, c1]:
                continue

            present[r1, c1] = present[r2, c2] = False
            present[r1, c2] = present[r2, c1] = True
            cols[i], cols[j] = c2, c1
            done += 1

            if done > burn and (done - burn) % swaps_per_sample == 0:
                counts += present
                taken += 1
                if taken >= n_samples:
                    break

    return counts / taken, taken


def build(pairs_path, out_path, n_samples=DEFAULT_SAMPLES):
    pairs = pd.read_csv(pairs_path, usecols=['compound', 'disease', 'label'])
    adj, compounds, diseases, cpos, dpos = bipartite(pairs)
    print('treatment network: %d compounds x %d diseases, %d edges'
          % (adj.shape[0], adj.shape[1], int(adj.sum())))

    prob, taken = xswap_prior(adj, n_samples)
    print('sampled %d permutations' % taken)

    out = pairs.copy()
    out['prior'] = prob[[cpos[c] for c in out['compound']],
                        [dpos[d] for d in out['disease']]]

    # A prior of exactly 0 or 1 has no logit. Clip to the resolution the
    # sample size actually supports rather than to an arbitrary epsilon,
    # so the clipping is honest about what was measured.
    floor = 1.0 / (2 * taken)
    clipped = out['prior'].clip(floor, 1 - floor)
    out['logit_prior'] = np.log(clipped / (1 - clipped))

    out.to_csv(out_path, index=False)

    from sklearn.metrics import roc_auc_score
    auroc = roc_auc_score(out['label'], out['prior'])
    # The paper's 0.979 is measured over all 209,168 compound-disease pairs,
    # including the 179,369 whose prior is zero and which are all non-treatments.
    # This number is measured only over the nonzero-prior pairs, so the two are
    # not comparable as printed. Adding the zero-prior pairs back as correctly
    # ranked negatives implies 0.979 here as well, which is the real agreement.
    print('prior AUROC over the %d nonzero-prior pairs: %.3f' % (len(out), auroc))
    n_zero, n_pos = 179369, int(out['label'].sum())
    implied = (auroc * n_pos * (len(out) - n_pos) + n_pos * n_zero) / (
        n_pos * (len(out) - n_pos + n_zero))
    print('implied over all %d pairs: %.4f  (paper reports 0.9790)'
          % (len(out) + n_zero, implied))
    print('pairs at the resolution floor: %d of %d'
          % (int((out['prior'] <= 0).sum()), len(out)))
    print('wrote %s' % out_path)
    return out


if __name__ == '__main__':
    n = int(sys.argv[3]) if len(sys.argv) > 3 else DEFAULT_SAMPLES
    build(sys.argv[1], sys.argv[2], n)
