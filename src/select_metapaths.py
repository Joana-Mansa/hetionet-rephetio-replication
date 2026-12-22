"""
Select metapaths by their performance against a degree-preserving null.

This is the step the first pass skipped entirely, and the reason its six
metapaths were chosen by hand rather than earned.

The original's logic: a metapath's raw AUROC conflates two things, the
biology it traverses and the degree structure of the nodes along it. A
compound that binds many genes will score well on any gene metapath whether
or not the biology means anything. Permuting the hetnet while holding every
node's degree fixed destroys the biology and keeps the degree structure, so
the AUROC a metapath still achieves on a permuted network is the part that
degree alone explains. The difference between the two is the part that is
not degree:

    delta AUROC = AUROC(real) - mean AUROC(permuted)

The paper reports 709 of 1206 metapaths significant at a 5% false discovery
rate. It does not state which test produced the p-value, so the choice here
is ours and is stated plainly rather than implied: a one-sided one-sample
t-test of the real AUROC against the five permuted AUROCs, then
Benjamini-Hochberg across metapaths. With only five permuted networks this
test has 4 degrees of freedom and little power to resolve small effects,
which is a limitation of the design and not of the implementation.

Usage:
    python src/select_metapaths.py <dwpc-dir> <out.csv>
"""

import sys
import pathlib

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

META = ('compound', 'disease', 'label')
FDR = 0.05


def load(dwpc_dir):
    """Read the real table and every permuted table, keyed by label."""
    dwpc_dir = pathlib.Path(dwpc_dir)
    real_path = dwpc_dir / 'dwpc-real.csv.gz'
    if not real_path.exists():
        raise FileNotFoundError('missing %s' % real_path)

    real = pd.read_csv(real_path)
    perms = {}
    for path in sorted(dwpc_dir.glob('dwpc-perm-*.csv.gz')):
        perms[path.stem.replace('dwpc-', '').replace('.csv', '')] = pd.read_csv(path)

    if not perms:
        raise FileNotFoundError('no permuted tables in %s' % dwpc_dir)
    return real, perms


def aurocs(frame, metapath_cols):
    """AUROC of each metapath's raw DWPC against the label.

    A metapath whose DWPC is constant (almost always all zero for these
    pairs) has no ranking at all, so its AUROC is undefined rather than 0.5.
    Recording NaN keeps it out of the test instead of dragging the null
    towards chance.
    """
    y = frame['label'].values
    out = {}
    for col in metapath_cols:
        v = frame[col].values
        out[col] = np.nan if np.all(v == v[0]) else roc_auc_score(y, v)
    return out


def benjamini_hochberg(pvals):
    """BH step-up adjusted p-values, NaNs passed through untouched."""
    p = np.asarray(pvals, dtype=float)
    adj = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    vals = p[ok]
    if vals.size == 0:
        return adj

    n = vals.size
    order = np.argsort(vals)
    ranked = vals[order]
    scaled = ranked * n / np.arange(1, n + 1)
    # Step-up: enforce monotonicity from the largest p downwards.
    scaled = np.minimum.accumulate(scaled[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(scaled, 0, 1)
    adj[ok] = out
    return adj


def select(dwpc_dir, out_path):
    real, perms = load(dwpc_dir)
    metapath_cols = [c for c in real.columns if c not in META]
    print('metapaths: %d | pairs: %d | positives: %d | permuted networks: %d'
          % (len(metapath_cols), len(real), int(real['label'].sum()), len(perms)))

    real_auroc = aurocs(real, metapath_cols)

    perm_auroc = {}
    for name, frame in sorted(perms.items()):
        if not (frame['compound'].equals(real['compound'])
                and frame['disease'].equals(real['disease'])):
            raise ValueError('%s pair ordering differs from the real table' % name)
        perm_auroc[name] = aurocs(frame, metapath_cols)
        print('  scored %s' % name)

    rows = []
    for col in metapath_cols:
        a = real_auroc[col]
        p_vals = np.array([perm_auroc[n][col] for n in sorted(perm_auroc)], dtype=float)
        p_vals = p_vals[~np.isnan(p_vals)]

        if np.isnan(a) or p_vals.size < 2:
            rows.append((col, a, np.nan, np.nan, np.nan, np.nan))
            continue

        delta = a - p_vals.mean()
        # One-sided: we only care about metapaths that beat their null.
        if np.allclose(p_vals, p_vals[0]):
            pval = 0.0 if delta > 0 else 1.0
        else:
            t, two_sided = stats.ttest_1samp(p_vals, a)
            pval = two_sided / 2 if delta > 0 else 1 - two_sided / 2
        rows.append((col, a, p_vals.mean(), p_vals.std(ddof=1), delta, pval))

    result = pd.DataFrame(
        rows, columns=['metapath', 'auroc', 'auroc_permuted',
                       'sd_permuted', 'delta_auroc', 'pval'])
    result['fdr'] = benjamini_hochberg(result['pval'].values)
    result['selected'] = (result['fdr'] < FDR) & (result['delta_auroc'] > 0)
    result = result.sort_values('delta_auroc', ascending=False)

    result.to_csv(out_path, index=False)

    n_sel = int(result['selected'].sum())
    print('\nselected %d of %d metapaths at FDR < %g' % (n_sel, len(result), FDR))
    print('\ntop 12 by delta AUROC:')
    cols = ['metapath', 'auroc', 'auroc_permuted', 'delta_auroc', 'fdr', 'selected']
    print(result[cols].head(12).to_string(index=False))
    print('\nwrote %s' % out_path)
    return result


if __name__ == '__main__':
    select(sys.argv[1], sys.argv[2])
