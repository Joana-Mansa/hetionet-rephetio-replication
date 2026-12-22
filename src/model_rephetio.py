"""
Fit the original's model: transformed DWPCs plus an unregularised prior.

Three things here differ from the first pass, and each was a real departure
rather than a simplification.

1. The transform. The first pass used log1p(DWPC * 1000), chosen for
   convenience. The paper says: "First, we transformed DWPCs by mean scaling
   and then taking the inverse hyperbolic sine". The scaling divisor is the
   metapath's own mean DWPC on the real network, which puts every metapath on
   a comparable scale before asinh compresses the long right tail.

2. The prior. Entered logit-transformed and left unpenalised, so the DWPC
   coefficients measure contribution beyond treatment degree. scikit-learn
   cannot exempt one feature from the penalty, so the fit uses statsmodels
   with a per-feature penalty vector whose entry for the prior is zero.

3. Elastic net rather than plain logistic regression, with the penalty
   strength and L1 mix chosen by cross-validation inside the training folds
   only, never on the fold being scored.

Two protocols are reported, as before. The pair-level protocol is close to
what the paper did and is the comparable number. The disease-grouped protocol
holds out whole diseases, which is stricter than the original and is the
number worth believing. Under the strict protocol every metapath that
traverses a treatment edge is dropped, because such a metapath can walk from
the compound to a held-out disease through another pair's treatment edge.

Usage:
    python src/model_rephetio.py <dwpc-real.csv.gz> <selection.csv> <prior.csv> <outdir>
"""

import sys
import pathlib
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, GroupKFold

META = ('compound', 'disease', 'label')
ALPHAS = [0.0003, 0.001, 0.003, 0.01, 0.03]
L1_WTS = [0.1, 0.5, 0.9]
OUTER_FOLDS = 5
INNER_FOLDS = 3
SEED = 0


def transform(frame, metapath_cols, means=None):
    """Mean-scale each metapath, then asinh.

    The mean comes from the training rows only when one is supplied, so the
    transform never sees the fold being scored. Metapaths that are all zero
    on the training rows have no scale; they are left at zero rather than
    dividing by zero.
    """
    out = frame[list(metapath_cols)].astype(float)
    if means is None:
        means = out.mean()
    safe = means.replace(0, np.nan)
    scaled = out.divide(safe, axis=1).fillna(0.0)
    return np.arcsinh(scaled), means


def fit_elastic_net(X, y, alpha, l1_wt, unpenalised):
    """Binomial GLM with a per-feature penalty vector.

    `unpenalised` is a boolean mask; those columns get penalty zero, which is
    how the prior enters the model on the paper's terms.
    """
    weights = np.full(X.shape[1], float(alpha))
    weights[unpenalised] = 0.0
    # The intercept is added explicitly and must not be penalised either.
    Xc = sm.add_constant(X, has_constant='add')
    weights = np.concatenate([[0.0], weights])

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        model = sm.GLM(y, Xc, family=sm.families.Binomial())
        return model.fit_regularized(alpha=weights, L1_wt=l1_wt, maxiter=200)


def predict(res, X):
    Xc = sm.add_constant(X, has_constant='add')
    return np.asarray(Xc) @ np.asarray(res.params)


def choose_hyperparameters(X, y, unpenalised, seed=SEED):
    """Pick alpha and the L1 mix by AUROC on inner folds of the training set."""
    inner = StratifiedKFold(n_splits=INNER_FOLDS, shuffle=True, random_state=seed)
    best, best_score = (ALPHAS[0], L1_WTS[0]), -np.inf

    for alpha in ALPHAS:
        for l1 in L1_WTS:
            scores = []
            for tr, va in inner.split(X, y):
                try:
                    res = fit_elastic_net(X[tr], y[tr], alpha, l1, unpenalised)
                    scores.append(roc_auc_score(y[va], predict(res, X[va])))
                except Exception:
                    scores.append(np.nan)
            mean = np.nanmean(scores) if not np.all(np.isnan(scores)) else -np.inf
            if mean > best_score:
                best, best_score = (alpha, l1), mean
    return best, best_score


def run_protocol(data, feature_cols, prior_col, name, groups=None):
    """Nested cross-validation under one protocol."""
    y = data['label'].values
    cols = list(feature_cols) + ([prior_col] if prior_col else [])
    unpenalised = np.array([c == prior_col for c in cols])

    if groups is None:
        splitter = StratifiedKFold(n_splits=OUTER_FOLDS, shuffle=True, random_state=SEED)
        splits = list(splitter.split(data, y))
    else:
        splitter = GroupKFold(n_splits=OUTER_FOLDS)
        splits = list(splitter.split(data, y, groups))

    fold_aurocs, chosen = [], []
    for k, (tr, te) in enumerate(splits):
        Xtr_raw, means = transform(data.iloc[tr], feature_cols)
        Xte_raw, _ = transform(data.iloc[te], feature_cols, means)

        # Standardise on training statistics only.
        mu, sd = Xtr_raw.mean(), Xtr_raw.std().replace(0, 1.0)
        Xtr = ((Xtr_raw - mu) / sd)
        Xte = ((Xte_raw - mu) / sd)

        if prior_col:
            Xtr[prior_col] = data.iloc[tr][prior_col].values
            Xte[prior_col] = data.iloc[te][prior_col].values

        Xtr, Xte = Xtr[cols].values, Xte[cols].values

        (alpha, l1), _ = choose_hyperparameters(Xtr, y[tr], unpenalised, seed=SEED + k)
        res = fit_elastic_net(Xtr, y[tr], alpha, l1, unpenalised)
        auroc = roc_auc_score(y[te], predict(res, Xte))
        fold_aurocs.append(auroc)
        chosen.append((alpha, l1))

    fold_aurocs = np.array(fold_aurocs)
    print('%-46s AUROC %.3f  (folds %s)  alpha/l1 %s'
          % (name, fold_aurocs.mean(),
             ' '.join('%.3f' % a for a in fold_aurocs), chosen[0]))
    return fold_aurocs.mean(), fold_aurocs


def main(dwpc_path, selection_path, prior_path, outdir):
    outdir = pathlib.Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    dwpc = pd.read_csv(dwpc_path)
    selection = pd.read_csv(selection_path)
    prior = pd.read_csv(prior_path)

    selected = selection.loc[selection['selected'], 'metapath'].tolist()
    selected = [m for m in selected if m in dwpc.columns]
    print('selected metapaths available: %d' % len(selected))

    data = dwpc.merge(prior[['compound', 'disease', 'prior', 'logit_prior']],
                      on=['compound', 'disease'], how='left', validate='one_to_one')
    if data['logit_prior'].isna().any():
        raise ValueError('prior missing for some pairs')

    leaky = [m for m in selected if 'CtD' in m]
    clean = [m for m in selected if 'CtD' not in m]
    print('of those, %d traverse a treatment edge and %d do not' % (len(leaky), len(clean)))

    results = {}

    print('\n--- pair-level protocol (closest to the paper) ---')
    results['prior_only'] = run_protocol(data, [], 'logit_prior', 'prior alone')
    results['dwpc_only_A'] = run_protocol(data, selected, None, 'DWPC only, all selected')
    results['full_A'] = run_protocol(data, selected, 'logit_prior', 'DWPC + prior')

    print('\n--- disease-grouped protocol (stricter than the paper) ---')
    groups = data['disease'].values
    results['prior_only_B'] = run_protocol(data, [], 'logit_prior', 'prior alone', groups)
    results['dwpc_clean_B'] = run_protocol(data, clean, None,
                                           'DWPC only, no treatment-edge paths', groups)
    results['full_B'] = run_protocol(data, clean, 'logit_prior',
                                     'DWPC (clean) + prior', groups)

    summary = pd.DataFrame(
        [(k, v[0]) for k, v in results.items()], columns=['model', 'auroc'])
    dest = outdir / 'model_results.csv'
    summary.to_csv(dest, index=False)
    print('\nwrote %s' % dest)


if __name__ == '__main__':
    main(*sys.argv[1:5])
