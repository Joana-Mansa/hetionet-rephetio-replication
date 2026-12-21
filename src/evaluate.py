"""Fit and cross-validate the compound-disease treatment classifier.

Two validation protocols are reported, because they answer different questions
and are not interchangeable.

Protocol A, as in the original study: hide only the focal treatment edge, and
cross-validate over pairs. All six metapaths are available. This is the setting
the published AUROC of roughly 0.97 was measured in.

Protocol B, strict disease holdout: no treatment edge belonging to a held-out
disease may inform any feature. CrCtD is dropped (it is definitionally
unavailable, see dwpc.py) and CtDrD is recomputed per fold with the held-out
diseases masked. This answers the harder question: does the graph generalise to
a disease it has never seen treated?
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dwpc import GENE_METAPATHS, SIMILARITY_METAPATHS, transform  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
GENE = list(GENE_METAPATHS)
ALL6 = GENE + list(SIMILARITY_METAPATHS)
N_SPLITS = 5


def model():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000))


def protocol_a(df, features):
    """Pair-level stratified CV, features computed once. The original's setting."""
    X, y = transform(df, features), df.label.values
    cv = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=0)
    return cross_val_score(model(), X, y, cv=cv, scoring="roc_auc")


def protocol_b(df, features):
    """Disease-grouped CV. Uses the per-fold masked CtDrD column when present."""
    y, groups = df.label.values, df.disease.values
    gkf = GroupKFold(n_splits=N_SPLITS)
    scores = []
    for k, (tr, te) in enumerate(gkf.split(df, y, groups=groups)):
        cols = [f"CtDrD_fold{k}" if f == "CtDrD" else f for f in features]
        X = transform(df, cols)
        est = model().fit(X[tr], y[tr])
        scores.append(roc_auc_score(y[te], est.predict_proba(X[te])[:, 1]))
    return np.array(scores)


def coefficients(df, features):
    X, y = transform(df, features), df.label.values
    est = model().fit(X, y)
    coefs = est.named_steps["logisticregression"].coef_[0]
    return sorted(zip(features, coefs), key=lambda t: -abs(t[1]))


def auprc_b(df, features):
    """Average precision under the strict disease holdout."""
    y, groups = df.label.values, df.disease.values
    out = []
    for k, (tr, te) in enumerate(GroupKFold(n_splits=N_SPLITS).split(df, y, groups=groups)):
        cols = [f"CtDrD_fold{k}" if f == "CtDrD" else f for f in features]
        X = transform(df, cols)
        est = model().fit(X[tr], y[tr])
        out.append(average_precision_score(y[te], est.predict_proba(X[te])[:, 1]))
    return np.array(out)


def report(name, scores):
    print(f"{name:54s} {scores.mean():.3f}  (folds {scores.min():.3f}-{scores.max():.3f})")


def main():
    data = REPO_ROOT / "data"
    old = pd.read_csv(data / "features.csv")
    new = pd.read_csv(data / "features_corrected.csv")
    full_path = data / "features_full.csv"
    full = pd.read_csv(full_path) if full_path.exists() else None

    print("=" * 76)
    print("DECOMPOSITION: disease-grouped CV throughout, one change at a time")
    print("=" * 76)
    report("1. first pass: easy negatives, all six, unmasked",
           protocol_b_naive(old, ALL6))
    report("2. + negatives restricted to treated compounds/diseases",
           protocol_b_naive(new, ALL6))
    report("3. + CrCtD dropped (not available under disease holdout)",
           protocol_b_naive(new, GENE + ["CtDrD"]))
    report("4. + CtDrD masked per fold  [Protocol B]",
           protocol_b(new, GENE + ["CtDrD"]))
    print()
    report("gene metapaths only, easy negatives", protocol_b_naive(old, GENE))
    report("gene metapaths only, restricted negatives", protocol_b_naive(new, GENE))
    report("gene metapaths only, strict holdout", protocol_b(new, GENE))

    print()
    print("=" * 76)
    print("PROTOCOL A: pair-level CV, only the focal edge hidden (paper's setting)")
    print("=" * 76)
    report("all six metapaths", protocol_a(new, ALL6))
    report("gene metapaths only", protocol_a(new, GENE))

    print()
    print("=" * 76)
    print("PRECISION-RECALL under the strict disease holdout")
    print("=" * 76)
    base = new.label.mean()
    report(f"gene + masked CtDrD, AUPRC (baseline {base:.3f})",
           auprc_b(new, GENE + ["CtDrD"]))
    report(f"gene only, AUPRC (baseline {base:.3f})", auprc_b(new, GENE))

    print()
    print("Coefficients, Protocol A, all six metapaths:")
    for f, c in coefficients(new, ALL6):
        print(f"  {f:8s} {c:+.3f}")
    print()
    print("Mean DWPC by class:")
    print(new.groupby("label")[ALL6].mean().to_string())
    print()
    print("Share of exactly-zero values:")
    print((new[ALL6] == 0).mean().round(3).to_string())

    if full is not None:
        print()
        print("=" * 76)
        print(f"FULL TRAINING UNIVERSE: all {len(full):,} nonzero-prior pairs "
              f"({int(full.label.sum())} positives)")
        print("=" * 76)
        report("all six metapaths, pair-level CV [Protocol A]",
               protocol_a(full, ALL6))
        report("gene + masked CtDrD, strict disease holdout [Protocol B]",
               protocol_b(full, GENE + ["CtDrD"]))
        report("gene metapaths only, strict disease holdout",
               protocol_b(full, GENE))
        fb = full.label.mean()
        report(f"gene + masked CtDrD, AUPRC (baseline {fb:.4f})",
               auprc_b(full, GENE + ["CtDrD"]))
        report(f"gene only, AUPRC (baseline {fb:.4f})", auprc_b(full, GENE))
        print()
        print("Coefficients on the full universe, all six metapaths:")
        for f, c in coefficients(full, ALL6):
            print(f"  {f:8s} {c:+.3f}")
        print()
        print("Mean DWPC by class (full universe):")
        print(full.groupby("label")[ALL6].mean().to_string())


def protocol_b_naive(df, features):
    """Disease-grouped CV without masking: the first-pass setting."""
    X, y, groups = transform(df, features), df.label.values, df.disease.values
    return cross_val_score(model(), X, y, groups=groups,
                           cv=GroupKFold(n_splits=N_SPLITS), scoring="roc_auc")


if __name__ == "__main__":
    main()
