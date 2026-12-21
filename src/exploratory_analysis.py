"""Exploratory analysis over the feature table, no database required.

Reproduces every figure in dashboard.html sections 4, 5 and 6 that is not a
plain Cypher count. Graph-level figures come from src/exploratory_queries.cypher.

    python src/exploratory_analysis.py

Reads data/features_full.csv: all 29,799 candidate pairs (387 compounds that
treat something, times 77 diseases that are treated), 755 of them positive.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

FEATURES = ["CbGaD", "CbGdD", "CbGuD", "CdGaD", "CrCtD", "CtDrD"]
GENE_FEATURES = ["CbGaD", "CbGdD", "CbGuD", "CdGaD"]
DATA = Path(__file__).resolve().parent.parent / "data" / "features_full.csv"


def load():
    return pd.read_csv(DATA)


def coverage(df):
    """Per-metapath sparsity and standalone AUROC, split by class.

    A DWPC feature can only discriminate where it is nonzero, so the share of
    pairs it reaches caps what it can contribute to the model.
    """
    rows = []
    pos, neg = df.label == 1, df.label == 0
    for f in FEATURES:
        rows.append({
            "metapath": f,
            "nonzero_pos": (df.loc[pos, f] > 0).mean(),
            "nonzero_neg": (df.loc[neg, f] > 0).mean(),
            "mean_pos": df.loc[pos, f].mean(),
            "mean_neg": df.loc[neg, f].mean(),
            "auroc_alone": roc_auc_score(df.label, df[f]),
        })
    return pd.DataFrame(rows).sort_values("auroc_alone", ascending=False)


def shared_gene(df):
    """A nonzero CbGaD means the compound binds a gene the disease associates with."""
    pos, neg = df.label == 1, df.label == 0
    n_pos = int((df.loc[pos, "CbGaD"] > 0).sum())
    n_neg = int((df.loc[neg, "CbGaD"] > 0).sum())
    return {
        "pos_sharing": n_pos,
        "pos_total": int(pos.sum()),
        "neg_sharing": n_neg,
        "neg_total": int(neg.sum()),
        "pos_rate": n_pos / pos.sum(),
        "neg_rate": n_neg / neg.sum(),
        "enrichment": (n_pos / pos.sum()) / (n_neg / neg.sum()),
    }


def degree_prior(df):
    """How much of an apparent signal is just 'this pair has lots of edges already'?

    The prior is (treatments the compound has) * (treatments the disease has).
    Each variant removes one more way of seeing the edge being predicted.
    """
    y = df.label.values
    cdeg = df.compound.map(df.groupby("compound").label.sum()).values
    ddeg = df.disease.map(df.groupby("disease").label.sum()).values

    res = {
        # Counts the focal edge in its own degrees. This is the same quantity the
        # original paper reports a very high AUROC for, and it is not held out.
        "prior_counting_focal_edge": roc_auc_score(y, cdeg * ddeg),
        # Remove just the focal edge from both degrees.
        "prior_focal_edge_removed": roc_auc_score(y, (cdeg - y) * (ddeg - y)),
        # Each side on its own, focal edge removed.
        "disease_popularity_alone": roc_auc_score(y, ddeg - y),
        "compound_promiscuity_alone": roc_auc_score(y, cdeg - y),
    }

    # The leave-one-out drop is partly an artifact: the median compound treats
    # exactly one disease, so removing the focal edge zeroes its prior outright.
    singleton = int(((y == 1) & (cdeg == 1)).sum())
    m = cdeg >= 3  # compounds where leave-one-out cannot zero the prior
    res["positives_zeroed_by_loo"] = singleton
    res["prior_counting_focal_edge_c3"] = roc_auc_score(y[m], (cdeg * ddeg)[m])
    res["prior_focal_edge_removed_c3"] = roc_auc_score(y[m], ((cdeg - y) * (ddeg - y))[m])

    # Under a strict disease holdout the prior is undefined for a held-out
    # disease: it has no treatment edges left in the training folds.
    oof_d = np.zeros(len(df))
    oof_c = np.zeros(len(df))
    for tr, te in GroupKFold(n_splits=5).split(df, y, groups=df.disease.values):
        train = df.iloc[tr]
        oof_d[te] = df.disease.iloc[te].map(train.groupby("disease").label.sum()).fillna(0)
        oof_c[te] = df.compound.iloc[te].map(train.groupby("compound").label.sum()).fillna(0)
    res["prior_strict_disease_holdout"] = roc_auc_score(y, oof_d * oof_c)
    res["disease_prior_distinct_values_held_out"] = int(len(np.unique(oof_d)))
    return res


def concentration(df):
    """How unevenly are the 755 treatments spread over diseases and compounds?"""
    out = {}
    for col in ("disease", "compound"):
        k = df[df.label == 1].groupby(col).size().sort_values(ascending=False)
        top = k.head(max(1, len(k) // 10)).sum() / k.sum()
        srt = np.sort(k.values)
        gini = 1 - 2 * np.trapezoid(np.cumsum(srt) / srt.sum(), dx=1 / len(srt))
        out[f"top10pct_{col}s_hold"] = top
        out[f"gini_{col}"] = gini
    return out


def feature_vs_prior(df):
    """Are the DWPC features just restating degree? Spearman against the prior."""
    y = df.label.values
    cdeg = df.compound.map(df.groupby("compound").label.sum()).values - y
    ddeg = df.disease.map(df.groupby("disease").label.sum()).values - y
    prior = np.log1p(cdeg * ddeg)
    return {f: stats.spearmanr(np.log1p(df[f]), prior).statistic for f in FEATURES}


def main():
    df = load()
    print(f"{len(df):,} pairs, {int(df.label.sum())} positive "
          f"({df.label.mean():.2%} density)\n")

    print("--- Metapath coverage and standalone power ---")
    print(coverage(df).to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    print("\n--- Compound and disease sharing a gene ---")
    for k, v in shared_gene(df).items():
        print(f"  {k:<14} {v:.4f}" if isinstance(v, float) else f"  {k:<14} {v}")

    print("\n--- The degree prior ---")
    for k, v in degree_prior(df).items():
        print(f"  {k:<40} {v:.4f}" if isinstance(v, float) else f"  {k:<40} {v}")

    print("\n--- Concentration of the treatment layer ---")
    for k, v in concentration(df).items():
        print(f"  {k:<28} {v:.4f}")

    print("\n--- Spearman, each feature against the leave-one-out prior ---")
    for k, v in feature_vs_prior(df).items():
        print(f"  {k:<8} {v:+.4f}")


if __name__ == "__main__":
    main()
