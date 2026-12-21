"""Build the DWPC feature tables.

Vectorised DWPC: pull the relevant edges and degrees out of Neo4j once, then
compute path sums with joins. This reproduces the Cypher implementation in
dwpc.py exactly (agreement to float epsilon, ~1e-16, on every metapath and every
per-fold mask) while running in about a second instead of several minutes,
because it avoids issuing four degree subqueries per path.

dwpc.py remains the readable reference implementation; this is the one that
generates the committed CSVs.
"""
import time
from pathlib import Path
import numpy as np, pandas as pd

from config import local_driver
from schema import METAEDGE_OF, rel

W = 0.4
METAPATHS = {'CbGaD': ('CbG','Gene','DaG'), 'CbGdD': ('CbG','Gene','DdG'),
             'CbGuD': ('CbG','Gene','DuG'), 'CdGaD': ('CdG','Gene','DaG'),
             'CrCtD': ('CrC','Compound','CtD'), 'CtDrD': ('CtD','Disease','DrD')}
NEEDED = sorted({e for mp in METAPATHS.values() for e in (mp[0], mp[2])})


def load_edges():
    """Pull the six metapaths' edges out of the typed graph.

    The rest of this module works in metaedge codes, so the relationship type
    is translated straight back to its code on the way in. That keeps the
    schema change confined to this function.
    """
    types = [rel(code) for code in NEEDED]
    drv = local_driver()
    with drv.session() as s:
        rows = s.run("MATCH (a)-[r]->(b) WHERE type(r) IN $types "
                     "RETURN a.id AS s, b.id AS t, type(r) AS rt",
                     types=types).data()
    drv.close()
    frame = pd.DataFrame(rows)
    frame['m'] = frame.pop('rt').map(METAEDGE_OF)
    return frame


def undirected(edges, metaedge):
    """Both orientations, as Cypher's undirected match sees them."""
    e = edges[edges.m == metaedge]
    return pd.concat([e[['s', 't']],
                      e[['t', 's']].rename(columns={'t': 's', 's': 't'})],
                     ignore_index=True)


def degrees(edges, metaedge, drop_ctd_into=None):
    """Incident-edge count per node for one metaedge, matching COUNT{ (n)-[:M]-() }."""
    e = edges[edges.m == metaedge]
    if drop_ctd_into is not None and metaedge == 'CtD':
        e = e[~e.t.isin(drop_ctd_into)]          # endNode of CtD is the Disease
    return pd.concat([e.s, e.t]).value_counts()


def kind(series):
    return series.str.split('::').str[0]


def dwpc_table(edges, metapath, universe, mask_diseases=None):
    e1, mkind, e2 = METAPATHS[metapath]
    maskset = set(mask_diseases) if mask_diseases else None

    left = undirected(edges, e1)
    left = left[(kind(left.s) == 'Compound') & (kind(left.t) == mkind)]
    right = undirected(edges, e2)
    right = right[(kind(right.s) == mkind) & (kind(right.t) == 'Disease')]

    if maskset:
        if e1 == 'CtD':
            left = left[~left.t.isin(maskset)]
        if e2 == 'CtD':
            right = right[~right.t.isin(maskset)]

    d1 = degrees(edges, e1, maskset); d2 = degrees(edges, e2, maskset)
    left = left.rename(columns={'s': 'c', 't': 'm'})
    right = right.rename(columns={'s': 'm', 't': 'd'})

    paths = left.merge(right, on='m')
    # exclude any path that traverses the focal compound-disease treatment edge
    if e1 == 'CtD':
        paths = paths[~((paths.c == paths.c) & (paths.m == paths.d))]
    if e2 == 'CtD':
        paths = paths[~(paths.m == paths.c)]

    uc, ud = universe
    paths = paths[paths.c.isin(uc) & paths.d.isin(ud)]
    if paths.empty:
        return pd.Series(dtype=float)

    w = (d1.reindex(paths.c).to_numpy() ** W) * (d1.reindex(paths.m).to_numpy() ** W) \
        * (d2.reindex(paths.m).to_numpy() ** W) * (d2.reindex(paths.d).to_numpy() ** W)
    paths = paths.assign(v=1.0 / w)
    return paths.groupby(['c', 'd']).v.sum()


def build(mask_folds=5):
    """Build the full training universe: every (treating compound, treated disease)."""
    from sklearn.model_selection import GroupKFold

    edges = load_edges()
    ctd = edges[edges.m == 'CtD']
    pool_c, pool_d = sorted(set(ctd.s)), sorted(set(ctd.t))
    positives = set(zip(ctd.s, ctd.t))
    pairs = [(c, d) for c in pool_c for d in pool_d]

    df = pd.DataFrame({'compound': [c for c, _ in pairs],
                       'disease':  [d for _, d in pairs]})
    df['label'] = [1 if p in positives else 0 for p in pairs]
    index = pd.MultiIndex.from_arrays([df.compound, df.disease])
    universe = (set(pool_c), set(pool_d))

    for metapath in METAPATHS:
        df[metapath] = (dwpc_table(edges, metapath, universe)
                        .reindex(index).fillna(0.0).to_numpy())

    df['fold'] = -1
    splitter = GroupKFold(n_splits=mask_folds)
    for k, (_, test) in enumerate(splitter.split(df, df.label, groups=df.disease)):
        mask = sorted(set(df.disease.iloc[test]))
        df.loc[df.index[test], 'fold'] = k
        df[f'CtDrD_fold{k}'] = (dwpc_table(edges, 'CtDrD', universe, mask_diseases=mask)
                                .reindex(index).fillna(0.0).to_numpy())
    return df


if __name__ == '__main__':
    out = Path(__file__).resolve().parent.parent / 'data' / 'features_full.csv'
    t0 = time.time()
    frame = build()
    frame.to_csv(out, index=False)
    print(f"wrote {out} {frame.shape}, {int(frame.label.sum())} positives, "
          f"{time.time()-t0:.1f}s")
