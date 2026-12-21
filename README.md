# Hetionet / Rephetio replication

A hands-on replication of the core method behind
[Project Rephetio](https://het.io/repurpose/) (Himmelstein et al.,
*Systematic integration of biomedical knowledge prioritizes drugs for repurposing*,
eLife 2017): scoring compound-disease pairs by degree-weighted path counts (DWPC)
over the [Hetionet](https://het.io/) v1.0 knowledge graph.

Built during an immersion at D&A MedLabs as preparation for working on a
proprietary biomedical knowledge graph. The write-up of what was done and what
the numbers mean is in **[REPORT.md](REPORT.md)**. The exploratory analysis of
the graph itself is in **[dashboard.html](dashboard.html)**, which is a
self-contained page: open it in a browser, no server needed.

## Headline results

Scored over the full training universe of 29,799 compound-disease pairs (755
treatments, 29,044 non-treatments), validated five-fold with whole diseases held
out so that no treatment edge of a held-out disease informs any feature:

| Model | AUROC | AUPRC | Baseline |
| --- | --- | --- | --- |
| Gene metapaths + masked `CtDrD` | 0.833 | 0.177 | 0.025 |
| Gene metapaths only (mechanism alone) | 0.728 | 0.114 | 0.025 |

Under the original study's looser protocol (pair-level CV, only the focal edge
hidden), all six metapaths give AUROC 0.893.

These are lower than the 0.926 of the first run. [REPORT.md](REPORT.md) explains
why, and why the lower numbers are the ones to trust.

For context on what 0.728 is worth: a degree prior that uses no biology at all,
only how many treatments each compound and disease already has, scores AUROC
0.851 when it is allowed to count the edge being predicted, 0.550 once that edge
is removed, and exactly 0.500 under the strict disease holdout used above. The
gene metapaths reach 0.728 in exactly the setting where the prior is worthless.
That comparison, and the rest of the exploratory analysis, is in
[dashboard.html](dashboard.html).

## What is here

| Path | What it is |
| --- | --- |
| `src/config.py` | Paths and Neo4j connections, read from `.env` |
| `src/filter_subgraph.py` | Cuts Hetionet to 14 clinically relevant metaedges |
| `src/load_aura.py` | Pushes that subgraph to Neo4j AuraDB |
| `src/dwpc.py` | Reference DWPC implementation in Cypher, and both protocols |
| `src/build_features.py` | Vectorised DWPC that generates the committed CSVs |
| `src/evaluate.py` | Cross-validation, coefficients, summary statistics |
| `src/exploratory_queries.cypher` | Every graph-level exploratory figure, with its result inline |
| `src/exploratory_analysis.py` | Coverage, concentration and degree-prior analysis, no database needed |
| `dashboard.html` | The exploratory analysis as a self-contained page |
| `notebooks/hetionet_dwpc.ipynb` | The original exploratory session, with outputs |
| `data/features.csv` | First-pass DWPC feature table (4,530 pairs) |
| `data/features_corrected.csv` | Corrected feature table, with per-fold masked CtDrD |
| `data/features_full.csv` | Full 29,799-pair training universe |

Every number in the report regenerates from a committed CSV or a committed query.

## Graph representation

All nodes are stored under a single `:Entity` label with `kind` as a property,
and all relationships as `:RELATES_TO` with the metaedge code as a property.
This is not how Hetionet ships, but it keeps the DWPC Cypher identical across
metapaths: only the `metaedge` parameter changes. The cost is that Neo4j cannot
use label indexes to narrow traversals, which is acceptable at this graph size.

## Reproducing

### 1. Get the data

Hetionet v1.0 is not vendored here. Download the node and edge TSVs from
[hetio/hetionet](https://github.com/hetio/hetionet) (`hetnet/tsv/`) and point
`DATA_DIR` at them.

### 2. Load Neo4j

Load the nodes and edges into a local Neo4j instance under the representation
above. The full graph is 47,031 nodes and 2,250,197 relationships.

### 3. Configure

```bash
cp .env.example .env    # then fill in your own credentials
pip install -r requirements.txt
```

### 4. Run

```bash
python src/evaluate.py              # cross-validation from the committed feature tables
python src/exploratory_analysis.py  # coverage, concentration, degree prior
python src/filter_subgraph.py
python src/load_aura.py     # optional: push the subgraph to AuraDB
```

`evaluate.py` and `exploratory_analysis.py` run from the committed CSVs and need
no database. Regenerating
the feature tables from scratch does need Neo4j running, and takes a few minutes.

## Relationship to upstream

[`Joana-Mansa/hetionet`](https://github.com/Joana-Mansa/hetionet) is a fork of
the upstream data repository, kept only as a data source. This repository is the
replication work and does not share history with it.

## Licence

Code here is MIT. Hetionet itself is CC0 for the data and CC BY 4.0 for the
metagraph; see the upstream repository for details.
