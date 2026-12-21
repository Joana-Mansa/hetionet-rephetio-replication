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

A second strand asks whether a small local language model can query the same
graph in natural language: `notebooks/graphrag_ollama.ipynb`.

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
| `src/schema.py` | The metaedge-to-relationship-type table, and a check that a connected graph matches it |
| `src/remodel_to_typed.cypher` | Migration from the original uniform schema to the typed one |
| `src/filter_subgraph.py` | Cuts Hetionet to 14 clinically relevant metaedges |
| `src/load_aura.py` | Pushes that subgraph to Neo4j AuraDB |
| `src/dwpc.py` | Reference DWPC implementation in Cypher, and both protocols |
| `src/build_features.py` | Vectorised DWPC that generates the committed CSVs |
| `src/evaluate.py` | Cross-validation, coefficients, summary statistics |
| `src/exploratory_queries.cypher` | Every graph-level exploratory figure, with its result inline |
| `src/exploratory_analysis.py` | Coverage, concentration and degree-prior analysis, no database needed |
| `dashboard.html` | The exploratory analysis as a self-contained page |
| `notebooks/hetionet_dwpc.ipynb` | The original exploratory session, with outputs. Targets the pre-remodelling schema |
| `notebooks/graphrag_ollama.ipynb` | GraphRAG over the graph with a local 3B model, with outputs |
| `data/features.csv` | First-pass DWPC feature table (4,530 pairs) |
| `data/features_corrected.csv` | Corrected feature table, with per-fold masked CtDrD |
| `data/features_full.csv` | Full 29,799-pair training universe |

Every number in the report regenerates from a committed CSV or a committed query.

## Graph representation

The graph is stored in a **typed** schema: one label per node type, one
relationship type per metaedge, and no relationship properties. `src/schema.py`
holds the mapping and `python src/schema.py` checks that a connected graph
matches it.

It was first loaded in a uniform schema instead, with every node under a single
`:Entity` label carrying `kind` as a property and every relationship as
`:RELATES_TO` carrying the metaedge code as a property. That kept the DWPC
Cypher identical across metapaths, since only a parameter changed.

It was remodelled to the typed form to make the graph legible to a language
model writing its own queries, which the GraphRAG work needed: a single
`:Entity` label and a single `:RELATES_TO` type give a model nothing to reason
about. `src/remodel_to_typed.cypher` is the migration and carries its own
verification. The remodelling is lossless, and the check is that every one of
the 24 metaedge counts is unchanged and the committed feature tables still
regenerate bit for bit, to within floating-point epsilon.

Two consequences worth knowing:

- **The `metaedge` property no longer exists.** A query written against the old
  schema matches an unknown relationship type, which Neo4j reports as a warning
  and not an error, so it returns zero rows and looks like a result. Everything
  in `src/` has been ported; `notebooks/hetionet_dwpc.ipynb` has not, and is
  kept as the record of the original run.
- **Degree scoped to a metaedge is now cheaper.** `COUNT { (g)-[:ASSOCIATES_GENE]-() }`
  is answered from Neo4j's relationship-type counts, where the property-filtered
  equivalent had to walk every edge on the node.

## GraphRAG with a local model

`notebooks/graphrag_ollama.ipynb` puts `qwen2.5-coder:3b` in front of the graph
through Ollama, locally, with no API key and no data leaving the machine. Two
routes: hand-written Cypher that the model only phrases, and Text2Cypher where
the model writes the query from the schema. Temperature 0, three repeats per
measurement, and correctness scored against hand-written ground-truth counts.

Three results:

| Question | Result |
| --- | --- |
| Does the answer contain what was retrieved? | `Answer in three sentences` silently dropped 7 of 10 retrieved drugs, identically in all three repeats. Asking for a complete list recovered all 10 |
| How do you make a 3B model get edge direction right? | A worked example did it (18/18 exact). An explicit instruction did nothing at all: it scored identically to no instruction, 9/18, and never once produced the syntax it demanded |
| What does an incomplete schema cost? | Omitting 6 of 24 relationship types hid 44% of the graph and produced confident wrong answers rather than errors |

The third is the one worth carrying forward. Asked which anatomies upregulate
CD52, a lymphocyte marker, the full schema answers lymph node, blood and bone
marrow. The schema missing that relationship type substituted a two-hop path
through Disease and returned ureter, gonad and renal vein: well-formed Cypher,
real node names, a tidy list, and unrelated to the question. Nothing in the
output distinguishes the two.

## Reproducing

### 1. Get the data

Hetionet v1.0 is not vendored here. Download the node and edge TSVs from
[hetio/hetionet](https://github.com/hetio/hetionet) (`hetnet/tsv/`) and point
`DATA_DIR` at them.

### 2. Load Neo4j

Load the nodes and edges into a local Neo4j instance. The full graph is 47,031
nodes and 2,250,197 relationships. If you load it in the uniform `:Entity` form,
run `src/remodel_to_typed.cypher` to convert it; either way,
`python src/schema.py` confirms the result is what the code expects.

### 3. Configure

```bash
cp .env.example .env    # then fill in your own credentials
pip install -r requirements.txt
```

### 4. Run

```bash
python src/evaluate.py              # cross-validation from the committed feature tables
python src/exploratory_analysis.py  # coverage, concentration, degree prior
python src/schema.py                # confirm the connected graph is the typed one
python src/filter_subgraph.py
python src/load_aura.py             # optional: push the subgraph to AuraDB
```

The GraphRAG notebook additionally needs [Ollama](https://ollama.com) running
with the model pulled:

```bash
ollama pull qwen2.5-coder:3b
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
