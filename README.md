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
treatments, 29,044 non-treatments). Features are degree-weighted path counts over
metapaths selected by the gain they show against five degree-preserving
permutations of Hetionet, combined with a permutation-estimated degree prior in an
elastic net, which is how the original method works.

| Protocol | Model | AUROC |
| --- | --- | --- |
| Pair-level, as the paper | Degree prior alone | 0.850 |
| Pair-level, as the paper | DWPC, 52 selected metapaths | 0.942 |
| Pair-level, as the paper | **DWPC + prior** | **0.947** |
| Whole diseases held out | Degree prior alone | 0.844 |
| Whole diseases held out | DWPC, 35 mechanism-only metapaths | 0.749 |
| Whole diseases held out | **DWPC + prior** | **0.880** |

The original reports **0.974** under the pair-level protocol. It drew its features
from all 1,206 enumerated metapaths; memory limits confined this replication to
the 134 of length 2 and 3, which is the main reason for the remaining gap.

The disease-grouped rows are stricter than anything the paper reports: no
treatment edge belonging to a held-out disease informs any feature. The number to
read there is not either model alone but the distance between them. The prior
alone reaches 0.844, and the 35 mechanism-only metapaths lift it to 0.880, so
gene-level biology adds a real increment on top of a strong degree baseline.

An earlier pass using six hand-picked metapaths and no permutation testing is
kept in [REPORT.md](REPORT.md) alongside this one, because the difference between
them is itself a finding. One of those six, `CbGdD`, turns out to score below its
own degree-preserving null and carries no signal at all.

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
| `src/extract_dwpc.py` | DWPC for every Compound-Disease metapath on one hetnet, via hetmatpy |
| `src/select_metapaths.py` | Delta AUROC against the permuted hetnets, with Benjamini-Hochberg FDR |
| `src/prior.py` | XSwap degree prior from 744,975 permutations of the treatment network |
| `src/model_rephetio.py` | Elastic net with an unpenalised prior, nested CV under both protocols |
| `data/features.csv` | First-pass DWPC feature table (4,530 pairs) |
| `data/features_corrected.csv` | Corrected feature table, with per-fold masked CtDrD |
| `data/features_full.csv` | Full 29,799-pair training universe |

| `data/metapath_selection.csv` | Real, permuted and delta AUROC per metapath, with FDR |
| `data/prior.csv` | The degree prior per pair, raw and logit |
| `data/model_results.csv` | AUROC for all six model and protocol combinations |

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

### 5. The permutation pipeline

The headline table regenerates from `data/metapath_selection.csv`,
`data/prior.csv` and `data/model_results.csv`, all committed. Rebuilding them
from scratch needs the six published hetnets, about 83 MB, which are not
committed and need no database:

```bash
mkdir -p data/hetnets
curl -L -o data/hetnets/hetionet-v1.0.json.bz2 \
  https://github.com/hetio/hetionet/raw/main/hetnet/json/hetionet-v1.0.json.bz2
for n in 1 2 3 4 5; do
  curl -L -o data/hetnets/hetionet-v1.0-perm-$n.json.bz2 \
    https://github.com/hetio/hetionet/raw/main/hetnet/permuted/json/hetionet-v1.0-perm-$n.json.bz2
done

# DWPC for every length-2 and length-3 metapath, on each of the six networks.
# Each line is skipped if its output already exists, so an interrupted run resumes.
run() {
  [ -f "data/dwpc/dwpc-$2.csv.gz" ] && { echo "skip $2"; return; }
  python -I src/extract_dwpc.py "$1" "$2" data/features_full.csv data/dwpc 3
}
run data/hetnets/hetionet-v1.0.json.bz2 real
for n in 1 2 3 4 5; do
  run "data/hetnets/hetionet-v1.0-perm-$n.json.bz2" "perm-$n"
done

python -I src/select_metapaths.py data/dwpc data/metapath_selection.csv
python -I src/prior.py data/features_full.csv data/prior.csv 744975
python src/model_rephetio.py \
  data/dwpc/dwpc-real.csv.gz data/metapath_selection.csv data/prior.csv data
```

Budget real time for this. DWPC extraction is about 3 minutes per network, the
prior about 40 minutes, and the nested cross-validation roughly 5.5 hours, almost
all of it in the two models that carry all 52 metapaths.

## Relationship to upstream

[`Joana-Mansa/hetionet`](https://github.com/Joana-Mansa/hetionet) is a fork of
the upstream data repository, kept only as a data source. This repository is the
replication work and does not share history with it.

## Licence

Code here is MIT. Hetionet itself is CC0 for the data and CC BY 4.0 for the
metagraph; see the upstream repository for details.
