// Exploratory analysis of Hetionet v1.0 in the local Neo4j instance.
// Every graph-level figure quoted in REPORT.md and dashboard.html comes from one of these.
// Figures derived from the feature tables instead come from src/exploratory_analysis.py.
//
// Note on schema: relationships carry only a `metaedge` property in this load.
// There is no `source` or `license` property, so per-database provenance cannot be
// broken down from the graph as loaded.


// ===========================================================================
// 1. SCALE AND COMPOSITION
// ===========================================================================

MATCH (n:Entity) RETURN count(n) AS nodes;
// 47031

MATCH ()-[r:RELATES_TO]->() RETURN count(r) AS relationships;
// 2250197

// --- Node composition by type ---
MATCH (n:Entity)
RETURN n.kind AS kind, count(*) AS c
ORDER BY c DESC;
// Gene 20945 (44.5%), Biological Process 11381 (24.2%), Side Effect 5734 (12.2%),
// Molecular Function 2884, Pathway 1822, Compound 1552, Cellular Component 1391,
// Symptom 438, Anatomy 402, Pharmacologic Class 345, Disease 137 (0.3%)

// --- Edge composition: all 24 metaedges, with their endpoint types ---
MATCH (a:Entity)-[r:RELATES_TO]->(b:Entity)
RETURN r.metaedge AS metaedge, a.kind AS src, b.kind AS dst, count(*) AS c
ORDER BY c DESC;
// GpBP 559504, AeG 526407, Gr>G 265672, GiG 147164, CcSE 138944, AdG 102240,
// AuG 97848, GpMF 97222, GpPW 84372, GpCC 73566, GcG 61690, CdG 21102, CuG 18756,
// DaG 12623, CbG 11571, DuG 7731, DdG 7623, CrC 6486, DlA 3602, DpS 3357,
// PCiC 1029, CtD 755, DrD 543, CpD 390
//
// Metaedges involving a Gene account for 2095091 of 2250197 relationships = 93.1%.
// Treatment edges are rare by comparison: 2250197 / 755 = one CtD edge per 2980 edges.


// ===========================================================================
// 2. DEGREE STRUCTURE
// ===========================================================================

// --- Degree distribution by order of magnitude ---
MATCH (n:Entity)
WITH COUNT { (n)-[:RELATES_TO]-() } AS deg
WITH CASE WHEN deg < 1 THEN 0 ELSE toInteger(floor(log10(deg))) END AS bucket
RETURN bucket, count(*) AS c ORDER BY bucket;
// 1 to 9: 16277;  10 to 99: 18904;  100 to 999: 11703;
// 1,000 to 9,999: 109;  10,000 and above: 38

// --- Degree summary per node type: this is the key structural finding ---
MATCH (n:Entity)
WITH n.kind AS kind, COUNT { (n)-[:RELATES_TO]-() } AS deg
RETURN kind,
       count(*) AS n,
       min(deg) AS dmin,
       percentileCont(deg, 0.5) AS median,
       percentileCont(deg, 0.9) AS p90,
       max(deg) AS dmax,
       avg(deg) AS mean,
       sum(CASE WHEN deg = 0 THEN 1 ELSE 0 END) AS isolated
ORDER BY n DESC;
// kind                 n      median   max     mean     isolated
// Gene                 20945  82       9372    122.7    1800
// Biological Process   11381  10       999     49.2     0
// Side Effect          5734   3        932     24.2     33
// Molecular Function   2884   6        955     33.7     0
// Pathway              1822   23       1956    46.3     0
// Compound             1552   75       1140    132.4    14
// Cellular Component   1391   9        1000    52.9     0
// Symptom              438    5        49      7.7      23
// Anatomy              402    15       23879   1816.2   2
// Pharmacologic Class  345    1        22      3.0      0
// Disease              137    151      1159    271.3    1
//
// Anatomy is the outlier: median degree 15 but maximum 23879, a factor of 1592,
// and a mean of 1816 that sits 121x above its own median. This is a measurement
// artifact (tissue-gene expression), not biology, and it is the direct motivation
// for degree damping in the DWPC.

// --- Degree centrality: which nodes are the hubs ---
MATCH (n:Entity)
WITH n, COUNT { (n)-[:RELATES_TO]-() } AS deg
RETURN n.name AS name, n.kind AS kind, deg
ORDER BY deg DESC LIMIT 12;
// testis 23879, brain 23633, adrenal gland 23125, blood 20791, heart 19698,
// liver 19448, lung 17968, cerebellum 17304, thyroid gland 17106, lymph node 16910,
// adipose tissue 16723, pituitary gland 15971
// All twelve are Anatomy nodes, driven by tissue-gene expression edges (AeG/AdG/AuG).

// --- Highest-degree gene, for the same reason ---
MATCH (n:Entity {kind:'Gene'})
WITH n, COUNT { (n)-[:RELATES_TO]-() } AS deg
RETURN n.name AS name, deg ORDER BY deg DESC LIMIT 5;
// UBC 9372, APP 2432, PCNA 2146, CDC20 2051, RPS4Y1 1963
// UBC (ubiquitin C) is a canonical promiscuous interactor: a path through it
// carries almost no evidence.


// ===========================================================================
// 3. THE TREATMENT LAYER
// ===========================================================================

// --- The prediction space: which compounds and diseases have any treatment edge ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
RETURN count(DISTINCT c) AS treating_compounds,
       count(DISTINCT d) AS treated_diseases,
       count(*)          AS treatment_edges;
// 387 compounds, 77 diseases, 755 treatment edges
// 387 * 77 = 29799 candidate pairs, of which 755 are positive: density 2.53%.

// --- Treatments per disease ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
WITH d, count(c) AS k
RETURN min(k) AS kmin, percentileCont(k, 0.5) AS median, avg(k) AS mean, max(k) AS kmax;
// min 1, median 7, mean 9.81, max 68

MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
WITH d, count(c) AS k
RETURN d.name AS name, k ORDER BY k DESC LIMIT 15;
// hypertension 68, hematologic cancer 51, asthma 37, breast cancer 29,
// coronary artery disease 28, epilepsy syndrome 25, type 2 diabetes mellitus 22,
// glaucoma 21, prostate cancer 21, psoriasis 21, lung cancer 16, ulcerative colitis 16,
// atopic dermatitis 16, rheumatoid arthritis 15, allergic rhinitis 15

// --- Diseases treated per compound ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
WITH c, count(d) AS k
RETURN min(k) AS kmin, percentileCont(k, 0.5) AS median, avg(k) AS mean, max(k) AS kmax;
// min 1, median 1, mean 1.95, max 19
// The median compound treats exactly ONE disease. This matters: it is why a
// leave-one-out degree prior collapses (see src/exploratory_analysis.py).

MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
WITH c, count(d) AS k
RETURN c.name AS name, k ORDER BY k DESC LIMIT 15;
// Methotrexate 19, Doxorubicin 17, Prednisone 15, Epirubicin 14, Prednisolone 13,
// Triamcinolone 12, Dexamethasone 11, Betamethasone 11, Etoposide 11, Dactinomycin 10,
// Methylprednisolone 10, Docetaxel 9, Carboplatin 9, Cisplatin 8, Hydrocortisone 8
// Broad immunosuppressants and cytotoxics, not versatile targeted drugs.

// --- Do palliative and therapeutic edges overlap? ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CpD'}]->(d:Entity)
WITH c, d
OPTIONAL MATCH (c)-[t:RELATES_TO {metaedge:'CtD'}]->(d)
RETURN count(*) AS palliative_edges, count(t) AS also_therapeutic;
// 390 palliative edges, 0 of which are also therapeutic.
// The two relations are disjoint, not graded.

// --- Similarity layers, which the CrCtD and CtDrD metapaths traverse ---
MATCH (a:Entity)-[:RELATES_TO {metaedge:'DrD'}]-(b:Entity)
WITH a, count(DISTINCT b) AS k
RETURN count(*) AS diseases_with_drd, avg(k) AS mean_k, max(k) AS max_k;
// 129 of 137 diseases have at least one DrD edge, mean 8.4 neighbours, max 33

MATCH (a:Entity)-[:RELATES_TO {metaedge:'CrC'}]-(b:Entity)
WITH a, count(DISTINCT b) AS k
RETURN count(*) AS compounds_with_crc, avg(k) AS mean_k, max(k) AS max_k;
// 1281 of 1552 compounds have at least one CrC edge, mean 10.1 neighbours, max 58


// ===========================================================================
// 4. DOES GENE-LEVEL BIOLOGY LINE UP WITH KNOWN TREATMENTS?
// ===========================================================================

// For each known treatment, does the compound bind a gene the disease is
// associated with? This is the CbGaD metapath reduced to a yes/no question.
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
WITH c, d
OPTIONAL MATCH (c)-[:RELATES_TO {metaedge:'CbG'}]->(g:Entity)<-[:RELATES_TO {metaedge:'DaG'}]-(d)
WITH c, d, count(DISTINCT g) AS shared
RETURN sum(CASE WHEN shared > 0 THEN 1 ELSE 0 END) AS pairs_with_shared_gene,
       count(*) AS total_pairs,
       avg(shared) AS mean_shared;
// 464 of 755 treatment pairs (61.5%) share at least one gene; mean 1.70 shared genes.
//
// The matching background rate over the 29044 non-treatment pairs is 24.0%
// (6978 pairs). That figure is computed in src/exploratory_analysis.py from
// data/features_full.csv, where a nonzero CbGaD value means exactly "shares at
// least one gene". The two routes agree on the positive count of 464, which is
// a useful cross-check of the vectorised feature build against Cypher.
//
// Enrichment is therefore 61.5% / 24.0% = 2.6x. Real, but far from decisive:
// 24% of random pairs in this space already share a gene.


// ===========================================================================
// 5. ONE DISEASE UP CLOSE: MULTIPLE SCLEROSIS
// ===========================================================================
// Aggregates hide what a single row of the prediction problem looks like.

// --- Isolated nodes: present in the graph, connected to nothing ---
MATCH (n:Entity)
WITH n.kind AS kind, COUNT { (n)-[:RELATES_TO]-() } AS deg
WHERE deg = 0
RETURN kind, count(*) AS isolated ORDER BY isolated DESC;
// Gene 1800, Side Effect 33, Symptom 23, Compound 14, Anatomy 2, Disease 1
// 1873 isolated nodes in total. The 1800 isolated genes are 8.6% of all genes:
// named by some source database but carrying no edge any path could traverse.

// --- Where MS sits among diseases by degree ---
MATCH (d:Entity {kind:'Disease'})
WITH d, COUNT { (d)-[:RELATES_TO]-() } AS deg
RETURN percentileCont(deg, 0.25) AS p25, percentileCont(deg, 0.5) AS median,
       percentileCont(deg, 0.75) AS p75, max(deg) AS dmax;
// p25 65, median 151, p75 444, max 1159

MATCH (d:Entity {name:'multiple sclerosis'})
RETURN COUNT { (d)-[:RELATES_TO]-() } AS degree;
// 317: above the median, below the upper quartile. Moderately well studied.

// --- Everything the graph knows about MS, broken down by relation ---
MATCH (d:Entity {kind:'Disease', name:'multiple sclerosis'})-[r:RELATES_TO]-(n:Entity)
RETURN r.metaedge AS metaedge, n.kind AS kind, count(*) AS edges
ORDER BY edges DESC;
// DaG Gene 150, DpS Symptom 78, DlA Anatomy 39, CpD Compound 22,
// DdG Gene 16, CtD Compound 11, DrD Disease 1
// 317 edges to 316 distinct neighbours.

// --- The 11 compounds that treat MS ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(:Entity {name:'multiple sclerosis'})
RETURN c.name AS compound ORDER BY compound;
// Azathioprine, Betamethasone, Cladribine, Dexamethasone, Fingolimod, Methotrexate,
// Methylprednisolone, Mitoxantrone, Prednisolone, Prednisone, Triamcinolone
// Eight of the eleven are broad immunosuppressants or corticosteroids used across
// many autoimmune diseases. Only fingolimod, cladribine and mitoxantrone are
// specific to MS.

// --- How wide is the similarity route for MS? ---
MATCH (:Entity {name:'multiple sclerosis'})-[:RELATES_TO {metaedge:'DrD'}]-(o:Entity)
RETURN o.name AS similar_disease;
// amyotrophic lateral sclerosis, and nothing else.

MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(:Entity {name:'amyotrophic lateral sclerosis'})
RETURN c.name AS compound;
// Riluzole, and nothing else.
//
// So the entire CtDrD feature, for all 387 candidate compounds scored against MS,
// rests on one path: Riluzole treats ALS, ALS resembles MS. A feature that scores
// AUROC 0.692 across the whole table can be near-useless for a specific disease.

// --- How common is that? ---
MATCH (a:Entity {kind:'Disease'})
WITH a, COUNT { (a)-[:RELATES_TO {metaedge:'DrD'}]-() } AS k
WHERE k <= 1
RETURN k, count(*) AS diseases ORDER BY k;
// 0 neighbours: 8 diseases.  1 neighbour: 8 diseases.
// 16 of 137 diseases have a similarity route that is one path wide or absent.
