// Exploratory analysis of Hetionet v1.0 in the local Neo4j instance.
// Every figure quoted in REPORT.md under "The graph" comes from one of these.

// --- Size ---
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

// --- Edge composition by metaedge ---
MATCH ()-[r:RELATES_TO]->()
RETURN r.metaedge AS metaedge, count(*) AS c
ORDER BY c DESC;
// GpBP 559504 (24.9%), AeG 526407 (23.4%), Gr>G 265672 (11.8%), GiG 147164 (6.5%),
// CcSE 138944 (6.2%), AdG 102240, AuG 97848, GpMF 97222, GpPW 84372, GpCC 73566 ...
// Metaedges involving a Gene account for 2095091 of 2250197 relationships = 93.1%.
// Treatment edges are rare by comparison: CtD 755, CpD 390, DrD 543.

// --- Degree centrality: which nodes are the hubs ---
MATCH (n:Entity)
WITH n, COUNT { (n)-[:RELATES_TO]-() } AS deg
RETURN n.name AS name, n.kind AS kind, deg
ORDER BY deg DESC LIMIT 10;
// testis 23879, brain 23633, adrenal gland 23125, blood 20791, heart 19698,
// liver 19448, lung 17968, cerebellum 17304, thyroid gland 17106, lymph node 16910
// All ten are Anatomy nodes, driven by tissue-gene expression edges (AeG/AdG/AuG).

// --- The prediction space: which compounds and diseases have any treatment edge ---
MATCH (c:Entity)-[:RELATES_TO {metaedge:'CtD'}]->(d:Entity)
RETURN count(DISTINCT c) AS treating_compounds,
       count(DISTINCT d) AS treated_diseases,
       count(*)          AS treatment_edges;
// 387 compounds, 77 diseases, 755 treatment edges
