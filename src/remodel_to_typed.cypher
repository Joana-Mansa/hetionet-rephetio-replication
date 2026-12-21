// Remodel the Hetionet load from the uniform schema to the typed schema.
//
// Before: every node :Entity with a `kind` property, every relationship
//         :RELATES_TO with a `metaedge` property.
// After:  one label per node type, one relationship type per metaedge, and
//         no relationship properties. Node properties id/name/kind are kept,
//         so `kind` stays available as a convenience alongside the label.
//
// This is the migration that takes the one state to the other. It is written
// out in full rather than generated at runtime because Cypher cannot
// parameterise a label or a relationship type, and 24 explicit statements are
// easier to audit than a procedure call that hides them.
//
// Run the statements in order. Section 3 is the point of no return: until it
// runs, both schemas are present and either will answer queries.
//
// Generated from the METAEDGES table in src/schema.py. Edit that, not this.


// ===========================================================================
// 0. BEFORE: record what the graph holds, so the migration can be checked
// ===========================================================================

MATCH (n:Entity) RETURN count(n) AS nodes;
// 47031

MATCH ()-[r:RELATES_TO]->() RETURN r.metaedge AS metaedge, count(*) AS c
ORDER BY c DESC;
// 24 rows summing to 2250197. These counts are the migration's acceptance test;
// section 4 checks the typed graph reproduces every one of them.


// ===========================================================================
// 1. NODE LABELS: one per node kind
// ===========================================================================
// Each statement is a no-op if it has already run, so the section is safe to
// repeat. 47031 nodes is small enough that none of these need batching.

MATCH (n:Entity {kind:'Anatomy'}) SET n:Anatomy;
MATCH (n:Entity {kind:'Biological Process'}) SET n:BiologicalProcess;
MATCH (n:Entity {kind:'Cellular Component'}) SET n:CellularComponent;
MATCH (n:Entity {kind:'Compound'}) SET n:Compound;
MATCH (n:Entity {kind:'Disease'}) SET n:Disease;
MATCH (n:Entity {kind:'Gene'}) SET n:Gene;
MATCH (n:Entity {kind:'Molecular Function'}) SET n:MolecularFunction;
MATCH (n:Entity {kind:'Pathway'}) SET n:Pathway;
MATCH (n:Entity {kind:'Pharmacologic Class'}) SET n:PharmacologicClass;
MATCH (n:Entity {kind:'Side Effect'}) SET n:SideEffect;
MATCH (n:Entity {kind:'Symptom'}) SET n:Symptom;

// Check every node was labelled before going further.
MATCH (n:Entity) WHERE size(labels(n)) = 1 RETURN count(n) AS unlabelled;
// 0


// ===========================================================================
// 2. RELATIONSHIP TYPES: one per metaedge
// ===========================================================================
// The new relationship keeps the direction of the old one, so startNode and
// endNode still report what they reported before. No properties are carried
// across: the metaedge code is now the relationship type itself, and storing
// it twice would be two facts that nothing keeps in step.
//
// CALL { ... } IN TRANSACTIONS keeps the larger metaedges from building a
// single transaction big enough to exhaust the heap. GpBP alone is 559504
// relationships.

// DaG: Disease -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'DaG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:ASSOCIATES_GENE]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CbG: Compound -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'CbG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:BINDS]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CcSE: Compound -> SideEffect
MATCH (a)-[r:RELATES_TO {metaedge:'CcSE'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:CAUSES_SIDE_EFFECT]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GcG: Gene -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'GcG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:COVARIES]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CdG: Compound -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'CdG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:DOWNREGULATES_GENE]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// AdG: Anatomy -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'AdG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:DOWNREGULATES_IN_ANATOMY]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// DdG: Disease -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'DdG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:DOWNREGULATES_IN_DISEASE]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// AeG: Anatomy -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'AeG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:EXPRESSES]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// PCiC: PharmacologicClass -> Compound
MATCH (a)-[r:RELATES_TO {metaedge:'PCiC'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:INCLUDES]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GiG: Gene -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'GiG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:INTERACTS]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// DlA: Disease -> Anatomy
MATCH (a)-[r:RELATES_TO {metaedge:'DlA'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:LOCALISES_TO]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CpD: Compound -> Disease
MATCH (a)-[r:RELATES_TO {metaedge:'CpD'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PALLIATES]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GpBP: Gene -> BiologicalProcess
MATCH (a)-[r:RELATES_TO {metaedge:'GpBP'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PARTICIPATES_BP]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GpCC: Gene -> CellularComponent
MATCH (a)-[r:RELATES_TO {metaedge:'GpCC'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PARTICIPATES_CC]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GpMF: Gene -> MolecularFunction
MATCH (a)-[r:RELATES_TO {metaedge:'GpMF'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PARTICIPATES_MF]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// GpPW: Gene -> Pathway
MATCH (a)-[r:RELATES_TO {metaedge:'GpPW'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PARTICIPATES_PATHWAY]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// DpS: Disease -> Symptom
MATCH (a)-[r:RELATES_TO {metaedge:'DpS'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:PRESENTS_SYMPTOM]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// Gr>G: Gene -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'Gr>G'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:REGULATES]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CrC: Compound -> Compound
MATCH (a)-[r:RELATES_TO {metaedge:'CrC'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:RESEMBLES_COMPOUND]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// DrD: Disease -> Disease
MATCH (a)-[r:RELATES_TO {metaedge:'DrD'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:RESEMBLES_DISEASE]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CtD: Compound -> Disease
MATCH (a)-[r:RELATES_TO {metaedge:'CtD'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:TREATS]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// CuG: Compound -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'CuG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:UPREGULATES_GENE]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// AuG: Anatomy -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'AuG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:UPREGULATES_IN_ANATOMY]->(b) } IN TRANSACTIONS OF 10000 ROWS;

// DuG: Disease -> Gene
MATCH (a)-[r:RELATES_TO {metaedge:'DuG'}]->(b)
CALL { WITH a, r, b CREATE (a)-[:UPREGULATES_IN_DISEASE]->(b) } IN TRANSACTIONS OF 10000 ROWS;


// ===========================================================================
// 3. DROP THE OLD SCHEMA
// ===========================================================================
// Only after section 4 has been run against a graph still holding both forms,
// if you want the check to be reversible. Once these run, the untyped schema
// is gone and any query written against it returns zero rows in silence.

MATCH ()-[r:RELATES_TO]->()
CALL { WITH r DELETE r } IN TRANSACTIONS OF 10000 ROWS;

MATCH (n:Entity) REMOVE n:Entity;


// ===========================================================================
// 4. AFTER: verify the migration lost nothing
// ===========================================================================
// src/schema.py runs all of this as a single command:  python src/schema.py

MATCH (n) RETURN count(n) AS nodes;
// 47031, unchanged

MATCH ()-[r]->() RETURN count(r) AS relationships;
// 2250197, unchanged

MATCH (n) RETURN size(labels(n)) AS labels, count(*) AS c ORDER BY labels;
// 1 label on all 47031 nodes: no node picked up two, none kept :Entity

MATCH ()-[r]->() UNWIND keys(r) AS k RETURN k, count(*) AS c;
// no rows: relationships carry no properties at all

MATCH ()-[r]->() RETURN type(r) AS t, count(*) AS c ORDER BY c DESC;
// 24 rows. Each must equal its metaedge count from section 0:
//   ASSOCIATES_GENE            = DaG
//   BINDS                      = CbG
//   CAUSES_SIDE_EFFECT         = CcSE
//   COVARIES                   = GcG
//   DOWNREGULATES_GENE         = CdG
//   DOWNREGULATES_IN_ANATOMY   = AdG
//   DOWNREGULATES_IN_DISEASE   = DdG
//   EXPRESSES                  = AeG
//   INCLUDES                   = PCiC
//   INTERACTS                  = GiG
//   LOCALISES_TO               = DlA
//   PALLIATES                  = CpD
//   PARTICIPATES_BP            = GpBP
//   PARTICIPATES_CC            = GpCC
//   PARTICIPATES_MF            = GpMF
//   PARTICIPATES_PATHWAY       = GpPW
//   PRESENTS_SYMPTOM           = DpS
//   REGULATES                  = Gr>G
//   RESEMBLES_COMPOUND         = CrC
//   RESEMBLES_DISEASE          = DrD
//   TREATS                     = CtD
//   UPREGULATES_GENE           = CuG
//   UPREGULATES_IN_ANATOMY     = AuG
//   UPREGULATES_IN_DISEASE     = DuG

