"""The Hetionet schema as loaded in Neo4j, and the mapping between the two
representations this project has used.

The graph was first loaded in a uniform form: every node under a single
`:Entity` label with its type in a `kind` property, and every relationship as
`:RELATES_TO` with the metaedge code in a `metaedge` property. That kept the
DWPC Cypher identical across metapaths, since only a parameter changed.

It was later remodelled to a typed form: one label per node type, one
relationship type per metaedge, and no relationship properties at all. The
remodelling is lossless, and `src/remodel_to_typed.cypher` is the migration
that performs it, with the verification queries that confirm it.

Two things changed that matter to code:

1. `metaedge` no longer exists. A query matching `[:RELATES_TO {metaedge:'CbG'}]`
   returns zero rows against the typed graph, and returns them without error,
   because Neo4j treats an unknown relationship type as a warning rather than a
   failure. Silent, not loud.
2. Relationship types cannot be parameterised in Cypher the way a property value
   can, so queries that varied by metaedge now vary by query text. Everything
   here builds that text from the tables below rather than interpolating a
   caller's string.

The typed form costs a little more code at the query-building step and buys back
more than it costs: degree scoped to a metaedge becomes a relationship-type
count that Neo4j answers from its own counts store instead of by walking edges.
"""

# metaedge code -> (relationship type, start node label, end node label)
#
# Hetionet's 24 metaedges. The direction recorded here is the direction the
# edges were created in, which is the direction `startNode`/`endNode` report.
METAEDGES = {
    "AdG":  ("DOWNREGULATES_IN_ANATOMY", "Anatomy", "Gene"),
    "AeG":  ("EXPRESSES", "Anatomy", "Gene"),
    "AuG":  ("UPREGULATES_IN_ANATOMY", "Anatomy", "Gene"),
    "CbG":  ("BINDS", "Compound", "Gene"),
    "CcSE": ("CAUSES_SIDE_EFFECT", "Compound", "SideEffect"),
    "CdG":  ("DOWNREGULATES_GENE", "Compound", "Gene"),
    "CpD":  ("PALLIATES", "Compound", "Disease"),
    "CrC":  ("RESEMBLES_COMPOUND", "Compound", "Compound"),
    "CtD":  ("TREATS", "Compound", "Disease"),
    "CuG":  ("UPREGULATES_GENE", "Compound", "Gene"),
    "DaG":  ("ASSOCIATES_GENE", "Disease", "Gene"),
    "DdG":  ("DOWNREGULATES_IN_DISEASE", "Disease", "Gene"),
    "DlA":  ("LOCALISES_TO", "Disease", "Anatomy"),
    "DpS":  ("PRESENTS_SYMPTOM", "Disease", "Symptom"),
    "DrD":  ("RESEMBLES_DISEASE", "Disease", "Disease"),
    "DuG":  ("UPREGULATES_IN_DISEASE", "Disease", "Gene"),
    "GcG":  ("COVARIES", "Gene", "Gene"),
    "GiG":  ("INTERACTS", "Gene", "Gene"),
    "GpBP": ("PARTICIPATES_BP", "Gene", "BiologicalProcess"),
    "GpCC": ("PARTICIPATES_CC", "Gene", "CellularComponent"),
    "GpMF": ("PARTICIPATES_MF", "Gene", "MolecularFunction"),
    "GpPW": ("PARTICIPATES_PATHWAY", "Gene", "Pathway"),
    "Gr>G": ("REGULATES", "Gene", "Gene"),
    "PCiC": ("INCLUDES", "PharmacologicClass", "Compound"),
}

# Node `kind` values as they appear in the TSV distribution, mapped to the
# labels used in the typed graph. The `kind` property is still present on every
# node after the remodelling, so queries may use either.
KIND_TO_LABEL = {
    "Anatomy": "Anatomy",
    "Biological Process": "BiologicalProcess",
    "Cellular Component": "CellularComponent",
    "Compound": "Compound",
    "Disease": "Disease",
    "Gene": "Gene",
    "Molecular Function": "MolecularFunction",
    "Pathway": "Pathway",
    "Pharmacologic Class": "PharmacologicClass",
    "Side Effect": "SideEffect",
    "Symptom": "Symptom",
}

REL_TYPE = {code: rel for code, (rel, _, _) in METAEDGES.items()}
METAEDGE_OF = {rel: code for code, rel in REL_TYPE.items()}
LABEL_TO_KIND = {label: kind for kind, label in KIND_TO_LABEL.items()}


def rel(metaedge):
    """Relationship type for a metaedge code, rejecting anything unrecognised.

    Query text is built by substitution, so this is the one place that decides
    what may be substituted in. An unknown code raises here rather than becoming
    a query that quietly matches nothing.
    """
    try:
        return REL_TYPE[metaedge]
    except KeyError:
        raise KeyError(
            f"unknown metaedge {metaedge!r}; expected one of "
            f"{', '.join(sorted(REL_TYPE))}"
        ) from None


def label(kind):
    """Node label for a TSV `kind` value, rejecting anything unrecognised."""
    try:
        return KIND_TO_LABEL[kind]
    except KeyError:
        raise KeyError(
            f"unknown node kind {kind!r}; expected one of "
            f"{', '.join(sorted(KIND_TO_LABEL))}"
        ) from None


# Counts verified against the live typed graph on 2026-12-21. Every one matches
# the metaedge count recorded before the remodelling, which is what establishes
# that the migration lost nothing.
EXPECTED_EDGE_COUNTS = {
    "GpBP": 559504, "AeG": 526407, "Gr>G": 265672, "GiG": 147164,
    "CcSE": 138944, "AdG": 102240, "AuG": 97848, "GpMF": 97222,
    "GpPW": 84372, "GpCC": 73566, "GcG": 61690, "CdG": 21102,
    "CuG": 18756, "DaG": 12623, "CbG": 11571, "DuG": 7731,
    "DdG": 7623, "CrC": 6486, "DlA": 3602, "DpS": 3357,
    "PCiC": 1029, "CtD": 755, "DrD": 543, "CpD": 390,
}
EXPECTED_NODES = 47031
EXPECTED_EDGES = 2250197


def verify(session):
    """Check the connected graph is the typed Hetionet this project expects.

    Returns a list of problems, empty if the graph is as expected. Worth calling
    before any analysis run, because the failure mode of querying the wrong
    schema is an empty result rather than an error.
    """
    problems = []

    n = session.run("MATCH (n) RETURN count(n) AS n").single()["n"]
    if n != EXPECTED_NODES:
        problems.append(f"node count {n}, expected {EXPECTED_NODES}")

    e = session.run("MATCH ()-[r]->() RETURN count(r) AS n").single()["n"]
    if e != EXPECTED_EDGES:
        problems.append(f"relationship count {e}, expected {EXPECTED_EDGES}")

    stale = session.run(
        "MATCH ()-[r:RELATES_TO]->() RETURN count(r) AS n").single()["n"]
    if stale:
        problems.append(
            f"{stale} :RELATES_TO relationships remain; the graph still holds "
            "the untyped schema, so typed queries will return nothing")

    found = {r["t"]: r["n"] for r in session.run(
        "MATCH ()-[r]->() RETURN type(r) AS t, count(*) AS n")}
    for code, expected in EXPECTED_EDGE_COUNTS.items():
        got = found.get(rel(code), 0)
        if got != expected:
            problems.append(
                f"{rel(code)} ({code}) has {got} edges, expected {expected}")

    return problems


if __name__ == "__main__":
    from config import local_driver

    driver = local_driver()
    with driver.session() as session:
        issues = verify(session)
    driver.close()

    if issues:
        print("graph does not match the expected typed schema:")
        for issue in issues:
            print(f"  {issue}")
        raise SystemExit(1)
    print(f"typed schema verified: {EXPECTED_NODES} nodes, "
          f"{EXPECTED_EDGES} relationships, {len(METAEDGES)} relationship types")
