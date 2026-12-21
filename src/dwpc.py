"""Degree-weighted path counts (DWPC) over Hetionet, following Himmelstein et al. 2017.

A DWPC scores a compound-disease pair along one metapath. Each path contributes
1 / (product of the degrees of its edge endpoints, each raised to w), so that
paths running through hub nodes are damped. w = 0.4 is the value selected in the
original study.

Degrees are scoped to the metaedge of the edge being traversed, not the node's
total degree. That scoping is what makes the damping meaningful.

These queries target the typed schema (see src/schema.py). Cypher cannot
parameterise a relationship type, so the query text is built per metapath
instead of a parameter changing. Every substitution goes through schema.rel(),
which rejects anything not in the metaedge table, so the text can only ever be
built from a fixed set of 24 strings.

The upside of the typed form shows up in the degree terms: COUNT { (n)-[:BINDS]-() }
is answered from Neo4j's relationship-type counts, where the untyped equivalent
had to walk every edge on the node and test a property.
"""
import numpy as np

from schema import rel

DAMPING = 0.4

# metapath -> (first metaedge, middle node label, second metaedge)
GENE_METAPATHS = {
    "CbGaD": ("CbG", "Gene", "DaG"),  # compound binds gene, gene associated with disease
    "CbGdD": ("CbG", "Gene", "DdG"),  # ... gene downregulated in disease
    "CbGuD": ("CbG", "Gene", "DuG"),  # ... gene upregulated in disease
    "CdGaD": ("CdG", "Gene", "DaG"),  # compound downregulates gene
}
SIMILARITY_METAPATHS = {
    "CrCtD": ("CrC", "Compound", "CtD"),  # a chemically similar compound treats this disease
    "CtDrD": ("CtD", "Disease", "DrD"),   # this compound treats a similar disease
}
ALL_METAPATHS = {**GENE_METAPATHS, **SIMILARITY_METAPATHS}

TREATS = rel("CtD")

# Protocol A (the original study): hide only the focal compound-disease edge.
DWPC_TEMPLATE = """
MATCH (c:Compound {{id:$cid}})-[r1:{t1}]-(m:{mlabel})-[r2:{t2}]-(d:Disease {{id:$did}})
WHERE NOT (type(r1)='{treats}' AND startNode(r1).id=$cid AND endNode(r1).id=$did)
  AND NOT (type(r2)='{treats}' AND startNode(r2).id=$cid AND endNode(r2).id=$did)
WITH c,m,d,r1,r2,
     COUNT {{ (c)-[:{t1}]-() }} AS cdeg,
     COUNT {{ (m)-[:{t1}]-() }} AS mdeg1,
     COUNT {{ (m)-[:{t2}]-() }} AS mdeg2,
     COUNT {{ (d)-[:{t2}]-() }} AS ddeg
RETURN coalesce(sum(1.0/((cdeg^$w)*(mdeg1^$w)*(mdeg2^$w)*(ddeg^$w))),0.0) AS dwpc
"""

# Protocol B (strict disease holdout): additionally hide every treatment edge
# pointing at a held-out disease, including in the degree terms. Used for CtDrD.
# CrCtD is not computable under this protocol: every CrCtD path for a pair (c, d)
# ends on a treatment edge into d itself, so holding out d removes the feature
# rather than correcting it. It is dropped from the Protocol B feature set.
CTDRD_MASKED_QUERY = f"""
MATCH (c:Compound {{id:$cid}})-[r1:{TREATS}]-(m:Disease)
      -[r2:{rel("DrD")}]-(d:Disease {{id:$did}})
WHERE NOT (startNode(r1).id=$cid AND endNode(r1).id=$did)
  AND NOT endNode(r1).id IN $maskD
WITH c,m,d,r1,r2,
     COUNT {{ (c)-[e:{TREATS}]-() WHERE NOT endNode(e).id IN $maskD }} AS cdeg,
     COUNT {{ (m)-[e:{TREATS}]-() WHERE NOT endNode(e).id IN $maskD }} AS mdeg1,
     COUNT {{ (m)-[:{rel("DrD")}]-() }} AS mdeg2,
     COUNT {{ (d)-[:{rel("DrD")}]-() }} AS ddeg
RETURN coalesce(sum(1.0/((cdeg^$w)*(mdeg1^$w)*(mdeg2^$w)*(ddeg^$w))),0.0) AS dwpc
"""


def dwpc_query(metapath):
    """Query text for one metapath, built only from the vetted metaedge table."""
    e1, mlabel, e2 = ALL_METAPATHS[metapath]
    return DWPC_TEMPLATE.format(
        t1=rel(e1), t2=rel(e2), mlabel=mlabel, treats=TREATS)


def dwpc(session, cid, did, metapath, w=DAMPING):
    rec = session.run(dwpc_query(metapath), cid=cid, did=did, w=w).single()
    return (rec["dwpc"] if rec else 0.0) or 0.0


def dwpc_ctdrd_masked(session, cid, did, mask_diseases, w=DAMPING):
    rec = session.run(CTDRD_MASKED_QUERY, cid=cid, did=did,
                      maskD=list(mask_diseases), w=w).single()
    return (rec["dwpc"] if rec else 0.0) or 0.0


def transform(frame, features):
    """DWPC values are tiny and heavily right-skewed; compress before fitting."""
    return np.log1p(frame[features].values * 1000)
