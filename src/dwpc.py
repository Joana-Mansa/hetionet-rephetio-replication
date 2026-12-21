"""Degree-weighted path counts (DWPC) over Hetionet, following Himmelstein et al. 2017.

A DWPC scores a compound-disease pair along one metapath. Each path contributes
1 / (product of the degrees of its edge endpoints, each raised to w), so that
paths running through hub nodes are damped. w = 0.4 is the value selected in the
original study.

Degrees are scoped to the metaedge of the edge being traversed, not the node's
total degree. That scoping is what makes the damping meaningful.
"""
import numpy as np

DAMPING = 0.4

# metapath -> (first metaedge, middle node kind, second metaedge)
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

# Protocol A (the original study): hide only the focal compound-disease edge.
DWPC_QUERY = """
MATCH (c:Entity {id:$cid})-[r1:RELATES_TO {metaedge:$e1}]-(m:Entity {kind:$mkind})
      -[r2:RELATES_TO {metaedge:$e2}]-(d:Entity {id:$did})
WHERE NOT (r1.metaedge='CtD' AND startNode(r1).id=$cid AND endNode(r1).id=$did)
  AND NOT (r2.metaedge='CtD' AND startNode(r2).id=$cid AND endNode(r2).id=$did)
WITH c,m,d,r1,r2,
     COUNT { (c)-[:RELATES_TO {metaedge:$e1}]-() } AS cdeg,
     COUNT { (m)-[:RELATES_TO {metaedge:$e1}]-() } AS mdeg1,
     COUNT { (m)-[:RELATES_TO {metaedge:$e2}]-() } AS mdeg2,
     COUNT { (d)-[:RELATES_TO {metaedge:$e2}]-() } AS ddeg
RETURN coalesce(sum(1.0/((cdeg^$w)*(mdeg1^$w)*(mdeg2^$w)*(ddeg^$w))),0.0) AS dwpc
"""

# Protocol B (strict disease holdout): additionally hide every treatment edge
# pointing at a held-out disease, including in the degree terms. Used for CtDrD.
# CrCtD is not computable under this protocol: every CrCtD path for a pair (c, d)
# ends on a treatment edge into d itself, so holding out d removes the feature
# rather than correcting it. It is dropped from the Protocol B feature set.
CTDRD_MASKED_QUERY = """
MATCH (c:Entity {id:$cid})-[r1:RELATES_TO {metaedge:'CtD'}]-(m:Entity {kind:'Disease'})
      -[r2:RELATES_TO {metaedge:'DrD'}]-(d:Entity {id:$did})
WHERE NOT (startNode(r1).id=$cid AND endNode(r1).id=$did)
  AND NOT endNode(r1).id IN $maskD
WITH c,m,d,r1,r2,
     COUNT { (c)-[e:RELATES_TO {metaedge:'CtD'}]-() WHERE NOT endNode(e).id IN $maskD } AS cdeg,
     COUNT { (m)-[e:RELATES_TO {metaedge:'CtD'}]-() WHERE NOT endNode(e).id IN $maskD } AS mdeg1,
     COUNT { (m)-[:RELATES_TO {metaedge:'DrD'}]-() } AS mdeg2,
     COUNT { (d)-[:RELATES_TO {metaedge:'DrD'}]-() } AS ddeg
RETURN coalesce(sum(1.0/((cdeg^$w)*(mdeg1^$w)*(mdeg2^$w)*(ddeg^$w))),0.0) AS dwpc
"""


def dwpc(session, cid, did, metapath, w=DAMPING):
    e1, mkind, e2 = ALL_METAPATHS[metapath]
    rec = session.run(DWPC_QUERY, cid=cid, did=did, e1=e1, e2=e2,
                      mkind=mkind, w=w).single()
    return (rec["dwpc"] if rec else 0.0) or 0.0


def dwpc_ctdrd_masked(session, cid, did, mask_diseases, w=DAMPING):
    rec = session.run(CTDRD_MASKED_QUERY, cid=cid, did=did,
                      maskD=list(mask_diseases), w=w).single()
    return (rec["dwpc"] if rec else 0.0) or 0.0


def transform(frame, features):
    """DWPC values are tiny and heavily right-skewed; compress before fitting."""
    return np.log1p(frame[features].values * 1000)
