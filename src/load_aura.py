"""Push the filtered clinical subgraph to Neo4j AuraDB, in the typed schema.

One label per node type, one relationship type per metaedge, and no
relationship properties. This matches the local graph after the remodelling in
src/remodel_to_typed.cypher, so the same queries run against either.

Cypher cannot parameterise a label or a relationship type, so the load is
grouped: one statement per node kind and one per metaedge, with the rows for
each passed as a parameter. Every label and type substituted into the query
text comes from the vetted table in src/schema.py, never from the TSV directly,
so a malformed `kind` or `metaedge` value in the input fails loudly here
instead of becoming part of a query.
"""
from config import aura_driver
from filter_subgraph import filter_subgraph
from schema import label, rel

BATCH = 10_000


def main():
    nodes_sub, edges_sub = filter_subgraph()
    print(f"{len(nodes_sub)} nodes, {len(edges_sub)} edges")

    # Resolve every label and relationship type up front, so an unrecognised
    # value stops the run before anything has been written.
    node_groups = [(label(kind), group)
                   for kind, group in nodes_sub.groupby("kind", sort=True)]
    edge_groups = [(rel(metaedge), group)
                   for metaedge, group in edges_sub.groupby("metaedge", sort=True)]

    driver = aura_driver()
    with driver.session() as session:
        for node_label, group in node_groups:
            session.run(
                f"CREATE CONSTRAINT IF NOT EXISTS "
                f"FOR (n:{node_label}) REQUIRE n.id IS UNIQUE"
            )
            session.run(
                f"UNWIND $rows AS row "
                f"CREATE (:{node_label} {{id: row.id, name: row.name, kind: row.kind}})",
                rows=group.to_dict("records"),
            )
            print(f"{len(group)} {node_label} nodes")

        for rel_type, group in edge_groups:
            for i in range(0, len(group), BATCH):
                batch = group.iloc[i:i + BATCH].to_dict("records")
                session.run(
                    f"UNWIND $rows AS row "
                    f"MATCH (a {{id: row.source}}) "
                    f"MATCH (b {{id: row.target}}) "
                    f"CREATE (a)-[:{rel_type}]->(b)",
                    rows=batch,
                )
            print(f"{len(group)} {rel_type} relationships")
    driver.close()


if __name__ == "__main__":
    main()
