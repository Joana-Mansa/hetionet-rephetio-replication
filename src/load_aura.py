"""Push the filtered clinical subgraph to Neo4j AuraDB.

All nodes are stored under a single :Entity label with `kind` as a property,
and all relationships as :RELATES_TO with the metaedge code as a property.
That keeps the Cypher for degree-weighted path counts uniform across metapaths.
"""
from config import aura_driver
from filter_subgraph import filter_subgraph

BATCH = 10_000


def main():
    nodes_sub, edges_sub = filter_subgraph()
    print(f"{len(nodes_sub)} nodes, {len(edges_sub)} edges")

    driver = aura_driver()
    with driver.session() as session:
        session.run(
            "CREATE CONSTRAINT IF NOT EXISTS "
            "FOR (n:Entity) REQUIRE n.id IS UNIQUE"
        )
        session.run(
            "UNWIND $rows AS row "
            "CREATE (:Entity {id: row.id, name: row.name, kind: row.kind})",
            rows=nodes_sub.to_dict("records"),
        )
        for i in range(0, len(edges_sub), BATCH):
            batch = edges_sub.iloc[i:i + BATCH].to_dict("records")
            session.run(
                "UNWIND $rows AS row "
                "MATCH (a:Entity {id: row.source}) "
                "MATCH (b:Entity {id: row.target}) "
                "CREATE (a)-[:RELATES_TO {metaedge: row.metaedge}]->(b)",
                rows=batch,
            )
            print(f"{i + len(batch)} / {len(edges_sub)} edges")
    driver.close()


if __name__ == "__main__":
    main()
