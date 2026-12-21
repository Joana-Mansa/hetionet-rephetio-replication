"""Shared configuration: paths and Neo4j connections.

Set DATA_DIR to wherever the Hetionet TSV distributions live.
Credentials come from a .env file; see .env.example.
"""
import os
from pathlib import Path

from dotenv import load_dotenv
from neo4j import GraphDatabase

REPO_ROOT = Path(__file__).resolve().parent.parent
load_dotenv(REPO_ROOT / ".env", override=True)

DATA_DIR = Path(os.getenv("DATA_DIR", REPO_ROOT / "data"))
NODES_TSV = DATA_DIR / "hetionet-v1.0-nodes.tsv"
EDGES_TSV = DATA_DIR / "edges.tsv"

# The 14 metaedges kept for the clinical subgraph pushed to AuraDB.
CLINICAL_METAEDGES = [
    "CtD", "CpD", "CbG", "CuG", "CdG", "CcSE", "CrC",
    "DaG", "DuG", "DdG", "DlA", "DrD", "DpS", "PCiC",
]


def local_driver():
    """Driver for the local Neo4j Desktop instance holding the full graph."""
    return GraphDatabase.driver(
        os.environ["LOCAL_URI"],
        auth=(os.environ["LOCAL_USER"], os.environ["LOCAL_PASSWORD"]),
    )


def aura_driver():
    """Driver for the AuraDB instance holding the filtered subgraph."""
    return GraphDatabase.driver(
        os.environ["NEO4J_URI"],
        auth=(os.environ["NEO4J_USERNAME"], os.environ["NEO4J_PASSWORD"]),
    )
