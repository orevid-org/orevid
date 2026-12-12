"""Q1: targets predicted from chemical structure (nearest neighbour) from ChEMBL 37 (CC BY-SA 3.0; attribution to
ChEMBL, EMBL-EBI). Protocol: docs/IMPROVEMENT_PLAN.md, «Registered 11-11-2026 (home PC), before any download: Q1».

Actives: pChEMBL >= 6 (IC50, Ki, Kd, EC50), human SINGLE PROTEIN targets, no data-validity comment, not a potential
duplicate; each (compound, target) keeps the earliest document year. For drug c and target t the score is the highest
Tanimoto (Morgan r2, 2,048 bits) between c and any compound active on t, leaving out compounds that share c's InChIKey
connectivity block (c itself, its salts and stereoisomers); t is predicted when the score reaches 0.5.

    py -3 -m sources.chembl_qsar extract
    py -3 -m sources.chembl_qsar predict
"""
import sqlite3
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw" / "chembl37"
ACTIVES = ROOT / "data" / "ext" / "qsar_actives.parquet"
DEST = ROOT / "data" / "ext" / "qsar_targets.parquet"
THRESHOLD, CUTOFF_YEAR = 0.5, 2015

QUERY = """
SELECT md.chembl_id AS compound, cs.standard_inchi_key AS inchikey, cs.canonical_smiles AS smiles,
       td.chembl_id AS target, MIN(d.year) AS year
FROM activities a
JOIN assays s ON a.assay_id = s.assay_id
JOIN target_dictionary td ON s.tid = td.tid
JOIN molecule_dictionary md ON a.molregno = md.molregno
JOIN compound_structures cs ON a.molregno = cs.molregno
LEFT JOIN docs d ON a.doc_id = d.doc_id
WHERE a.pchembl_value >= 6 AND a.standard_type IN ('IC50', 'Ki', 'Kd', 'EC50')
  AND td.target_type = 'SINGLE PROTEIN' AND td.organism = 'Homo sapiens'
  AND a.data_validity_comment IS NULL AND a.potential_duplicate = 0
  AND cs.standard_inchi_key IS NOT NULL AND cs.canonical_smiles IS NOT NULL
GROUP BY md.chembl_id, td.chembl_id
"""


def database():
    found = list(RAW.rglob("chembl_37.db"))
    if not found:
        with tarfile.open(RAW / "chembl_37_sqlite.tar.gz") as t:
            t.extractall(RAW, filter="data")
        found = list(RAW.rglob("chembl_37.db"))
    return found[0]


def extract():
    t0 = time.time()
    con = sqlite3.connect(database())
    a = pd.read_sql_query(QUERY, con)
    ACTIVES.parent.mkdir(parents=True, exist_ok=True)
    a.to_parquet(ACTIVES, index=False)
    print(f"actives: {len(a):,} pairs, {a.compound.nunique():,} compounds, {a.target.nunique():,} targets; "
          f"dated before {CUTOFF_YEAR}: {int((a.year < CUTOFF_YEAR).sum()):,} ({time.time() - t0:.0f} s)")


def drug_structures():
    """Graph drug node -> InChIKey and SMILES, through its ChEMBL ids (the matching of data/ext/bioteque/drugs.parquet)."""
    d = pd.read_parquet(ROOT / "data" / "ext" / "bioteque" / "drugs.parquet")
    con = sqlite3.connect(database())
    ids = ",".join(f"'{c}'" for c in d.chembl.unique())
    s = pd.read_sql_query("SELECT md.chembl_id AS chembl, cs.standard_inchi_key AS inchikey, "
                          "cs.canonical_smiles AS smiles FROM molecule_dictionary md "
                          "JOIN compound_structures cs ON md.molregno = cs.molregno "
                          f"WHERE md.chembl_id IN ({ids})", con)
    return d[["node", "chembl"]].merge(s, on="chembl").dropna(subset=["smiles"]).drop_duplicates("node")


def genes_of_targets():
    """ChEMBL target id -> graph gene nodes (ChEMBL's UniProt mapping, then the HGNC table of N3)."""
    m = pd.read_csv(RAW / "chembl_uniprot_mapping.txt", sep="\t", comment="#", header=None,
                    names=["uniprot", "target", "name", "kind"])
    ge = pd.read_parquet(ROOT / "data" / "ext" / "bioteque" / "genes.parquet")
    by_uniprot = ge.groupby("uniprot").node.apply(set).to_dict()
    out = {}
    for u, t in zip(m.uniprot, m.target):
        hit = by_uniprot.get(u)
        if hit:
            out.setdefault(t, set()).update(hit)
    return out


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if sys.argv[1:] == ["extract"]:
        extract()
    else:
        from sources.qsar_predict import predict
        predict()
