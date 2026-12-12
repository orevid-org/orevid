"""Bioteque embeddings for N3 (docs/IMPROVEMENT_PLAN.md, «Registered 11-11-2026 … N3 in full»).

Bioteque (IRB Barcelona; Fernández-Torras et al., Nat Commun 2022, doi:10.1038/s41467-022-30793-1). Terms (P. Aloy,
22-10-2026): cite the article, do not modify the embeddings, do not redistribute them. This script downloads them from
Bioteque into data/raw/bioteque/ (not in git, not in any release) and only reads them.

    py -3 -m sources.bioteque download   # the five registered embeddings + node universes (CPD, GEN)
    py -3 -m sources.bioteque            # matching -> data/ext/bioteque/{drugs,genes}.parquet and the coverage report
"""
import sys
import tarfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw" / "bioteque"
EXT = ROOT / "data" / "ext" / "bioteque"
BASE = "https://bioteque.irbbarcelona.org/downloads"
# fixed at registration (11-11-2026): name -> (metapath, dataset)
EMBEDDINGS = {"B1": ("CPD-int-GEN", "curated_targets"), "B2": ("CPD-int-GEN-ppi-GEN", "curated_targets-string"),
              "B3": ("CPD-dwr-GEN", "lincs_hetionet"), "B4": ("CPD-upr-GEN", "lincs_hetionet"),
              "B5": ("CPD-dwr+upr-GEN-dwr+upr-CPD", "lincs_hetionet-lincs_hetionet")}


def _get(url, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return
    for k in range(5):
        try:
            with urllib.request.urlopen(url, timeout=600) as r, open(dest, "wb") as fh:
                fh.write(r.read())
            return
        except Exception:
            if k == 4:
                raise
            time.sleep(10)


def download():
    for name, (mp, ds) in EMBEDDINGS.items():
        src = mp.split("-")[0]
        # the site addresses folders as «a>b>c» (its downloads page builds the links that way)
        url = f"{BASE}/" + urllib.parse.quote(f"embeddings>{src}>{mp}>{ds}", safe=">+-_") + "/embeddings.tar.gz"
        dest = RAW / name / "embeddings.tar.gz"
        _get(url, dest)
        with tarfile.open(dest) as t:
            t.extractall(RAW / name, filter="data")
        print(f"  {name} {mp} {ds}: {sorted(p.name for p in (RAW / name).rglob('*') if p.is_file())}", flush=True)
    for u in ("CPD", "GEN"):
        _get(f"{BASE}/node_universe/{u}.tsv.gz", RAW / "node_universe" / f"{u}.tsv.gz")  # top level: plain path
    (RAW / "VERSION").write_text(f"Bioteque downloads (embeddings 27-07-2022; node universe), fetched {time.strftime('%Y-%m-%d')}\n")


def _chembl_inchikeys(ids_, cache=EXT / "chembl_inchikeys.parquet"):
    """Standard InChIKeys of ChEMBL molecules from the ChEMBL API (only those not in the Open Targets molecules)."""
    import json
    old = pd.read_parquet(cache) if cache.exists() else pd.DataFrame(columns=["chembl", "inchikey"])
    want = sorted(set(ids_) - set(old.chembl))
    rows = []
    for i in range(0, len(want), 50):
        q = urllib.parse.urlencode({"molecule_chembl_id__in": ",".join(want[i:i + 50]), "limit": 1000,
                                    "only": "molecule_chembl_id,molecule_structures"})
        req = urllib.request.Request(f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?{q}",
                                     headers={"User-Agent": "orevid/0.1", "Accept": "application/json"})
        for k in range(5):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    j = json.loads(r.read().decode())
                break
            except Exception:
                if k == 4:
                    raise
                time.sleep(10)
        got = {m["molecule_chembl_id"]: ((m.get("molecule_structures") or {}).get("standard_inchi_key") or "")
               for m in j.get("molecules", [])}
        rows += [{"chembl": c, "inchikey": got.get(c, "")} for c in want[i:i + 50]]
    out = pd.concat([old, pd.DataFrame(rows)], ignore_index=True)
    EXT.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache, index=False)
    return dict(zip(out.chembl, out.inchikey))


def build():
    """Graph drug node -> InChIKeys; graph gene node -> UniProt accessions (data/ext/bioteque/*.parquet).
    Drugs: DrugBank's own InChIKeys need a DrugBank account (download refused), so, as the registration allows, through
    ChEMBL: the ChEMBL molecules Open Targets maps to the node, plus the ChEMBL ids UniChem cross-references to its
    DrugBank id (src1src2), with ChEMBL's standard InChIKey (Open Targets molecules, else the ChEMBL API).
    Genes: HGNC's UniProt cross-references, by NCBI Gene id."""
    import gzip
    from graph import Graph
    from sources import ids
    from sources.ids import primekg_keys
    g = Graph()
    n = g.nodes
    key2node = {}
    for i, t, nid, o in zip(n.node_index, n.node_type, n.node_id, n.origin):
        for k in (primekg_keys(t, nid) if o == "PrimeKG" else [nid]):
            key2node.setdefault(k, int(i))
    dmap = ids.drugs()
    mol = pd.read_parquet(ids.OT / "drug_molecule", columns=["id", "inchiKey"])
    ot_ik = {c: k for c, k in zip(mol.id, mol.inchiKey) if isinstance(k, str) and k}
    chembl_of = {}  # node -> ChEMBL ids
    for c, v in dmap.items():
        x = key2node.get(v[0])
        if x is not None:
            chembl_of.setdefault(x, set()).add(c)
    via_unichem = {}
    with gzip.open(ROOT / "data" / "raw" / "unichem" / "src1src2.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            c, db = line.split()
            x = key2node.get(f"DB:{db}")
            if x is not None:
                via_unichem.setdefault(x, set()).add(c)
    need = {c for x, cs in via_unichem.items() for c in cs if c not in ot_ik}
    api = _chembl_inchikeys(need) if need else {}
    rows = []
    for x in np.flatnonzero(g.types == "drug"):
        x = int(x)
        for c in chembl_of.get(x, set()) | via_unichem.get(x, set()):
            k = ot_ik.get(c) or api.get(c, "")
            if k:
                rows.append({"node": x, "chembl": c, "inchikey": k,
                             "via": "Open Targets" if c in chembl_of.get(x, set()) else "UniChem"})
    drugs = pd.DataFrame(rows).drop_duplicates(["node", "inchikey"])
    h = pd.read_csv(ROOT / "data" / "raw" / "hgnc" / "hgnc_complete_set.txt", sep="\t", usecols=["entrez_id", "uniprot_ids"],
                    low_memory=False).dropna()
    grows = []
    for e, u in zip(h.entrez_id.astype(int), h.uniprot_ids):
        x = key2node.get(f"NCBI:{e}")
        if x is not None:
            grows += [{"node": x, "uniprot": a} for a in str(u).split("|") if a]
    genes = pd.DataFrame(grows).drop_duplicates()
    EXT.mkdir(parents=True, exist_ok=True)
    drugs.to_parquet(EXT / "drugs.parquet", index=False)
    genes.to_parquet(EXT / "genes.parquet", index=False)
    print(f"drug nodes with an InChIKey: {drugs.node.nunique():,} (of {int((g.types == 'drug').sum()):,}); "
          f"gene nodes with a UniProt accession: {genes.node.nunique():,}")
    return drugs, genes


def load(name):
    """(drug ids, drug matrix, gene ids, gene matrix) of a registered embedding, rows L2-normalised (for cosine)."""
    import h5py
    d = RAW / name
    out = []
    for ent in ("CPD", "GEN"):
        f = d / f"{ent}_emb.h5"
        if not f.exists():
            out += [[], np.zeros((0, 128), np.float32)]
            continue
        ids_ = (d / f"{ent}_ids.txt").read_text().split()
        with h5py.File(f, "r") as fh:
            m = np.asarray(fh["m"], np.float32)
        m /= np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-12)
        out += [ids_, m]
    return tuple(out)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    download() if sys.argv[1:] == ["download"] else build()
