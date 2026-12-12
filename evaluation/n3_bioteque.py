"""N3 in full: Bioteque embeddings as five model columns (docs/IMPROVEMENT_PLAN.md, «Registered 11-11-2026, on the work
PC, before any download of embeddings: N3 in full»). Embeddings: sources/bioteque.py (B1–B5; Fernández-Torras et al.,
Nat Commun 2022; used unmodified, not redistributed).

Columns (computed at call time on the graph the model sees, so test and masked indications never enter):
- B1–B4: mean of the three highest cosine similarities between the drug and the disease's genes (GENES_ALL) in that
  space; a gene or drug with several entries takes the best of them; 0 if either side has no embedding.
- B5: highest cosine similarity between the drug and any other drug indicated (graph seen by the model) for a disease
  linked to this one by metapath 4 (shares a PrimeKG gene) or 6 (ontology neighbour); 0 if none has an embedding.
Production rows and model (LambdaRank), fitted without the columns, with all five, and with each alone; paired by
disease. Rule (I4's): adopted only if no-prior-use Recall@100 improves with a 95 % interval excluding 0 on both the
benchmark (zero-shot 1–5) and the areas, and overall zero-shot Recall@100 does not fall by more than 0.01.

    py -3 -m evaluation.n3_bioteque coverage          # coverage report, before any result
    py -3 -m evaluation.n3_bioteque [split seed ...]  # -> data/eval/n3_bioteque/*.json, docs/N3_BIOTEQUE.md
    py -3 -m evaluation.n3_bioteque report
"""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

import evaluation.proximity_feature as pf
import evaluation.txgnn as tx
import evaluation.xgboost_compare as xc

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "eval" / "n3_bioteque"
NAMES = ["B1", "B2", "B3", "B4", "B5"]
GENE_COLS = ["B1", "B2", "B3", "B4"]


class Spaces:
    """Per embedding: drug-node rows and gene-node rows of the normalised matrices."""

    def __init__(self):
        from sources.bioteque import EXT, load
        dr = pd.read_parquet(EXT / "drugs.parquet")
        ge = pd.read_parquet(EXT / "genes.parquet")
        self.s, self._cache = {}, {}
        for name in NAMES:
            cid, C, gid, Gm = load(name)
            cpos = {k: i for i, k in enumerate(cid)}
            gpos = {k: i for i, k in enumerate(gid)}
            d_rows = defaultdict(list)
            for x, k in zip(dr.node, dr.inchikey):
                if k in cpos:
                    d_rows[int(x)].append(cpos[k])
            g_rows = defaultdict(list)
            for x, u in zip(ge.node, ge.uniprot):
                if u in gpos:
                    g_rows[int(x)].append(gpos[u])
            self.s[name] = {"C": C, "G": Gm, "drug": dict(d_rows), "gene": dict(g_rows)}

    def drug_block(self, name, drugs):
        """(row index list, owner list) for the given drug nodes (cached: the drug list is the same in every graph)."""
        key = (name, len(drugs), int(drugs[0]), int(drugs[-1]))
        if key in self._cache:
            return self._cache[key]
        sp_ = self.s[name]
        rows, own = [], []
        for j, f in enumerate(drugs):
            for r in sp_["drug"].get(int(f), ()):
                rows.append(r)
                own.append(j)
        self._cache[key] = (np.array(rows, int), np.array(own, int))
        return self._cache[key]

    def drug_drug(self, drugs):
        """B5: cosine between drug entries, a drug's own entries set to -inf (cached)."""
        key = ("DD", len(drugs), int(drugs[0]), int(drugs[-1]))
        if key not in self._cache:
            rows, own = self.drug_block("B5", drugs)
            Cd = self.s["B5"]["C"][rows]
            DD = Cd @ Cd.T
            DD[own[:, None] == own[None, :]] = -np.inf
            self._cache[key] = DD
        return self._cache[key]


SP = {"spaces": None}


def _max_by_owner(S, own, n):
    """S: (r × k) similarities of r drug entries; returns (n × k), the best entry per drug, -inf when none."""
    out = np.full((n, S.shape[1]), -np.inf, np.float32)
    np.maximum.at(out, own, S)
    return out


def columns(h, diseases):
    """drugs × diseases × 5 (B1–B5) for graph h."""
    if SP["spaces"] is None:
        SP["spaces"] = Spaces()
    S = SP["spaces"]
    drugs = h.drugs
    nd = len(drugs)
    res = np.zeros((nd, len(diseases), 5), np.float32)
    G = h.M(tx.GENES_EXTRA).tocsr()
    for k, name in enumerate(GENE_COLS):
        sp_ = S.s[name]
        rows, own = S.drug_block(name, drugs)
        if not len(rows):
            continue
        Cd = sp_["C"][rows]
        for c, d in enumerate(diseases):
            genes = G.indices[G.indptr[d]:G.indptr[d + 1]]
            ent, gown = [], []
            for gi, x in enumerate(genes):
                for r in sp_["gene"].get(int(x), ()):
                    ent.append(r)
                    gown.append(gi)
            if not ent:
                continue
            sim = Cd @ sp_["G"][ent].T  # entries × gene entries
            ng = len(genes)
            per_gene = np.full((len(rows), ng), -np.inf, np.float32)
            np.maximum.at(per_gene.T, np.array(gown), sim.T)  # best entry per gene
            per_gene = per_gene[:, np.isfinite(per_gene).any(axis=0)]
            top = np.sort(per_gene, axis=1)[:, -3:]
            val = top.mean(axis=1)
            col = _max_by_owner(val[:, None], own, nd)[:, 0]
            res[:, c, k] = np.where(np.isfinite(col), col, 0)
    # B5: drug–drug space; related diseases through metapath 4 (PrimeKG genes) or 6 (ontology)
    sp_ = S.s["B5"]
    rows, own = S.drug_block("B5", drugs)
    if len(rows):
        DD = S.drug_drug(drugs)  # entries × entries; «any other drug»
        Pk = h.M("disease_protein").tocsr()
        O = h.M("disease_disease").tocsr()
        I = h.M(tx.INDICATION).tocsc()
        pos = np.full(h.N, -1)
        pos[drugs] = np.arange(nd)
        has = np.zeros(nd, bool)
        has[own] = True
        ent_of = defaultdict(list)
        for e, j in enumerate(own):
            ent_of[j].append(e)
        for c, d in enumerate(diseases):
            share = set((Pk @ Pk[d].T).nonzero()[0].tolist()) - {int(d)}
            neigh = set(O.indices[O.indptr[d]:O.indptr[d + 1]].tolist()) - {int(d)}
            rel = np.array(sorted(share | neigh), int)
            if not len(rel):
                continue
            ind = np.unique(I[:, rel].nonzero()[0])
            js = pos[ind]
            js = js[(js >= 0)]
            js = js[has[js]]
            if not len(js):
                continue
            cols = [e for j in js for e in ent_of[j]]
            best = DD[:, cols].max(axis=1)
            col = _max_by_owner(best[:, None], own, nd)[:, 0]
            res[:, c, 4] = np.where(np.isfinite(col), col, 0)
    return res


_orig = tx.score_paths


def patched(h, diseases, paths):
    return np.concatenate([_orig(h, diseases, paths), columns(h, diseases)], axis=2)


W, P0 = "with B1-B5", "production (same rows, no Bioteque)"


def external_recall(S):
    from evaluation.g3c_feature import external_recall as er
    return er(S)


def run(split, seed, kg, types):
    task = f"zero_shot_{seed}" if split == "complex_disease" else f"area_{split}"
    f = OUT / f"{task}.json"
    if f.exists():
        return json.loads(f.read_text())
    t0 = time.time()
    xc.OUT = OUT / "rows"
    d = xc.build(kg, types, split, seed)
    X, Y, G = d["X"], d["Y"], d["groups"]
    nb = d["F_test"].shape[2]
    base = nb - 5  # production path columns; X = [paths…, B1–B5, popularity, degrees…]
    keep = lambda cols: [i for i in range(X.shape[1]) if i < base or i >= nb or (i - base) in cols]
    keepF = lambda cols: [i for i in range(nb) if i < base or (i - base) in cols]
    variants = {W: [0, 1, 2, 3, 4], P0: []}
    variants.update({f"{n} alone": [k] for k, n in enumerate(NAMES)})
    res = {}
    for name, cols in variants.items():
        predict = xc._fit(xc.PRODUCTION_MODEL, X[:, keep(cols)], Y, G, seed)
        Fs = d["F_test"][:, :, keepF(cols)]
        S = xc.scores_for(predict, Fs, d["degree"], d["gf"])
        a, n = pf.recall_rows(S, list(d["test_pos"]), d["degree"], np.random.default_rng(0))
        res[name] = {"all": a.tolist(), "no_prior_use": n.tolist()}
        if "F_ext" in d and name in (W, P0):
            res[name]["external"] = external_recall(xc.scores_for(predict, d["F_ext"][:, :, keepF(cols)], d["degree"], d["gf"])).tolist()
    nz = (d["F_test"][:, :, base:nb] != 0).mean(axis=(0, 1))
    out = {"task": task, "diseases": [int(x) for x in d["diseases"]], "nonzero": nz.tolist(), **res}
    OUT.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(out), "utf-8")
    print(f"  {task}: done; nonzero cells {np.round(nz, 3).tolist()} ({time.time() - t0:.0f} s)", flush=True)
    return out


GROUPS = {"benchmark (zero-shot 1-5)": [f"zero_shot_{s}" for s in range(1, 6)], "areas": [f"area_{a}" for a in tx.AREAS]}


def summary():
    rng = np.random.default_rng(0)
    res = {}
    for gname, tasks in GROUPS.items():
        rs = [json.loads((OUT / f"{t}.json").read_text()) for t in tasks if (OUT / f"{t}.json").exists()]
        if len(rs) < len(tasks):
            res[gname] = {"done": f"{len(rs)}/{len(tasks)}"}
            continue
        cat = lambda key, sub: np.concatenate([np.array(r[key][sub], float) for r in rs])
        mean_task = lambda key, sub: float(np.mean([np.nanmean(np.array(r[key][sub], float)) for r in rs]))
        r_ = {}
        for v in [W] + [f"{n} alone" for n in NAMES]:
            r_[v] = {"all_diff": pf.boot_diff(cat(v, "all"), cat(P0, "all"), rng),
                     "novel_diff": pf.boot_diff(cat(v, "no_prior_use"), cat(P0, "no_prior_use"), rng),
                     "all": mean_task(v, "all"), "novel": mean_task(v, "no_prior_use")}
        r_["prod"] = {"all": mean_task(P0, "all"), "novel": mean_task(P0, "no_prior_use")}
        r_["nonzero"] = np.mean([r["nonzero"] for r in rs], axis=0).tolist()
        res[gname] = r_
    z1 = OUT / "zero_shot_1.json"
    if z1.exists():
        r = json.loads(z1.read_text())
        a, b = np.array(r[W]["external"], float), np.array(r[P0]["external"], float)
        res["external"] = {"with": float(np.nanmean(a)), "prod": float(np.nanmean(b)), "diff": pf.boot_diff(a, b, rng)}
    b, a = res.get("benchmark (zero-shot 1-5)", {}), res.get("areas", {})
    ok = False
    if W in b and W in a:
        ok = bool(b[W]["novel_diff"][1] > 0 and a[W]["novel_diff"][1] > 0 and b[W]["all_diff"][0] >= -0.01)
    res["adopted"] = ok
    return res


def report():
    res = summary()
    fmt = lambda x: "—" if not x else f"{x[0]:+.4f} ({x[1]:+.4f} to {x[2]:+.4f}; {x[3]} diseases)"
    cov = (OUT / "coverage.md").read_text("utf-8") if (OUT / "coverage.md").exists() else ""
    L = ["# N3. Bioteque embeddings as model columns\n",
         "Generated by `py -3 -m evaluation.n3_bioteque`. Rule fixed before any download: `docs/IMPROVEMENT_PLAN.md`, "
         "«Registered 11-11-2026, on the work PC, before any download of embeddings: N3 in full». Embeddings: Bioteque "
         "(Fernández-Torras et al., Nat Commun 2022), used unmodified and not redistributed. Production rows and model "
         "(LambdaRank), paired by disease; mean of the task means; differences pooled over the diseases of the group.\n",
         cov, "## Results\n",
         "| Group | Columns | Recall@100, all (production → with) | Difference, all | Recall@100, no prior use | Difference, no prior use |",
         "|---|---|---|---|---|---|"]
    for gname in GROUPS:
        r = res[gname]
        if "done" in r:
            L.append(f"| {gname} | {r['done']} tasks done | | | | |")
            continue
        for v in [W] + [f"{n} alone" for n in NAMES]:
            L.append(f"| {gname} | {v} | {r['prod']['all']:.4f} → {r[v]['all']:.4f} | {fmt(r[v]['all_diff'])} | "
                     f"{r['prod']['novel']:.4f} → {r[v]['novel']:.4f} | {fmt(r[v]['novel_diff'])} |")
        L.append(f"| {gname} | share of test cells ≠ 0 | " + ", ".join(f"{n} {100 * x:.1f} %" for n, x in zip(NAMES, r["nonzero"])) + " | | | |")
    e = res.get("external")
    if e:
        L.append(f"| external exam (seed 1) | {W} | {e['prod']:.4f} → {e['with']:.4f} | {fmt(e['diff'])} | | |")
    L += ["", f"**Decision (I4's rule, fixed before running):** {'adopted' if res['adopted'] else 'not adopted'}.\n"]
    if (OUT / "temporal.md").exists():
        L.append((OUT / "temporal.md").read_text("utf-8"))
    text = "\n".join(L) + "\n"
    (ROOT / "docs" / "N3_BIOTEQUE.md").write_text(text, "utf-8")
    if OUT.exists():
        (OUT / "summary.json").write_text(json.dumps(res, indent=1), "utf-8")
    print(text)


def coverage():
    """Report fixed before any result: per embedding, the share of OREVID (PrimeKG) drugs, of benchmark test drugs and of
    external-exam positive pairs whose drug has an embedding, and the share of disease genes with one."""
    from graph import Graph, GENES_ALL
    g = Graph()
    S = Spaces()
    pkg = [int(x) for x in np.flatnonzero((g.types == "drug") & (g.origin == "PrimeKG"))]
    bench = set()
    for s in range(1, 6):
        z = np.load(tx.CACHE / "scores" / f"complex_disease_{s}_{tx.PRODUCTION}_r5_rank.npz", allow_pickle=True)
        drugs = z["drugs"]
        for p in z["positives"]:
            bench.update(int(drugs[i]) for i in p)
    ext = pd.read_parquet(tx.CACHE / "external_positives.parquet")
    deg = np.diff(g.M(GENES_ALL).tocsc().indptr)
    dgenes = [int(x) for x in np.flatnonzero((g.types == "gene/protein") & (deg > 0))]
    L = ["## Coverage (reported before any result)\n",
         f"Drug nodes with an InChIKey (ChEMBL, through Open Targets and UniChem): "
         f"{len(set(pd.read_parquet(ROOT / 'data' / 'ext' / 'bioteque' / 'drugs.parquet').node) & set(pkg)):,} of "
         f"{len(pkg):,} PrimeKG drugs. DrugBank's own InChIKeys need an account and were not used.\n",
         "| Embedding | PrimeKG drugs | Benchmark test drugs (zero-shot 1–5) | External-exam positive pairs | Disease genes |",
         "|---|---|---|---|---|"]
    for n in NAMES:
        dset, gset = set(S.s[n]["drug"]), set(S.s[n]["gene"])
        pct = lambda xs, s: f"{100 * sum(x in s for x in xs) / max(len(xs), 1):.1f} %"
        L.append(f"| {n} | {pct(pkg, dset)} | {pct(bench, dset)} | {pct(list(ext.drug.astype(int)), dset)} | "
                 f"{pct(dgenes, gset) if gset else '–'} |")
    text = "\n".join(L) + "\n"
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "coverage.md").write_text(text, "utf-8")
    print(text)
    best = max(sum(x in set(S.s[n]["drug"]) for x in bench) / max(len(bench), 1) for n in NAMES)
    print("uninformative (all < 30 % of benchmark test drugs)" if best < 0.3 else "informative: run")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if sys.argv[1:] == ["report"]:
        return report()
    if sys.argv[1:] == ["coverage"]:
        return coverage()
    tx.score_paths = patched
    xc.score_paths = patched
    args = sys.argv[1:]
    tasks = [(args[i], int(args[i + 1])) for i in range(0, len(args), 2)] if args else pf.TASKS
    kg = tx.load_kg()
    types = tx.node_types(kg)
    for split, seed in tasks:
        run(split, seed, kg, types)
    report()


if __name__ == "__main__":
    main()
