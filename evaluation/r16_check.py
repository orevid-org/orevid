"""R16 (P111): the gene test of R5, R9b and R5d reads human evidence only (PrimeKG curated associations and Open
Targets genetic association, genetic literature and somatic mutation), not animal models or expression.
Protocol and criteria: docs/IMPROVEMENT_PLAN.md, «Registered 13-12-2026 (home PC, night), before any run: R16».

    py -3 -m evaluation.r16_check     # -> data/eval/r16_website.parquet, docs/R16_HUMAN_GENES.md
"""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ("enzyme_specific_drugs.csv", "axis_specific_drugs.csv", "gene_therapy_drugs.csv")
HUMAN = "disease_protein|ot_assoc:genetic_association|ot_assoc:genetic_literature|ot_assoc:somatic_mutation"


def gene_sets(g, rel):
    """d -> genes of d, its twins and its descendants, through the relations `rel`."""
    from evaluation.twins import twins
    from sources.hierarchy import load as load_hierarchy
    h = load_hierarchy()
    children = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))
    tw = twins(g, "disease")
    G = g.M(rel).tocsr()

    def genes(d):
        seen, stack = set(), list(children.get(int(d), []))
        while stack:
            m = stack.pop()
            if m not in seen:
                seen.add(m)
                stack.extend(children.get(m, []))
        out = set()
        for m in {int(d)} | seen | set(tw.get(int(d), {int(d)})):
            if m < G.shape[0]:
                out.update(int(x) for x in G.indices[G.indptr[m]:G.indptr[m + 1]])
        return out
    return genes


def removals(g, tables, genes_of, pages):
    """{(disease, drug): list} that the rules remove with this gene test."""
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    out = {}
    for d, v in pages.items():
        cached = None
        for sec in ("candidates", "extensions", "no_use"):
            for c in v.get(sec) or []:
                if not isinstance(c, dict):
                    continue
                for tname, table in tables.items():
                    fs = [f for f in by_name.get(c["name"], ()) if f in table]
                    if not fs:
                        continue
                    if cached is None:
                        cached = genes_of(d)
                    if cached and not any(table[f] & cached for f in fs):
                        out[(d, c["name"])] = (v["name"], sec, tname)
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph, GENES_ALL
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.r9_axis import axis_table
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST
    t0 = time.time()
    g = Graph()
    tables = {n: axis_table(g, n) for n in TABLES}
    all_drugs = {f: gs for t in tables.values() for f, gs in t.items()}
    pages = {}
    for fj in sorted((DEST / "d").glob("*.json")):
        pages.update({int(k): v for k, v in json.loads(fj.read_text("utf-8")).items()})
    old_genes, new_genes = gene_sets(g, GENES_ALL), gene_sets(g, HUMAN)
    old = removals(g, tables, old_genes, pages)
    new = removals(g, tables, new_genes, pages)
    added = {k: v for k, v in new.items() if k not in old}
    print(f"removals: all-source {len(old):,}, human-only {len(new):,}, added {len(added):,} ({time.time() - t0:.0f} s)", flush=True)
    w = pd.DataFrame([{"disease": d, "disease_name": v[0], "drug": n, "list": v[1], "table": v[2]}
                      for (d, n), v in added.items()])
    w.to_parquet(ROOT / "data" / "eval" / "r16_website.parquet", index=False)
    kg = load_kg()
    types = node_types(kg)

    def rates(t, gn):
        gg = t["g"]
        p_ = gn.pvalues(gn.N)
        sig = (gn.K >= 3) & (p_ < 1e-5)
        T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
        out = {k: [0, 0] for k in ("newly removed", "kept")}
        for c, d in enumerate(t["D"]):
            d = int(d)
            co = cn = None
            for j in t["top"][c]:
                if not (t["V"][j, c] or T_all[j, c]):
                    continue
                f = int(gg.drugs[j])
                hit = int(t["hits"][c][j])
                key = "kept"
                if f in all_drugs:
                    if co is None:
                        co, cn = old_genes(d), new_genes(d)
                    rm_old = bool(co) and not (all_drugs[f] & co)
                    rm_new = bool(cn) and not (all_drugs[f] & cn)
                    if rm_new and not rm_old:
                        key = "newly removed"
                out[key][0] += hit
                out[key][1] += 1
        return out
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)], "areas": [(a, 1) for a in AREAS]}.items():
        tot = None
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = rates(t, Genes(t["g"], t["D"]))
            tot = tot or {k: [0, 0] for k in r}
            for k in tot:
                tot[k] = [tot[k][0] + r[k][0], tot[k][1] + r[k][1]]
            print(f"  {name} {split} {seed}: {r}", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = rates(t, Genes(t["g"], t["D"]))
    (ROOT / "data" / "eval" / "r16_rates.json").write_text(json.dumps(res, indent=1), "utf-8")
    rng = np.random.default_rng(16)
    sample = w.iloc[rng.choice(len(w), min(20, len(w)), replace=False)] if len(w) else w
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["newly removed"][1] == 0 or res[n]["newly removed"][0] / res[n]["newly removed"][1] < 0.05
             for n in ("benchmark", "areas"))
    cer = w[(w.drug == "Cerliponase alfa")] if len(w) else w
    L = ["# R16. The specific-therapy rules read human evidence only\n",
         "Generated by `py -3 -m evaluation.r16_check`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 13-12-2026 (home PC, night), before any run: R16».\n", "## Report\n",
         f"- Entries the three rules remove: {len(old):,} with the all-source gene test, {len(new):,} with human "
         f"evidence only; **{len(added):,} added**, on {w.disease.nunique() if len(w) else 0:,} pages.",
         f"- By table: " + (", ".join(f"{k} {v}" for k, v in w.table.value_counts().items()) if len(w) else "–") + ".",
         f"- By list: " + (", ".join(f"{k} {v}" for k, v in w.list.value_counts().items()) if len(w) else "–") + ".",
         f"- Cerliponase alfa: added on {len(cer):,} pages" + (f", among them {', '.join(sorted(cer.disease_name)[:5])}" if len(cer) else "") + ".\n",
         "## Criterion: the newly removed subset must hit below 5 % (benchmark and areas)\n",
         "| Test | Newly removed | Everything else shown |", "|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['newly removed'])} | {rate(res[n]['kept'])} |" for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok else 'NOT met'}**\n",
          "## Manual check: 20 random newly removed entries (seed 16, at most 2 wrong)\n",
          "| Disease | Drug | List | Table | Right? |", "|---|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.list} | {r.table} | (to fill) |" for r in sample.itertuples()]
    (ROOT / "docs" / "R16_HUMAN_GENES.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:9]))


if __name__ == "__main__":
    main()
