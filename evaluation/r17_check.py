"""R17 (P112): the gene test of R5, R9b and R5d asks GenCC whether the gene *causes* the disease, instead of whether
it is associated with human evidence (R16). Pages with no GenCC-supported gene at all are left alone.
Protocol and criteria: docs/IMPROVEMENT_PLAN.md, «Registered 13-12-2026 (home PC, night), before any run: R17».

    py -3 -m evaluation.r17_check     # -> data/eval/r17_website.parquet, docs/R17_GENCC_GENES.md
"""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def gencc_sets(g, union=False):
    """d -> GenCC-supported genes of d, its twins and its descendants. R17b (union=True): MONDO's is_a in union with
    the Open Targets parents, as R19 (P114)."""
    from evaluation.twins import twins
    from sources.hierarchy import load as load_hierarchy, mondo_children
    t = pd.read_parquet(ROOT / "data" / "ext" / "gencc.parquet")
    sup = defaultdict(set)
    for d, x in zip(t[t["class"] == "supported"].disease.astype(int), t[t["class"] == "supported"].gene.astype(int)):
        sup[int(d)].add(int(x))
    h = load_hierarchy()
    children = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))
    if union:
        for d_, ks in mondo_children(g).items():
            children[int(d_)] = sorted(set(children.get(int(d_), [])) | set(ks))
    tw = twins(g, "disease")

    def genes(d):
        seen, stack = set(), list(children.get(int(d), []))
        while stack:
            m = stack.pop()
            if m not in seen:
                seen.add(m)
                stack.extend(children.get(m, []))
        out = set()
        for m in {int(d)} | seen | set(tw.get(int(d), {int(d)})):
            out |= sup.get(int(m), set())
        return out
    return genes


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.r16_check import TABLES, HUMAN, gene_sets, removals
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
    from evaluation.r19_check import both_children, gene_sets as gs19
    _, union_ch = both_children(g)
    human, gencc = gs19(g, HUMAN, union_ch), gencc_sets(g, union=True)  # R17b: both on R19's hierarchy
    now = removals(g, tables, human, pages)          # R16, what the website has today
    new = removals(g, tables, gencc, pages)          # R17
    added = {k: v for k, v in new.items() if k not in now}
    back = {k: v for k, v in now.items() if k not in new}
    print(f"R16 {len(now):,}; R17 {len(new):,}; added {len(added):,}; brought back {len(back):,} ({time.time() - t0:.0f} s)", flush=True)
    w = pd.DataFrame([{"disease": d, "disease_name": v[0], "drug": n, "list": v[1], "table": v[2]} for (d, n), v in added.items()])
    w.to_parquet(ROOT / "data" / "eval" / "r17_website.parquet", index=False)
    bk = pd.DataFrame([{"disease_name": v[0], "drug": n, "list": v[1], "table": v[2]} for (d, n), v in back.items()])
    kg = load_kg()
    types = node_types(kg)

    def rates(t, gn):
        gg = t["g"]
        p_ = gn.pvalues(gn.N)
        sig = (gn.K >= 3) & (p_ < 1e-5)
        T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
        out = {k: [0, 0] for k in ("newly removed", "brought back", "kept")}
        for c, d in enumerate(t["D"]):
            d = int(d)
            ch = cg = None
            for j in t["top"][c]:
                if not (t["V"][j, c] or T_all[j, c]):
                    continue
                f = int(gg.drugs[j])
                key = "kept"
                if f in all_drugs:
                    if ch is None:
                        ch, cg = human(d), gencc(d)
                    rm_h = bool(ch) and not (all_drugs[f] & ch)
                    rm_g = bool(cg) and not (all_drugs[f] & cg)
                    if rm_g and not rm_h:
                        key = "newly removed"
                    elif rm_h and not rm_g:
                        key = "brought back"
                out[key][0] += int(t["hits"][c][j])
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
    rng = np.random.default_rng(24)  # R17b
    sample = w.iloc[rng.choice(len(w), min(20, len(w)), replace=False)] if len(w) else w
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["newly removed"][1] == 0 or res[n]["newly removed"][0] / res[n]["newly removed"][1] < 0.05
             for n in ("benchmark", "areas"))
    f_check = lambda name, drug: "removed" if any((v[0] == name and n == drug) for (d, n), v in new.items()) else "kept"
    L = ["# R17b. The gene must cause the disease (GenCC), not be associated with it\n",
         "Generated by `py -3 -m evaluation.r17_check`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 13-12-2026 (home PC, night), before any run: R17».\n", "## Report\n",
         f"- Entries removed: {len(now):,} with R16's human-evidence test (what the website has today), {len(new):,} "
         f"with GenCC; **{len(added):,} added** on {w.disease.nunique() if len(w) else 0:,} pages, "
         f"**{len(back):,} brought back**.",
         f"- Added by table: " + (", ".join(f"{k} {v}" for k, v in w.table.value_counts().items()) if len(w) else "–") + ".",
         f"- Cerliponase alfa on Parkinson disease: {f_check('Parkinson disease', 'Cerliponase alfa')}; "
         f"pegademase on pancreatic ductal adenocarcinoma: {f_check('pancreatic ductal adenocarcinoma', 'Pegademase')}.\n"]
    if len(bk):
        L += ["Entries R16 removes that R17 would bring back:\n", "| Disease | Drug | Table |", "|---|---|---|"]
        L += [f"| {r.disease_name} | {r.drug} | {r.table} |" for r in bk.head(30).itertuples()]
        L += [""]
    L += ["## Criterion: the newly removed subset must hit below 5 % (benchmark and areas)\n",
          "| Test | Newly removed | Brought back | Everything else shown |", "|---|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['newly removed'])} | {rate(res[n]['brought back'])} | {rate(res[n]['kept'])} |"
          for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok else 'NOT met'}**\n",
          "## Manual check: 20 random newly removed entries (seed 17, at most 2 wrong)\n",
          "| Disease | Drug | List | Table | Right? |", "|---|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.list} | {r.table} | (to fill) |" for r in sample.itertuples()]
    (ROOT / "docs" / "R17B_GENCC_GENES.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:8]))


if __name__ == "__main__":
    main()
