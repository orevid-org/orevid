"""R19 (P114): the descendant set of the specific-therapy rules (R5, R9b, R5d, R16) takes MONDO's own `is_a` graph in
union with the Open Targets one. Protocol and criteria: docs/IMPROVEMENT_PLAN.md, «Registered 13-12-2026 (home PC),
before any run: R19 … and R17b». It can only make the gene sets larger, so it removes less; the check is on what it
brings back.

    py -3 -m evaluation.r19_check     # -> data/eval/r19_back.parquet, docs/R19_MONDO_HIERARCHY.md
"""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def gene_sets(g, rel, children):
    """d -> genes of d, its twins and its descendants under the given children map."""
    from evaluation.twins import twins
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


def both_children(g):
    """(current map, union with MONDO's is_a)."""
    from sources.hierarchy import load as load_hierarchy, mondo_children
    h = load_hierarchy()
    now = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        now[int(a_)].append(int(b_))
    mondo = mondo_children(g)
    union = defaultdict(list)
    for d in set(now) | set(mondo):
        union[d] = sorted(set(now.get(d, [])) | set(mondo.get(d, [])))
    return now, union


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.r16_check import TABLES, HUMAN, removals
    from evaluation.r9_axis import axis_table
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST
    t0 = time.time()
    g = Graph()
    tables = {n: axis_table(g, n) for n in TABLES}
    all_drugs = {f: gs for t in tables.values() for f, gs in t.items()}
    now_ch, union_ch = both_children(g)
    now, union = gene_sets(g, HUMAN, now_ch), gene_sets(g, HUMAN, union_ch)
    pages = {}
    for fj in sorted((DEST / "d").glob("*.json")):
        pages.update({int(k): v for k, v in json.loads(fj.read_text("utf-8")).items()})
    r_now = removals(g, tables, now, pages)
    r_new = removals(g, tables, union, pages)
    back = {k: v for k, v in r_now.items() if k not in r_new}
    added = {k: v for k, v in r_new.items() if k not in r_now}
    print(f"removals: now {len(r_now):,}, with MONDO {len(r_new):,}; brought back {len(back):,}, added {len(added):,} "
          f"({time.time() - t0:.0f} s)", flush=True)
    w = pd.DataFrame([{"disease": d, "disease_name": v[0], "drug": n, "list": v[1], "table": v[2]} for (d, n), v in back.items()])
    w.to_parquet(ROOT / "data" / "eval" / "r19_back.parquet", index=False)
    kg = load_kg()
    types = node_types(kg)

    def rates(t, gn):
        gg = t["g"]
        p_ = gn.pvalues(gn.N)
        sig = (gn.K >= 3) & (p_ < 1e-5)
        T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
        out = {k: [0, 0] for k in ("brought back", "still removed", "kept")}
        for c, d in enumerate(t["D"]):
            d = int(d)
            cn = cu = None
            for j in t["top"][c]:
                if not (t["V"][j, c] or T_all[j, c]):
                    continue
                f = int(gg.drugs[j])
                key = "kept"
                if f in all_drugs:
                    if cn is None:
                        cn, cu = now(d), union(d)
                    rm_now = bool(cn) and not (all_drugs[f] & cn)
                    rm_new = bool(cu) and not (all_drugs[f] & cu)
                    if rm_now and not rm_new:
                        key = "brought back"
                    elif rm_new:
                        key = "still removed"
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
    (ROOT / "data" / "eval" / "r19_rates.json").write_text(json.dumps(res, indent=1), "utf-8")
    rng = np.random.default_rng(23)
    sample = w.iloc[rng.choice(len(w), min(20, len(w)), replace=False)] if len(w) else w
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    L = ["# R19. MONDO's own hierarchy for the specific-therapy rules\n",
         "Generated by `py -3 -m evaluation.r19_check`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 13-12-2026 (home PC), before any run: R19 … and R17b».\n", "## Report\n",
         f"- Entries the three rules remove: {len(r_now):,} today, {len(r_new):,} with MONDO's descendants in union; "
         f"**{len(back):,} brought back**, {len(added):,} added.",
         f"- Brought back by table: " + (", ".join(f"{k} {v}" for k, v in w.table.value_counts().items()) if len(w) else "–") + ".\n",
         "## Hit rate of what it brings back\n", "| Test | Brought back | Still removed | Everything else shown |", "|---|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['brought back'])} | {rate(res[n]['still removed'])} | {rate(res[n]['kept'])} |"
          for n in ("benchmark", "areas", "external")]
    L += ["", "## Check: 20 random brought-back entries (seed 23, at most 2 that should have stayed removed)\n",
          "| Disease | Drug | List | Table | Should it have stayed removed? |", "|---|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.list} | {r.table} | (to fill) |" for r in sample.itertuples()]
    (ROOT / "docs" / "R19_MONDO_HIERARCHY.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:7]))


if __name__ == "__main__":
    main()
