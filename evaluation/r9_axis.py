"""R9 (docs/IMPROVEMENT_PLAN.md, «Registered 12-12-2026 (home PC, night), before any run: R9»; DECISIONS P103).

R9a (control, never adopted): a shared-genes candidate whose drug has no target among the genes the page's disease
shares with the via disease — P29's filter, re-measured on today's pipeline.
R9b (decided): a drug of `resources/axis_specific_drugs.csv` is removed from a page whose disease (with its twins and
descendants) has genes and none of them is an axis gene of the drug — R5's shape, R5's criteria.

    py -3 -m evaluation.r9_axis          # -> data/eval/r9_axis.json, docs/R9_AXIS.md
    py -3 -m evaluation.r9_axis report
"""
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "eval" / "r9_axis.json"
MOTIVATING = [("rheumatoid arthritis", "Methimazole"), ("rheumatoid arthritis", "Carbimazole"),
              ("rheumatoid arthritis", "Dibromotyrosine"), ("multiple sclerosis", "Insulin lispro"),
              ("multiple sclerosis", "Insulin glargine")]


def axis_table(g, name="axis_specific_drugs.csv"):
    """{drug node: set of axis gene nodes} from a resources table (both nodes of a twin drug)."""
    t = pd.read_csv(ROOT / "resources" / name)
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    gene = {g.name(int(x)): int(x) for x in np.flatnonzero(g.types == "gene/protein")}
    out = {}
    for drug, genes in zip(t.drug, t.genes):
        gs = {gene[n] for n in re.split(r"[|;]", str(genes)) if n in gene}
        for f in by_name.get(drug, ()):
            out[f] = gs
    return out


def disease_genes(g):
    """d -> genes of d, its twins and its descendants (web/build.py's `genes_d`)."""
    from evaluation.twins import twins
    from sources.hierarchy import load as load_hierarchy
    from graph import GENES_ALL
    h = load_hierarchy()
    children = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[a_].append(b_)
    tw = twins(g, "disease")
    G = g.M(GENES_ALL).tocsr()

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


def task_rates(t, gn, axis, genes_of, targets):
    """Hit rates of what R9a and R9b remove among the shared-genes candidates of the top 25."""
    g = t["g"]
    p = gn.pvalues(gn.N)
    sig = (gn.K >= 3) & (p < 1e-5)
    T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
    from evaluation.txgnn import GENES_EXTRA, INDICATION
    I = g.M(INDICATION).tocsr()
    Gm = g.M(GENES_EXTRA).tocsr()
    gene_set = lambda m: set(int(x) for x in Gm.indices[Gm.indptr[m]:Gm.indptr[m + 1]])
    out = {k: [0, 0] for k in ("R9a removed", "R9a kept", "R9b removed", "R9b kept", "both removed")}
    cache_d = {}
    for c, d in enumerate(t["D"]):
        d = int(d)
        gd = cache_d.setdefault(d, gene_set(d))
        axis_ok = None
        for j in t["top"][c]:
            if t["V"][j, c] or not T_all[j, c]:
                continue
            f = int(g.drugs[j])
            hit = int(t["hits"][c][j])
            # R9a: the drug's targets against the genes shared with every significant via disease
            ind_f = set(int(x) for x in I.indices[I.indptr[f]:I.indptr[f + 1]])
            via = [int(m) for k, m in enumerate(gn.M) if sig[c, k] and int(m) in ind_f]
            shared = set()
            for m in via:
                shared |= gd & cache_d.setdefault(int(m), gene_set(int(m)))
            a_removed = not (targets.get(f, set()) & shared)
            # R9b: an axis drug on a disease with genes, none of them of its axis
            if f in axis:
                if axis_ok is None:
                    axis_ok = genes_of(d)
                b_removed = bool(axis_ok) and not (axis[f] & axis_ok)
            else:
                b_removed = False
            for key, flag in (("R9a removed", a_removed), ("R9a kept", not a_removed),
                              ("R9b removed", b_removed), ("R9b kept", not b_removed),
                              ("both removed", a_removed and b_removed)):
                if flag:
                    out[key][0] += hit
                    out[key][1] += 1
    return out


def website(g, axis, genes_of, targets):
    """Entries each variant would remove from the built pages."""
    import json as js
    from web.build import DEST, valid_similar
    from graph import GENES_ALL
    G = g.M(GENES_ALL).tocsr()
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    dis_by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "disease"):
        dis_by_name[g.name(int(x))].append(int(x))
    rows = []
    for fj in sorted((DEST / "d").glob("*.json")):
        for k, v in js.loads(fj.read_text("utf-8")).items():
            d = int(k)
            gd = {int(x) for x in G.indices[G.indptr[d]:G.indptr[d + 1]]} if d < G.shape[0] else set()
            axis_ok = None
            for c in v.get("candidates") or []:
                via_names = [m[0] for e in c.get("expl", []) if e.get("t") == "similar"
                             for m in e.get("m", []) if valid_similar(m)]
                if not via_names:
                    continue
                fs = by_name.get(c["name"], [])
                shared = set()
                for n in via_names:
                    for m in dis_by_name.get(n, []):
                        if m < G.shape[0]:
                            shared |= gd & {int(x) for x in G.indices[G.indptr[m]:G.indptr[m + 1]]}
                a_removed = not any(targets.get(f, set()) & shared for f in fs)
                in_axis = [f for f in fs if f in axis]
                b_removed = False
                if in_axis:
                    if axis_ok is None:
                        axis_ok = genes_of(d)
                    b_removed = bool(axis_ok) and not any(axis[f] & axis_ok for f in in_axis)
                if a_removed or b_removed:
                    rows.append({"disease": d, "disease_name": v["name"], "drug": c["name"],
                                 "via": ", ".join(via_names[:3]), "R9a": a_removed, "R9b": b_removed})
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph, TARGET
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    t0 = time.time()
    g = Graph()
    axis = axis_table(g)
    genes_of = disease_genes(g)
    T = g.M(TARGET).tocsr()
    targets = {int(f): {int(x) for x in T.indices[T.indptr[int(f)]:T.indptr[int(f) + 1]]} for f in g.drugs}
    w = website(g, axis, genes_of, targets)
    w.to_parquet(ROOT / "data" / "eval" / "r9_website.parquet", index=False)
    print(f"website: R9a {int(w.R9a.sum()):,} entries, R9b {int(w.R9b.sum()):,} ({time.time() - t0:.0f} s)", flush=True)
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)], "areas": [(a, 1) for a in AREAS]}.items():
        tot = None
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = task_rates(t, Genes(t["g"], t["D"]), axis, genes_of, targets)
            tot = tot or {k: [0, 0] for k in r}
            for k in tot:
                tot[k] = [tot[k][0] + r[k][0], tot[k][1] + r[k][1]]
            print(f"  {name} {split} {seed}: {r} ({time.time() - t0:.0f} s)", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = task_rates(t, Genes(t["g"], t["D"]), axis, genes_of, targets)
    OUT.write_text(json.dumps(res, indent=1), "utf-8")
    report()


def report():
    res = json.loads(OUT.read_text("utf-8"))
    w = pd.read_parquet(ROOT / "data" / "eval" / "r9_website.parquet")
    b = w[w.R9b]
    rng = np.random.default_rng(9)
    sample = b.iloc[rng.choice(len(b), min(20, len(b)), replace=False)] if len(b) else b
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    okb = all(res[n]["R9b removed"][1] == 0 or res[n]["R9b removed"][0] / res[n]["R9b removed"][1] < 0.05
              for n in ("benchmark", "areas"))
    enough = all(res[n]["R9b removed"][1] >= 20 for n in ("benchmark", "areas"))
    L = ["# R9. A drug whose organ axis the page's disease does not share\n",
         "Generated by `py -3 -m evaluation.r9_axis`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 12-12-2026 (home PC, night), before any run: R9». R9a is a control "
         "(P29's mechanistic filter) and is never adopted; R9b is the decided rule.\n",
         "## Hit rate among the shared-genes candidates of the top 25\n",
         "| Test | R9a removed | R9a kept | R9b removed | R9b kept |", "|---|---|---|---|---|"]
    for n in ("benchmark", "areas", "external"):
        r = res[n]
        L.append(f"| {n} | {rate(r['R9a removed'])} | {rate(r['R9a kept'])} | {rate(r['R9b removed'])} | {rate(r['R9b kept'])} |")
    L += ["", f"**R9b hit-rate criterion (removed below 5 % on benchmark and areas): {'met' if okb else 'NOT met'}**"
          + ("" if enough else " (fewer than 20 removed candidates in a test set: as registered, the decision rests on "
             "the manual check).") + "\n",
          "**R9a (control, P29 repeated):** " + "; ".join(
              f"{n} {rate(res[n]['R9a removed'])} removed against {rate(res[n]['R9a kept'])} kept"
              for n in ("benchmark", "areas", "external")) + ".\n",
          "## Website\n",
          f"- R9a would remove {int(w.R9a.sum()):,} shown candidates on {w[w.R9a].disease.nunique():,} pages.",
          f"- R9b would remove {len(b):,} shown candidates on {b.disease.nunique():,} pages; "
          f"{int((w.R9a & w.R9b).sum()):,} of them are removed by R9a too.", "", "Motivating pairs:"]
    for dis, drug in MOTIVATING:
        hit = w[(w.disease_name.str.lower() == dis) & (w.drug == drug)]
        L.append(f"  - {drug} on «{dis}»: " + ("removed by R9b" if len(hit) and bool(hit.iloc[0].R9b)
                 else "shown (not in the axis table or the disease shares the axis)" if not len(hit)
                 else "removed by R9a only"))
    L += ["", "## Manual check: 20 random entries R9b removes (seed 9, at most 2 wrong)\n",
          "| Disease | Drug | Through | Right? |", "|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.via} | (to fill) |" for r in sample.itertuples()]
    (ROOT / "docs" / "R9_AXIS.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    report() if sys.argv[1:] == ["report"] else main()
