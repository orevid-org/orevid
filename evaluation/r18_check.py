"""R18 (P113): photosensitisers are shown only where photodynamic therapy has been tried on the disease or next to it.
Class and criteria fixed before running: docs/IMPROVEMENT_PLAN.md, «Registered 13-12-2026 (home PC), before any run:
R18». ChEMBL mechanism of action, or the indications text of a current single-substance US label.

    py -3 -m evaluation.r18_check     # -> resources/photosensitisers.csv, docs/R18_PHOTOSENSITISERS.md
"""
import json
import re
import sys
import sqlite3
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
LABEL = re.compile(r"\b(laser light|laser illumination|photodynamic therapy|light activation|photoactivat)\w*", re.I)


def tried_near(g, drugs):
    """R18 (adopted): {drug node: diseases where it is indicated or has a phase 2+ record, plus their one-step
    ontology neighbours}. R18b widened this to descendants and became inert (14 entries instead of 381), because
    porfimer sodium is indicated for the broad term «lung cancer» and its descendants are every lung cancer."""
    from graph import CLINICAL, INDICATION, ONTOLOGY
    I = g.M(f"{INDICATION}|{CLINICAL}:approved|{CLINICAL}:phase 3|{CLINICAL}:phase 2").tocsr()
    O = g.M(ONTOLOGY).tocsr()
    out = {}
    for f in drugs:
        ds = {int(x) for x in I.indices[I.indptr[f]:I.indptr[f + 1]]}
        near = set(ds)
        for d in ds:
            near.update(int(x) for x in O.indices[O.indptr[d]:O.indptr[d + 1]])
        out[f] = near
    return out


def photosensitisers(g):
    """{drug node: (source, evidence)} for the class, from ChEMBL's mechanism and the label text."""
    from sources.chembl_qsar import database
    from sources.drug_status import fda_labels, moiety
    from sources.practical import synonyms
    con = sqlite3.connect(database())
    q = ("SELECT md.pref_name, dm.mechanism_of_action FROM drug_mechanism dm "
         "JOIN molecule_dictionary md ON dm.molregno = md.molregno "
         "WHERE lower(dm.mechanism_of_action) LIKE '%photosensit%' OR lower(dm.mechanism_of_action) LIKE '%photodynamic%'")
    mech = {}
    for n, m in con.execute(q).fetchall():  # ChEMBL names the salt («talaporfin sodium»): the moiety is the key too
        if n:
            mech[str(n).lower()] = m
            mech.setdefault(moiety(str(n).lower()), m)
    fda = fda_labels()
    syn = synonyms()
    out = {}
    for x in np.flatnonzero(g.types == "drug"):
        f = int(x)
        name = str(g.name(f))
        keys = ({moiety(name)} | {moiety(s) for s in syn.get(f, ())}) - {""}
        hit = next((mech[k] for k in {name.lower()} | keys if k in mech), None)
        if hit:
            out[f] = ("ChEMBL mechanism", hit)
            continue
        for k in keys:
            for text, combo, title, url in fda.get(k, ()):
                if combo:
                    continue
                m = LABEL.search(text)
                if m:
                    out[f] = ("US label", f"«{m.group(0)}» in {title}")
                    break
            if f in out:
                break
    return out


def tried_near_b(g, drugs):
    """R18b (not adopted: inert, 14 entries): {drug node: diseases where it is indicated or has a phase 2+ record, their descendants, their one-step
    ontology neighbours and the descendants of those}. A subtype of an indicated disease is still indicated
    territory: porfimer sodium is approved for non-small cell lung carcinoma, and lung sarcomatoid carcinoma is one."""
    from collections import defaultdict
    from graph import CLINICAL, INDICATION, ONTOLOGY
    from sources.hierarchy import load as load_hierarchy
    I = g.M(f"{INDICATION}|{CLINICAL}:approved|{CLINICAL}:phase 3|{CLINICAL}:phase 2").tocsr()
    O = g.M(ONTOLOGY).tocsr()
    h = load_hierarchy()
    children = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))

    def below(seed):
        seen, stack = set(), list(seed)
        while stack:
            for c in children.get(stack.pop(), []):
                if c not in seen:
                    seen.add(c)
                    stack.append(c)
        return seen
    out = {}
    for f in drugs:
        ds = {int(x) for x in I.indices[I.indptr[f]:I.indptr[f + 1]]}
        near = set(ds) | below(ds)
        for d in ds:
            near.update(int(x) for x in O.indices[O.indptr[d]:O.indptr[d + 1]])
        out[f] = near | below(near)
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.twins import twins
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST
    t0 = time.time()
    g = Graph()
    cls = photosensitisers(g)
    near = tried_near(g, cls)
    tw = twins(g, "disease")
    from sources.hierarchy import load as load_hierarchy
    h = load_hierarchy()
    children = defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))

    def family(d):
        seen, stack = set(), list(children.get(int(d), []))
        while stack:
            m = stack.pop()
            if m not in seen:
                seen.add(m)
                stack.extend(children.get(m, []))
        return {int(d)} | seen | set(tw.get(int(d), {int(d)}))
    pd.DataFrame([{"drug": g.name(f), "source": s, "evidence": e} for f, (s, e) in sorted(cls.items(), key=lambda kv: g.name(kv[0]))]
                 ).to_csv(ROOT / "resources" / "photosensitisers.csv", index=False)
    print(f"class: {len(cls)} drugs ({time.time() - t0:.0f} s)", flush=True)
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    rows = []
    pages = {}
    for fj in sorted((DEST / "d").glob("*.json")):
        pages.update({int(k): v for k, v in json.loads(fj.read_text("utf-8")).items()})
    for d, v in pages.items():
        fam = None
        for sec in ("candidates", "extensions", "no_use"):
            for c in v.get(sec) or []:
                if not isinstance(c, dict):
                    continue
                fs = [f for f in by_name.get(c["name"], ()) if f in cls]
                if not fs:
                    continue
                if fam is None:
                    fam = family(d)
                if not any(near[f] & fam for f in fs):
                    rows.append({"disease": d, "disease_name": v["name"], "drug": c["name"], "list": sec,
                                 "source": cls[fs[0]][0]})
    w = pd.DataFrame(rows)
    w.to_parquet(ROOT / "data" / "eval" / "r18_website.parquet", index=False)
    print(f"website: {len(w):,} entries on {w.disease.nunique() if len(w) else 0:,} pages", flush=True)
    kg = load_kg()
    types = node_types(kg)

    def rates(t, gn):
        gg = t["g"]
        p_ = gn.pvalues(gn.N)
        sig = (gn.K >= 3) & (p_ < 1e-5)
        T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
        out = {k: [0, 0] for k in ("removed", "kept")}
        for c, d in enumerate(t["D"]):
            fam = None
            for j in t["top"][c]:
                if not (t["V"][j, c] or T_all[j, c]):
                    continue
                f = int(gg.drugs[j])
                key = "kept"
                if f in cls:
                    if fam is None:
                        fam = family(int(d))
                    if not (near[f] & fam):
                        key = "removed"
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
    rng = np.random.default_rng(18)
    sample = w.iloc[rng.choice(len(w), min(20, len(w)), replace=False)] if len(w) else w
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["removed"][1] == 0 or res[n]["removed"][0] / res[n]["removed"][1] < 0.05 for n in ("benchmark", "areas"))
    tal = w[w.drug == "Talaporfin"] if len(w) else w
    L = ["# R18. Photosensitisers, which do nothing without a laser\n",
         "Generated by `py -3 -m evaluation.r18_check`. Class and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 13-12-2026 (home PC), before any run: R18».\n", "## The class\n",
         "| Drug | Found by | Evidence |", "|---|---|---|"]
    L += [f"| {g.name(f)} | {s} | {e} |" for f, (s, e) in sorted(cls.items(), key=lambda kv: g.name(kv[0]))]
    L += ["", "## Report\n",
          f"- Entries removed: {len(w):,} on {w.disease.nunique() if len(w) else 0:,} pages "
          f"({', '.join(f'{k} {v}' for k, v in w.list.value_counts().items()) if len(w) else '–'}).",
          f"- Talaporfin: {len(tal):,} entries" + (f", among them {', '.join(sorted(tal.disease_name)[:6])}" if len(tal) else "") + ".\n",
          "## Criterion: the removed subset must hit below 5 % (benchmark and areas)\n",
          "| Test | Removed | Everything else shown |", "|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['removed'])} | {rate(res[n]['kept'])} |" for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok else 'NOT met'}**\n",
          "## Manual check: 20 random removed entries (seed 18, at most 2 wrong)\n",
          "| Disease | Drug | List | Right? |", "|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.list} | (to fill) |" for r in sample.itertuples()]
    (ROOT / "docs" / "R18_PHOTOSENSITISERS.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:10]))


if __name__ == "__main__":
    main()
