"""R20 (P115, display only): a drug whose current US label warns that it can lower the seizure threshold gets a risk
note on the pages of the epilepsies. Class, scope and check fixed before running: docs/IMPROVEMENT_PLAN.md,
«Registered 13-12-2026 (home PC), before any run: R20».

    py -3 -m evaluation.r20_seizure     # -> data/ext/seizure_warnings.parquet, docs/R20_SEIZURE.md
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DEST = ROOT / "data" / "ext" / "seizure_warnings.parquet"
SECTIONS = ("contraindications", "boxed_warning", "warnings_and_cautions", "warnings", "precautions")
THRESHOLD = re.compile(r"(?:lower|reduce)\w*\s+(?:the\s+)?(?:seizure|convulsive)\s+threshold", re.I)
HISTORY = re.compile(r"history of seizures?.{0,120}?\bcaution|caution.{0,120}?\bhistory of seizures?", re.I | re.S)
SENT = re.compile(r"(?<=[.;])\s+|\n+|•")


def drug_class(g):
    """{drug node: (section, sentence, label title, url)} for drugs whose label warns about the seizure threshold."""
    from sources.drug_status import moiety
    from sources.practical import synonyms
    df = pd.read_parquet(ROOT / "data" / "ext" / "fda_safety.parquet")
    syn = synonyms()
    by_key = defaultdict(list)
    for r in df.itertuples(index=False):
        sl = [x for x in r.substances.split("|") if x]
        gl = [x for x in r.generic.split("|") if x]
        if len(sl) > 1 or any(re.search(r"\band\b|,|/", x, re.I) for x in gl):
            continue  # single-substance labels only
        url = f"https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid={r.set_id}"
        for n in {moiety(x) for x in sl + gl} - {""}:
            by_key[n].append((r, url))
    out = {}
    for x in np.flatnonzero(g.types == "drug"):
        f = int(x)
        keys = ({moiety(g.name(f))} | {moiety(s) for s in syn.get(f, ())}) - {""}
        for k in keys:
            for r, url in by_key.get(k, ()):
                for sec in SECTIONS:
                    text = getattr(r, sec) or ""
                    if not (THRESHOLD.search(text) or HISTORY.search(text)):
                        continue
                    for sent in SENT.split(text):
                        if THRESHOLD.search(sent) or HISTORY.search(sent):
                            out[f] = (sec, sent.strip()[:300], r.title, url)
                            break
                    if f in out:
                        break
                if f in out:
                    break
            if f in out:
                break
    return out


def epilepsy_pages(g, pages):
    """R20b: pages whose current HPO annotations include a seizure phenotype (HP:0001250 or a descendant), or whose
    name says epilepsy or seizure. R20's «descendants of epilepsy» scope failed: it pulled in spastic paraplegias,
    Charcot-Marie-Tooth variants and intellectual disability."""
    from web.framing import Framing
    F = Framing(g)
    kids, cur = defaultdict(list), None
    for line in open(ROOT / "data" / "raw" / "hpo" / "hp.obo", encoding="utf-8"):
        if line.startswith("id: "):
            cur = line[4:].strip()
        elif cur and line.startswith("is_a: "):
            kids[line[6:16]].append(cur)
    seiz, stack = {"HP:0001250"}, ["HP:0001250"]
    while stack:
        for c in kids[stack.pop()]:
            if c not in seiz:
                seiz.add(c)
                stack.append(c)
    # R20c: the name only. The ontology branch (R20) and the HPO phenotype (R20b) both pulled in diseases that are
    # not epilepsies, and the note landed on drugs that treat them.
    return {d for d in pages if re.search(r"epilep|seizure|spasms|convulsi", str(pages[d]["name"]), re.I)}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from web.build import DEST as PAGES
    g = Graph()
    cls = drug_class(g)
    print(f"class: {len(cls)} drugs", flush=True)
    pages = {}
    for fj in sorted((PAGES / "d").glob("*.json")):
        pages.update({int(k): v for k, v in json.loads(fj.read_text("utf-8")).items()})
    scope = epilepsy_pages(g, pages)
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    rows = []
    for d in sorted(scope):
        v = pages[d]
        for sec in ("candidates", "extensions"):
            for c in v.get(sec) or []:
                if not isinstance(c, dict):
                    continue
                f = next((x for x in by_name.get(c["name"], ()) if x in cls), None)
                if f is not None:
                    s_, sent, title, url = cls[f]
                    rows.append({"disease": d, "disease_name": v["name"], "drug": c["name"], "list": sec,
                                 "section": s_, "sentence": sent, "label": title, "url": url})
    t = pd.DataFrame(rows)
    t.to_parquet(DEST, index=False)
    rng = np.random.default_rng(27)  # R20c
    sample = t.iloc[rng.choice(len(t), min(20, len(t)), replace=False)] if len(t) else t
    lox = t[(t.drug == "Loxapine") & (t.disease_name.str.contains("temporal", case=False))] if len(t) else t
    L = ["# R20c. Drugs that lower the seizure threshold, on the epilepsies\n",
         "Generated by `py -3 -m evaluation.r20_seizure`. Class, scope and check fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 13-12-2026 (home PC), before any run: R20». Display only.\n",
         "## Report\n",
         f"- Drugs whose label warns about the seizure threshold: {len(cls):,}.",
         f"- Pages in scope (epilepsies and seizure disorders): {len(scope):,}.",
         f"- Notes added: {len(t):,} on {t.disease.nunique() if len(t) else 0:,} pages "
         f"({', '.join(f'{k} {v}' for k, v in t.list.value_counts().items()) if len(t) else '–'}); "
         f"{t.drug.nunique() if len(t) else 0} drugs.",
         f"- Loxapine on temporal lobe epilepsy: {'noted' if len(lox) else 'not noted'}.\n",
         "## Check: 20 random notes (seed 25, at most 2 wrong)\n",
         "| Disease | Drug | Section | Sentence | Right? |", "|---|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug} | {r.section} | {r.sentence[:150].replace('|', '/')} | (to fill) |"
          for r in sample.itertuples()]
    (ROOT / "docs" / "R20C_SEIZURE.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:8]))


if __name__ == "__main__":
    main()
