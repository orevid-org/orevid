"""R10: a candidate whose current US label warns against its use in the page's disease (docs/IMPROVEMENT_PLAN.md,
«R10: a candidate whose current US label warns against its use…»; DECISIONS P102).

Flag: a sentence of `contraindications`, `boxed_warning`, `warnings_and_cautions` or `warnings` of a single-substance
current label of the drug names the page's disease (whole word, `_pat`, with `_qualifier_ok` for type 1 / type 2) and
is not negated. Broader terms of the disease are NOT used. A flagged candidate leaves the list and is shown as a risk.

    py -3 -m evaluation.r10_labels          # -> data/eval/r10_flags.parquet, docs/R10_LABEL_WARNINGS.md
    py -3 -m evaluation.r10_labels report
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
FLAGS = ROOT / "data" / "eval" / "r10_flags.parquet"
# the pairs that motivated the rule (reported, not deciding)
MOTIVATING = [("bipolar disorder", "Reboxetine"), ("bipolar disorder", "Moclobemide"),
              ("myoclonic-atonic epilepsy", "Vigabatrin"), ("myoclonic-atonic epilepsy", "Lamotrigine"),
              ("abdominal aortic aneurysm", "Alteplase")]


class Warnings:
    """Flag (drug node, disease node) pairs from the safety sections of current single-substance US labels."""

    def __init__(self, g):
        from sources.drug_status import disease_names, moiety
        from sources.fda_safety import labels
        from sources.practical import synonyms
        syn = synonyms()
        self.keys = {int(f): ({moiety(g.name(int(f)))} | {moiety(s) for s in syn.get(int(f), ())}) - {""} for f in g.drugs}
        self.fda = labels()
        self.dnames = disease_names(g)
        self.g = g
        self._cache, self._texts, self._pats = {}, {}, {}

    def texts(self, f):
        """Single-substance label sections of a drug node, identical texts kept once (generic copies repeat)."""
        f = int(f)
        if f not in self._texts:
            seen, out = set(), []
            for k in self.keys.get(f, ()):
                for rec in self.fda.get(k, ()):
                    if rec["combo"]:
                        continue
                    for section, text in rec["sections"].items():
                        key = (section, hash(text))
                        if text and key not in seen:
                            seen.add(key)
                            out.append((section, text, rec["title"], rec["url"]))
            self._texts[f] = out
        return self._texts[f]

    def pattern(self, d):
        """One regex for all the names of a disease (same word boundaries as `_pat`)."""
        from sources.drug_status import _pat
        d = int(d)
        if d not in self._pats:
            names = sorted(self.dnames.get(d) or {str(self.g.name(d)).lower()}, key=len, reverse=True)
            self._pats[d] = (re.compile("|".join(_pat(n) for n in names), re.I), names)
        return self._pats[d]

    def check(self, f, d):
        """(flagged, section, sentence, label title, url) for one pair."""
        key = (int(f), int(d))
        if key in self._cache:
            return self._cache[key]
        from sources.drug_status import NEG, SENT, _qualifier_ok
        pat, names = self.pattern(d)
        out = (False, "", "", "", "")
        for section, text, title, url in self.texts(f):
            if not pat.search(text):
                continue
            for sent in SENT.split(text):
                found = [m.group(0).lower() for m in pat.finditer(sent)]
                if not found or NEG.search(sent) or not _qualifier_ok(sent, found):
                    continue
                out = (True, section, sent.strip()[:300], title, url)
                self._cache[key] = out
                return out
        self._cache[key] = out
        return out

    def flagged(self, f, d):
        return self.check(f, d)[0]


def website():
    """Flag every shown candidate (candidates and direct extensions) of the built pages."""
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from web.build import DEST
    t0 = time.time()
    g = Graph()
    W = Warnings(g)
    by_name = defaultdict(list)
    for x in np.flatnonzero(g.types == "drug"):
        by_name[g.name(int(x))].append(int(x))
    rows = []
    pages = 0
    for fj in sorted((DEST / "d").glob("*.json")):
        for k, v in json.loads(fj.read_text("utf-8")).items():
            pages += 1
            d = int(k)
            for section in ("candidates", "extensions"):
                for c in v.get(section) or []:
                    if not isinstance(c, dict):
                        continue
                    for f in by_name.get(c["name"], ()):
                        ok, sec, sent, title, url = W.check(f, d)
                        if ok:
                            rows.append({"disease": d, "disease_name": v["name"], "drug": f, "drug_name": c["name"],
                                         "list": section, "section": sec, "sentence": sent, "label": title, "url": url})
                            break
        if pages % 2000 < 500:
            print(f"  {pages:,} pages, {len(rows):,} flags ({time.time() - t0:.0f} s)", flush=True)
    out = pd.DataFrame(rows)
    out.to_parquet(FLAGS, index=False)
    print(f"{len(out):,} flags on {out.disease.nunique():,} of {pages:,} pages ({time.time() - t0:.0f} s)")
    return out, pages


def task_rates(t, W, tables):
    """Hit rate of flagged vs unflagged shown candidates (top 25) and the share of top-25 hits removed."""
    g = t["g"]
    keys = ("flagged", "shown unflagged", "top 25", "flagged extensions", "unflagged extensions",
            "flagged shared-genes", "unflagged shared-genes")
    out = {k: [0, 0] for k in keys}
    for c, d in enumerate(t["D"]):
        for j in t["top"][c]:
            hit = int(t["hits"][c][j])
            out["top 25"][0] += hit
            out["top 25"][1] += 1
            ext, gen = bool(t["V"][j, c]), bool(tables[j, c])
            if not (ext or gen):
                continue
            flag = W.flagged(int(g.drugs[j]), int(d))
            # the registered comparison, and the same split by list (extensions hit far more often by construction)
            for key in ((("flagged" if flag else "shown unflagged"),),
                        ((("flagged " if flag else "unflagged ") + ("extensions" if ext else "shared-genes")),)):
                out[key[0]][0] += hit
                out[key[0]][1] += 1
    return out


def rates():
    """Criterion (b) on the benchmark, the areas and the external exam."""
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    W = Warnings(Graph())
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)],
                        "areas": [(a, 1) for a in AREAS]}.items():
        tot = None
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = task_rates(t, W, Genes(t["g"], t["D"]).table("base"))
            tot = tot or {k: [0, 0] for k in r}
            for k in tot:
                tot[k] = [tot[k][0] + r[k][0], tot[k][1] + r[k][1]]
            print(f"  {name} {split} {seed}: {r}", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = task_rates(t, W, Genes(t["g"], t["D"]).table("base"))
    (ROOT / "data" / "eval" / "r10_rates.json").write_text(json.dumps(res, indent=1), "utf-8")
    return res


def report():
    res = json.loads((ROOT / "data" / "eval" / "r10_rates.json").read_text("utf-8"))
    f = pd.read_parquet(FLAGS)
    pages = json.loads((ROOT / "data" / "eval" / "r10_pages.json").read_text("utf-8"))["pages"]
    per_page = f.groupby("disease").size()
    rng = np.random.default_rng(10)
    sample = f.iloc[rng.choice(len(f), min(50, len(f)), replace=False)]
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok_b = all(res[n]["flagged"][1] == 0 or
               (res[n]["flagged"][0] / max(res[n]["flagged"][1], 1) < res[n]["shown unflagged"][0] / max(res[n]["shown unflagged"][1], 1)
                and res[n]["flagged"][0] < 0.02 * max(res[n]["top 25"][0], 1))
               for n in ("benchmark", "areas", "external"))
    L = ["# R10. Candidates whose current US label warns against the page's disease\n",
         "Generated by `py -3 -m evaluation.r10_labels`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «R10». Labels: openFDA drug labels (October 2026 files, public domain), sections "
         "`contraindications`, `boxed_warning`, `warnings_and_cautions`, `warnings`, single-substance labels only.\n",
         "## Report (fixed before any result, not deciding)\n",
         f"- Flags: {len(f):,} shown candidates on {f.disease.nunique():,} of {pages:,} pages "
         f"({100 * f.disease.nunique() / pages:.1f} %); per flagged page mean {per_page.mean():.1f}, maximum {per_page.max()}.",
         f"- By list: " + ", ".join(f"{k} {v:,}" for k, v in f.list.value_counts().items())
         + "; by section: " + ", ".join(f"{k} {v:,}" for k, v in f.section.value_counts().items()) + ".",
         "- Motivating pairs:"]
    for dis, drug in MOTIVATING:
        hit = f[(f.disease_name.str.lower() == dis) & (f.drug_name.str.lower() == drug.lower())]
        L.append(f"  - {drug} on «{dis}»: " + (f"flagged ({hit.iloc[0].section})" if len(hit) else "not flagged"))
    L += ["", "## Criterion (b): flagged candidates must hit less often, and remove under 2 % of the top-25 hits\n",
          "| Test | Flagged | Shown, not flagged | Hits removed, share of top-25 hits |", "|---|---|---|---|"]
    for n in ("benchmark", "areas", "external"):
        r = res[n]
        L.append(f"| {n} | {rate(r['flagged'])} | {rate(r['shown unflagged'])} | "
                 f"{100 * r['flagged'][0] / max(r['top 25'][0], 1):.2f} % ({r['flagged'][0]} of {r['top 25'][0]}) |")
    L += ["", "Same comparison within each list, since direct extensions hit far more often than shared-genes "
          "candidates and 44 % of the flags are extensions (not part of the registered criterion):\n",
          "| Test | Flagged extensions | Extensions, not flagged | Flagged shared-genes | Shared-genes, not flagged |",
          "|---|---|---|---|---|"]
    for n in ("benchmark", "areas", "external"):
        r = res[n]
        L.append(f"| {n} | {rate(r['flagged extensions'])} | {rate(r['unflagged extensions'])} | "
                 f"{rate(r['flagged shared-genes'])} | {rate(r['unflagged shared-genes'])} |")
    L += ["", f"**Criterion (b): {'met' if ok_b else 'NOT met'}.**\n",
          "## Criterion (a): 50 random flagged website pairs (seed 10), read on the label (at most 2 wrong)\n",
          "| Disease | Drug | Section | Sentence | Label | Right? |", "|---|---|---|---|---|---|"]
    L += [f"| {r.disease_name} | {r.drug_name} | {r.section} | {r.sentence.replace('|', '/')} | "
          f"[{r.label}]({r.url}) | (to fill) |" for r in sample.itertuples()]
    text = "\n".join(L) + "\n"
    (ROOT / "docs" / "R10_LABEL_WARNINGS.md").write_text(text, "utf-8")
    print("\n".join(L[:14]))


def main():
    if sys.argv[1:] == ["report"]:
        return report()
    if sys.argv[1:] == ["rates"]:
        return rates()
    out, pages = website()
    (ROOT / "data" / "eval" / "r10_pages.json").write_text(json.dumps({"pages": pages}), "utf-8")
    rates()
    report()


if __name__ == "__main__":
    main()
