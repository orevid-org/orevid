"""R10: the safety sections of current US labels (openFDA drug labels, public domain; the October 2026 files already
downloaded for N4). Protocol: docs/IMPROVEMENT_PLAN.md, «R10: a candidate whose current US label warns against its use
in the page's disease is removed and shown as a risk».

Sections kept: contraindications, boxed_warning, warnings_and_cautions, warnings. Drugs are matched by active moiety
exactly as in sources/drug_status.py, and single-substance labels are kept apart from combination products.

    py -3 -m sources.fda_safety      # -> data/ext/fda_safety.parquet
"""
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FDA = ROOT / "data" / "raw" / "openfda"
DEST = ROOT / "data" / "ext" / "fda_safety.parquet"
SECTIONS = ("contraindications", "boxed_warning", "warnings_and_cautions", "warnings", "precautions")
# R20b (P115): older labels keep «lowers the seizure threshold» in PRECAUTIONS, loxapine's among them.
LIMIT = 20000  # characters kept per section (warnings sections are long; the matched sentence must be inside)


def build():
    import ijson
    rows = []
    for z in sorted(FDA.glob("drug-label-*.json.zip")):
        with zipfile.ZipFile(z) as zf, zf.open(zf.namelist()[0]) as fh:
            for r in ijson.items(fh, "results.item"):
                text = {s: " ".join(r.get(s) or [])[:LIMIT] for s in SECTIONS}
                if not any(text.values()):
                    continue
                o = r.get("openfda") or {}
                rows.append({"substances": "|".join(o.get("substance_name") or []),
                             "generic": "|".join(o.get("generic_name") or []),
                             "title": (o.get("brand_name") or [""])[0], "time": r.get("effective_time", ""),
                             "set_id": r.get("set_id", ""), **text})
        print(f"  {z.name}: {len(rows):,} labels with a safety section so far", flush=True)
    DEST.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_parquet(DEST, index=False)
    print(f"{len(rows):,} labels -> {DEST}")


def labels():
    """moiety -> list of dicts (sections, combination flag, title, DailyMed link), as sources/drug_status.fda_labels."""
    import re
    from sources.drug_status import moiety
    if not DEST.exists():
        build()
    df = pd.read_parquet(DEST)
    out = defaultdict(list)
    for r in df.itertuples(index=False):
        sl = [x for x in r.substances.split("|") if x]
        gl = [x for x in r.generic.split("|") if x]
        names = {moiety(x) for x in sl + gl} - {""}
        combo = len(sl) > 1 or any(re.search(r"\band\b|,|/", x, re.I) for x in gl)
        rec = {"sections": {s: getattr(r, s) for s in SECTIONS}, "combo": combo, "title": r.title,
               "url": f"https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid={r.set_id}"}
        for n in names:
            out[n].append(rec)
    return out


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    build()
