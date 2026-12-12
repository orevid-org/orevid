"""Validation of R8 (docs/IMPROVEMENT_PLAN.md, «Registered 08-11-2026: R8»): on a non-neoplastic disease, hide a
shared-genes candidate of ATC group L01 (antineoplastic agents) or L02 (endocrine therapy) when every disease through
which it passes the shared-genes test is neoplastic. Criteria fixed before running: hidden candidates hit below 5 % on
the benchmark (zero-shot seeds 1-5) and the nine areas (top 25); external exam reported; manual check of 20 random
hidden website entries, at most 2 wrong.

    py -3 -m evaluation.r8_check     # -> docs/R8_CANCER_DRUGS.md
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
ROOTS = ("cancer", "benign neoplasm", "hereditary neoplastic syndrome")
NAME_WORDS = ("cancer", "carcinoma", "neoplasm", "tumor", "tumour", "leukemia", "leukaemia", "lymphoma", "sarcoma", "glioma",
              "blastoma", "melanoma", "myeloma", "adenoma", "mesothelioma", "meningioma", "neurilemmoma", "schwannoma",
              "carcinoid", "seminoma", "teratoma", "myelodysplastic")


def mondo_neoplastic(G, roots=("MONDO:0005070", "MONDO:0023370")):
    """R8c: graph diseases with a MONDO id under «neoplasm» (MONDO:0005070) or «neoplastic disease or syndrome»
    (MONDO:0023370) in the full MONDO ontology (is_a)."""
    import collections
    children, cur = collections.defaultdict(set), None
    for line in open(ROOT / "data" / "raw" / "mondo" / "mondo.obo", encoding="utf-8"):
        if line.startswith("[Term]"):
            cur = None
        elif line.startswith("id: MONDO:"):
            cur = line[4:17]
        elif cur and line.startswith("is_a: MONDO:"):
            children[line[6:19]].add(cur)
    branch, stack = set(roots), list(roots)
    while stack:
        for c in children[stack.pop()]:
            if c not in branch:
                branch.add(c)
                stack.append(c)
    out = set()
    for x in np.flatnonzero(G.types == "disease"):
        ids = [f"MONDO:{int(p):07d}" for p in str(G.nodes.node_id[int(x)]).split("_") if p.isdigit()]
        if any(i in branch for i in ids):
            out.add(int(x))
    return out


TUMOUR_WORDS = NAME_WORDS + ("polyposis", "hamartoma", "neurofibromatosis", "tumor", "tumour")
FREQUENT = ("HP:0040280", "HP:0040281", "HP:0040282")  # obligate, very frequent, frequent


def hpo_neoplasm_phenotypes():
    """HPO terms under HP:0002664 «Neoplasm» (is_a, data/raw/hpo/hp.obo)."""
    import collections
    kids, cur = collections.defaultdict(set), None
    for line in open(ROOT / "data" / "raw" / "hpo" / "hp.obo", encoding="utf-8"):
        if line.startswith("id: "):
            cur = line[4:].strip()
        elif line.startswith("is_a: ") and cur:
            kids[line[6:16]].add(cur)
    out, stack = {"HP:0002664"}, ["HP:0002664"]
    while stack:
        for c in kids[stack.pop()]:
            if c not in out:
                out.add(c)
                stack.append(c)
    return out


def _frequent(value):
    """R8d: an HPO frequency that counts as a common manifestation (obligate / very frequent / frequent, or a
    fraction or percentage of at least 30 %). No frequency does not count."""
    v = str(value or "").strip()
    if v in FREQUENT:
        return True
    if v.endswith("%"):
        try:
            return float(v[:-1]) >= 30
        except ValueError:
            return False
    if "/" in v:
        a_, _, b_ = v.partition("/")
        try:
            return float(b_) > 0 and float(a_) / float(b_) >= 0.3
        except ValueError:
            return False
    return False


def tumours_common(G, nodes):
    """R8d: of `nodes`, those whose name says «tumour» or whose current HPO annotations give a neoplasm phenotype
    with a frequency of at least «frequent» / 30 %."""
    import re
    import pandas as pd
    pat = re.compile("|".join(TUMOUR_WORDS), re.I)
    by_name = {int(x) for x in nodes if pat.search(G.name(int(x)))}
    neo_ph = hpo_neoplasm_phenotypes()
    h = pd.read_parquet(ROOT / "data" / "ext" / "hpo_current.parquet")
    hp_id = {int(i): f"HP:{int(n):07d}" for i, n, t in zip(G.nodes.node_index, G.nodes.node_id, G.types)
             if t == "effect/phenotype" and str(n).isdigit()}
    rest = {int(x) for x in nodes} - by_name
    by_hpo = set()
    for d, ph, fr in zip(h.disease.astype(int), h.phenotype.astype(int), h.frequency):
        if int(d) in rest and hp_id.get(int(ph)) in neo_ph and _frequent(fr):
            by_hpo.add(int(d))
    return by_name, by_hpo


def neoplastic_and_cancer_drugs(G, variant="a"):
    from sources.hierarchy import load
    h = load()
    children = {}
    for a, b in zip(h.parent.astype(int), h.child.astype(int)):
        children.setdefault(a, []).append(b)
    roots = [int(x) for x in np.flatnonzero(G.types == "disease") if G.name(int(x)) in ROOTS]
    assert len(roots) == 3, roots
    neo, stack = set(roots), list(roots)
    while stack:
        for c in children.get(stack.pop(), []):
            if c not in neo:
                neo.add(c)
                stack.append(c)
    if variant in ("c", "d"):  # R8c: the full MONDO neoplasm branch
        neo |= mondo_neoplastic(G)
    if variant == "d":  # R8d (P101): a predisposition syndrome stays only if tumours are a common manifestation
        roots_t = [int(x) for x in np.flatnonzero(G.types == "disease") if G.name(int(x)) in ROOTS[:2]]
        sure, stack = set(roots_t), list(roots_t)
        while stack:
            for c in children.get(stack.pop(), []):
                if c not in sure:
                    sure.add(c)
                    stack.append(c)
        sure |= mondo_neoplastic(G, roots=("MONDO:0005070",))
        only_syndrome = neo - sure
        by_name, by_hpo = tumours_common(G, only_syndrome)
        neo = sure | by_name | by_hpo
        globals()["R8D_SETS"] = {"only through the syndrome branch": only_syndrome, "kept by name": by_name,
                                 "kept by HPO frequency": by_hpo}
    if variant == "b":  # R8b: neoplasms also by name
        import re
        pat = re.compile("|".join(NAME_WORDS), re.I)
        neo |= {int(x) for x in np.flatnonzero(G.types == "disease") if pat.search(G.name(int(x)))}
    atc2 = G.descriptions["atc_2"].fillna("").astype(str).str.lower()
    cancer_drugs = {int(i) for i, v in atc2.items() if "antineoplastic agents" in v or "endocrine therapy" in v}
    return neo, cancer_drugs


def task_rates(t, gn, neo, cancer_drugs):
    k, pv = 3, 1e-5  # the production rule («base»)
    p = gn.pvalues(gn.N)
    sig = (gn.K >= k) & (p < pv)  # D × M
    non = np.array([int(m) not in neo for m in gn.M])
    T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
    T_non = np.asarray(gn.IndM[:, np.flatnonzero(non)] @ sig[:, non].T.astype(np.float32)) > 0
    g = t["g"]
    out = {"hidden": [0, 0], "other shared-genes candidates": [0, 0]}
    for c, d in enumerate(t["D"]):
        if int(d) in neo:
            continue
        for j in t["top"][c]:
            if t["V"][j, c] or not T_all[j, c]:
                continue
            key = "hidden" if int(g.drugs[j]) in cancer_drugs and not T_non[j, c] else "other shared-genes candidates"
            out[key][0] += int(t["hits"][c][j])
            out[key][1] += 1
    return out


NAMED = ("Diamond-Blackfan anemia", "Li-Fraumeni syndrome", "xeroderma pigmentosum", "tuberous sclerosis",
         "neurofibromatosis type 1", "familial adenomatous polyposis")


def _d_tables(t, gn, neo_c, neo_d, cancer_drugs):
    """Per task: newly hidden candidates (pages that leave the neoplastic set) and candidates that become shown
    again (pages non-neoplastic under both, whose shared-genes diseases left the set)."""
    p = gn.pvalues(gn.N)
    sig = (gn.K >= 3) & (p < 1e-5)
    T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
    def non_table(neo):
        non = np.array([int(m) not in neo for m in gn.M])
        return np.asarray(gn.IndM[:, np.flatnonzero(non)] @ sig[:, non].T.astype(np.float32)) > 0
    T_non_c, T_non_d = non_table(neo_c), non_table(neo_d)
    g = t["g"]
    out = {"newly hidden": [0, 0], "other shared-genes candidates on those pages": [0, 0], "shown again": [0, 0]}
    for c, d in enumerate(t["D"]):
        left = int(d) in neo_c and int(d) not in neo_d
        if int(d) in neo_d:
            continue
        for j in t["top"][c]:
            if t["V"][j, c] or not T_all[j, c]:
                continue
            is_cancer = int(g.drugs[j]) in cancer_drugs
            hid_d = is_cancer and not T_non_d[j, c]
            hid_c = (not left) and is_cancer and not T_non_c[j, c]
            if left:
                key = "newly hidden" if hid_d else "other shared-genes candidates on those pages"
            elif hid_c and not hid_d:
                key = "shown again"
            else:
                continue
            out[key][0] += int(t["hits"][c][j])
            out[key][1] += 1
    return out


def main_d():
    """R8d (P101): a cancer-predisposition syndrome counts as neoplastic only if tumours are a common manifestation."""
    sys.stdout.reconfigure(encoding="utf-8")
    import json
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST, valid_similar
    G = Graph()
    neo_c, cancer_drugs = neoplastic_and_cancer_drugs(G, "c")
    neo_d, _ = neoplastic_and_cancer_drugs(G, "d")
    sets = globals().get("R8D_SETS", {})
    only, by_name_kept, by_hpo = sets["only through the syndrome branch"], sets["kept by name"], sets["kept by HPO frequency"]
    left = only - by_name_kept - by_hpo
    pages = {int(k) for fj in sorted((DEST / "d").glob("*.json")) for k in json.loads(fj.read_text("utf-8"))}
    print(f"R8c neoplastic {len(neo_c)}; R8d {len(neo_d)}; only through the syndrome branch {len(only)} "
          f"({len(only & pages)} pages); kept by name {len(by_name_kept)}, by HPO {len(by_hpo)}, leaving {len(left)}", flush=True)
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)], "areas": [(a, 1) for a in AREAS]}.items():
        tot = {k: [0, 0] for k in ("newly hidden", "other shared-genes candidates on those pages", "shown again")}
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = _d_tables(t, Genes(t["g"], t["D"]), neo_c, neo_d, cancer_drugs)
            for kk in tot:
                tot[kk] = [tot[kk][0] + r[kk][0], tot[kk][1] + r[kk][1]]
            print(f"  {name} {split} {seed}: {r}", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = _d_tables(t, Genes(t["g"], t["D"]), neo_c, neo_d, cancer_drugs)
    # website: newly hidden entries on the pages that leave the set
    names_d = {G.name(int(x)) for x in neo_d}
    cancer_names = {G.name(f) for f in cancer_drugs}
    hidden = []
    for fj in sorted((DEST / "d").glob("*.json")):
        for k, v in json.loads(fj.read_text("utf-8")).items():
            if int(k) not in left:
                continue
            for c in v.get("candidates") or []:
                if c["name"] not in cancer_names or "neighbour" in (c.get("lines") or []):
                    continue
                via = [m[0] for e in c.get("expl", []) if e.get("t") == "similar" for m in e.get("m", []) if valid_similar(m)]
                if via and all(m in names_d for m in via):
                    hidden.append((v["name"], c["name"], ", ".join(via[:3])))
    rng = np.random.default_rng(3)
    sample = [hidden[i] for i in rng.choice(len(hidden), min(20, len(hidden)), replace=False)] if hidden else []
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["newly hidden"][1] == 0 or res[n]["newly hidden"][0] / res[n]["newly hidden"][1] < 0.05
             for n in ("benchmark", "areas"))
    enough = all(res[n]["newly hidden"][1] >= 20 for n in ("benchmark", "areas"))
    name_of = lambda xs: ", ".join(sorted(G.name(int(x)) for x in xs))
    L = ["# R8d. Cancer-predisposition syndromes: neoplastic only if tumours are a common manifestation\n",
         "Generated by `py -3 -m evaluation.r8_check d`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «R8d». Everything else of R8c is unchanged.\n",
         "## Report (fixed before any result, not deciding)\n",
         f"- Neoplastic under R8c: {len(neo_c):,} nodes. Of them, {len(only):,} are neoplastic only through "
         f"«hereditary neoplastic syndrome» / MONDO:0023370 ({len(only & pages):,} with a page).",
         f"- Stay (tumours are a common manifestation): {len(by_name_kept):,} by name, {len(by_hpo):,} by HPO frequency "
         f"(≥ frequent or ≥ 30 %); **leave: {len(left):,}** ({len(left & pages):,} with a page).",
         f"- Neoplastic under R8d: {len(neo_d):,} nodes.\n",
         "| Named example | Under R8c | Under R8d | Why |", "|---|---|---|---|"]
    for nm in NAMED:
        xs = [int(x) for x in np.flatnonzero(G.types == "disease") if G.name(int(x)).lower() == nm.lower()]
        if not xs:
            xs = [int(x) for x in np.flatnonzero(G.types == "disease") if nm.lower() in G.name(int(x)).lower()][:1]
        if not xs:
            L.append(f"| {nm} | – | – | no node with that name |")
            continue
        x = xs[0]
        why = ("not a predisposition-only node" if x not in only else
               "name" if x in by_name_kept else "HPO frequency" if x in by_hpo else "no frequent neoplasm phenotype")
        L.append(f"| {G.name(x)} | {'neoplastic' if x in neo_c else 'not'} | "
                 f"{'neoplastic' if x in neo_d else '**leaves**'} | {why} |")
    L += ["", f"Nodes that leave (with a page): {name_of(left & pages)}.\n",
          f"Kept by HPO frequency: {name_of(by_hpo)}.\n",
          "## Criterion: the newly hidden candidates must hit below 5 % (benchmark and areas)\n",
          "| Test | Newly hidden | Other shared-genes candidates on those pages | Shown again elsewhere |", "|---|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['newly hidden'])} | {rate(res[n]['other shared-genes candidates on those pages'])} | "
          f"{rate(res[n]['shown again'])} |" for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok else 'NOT met'}**"
          + ("" if enough else " (fewer than 20 newly hidden candidates in a test set: as registered, the decision "
             "rests on the manual check).") + "\n",
          "## Website\n", f"Candidates newly hidden: {len(hidden):,} on {len({h[0] for h in hidden}):,} pages.\n",
          "Random sample of 20 for the manual check (seed 3):\n",
          "| Disease | Drug | Shared-genes diseases (neoplastic under R8d) |", "|---|---|---|"]
    L += [f"| {a} | {b} | {c} |" for a, b, c in sample]
    (ROOT / "docs" / "R8D_PREDISPOSITION.md").write_text("\n".join(L) + "\n", "utf-8")
    print("\n".join(L[:12]))


def syndrome_tumours(G):
    """R8e (P104): {syndrome node: set of graph diseases that are its own tumours}, from the current HPO annotations
    under HP:0002664 at any frequency, matched to diseases as F1c does (web/framing.py) and widened along the
    ontology in both directions (descendants and ancestors), which makes the rule hide less."""
    import collections
    import pandas as pd
    from sources.hierarchy import load as load_hierarchy
    from web.framing import Framing
    F = Framing(G)
    neo_ph = hpo_neoplasm_phenotypes()
    h = load_hierarchy()
    children, parents = collections.defaultdict(list), collections.defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))
        parents[int(b_)].append(int(a_))

    def walk(seed, step):
        seen, stack = set(), list(seed)
        while stack:
            x = stack.pop()
            for y in step.get(x, ()):
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen
    out = {}
    for d, phs in F._phenotypes.items():
        hits = {p_ for p_ in phs if p_ in neo_ph}
        if not hits:
            continue
        base = set()
        for p_ in hits:
            base |= {int(x) for x in F._diseases_by_hp.get(p_, ())}
        if base:
            out[int(d)] = base | walk(base, children) | walk(base, parents)
    return out


def _e_sets(G):
    """(scope, tumours, neo_c, cancer drugs): the pages R8e may act on and their own tumours."""
    neo_c, cancer_drugs = neoplastic_and_cancer_drugs(G, "c")
    neoplastic_and_cancer_drugs(G, "d")  # fills R8D_SETS: the «only through the syndrome branch» nodes
    only = globals()["R8D_SETS"]["only through the syndrome branch"]
    tum = syndrome_tumours(G)
    scope = {int(x) for x in only if tum.get(int(x))}
    return scope, tum, neo_c, cancer_drugs


def _e_rates(t, gn, scope, tum, neo_c, cancer_drugs):
    g = t["g"]
    p = gn.pvalues(gn.N)
    sig = (gn.K >= 3) & (p < 1e-5)
    T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
    from evaluation.txgnn import INDICATION
    I = g.M(INDICATION).tocsr()
    out = {k: [0, 0] for k in ("hidden", "kept on those pages", "kept because it is the syndrome's own tumour")}
    for c, d in enumerate(t["D"]):
        d = int(d)
        if d not in scope:
            continue
        own = tum.get(d, set())
        for j in t["top"][c]:
            if t["V"][j, c] or not T_all[j, c] or int(g.drugs[j]) not in cancer_drugs:
                continue
            f = int(g.drugs[j])
            ind = set(int(x) for x in I.indices[I.indptr[f]:I.indptr[f + 1]])
            via = [int(m) for k_, m in enumerate(gn.M) if sig[c, k_] and int(m) in ind]
            if not via or not all(int(m) in neo_c for m in via):
                key = "kept on those pages"
            elif any(int(m) in own for m in via):
                key = "kept because it is the syndrome's own tumour"
            else:
                key = "hidden"
            out[key][0] += int(t["hits"][c][j])
            out[key][1] += 1
    return out


NAMED_E = ("Diamond-Blackfan anemia", "Li-Fraumeni syndrome", "dyskeratosis congenita", "isolated hemihyperplasia",
           "Hoyeraal-Hreidarsson syndrome", "dysplastic nevus syndrome")


QUALIFIERS = ("susceptibility to", "susceptibility", "predisposition to", "predisposition", "classic or attenuated",
              "familial", "hereditary", "syndrome", "inherited", "type 1", "type 2", "autosomal dominant",
              "autosomal recessive", "x-linked")


def name_tumours(G, nodes, neo_c):
    """R8f source 3: the tumour written in the page's own name («nasopharyngeal carcinoma, susceptibility to»)."""
    import re
    from web.framing import Framing
    F = Framing(G)
    by_norm = {}
    for x in np.flatnonzero(G.types == "disease"):
        x = int(x)
        if x not in neo_c:
            continue
        by_norm.setdefault(str(G.name(x)).lower().strip(), set()).add(x)
        for i in F.mondo_ids(x):
            nm, syn, _ = F._mondo.get(i, ["", [], []])
            for t_ in [nm, *syn]:
                if t_:
                    by_norm.setdefault(str(t_).lower().strip(), set()).add(x)
    out = {}
    for d in nodes:
        n = str(G.name(int(d))).lower()
        for q in QUALIFIERS:
            n = n.replace(q, " ")
        n = re.sub(r"[\s,;:()\-]+", " ", n).strip()
        hit = by_norm.get(n)
        if hit:
            out[int(d)] = set(hit)
    return out


def _f_sets(G):
    """(scope, tumours, neo_c, cancer drugs, how many each source adds) for R8f."""
    import collections
    import pandas as pd
    from sources.hierarchy import load as load_hierarchy
    from web.framing import Framing
    neo_c, cancer_drugs = neoplastic_and_cancer_drugs(G, "c")
    neoplastic_and_cancer_drugs(G, "d")
    only = globals()["R8D_SETS"]["only through the syndrome branch"]
    F = Framing(G)
    neo_ph = hpo_neoplasm_phenotypes()
    hp_of = {int(i): f"HP:{int(n):07d}" for i, n, t in zip(G.nodes.node_index, G.nodes.node_id, G.types)
             if t == "effect/phenotype" and str(n).isdigit()}
    orph = pd.read_parquet(ROOT / "data" / "ext" / "orphadata_phenotypes.parquet")
    orph_ph = collections.defaultdict(set)
    for d, ph in zip(orph.disease.astype(int), orph.phenotype.astype(int)):
        h = hp_of.get(int(ph))
        if h in neo_ph:
            orph_ph[int(d)].add(h)
    h = load_hierarchy()
    children, parents = collections.defaultdict(list), collections.defaultdict(list)
    for a_, b_ in zip(h.parent.astype(int), h.child.astype(int)):
        children[int(a_)].append(int(b_))
        parents[int(b_)].append(int(a_))

    def walk(seed, step):
        seen, stack = set(), list(seed)
        while stack:
            x = stack.pop()
            for y in step.get(x, ()):
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen
    by_name = name_tumours(G, only, neo_c)
    src = {"HPO": 0, "Orphanet adds": 0, "name adds": 0}
    tum = {}
    for d in only:
        d = int(d)
        hpo = {p_ for p_ in F._phenotypes.get(d, set()) if p_ in neo_ph}
        orp = orph_ph.get(d, set())
        base = set()
        for p_ in hpo | orp:
            base |= {int(x) for x in F._diseases_by_hp.get(p_, ())}
        only_hpo = set()
        for p_ in hpo:
            only_hpo |= {int(x) for x in F._diseases_by_hp.get(p_, ())}
        nm = by_name.get(d, set())
        full = base | nm
        if not full:
            continue
        src["HPO"] += bool(only_hpo)
        src["Orphanet adds"] += bool(base - only_hpo)
        src["name adds"] += bool(nm - base)
        tum[d] = full | walk(full, children) | walk(full, parents)
    scope = set(tum)
    return scope, tum, neo_c, cancer_drugs, src


def drug_treats(G):
    """{drug node: diseases it is indicated for (PrimeKG) or has an Open Targets record at phase 2 or later}."""
    from graph import CLINICAL, INDICATION
    I = G.M(f"{INDICATION}|{CLINICAL}:approved|{CLINICAL}:phase 3|{CLINICAL}:phase 2").tocsr()
    return {int(f): {int(x) for x in I.indices[I.indptr[int(f)]:I.indptr[int(f) + 1]]} for f in G.drugs}


def main_f():
    """R8f (P105): hide a cancer drug on a predisposition syndrome only when the drug treats none of its tumours."""
    sys.stdout.reconfigure(encoding="utf-8")
    import json
    import pandas as pd
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST, valid_similar
    G = Graph()
    scope, tum, neo_c, cancer_drugs, src = _f_sets(G)
    treats = drug_treats(G)
    only = globals()["R8D_SETS"]["only through the syndrome branch"]
    pages = {int(k) for fj in sorted((DEST / "d").glob("*.json")) for k in json.loads(fj.read_text("utf-8"))}
    print(f"scope {len(scope)} of {len(only)} ({len(scope & pages)} pages); sources {src}", flush=True)

    def rates(t, gn):
        g = t["g"]
        p_ = gn.pvalues(gn.N)
        sig = (gn.K >= 3) & (p_ < 1e-5)
        T_all = np.asarray(gn.IndM @ sig.T.astype(np.float32)) > 0
        from evaluation.txgnn import INDICATION
        I = g.M(INDICATION).tocsr()
        out = {k: [0, 0] for k in ("hidden", "kept: the drug treats one of its tumours", "other cancer candidates")}
        for c, d in enumerate(t["D"]):
            d = int(d)
            if d not in scope:
                continue
            own = tum[d]
            for j in t["top"][c]:
                if t["V"][j, c] or not T_all[j, c] or int(g.drugs[j]) not in cancer_drugs:
                    continue
                f = int(g.drugs[j])
                ind = set(int(x) for x in I.indices[I.indptr[f]:I.indptr[f + 1]])
                via = [int(m) for k_, m in enumerate(gn.M) if sig[c, k_] and int(m) in ind]
                if not via or not all(int(m) in neo_c for m in via):
                    key = "other cancer candidates"
                elif treats.get(f, set()) & own:
                    key = "kept: the drug treats one of its tumours"
                else:
                    key = "hidden"
                out[key][0] += int(t["hits"][c][j])
                out[key][1] += 1
        return out
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s_) for s_ in (1, 2, 3, 4, 5)], "areas": [(a, 1) for a in AREAS]}.items():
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
    names_neo = {G.name(int(x)) for x in neo_c}
    cancer_names = {G.name(f) for f in cancer_drugs}
    by_dname = {}
    for x in np.flatnonzero(G.types == "disease"):
        by_dname.setdefault(G.name(int(x)), []).append(int(x))
    hidden, kept = [], []
    for fj in sorted((DEST / "d").glob("*.json")):
        for k, v in json.loads(fj.read_text("utf-8")).items():
            d = int(k)
            if d not in scope:
                continue
            own = tum[d]
            for c in v.get("candidates") or []:
                if c["name"] not in cancer_names or "neighbour" in (c.get("lines") or []):
                    continue
                via = [m[0] for e in c.get("expl", []) if e.get("t") == "similar" for m in e.get("m", []) if valid_similar(m)]
                if not via or not all(m in names_neo for m in via):
                    continue
                fs = [f for f in by_dname.get(c["name"], [])] or []
                fs = [int(x) for x in np.flatnonzero(G.types == "drug") if G.name(int(x)) == c["name"]]
                ok = any(treats.get(f, set()) & own for f in fs)
                (kept if ok else hidden).append((v["name"], c["name"], ", ".join(via[:3])))
    rng = np.random.default_rng(6)
    sample = [hidden[i] for i in rng.choice(len(hidden), min(20, len(hidden)), replace=False)] if hidden else []
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok_hit = all(res[n]["hidden"][1] == 0 or res[n]["hidden"][0] / res[n]["hidden"][1] < 0.05 for n in ("benchmark", "areas"))
    L = ["# R8f. Cancer drugs that treat none of the syndrome's tumours\n",
         "Generated by `py -3 -m evaluation.r8_check f`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 12-12-2026 (home PC, night), before any run: R8f».\n",
         "## Report (fixed before any result, not deciding)\n",
         f"- In scope: {len(scope):,} of the {len(only):,} only-syndrome nodes ({len(scope & pages):,} with a page); "
         f"syndromes gaining a tumour from each source: {src}.",
         f"- Website: {len(hidden):,} candidates hidden on {len({h[0] for h in hidden}):,} pages; "
         f"{len(kept):,} kept because the drug treats one of the syndrome's tumours.\n",
         "| Syndrome | Hidden | Kept (the drug treats one of its tumours) |", "|---|---|---|"]
    for nm in ("Diamond-Blackfan anemia", "Li-Fraumeni syndrome", "dyskeratosis congenita", "Peutz-Jeghers syndrome",
               "neuroblastoma, susceptibility", "pancreatic cancer, susceptibility to", "isolated hemihyperplasia"):
        hid = sorted({h[1] for h in hidden if h[0] == nm})
        kep = sorted({h[1] for h in kept if h[0] == nm})
        L.append(f"| {nm} | {', '.join(hid)[:80] or '–'} | {', '.join(kep)[:80] or '–'} |")
    L += ["", "## Criterion: the hidden candidates must hit below 5 % (benchmark and areas)\n",
          "| Test | Hidden | Kept: the drug treats one of its tumours | Other cancer candidates |", "|---|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['hidden'])} | {rate(res[n]['kept: the drug treats one of its tumours'])} | "
          f"{rate(res[n]['other cancer candidates'])} |" for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok_hit else 'NOT met'}** (the decision rests on the manual check when "
          "fewer than 20 hidden candidates fall in a test set).\n",
          "## Manual check: 20 random hidden entries (seed 6, at most 2 wrong)\n",
          "| Disease | Drug | Through | Right? |", "|---|---|---|---|"]
    L += [f"| {a} | {b} | {c} | (to fill) |" for a, b, c in sample]
    (ROOT / "docs" / "R8F_SYNDROME_TUMOURS.md").write_text("\n".join(L) + "\n", "utf-8")
    pd.DataFrame(hidden, columns=["disease", "drug", "via"]).to_parquet(ROOT / "data" / "eval" / "r8f_hidden.parquet", index=False)
    print("\n".join(L[:10]))


def main_e():
    """R8e (P104): on a cancer-predisposition syndrome, hide a cancer drug only when none of the tumours that bring
    it is a tumour of that syndrome. A syndrome with no HPO neoplasm annotation is left alone."""
    sys.stdout.reconfigure(encoding="utf-8")
    import json
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    from web.build import DEST, valid_similar
    G = Graph()
    scope, tum, neo_c, cancer_drugs = _e_sets(G)
    only = globals()["R8D_SETS"]["only through the syndrome branch"]
    pages = {int(k) for fj in sorted((DEST / "d").glob("*.json")) for k in json.loads(fj.read_text("utf-8"))}
    print(f"only-syndrome {len(only)} ({len(only & pages)} pages); in scope {len(scope)} ({len(scope & pages)} pages); "
          f"left alone for want of an HPO neoplasm {len(only - scope)}", flush=True)
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)], "areas": [(a, 1) for a in AREAS]}.items():
        tot = None
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = _e_rates(t, Genes(t["g"], t["D"]), scope, tum, neo_c, cancer_drugs)
            tot = tot or {k: [0, 0] for k in r}
            for k in tot:
                tot[k] = [tot[k][0] + r[k][0], tot[k][1] + r[k][1]]
            print(f"  {name} {split} {seed}: {r}", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = _e_rates(t, Genes(t["g"], t["D"]), scope, tum, neo_c, cancer_drugs)
    # website
    names_neo = {G.name(int(x)) for x in neo_c}
    cancer_names = {G.name(f) for f in cancer_drugs}
    dis_by_name = {}
    for x in np.flatnonzero(G.types == "disease"):
        dis_by_name.setdefault(G.name(int(x)), []).append(int(x))
    hidden, kept_own = [], []
    for fj in sorted((DEST / "d").glob("*.json")):
        for k, v in json.loads(fj.read_text("utf-8")).items():
            d = int(k)
            if d not in scope:
                continue
            own = tum.get(d, set())
            for c in v.get("candidates") or []:
                if c["name"] not in cancer_names or "neighbour" in (c.get("lines") or []):
                    continue
                via = [m[0] for e in c.get("expl", []) if e.get("t") == "similar" for m in e.get("m", []) if valid_similar(m)]
                if not via or not all(m in names_neo for m in via):
                    continue
                own_hit = [n for n in via if any(x in own for x in dis_by_name.get(n, []))]
                (kept_own if own_hit else hidden).append((v["name"], c["name"], ", ".join(via[:3]), ", ".join(own_hit[:2])))
    rng = np.random.default_rng(5)
    sample = [hidden[i] for i in rng.choice(len(hidden), min(20, len(hidden)), replace=False)] if hidden else []
    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["hidden"][1] == 0 or res[n]["hidden"][0] / res[n]["hidden"][1] < 0.05 for n in ("benchmark", "areas"))
    enough = all(res[n]["hidden"][1] >= 20 for n in ("benchmark", "areas"))
    L = ["# R8e. Cancer drugs that do not match the syndrome's own tumours\n",
         "Generated by `py -3 -m evaluation.r8_check e`. Protocol and criteria fixed before running: "
         "`docs/IMPROVEMENT_PLAN.md`, «Registered 12-12-2026 (home PC, night), before any run: R8e».\n",
         "## Report (fixed before any result, not deciding)\n",
         f"- Neoplastic only through the syndrome branch: {len(only):,} nodes ({len(only & pages):,} with a page).",
         f"- In scope (at least one HPO neoplasm phenotype): {len(scope):,} ({len(scope & pages):,} with a page); "
         f"left alone for want of one: {len(only - scope):,}.",
         f"- Website: {len(hidden):,} candidates hidden on {len({h[0] for h in hidden}):,} pages; "
         f"{len(kept_own):,} kept because the tumour that brings them is the syndrome's own.\n",
         "| Syndrome | Its tumours (HPO) | Hidden | Kept as its own tumour |", "|---|---|---|---|"]
    for nm in NAMED_E:
        xs = [x for x in dis_by_name.get(nm, []) if int(x) in only]
        if not xs:
            xs = [int(x) for x in np.flatnonzero(G.types == "disease") if G.name(int(x)).lower() == nm.lower()]
        x = xs[0] if xs else None
        if x is None:
            L.append(f"| {nm} | – | – | – |")
            continue
        from web.framing import Framing
        hid = [h for h in hidden if h[0] == G.name(x)]
        kep = [h for h in kept_own if h[0] == G.name(x)]
        in_scope = int(x) in scope
        L.append(f"| {G.name(x)} | {'yes' if in_scope else '**none: left alone**'} | "
                 f"{', '.join(sorted({h[1] for h in hid}))[:90] or '–'} | {', '.join(sorted({h[1] for h in kep}))[:90] or '–'} |")
    L += ["", "## Criterion: the hidden candidates must hit below 5 % (benchmark and areas)\n",
          "| Test | Hidden | Other cancer-drug candidates on those pages | Kept as the syndrome's own tumour |", "|---|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['hidden'])} | {rate(res[n]['kept on those pages'])} | "
          f"{rate(res[n]['kept because it is the syndrome\'s own tumour'])} |" for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion: {'met' if ok else 'NOT met'}**"
          + ("" if enough else " (fewer than 20 hidden candidates in a test set: as registered, the decision rests on "
             "the manual check).") + "\n",
          "## Manual check: 20 random hidden entries (seed 5, at most 2 wrong)\n",
          "| Disease | Drug | Through | Right? |", "|---|---|---|---|"]
    L += [f"| {a} | {b} | {c} | (to fill) |" for a, b, c, _ in sample]
    (ROOT / "docs" / "R8E_SYNDROME_TUMOURS.md").write_text("\n".join(L) + "\n", "utf-8")
    import pandas as pd
    pd.DataFrame(hidden, columns=["disease", "drug", "via", "own"]).to_parquet(ROOT / "data" / "eval" / "r8e_hidden.parquet", index=False)
    print("\n".join(L[:12]))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    from graph import Graph
    from evaluation.evidence_ci import Genes, bench_task, external_task
    from evaluation.txgnn import AREAS, load_kg, node_types
    G = Graph()
    variant = next((v for v in ("b", "c", "d") if v in sys.argv[1:]), "a")
    neo, cancer_drugs = neoplastic_and_cancer_drugs(G, variant)
    print(f"neoplastic diseases: {len(neo)}; L01/L02 drugs: {len(cancer_drugs)}", flush=True)
    kg = load_kg()
    types = node_types(kg)
    res = {}
    for name, tasks in {"benchmark": [("complex_disease", s) for s in (1, 2, 3, 4, 5)],
                        "areas": [(a, 1) for a in AREAS]}.items():
        tot = {"hidden": [0, 0], "other shared-genes candidates": [0, 0]}
        for split, seed in tasks:
            t = bench_task(kg, types, split, seed)
            r = task_rates(t, Genes(t["g"], t["D"]), neo, cancer_drugs)
            for kk in tot:
                tot[kk] = [tot[kk][0] + r[kk][0], tot[kk][1] + r[kk][1]]
            print(f"  {name} {split} {seed}: {r}", flush=True)
        res[name] = tot
    t = external_task(kg, types)
    res["external"] = task_rates(t, Genes(t["g"], t["D"]), neo, cancer_drugs)
    print(res, flush=True)

    # website: candidates of non-neoplastic pages whose every shared-genes disease is neoplastic
    names_neo = {G.name(int(x)) for x in neo}
    by_name = {}
    for x in np.flatnonzero(G.types == "drug"):
        by_name.setdefault(G.name(int(x)), []).append(int(x))
    hidden, pages = [], set()
    for fj in sorted((ROOT / "web" / "public" / "data" / "d").glob("*.json")):
        for k, v in json.loads(fj.read_text("utf-8")).items():
            if int(k) in neo:
                continue
            for c in v.get("candidates") or []:
                if not any(f in cancer_drugs for f in by_name.get(c["name"], [])):
                    continue
                via = [m[0] for e in c.get("expl", []) if e.get("t") == "similar" for m in e.get("m", [])]
                if via and all(m in names_neo for m in via):
                    hidden.append((v["name"], c["name"], ", ".join(via[:3])))
                    pages.add(k)
    rng = np.random.default_rng({"a": 0, "b": 1, "c": 2, "d": 3}[variant])  # a new sample per variant
    sample = [hidden[i] for i in rng.choice(len(hidden), min(20, len(hidden)), replace=False)]

    rate = lambda x: f"{100 * x[0] / x[1]:.1f} % ({x[0]} of {x[1]})" if x[1] else "– (0)"
    ok = all(res[n]["hidden"][1] == 0 or res[n]["hidden"][0] / res[n]["hidden"][1] < 0.05 for n in ("benchmark", "areas"))
    L = ["# R8. Cancer drugs carried to non-neoplastic diseases only by cancer genes\n",
         "Generated by `py -3 -m evaluation.r8_check`. Protocol: `docs/IMPROVEMENT_PLAN.md`, «Registered 08-11-2026: R8». "
         f"Neoplastic diseases (the three MONDO roots and their descendants): {len(neo):,}; ATC L01/L02 drugs: "
         f"{len(cancer_drugs):,}.\n",
         "## Hit rate among shared-genes candidates of non-neoplastic diseases, top 25\n",
         "| Test | Hidden by R8 | Other shared-genes candidates |", "|---|---|---|"]
    L += [f"| {n} | {rate(res[n]['hidden'])} | {rate(res[n]['other shared-genes candidates'])} |"
          for n in ("benchmark", "areas", "external")]
    L += ["", f"**Hit-rate criterion (hidden < 5 % on benchmark and areas): {'met' if ok else 'NOT met'}.**\n",
          "## Website\n", f"Candidates hidden: {len(hidden):,} on {len(pages):,} pages (from the shared-genes diseases listed "
          "on each candidate).\n", "Random sample of 20 for the manual check:\n",
          "| Disease | Drug | Shared-genes diseases (neoplastic) |", "|---|---|---|"]
    L += [f"| {a} | {b} | {c} |" for a, b, c in sample]
    text = "\n".join(L) + "\n"
    (ROOT / "docs" / ({"a": "R8_CANCER_DRUGS.md", "b": "R8B_CANCER_DRUGS.md", "c": "R8C_CANCER_DRUGS.md",
                      "d": "R8D_PREDISPOSITION.md"}[variant])).write_text(text, "utf-8")
    print(text)


if __name__ == "__main__":
    main_f() if "f" in sys.argv[1:] else (main_e() if "e" in sys.argv[1:] else (main_d() if "d" in sys.argv[1:] else main()))
