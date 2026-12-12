"""N3, reported not deciding: the dated 2015 temporal test (T2) with the five Bioteque columns, against production.
Same cutoff graph, training and positives as `evaluation/temporal.py run 2015 … dated`; only the features differ.
Caveat: the embeddings were built in 2022 (targets and LINCS profiles known then), so this test is not leakage-free
for them.

    py -3 -m evaluation.n3_temporal          # -> data/eval/temporal_C2015_n3_bioteque_dated.npz, docs/N3_BIOTEQUE.md (section)
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
NAME = "n3_bioteque"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    import evaluation.txgnn as tx
    import evaluation.temporal as tm
    from evaluation import n3_bioteque as n3
    f = ROOT / "data" / "eval" / f"temporal_C2015_{NAME}_dated.npz"
    if not f.exists():
        tx.FEATURE_SETS[NAME] = list(tx.FEATURE_SETS[tx.PRODUCTION])  # same paths; the patch adds B1–B5
        tx.score_paths = n3.patched
        tm.run(2015, NAME, dated=True)
    base = dict(np.load(ROOT / "data" / "eval" / f"temporal_C2015_{tx.PRODUCTION}_dated.npz", allow_pickle=True))
    new = dict(np.load(f, allow_pickle=True))
    assert np.array_equal(base["D"], new["D"]) and np.array_equal(base["cand"], new["cand"])
    rng = np.random.default_rng(0)
    L = ["\n## Dated 2015 temporal test (T2; reported, not deciding)\n",
         "Same cutoff graph and positives as T2; the embeddings date from 2022, so this test is not leakage-free for them.\n",
         "| Positives | Production | With B1–B5 | Paired difference |", "|---|---|---|---|"]
    for key in ("primary", "non-obvious", "new drugs (first approved at C or later)"):
        pos = list(base[f"pos|{key}"])
        a = tm.recall_per_disease(new["S_rank"], new["cand"], pos)
        b = tm.recall_per_disease(base["S_rank"], base["cand"], pos)
        ma, mb, md = tm.boot_mean(a, rng), tm.boot_mean(b, rng), tm.boot_mean(a - b, rng)
        L.append(f"| {key} | {mb[0]:.4f} | {ma[0]:.4f} | {md[0]:+.4f} ({md[1]:+.4f} to {md[2]:+.4f}; {md[3]} diseases) |")
    text = "\n".join(L) + "\n"
    (ROOT / "data" / "eval" / "n3_bioteque" / "temporal.md").write_text(text, "utf-8")
    print(text)


if __name__ == "__main__":
    main()
