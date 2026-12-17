# Project status and how to continue (updated 17-12-2026)

Hand-over document between sessions and computers. Read this first, then `README.md` and
`docs/DECISIONS.md` (decision log with the validation status of every rule).

## Goal

Build the best open predictor of which existing drugs may work for each disease, with an honest
evaluation against the alternatives (TxGNN; Every Cure's MATRIX). Hypothesis generator, not a
clinical tool. Non-commercial use of some sources (data under CC BY-NC-SA 4.0; code MIT).

## Where everything is

| What | Where |
|---|---|
| Public code and docs | https://github.com/orevid-org/orevid (this repository) |
| Website | https://orevid.org (GitHub Pages, branch `gh-pages`; deploy: `DOMAIN=orevid.org REMOTE=https://github.com/orevid-org/orevid.git bash web/deploy.sh`) |
| Code archive | Zenodo concept DOI 10.5281/zenodo.23323226 (GitHub release integration); v1.2.0 = 10.5281/zenodo.23545853; v1.3.0 = 10.5281/zenodo.23800955 (matches preprint v3) |
| Prospective snapshot (12-10-2026) | Zenodo DOI 10.5281/zenodo.23326593; plan in `docs/PROSPECTIVE_PLAN.md` |
| Preprint | Preprints.org, DOI 10.20944/preprints202610.1918.v3 (https://www.preprints.org/manuscript/202610.1918/v3; v1, v2: `….v1`, `….v2`). Source and exports in `docs/preprint/` (Word, Markdown, figures); the editable source is a Claude Docs document in the maintainer's account |
| Contact | contact@orevid.org (forwarded by the registrar) |
| Data (`data/`, ~5 GB) | Not in git. Rebuild with `build_all.sh` (see README); several hours |
| Benchmark prediction files | GitHub release assets (`orevid-bench-predictions-v1.3.zip`, release v1.3.0; `…-v1.2.zip` in release v1.2.0) |
| Benchmark on Hugging Face | https://huggingface.co/datasets/orevid/orevid-bench (organization `orevid`, admin account `quimqu`; tasks, predictions of the six models, `bench.py`, dataset card; viewer: one config per model, one split per task) |
| Tool registry | bio.tools entry https://bio.tools/orevid (account `joaquim0`, e-mail contact@orevid.org; editable only by that account) |
| Bluesky | @joaquim.orevid.org (personal account, e-mail contact@orevid.org; handle = DNS TXT `_atproto.joaquim` at Namecheap, never delete) |

On the home PC the working copy is `C:\dev\farmagraf` (local history) and `sync_public.sh` copies it
to `C:\dev\orevid` (public clone). **On any other computer, work directly in a clone of
orevid-org/orevid**; when back on the home PC, pull there and copy the changes back to
`C:\dev\farmagraf` (or switch to working only in the public clone).

TxGNN runs only on the home PC (WSL: `~/txgnn-env`, `~/TxGNN`, `~/txgnn_data`; RTX 3060, ~95 min
per split). Its predictions are in `data/eval/txgnn_predictions/` and in the benchmark release.

## Current state (18-10-2026)

- Graph: 157,822 nodes, 9,457,076 relations (PrimeKG + Open Targets 26.06 + STRING 12.5;
  PubTator3 only as displayed context).
- Production model: LightGBM LambdaRank on 22 metapaths + popularity + drug degrees, masked
  training (`predictor.py`; evaluation in `evaluation/txgnn.py`, feature set `extra_no_ctd`, 5 rounds). Unchanged
  since 12-10: every alternative tested since (P33, P43, P45–P47) failed its pre-registered rule.
- Website shows only candidates with an evidence line (direct extension; ≥ 3 shared genes with
  hypergeometric p < 1e-5 over the genes with a disease, P40) among the top 25; hit rates in `docs/EVIDENCE.md`.
  Each candidate also shows generic / biosimilar status and how much it was studied (P44). Logo, favicon and a
  GoatCounter visit counter (no cookies; dashboard https://orevid.goatcounter.com, account contact@orevid.org).
- OREVID-bench: `benchmark/` (leaderboard with popularity, TxGNN, RotatE and OREVID; fair comparison with TxGNN in
  `benchmark/FAIR_COMPARISON.md`; disease-level intervals in `benchmark/CLUSTER_CI.md`).
- Key numbers (Recall@100): zero-shot 0.811 vs TxGNN 0.412 (RotatE 0.289); areas 0.617 vs 0.237; external exam
  0.359 vs 0.121 (RotatE 0.156); temporal test at 2015 with dated drugs 0.283 vs popularity 0.181 (T2, P83; the first design gave 0.322 vs 0.174) (`docs/TEMPORAL.md`). Hit rate on
  unseen approvals: direct extensions 12.6 %, shared genes 4.3 %.
- Preprint: v1 online on Preprints.org since 20-10 (preprints-238326, DOI 10.20944/preprints202610.1918.v1), v2
  online since 22-10 (preprints-239415, DOI 10.20944/preprints202610.1918.v2), **v3 online since 25-10** (DOI
  10.20944/preprints202610.1918.v3, the current model `extra_qtl_orpha`); README, `CITATION.cff` and website point
  to v3 (27-10).

## Done on 12-10-2026

1. **Fairer comparison with TxGNN** (P32): training-labels-only OREVID and exclusion of diseases
   where TxGNN outputs constant scores; conclusion unchanged.
2. **About page**, feedback links (GitHub issue templates + e-mail), Spanish added, English default.
3. **Prospective snapshot**: `evaluation/snapshot.py` froze the top 100 per disease with its
   website section; `docs/PROSPECTIVE_PLAN.md` (pre-registered analysis, SHA-256 of the files);
   archived on Zenodo (10.5281/zenodo.23326593). First outcome check: October 2027 (12 months).
4. **Preprint** (bioRxiv, English): written, two rounds of review by an AI agent (Fable) with all
   points applied; statistics (SD, paired differences, Wilson CIs), per-area table, ablations,
   related work, examples, AI-use statement. Draft exported to `docs/preprint/`.
5. **XGBoost, CatBoost and ensembles vs LightGBM** (`evaluation/xgboost_compare.py`,
   `docs/XGBOOST.md`, P33): protocol fixed before running, production reproduced exactly. None
   beats the production LightGBM LambdaRank (Recall@100 zero-shot 3–5 / areas / external: production
   0.825 / 0.617 / 0.359; XGBoost 0.810 / 0.612 / 0.348; CatBoost 0.812 / 0.560 / 0.336). The
   LightGBM + logistic-regression ensemble is better on the external exam (0.374; non-obvious 0.196
   vs 0.178) but worse elsewhere: production kept. Training rows are cached in `data/eval/xgb/`
   (~8 GB, delete when no longer needed).
6. Bug fixed: a train-only run of `evaluation/txgnn.py` overwrote the standard results CSV.
7. **Open Targets replied** to #4579 (David Ochoa): lincomycin–MS comes from ChEMBL's manual
   curation; the acronyms are the OnToma bug of #4573. He asked for a script or dataset to find more
   cases: `sources/ot_suspect_approvals.py` and `resources/opentargets/ot_suspect_approvals_26.06.csv`
   (14 acronym pairs, 13 wrong; 729 multi-molecule pairs, 355 high priority). Analysis, proposal and a
   reply posted by the maintainer on 13-10 (the analysis note is kept locally, not in the public repository).

## Done on 13-10-2026 (from the work PC, clone at `C:\dev-quimqu\orevid`)

1. **Reply to an external (AI) review of the preprint** (P34): `benchmark/cluster_ci.py` → `benchmark/CLUSTER_CI.md`,
   disease-level bootstrap intervals, paired differences, Wilcoxon + Holm, tie-breaking sensitivity. Needs only the
   release prediction files. The Claude Docs preprint was updated (Statistical analysis, Results, Discussion,
   Limitations, abstract, new Supplementary Table S4) and re-exported to `docs/preprint/`. Point-by-point
   answer and what is left: `docs/REVIEW_RESPONSE.md`.

## Done on 13–14 October 2026 (home PC): the eight review tasks T1–T8

Results and decisions in `docs/REVIEW_RESPONSE.md` (section «Results of the pending tasks») and DECISIONS P36–P39.

1. **T1** — no material dependence on Open Targets: without any Open Targets feature, external Recall@100 0.348
   (production 0.359; PrimeKG only 0.351), zero-shot 0.802, areas 0.628.
2. **T2** — external exam over five training seeds, OREVID and TxGNN: `docs/EXTERNAL_SEEDS.md`.
3. **T3, T5** — hit rates with disease-level intervals; the website's exact rules give the same figures
   (`evaluation/evidence_ci.py` → `docs/EVIDENCE_CI.md`). The model's ranking does most of the work (top 25 without
   rules 4.2 %; rules without the model 1.0 % after P40).
4. **T4, T8** — threshold grid: no sharp optimum; **permutation null failed**: random gene sets of the same size
   pick candidates that are right as often, also within gene-set-size bins and with specific genes (exploratory:
   `py -3 -m evaluation.evidence_ci null`). The shared genes are no longer presented as evidence of a shared
   mechanism (website wording and preprint changed; candidates unchanged, P38). Broad diseases keep the section.
5. **T6** — ontology navigation (`sources/hierarchy.py`), broad-term notice, near-synonym marker.
6. **T7** — biomarker rule (`resources/biomarker_subtypes.csv`), validated by hand (`docs/BIOMARKERS.md`):
   tamoxifen and other endocrine drugs no longer appear for triple-negative or ER-negative breast cancer.
7. Website pages updated with `py -3 -m web.build --patch` (navigation fields added, 10 biomarker pages rebuilt;
   checked to equal a full rebuild on 40 random pages) and deployed. Preprint updated in the Claude Doc and
   re-exported to `docs/preprint/`. Open Targets #4579: reply posted by the maintainer on 13-10.

## Done on 14-10-2026, night (home PC)

- **P40**: the shared-genes hypergeometric test now uses the genes with a disease as population (19,735 in the evaluation, 19,766 on the website; it counted diseases too)
  with the threshold re-matched to p < 1e-5 (protocol and results: `docs/HYPERGEOMETRIC_N.md`). All evidence
  figures recomputed (`docs/EVIDENCE.md`, `docs/EVIDENCE_CI.md`); the website rebuilt in full and deployed (Method
  page and help texts in three languages); preprint, README and decision log updated. P38 still holds.

## Done on 14-10-2026 (work PC)

- Preprint read end to end by the author: correct. Author name is **Joaquim Quadrada Jané** everywhere
  (preprint, `CITATION.cff`, website legal notice and About page in three languages), with ORCID
  [0009-0000-9624-332X](https://orcid.org/0009-0000-9624-332X) on the preprint and in `CITATION.cff`.
  The website change (legal notice, About page) was published by committing only those files on top of `gh-pages`
  (`main`'s `web/public` matches the deployed site again; the next `web/deploy.sh` replaces that commit as usual).
- Account tasks done: ORCID created; Gmail «send as» for contact@orevid.org and the GitHub Pages TXT record verified.
- **GitHub release v1.1.0** (https://github.com/orevid-org/orevid/releases/tag/v1.1.0): the tag points to `7965ccf`,
  the commit that produced the prospective snapshot (as `docs/PROSPECTIVE_PLAN.md` requires), not to the current code.
  Zenodo version DOI **10.5281/zenodo.23362377** (concept 10.5281/zenodo.23323226). Asset
  `orevid-bench-predictions-v1.1.zip` = the v1.0 predictions of the four leaderboard models (the ranking model did
  not change) + the `results.json` of all five; the prediction files of the train-only variant are only on the home
  PC (add them in the next release). Zenodo took the author name from `CITATION.cff` at that commit; the creators
  were then corrected by hand to «Quadrada Jané, Joaquim» with ORCID in the three records (23323227 v1.0.0,
  23362377 v1.1.0, 23326593 snapshot; checked through the Zenodo API). From the work PC, zenodo.org fails in Chrome
  because the ESET SSL filter issues a `*.zenodo.org` certificate that does not cover the bare domain: do not bypass
  the warning (use another network or device).
- Biomarker table extended (8 rows, `resources/biomarker_subtypes.csv`); the graph has no molecular subtypes of lung,
  melanoma or colorectal cancer (EGFR, ALK, BRAF, KRAS…). New exclusion: acute myeloid leukaemia with mutated NPM1
  (99930) has no BCR::ABL1 (separate entity in WHO 2022 / ICC 2022) — its page proposed imatinib, ponatinib,
  nilotinib, dasatinib and radotinib through genes shared with CML. New annotations (marker present): Philadelphia-
  positive myelogenous leukaemia, PDGFRA- and JAK2-rearranged myeloid/lymphoid neoplasms, primary cutaneous CD30+
  T-cell lymphoproliferative disease, RELA fusion-positive ependymoma, NPM1. Not yet applied to the website.
- **bioRxiv rejected the preprint on 14-10-2026** (BIORXIV/2026/759044): «bioRxiv requires authors to have an
  organizational affiliation» that provides oversight of research; «Independent researcher» does not qualify (medRxiv
  has the same owner and rules). The submitted file is kept as `docs/preprint/OREVID_preprint_biorxiv_v1.pdf`.
  bioRxiv account notes, in case of a future submission with an affiliation: primary e-mail contact@orevid.org,
  ORCID linked; its fields reject accents, en dashes and ±; if «Approve Manuscript» stays inactive after changing the
  account e-mail, delete the author and add it again with «I AM THIS AUTHOR».
- **Going to Preprints.org (MDPI) instead**: no affiliation required (screening checks «genuine scholars», English,
  ethics, conflicts, AI disclosure; ~24 h; always CC BY 4.0; Word or LaTeX, not PDF). The Claude Doc was adapted:
  keywords on the first page, AI use also in Methods (end of «Statistical analysis and software»), «Conflicts of
  Interest» as its own paragraph just before the references. Word file and form values prepared (not in git).
  Preprints.org advises against posting the same paper on several servers: do not post it on bioRxiv later.
- **Submitted to Preprints.org on 14-10-2026: manuscript ID preprints-238326** (MDPI account; subject Medicine and
  Pharmacology › Pharmacology and Toxicology; no MDPI Topic and no «friendly journal» chosen; author marked as
  independent researcher, Spain, ORCID; Word + PDF + graphical abstract (Figure 1); related websites: GitHub, both
  Zenodo concept DOIs, orevid.org). The files Preprints.org generated were checked: identical to the ones uploaded.

## Done on 14-10-2026, evening (home PC)

- **Biomarker table applied (P41)**: `evaluation.biomarker_check` passes (0 approved conflicts, 14 candidates
  removed; the five BCR-ABL1 inhibitors leave the AML-with-mutated-NPM1 page). Gram-stain rule tried with a new
  `drugs:` rule type and **rejected** (criterion b: 14 approved conflicts through the ontology); antifungal analysis
  done (amphotericin B comes from a PrimeKG error; a class rule would remove TMP-SMX for pneumocystosis). Both in the
  hand-written section of `docs/BIOMARKERS.md`, which the script now keeps.
- **I1 temporal validation (P42)**: `evaluation/temporal.py` → `docs/TEMPORAL.md`. The pre-registered rule is met:
  at 2015 OREVID 0.322 vs popularity 0.174 Recall@100, paired +0.148 (0.123–0.173); non-obvious +0.043. Method page
  and preprint now claim it, with the undated-edge leakage (80 % of PrimeKG indications) as the limit.
- **I2 calibration (P43)**: `evaluation/calibration.py` → `docs/CALIBRATION.md`. Not adopted (Brier gain 2.5 % < 5 %).
- **I3 practical information (P44)**: `sources/practical.py` (Orange Book, Purple Book, EMA; `download`, `build`) →
  `data/ext/practical.parquet`; columns «Generic» and «Studied», filters and CSV fields on the website;
  `docs/PRACTICAL.md` (match rates, manual check of 50 drugs, two matching errors fixed before release).
  Website rebuilt in full and deployed (15-10, early morning).
- **I4 expression-signature reversal (P45)**: `evaluation/lincs_reversal.py` → `docs/LINCS.md` (Enrichr libraries
  `LINCS_L1000_Chem_Pert_Consensus_Sigs`, `Disease_Perturbations_from_GEO_up/down` in `data/raw/lincs/`). 2,410 drugs,
  239 diseases; at chance for drugs with no prior use (temporal 2015: 0.055 vs random 0.055; OREVID 0.210).
  Negative result; the LambdaRank-feature test (b) was not run, by the rule written before running.
- **I6 shared-biology line (P46)**: `evaluation/biology_lines.py` → `docs/BIOLOGY_LINES.md`. Pathway overlap chosen
  on the benchmark (29.8 % vs 23.0 %, half the candidates) but 5.0 % on the external exam, not above the null's
  99th percentile (5.32 %): not adopted. Pathways are the best lead for a future, separately pre-registered test.
- **I5 embedding baselines (P47)**: `evaluation/kge_bench.py` (+ `.sh`, WSL env `~/pykeen-env`) → `docs/KGE.md`,
  `benchmark/predictions/kge_rotate/`. Grid on zero_shot_1, then RotatE only on every task (16–17 October; TransE and
  ComplEx dropped as dominated, documented). RotatE is below popularity on zero-shot (0.289 vs 0.358), level with
  TxGNN on the areas and above TxGNN on the external exam (0.156 vs 0.121; non-obvious 0.127 vs 0.085). The
  OREVID + RotatE ensemble fails the P33 rule (`evaluation/kge_ensemble.py`). Leaderboard and `CLUSTER_CI.md`
  include RotatE (intervals only; the Holm family is unchanged). The prediction files go in the next release.

## Done on 16–18 October 2026 (home PC)

- **I5 finished (P47)**: RotatE run on seeds 2–5 and the nine areas (two WSL processes; RotatE at dimension 256
  saturates the GPU, so parallel runs gain nothing: ~45 min per run). Leaderboard, `CLUSTER_CI.md`, README, Method
  page (three languages) and preprint updated; the OREVID + RotatE ensemble was tested and not adopted.
- **Website**: OREVID logo in the header (letters as web text and the E as three bars the height of the capitals,
  so it aligns with any font and works in dark mode; the original SVG had the bars too high, a corrected copy is in
  `web/public/img/orevid_logo.svg`), «Open REpurposing EVIDence» next to it (hidden on narrow screens), favicon,
  and the GoatCounter counter: every `#/` route counts as a page, sent once the page has its title; privacy section
  of the legal notice updated in three languages.
- **Preprint v2 text ready, not yet posted** (changes against the submitted v1, commit `6d36551`): temporal
  validation (Methods paragraph, Results subsection, one sentence in the abstract, Limitations and Discussion);
  RotatE row in Table 1, a Results sentence and the Discussion paragraph that said no embedding baseline was run;
  the LINCS and shared-biology negative results in Limitations; practical information in «Website». No earlier
  number or figure changes.
- **Open Targets #4573**: David Ochoa answered (18-10) that they will keep multiple sclerosis as a disease and the
  severity scores as measurements, fix due in 26.12; see «Data pitfalls» for what to check before upgrading.

## Done on 20-10-2026 (work PC)

- **Preprint v1 online** on Preprints.org: DOI **10.20944/preprints202610.1918.v1**, registered with Crossref.
  The DOI is now in the README (badge and «Citing»), `CITATION.cff` (`preferred-citation`, so GitHub's «Cite this
  repository» gives the preprint) and the website: About page (how to cite) and a line at the top of the Method page,
  in three languages. The website change was published by committing only the three `i18n/*.json` on top of
  `gh-pages` (as on 14-10; `main`'s `web/public` matches the deployed site).
- At the next GitHub release, check that Zenodo still takes the software's title and type from the top-level fields of
  `CITATION.cff` and not from `preferred-citation`; if it does not, fix the record by hand. (Checked for v1.2.0 on
  21-10: correct.)

## Done on 20-10-2026, afternoon (work PC)

- **Google Search Console**: domain property orevid.org verified with a TXT record at Namecheap (Advanced DNS, host
  `@`, next to the SPF record of the e-mail forwarding: never delete either). Indexing of the home page requested.
  Decision: be findable for researchers (home, About, Method), but **do not make the disease pages indexable**: today
  they live under `#/` routes, which search engines treat as one page; if static per-disease pages are ever built,
  mark them `noindex`. The risk is a patient landing on a page and self-medicating, not only a legal one.
- **First-visit notice** (`index.html` `#notice`, `app.js` `showNotice`, strings `notice_*` in the three locales): a
  modal on the first visit, whatever page it starts on, saying the candidates are hypotheses for researchers and must
  not be used to start, stop or change a treatment. Only «I understand» dismisses it (remembered in localStorage,
  key `notice_ok_v1`; bump the key to show it again after a wording change); Escape does not; the legal-notice link
  closes it for that visit. Deployed by committing the changed files on top of `gh-pages`.

## Done on 21-10-2026 (work PC)

- **Figure 3 fixed**: the x axis starts at -0.02 (`evaluation/figures.py`), so the popularity point of «Diabetes»
  (0.0) is no longer cut in half; `docs/preprint/figures/figure3.png|.pdf` regenerated with the Spyder venv's Python
  (the other three figures are unchanged). The v2 submitted to Preprints.org still has the old figure 3: replace the
  image in the Claude Doc and use the new one in the PCI submission (and in any v3).
- Preprints.org shows v2 as checked, but its DOI (`…1918.v2`) was not registered yet at doi.org / Crossref.
- **Release v1.2.0 postponed to the home PC**: the prediction files of RotatE and of the train-only variant
  (`benchmark/predictions/kge_rotate/*.parquet`, `orevid_lambdarank_train_only/*.parquet`) exist only there (this
  clone has their `results.json` only). Steps in «Next steps», item 5.

## Done on 21-10-2026, evening (home PC)

- Work-PC changes of 20–21 October brought into `C:\dev\farmagraf` (DOI, v2 files, figures, first-visit notice).
- **Figure 3 replaced in the Claude Doc** (rev 122): the doc still had the old image (identical to the one in v2);
  it now has the fixed `docs/preprint/figures/figure3.png`. Use the Claude Doc / that image for PCI.
- **Release v1.2.0 published** by the author (21-10, 22:39), tag `v1.2.0` → `6c9b734` (the commit with
  `CITATION.cff` 1.2.0). Before it: the 15 + 14 prediction files checked, RotatE re-evaluated (identical
  `results.json`), `CITATION.cff` and `benchmark/README.md` updated; zip and notes in `data/release/`
  (`orevid-bench-predictions-v1.2.zip`, 247 MB, 95 files; `notes_v1.2.0.md`).
- **Zenodo checked**: version record 10.5281/zenodo.23545853 has title «OREVID: Open Repurposing Evidence», type
  software, version v1.2.0, creator «Quadrada Jané, Joaquim» with ORCID: `preferred-citation` did not leak into it.
- **Zip attached** (21-10, with the GitHub CLI, now installed on this PC and logged in as quimqu):
  `orevid-bench-predictions-v1.2.zip`, 247,270,717 bytes, same size as the local file; release notes checked against
  `data/release/notes_v1.2.0.md`. Release v1.2.0 complete. `gh` lets future releases and uploads be done from here
  (`gh release create|upload … -R orevid-org/orevid`).

## Done on 22-10-2026 (work PC)

- **Preprint v2 online** on Preprints.org (dashboard «Online», 22-10): DOI **10.20944/preprints202610.1918.v2**.
  README (badge, documentation line, «Citing»), `CITATION.cff` (`preferred-citation` doi and url) and the website
  (Method and About pages, three languages) now point to v2; the `.v1` DOI keeps working. Pushed only once the v2
  DOI resolved at doi.org; the website change was published by committing only the three `i18n/*.json` on top of
  `gh-pages` (as on 14-10 and 20-10; `main`'s `web/public` matches the deployed site).
- ORCID: Crossref asked (e-mail of 21-10) for permission to add works automatically; once granted, v2 should appear
  by itself (the v1 entry was added by hand; ORCID groups entries that share a DOI).
- **Outreach channels that do not depend on followers** (the website is meant for researchers; no general press,
  disease pages stay non-indexable):
  - **bio.tools** entry `orevid` (summary, EDAM function and topics, links, downloads, documentation, v2 preprint,
    credit with ORCID), filled from a JSON prepared from this repository.
  - **Hugging Face**: OREVID-bench published as a dataset, `orevid/orevid-bench` (the v1.2.0 zip + `tasks/`,
    `disease_areas/`, `bench.py`, `LEADERBOARD.md` and a dataset card; CC BY-NC-SA 4.0). Uploaded with a
    fine-grained token limited to the `orevid` organization, logged in on the work PC (`~/.venvs/hf`). On the
    external exam the best value is OREVID without popularity (0.364), not production (0.359): the card says so.
  - **Bluesky** account created; Bluesky suspended it the same day for following 123 accounts at once with no
    posts (anti-spam), restored after an appeal. Follow at most 5–10 accounts a day; a short introduction post
    first; the announcement thread (6 posts, drafted) on launch day, pinned to the profile.
  - **Awesome lists**: pull requests opened from `quimqu` forks (branch `add-orevid`), each saying the author
    is the contributor: [everycure-org/awesome-ai-drug-repurposing#11](https://github.com/everycure-org/awesome-ai-drug-repurposing/pull/11)
    (Graph ML Methods), [AstraZeneca/awesome-drug-discovery-knowledge-graphs#12](https://github.com/AstraZeneca/awesome-drug-discovery-knowledge-graphs/pull/12)
    (new «Drug Repurposing» section in `chapters/applications.md`; so far only the maintainer's own PRs were merged
    there) and [yboulaamane/awesome-drug-discovery#28](https://github.com/yboulaamane/awesome-drug-discovery/pull/28)
    (Network Pharmacology). Answer any review comment there. **State on 03-11-2026:** #11 merged (25-10, by
    piotrkan, Every Cure) and #28 merged (03-11, by Yassir Boulaamane); #12 (AstraZeneca) still open, no comments. Set aside:
    `robert-haas/awesome-biomedical-knowledge-graphs` (downloadable graphs only, no outside contributions); its
    survey gave the three candidates N1–N3 of `docs/IMPROVEMENT_PLAN.md`.
  - **E-mails sent** (22-10, from contact@orevid.org) to ReDO (info@anticancerfund.org, for Pan Pantziarka),
    Cures Within Reach (research@), CURE ID (CDRC@c-path.org), EURORDIS / REMEDi4ALL (Claudia Fuchs) and Patrick
    Aloy (Bioteque, IRB; in Catalan). **Aloy answered the same day** (his address: paloy@irbbarcelona.org): the
    embeddings may be used if the article is cited and they are not modified; he suggested BQsupports; the IRB
    websites were offline (UB/PCB security). Terms and caveats in `docs/IMPROVEMENT_PLAN.md`, N3.
  - **Open Targets community forum**: first post (announcement) held for moderation, the account «temporarily on
    hold» (automatic: new account with many links); a short note was sent to the moderators. **Approved on 23-10**:
    the topic is online, https://community.opentargets.org/t/2098 (do not repost; answer replies; add the v3 there
    as a reply when it is out)). Helena Cornu (`hcornu`, Open Targets community) approved it and welcomed the
    author: it had been flagged for being typed too fast (pasted from a draft), not for its links; the author replied.
  - **Bluesky**: introduction post published (22-10).
  - Planned: launch day with the r/bioinformatics post (to be drafted) and the Bluesky thread together;
    **BOSC 2027** (Open Bioinformatics Foundation, within ISMB; abstracts usually due around April).

## Night of 22–23 October 2026 (home PC)

Everything registered first (`docs/IMPROVEMENT_PLAN.md`, «Registered 22-10-2026, before any run», commit `389458a`),
then run. Results in DECISIONS P48–P53:

| Item | Result | Decision |
|---|---|---|
| **R1b** hub genes (≥ 500 diseases, 55 genes) out of the shared-genes line | removed candidates hit 2.7 / 3.3 / 1.2 % (benchmark / areas / external), kept ones 24.2 / 27.8 / 4.4 % | **adopted** (P48): website and evaluation; section now 24.2 % (18.3–30.1), 27.6 %, 4.4 % (3.2–5.8); the permutation null still wins (5.2 % mean, 4.4 % observed): P38 holds (`docs/EVIDENCE_CI.md`) |
| R1a no line for diseases with < 10 genes | removed candidates hit 26.6 / 50.6 / 5.2 % | rejected (P48) |
| R2 anti-infectives of the wrong pathogen class | removes an approved pair (sulfanilamide, vulvovaginal candidiasis); PrimeKG has no separate bacterial / viral classes | rejected (P49) |
| **N1** DrugMechDB | shared genes contain a curated mechanism protein in 25.1 % of 447 pairs vs 16.9 % for random genes of the same disease (99th pct 19.2 %) | **positive** (P50); Method page says so |
| N2 network proximity | (a) above random for no-prior-use drugs (0.178 vs 0.020; 0.061 vs 0.018), below OREVID; (b) as a feature +0.004 (0.000 to +0.011) benchmark, +0.009 (−0.011 to +0.035) areas | not adopted (P51); NeDRex comparable but not run (≥ 1,300 remote jobs) |
| N3 Bioteque | IRB websites offline until 11-11 (back online since) | not run (P52) |
| N4 drug status audit | the six 22-10 cases right; manual check 23 wrong of 100 (gate ≤ 5 %) | **not released** (P53); code ready, `N4_RELEASED = False`; second version described in `docs/DRUG_STATUS.md` |
| Bug | trials of a candidate on a twin drug node (belimumab, systemic sclerosis) | fixed (display) |

Website rebuilt in full with R1b and the trials fix and deployed (23-10, early morning); Method page (three
languages) and README updated. **R1b does not remove the review's examples**: the hub genes are developmental genes of
rare syndromes (FGFR3, GLI3, TP53, COL2A1…), while insulin reaches MS through 36 ordinary genes shared with type 1
diabetes and paclitaxel reaches Castleman disease through IL6, JAK1 and NOTCH1 (271, 221 and 382 diseases). A rule for
those cases is still to find (R1a, the obvious one for Castleman's 3 genes, failed).
Preprint: not changed tonight; a v3 would add R1b (new hit rates), N1 and the N2 / N4 results.

## Done on 23-10-2026 (work PC)

- **Night's work checked** (commits `389458a`–`c140ad4`): the registered plan was not edited after the runs; the
  website build is deployed (belimumab now shows its trial). The four commits carry a Claude co-author line: the
  author's rule (21-10) lives only in the work PC's assistant memory, which the home PC does not see. A `CLAUDE.md`
  with the rule was offered and declined for now.
- **N4 review deviation recorded** (`docs/DRUG_STATUS.md`, plan «Added 23-10-2026», DECISIONS P53): the manual check
  was made by an AI agent without web search; the next check is done against the source pages.
- **`docs/ROADMAP.md`**: 17 new sources and directions ranked by potential (none registered); **G1 (GenCC)
  registered** in `docs/IMPROVEMENT_PLAN.md` before any download.
- **`docs/LAUNCH_PLAN.md`**: how to publish and get OREVID used, in four phases (fix the visible errors and post
  the v3 first, PCI with the v3, launch day, leaderboard and follow-ups, long-term checks), with what to measure.
- Outreach: Open Targets forum post approved (topic 2098); Patrick Aloy answered (Bioteque terms, in the plan, N3);
  the three awesome-list pull requests have no review yet; GitHub repository: 0 stars, 0 forks; clone counts are
  bots (575 clones, 247 cloners, 6 page views in two weeks).
- **GitHub two-factor authentication** is required on `quimqu` before 27-11-2026 (the author does it).

## Done on 23-10-2026, afternoon and evening (home PC)

All items registered before running; results in DECISIONS P54–P56.

| Item | Result | Decision |
|---|---|---|
| **G1** GenCC (CC0, 11,015 pairs, 420 diseases) for the shared-genes line | G1c closest: external exam 4.4 → 4.8 %, but the candidates it removes hit 19.2 % (benchmark) / 5.4 % (areas) | not adopted (P54) |
| **N4 v2** drug status by parts, checked by opening DailyMed / EMA pages (URL and quote kept) | (a) negated pairs 31/61 wrong; (b) current status 3/50, then **0/50** after the DailyMed fix; (c) label-confirmed Open Targets approvals 4/50, then 4 + 1 unsure /50 | **(b) released** (P55): pages show «no US product · EU: withdrawn / revoked …» (olaratumab, daclizumab…); (a) and (c) not; 25 negations verified one by one kept in `resources/n4_verified_negations.csv`, **shown only if the author agrees** |
| **D1** drugs that may worsen a disease (OnSIDES v3.1.1 + the P15 rule) | S1 (P15) beats «contraindicated somewhere» (+2.1, CI +1.6 to +2.5) but flags ~190 drugs per disease and fails the label check (first 3 of 50 wrong); OnSIDES adverse events do worse than the baseline (−4.2) | **not released** (P56) |
| **R3** infections (roadmap 8): MONDO pathogen classes + ChEMBL ATC codes | 832 website diseases with one class, 392 anti-infectives; removes 10 / 0 / 23 shown candidates (benchmark / areas / external) and **one approved pair** (sulfanilamide, vulvovaginal candidiasis) | rejected (P57) |
| **M1** direction from QTL colocalisation (roadmap 4) | pQTL: ratio 5.97 but 21 positives (30 needed); eQTL (reported): 4.5× more indications when the drug's action agrees with genetics (2.0–11.7, 106 positives) | not validated (P58); prospective confirmation registered as M1b |
| **M2** genetic direction as a model feature (author's decision after M1) | applies to 38 of 335 benchmark and 74 of 345 area test diseases; there +0.004 / +0.005 Recall@100, within noise; overall ±0.000 | not adopted by the rule; **adopted by the author's decision** (P61): production feature set `extra_qtl`, everything rebuilt |
| **P1** measured off-targets (roadmap 5): ChEMBL 37 + GtoPdb, 14,722 drug–gene pairs | standalone on no-prior-use positives 0.042 vs random 0.013, +0.029 (−0.009 to +0.081), 47 diseases | gate failed, not adopted (P59) |
| Preprint v3 text | R1b, recomputed hit rates and null, N1, N2, G1, N4; refs DrugMechDB, GenCC, Guney (Claude Doc rev. 137) | exported to `docs/preprint/` (A4 draft); **the author regenerates figure 4** with `evaluation/figures.py`, then the final Word with line numbers, Preprints.org v3, PCI |

**Two graphs (P60, author's request):** `layers.py` keeps every source, also the ones not adopted, as a layer of an
internal graph (`data/graph/internal/`, 62 layers) and exports the redistributable ones as a publishable graph
(`data/graph/public/`, 54 layers, not published); `docs/GRAPH_LAYERS.md` lists source, licence, status and decision of each.
The model's relations are frozen by a test. Website rebuilt in full with N4 part b and deployed (orevid commit `6f154ed`). **Roadmap 3 (open leaderboard)**: submission route ready, not
announced (`benchmark/SUBMITTING.md`, `bench.py validate`, `benchmark/submission_check.py`, workflow
`bench-submission`; `docs/ROADMAP.md` §3); announcing it on Hugging Face and in the preprint is the author's decision.

## Night of 23–24 October 2026 (home PC): every remaining source, one by one

Author's instruction: keep entering and analysing data until nothing obtainable is left (Bioteque excepted, offline).
Each item registered before its download (`docs/IMPROVEMENT_PLAN.md`), every source kept as a layer of the internal
graph whatever its result (P60). Results in DECISIONS P61–P69:

| Item | Result | Decision |
|---|---|---|
| **M2** genetic direction as a model column | applies to few benchmark diseases; after the rebuild zero-shot 0.811 → 0.811, areas 0.617 → 0.620, external 0.359 → 0.361 (non-obvious 0.178 → 0.183) | **adopted by the author's decision** (P61): production feature set `extra_qtl`; all evaluations, benchmark files and leaderboard rebuilt |
| O2 PRISM sensitivity by lineage | AUROC 0.64 (0.59–0.68), but lineage-specific 0.51 | gate passes; model test O2b **not adopted** (±0.00; P63) |
| P1b off-targets + Repurposing Hub, with the temporal set | temporal +0.024 (+0.009 to +0.040) | gate passes; model test **not adopted** (benchmark −0.004, areas +0.008, intervals include 0; P65) |
| T1 posted trial outcomes (ClinicalTrials.gov API; AACT needs an account) | shown candidates met their endpoint 65.9 % vs 81.3 % for ranked-not-shown; without approved pairs −6.9 (−19.4 to +6.0) | claim not supported (P68) |
| R4 / R4b Orphanet prevalence | R4 3/50 on the wrong disease (grouped nodes); R4b 1/50 | **R4b released** (P66) |
| X1 CPIC guidelines | 0/50 wrong | **released** (P67); PharmGKB in the internal graph |
| P2 Perturb-seq knockdown reversal | +0.004 / +0.009, intervals include 0 | not adopted (P69) |
| **O1** CIViC oncology exam | 47 cancers: Recall@100 0.55 vs popularity 0.21, +0.34 (+0.17 to +0.50) | **claim supported** (P64) |
| G2 genetic line on the pages | 9/50 lines not supported by the current Open Targets release (26.09; single-study eQTL colocalisations change between releases) | not released (P62); G2b (stable only) 7/50 wrong traits, not released (P71); **G2c (stable + case–control GWAS of the page's disease) 1/50 wrong: released** (P72), 198 lines |
| B1 TrustRank (NeDRex method, local) | zero-shot 0.141, areas 0.151, external 0.068 | added to the leaderboard (P70) |

Not obtainable: AACT snapshots and CredibleMeds (accounts), Genebass (requester-pays cloud bucket), porphyria / G6PD /
myasthenia lists (no open licence; CPIC covers G6PD), single-cell atlases (66 GB to terabytes), Bioteque (server does not
answer from the home PC). New layers: PRISM, CIViC, Repurposing Hub (licence «check»), CPIC, PharmGKB, trials,
Orphanet prevalence, Perturb-seq. Internal graph now 69 layers, 14.2 M edges; publishable 60 layers, 11.8 M
edges (`docs/GRAPH_LAYERS.md`).

## 24 October 2026, early morning (home PC): more open sources (L1–L6)

| Item | Result | Decision |
|---|---|---|
| **L1** DrugCentral + MED-RT indications not in PrimeKG / Open Targets | 863 diseases: OREVID 0.391 vs popularity 0.125, **+0.27** (+0.24 to +0.30) | claim supported (P73) |
| **L2** EMA orphan designations | +0.15 (+0.10 to +0.21); designations from 2023 on **+0.08** (+0.01 to +0.16) | claim supported (P74) |
| L3 Orphadata genes and phenotypes | 438 rare diseases gain genes; as a model column (L3b) areas +0.008 (−0.0004 to +0.018), +0.047 where it applies | layers (P75); L3b not adopted by the rule; **adopted by the author's decision** (P79), production `extra_qtl_orpha` |
| L4 HPA tissue specificity, TCRD target levels | 20,297 genes | attributes (P76) |
| L5 DepMap CRISPR by lineage | AUROC 0.47 | gate fails (P77) |
| L6 OFFSIDES for «may worsen» | worse than baseline | not adopted (P78) |

Then (24-10, morning): Orphanet genes adopted into the model by the author (P79; external exam 0.361 → 0.355, areas 0.620 → 0.627);
current HPO phenotypes, MGI mouse models and B3DB tested as columns and not adopted (P80–P82); sources review in
`docs/SOURCES_REVIEW.md`. Internal graph: 79 layers; publishable 68 layers. **T2 (P83):** the temporal claim holds with drugs dated by DrugCentral
(+0.10 at 2015, was +0.15 with leakage); non-obvious advantage not shown; new drugs 8.6 % vs 1.3 % by chance. **T3 (P84):** TxGNN on the same dated 2015 graph 0.117, below
popularity 0.181; OREVID 0.283 (+0.167, 0.142–0.192; same data +0.155). Bioteque still offline.
**Preprint v3 rewritten (25-10, Claude Doc rev. 193, exported to `docs/preprint/`)** for the production model
`extra_qtl_orpha`: every number recomputed (zero-shot 0.812 ± 0.038, areas 0.627, external 0.355 / 0.366 ± 0.011 over
five splits, T2/T3 0.283 / 0.181 / 0.117; TxGNN has the higher AUPRC in 4 of 9 areas, not 5), two columns described in
Methods, a Results section «Independent exams» (CIViC 0.531 vs 0.211, rerun with the current model; DrugCentral/MED-RT
+0.27; EMA +0.16; trials not supported), website information lines, Limitations on the author's adoptions. A stale
training cache (xgb `complex_disease_1.npz` from 13-10) had made `evidence_ci` fail; the cache is now keyed by the
feature set. Figures must be regenerated by the author (`py -3 -m evaluation.figures`). FDA orphan designations
(the OOPD site moved) and the current DepMap portal (bot check) were not obtainable; DepMap 24Q2 from figshare used.

## 25–26 October 2026

- **Preprint v3 submitted to Preprints.org** by the author (25-10), as a new version of preprints-238326: files
  `docs/preprint/OREVID_preprint_v3.docx` / `.pdf`, figures regenerated by the author with `evaluation/figures.py`
  (commit `bab1938`; PCI requires figures not drawn by AI), notes and the «changes in this version» text in
  `docs/preprint/V3_SUBMISSION.md`. On 26-10 the v3 DOI (`10.20944/preprints202610.1918.v3`) did not resolve yet.
- **v3 online** (Preprints.org dashboard «Online», 27-10). README (badge, documentation line, «Citing»),
  `CITATION.cff` (`preferred-citation` doi and url) and the website (Method and About pages, three languages,
  `i18n/*.json` committed on top of `gh-pages`) switched to the v3 DOI, pushed only once it resolved at doi.org (as
  for v2). Left: check that it reaches ORCID through Crossref; a reply with the v3 on the Open Targets forum topic
  (https://community.opentargets.org/t/2098); then **submit the v3 to PCI Mathematical and Computational Biology**
  (cover letter and recommenders to prepare; expect questions on the two columns adopted by the author's decision,
  P61 and P79, declared in Methods and Limitations).

## 29 October 2026

- **v3 DOI resolved** (Crossref registered it four days after the version went online; v1 and v2 took less than a
  day). README, `CITATION.cff` and the website pushed; the live `i18n/*.json` show the v3 in the three languages.
  ORCID: v3 added by Crossref on 11-11-2026 (notification to the author); nothing left to do there.
- **Open Targets forum reply** with the v3 drafted (work PC desktop, `OREVID_forum_OpenTargets_v3.txt`): says
  that the temporal result of the first post is corrected (0.32 / 0.17 → 0.283 / 0.181, drugs dated by first
  approval; TxGNN 0.117), that the genetic-direction column was adopted by the author's decision, and that the
  external exam is unchanged (0.355 / 0.121). The author posts it.
- **PCI MCB submission prepared** (desktop, `OREVID_PCI_carta_i_recomanadors.txt`): cover letter (evaluation
  design as the contribution, P61 / P79 and AI use stated up front) and 8 suggested recommenders from the official
  list (the form asks for 5–10): Koslicki, Fraternali, König, Varoquaux, Luksza, Weghorn, Galiez, Chaouiya. The
  author checks their profiles before choosing.
  If no recommender takes the preprint within 20 days, PCI suggests withdrawing it: fallback Briefings in
  Bioinformatics.
- **30-10: PCI form answers prepared** in the same desktop file (title, DOI, keywords, thematic fields, image =
  `docs/preprint/figures/figure1.png`, data = Hugging Face `orevid/orevid-bench`, scripts and code = GitHub +
  Zenodo concept DOI). The author submits.
- **Release v1.3.0 published from the work PC** (30-10; tag `v1.3.0` → `7c1cc0b`, `CITATION.cff` 1.3.0, notes say it
  matches preprint v3). Zenodo version record **10.5281/zenodo.23800955** (source zip 20.4 MB, creator «Quadrada
  Jané, Joaquim» with ORCID, checked through the API); the PCI form and cover letter now cite it instead of announcing
  it.
- **30-10, home PC: `orevid-bench-predictions-v1.3.zip` attached to release v1.3.0** (247,216,227 bytes, 95 files,
  SHA-256 66e54338…; size on GitHub checked against the local file; notes in `data/release/notes_v1.3.0.md`). Same
  layout as v1.2. Checked before zipping: the three OREVID `results.json` (`orevid_lambdarank`,
  `orevid_no_popularity`, `orevid_lambdarank_train_only`; feature set `extra_qtl_orpha`) give the preprint v3 /
  `LEADERBOARD.md` figures (zero-shot 0.812, areas 0.627, external 0.355); popularity, TxGNN and RotatE are
  byte-identical to the v1.2 zip. TrustRank is not in the zip. The Zenodo DOI does not change.
- 30-10: the OREVID row of the summary tables in `README.md` and `benchmark/README.md` still had the v1.2 figures
  (0.811 / 0.539 / 0.617 / 0.359); updated to the v1.3 ones from `LEADERBOARD.md` (0.812 / 0.544 / 0.627 / 0.355).

## 30 October – 2 November 2026

- **Preprints.org withdrew a format-only v4** (submission 241453, sent 30-10 with continuous line numbers and A4
  pages): «no substantive changes compared with Version 3», and «continuous line numbers are removed during our
  formatting process». The v3 stays the latest version. PCI accepts it («Lines are numbered (unless your preprint is
  deposited in … any other archive not accepting line numbering)»).
- **Copy of v3 with line numbers** for the PCI review: `docs/preprint/OREVID_preprint_v3_line_numbers.docx` / `.pdf`
  (v3 Word file + line numbers + A4; PDF exported with Word, so Calibri instead of the Claude Doc fonts of the
  posted PDF; same text), linked in the cover letter.
- **PCI submission ready** (work PC desktop, `OREVID_PCI_carta_i_recomanadors.txt`, rebuilt 02-11 after the desktop
  was cleared): version 3, data / scripts / code = doi:10.5281/zenodo.23800955, cover letter with the line-numbered
  copy, 8 recommenders.
- **Submitted to PCI Mathematical and Computational Biology on 02-11-2026** by the author: ArticleID **#1378**,
  version 3 (doi:10.20944/preprints202610.1918.v3), status «Submission pending validation» (Managing Board).
  Suggested recommenders: Donate Weghorn, Matthias König, Marta Luksza, Franca Fraternali, Claudine Chaouiya, David
  Koslicki, Nelle Varoquaux, Clovis Galiez. Next: once validated, they are alerted; if none takes it within 20 days
  (around 22-11 plus the validation time) PCI notifies the author and suggests withdrawing it (fallback Briefings in
  Bioinformatics). While PCI evaluates it, it cannot be sent to a journal. Median time to the first decision about
  50 days. Status: mcb.peercommunityin.org, «For contributors» → «Your submitted preprints».
- **05-11-2026: PCI Math Comp Biol declined it at validation, out of scope** («not in the scope of PCI Math Comp
  Biol … does not necessarily mean that your preprint is not of sufficient quality and/or interest»); no recommender
  saw it. The preprint is free to go to a journal: next is the fallback, Briefings in Bioinformatics (author to decide
  the journal).
- **Journal choice (05-11)**: Briefings in Bioinformatics is now fully open access with a charge of about USD
  3,900–4,400 and no free route (OUP author guidelines; DOAJ), so it was set aside. Compared free routes:
  **JCIM** (ACS, hybrid: free without the open-access option; preprints allowed, mention it in the cover letter;
  Articles have no word limit; title ≤ 12 words, abstract 3–4 sentences, TOC graphic, Data and Software
  Availability statement, a data-curation section expected; the 2015 editorial values benchmarking on several tasks
  and well-grounded papers that criticise current practice). **Journal of Biomedical Informatics** (Elsevier,
  hybrid; ≤ 6,000 words, ≤ 8 figures and tables, structured abstract ≤ 300 words; expects healthcare professionals
  in motivating and evaluating the work and machine-learning methods with substantial novelty: poor fit, v3 is about
  10,000 words and no clinician has reviewed it). **PLOS Computational Biology** (USD 3,165, Publication Fee
  Assistance on financial need, not guaranteed). Proposed: JCIM.

## 7 November 2026

- **JCIM chosen by the author** (after PCI declined, 05-11). Manuscript adapted in the Claude Doc, new tabs «JCIM
  manuscript» and «JCIM Supporting Information», built by a script from the preprint v3 export (no hand retyping;
  all 983 numbers of the preprint body checked present in the JCIM export). Changes: 12-word title, 4-sentence
  abstract, Methods › Data curation (identifier mapping, leakage control, label checks; the former «Data errors
  found» moved there), Conclusions, Associated Content (Supporting Information line, Data and Software Availability),
  Author Information, AI disclosure in the Acknowledgments, refs 27–32 for the public data sources. Two Supporting
  Information captions still had numbers of an earlier model (Table S3: specific genes 4.9 → 4.8 (3.4–6.5; 2,905),
  generic 3.0 (946) → 3.2 (939); Table S5: null 99th percentile 5.6 → 5.7 %); fixed in both the JCIM and the
  preprint tabs (the posted v3 keeps the old captions).
- `evaluation/figures.py` gains `toc()`: the TOC graphic for JCIM (3.25 × 1.75 in, 300 dpi; Recall@100 on unseen
  diseases, missing approvals and the 2015 temporal test, read from the results files and
  `docs/T3_TXGNN_TEMPORAL.md`), and Figure 1's Features box now names the two gene columns. **The author runs
  `py -3 -m evaluation.figures`** before submitting.
- Cover letter and submission checklist (guidelines checked, suggested reviewers to verify) in `docs/journal/`
  (home PC only: excluded from the public repository by `sync_public.sh`). The author submits through the ACS
  Publishing Center.

- **E1, blind expert rating** (registered 07-11 in `docs/IMPROVEMENT_PLAN.md`, with an amendment before any contact:
  the first e-mail only invites the expert to browse the website; the blind sheet, `evaluation/e1_expert_sheet.py`,
  follows for those interested, on diseases whose pages they have not opened). Clinicians and clinical pharmacologists
  at three Barcelona hospitals identified from their published professional pages; first e-mails sent by the author
  from contact@orevid.org (07-11). Contacts and e-mail drafts are kept on the home PC (`docs/outreach/`, not public).
  When someone accepts: `py -3 -m evaluation.e1_expert_sheet sheet E01 "<disease>" "<disease>"`.

## 8 November 2026

- **Pages visited after the E1 e-mails reviewed** (lysosomal diseases, cholangiocarcinoma, glioblastoma): most
  proposals there were symptomatic drugs of neighbouring diseases, cancer drugs already tried, and enzyme therapies of
  the wrong enzyme. A scan of all 54,075 shown entries and a review of 16 random pages found more error classes
  (gene-specific therapies on other genes' diseases, never-approved or withdrawn drugs, cancer and hormone drugs
  carried to unrelated diseases by shared genes, bone-metabolism drugs on malformation syndromes); R5, R5b and R6
  registered (`docs/IMPROVEMENT_PLAN.md`).
- **R5 adopted by the author (P85) and deployed**: enzyme replacement therapies and chaperones only where their
  enzyme is a gene of the disease or of a more specific form. The registered version failed criterion (b) on two Open
  Targets label errors (Gaucher therapies «approved» for anaemia); adopted with sapropterin out of the table and no
  blocking for diseases without genes (`docs/ENZYME_RULE.md`). 747 pages changed, 868 wrong entries removed (cerliponase
  alfa off 230 pages, asfotase alfa off 235…). Website patched from the check's rebuilt pages
  (`py -3 -m web.build --patch-rebuilt data/eval/enzyme_check_pages.pkl`) and deployed; checked live.
- **R5b and R5c not adopted** (extension to all gene-specific therapies): both block approved uses on complications
  and umbrella terms (tafamidis on «polyneuropathy», burosumab on «osteomalacia», CFTR modulators on CF-related
  diabetes), whose nodes are not linked to the causal gene. Code and table back to the adopted R5; the 68 other
  therapies are kept unused in `resources/gene_specific_drugs_not_adopted.csv`. About 200 enzyme-therapy entries
  remain where the enzyme gene comes only from animal models or expression (e.g. cerliponase alfa on benign neonatal
  seizures).
- **R6, R6b, R7, R8, R8b not adopted** (P87–P90): approval-status filters fail because DrugBank labels miss approvals in
  single countries and «never approved anywhere» cannot be shown with these data; extensions from a syndrome's feature
  are mostly right treatments of that feature; R8 and R8b misclassified neoplasms. **R8c adopted by the author (P91)
  and deployed**: neoplasms from the full MONDO neoplasm branch; 1,423 cancer-drug candidates hidden on 565
  non-cancer pages. S1 (approval label from four sources) failed its check (16/20); S1b (agency approval or two
  sources) adopted (P92): 2,086 page entries of 168 drugs now read «approved in some country» instead of DrugBank's
  «experimental», «investigational» or «withdrawn» (belotecan, talaporfin, ripasudil, arimoclomol…).

## 9 November 2026

- **First E1 reply** (a hereditary-cancer research group; names in `docs/outreach/`, home PC). Two points, both
  confirmed on the live pages:
  1. **How the disease genes are chosen is not explained.** The page shows only counts per source. On
     «neurofibromatosis» 142 of 158 genes come from Open Targets animal models (`ot_assoc:animal_model`), most
     unrelated to NF1, and they feed the shared-genes line (Carbetocin there, through Noonan syndrome). To register
     before running: shared genes without animal-model genes; and a short explanation of the gene sources on the page.
  2. **Proposals are not framed by the clinical feature they address.** The direct extensions on «neurofibromatosis»
     are antihypertensives coming from hypertension (its merged MONDO node has five terms); trials (sorafenib, phase 1)
     are listed for the whole disease as the trial registry maps them; the MPNST page (36459) exists but is not reached
     from NF1. Ideas: name on each proposal the disease or manifestation it comes from; link the specific forms better.
  Reply drafted (work PC desktop, `OREVID_resposta_NF.txt`): explains both points, invites the group's bioinformatician
  to the blind sheet on diseases they have not opened (E1 amendment). The author sends it.
- **G3 and F1 registered on the work PC** (`docs/IMPROVEMENT_PLAN.md`, «Registered 09-11-2026»), from that reply.
  **To run on the home PC** (needs `data/`): G3 = disease genes without animal models — G3a/G3b change the
  shared-genes line (G1's four rules), G3c retrains the model with metapath 22 on those gene sets (paired Recall@100
  rule); gene sources explained on each page whatever the result. F1 = display only: each proposal says which disease
  or feature it comes from and groups «for a feature of this disease» (MONDO ↔ HPO through UMLS), trials show their
  ClinicalTrials.gov condition, merged MONDO nodes are flagged; hand checks fixed before building. DECISIONS P93, P94.
- **G3 and F1 run on the home PC (09-11, evening).**
  - G3 report: mouse-model-only links are 38.9 % of the disease–gene links of the website pages (159,203) but only
    3–8 % on the test diseases; 3,494 pages have ≥ 50 % mouse-model-only genes; 58 % of the shown shared-genes
    candidates rest on at least one such gene. **G3a and G3b not adopted** (removed candidates hit 5.5 % / 5.1 % on the
    benchmark, limit 5 %; the 33–37 added on the benchmark hit 0 % / 5.4 %, below the section). **G3c not adopted**
    (production reproduced: 0.8124 / 0.6272 / 0.3551; with the G3a column −0.0022 (−0.0117 to +0.0070) on the
    benchmark, +0.0057 (−0.0061 to +0.0184) on the areas, lower bounds below −0.005; external +0.0057). `docs/G3_ANIMAL_GENES.md`,
    `docs/G3C_FEATURE.md`, P93.
  - G3 display released: genes grouped by strongest source with explanations (checked: 10 pages, 169 genes, all right);
    Method page paragraph in three languages.
  - F1 (`web/framing.py`, `evaluation/f1_apply.py`, `docs/F1_FEATURE_FRAMING.md`, P94; amendment in the plan: HPO no
    longer has UMLS xrefs). **F1a not released** (17/20 labels right, need 18; 3/20 unlabelled should have been, max 2).
    **F1b released**: trials show their ClinicalTrials.gov condition (`py -3 -m sources.ctgov conditions`, 32,056
    trials; a first attempt with Open Targets' condition text failed the check and was dropped); 20/20. **F1c
    released**: merged MONDO terms noted (1,101 pages) and links to the disease's HPO features with their own page
    (4,999 pages; NF1 → MPNST). `app.js?v=42`; legal page lists ClinicalTrials.gov.
  - Reply to the NF group: a home-PC draft reflecting these results was given to the author in the session (sends it).
- **Sorafenib in MPNST (the NF group's remark), checked:** tested in MPNST only inside sarcoma trials (NCT00245102,
  phase 2, MPNST arm, minimal activity outside angiosarcoma, Maki 2009, PMID 19451436; NCT00837148 with dacarbazine);
  the NF page's phase-1 trial (NCT00727233) is in plexiform neurofibromas (poorly tolerated, no shrinkage; Kim 2013,
  PMID 22961690). F2 registered from this: F2 (MeSH or name) failed 16/20; **F2b (exact registered condition) passed
  20/20 and is released** (P95): 31,795 trial entries on 1,146 pages under «also registered for this disease»; MPNST
  now shows NCT00837148, not NCT00245102 («Adult Neurofibrosarcoma»).

## 13 November 2026 (work PC)

- **Every Cure's awesome list reviewed** (30 entries) for what OREVID can use. **Registered, to run on the home PC**
  (`docs/IMPROVEMENT_PLAN.md`, «Registered 13-11-2026»): **MC1** MeDIC (regulatory indications and contraindications;
  licence first, then an exam as L1, approval labels as S1b, contraindications in the risk warning; P97), **BL1–BL3**
  BioPathNet, DREAMwalk and KGML-xDTD as OREVID-bench entries (protocol as I5, stop rules; P98), **MX1** a fair
  comparison with MATRIX only if a label set is outside both systems' training data (P99), **CC1** two clinical
  successes (lenalidomide in Rosai–Dorfman–Destombes, botulinum toxin A in depression) as positive controls, reported
  only.
- Not registrations, also to do: (1) cite in the JCIM manuscript's introduction the 2024 reviews Perdomo-Quinteiro &
  Belmonte-Hernández (Brief Bioinform 25:bbae461) and Wei et al. (2024), and Fajgenbaum et al., «Pioneering
  computational pharmacophenomics» (PubMed 39909662); (2) OREVID's entry in Every Cure's list still links preprint v2:
  a one-line pull request to v3 from the `quimqu` fork (still there), shown to the author before opening.

## 12 December 2026 (home PC)

- **Every Cure's awesome list**: the OREVID pull request (everycure-org/awesome-ai-drug-repurposing#11, Graph ML
  Methods) was merged by an Every Cure member; OREVID and the author are listed.
- **Launch (phase 2) prepared, then postponed to 12 January 2027.** Texts drafted on the home PC (heads-up e-mail to
  the TxGNN authors, Bluesky/Mastodon thread, LinkedIn, Biostars «Tool», r/MachineLearning [R]; not in the public
  repository). r/bioinformatics removes software promoted by its own author: not used. Reason for the delay: the page
  review below.
- **Expert review of 22 disease pages** before writing to clinicians (contacts: corresponding authors of 2024–2026
  repurposing papers written from hospitals, found through PubMed; list and notes on the home PC only). Only 3–4 pages
  hold up for a specialist (Parkinson disease, hepatoblastoma, Duchenne muscular dystrophy; temporal lobe epilepsy is
  right but obvious). Recurring errors, with their cause traced in the page data:
  1. chemotherapy on Diamond-Blackfan anaemia: R8c treats every «hereditary neoplastic syndrome» as a cancer, so it
     does not act there (183 graph diseases, 105 pages, in that position);
  2. candidates the drug's own label warns against: antidepressants on bipolar disorder, vigabatrin and lamotrigine on
     myoclonic-atonic epilepsy, thrombolytics on abdominal aortic aneurysm;
  3. drugs acting on what two diseases do not share: antithyroid drugs on rheumatoid arthritis (through Graves
     disease), insulin on multiple sclerosis (through type 1 diabetes);
  4. a wrong PrimeKG indication as a bridge: local anaesthetics on psoriasis (through «dermatitis»);
  5. eye drugs on retinitis pigmentosa through thousands of mostly animal-model genes (as G3);
  6. empty pages for rare diseases with few genes (PMM2-CDG, Wolfram syndrome); certolizumab is missing from
     psoriasis's approvals.
- **R8d and R10 registered** (`docs/IMPROVEMENT_PLAN.md`, «Registered 12-12-2026»), for errors 1 and 2; nothing run.
  Q1's decision number changed from P97 to P100 (MC1 already had P97: numbered on different computers); R8d = P101,
  R10 = P102.
- Local work still uncommitted on the home PC, not published: N3 results (`docs/N3_BIOTEQUE.md`,
  `evaluation/n3_temporal.py`; no decision recorded yet) and Q1's source script (`sources/chembl_qsar.py`).

## 12 December 2026, evening (home PC)

Three pre-registered items run and decided; **nothing changed on the website or in the model**, so no rebuild, deploy
or new release was needed.

- **N3 (Bioteque embeddings as five model columns): not adopted (P96).** The columns do improve Recall@100 on drugs
  with no prior use (+0.027 benchmark, +0.011 areas, +0.005 on the dated 2015 temporal test, +0.001 external), but
  I4's rule needs the 95 % interval to exclude 0 on both the benchmark and the areas, and the benchmark's lower bound
  is exactly 0 while the areas' is negative. Four tests agree on the direction; 47 and 127 no-prior-use diseases are
  too few to show it. Worth revisiting only with more such diseases. `docs/N3_BIOTEQUE.md`.
- **R8d (cancer-predisposition syndromes out of the neoplastic set): not released (P101).** 90 of 183 nodes leave
  (35 with a page), 101 candidates on 17 pages would be newly hidden; hit rates uninformative (0 of 13 on the areas),
  and the registered manual check fails, **13 of 20 wrong**: for a predisposition syndrome the hidden drugs are the
  treatments of its own tumours (doxorubicin on Li-Fraumeni, gemtuzumab on Hoyeraal-Hreidarsson, carmustine on Richter
  syndrome, which is itself a lymphoma). No threshold fixes this; the premise is wrong. `docs/R8D_PREDISPOSITION.md`.
- **R10 (a candidate whose US label warns against the page's disease): not released (P102).** 330 flags on 176 pages.
  Criterion (b) fails in the opposite direction: flagged candidates hit **more** (69.9 % against 35.1 % on the
  benchmark) and removing them would take 7–18 % of the top-25 hits, limit 2 %; the same inside each list. Criterion
  (a) fails too: 39 of 50 wrong (adverse effects, cautions inside the indication, interactions, and one sentence
  saying the contraindication does *not* apply). A label names a disease because the drug is used in or near it.
  None of the five motivating pairs is flagged (reboxetine and moclobemide have no US label; the others are warned
  about by symptom). `docs/R10_LABEL_WARNINGS.md`.
- **Found on the way, not acted on:** R8c counts 90 non-neoplastic nodes as neoplastic, metabolite «measurement» terms
  among them, through the Open Targets parents of «hereditary neoplastic syndrome». None has a page, so nothing shown
  changes; it needs its own registration.
- New code: `sources/fda_safety.py` (safety sections of 252,385 current US labels → `data/ext/fda_safety.parquet`,
  340 MB, not in git), `evaluation/r10_labels.py`, `evaluation/r8_check.py d`, `evaluation/n3_temporal.py`.
  `sources/chembl_qsar.py` (Q1 extraction, 949,965 ChEMBL activity pairs) is committed but Q1 has not been run.

**Still open from the page review:** R9 (a drug acting on what the two diseases do *not* share: antithyroid drugs on
rheumatoid arthritis, insulin on multiple sclerosis) is not registered yet, and neither are the other errors listed
under 12 December. The clinician e-mails were waiting for R10 and R8d: both failed, so the pages are unchanged and
the review's diagnosis stands.

## 12 December 2026, night (home PC)

- **R9 registered and run** (error 3 of the page review). **R9b adopted and deployed (P103):** a drug of
  `resources/axis_specific_drugs.csv` (16: 7 antithyroid, 9 insulins, built from the ATC text) is removed from a page
  whose disease, twins and descendants have genes and none of them is an axis gene — R5's shape and R5's criteria.
  20 of 20 right in the manual check, removed subset hits 0 % where measurable, and all five motivating pairs go
  (methimazole, carbimazole and dibromotyrosine on rheumatoid arthritis; insulin lispro and glargine on multiple
  sclerosis). 95 entries off 40 pages, 34 drugs take their place; the pages now say why, and so do R5's removals,
  which were computed but never displayed (`excluded_enzyme`, `excluded_axis`; `app.js?v=44`, three languages).
  Known weakness, outside the sample: insulin on AKT2 lipodystrophy and HNF1A hyperinsulinism (6 entries), where
  insulin does treat the diabetes of the disease; widening the axis genes would be tuning after the result and needs
  its own registration.
- **R9a not adopted, and the «mechanistic coherence» family is closed.** P29's filter (the drug's target must be among
  the shared genes), re-measured on today's pipeline: removed candidates hit 22.7 % against 28.5 % kept on the
  benchmark, 27.5 against 28.4 on the areas, 3.5 against 7.2 on the external exam. It would take 35,411 shown
  candidates off 4,365 pages and about a quarter of them are right. Measured twice now, same answer: do not try again.
- Noted while applying: in the exploratory «no use» list, drugs tied on score can swap places because `np.argsort` is
  not stable (1 entry of 129 changes). Cosmetic, pre-existing, not from R9b.

## 12-13 December 2026, overnight (home PC)

Eleven items registered and run in one night, each registered before it was run and judged by its own criteria. The
goal was the pages the clinicians will open. **Released and deployed: R8g, R13c, R14 (the class half), R5d, R15,
R16.** **Not released: R8d, R8e, R8f, R10, R17, R14's MED-RT half, R9c (not even registered).**

| Item | What it does | Outcome |
|---|---|---|
| R10 (P102) | remove a candidate whose US label warns against the disease | **no**: flagged candidates hit *more* (69.9 % vs 35.1 %), 39 of 50 wrong |
| R8d (P101) | predisposition syndromes out of the neoplastic set | **no**: 13 of 20 wrong, it hid the treatments of their own tumours |
| R8e (P104) | hide a cancer drug when no disease bringing it is a tumour of the syndrome | **no**: 7 of 20 wrong (asks about the disease, not the drug) |
| R8f (P105) | ask about the drug, with a wider tumour list | **no**: inert on Diamond-Blackfan, the case it was for |
| **R8g (P106)** | the same cancer drugs go to a block that says they treat the syndrome's tumours, not the disease | **yes**: 398 entries on 43 pages, all 398 verified |
| **R13c (P107)** | a candidate the drug's own US label already indicates becomes an approved use | **yes**: 80 pairs on 55 pages, 1 of 20 wrong (bar 1) |
| **R5d (P108)** | antisense, siRNA and gene therapies only where their gene is the disease's | **yes**: 327 entries on 311 pages, 0 of 20 wrong |
| **R14 (P109)** | sourced class warnings as a risk note | **half**: the 4 class rows yes; the 47 MED-RT notes **no** (misleading) |
| **R15 (P110)** | pages with no candidate say why and show their trials and targets | **yes**: 4,445 pages, all verified |
| **R16 (P111)** | the specific-therapy rules read human evidence only | **yes**: 380 more removals on 238 pages, 0 of 20 wrong |
| R17 (P112) | the same, asking GenCC whether the gene *causes* the disease | **no**: 2 of 5 newly removed benchmark candidates were hidden treatments |

**Two bugs fixed in the label reader** (`sources/drug_status.py`, shared with N4 and R10), both found by reading
R13's sample: a name matched inside a longer hyphenated term («small cell lung carcinoma» inside «non-small cell lung
carcinoma»), and the population of an indication was read as the indication («in adult patients with chronic kidney
disease»). `data/ext/pair_label.parquet` and `drug_status.parquet` should be rebuilt with the fix; the pages were not
rebuilt for it tonight.

**The expert pages now.** Of the 22 reviewed, 9 have none of the entries the review flagged (3 before the night, and
2 of those were empty pages that now explain themselves). Fixed tonight: Diamond-Blackfan anaemia (the chemotherapy
is in the labelled block and the page leads with deferasirox, romiplostim, luspatercept and voxelotor),
Charcot-Marie-Tooth (nusinersen gone), psoriasis (certolizumab moved to the approved list), bipolar disorder (its
antidepressants carry a sourced warning), PMM2-CDG and Wolfram syndrome (they say what is known instead of showing an
empty table), and rheumatoid arthritis and multiple sclerosis from the evening before.

**Still wrong, with the reason**: thrombolytics on abdominal aortic aneurysm and vigabatrin or lamotrigine on
myoclonic-atonic epilepsy (no citable source; R14 explains), anti-VEGF on retinitis pigmentosa (R9c would be inert
there and would harm retinopathy of prematurity), talaporfin on glioblastoma and pulmonary fibrosis and loxapine on
temporal lobe epilepsy (sources named in the plan), cerliponase alfa on Parkinson disease and pegademase on
pancreatic ductal adenocarcinoma (R16 cannot see the difference between «associated with» and «caused by», and R17's
attempt removed real treatments).

## 13 December 2026, morning (home PC)

- **N4 rebuilt with the corrected label reader.** Five bugs were found and fixed in `sources/drug_status.py` over the
  five rounds of R13, and N4 was rebuilt with all of them: only **3 pair labels change**, all three for the better
  (fedratinib and pacritinib stop counting as indicated for acquired polycythemia vera — their labels say
  *post*-polycythemia vera myelofibrosis — and a fluocinolone pair becomes «only in a combination product»).
  `data/ext/pair_label.parquet` and `drug_status.parquet` are current again; 46 pages were rebuilt for it.
- **R18 released (P113): photosensitisers.** A drug is one when ChEMBL's mechanism says «photosensit…» or
  «photodynamic», or its US label indications mention laser light or photoactivation — seven drugs. It is shown only
  where photodynamic therapy has been tried on the disease or one ontology step away. 381 entries on 311 pages, 0 of
  28 benchmark hits in the removed subset, 2 of 20 wrong in the manual check at a bar of 2. **Talaporfin leaves
  idiopathic pulmonary fibrosis and stays on glioblastoma**, where it is approved in Japan. R18b, which widened
  «tried» to descendants, is inert (14 entries) and was not adopted.
- **R13 released after five rounds, as R13f (P107).** It was released on 12-12, withdrawn this morning when the
  corrected reader made it fail twice, and released again once the “risk” guard was registered with a stopping rule.
  74 pairs on 55 pages; certolizumab pegol on psoriasis is among them. One known error ships with it and is named in
  the doc: alendronic acid on «bone fracture».

**The expert pages: 10 of 22 now have none of the entries the review flagged**, against 3 before this work started.
Idiopathic pulmonary fibrosis joined the list this morning (its only candidate was talaporfin, so it now shows the
R15 block instead). The bipolar disorder page still lists its antidepressants, but with the sourced warning the
review asked for.

## 13 December 2026, midday (home PC)

Three more items, two of them negative, and the negatives are the useful part.

- **R19 released (P114).** The descendant set of the specific-therapy rules takes MONDO's own `is_a` graph in union
  with the Open Targets parents; page navigation is untouched. «Congenital combined immunodeficiency» goes from 36
  descendants to 188, adenosine deaminase deficiency among them. On the pages it changes one entry, and that one was
  a wrong removal (insulin glargine on hereditary chronic pancreatitis, which causes pancreatogenic diabetes).
- **R17b not adopted, GenCC closed (P112).** On the fairer hierarchy GenCC keeps pegademase on congenital combined
  immunodeficiency, but sebelipase alfa on «lysosomal lipid storage disorder» is still removed, and it is a real
  treatment: 1 of 5 newly removed benchmark candidates, 20 % against the 5 % allowed. Cerliponase alfa stays on the
  Parkinson disease page. No third variant.
- **R20 abandoned after three scopes (P115).** A drug whose label says it can lower the seizure threshold, warned
  about on the epilepsies. The scope failed twice (MONDO's «epilepsy» branch pulls in spastic paraplegias; HPO's
  seizure phenotype pulls in Behçet disease and autism, where the note landed on prednisone and risperidone, their
  treatments). The third scope, the page's own name, passes the check as written — and 12 of its 20 notes would say
  something false, because lorazepam's sentence is about «other drugs that lower the seizure threshold» and
  lorazepam treats seizures. The check asked whether the sentence was about seizures, not whether it blamed this
  drug. Abandoned by the stopping rule registered before the round. **Kept: `precautions` is now in the safety
  cache** (252,488 labels), which is where older labels keep such sentences.

Loxapine therefore stays on the temporal lobe epilepsy page, with the reason written down.

## 17 December 2026: the first expert letters are out

Twenty-three letters were sent from contact@orevid.org, none of them automated and each one personal.

- **Three on a disease page** (`docs/outreach/E2_correus_bons.md`): Mulero (Diamond-Blackfan, in Spanish),
  Santamaría (Parkinson, in Spanish, with the page's own noise named in the letter) and Julià (rheumatoid arthritis,
  in Catalan, asking about shared-gene transfer rather than selling the page). Three other contacts were dropped with
  the reason recorded: hepatoblastoma proposes the standard regimen as if it were novel, alopecia areata is too thin,
  and temporal lobe epilepsy proposes the antiepileptics the expert already uses.
- **Twenty on the method** (`docs/outreach/E3_estranger.md`): graph and Mendelian-randomisation groups, prospective
  validators, open-resource builders, repurposing economics and rare disease. Their disease pages were checked first
  and none of them held up, so the letters lead with the benchmark and the register of failed rules, and each asks
  one concrete question about the weakness that touches that person's own work.

What to expect next: replies, and almost certainly a list of errors. Each one should go through the usual route -
registered in `docs/IMPROVEMENT_PLAN.md` with its criteria before anything is changed.

## Next steps

**Publishing and adoption: `docs/LAUNCH_PLAN.md`.** Model work: `docs/ROADMAP.md` and `docs/IMPROVEMENT_PLAN.md`.

**First thing on the home PC (added 12-12): run R10, then R8d** (`docs/IMPROVEMENT_PLAN.md`, «Registered
12-12-2026»), report, and the author decides; if adopted, rebuild the website (`web.build`) and deploy. Then R9 (to
register) and the other errors of the 12-12 review. Launch and e-mails to clinicians wait for this (`docs/LAUNCH_PLAN.md`).
Before that, record a decision on N3 (results in `docs/N3_BIOTEQUE.md`, uncommitted on the home PC).

**On a computer without `data/`** (the work PC): posting the preprint (step 1), the biomarker table (3: editing the CSV; checking it needs `data/`) and
anything that only reads the benchmark prediction files (`benchmark/`, release zip). **Needs the home PC**
(`data/`, ~5 GB, and WSL for TxGNN): the GitHub release (5: the RotatE and train-only prediction files are only there), new evaluations, `evaluation/evidence_ci.py`, `web.build` (also `--patch`)
and the website deploy. The Claude Doc of the preprint is the source of truth for its text; re-export to
`docs/preprint/` after editing it (`docs/REVIEW_RESPONSE.md`, «After the pending tasks»).


1. **Preprints.org** (preprints-238326, online 20-10, DOI 10.20944/preprints202610.1918.v1): DOI added to README,
   website and `CITATION.cff`, and to ORCID (20-10; the Zenodo records were already there through DataCite). New versions go through the
   User Dashboard («My Preprints»; keep the same server; each version gets its own DOI, `.v2`).
   **v2 submitted on 20-10 at 12:24 (follow-up version, new ID preprints-239415), «Pending Check»**: files
   `docs/preprint/OREVID_preprint_v2.docx` (A4, continuous line numbers) and `OREVID_preprint_v2.pdf` (made from it
   with Word), graphical abstract = the new `figures/figure1.png`; abstract updated (temporal-validation sentence);
   the `supplementary.docx` Preprints.org had carried over from v1 was removed (the Word holds Tables S1–S5).
   **v2 online on 22-10** (DOI `…1918.v2`); README, website and `CITATION.cff` point to it (see 22-10). ORCID: v2 added
   by Crossref (checked 22-10); the Zenodo v1.2.0 record (10.5281/zenodo.23545853) was not there yet: DataCite usually
   adds it, otherwise by hand.
   Then choose a journal (independent authors are accepted by journals).
   **Journal plan (14-10):** first PCI Mathematical and Computational Biology (free, open reviews; then Peer
   Community Journal, free), Briefings in Bioinformatics as the fallback; BOSC 2027 abstract (talk or poster);
   JOSS for the software after April 2027
   (repository public for 6 months). **Outreach, 20-10:** e-mails sent to the TxGNN authors (Marinka Zitnik,
   marinka@hms.harvard.edu, cc Kexin Huang) and to Every Cure (info@everycure.org), with the v1 link; both say OREVID
   is non-profit and open. David Ochoa: a reply on opentargets/issues#4573 (preprint link + the 26.12 check) was
   drafted. Answer any reply mentioning that v2 adds the temporal validation and RotatE.
   **PCI preparation: done on 20-10.** PCI does not accept AI-generated illustrations («Authors must not generate
   illustrations using AI», PCI code of conduct): the author read and ran `evaluation/figures.py` on the work PC
   (with the Spyder venv's Python, `~/.venvs/spyder`, which has matplotlib) → `docs/preprint/figures/figure{1..4}.png|.pdf`;
   the four charts of the Claude Doc were replaced by these images; Methods says the figures come from that script;
   Conflicts of Interest uses PCI's wording (no financial conflict of interest with the content of the article, and
   no non-financial one); the Word export has continuous line numbers. Post v2 on Preprints.org (same server)
   before submitting to PCI. Figure 3 was fixed on 21-10 (see that day): put the new image in the Claude Doc.
1b. **Improvement plan**: done (I1–I6, P42–P47). Left over: optional TxGNN on the temporal cutoffs;
   pathway overlap with its own null (P46) as a new pre-registered test. **R1, R2, N1–N4: registered and run on
   22–23 October** (see «Night of 22–23 October», P48–P53). Left over:
   - **N4 second version: done 23-10** (P55). Part b (current status) released; parts a (negated pairs, e.g.
     griseofulvin) and c (Open Targets approvals a label confirms) failed their checks against the source pages and stay
     off: a third version would need a person or a better sentence parser. Pending author decision: show the 25
     verified negations (`resources/n4_verified_negations.csv`) as a curated list.
   - **N3 Bioteque**: when the IRB websites are back (terms from Patrick Aloy in the plan). 23-10, 20:30: the name resolves
     (84.88.74.135) but the server does not answer from the home PC (http, https, IP); `www.irbbarcelona.org` does.
     **11-11-2026: back online** (checked from the work PC): https://bioteque.irbbarcelona.org answers, its Downloads
     page lists `embeddings`, `node_universe` and `demo`, and BQsupports now lives at
     https://bioteque.irbbarcelona.org/bqsupports (the old bqsupports.irbbarcelona.org still does not answer). N3 can
     be registered in full (metapaths and drug/gene matching) and run on the home PC.
     **Registered in full on 11-11** (`docs/IMPROVEMENT_PLAN.md`, «N3 in full»): five embeddings fixed (B1–B4 drug to
     disease genes: targets, targets + STRING, LINCS down and up; B5 drug to the drugs of related diseases, LINCS),
     no disease or ATC node, matching by InChIKey and reviewed UniProt, I4's adoption rule; DECISIONS P96. **To run on
     the home PC.**
   - **A rule for the shared-genes outliers** that R1b does not remove (insulin for MS through 36 ordinary genes
     shared with type 1 diabetes; paclitaxel for Castleman through IL6, JAK1, NOTCH1); R1a failed.
   - NeDRex as a benchmark baseline: comparable but not run (≥ 1,300 remote jobs).
   - **New sources and directions, ranked by potential: `docs/ROADMAP.md`** (23-10; nothing registered yet). Top five:
     gene–disease validity (GenCC / ClinGen / PanelApp), «drugs that may worsen this disease» (drugs-to-avoid
     lists, OnSIDES), OREVID-bench as an open leaderboard, drug-target MR with pQTL, full polypharmacology (ChEMBL
     bioactivities, IUPHAR, Repurposing Hub). Each one is registered in `docs/IMPROVEMENT_PLAN.md` before running.
     **Done on 23-10:** item 1 (G1, GenCC) not adopted (P54); item 2 (D1, «may worsen») not released (P56); item 3
     (leaderboard) submission route ready, to announce; item 8 (R3, infections) rejected (P57); item 5 (P1, off-targets) gate failed (P59);
     item 4 run as M1, not validated but eQTL promising (P58), confirmation M1b registered (next Open Targets release). The curated drugs-to-avoid lists (porphyria,
     Brugada, long QT, G6PD, myasthenia) were left out of D1 and still need their licences checked.
2. Shared genes (P38): the line works as a selection of drugs used in comparable diseases, not as biology. The
   three pre-registered replacements failed (P46); pathway overlap came closest and would need its own null
   (permuting pathway sets) in a new pre-registered test.
3. Biomarker table: applied on 14-10 (P41); Gram-stain and class rules rejected (`docs/BIOMARKERS.md`). New rows
   go through `py -3 -m evaluation.biomarker_check` and `py -3 -m web.build --patch` as before.
4. Model: production stays (P33). Optional: a pre-specified test of the LightGBM + logistic ensemble on new uses.
5. Release v1.2.0: done 21-10 (zip attached, Zenodo checked). Next release: same steps, with `gh` from this PC.
6. ORCID record: done (preprint added by hand; both Zenodo concept DOIs added automatically by DataCite, with their versions; website links and keywords filled in).
7. Collect expert feedback from the website (GitHub issues) as new validation labels.
8. Open problems: drugs with no prior indication (Precision@K 0–2 %); wrong gene–disease
   associations and comorbidities that read as shared biology (lupus–endocarditis, RA–Graves).
9. **Corrections from a review of the visited pages (22-10, work PC; nothing changed on the website).** *State on 23-10:* belimumab trials fixed (display); hub genes removed (R1b) but the
   insulin / paclitaxel examples remain; R2 (pathogen class) rejected; the approval errors wait for N4's second
   version (item 1b). The eight
   disease pages visitors opened (GoatCounter) were read from the published `gh-pages` data and checked by hand:
   candidiasis (35873, also oral 83958 and vulvovaginal 83986), multiple sclerosis (37722; GoatCounter shows it
   with the home-page title), angiosarcoma (33713), systemic sclerosis (33225), Angelman syndrome (29997),
   Castleman disease (32631), Rosai-Dorfman disease (33528), POEMS syndrome (33287). Mostly sensible (angiosarcoma
   is the best example: propranolol first, with trials and papers). To do from the home PC; rule changes follow the
   usual validation (DECISIONS «Rules»), data fixes and display-only changes are labelled as such:
   - **Approval classifier (`sources/ot_approvals.py`), false «unconfirmed»** (→ plan N4): ublituximab for MS (FDA-approved
     12-2022), butoconazole and terconazole for candidiasis (FDA-approved for vulvovaginal candidiasis). The page
     says «do not treat them as treatments»: wrong for these. Check why a single-drug label was not found.
   - **False «approved»** (→ plan N4): griseofulvin for candidiasis (Open Targets; its label says it is *not* effective against
     Candida: a negation read as an indication); benzoic acid for systemic sclerosis (DrugBank/PrimeKG, probably a
     combination product); olaratumab shown as approved (withdrawn 2019; appears as an angiosarcoma extension);
     zinc oxide as a cutaneous-candidiasis drug (comes from a miconazole/zinc oxide combination).
   - **Inconsistency:** systemic sclerosis lists belimumab among phase 3 trials, but its candidate row says
     «trials: 0». Check how `n_trials` and the trials section are computed (exact disease vs descendants, sources).
   - **Shared-genes candidates from unrelated diseases:** MS gets insulin glargine / lispro (via type 1 diabetes),
     T-cell lymphoma drugs (forodesine, pralatrexate, romidepsin, mogamulizumab) and mesalazine; systemic sclerosis
     gets theophylline and pirbuterol (asthma); Castleman (only 3 genes: IL6, JAK1, NOTCH1) gets paclitaxel via
     ovarian cancers. Candidate rules to pre-register and test: a minimum disease gene-set size for the line;
     requiring the source disease to share more than the generic immune genes. Until then the page's caveat stands.
   - **Infectious diseases:** extensions through a parent term mix pathogens (vulvovaginal candidiasis gets
     metronidazole, tinidazole, secnidazole and sulfonamides via «vulvovaginitis»; antibiotics even favour
     candidiasis); the «targets» section shows human targets (glucocorticoid receptor, tubulins) that make no
     sense for a pathogen. Options: restrict parent-term extensions to the same pathogen class (antifungal /
     antibacterial / antiviral / antiparasitic, by ATC), and hide or relabel the targets section for infections.
     The earlier filter «no anti-infectives in non-infectious diseases» failed validation; this is a different
     rule and needs its own test.
   - **Safety knowledge missing:** in Angelman syndrome carbamazepine, phenytoin and vigabatrin are reported to
     aggravate seizures, yet they appear without a warning (vigabatrin is the second candidate). Eculizumab reaches
     MS through neuromyelitis optica, a distinct disease where drugs do not transfer. Consider a curated
     «known to worsen» list (with sources) for the risk column; display only, labelled.
   - **Gaps:** POEMS syndrome shows nothing (no genes, no link to plasma-cell neoplasms, where its real treatments
     come from); chronic mucocutaneous candidiasis shows nothing although azoles are used.

## Rebuild order (from scratch)

```
bash build_all.sh          # downloads, sources, prepare.py, approvals, targets, predictor
py -3 -m pytest tests      # invariants
```

Details and individual steps: README. Any change in `sources/*` requires `prepare.py` again.

## Results to remember

- **Popularity baseline** (rank drugs by number of indications, ignoring the disease) is strong
  (zero-shot Recall@100 0.358, close to TxGNN's 0.412): every claim must be compared with it.
- Mechanistic evidence alone (drug acts on a disease gene) hits 1.8–3.4 %, like no evidence.
- Direct extensions (indication in an ontology neighbour) are largely rediscovery: 50–59 % when
  hiding treatments, 13–25 % on hard diseases, 12.6 % on unseen approvals.
- Validation labels change OREVID by −0.005 to +0.027; degenerate TxGNN diseases are few (8/335, 3/345).

### Things tried that do NOT work (do not repeat)

- CTD direction comes out inverted; PubTator and expression direction are null; IMPC always says
  «activate». CTD as features adds nothing (removed, P20).
- Direction as a metapath for finding candidates does not discriminate.
- Open Targets «affected_pathway»: identical 704-gene blocks for different diseases. Out.
- Open Targets «known_drug» and literature «treats» are the answer: never as features.
- GWAS+QTL direction: suggestive but not conclusive; in the graph as `dir_gwas`, not scored.
- Chemical structure features and drug combinations do not help.
- Filters suggested by reviewers (target must touch the shared genes; no anti-infectives in
  non-infectious diseases) failed validation; a three-level grading did not replicate.

### Data pitfalls

- Open Targets 26.09 merges multiple sclerosis (MONDO_0005301) into a measurement term
  (EFO_0803536): use 26.06. Always check `obsoleteTerms` before saying a term is missing. On 18-10-2026 David
  Ochoa answered #4573 that they will keep the disease and the measurement apart, prototype the fix and roll it
  out in **26.12**. Another user (madaraviv) listed in that issue 92 MONDO ids merged into an EFO id in 26.09
  (e.g. MASLD into «non-alcoholic fatty liver», aortic valve stenosis, influenza, Chagas disease, peripheral
  neuropathy, Castleman disease). Before moving to 26.12: check that MONDO_0005301 is back as a disease, and that
  those 92 ids map to the same graph diseases as in 26.06 (`sources.ids.diseases()` resolves merges through
  `obsoleteTerms`; compare the mapping and the number of positives of the external exam).
- Open Targets approvals: some come from multi-drug labels (lincomycin–MS) or abbreviations
  («ad» = ADHD read as Alzheimer's); `sources/ot_approvals.py` classifies them.
- In 26.06, `clinical_report` has no `origin` (the `type` field gives the source).
- CTD's InChIKey column is empty; chemicals are linked by name.
- Dataverse, CTD and NCBI return 403 without a User-Agent.
- Use `py -3` (not `python`) on Windows. Browsers cache `app.js`: bump `?v=N` in `index.html`.

## External context

- Every Cure / MATRIX (github.com/everycure-org/matrix): temporal validation, off-label, failed
  trials as negatives. No popularity baseline found there.
- TxGNN (Nature Medicine 2024): GNN over PrimeKG; the direct comparison (same graph).
- Issues reported to Open Targets: #4573 (multiple sclerosis merged in 26.09) and approvals
  derived from multi-drug labels and abbreviations.
