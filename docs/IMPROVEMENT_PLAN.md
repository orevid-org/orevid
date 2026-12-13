# Improvement plan: more useful and more credible predictions (written 14-10-2026, before any result)

This plan fixes, before running anything, what will be built, how it will be evaluated and which result
decides each change. Its git commit date is the registration date; any deviation will be reported as such
(same practice as `docs/PROSPECTIVE_PLAN.md`). Everything here needs `data/` and runs on the home PC.

Starting point (see STATUS «Results to remember», DECISIONS P27–P40): the ranking model does most of the
work (top 25 without rules 4.2 % on the external exam; rules without the model 1.0 %); direct extensions are
largely rediscovery; shared genes do not beat a permutation null (P38); mechanistic evidence alone is like no
evidence; drugs with no prior indication are not found (Precision@K 0–2 %); and the external exam measures
mostly old approvals missing from PrimeKG, not discovery.

| # | Work | Why | Effort | Order |
|---|---|---|---|---|
| I1 | Temporal validation | answers «does it find new uses?», the main open question of reviewers | medium | 1 |
| I2 | Calibrated probability per candidate | turns a score into «X in 100 similar candidates became real uses» | low–medium | 2 (needs I1) |
| I3 | Practical repurposing information | generic / patent status, route, «already studied?», «underexplored» flag | low | 1 (independent) |
| I4 | Expression-signature reversal (LINCS L1000) | an independent signal for drugs with no prior indication | high, uncertain | 4 |
| I5 | Knowledge-graph embedding baselines | completes the comparison asked for by the review | medium (GPU) | 3 |
| I6 | A replacement for shared genes that beats the null | a «biological» evidence line that really is one | medium, uncertain | 4 |

General rules (as in DECISIONS «Rules»): criteria fixed here before running; every result reported, including
null ones; intervals by disease-level bootstrap (`benchmark/cluster_ci.py`, `evaluation/evidence_ci.py`);
nothing reaches the website without passing its rule, except items marked «display only».

---

## I1. Temporal validation

**Question.** Trained only on what was known before a cutoff year, does OREVID rank the drug–disease pairs
that reached phase 3 or approval after that year above the popularity baseline and above the other drugs?

**Dates available.** `data/prep/attributes.parquet`, relation `clinical`: highest phase per pair
(`display_relation`: approved / phase 3 / 2 / 1) and `year` = first trial start (`sources/opentargets.py`
`clinical()`); relation `ot_assoc`: first year with evidence per gene–disease association. PrimeKG edges
(indications from DrugBank, DisGeNET associations…) are undated.

**Cutoffs.** Development cutoff **C1 = 2012** (anything tuned is tuned here only); confirmatory cutoff
**C2 = 2015** (reported once, never used to choose). Outcome window: from the cutoff to the Open Targets
26.06 data.

**Training graph at cutoff C.**
1. Remove every drug–disease edge (indication, contraindication, off-label, clinical) whose pair has a dated
   Open Targets clinical record with first year ≥ C and no dated record before C.
2. Remove Open Targets gene–disease associations whose first evidence year is ≥ C.
3. PrimeKG edges without a date stay (they cannot be dated). Report the share of PrimeKG indications that
   have no Open Targets date, as the size of the residual leakage.

**Positives (primary endpoint).** Pairs whose highest phase is 3 or approved, with first trial year ≥ C, no
dated clinical record before C, and no PrimeKG drug–disease edge for the pair. **Secondary:** confirmed
approvals only (`sources/ot_approvals.py`, single-drug label or agency report); and phase ≥ 2.
**Candidates:** all drugs except those with any drug–disease relation to the disease dated before C or in
PrimeKG. Pairs without any year are excluded from positives and counted.

**Models.** OREVID production configuration (`extra_no_ctd`, 5 masked rounds, LambdaRank) retrained on the
cutoff graph; popularity baseline computed on the cutoff graph; logistic regression without popularity.
Sensitivity: the same with `extra_no_ot` (no Open Targets features), which removes the dated-but-imperfect
literature component. TxGNN is optional (one run per cutoff if time allows).

**Metrics.** Recall@100 per disease and the hit rate of the top 25 by website section (website rules applied
on the cutoff graph), each with disease-level 95 % intervals; non-obvious subset (no indication within two
ontology steps before C).

**Decision rules.**
- The preprint may say «OREVID ranks later phase 3 / approved uses above the popularity baseline» only if
  the paired per-disease difference has a 95 % interval excluding 0 at C2. Otherwise it says the opposite.
- Any model change aimed at new uses (features, objective, ensemble — e.g. the LightGBM + logistic ensemble of
  P33) is chosen on C1 and adopted only if, at C2, its paired improvement in Recall@100 has a 95 % interval
  excluding 0 and zero-shot Recall@100 does not fall by more than 0.02.

**Implementation.** New `evaluation/temporal.py` (masking function analogous to `split_edges` returning the
0/1/2 label array; reuse `masked_rows`, `fit_ranker`, `score_paths`); outputs `docs/TEMPORAL.md` and
`data/eval/temporal_C{year}.npz`; disease-level intervals with the code of `benchmark/cluster_ci.py`.

**Preprint.** New Results subsection «Temporal validation»; replaces «the external exam is not prospective»
in Limitations by what the temporal test shows and what it still cannot (undated PrimeKG edges).

---

## I2. Calibrated probability per candidate

**Goal.** Next to each candidate, an estimate such as «about 6 in 100 candidates like this reached phase 3
or approval within ~10 years», with an interval, instead of a section-wide hit rate.

**Unit and features.** Every pair in the top 25 of a disease (shown or hidden). Features fixed now: website
section (extension / shared genes / hidden), rank bucket (1–5, 6–10, 11–25), disease gene-set size bin
(< 100, 100–499, ≥ 500), hard flag (near-identical neighbour), ≥ 3 specific shared genes.

**Fit and test.** Logistic regression on those features (no interactions), fitted on the C1 temporal set
(outcome: primary endpoint of I1); evaluated on C2: Brier score, log loss, calibration intercept and slope,
reliability diagram, all with disease-level bootstrap. **Baseline:** the section-only rates the website shows
today.

**Decision rule.** Shown on the website only if, at C2, the Brier score is at least 5 % (relative) better than
the section-only baseline and the calibration slope is within 0.8–1.25. The text states the horizon (≈ 11
years for C2) and that approval is a slow, lower-bound outcome. Otherwise the website keeps section rates.

**Implementation.** `evaluation/calibration.py` → `docs/CALIBRATION.md` and a small coefficients file used by
`web/build.py`.

---

## I3. Practical repurposing information (display only)

Does not change the ranking; validated by spot checks, not by hit rates (DECISIONS rule 3 applies: anything
uncertain is labelled as such on the page).

1. **Generic and exclusivity status.** Sources: FDA Orange Book (products, patents, exclusivity files:
   ANDA product present = generic in the US; latest patent / exclusivity expiry), FDA Purple Book
   (biologics, biosimilars), EMA medicines table (generic / biosimilar flags). Matched to graph drugs by
   active ingredient through `evaluation.twins.active_moiety` / `drug_family` and DrugBank synonyms.
   Fields: `generic_us`, `generic_eu`, `biosimilar`, `exclusivity_until`, `routes`. Check: match rate per
   source and a manual check of 50 random drugs against the source pages, written to `docs/PRACTICAL.md`.
   Check the reuse terms of each source before publishing (attribution on the legal page).
2. **«Already studied?».** Per shown pair: number of trials for the pair (Open Targets clinical, any phase,
   with the latest phase) and number of PubTator3 papers co-mentioning drug and disease (already in
   `attributes.parquet` as `pubtator_drug_disease`).
3. **«Underexplored» flag**, thresholds fixed now: shown candidate or extension with **0 trials** for the pair
   and **≤ 2 co-mention papers**. Exploratory analysis (labelled as such, outside the pre-registered
   prospective plan): outcome rates of flagged vs unflagged shown pairs at the 12- and 24-month checks.
4. Website: columns «Generic», «Studied» and a filter «underexplored / generic available»; texts in three
   languages; CSV export includes the fields.

---

## I4. Expression-signature reversal (LINCS L1000)

**Idea.** Drugs whose induced expression profile is the reverse of the disease's profile (Connectivity Map
logic). Independent of known indications, so it can reach drugs with no prior use.

**Data.** LINCS L1000 consensus signatures (GEO GSE92742 and GSE70138, level 5, or the clue.io consensus
signatures); disease signatures from CREEDS (manual and automatic, mapped to MONDO via DOID/UMLS) and, if
needed, GEO disease-vs-control series. Drugs matched to the graph by InChIKey / name. Report coverage
(drugs × diseases with both signatures) before any evaluation.

**Score.** Weighted connectivity (signed overlap of the top/bottom 150 genes), the reversal score per
drug–disease pair.

**Evaluation and rule (fixed now).** (a) Standalone, on drugs with no prior indication (novelty scenario C of
OREVID-bench, and the temporal I1 set): Recall@100 and Precision@K against random and against the current
exploratory list. (b) As an added feature in the LambdaRank model: adopted only if Recall@100 on the
no-prior-use subset improves with a 95 % interval excluding 0 on **both** the benchmark and the areas, and
overall zero-shot Recall@100 does not fall by more than 0.01. Otherwise documented as a negative result.

---

## I5. Knowledge-graph embedding baselines

**Models.** TransE, ComplEx and RotatE (PyKEEN), trained on each split's PrimeKG training edges (the same
graph TxGNN sees), scoring (drug, indication, disease). Hyperparameters: PyKEEN defaults plus a small grid
fixed now (embedding dim 128/256, learning rate 1e-3/1e-2, 100 epochs, negative sampler «basic»), chosen on
zero-shot seed 1 only, then run unchanged on seeds 2–5, the nine areas and the external exam.

**Use.** Predictions exported in OREVID-bench format (`benchmark/predictions/<model>/`), evaluated with
`bench.py` and `cluster_ci.py`; added to the leaderboard and to the preprint's Table 1. An OREVID + embedding
ensemble follows the P33 rule (selection on seeds 1–2, confirmation on seeds 3–5, areas and external).

---

## I6. A shared-biology line that beats the null

Candidates, fixed now: (a) **pathway overlap**: indicated for a disease whose genes are enriched in the same
Reactome pathways (hypergeometric over pathways, not genes); (b) **specificity-weighted gene overlap**
(inverse-document-frequency weights, genes in many diseases count less); (c) **genetic-only genes** (Open
Targets genetic association and somatic mutation evidence only).

**Rule.** A candidate line replaces «shared genes» only if, on the external exam, (1) its hit rate is above
the 99th percentile of the degree-preserving permutation null of `evaluation/evidence_ci.py`, (2) its hit
rate is not below the current 4.3 % beyond the interval, and (3) on the benchmark and areas it is not lower
than the current line. Selection among (a)–(c) on the benchmark only; confirmation on the external exam and
on the temporal C2 set. If none passes, the website keeps today's wording (P38).

---

## Next candidates (noted 22-10-2026, NOT registered)

Ideas from the survey of biomedical knowledge graphs by R. Haas
(https://github.com/robert-haas/awesome-biomedical-knowledge-graphs), checked against the sources OREVID already
uses and the rules in STATUS. **Nothing here is registered:** each item gets its own section with fixed criteria,
committed before any run (as I1–I6), and only then is evaluated. Most graphs in that survey were set aside:
Hetionet, DRKG, RTX-KG2, ROBOKOP, SPOKE, the Translator, SemMedDB, INDRA and Implicitome carry literature
«treats» edges (the answer, never a feature); Reactome is already tested (I6, P46); Monarch's curated
gene–disease links (OMIM, Orphanet) already reach the graph through Open Targets' genetic associations.

| # | Work | Why |
|---|---|---|
| N1 | **DrugMechDB** as an evaluation set for the evidence shown | first direct measure of whether the evidence paths the website shows resemble real mechanisms (the weak point P38 left) |
| N2 | **Network proximity** (drug targets ↔ disease module), with **NeDRex** as an external reference | a signal independent of known indications, aimed at drugs with no prior use |
| N3 | **Bioteque** embeddings restricted to sources without drug–disease edges | the same target, from a resource built on 150 sources |
| N4 | **Drug status audit** against current regulatory sources (data quality, display only) | the review of 22-10 (STATUS, next steps 9) found wrong «approved» and «unconfirmed» labels and a withdrawn drug shown as approved |

**N1. DrugMechDB** (https://github.com/SuLab/DrugMechDB, CC0; curated drug → target → … → disease paths for
indications sampled from DrugCentral, written from DrugBank, Wikipedia and the literature). Use it **only for
evaluation**: it encodes indications, so it never enters the features or the training labels. Question: for the
pairs it covers, do the paths OREVID shows (target genes, shared genes, pathways) contain the genes / proteins
of the curated mechanism more often than a matched null (random paths of the same length and degree)? To fix at
registration: identifier mapping to the graph and its coverage (report before any result), the overlap measure,
the null, and what the Method page may say depending on the outcome.

**N2. Network proximity and NeDRex** (https://github.com/repotrial/nedrexapi_v2d). Proximity as in network
medicine: mean shortest distance from a drug's targets to the disease's genes in the STRING / PrimeKG
protein network, z-scored against degree-matched random gene sets. Two uses: (a) a standalone score and an
added LambdaRank feature on the no-prior-use subset (novelty scenario C and the temporal I1 set), with an
adoption rule like I4; (b) NeDRex's own ranking (closeness / TrustRank over its disease modules) run on
OREVID-bench as an external baseline, if its API can be restricted to each split's training data. To fix at
registration: which disease genes (all, genetic only), the network and threshold, the number of random sets,
how NeDRex's data are kept free of the test drug–disease edges (if they cannot be, it is reported as not
comparable and not run).

**N3. Bioteque** (IRB Barcelona, https://bioteque.irbbarcelona.org; Fernández-Torras et al., Nat Commun 2022).
Precomputed node embeddings from 150 sources. Only metapaths without any drug–disease or indication edge
(e.g. compound–target, gene–gene, gene–pathway) may be used; the list is fixed at registration and checked
against Bioteque's metapath descriptions. Use: drug–drug and drug–disease-gene similarity as features, with
the I4 adoption rule. To fix at registration: the metapaths and how drugs and genes are matched.

*Terms, from Patrick Aloy (e-mail of 22-10-2026):* the embeddings may be used provided the Bioteque article is cited
and the embeddings are not modified; no other restriction. Computing similarities from them leaves them unmodified;
OREVID-bench will not redistribute them (users download them from Bioteque; the code documents how). He also
pointed to **BQsupports** (https://bqsupports.irbbarcelona.org; since 11-11-2026 at https://bioteque.irbbarcelona.org/bqsupports; Bioinformatics 2023,
doi:10.1093/bioinformatics/btad581), which, given a set of pairs (e.g. drug–gene interactions), finds the
metapaths / embeddings that best explain them. It may be used to choose the metapaths **only with pairs that are
not drug–disease** (e.g. drug–target interactions) or with training pairs of the development split, never with
test indications; the choice is fixed before the evaluation. On 22-10 the IRB websites (Bioteque, BQsupports) were
offline (access cut by UB/PCB for security reasons); the download waits until they are back.

**N4. Drug status audit** (added 22-10-2026). Not a model change: it fixes what the website says about each drug
and about each «approved» pair, so it is validated by manual checks, not by hit rates (like I3).

*Where the errors found on 22-10 come from* (STATUS, next steps 9):
- **Extraction errors upstream:** griseofulvin «approved» for candidiasis comes from Open Targets / ChEMBL label
  mining, which read «not effective against … candidiasis» as an indication (negation); zinc oxide for candidiasis
  comes from a PrimeKG indication of the miconazole / zinc oxide combination given to each ingredient (as lincomycin
  for MS); benzoic acid for systemic sclerosis is probably a name-mapping error for potassium *aminobenzoate*.
- **Our classifier too strict:** ublituximab (MS), butoconazole and terconazole (candidiasis) are approved and
  Open Targets has them right; `sources/ot_approvals.py` marks them «unconfirmed», probably because the labels use
  acronyms (RMS, VVC) and the rule rejects acronyms of ≤ 3 letters (written for the PMDA «ad» = ADHD error).
- **Outdated status:** olaratumab shown as approved (withdrawn 2019); PrimeKG's drug status comes from DrugBank
  (~2021) and does not record withdrawals well; newer approvals are missing.
- Check also the website label «Approved (DrugBank)» for PrimeKG indications: PrimeKG takes drug–disease edges
  mainly from DrugCentral; correct the label if so.

*Sources.* Already downloaded for I3 (`data/raw/practical/`): FDA Orange Book (marketing status, discontinued
products), FDA Purple Book (licensed / discontinued biologics), EMA medicines table (authorised / withdrawn /
refused / suspended, and the therapeutic indication text). To add: **DrugCentral** (current dump; FDA / EMA / PMDA
approvals with dates, label indications mapped to disease codes; CC BY-SA 4.0: check the licence terms before
publishing derived fields) and **current FDA labels** (DailyMed / openFDA «indications and usage» section).
Optional: AEMPS CIMA (Spain).

*What to build.*
1. Per drug shown on the website: current US and EU status (marketed, discontinued, withdrawn with year and,
   when given, reason; authorised / withdrawn / refused / suspended in the EU), with the source and download date.
2. Per «approved» pair: confirmed if a current FDA label or the EMA indication text names the disease (or a
   synonym, via the graph's disease names and the MONDO / UMLS cross-references), **and** the sentence is not
   negated («not effective», «not indicated», «has not been established»). Otherwise flagged «not found in a
   current label».
3. With 2 in place, revisit `ot_approvals.py`: accept a short acronym when a current label confirms the full
   disease name; reject label mentions that are negated.
4. Combination products: an indication that only a combination product carries is shown on the combination,
   not on each ingredient.

*Checks before release (fixed now).* Report the match rate of each source (all drugs, approved drugs). Manual
check of 50 random «approved» pairs and of 50 random pairs that change category (confirmed ↔ flagged) against the
source pages, written to a new `docs/DRUG_STATUS.md`; the release goes ahead only if ≤ 5 % of the checked pairs are
wrong after the change and none of the cases of 22-10 remains wrong. The validated definitions used in the
evaluations (PrimeKG indications) do not change; if the audit removes PrimeKG indications, the effect on the
benchmark is reported, not silently applied.

All four need `data/` and run on the home PC.

---

## Registered 22-10-2026, before any run: R1, R2, N1, N2 (and the state of N3, N4)

Written and pushed before running any of them (the commit time is the proof). Unless said otherwise the test unit
is the one of `evaluation/evidence_ci.py`: the 25 highest-ranked candidates per test disease, sections «direct
extensions», «shared genes» and «hidden»; benchmark = zero-shot seeds 1–5, areas = nine areas (seed 1), external =
Open Targets approvals absent from PrimeKG (training split zero-shot seed 1); 95 % intervals resample diseases.
The **P29 rule** reused below: a filter that removes a subset from a shown section is adopted only if the removed
candidates hit < 5 % on both the benchmark and the areas.

**R1. Shared-genes candidates from unrelated diseases** (STATUS, next steps 9: insulin for MS through type 1
diabetes, paclitaxel for Castleman disease through ovarian cancers). Two variants, fixed now:
- **R1a, small gene sets:** the shared-genes line does not apply to a test disease with fewer than 10 associated
  genes (production gene sets, `GENES_EXTRA`); its shared-genes candidates become hidden.
- **R1b, hub genes:** genes associated with ≥ 500 diseases in the training graph do not count; the line needs ≥ 3
  shared non-hub genes and the hypergeometric p < 10⁻⁵ recomputed over the non-hub genes with at least one disease.
Each variant is adopted if (i) it meets the P29 rule and (ii) on the external exam the removed candidates hit no more
than the candidates the section keeps. If both pass, both are applied together only if the combination also passes;
otherwise the one that removes more candidates. Reported in `docs/R1_R2.md`.

**R2. Infectious diseases: anti-infectives of the wrong pathogen class.** Disease class from the ontology ancestors
(`sources/hierarchy.py`), by the MONDO labels «bacterial infectious disease», «fungal infectious disease», «viral
infectious disease» and «parasitic infection» (a label not found in the graph is reported); a disease with more than
one class is left alone. Drug classes from the DrugBank ATC texts (`atc_1`–`atc_4`, lower case): antibacterial
(«antibacterial», «antibiotic», «antimycobacterial»), antifungal («antimycotic», «antifungal»), antiviral («antiviral»),
antiparasitic («antiprotozoal», «anthelmintic», «antimalarial», «ectoparasiticide»); a drug belongs to every class
its texts name (so fluconazole, listed with an antibacterial combination, stays in the antifungal class). Rule: in
a disease of one class, a direct-extension or shared-genes candidate that belongs to some anti-infective class but
not to the disease's class becomes hidden; other drugs are untouched. Adopted only if (i) it meets the P29 rule (a set
with fewer than 20 removed candidates counts as uninformative, and then the external exam must also show the
removed candidates below 5 %), and (ii) as the biomarker rule (P37), **no removed pair is an approved indication**
of that disease in the full graph (PrimeKG indication or confirmed Open Targets approval); the removed pairs are
listed for a manual check. Expected conflict, stated now: trimethoprim–sulfamethoxazole for pneumocystosis
(*Pneumocystis* is a fungus); if it or any other approved pair is removed, the rule is rejected, as the Gram-stain
rule was. Display only, independent of the rule: for diseases of one infection class, the «targets» section says
that it lists human proteins.

**N1. DrugMechDB as an evaluation of the shared-genes evidence** (`indication_paths.json`, CC0, from
github.com/SuLab/DrugMechDB). Mapping: drugs by DrugBank id, diseases MESH → MONDO (SSSOM exact matches) → graph
node, proteins UniProt → gene (HGNC); coverage reported before any result. For each covered pair: the mechanism
genes *M* = proteins of the curated path except the drug's direct targets (the nodes linked to the drug in the
path); the evidence genes *S* = the disease's genes shared with the diseases where the drug is indicated (the disease
itself and its twins excluded) under the production rule (≥ 3 genes, p < 10⁻⁵, `GENES_EXTRA`), i.e. what the
shared-genes line would show. Pairs with empty *M* or *S* are counted and left out. Observed: the share of pairs with
*S* ∩ *M* ≠ ∅. Null: for each pair, |*S*| genes drawn at random from the same disease's genes, 1,000 draws; the
pooled share per draw gives the null distribution. Outcome: if the observed share is above the null's 99th
percentile, the Method page may say that the shared genes overlap curated mechanisms more than random genes of the
same disease; otherwise the P38 wording stays. Reported in `docs/DRUGMECHDB.md`.

**N2. Network proximity** (Guney et al. 2016 closest distance). Network: PrimeKG `protein_protein` ∪ STRING (score ≥
700) among genes. Disease genes: `GENES_EXTRA` of the training graph in the network (diseases with < 5 such genes get
no score). Drug targets: `drug_protein:target` in the network. Score: mean over the drug's targets of the shortest
distance to any disease gene, z-scored against **50** random disease gene sets of the same size and degree
distribution (genes binned by degree, ~100 genes per bin; 50 instead of 1,000 for compute); proximity = −z.
Drugs without a target in the network get the lowest score. (a) Standalone, as I4: benchmark scenario C (positives
without a training indication; the other positives removed from the candidates) and the temporal 2015 set (primary
positives of drugs with no indication at the cutoff), candidates restricted to drugs with a target in the network;
Recall@100 and Precision@K against random (100 / candidates) and against OREVID's ranking of the same candidates.
(b) As a LambdaRank feature: run only if (a) is above random on both the benchmark and the temporal set; adopted only
if Recall@100 on the no-prior-use subset improves with a 95 % interval excluding 0 on both the benchmark and the
areas, and overall zero-shot Recall@100 does not fall by more than 0.01. **NeDRex:** its knowledge base includes
drug–indication edges (DrugBank, DrugCentral); if its API cannot exclude them per split, it is reported as not
comparable and not run. Reported in `docs/PROXIMITY.md`.

**N3. Bioteque:** the IRB websites were still offline on 22-10 at night (no download possible): not run tonight.

**N4. Drug status audit:** registered above (sources, what to build, checks before release). Tonight: as much as
the sources allow; the release gate (≤ 5 % wrong in the two manual checks of 50 pairs, none of the 22-10 cases
still wrong) applies before anything reaches the website.

*Added 23-10-2026, after the first run (P53, not released), before any second run.* The second version follows
`docs/DRUG_STATUS.md` («What a second version needs»): disease matching with MONDO / UMLS synonyms, plurals and all
descendants of the label term; only indication sentences, with qualifiers such as the diabetes type; drugs matched by
UNII / RxNorm ingredient. Release in parts, each with its own check and the same gate (≤ 5 % wrong, none of the
22-10 cases wrong): first (a) «negated» pairs (all 62 reviewed), (b) withdrawn / revoked / refused EU medicines and
discontinued-only US drugs, (c) «unconfirmed» Open Targets approvals that a current label confirms (ublituximab,
butoconazole, terconazole); the full «not found in a current label» flag only after its own check. **The check is
done against the source pages**, by a person or by an agent that opens them and quotes the sentence it relies on,
with the URL kept for every verdict; a check from memory, without the pages, does not count (the first run's did not).

---

## Registered 23-10-2026, before any run: G1 (curated gene–disease validity, roadmap item 1)

Written on the work PC and pushed before any GenCC file was downloaded or any number computed (the commit time is the
proof). To run on the home PC. Same test unit, sets, intervals and P29 rule as «Registered 22-10-2026» above; the
production rule today is the one after R1b (P48: hub genes, ≥ 500 diseases, do not count).

**Question.** Does restricting the shared-genes line to gene–disease links that curators have classified as valid
remove wrong candidates without losing right ones?

**Source.** GenCC (https://thegencc.org), the submissions file (`gencc-submissions.tsv`), downloaded once into
`data/raw/gencc/` with a `VERSION` file (download date, file size, licence text as published on the site). GenCC
already gathers ClinGen, Genomics England PanelApp, Orphanet, Gene2Phenotype and other submitters, so ClinGen and
PanelApp are not downloaded separately. If the licence does not allow publishing derived fields, the rule may still
be evaluated and applied, but no GenCC classification is shown on the website.

**Mapping, fixed now.**
- Genes: GenCC `gene_curie` (HGNC) → NCBI Gene through the HGNC file already in `data/raw/hgnc/` (graph genes are NCBI
  keys, `sources/ids.py`).
- Diseases: GenCC `disease_curie` when it is MONDO → the graph disease node whose MONDO group contains it
  (`sources.ids.primekg_keys`); OMIM / Orphanet curies → MONDO through `sources.ids.xref_to_mondo()`. No propagation to
  ancestors or descendants.
- Classification per (gene, disease) pair, over all its submissions:
  **supported** = at least one Definitive, Strong or Moderate, and no ClinGen submission Disputed or Refuted;
  **contradicted** = no Definitive / Strong / Moderate and at least one Disputed, Refuted or «No Known Disease
  Relationship»; **limited** = everything else (Limited, Animal model only, Supportive).
- A graph disease is **covered** if it has ≥ 3 supported genes after mapping.
- **Report before any result:** GenCC pairs read and mapped (genes, diseases), covered graph diseases, covered test
  diseases in the benchmark, areas and external exam, and how many of the graph's gene–disease edges are supported /
  limited / contradicted, by edge source (`disease_protein`, Open Targets genetic, animal, expression).

**Variants, fixed now** (they change only the shared-genes line, in the evaluation and on the website, as R1b; the
model's features and its ranking are not touched):
- **G1a, contradicted links out:** a gene–disease edge classified contradicted does not count for the line, for any
  disease.
- **G1b, curated genes for the test disease:** for a covered test disease, only its supported genes count on its side
  of the comparison (the other disease keeps its gene set); the hypergeometric test is recomputed with that gene set
  (same population N of non-hub genes with at least one disease, ≥ 3 shared genes, p < 10⁻⁵). Diseases not covered are
  unchanged.
- **G1c, curated genes on both sides:** as G1b, and the disease the candidate drug is indicated for also uses only
  its supported genes when that disease is covered.

**Decision rules, fixed now.** A variant changes the section in two ways: candidates **removed** (shared-genes
candidates that no longer qualify become hidden) and candidates **added** (hidden candidates that now qualify). It is
adopted only if all of these hold:
1. P29 rule on the removed candidates: they hit < 5 % on both the benchmark and the areas;
2. on the external exam the removed candidates hit no more than the candidates the section keeps;
3. if a set has ≥ 20 added candidates, their hit rate on that set is not below the current section's (production,
   after R1b) beyond the 95 % interval;
4. the section's hit rate after the change is not lower than today's on the external exam beyond the interval.

A set with fewer than 20 removed candidates is uninformative for rule 1; if both the benchmark and the areas are
uninformative, the external exam must show the removed candidates below 5 %, otherwise the variant is not adopted
(«not enough data» is reported as such). **Choice:** among the variants that pass, G1c if it passes, else G1b, else
G1a (the more curated, the better, if the data allow it); a combination of G1a with G1b or G1c is adopted only if
the combination itself passes. If none passes, the website keeps today's rule.

**Reported, not deciding:** the degree-preserving permutation null of `evaluation/evidence_ci.py` for the adopted
variant (does curation make the line beat the null, which P38 says it does not today?); the temporal C2 set (I1) with
the same table; and the pages reviewed on 22-10 (STATUS, next steps 9). Expected now, before running: GenCC covers
mostly Mendelian and rare diseases, so multiple sclerosis (insulin through type 1 diabetes) and Castleman disease
(paclitaxel through IL6, JAK1, NOTCH1) will probably not change; for those the roadmap's item 4 (drug-target MR) is
the better route.

**Display only, independent of the rule** (if the licence allows): on each disease page, the GenCC classification
next to the genes that have one, with a link to GenCC; a gene without one says nothing.

**Implementation.** `sources/gencc.py` (download, mapping, classification → `data/ext/gencc.parquet`) and
`evaluation/g1_gencc.py` (the variants, reusing `evaluation.evidence_ci`) → `docs/G1_GENCC.md`; decision in DECISIONS
P54; if adopted, the same rule in `web/build.py`, the Method page (three languages) and the README.

---

## Registered 23-10-2026, before any run: D1 (drugs that may worsen a disease; roadmap item 2)

Written on the home PC and pushed before OnSIDES is downloaded or any number computed.

**Question.** Can OREVID show, per disease, approved drugs that may **worsen** it, with a reason and a source, and are
those warnings right more often than a naive list?

**Sources.** (i) PrimeKG contraindications (`contraindication`, DrugBank) and the validated risk rule (P15:
contraindicated in more neighbouring or similar diseases than indicated, plus checkpoint inhibitors in immune
diseases); (ii) **OnSIDES** v3.2.1 (tatonetti-lab, adverse events extracted from current US / EU / UK / JP labels;
data CC BY 4.0, attribution by citing the paper), downloaded once into `data/raw/onsides/` with a `VERSION` file.
Curated drugs-to-avoid lists (porphyria, Brugada, long QT, G6PD, myasthenia gravis) are **not** part of D1: each has
its own terms; they get their own item after their licences are checked.

**Mapping, fixed now.** OnSIDES ingredients → graph drugs by RxNorm / name through the active moiety (as N4); OnSIDES
adverse-event terms (MedDRA) → graph diseases through MONDO cross-references to MedDRA or UMLS in
`data/raw/mondo/mondo.sssom.tsv`, exact matches only; if that file has none, by exact normalised name of the disease
or of its Open Targets exact synonyms. Report before any result: OnSIDES pairs read, drugs and terms mapped, graph
diseases reached.

**Signals, fixed now.** For a disease *d* and an approved drug *f*: **S1** the P15 risk rule (already on the website);
**S2** an adverse event of *f* in a current label (OnSIDES) maps to *d* or to a direct broader term of *d*; **S3** both.

**Test.** Diseases with ≥ 3 PrimeKG contraindications; for each, its own contraindication edges are hidden from the
signals (S1 uses other diseases' contraindications only; S2 uses labels, not PrimeKG). Positives: the hidden
contraindicated drugs. Candidates: approved drugs not indicated for *d*. Baseline: «contraindicated somewhere», drugs
ranked by the number of diseases they are contraindicated for, flagging as many drugs per disease as the signal does.
Diseases are split by node id parity into a development half (even) and a confirmation half (odd), the latter
reported once. Precision = share of flagged pairs that are hidden contraindications; disease-level bootstrap.

**Decision rule.** A signal is shown in the new section «May worsen this disease» only if, on the confirmation half,
its precision is above the baseline's with a 95 % interval of the difference excluding 0, and it flags at least 200
pairs. Then, before release, **a manual check of 50 random flagged pairs (not contraindications already in PrimeKG)
against the source pages** (the label section on DailyMed or the EMA product page, opened, URL and sentence kept):
released only if ≤ 5 % are wrong. Reported, not deciding: the Angelman syndrome page of the 22-10 review
(carbamazepine, phenytoin, vigabatrin), the share of flags explained by confounding by indication (the drug is
indicated for a neighbour of *d*), and recall of all PrimeKG contraindications.

**Display (if released).** A section per disease page listing the flagged drugs with the reason («contraindicated in
related diseases», «adverse event in the current label: …») and the source; never a score; research use only.
Implementation: `sources/onsides.py`, `evaluation/d1_worsen.py` → `docs/D1_WORSEN.md`; DECISIONS P56.

---

## Registered 23-10-2026, before any run: R3 (infections by pathogen class; roadmap item 8)

Written on the home PC and pushed before MONDO or ChEMBL is downloaded or any number computed. R2 (P49) failed for
two reasons this item removes: PrimeKG's ontology merges «bacterial» and «viral infectious disease», and the DrugBank
ATC *texts* mix classes (corticosteroids read as antibacterial through combination products).

**Disease class.** From the current MONDO release (`mondo.obo`, version recorded in `data/raw/mondo/VERSION`): the
MONDO ids each graph disease node carries (PrimeKG groups several), their `is_a` ancestors, and the classes
«bacterial infectious disease», «viral infectious disease», «fungal infectious disease» and «parasitic infection»
(ids reported; a label not found is reported). A node with more than one class, or none, is left alone.
Pneumocystosis (any disease whose name contains «pneumocyst») is left alone, stated now: *Pneumocystis* is a fungus
treated with antibacterial and antiparasitic drugs.

**Drug class.** From ATC **codes** in ChEMBL (`molecule.atc_classifications`, ChEMBL release recorded), mapped to
graph drugs through Open Targets' ChEMBL → DrugBank cross-references (`sources/ids.py`, salts and parents
included). Classes by code prefix, nothing else: antibacterial J01, J04; antifungal J02, D01; antiviral J05, D06BB,
S01AD; antiparasitic P01, P02, P03. Combination and mixed groups (A07A, G01, D06A, S01A except S01AD, D07C, S01C …)
give no class. A drug belongs to every class its codes give.

**Which classes count as wrong**, fixed now from standard practice (cross-class uses that are standard are allowed):
in a viral disease, antibacterial, antifungal and antiparasitic drugs; in a bacterial disease, antiviral and
antifungal drugs; in a fungal disease, antiviral and antibacterial drugs; in a parasitic disease, antiviral drugs
only (antibacterials such as doxycycline, clindamycin or metronidazole and antifungals such as amphotericin B are
standard there).

**Exemption.** A drug indicated for any disease of the same class in the graph the model sees (the training graph in
the evaluation, the full graph on the website) is never out of class (e.g. a sulfonamide with a fungal indication).

**Rule.** In a disease with one class, a direct-extension or shared-genes candidate that has an anti-infective class,
none of them the disease's, whose classes are all «wrong» for that disease class, and that is not exempt, becomes
hidden. Other drugs are untouched.

**Test and decision rule, the same as R2.** Same top 25, sections and sets as `evaluation/evidence_ci.py` (benchmark
seeds 1–5, nine areas, external exam). Adopted only if (i) the P29 rule holds (removed candidates hit < 5 % on the
benchmark and the areas; a set with fewer than 20 removed candidates counts as uninformative, and then the external
exam must also show the removed candidates below 5 %), and (ii) **no removed pair is an approved indication** of that
disease in the full graph (PrimeKG indication or confirmed Open Targets approval). Reported first: classes found,
drugs per class, test diseases per class; then every removed pair for a manual check. Expected conflicts, stated now:
sulfanilamide for vulvovaginal candidiasis (P49; exempt only if it has another fungal indication in the training
graph); any approved pair removed rejects the rule. If adopted, the website applies it with the full graph and the
Method page says so. Implementation: `sources/infections.py`, `evaluation/r3_infections.py` → `docs/R3_INFECTIONS.md`;
DECISIONS P57.

---

## Registered 23-10-2026, before any run: M1 (direction from protein QTL colocalisation; roadmap item 4, first step)

Written on the home PC and pushed before the colocalisation files are downloaded (one 100 MB part was opened to read
the columns: `betaRatioSignAverage` is ±1, the left side is always a GWAS, the method is COLOC with eCAVIAR).

**Question.** When a protein's genetically higher level goes with higher risk of a disease, do drugs that lower that
protein treat the disease more often than drugs that raise it (and the reverse)? This is the sign of a
single-instrument Mendelian randomisation, as Open Targets computes it; a full MR (several instruments, pleiotropy
tests) is a later step only if this one passes.

**Data, fixed now.** Open Targets 26.06 `colocalisation` (all 200 parts, streamed; only rows whose right side is a
`pqtl` or `eqtl` kept), `credible_set` light table (study, type, `isTransQtl`) and `study` (QTL gene, GWAS
`diseaseIds`). Kept: h4 ≥ 0.8, `betaRatioSignAverage` = ±1, **cis** QTL only. GWAS disease ids → graph disease nodes
by the Open Targets disease id of the graph node or its MONDO cross-reference (`sources/ids.py`), exact ids only, no
propagation. Per (gene, disease) the sign is kept only if all its colocalisations agree. Drug mechanisms: Open
Targets `drug_mechanism_of_action` (ChEMBL), drugs → graph by `sources/ids.py`; action types that **lower** the
target (inhibitor, antagonist, blocker, negative allosteric modulator, inverse agonist, degrader, antisense,
RNAi inhibitor, disrupting agent) or **raise** it (agonist, activator, positive allosteric modulator, opener,
stabiliser, partial agonist); others ignored. A drug with targets of both kinds for one (gene, disease) is dropped.

**Signal.** For (drug, disease): **agrees** if the drug lowers a target whose higher level raises the disease risk, or
raises one whose higher level lowers it; **opposes** otherwise. Primary: pQTL. Reported, not deciding: eQTL, and both.

**Test (a), deciding.** Positives: the drug's indications for that disease in the full graph (PrimeKG indication or
confirmed Open Targets approval). Statistic: indication rate among «agrees» pairs ÷ rate among «opposes» pairs,
95 % interval by resampling diseases. **Direction validated** only if the lower bound is > 1 and there are at least
30 indication pairs among the directed pairs. Reported: coverage first (genes, drugs, diseases, pairs, positives),
the same ratio on the Open Targets approvals absent from PrimeKG (the external exam's out-of-graph positives), and
per therapeutic area if ≥ 10 positives.

**Test (b), deciding for a risk warning.** Positives: PrimeKG contraindications. Statistic: contraindication rate
among «opposes» ÷ rate among «agrees», same interval and thresholds.

**What follows.** Nothing changes on the website from this item. If (a) passes, a display line («human genetics
agrees with the direction of this drug») and a model feature are registered separately (I4 rule); if (b) passes, a
risk warning is registered separately with the D1 release check. Implementation: `sources/coloc.py`,
`evaluation/m1_direction.py` → `docs/M1_DIRECTION.md`; DECISIONS P58.

---

## Registered 23-10-2026, before any run: P1 (measured off-targets; roadmap item 5)

Written on the home PC and pushed before any activity is downloaded (one ChEMBL API call was made to read the fields).

**Question.** Does a drug that measurably hits a disease's genes outside its known mechanism rank its new uses
better, above all for drugs with no prior use?

**Sources, fixed now.** (i) **ChEMBL 37** activities (web services) of every ChEMBL molecule that maps to a graph drug
(`sources/ids.py`, salts and parents included): `pchembl_value` ≥ 6, standard type IC50, Ki, Kd or EC50 (no HTS
«Potency»), no data-validity comment, target organism *Homo sapiens*, target type SINGLE PROTEIN, target → UniProt →
HGNC → graph gene. (ii) **IUPHAR / BPS Guide to Pharmacology** `interactions.csv` (version recorded): human targets,
ligands mapped through its ChEMBL ids, affinity (median of the reported range) ≥ 6. A drug's **off-targets** are its
measured targets minus the targets it already has in the graph (`drug_protein`). The Broad Repurposing Hub is not
used now (licence to check). Coverage reported first: drugs with an off-target, off-targets per drug, pairs.

**Feature.** For (drug, disease): log(1 + number of the disease's genes, in the split's training graph
(`GENES_EXTRA`), that are off-targets of the drug). It uses no drug–disease edge.

**(a) Gate.** Standalone, on the benchmark's no-prior-use positives (zero-shot seeds 1–5, scenario C of
`docs/NOVELTY.md`): Recall@100 of the feature (ties broken at random) against random ranking, difference with a
disease-level 95 % interval. (b) is run only if the interval excludes 0.

**(b) Decision rule, the same as N2 (P51).** The production rows and model with and without the column
(`evaluation/proximity_feature.py` pattern, paired by disease): adopted only if Recall@100 on the no-prior-use subset
improves with a 95 % interval excluding 0 on both the benchmark (zero-shot 1–5) and the areas, and overall zero-shot
Recall@100 does not fall by more than 0.01. If adopted: the temporal test (2015 cutoff) is reported before the
website model changes, and the licences (ChEMBL CC BY-SA 3.0, GtoPdb CC BY-SA 4.0) are added to the legal page;
only derived features are published. Implementation: `sources/offtargets.py`, `evaluation/p1_offtargets.py` →
`docs/P1_OFFTARGETS.md`; DECISIONS P59.

---

## Registered 23-10-2026, after M1 and before any new data: M1b (prospective confirmation of the genetic direction)

M1 (P58) did not validate the pQTL direction (21 positives, 30 required); the eQTL and pQTL + eQTL ratios (4.5 and
5.1, intervals above 1) were reported, not deciding, and were seen before this registration, so they need data the
analysis has not seen. **Test:** exactly the M1 code and filters (`evaluation/m1_direction.py`, colocalisations of
Open Targets 26.06, unchanged), with positives replaced by the drug–disease approvals that are confirmed (by
`sources/ot_approvals.py`) in a later Open Targets release (26.09 is skipped: its multiple sclerosis merge, see
README) and absent from both PrimeKG and Open Targets 26.06. Primary: pQTL + eQTL; ratio agree ÷ oppose with the
95 % interval resampling diseases. **Validated** if the lower bound is > 1 with at least 15 new positives among the
directed pairs; if there are fewer, the test waits for the next release (positives accumulate, nothing else
changes). Then, and only then, a display line («human genetics agrees with the direction of this drug») is
registered with its own release check.

---

## Registered 23-10-2026, after M1, by the author's decision: M2 (genetic direction as a model feature)

**Deviation, decided by the author after seeing M1 (P58):** the 30-positive minimum of M1 was set by the assistant
without the author; the author judges that it should not stop a signal of this size, and takes **pQTL + eQTL** as
the M1 result (indication rate 5.14 times higher when the drug's action agrees with the genetic direction, 95 %
interval 2.49–12.34, 117 indication pairs, 1,351 diseases), since pQTL alone had too few cases. Recorded here and in
DECISIONS; M1b (prospective) stays as an extra confirmation and no longer blocks the next steps.

**M2 test, fixed now before any run.** One column added to the production model: for (drug, disease), the number of
the drug's targets whose action agrees with the colocalisation direction for that disease minus the number that
oppose it (pQTL + eQTL, exactly M1's filters and mappings, expanded to the disease's twin nodes; missing when the
drug has no directed target for the disease). It uses no drug–disease edge (GWAS, QTL and mechanisms only), so the
same value is valid in every split. Same procedure as N2 (b) (`evaluation/proximity_feature.py` pattern): production
rows and model with and without the column, paired by disease, zero-shot 1–5 and the nine areas. **Adopted** only if
Recall@100 on all positives improves with a 95 % interval excluding 0 on the benchmark **or** the areas while not
falling (point estimate ≥ −0.005) on the other, and the no-prior-use subset does not fall by more than 0.01.
Reported: the same restricted to test diseases with at least one directed pair (where the column can act).

**If adopted:** the temporal test (2015) is reported, then the website model is retrained and a display line
(«human genetics agrees / disagrees with the direction of this drug») is registered with a release check of 50
shown pairs against the Open Targets pages. Implementation: `evaluation/m2_direction_feature.py` →
`docs/M2_DIRECTION_FEATURE.md`; DECISIONS P61.

---

## Registered 23-10-2026, before any change to the website: G2 (genetic direction shown as information)

M1 (with the author's decision, P58) found that drugs used for a disease agree with the QTL colocalisation direction
5.1 times more often than they oppose it; M2 (P61) found too little coverage on the benchmark to change the ranking.
G2 shows the direction as **information**, never as a score and without changing the order.

**What is shown.** On a disease page, for a listed candidate whose target has a cis-QTL colocalising with a GWAS of
that disease (M1's data and filters, pQTL + eQTL, twins included): one line per target, «Human genetics: higher
*GENE* goes with higher / lower risk; this drug lowers / raises it → agrees / disagrees», the QTL type, and a link to
the Open Targets target–disease page. With the reading of M1 on the Method page (5.1 times; based on known uses;
association, not proof). Coverage reported before release (pages and candidates with a line).

**Release check, fixed now.** 50 random shown lines, checked against Open Targets (its GraphQL API, the data behind
the platform pages, release 26.06): (1) a GWAS credible set of a study mapped to the disease colocalises (h4 ≥ 0.8)
with a cis QTL of the gene, with the stated direction (`betaRatioSignAverage`); (2) the drug's mechanism on that gene
in Open Targets / ChEMBL is of the stated kind (lowers or raises). A line is wrong if (1) or (2) fails. **Released
only if ≤ 2 of 50 are wrong**; the queries and answers are kept. Implementation: `web/build.py` (`genetics` field),
`web/public/app.js`, `evaluation/g2_check.py` → `docs/G2_GENETIC_DIRECTION.md`; DECISIONS P62.

---

## Registered 23-10-2026, evening, before any download: O1, O2, P1b, R4, X1 (roadmap items 9, 5, 12, 13)

Written on the home PC before the data are downloaded (only file listings and licence pages were read). Every
source also enters the internal graph as a layer (`layers.py`, P60) whatever its result. Following the author's view
(M1, P58), no minimum counts are set: a test passes on its interval alone, and the counts are reported beside it.

**O1. CIViC (CC0), oncology exam.** CIViC clinical evidence items, status accepted, type *Predictive*, significance
sensitivity / response, levels A–B (validated or clinical), single-drug therapies only; drugs → graph by name and
synonyms (`sources/practical.py` moieties), diseases by DOID → MONDO (SSSOM, exact) → graph node. Positives: those
drug–cancer pairs that are neither PrimeKG indications nor confirmed Open Targets approvals. For each such cancer,
the production model's ranking (full graph, `predictor.py`) of all approved drugs minus the known indications,
against popularity (number of indications). **Claim** («OREVID ranks CIViC-supported uses above popularity») if the
paired Recall@100 difference, resampling diseases, has a 95 % interval above 0. Reported: the subset without any Open
Targets clinical record for the pair.

**O2. PRISM Repurposing 19Q4 (CC BY 4.0), drug sensitivity by cancer lineage.** Secondary screen dose–response
(AUC; lower = more sensitive), per drug and cell-line lineage the median AUC; drugs → graph by name / Broad id
synonyms. Lineage → graph cancers: a table written from the cell-line metadata before any AUC is read
(`resources/prism_lineages.csv`). Test: for each lineage, among the screened drugs, do the drugs approved for a cancer
of that lineage (PrimeKG or confirmed Open Targets) have a lower median AUC than the other screened drugs? AUROC per
lineage, mean over lineages against 0.5 with a 95 % interval resampling lineages. **Passes** if the interval is above
0.5; then (only then) a feature test is registered.

**P1b. Measured and annotated targets again, with the temporal set (the deviation of P1).** The P1 gate on the
benchmark and, as the roadmap asked, on the temporal 2015 no-prior-use positives, with the targets of ChEMBL +
GtoPdb + the **Broad Drug Repurposing Hub** (CC BY 4.0, research use; its `target` annotations). **Passes** if the
difference with random has a 95 % interval above 0 on either set; then the P1 model test (b) is run.

**R4. Orphadata prevalence (CC BY 4.0), display.** Point prevalence class per ORPHA code (product 9), ORPHA → MONDO
(SSSOM exact) → graph node; shown on rare-disease pages as information («prevalence: < 1 / 1,000,000, Orphanet»).
Release check: 50 random shown values against orpha.net, ≤ 2 wrong.

**X1. CPIC (CC0), display.** CPIC gene–drug pairs with a guideline (levels A and B); shown on candidates as «a
pharmacogenomic guideline exists for this drug (CPIC: gene)». Release check: 50 random shown pairs against
cpicpgx.org, ≤ 2 wrong. PharmGKB (CC BY-SA 4.0) when its download service answers.

Not obtainable openly (recorded, not downloaded): CredibleMeds (long QT; needs an account), the porphyria drug
databases and the G6PD / myasthenia lists (no open licence). Implementation: `sources/civic.py`, `sources/prism.py`,
`sources/repurposing_hub.py`, `sources/orphadata.py`, `sources/cpic.py`, evaluations `evaluation/o1_civic.py`,
`evaluation/o2_prism.py`, `evaluation/p1_offtargets.py` (P1b); DECISIONS P63–P67.

---

## Registered 23-10-2026, evening, before any download: T1 (trial outcomes; roadmap item 6)

AACT snapshots now need an account (not created); the same registry is read from the **ClinicalTrials.gov API v2**
(public domain): interventional studies with posted results. Kept: phase 2, 2/3 or 3; exactly one drug or biological
intervention that is not a placebo; conditions and interventions by their MeSH terms (`derivedSection`), MeSH → MONDO
(SSSOM exact) → graph disease, intervention names → graph drugs (moieties, synonyms). Outcome per trial: **met** if
any analysis of a primary outcome reports a p-value < 0.05, **not met** if primary analyses exist and all are ≥ 0.05,
otherwise unknown. The trials enter the internal graph as a layer (drug–disease, phase, outcome, NCT id).

**Test (validation of OREVID's lists, no model change).** For drug–disease pairs with a met / not-met trial, from the
website's lists as built: is the share of «met» higher among the **shown candidates** (extensions and shared-genes
candidates) than among the drugs ranked 1–25 and not shown, and than among ranks 26–100? Difference of shares with a
95 % interval resampling diseases. **Claim** («shown candidates with a posted trial met their primary endpoint more
often») only if the interval of shown − not shown is above 0. Reported: the same by phase, and approved indications
left out. Implementation: `sources/ctgov.py`, `evaluation/t1_trials.py` → `docs/T1_TRIALS.md`; DECISIONS P68.

---

## Registered 23-10-2026, evening, before any download: P2 (Perturb-seq knockdown reversal; roadmap item 14)

**Data.** Replogle et al. 2022 genome-wide Perturb-seq, K562, normalised pseudo-bulk (`K562_gwps_normalized_bulk_01.h5ad`,
figshare 20029387, CC BY 4.0): per knocked-down gene, the expression z-scores of every measured gene. Per knockdown,
its signature = the 100 most increased and the 100 most decreased genes. Disease signatures: CREEDS (as P45).
**Score** for (drug, disease): over the drug's targets that it **lowers** (M1's action types) and that were knocked
down, the mean reversal of the disease signature (P45's formula: disease-up ∩ knockdown-down + disease-down ∩
knockdown-up − same-direction overlaps); missing otherwise. **Gate**, as P1b: Recall@100 against random on the
benchmark no-prior-use positives and on the temporal 2015 no-prior-use positives, difference with a 95 % interval
resampling diseases; **passes** if the interval is above 0 on either set, and then the model test of P1 (b) is run
with this column. Implementation: `sources/perturbseq.py`, `evaluation/p2_perturbseq.py` → `docs/P2_PERTURBSEQ.md`;
DECISIONS P69. Not feasible on this PC and not downloaded: the single-cell files (66 GB), Tahoe-100M and the CELLxGENE
census (terabytes).

---

## Registered 23-10-2026, night, after the R4 check: R4b (prevalence through single-MONDO nodes only)

R4's check (50 shown values against orpha.net, read on 23-10): every value matched its Orphanet page, but **3 of 50
were on the wrong disease** (gate ≤ 2): a PrimeKG *grouped* node (several MONDO ids, named after the group) received the
prevalence of one subtype (dystrophic epidermolysis bullosa ← nails-only form; «intellectual developmental disorder,
autosomal recessive» ← a cataract–aciduria syndrome; «SEMD with joint laxity» ← Isidor type). An earlier sample drawn
before «Unknown» classes were hidden also showed a broader node with a narrower Orphanet entity (proximal spinal
muscular atrophy ← its autosomal dominant adult-onset form). Also decided: only known classes are shown.
**R4b:** an Orphanet prevalence is attached only to graph disease nodes that carry exactly **one** MONDO id, mapped
exactly (SSSOM) to that ORPHA code. New check: 50 new random shown values (other seed), the same criteria, ≤ 2 wrong.

---

## Registered 23-10-2026, night, before running: O2b (PRISM as a model column) and P1b (b)

O2's gate passed (P63) and P1b's gate passed on the temporal set (P65), so their model tests are run now, both
against the current production model (`extra_qtl`). **O2b column:** 1.5 − the drug's median PRISM AUC in the lineage
of the disease (`resources/prism_lineages.csv`, descendants), 0 when not screened or no lineage. **Rule: M2's**
(Recall@100 on all positives up with a 95 % interval above 0 on the benchmark or the areas, the other not below
−0.005, no-prior-use not down by more than 0.01). **P1b (b):** P1's registered rule (N2's), with the ChEMBL + GtoPdb +
Repurposing Hub off-targets. Implementation: `evaluation/o2_feature.py`, `evaluation/p1_offtargets.py`.

---

## Registered 23-10-2026, night, before running: B1 (NeDRex-style TrustRank baseline in OREVID-bench; roadmap item 16)

NeDRex's web service would need ≥ 1,300 remote jobs (one per test disease and task); instead its published
drug-ranking method is implemented locally, on exactly the benchmark's data, and labelled as such («TrustRank, as in
NeDRex», not NeDRex itself). **Method, fixed now:** for each task and test disease, personalised PageRank (damping
0.85, 50 iterations) on the PrimeKG protein–protein network of the task's training edges, restarting at the disease's
genes (training `disease_protein` edges); a drug's score = the sum of the TrustRank of its targets
(`drug_protein`, training edges), so drugs with no target score 0. It goes to `benchmark/predictions/trustrank/`
and the leaderboard as a baseline; no decision depends on it. Implementation: `benchmark/trustrank.py`; DECISIONS P70.

---

## Registered 24-10-2026, after G2 and before any new query: G2b (only lines stable between Open Targets releases)

G2 failed (P62): 9 of 50 lines were not supported by Open Targets 26.09, all single-study eQTL colocalisations. **G2b
shows a genetic line only if it is stable:** besides OREVID's 26.06 data, release 26.09 (the API) has a colocalisation
(h4 ≥ 0.8) of a cis QTL of the same type (pQTL or eQTL) of the gene with a GWAS mapped to the disease, with the stated
direction, and **no** such colocalisation with the opposite direction. Every one of the website's genetic lines is
queried once; the supporting 26.09 GWAS study is kept and linked on the card.

**Release check, fixed now.** Since the stability filter uses the same API, the check looks at what the filter does
not: 50 random lines that pass it, each read by a person (the assistant, answers kept) for (1) the supporting GWAS
study's reported trait is the page's disease or a form of it (not another disease or a measurement), (2) the QTL is of
the stated gene, (3) the drug's mechanism on that gene is of the stated kind (Open Targets / ChEMBL). Released only
if ≤ 2 of 50 are wrong. Implementation: `evaluation/release_checks.py` (`g2b`), `web/annotate.py`; DECISIONS P71.

---

## Registered 24-10-2026, after the G2b check and before any new query: G2c (case–control GWAS of the page's disease only)

G2b failed (P71): stable lines, but 7 of 50 supported by a GWAS that is not the page's disease (quantitative traits,
questionnaires, combined phenotypes, Open Targets mapping). **G2c** keeps a line only if, besides G2b's stability, at
least one supporting 26.09 GWAS study (i) has cases (`nCases` > 0: a case–control study, not a quantitative trait or a
questionnaire item) and (ii) has **every** one of its disease ids among the page's disease ids (no combined or
extra phenotypes). **Check:** 50 new random lines that pass (other seed), read by the assistant with the same three
criteria as G2b (trait = the page's disease or a form of it; QTL of the gene; drug mechanism), ≤ 2 wrong. If it fails,
no further version tonight: the genetic line stays off the pages. DECISIONS P72.

---

## Registered 24-10-2026, before any download: L1–L6 (more open sources, author's request)

Every source enters the internal graph as a layer (`layers.py`, P60) whatever its result; no minimum counts (author's
view, P58); a claim passes on its 95 % interval alone.

**L1. DrugCentral (CC BY-SA 4.0, dump of 02-09-2026) and MED-RT (VA / NLM, public domain).** Curated indications,
contraindications and off-label uses (DrugCentral `omop_relationship`; MED-RT `may_treat`, `CI_with`), DrugCentral
first-approval dates. Drugs by DrugBank / UNII / name, diseases by UMLS / SNOMED / MeSH → MONDO (SSSOM exact). **Exam:**
indications in either source that are neither PrimeKG indications nor confirmed Open Targets approvals; production
model vs popularity, Recall@100 per disease, paired difference resampling diseases; **claim** if the interval is above
0. Reported: how many PrimeKG indications get an approval date (for a future temporal test).

**L2. EMA orphan designations (medicines-output report).** Drug–rare-disease designations by name; **exam** as L1 on
the designations not already indications, and on those dated after 2023 (later than PrimeKG); claim on the first.

**L3. Orphadata genes (product 6) and HPO phenotypes with frequency (product 4), CC BY 4.0.** Layers; reported: rare
diseases that gain genes they had none of. No model test now (it would change the model's relations; registered
separately if wanted).

**L4. Human Protein Atlas (CC BY-SA 4.0) tissue specificity and Pharos / TCRD target development level.** Gene
attributes for target prioritisation (roadmap 11); no test now.

**L5. DepMap CRISPR gene effect (CC BY 4.0).** Per gene and cancer lineage the median effect. **Gate:** for each PRISM
lineage (`resources/prism_lineages.csv`), do the targets of drugs approved for its cancers have a stronger (more
negative) dependency in that lineage than in the others? AUROC per lineage of −(effect in the lineage − the gene's
median over lineages), mean over lineages above 0.5 with a 95 % interval → then a feature test.

**L6. OFFSIDES (nSIDES, FAERS-derived adverse events).** D1's S2 test with OFFSIDES instead of OnSIDES (confirmation
half, the same rule as D1). Implementation: `sources/drugcentral.py`, `sources/medrt.py`, `sources/orphan_ema.py`,
`sources/orphadata.py` (genes, phenotypes), `sources/hpa.py`, `sources/pharos.py`, `sources/depmap.py`,
`sources/offsides.py`; evaluations `evaluation/l_exams.py`, `evaluation/l5_depmap.py`, `evaluation/d1_worsen.py`;
DECISIONS P73–P78.

---

## Registered 24-10-2026, before running: L3b (Orphanet genes as a model column)

**Column:** for (drug, disease), log(1 + the drug's targets (`drug_protein|moa`, the split's training graph) that are
Orphanet genes of the disease (`data/ext/orphadata_genes.parquet`, single-MONDO nodes)). It uses no drug–disease edge.
**Rule: M2's** (P61), against the current production model `extra_qtl`: Recall@100 on all positives up with a 95 %
interval above 0 on the benchmark or the areas, the other not below −0.005, no-prior-use not down by more than 0.01.
Reported: the diseases that have Orphanet genes and none in PrimeKG. Implementation: `evaluation/l3b_feature.py`;
DECISIONS P79.

---

## Registered 24-10-2026, before any model run: N5–N7 (three more sources as model columns)

Coverage was counted before registering (no result looked at): current HPO annotations add 34,063 disease–phenotype
pairs to 3,061 graph diseases (248 had none); MGI mouse models add 1,104 disease–gene pairs (477 diseases); B3DB
gives blood–brain-barrier permeability for 1,996 graph drugs. Each column is tested alone against the production model
of the time (`extra_qtl_orpha`, P79) with **M2's rule** (P61). All three enter the internal graph whatever the result.

- **N5. Current HPO phenotypes** (`phenotype.hpoa` 2026-09-02; OMIM / ORPHA → MONDO, SSSOM exact): column
  log(1 + Σ over diseases *m* where the drug is indicated in the split's graph of the number of phenotypes *m* shares
  with the disease), phenotypes = PrimeKG's ∪ current HPO ∪ Orphanet product 4; the disease itself and its twins excluded.
- **N6. MGI mouse models** (`MGI_DO.rpt`; DOID → MONDO, mouse symbol → human symbol): column log(1 + the drug's targets
  among the disease's mouse-model genes).
- **N7. B3DB** (CC0): for diseases under MONDO «nervous system disorder» or «psychiatric disorder» (mondo.obo), +1 if
  the drug crosses the blood–brain barrier (BBB+), −1 if not (BBB−), 0 unknown; 0 for every other disease.

Implementation: `sources/hpo_current.py`, `sources/mgi.py`, `sources/b3db.py`, `evaluation/n_columns.py`; DECISIONS
P80–P82.

---

## Registered 24-10-2026, before running: T2 (temporal test with dated drugs)

The temporal test (I1, P42) leaves the 80 % of PrimeKG indications that Open Targets does not date in the training
graph. **T2** dates drugs with DrugCentral's first approval (any agency; `data/ext/drugcentral_approvals.parquet`, P73):
in the cutoff graph at year C, every PrimeKG drug–disease edge (indication, contraindication, off-label use) of a drug
first approved in C or later is also removed, as such a drug could not have them at C. Everything else as I1
(production model `extra_qtl_orpha`, C1 = 2012 development, C2 = 2015 confirmation, the same positives, candidates
and metrics). **Decision rule (as P42):** the claim «OREVID ranks later phase 3 / approved uses above popularity»
holds under T2 if, at C2, the paired Recall@100 difference OREVID − popularity has a 95 % interval above 0.
Reported: the residual share of PrimeKG indications with neither an Open Targets year nor a dated drug; the same
analysis for the drugs first approved at C or later («new drugs», which have no use at C) against random ranking;
the I1 numbers of the same model for comparison. Caveat stated now: the QTL and Orphanet columns and the undated
gene–disease data use 2026 knowledge. Implementation: `evaluation/temporal.py` (`dated`); `docs/TEMPORAL.md`
(section T2); DECISIONS P83.

---

## Registered 24-10-2026, before running: T3 (TxGNN on the dated temporal test)

**Question.** With the leakage-corrected temporal test (T2, P83), would TxGNN have ranked the uses that later reached
phase 3 or approval better or worse than OREVID?

**Setup, fixed now.** TxGNN's official code and the benchmark's hyperparameters (`evaluation/txgnn_wsl.py`), trained
on exactly T2's cutoff graph: every PrimeKG edge that T2 removes at year C (first trial at C or later, or a drug first
approved at C or later) is marked «test» in TxGNN's own split column, so TxGNN never trains on it (the same mechanism
as the disease-area splits). TxGNN then scores all drugs for T2's test diseases, and the scores are evaluated with
T2's candidates and positives (`data/eval/temporal_C<C>_<PRODUCTION>_dated.npz`). C1 = 2012 development, C2 = 2015
confirmation. TxGNN uses PrimeKG only, as in every comparison; OREVID's `extra_no_ot` (no Open Targets feature) is
also run on T2 so that a same-data comparison is reported.

**Decision rule.** At C2, primary positives: the claim «OREVID ranks later phase 3 / approved uses above TxGNN» if
the paired Recall@100 difference OREVID − TxGNN has a 95 % interval above 0 (and «below» if under 0). Reported:
TxGNN − popularity, the confirmed approvals, non-obvious uses and the new drugs (first approved at C or later), and
the same with `extra_no_ot`. Implementation: `evaluation/t3_txgnn.py`, `evaluation/txgnn_wsl.py` (`--label`,
`--tag`); `docs/T3_TXGNN_TEMPORAL.md`; DECISIONS P84.

## Registered 07-11-2026, before any expert sees a candidate: E1 (blind expert rating)

**Question.** Do clinicians and pharmacologists rate the candidates the website shows as more plausible than drugs the
model ranked as high but hid, and than lower-ranked drugs? First review of OREVID by people, not by data. Volunteer,
unpaid experts; OREVID is a non-profit personal project and nothing is offered or asked for in exchange.

**Pairs.** From the frozen snapshot of 12-10-2026 (`data/snapshot/2026-10-12/ranking_top100.csv.gz`, the same groups as
`docs/PROSPECTIVE_PLAN.md`), for each disease the expert chooses in their field (2–3 per expert, among diseases with at
least 4 shown pairs): 4 shown pairs (sections `extension` and `candidate`, drawn at random), 3 pairs «ranked 1–25, not
shown» and 3 pairs from ranks 26–100. Controls are restricted to drugs approved for some indication (DrugBank group
«approved»), so that experts do not reject them for being unknown compounds. Pairs already approved, contraindicated
or in a registered trial for the disease on the snapshot date are left out, as in the prospective plan. Draws use a
fixed seed per expert (`evaluation/e1_expert_sheet.py`).

**Blinding.** Each expert gets a spreadsheet with the disease and the drug only, in random order: no rank, score,
section or evidence line. They are asked not to open the OREVID pages of those diseases until they have finished.
The key (pair → group) stays with the author until all sheets of a round are back.

**Ratings, per pair.** (1) Plausibility that the drug could benefit patients with the disease, 1 (none) to 5 (strong
rationale, worth a study); (2) already known for this disease: used in practice / tried in a trial / not that I know /
can't tell; (3) a safety concern specific to this disease (yes / no); (4) free comment. «Can't judge» is allowed and
counted apart.

**Analysis.** Primary: mean plausibility of shown pairs minus «ranked 1–25, not shown» pairs, paired by disease, 95 %
interval resampling diseases (and experts, when there are several). The claim «experts rate the shown candidates as
more plausible» only if the interval is above 0 **and** at least 10 diseases were rated; with fewer, the result is
reported as descriptive. Secondary: shown − ranks 26–100; share of pairs already known (by group; known pairs are
then removed and the primary repeated); share with a safety concern; agreement between experts who rate the same
disease (weighted kappa), if any. Results are published in aggregate; experts are named only with their consent.
Implementation: `evaluation/e1_expert_sheet.py` (sheets and key; `analyse` once the sheets are back);
`docs/E1_EXPERT_RATING.md`; DECISIONS on completion.

**Amendment, 07-11-2026, before anyone was contacted.** The first contact only invites the expert to browse the
website (a smaller first request); the blind sheet is offered afterwards to those who find it worth it. Pages an
expert has opened are not blind any more, so the sheet uses diseases of their field whose OREVID pages they say they
have not opened, and the second e-mail asks which pages they looked at. Everything else is unchanged.

## Registered 08-11-2026, before building it: R5 (enzyme-specific therapies only where their enzyme is a disease gene)

**Problem** (found reviewing the pages visited after the E1 e-mails): enzyme replacement therapies and pharmacological
chaperones act on one enzyme, but the evidence lines move them between lysosomal diseases with a different deficient
enzyme: cerliponase alfa (TPP1) on the Gaucher page, sebelipase alfa (LIPA) and migalastat (GLA) as direct extensions
for neuronal ceroid lipofuscinosis. They cannot work there. DrugBank targets do not name the enzyme for these drugs
(cerliponase → IGF2R, idursulfase → PLIN3), so a curated table is needed.

**Rule.** `resources/enzyme_specific_drugs.csv` lists each enzyme replacement therapy and chaperone in the graph with
the gene of the enzyme it replaces or binds (from the drug's label: substrate-reduction drugs such as miglustat are not
enzyme-specific and are not listed; sapropterin, a cofactor that acts on PAH and the BH4-synthesis enzymes, is listed
with those genes). On a disease page, such a drug is shown (direct extension, candidate or exploratory list) only if
one of its genes is an associated gene of the disease or of one of its more specific forms (ontology descendants: the
page's own gene set does not include them); otherwise it is removed, as the biomarker rule does (P37). Broad terms
(e.g. «lysosomal storage disease») keep them when their descendants carry the enzymes. Other single-protein
replacements (coagulation factors, C1 inhibitor) are left for a separate check after the page review.

**Criteria, fixed before running** (as P37): (a) list every pair the rule removes from a page, for a manual check;
(b) no removed pair may be an approved indication (DrugBank or a confirmed Open Targets approval) of that disease or a
twin, and removed pairs with a phase 3 trial are listed; (c) count the removed candidates, extensions and exploratory
entries, and the removed pairs that are hits (external exam positives) — any hit is examined before adoption.
Adopted only if (b) holds and the manual check finds no wrong removal. Implementation: `web/build.py`,
`evaluation/enzyme_check.py` → `docs/ENZYME_RULE.md`; DECISIONS on completion.

**Result of the registered version (08-11-2026) and author's decision.** 771 pages changed, 894 listed drugs removed
(857 candidates, 37 direct extensions), no other drug left a page. (b) **failed**: 2 «approved» pairs blocked, both
Open Targets label-extraction errors (imiglucerase and velaglucerase alfa «approved» for anaemia: the label treats
Gaucher disease type 1 *resulting in* anaemia). (c) 1 hit blocked, also an artefact (sapropterin for «nutritional
deficiency disease»). Manual check of the 25 removals whose disease name matches a listed drug's own disease: all
correct (pegademase off non-ADA SCID, alglucosidase alfa off non-Pompe glycogenoses, velaglucerase off saposin C
deficiency, idursulfase off MPS I…) except 2 doubtful, both from missing data (a Wolman variant with no associated
gene; pegademase off the broad «immunodeficiency» page, whose hierarchy does not reach ADA-SCID). Phase 3 pairs blocked
showed that sapropterin is not enzyme-specific (trials in hypertension and ADHD: BH4 is also the cofactor of NOS and
the aromatic amino acid hydroxylases). **The author adopted R5 by decision, after seeing these results, with two
changes made after the results and recorded here:** sapropterin removed from the table, and no blocking for diseases
with no associated gene in themselves or their more specific forms (an unknown gene cannot rule out the enzyme).
The adopted version is re-run with `evaluation/enzyme_check.py` and the website patched from it.

## Registered 08-11-2026, before building it: R5b (all gene-specific therapies; genetic gene sets)

**Problem** (review of 16 random pages, 08-11): the R5 error also affects genetic medicines and other therapies that
work only for one gene's disease: nusinersen (SMN2) on X-linked distal spinal muscular atrophy (ATP7A) and on OPA7
optic atrophy, golodirsen (DMD exon 53) on the same SMA page, burosumab (FGF23 excess) on three skeletal
malformation syndromes, von Willebrand factor on cutis laxa, Ehlers–Danlos syndrome and immune thrombocytopenia. And
R5's gene sets include animal-model associations, which let laronidase (IDUA) through on the otopalatodigital
syndrome page (IDUA comes only from a mouse model there).

**Rule.** R5 is extended in two ways, decided now and not after seeing results: (1) the table
(`resources/enzyme_specific_drugs.csv`, renamed in meaning to «gene-specific therapies») gains antisense
oligonucleotides, siRNAs and gene therapies, exon-skipping drugs, CFTR modulators, transthyretin stabilisers and
silencers, single-factor coagulation and complement-pathway replacements, emicizumab and burosumab. Each drug is listed
with the genes of the diseases its label covers (not its molecular target when that differs: givosiran → the acute
hepatic porphyria genes, lumasiran → AGXT), from the label, before the check is run. Recombinant factor VIIa
(a bypassing agent used across bleeding disorders) is not listed. (2) The disease's gene set for this rule keeps only
genetic evidence: PrimeKG disease–protein links and Open Targets genetic association, genetic literature and
somatic mutation (no animal models or RNA expression), still including more specific forms.

**Criteria**: the same as R5 ((a) every change listed and checked by hand; (b) no approved indication or confirmed
Open Targets approval blocked, phase 3 pairs listed; (c) external-exam hits among blocked pairs examined). Adopted only
if (b) holds and the manual check finds no wrong removal. Same scripts, run after R5's decision.

**Result (08-11-2026): not adopted.** (b) failed with real conflicts, not only artefacts: tafamidis blocked on
«polyneuropathy» (approved for transthyretin amyloid polyneuropathy; also an external-exam hit), burosumab on
«osteomalacia» (approved for tumour-induced osteomalacia, which has no gene), CFTR modulators on cystic
fibrosis-related diabetes (phase 3), and the plasma von Willebrand factor products on haemophilia (most of them also
carry factor VIII and are approved for haemophilia A: a table error). The cause of the first three is part (2), the
genetic-only gene sets: complications and umbrella terms do not carry the gene as genetic evidence of their own. The
other four «approvals» were Open Targets artefacts (anaemia ×2, «Atrophy», male infertility). The page part of the
check was stopped once (b) had failed.

## Registered 08-11-2026, after R5b's result: R5c (the R5b table with R5's gene sets)

Part (1) of R5b alone: the extended table of gene-specific therapies, with the plasma von Willebrand factor products
listed with VWF and F8, and the gene sets of the adopted R5 (all associated genes of the disease and its more specific
forms; no blocking without genes). Animal-model noise is accepted (it lets some wrong entries through but blocks
nothing wrongly). Same criteria and scripts as R5; the Open Targets artefacts already documented in R5 and R5b
(anaemia, «Atrophy», male infertility, primary immunodeficiency) are not counted as conflicts if they reappear, since
they were identified before this run.

**Result (08-11-2026): not adopted.** The same real conflicts as R5b remain with all associated genes: tafamidis on
«polyneuropathy» (approved for TTR amyloid polyneuropathy; external-exam hit) and burosumab on «osteomalacia»
(tumour-induced osteomalacia), plus CFTR modulators on cystic fibrosis-related diabetes and factor VIII products on
von Willebrand disease among the phase 3 pairs. So the cause is not the evidence type: complications and umbrella
terms are not linked to the gene of the disease that causes them in the graph, and gene-specific therapies are
legitimately used there. Stopped here to avoid tuning the rule on its own results: the code and table are back to the
adopted R5 (26 enzyme therapies and chaperones); the 68 other gene-specific therapies are kept, unused, in
`resources/gene_specific_drugs_not_adopted.csv`. A future version would need a criterion that does not depend on the
disease's gene set (e.g. the drug's own approvals and trials in related diseases), registered before any run.

## Registered 08-11-2026, before measuring any hit rate: R7 (no direct extension from a parent that is only a feature of a syndrome)

**Problem** (pages likely to be opened by the E1 contacts, 08-11): the general «neurofibromatosis» page shows nine
antihypertensives as direct extensions, because MONDO classes neurofibromatosis under «hypertension». Of 10,155 direct
extensions on the website, 4,985 come from a parent; most are right (a carcinoma subtype inherits carcinoma drugs), but
syndromes classed under one of their features inherit that feature's drugs: Barth syndrome and GM1 gangliosidosis under
«syndromic dyslipidemia», CHARGE syndrome under «congenital hypogonadotropic hypogonadism», 22q11.2 deletion syndrome
under «heart disease», Chediak–Higashi syndrome under «constitutional neutropenia».

**Rule.** A parent–child pair (MONDO hierarchy, `sources/hierarchy.py`) is a *feature parent* when the child has at
least 20 HPO phenotypes (a multi-system syndrome) and the two do not share associated genes significantly
(hypergeometric p ≥ 10⁻³ over the genes with at least one associated disease, all evidence types). A direct
extension is dropped when every neighbour disease that makes it an extension is a feature parent of the page's
disease; it is kept if any other neighbour (a child, a sibling, a non-feature parent) also carries the drug. The two
thresholds (20 phenotypes, p 10⁻³) were chosen by looking at 14 parent–child pairs (6 judged wrong, 8 right:
`docs/R7_FEATURE_PARENTS.md` lists them) and at their gene and phenotype overlap only — no hit rate was looked at.

**Criteria, fixed before running** (those of every filter, P27): the dropped extensions must have a hit rate below
5 % on the benchmark (zero-shot seeds 1–5, top 25 per disease, as `evaluation/evidence_ci.py`) and on the nine areas;
their external-exam hit rate is reported; plus a manual check of 20 random dropped extensions on the website and a
count of the pages that change. Adopted only if both hit rates are below 5 % and the manual check finds at most 2
wrong drops. Implementation: `web/build.py`, `evaluation/r7_check.py` → `docs/R7_FEATURE_PARENTS.md`; DECISIONS on
completion.

**Result (08-11-2026): not adopted.** Dropped extensions hit 13.3 % on the benchmark (2 of 15; 0 of 2 on the areas;
1 of 41 on the external exam), above the 5 % limit, and the manual check of 20 random website drops found about 9
wrong ones: a syndrome classed under one of its features often receives that feature's treatment, which is right
(estradiol and norethisterone in Turner syndrome for ovarian failure, dexamethasone in congenital adrenal hyperplasia,
oseltamivir in avian influenza, chloroquine in chilblain lupus). The rule also missed the motivating case: the
neurofibromatosis–hypertension link is a PrimeKG disease–disease edge, not a MONDO parent. Conclusion: direct
extensions from a feature are mostly «treat the feature» proposals, shown with the neighbour they come from; no change
to the website. `docs/R7_FEATURE_PARENTS.md` keeps the measurements.

## Registered 08-11-2026, before measuring any hit rate: R8 (cancer drugs carried to non-neoplastic diseases by cancer genes)

**Problem** (scan and page review of 08-11): the shared-genes line brings cancer drugs to non-neoplastic diseases
through the genes those diseases share with cancers: imatinib and tretinoin on pemphigus, sorafenib and imatinib on
Kabuki syndrome, doxorubicin on skeletal malformation syndromes (2,143 shown entries of antineoplastic or related
classes on non-cancer pages, some of them right: everolimus in tuberous sclerosis, tretinoin in skin diseases).

**Rule.** A *neoplastic* disease is one of the MONDO roots «cancer» (MONDO:0004992), «benign neoplasm»
(MONDO:0005165) and «hereditary neoplastic syndrome» (MONDO:0015356), or a descendant of one of them
(`sources/hierarchy.py`). On a non-neoplastic disease, a shared-genes candidate (not a direct extension) whose DrugBank
ATC therapeutic group is «antineoplastic agents» (L01) or «endocrine therapy» (L02) is hidden when every disease
through which it passes the shared-genes test (indicated there, ≥ 3 shared genes, p < 10⁻⁵) is neoplastic. It stays
when it also qualifies through a non-neoplastic disease (everolimus through tuberous sclerosis, tretinoin through
acne).

**Criteria, fixed before running** (those of every filter, P27): hidden candidates must hit below 5 % on the benchmark
(zero-shot seeds 1–5, top 25) and on the nine areas; external exam reported; manual check of 20 random hidden
website entries, at most 2 wrong. Implementation: `evaluation/r8_check.py` → `docs/R8_CANCER_DRUGS.md`; `web/build.py`
only if adopted; DECISIONS on completion.

**Result (08-11-2026): not adopted.** The hit-rate criterion is met (hidden candidates hit 2.1 % on the benchmark,
4.4 % on the areas, 2.9 % on the external exam, against 32 %, 32 % and 5.6 % for the other shared-genes candidates),
but the manual check fails: about 11 of the 20 sampled pages are neoplasms the MONDO hierarchy does not place under the
three roots (mixed glioma, secretory meningioma, germ cell tumour, peripheral T-cell lymphoma, lymphoid leukaemia,
breast neoplasm…), so chemotherapy was hidden from cancers. The 9 truly non-neoplastic drops were all right
(anagrelide on a mitochondrial DNA depletion syndrome, tegafur on osteoarthritis, imatinib on a keratoderma, pazopanib
on Barrett oesophagus).

## Registered 08-11-2026, before measuring anything: S1, R6b, R8b (labels corrected from several sources)

R6 and R8 failed for the same reason: a label in one source does not match reality (DrugBank «experimental» on drugs
approved in Japan, Italy or Russia; neoplasms that the MONDO hierarchy does not place under the cancer roots). Before
measuring: of the 107 DrugBank-«experimental» drugs with an indication in the graph, 95 are approved somewhere
according to ChEMBL (maximum phase 4, via Open Targets), the WHO ATC classification or DrugCentral (any agency).

**S1 (display).** A drug is *approved somewhere* if any of four sources says so: DrugBank group «approved» (also
«withdrawn in some market»), DrugCentral (an approval by any agency), ChEMBL maximum phase «approval», or a WHO ATC
code. The status shown on the pages for drugs DrugBank calls «experimental», «investigational», «withdrawn» or
«unknown» becomes «approved in some country (source)» when they are approved somewhere. Check, fixed before running:
20 random corrected drugs looked up in a public source independent of the four (a regulator, a national formulary or
an encyclopaedic page citing one); adopted if at least 18 are confirmed as marketed or approved in some country.

**R6b (filter).** R6 restricted to drugs *never approved anywhere*: DrugBank «experimental» or «withdrawn» (not
«approved») and approved by none of the four sources above. The US/EU part of R6 is dropped (withdrawn drugs did have
real indications, so their hits are expected; their current status is already shown on the pages). Criteria as R6:
the removed shown entries hit below 5 % on the benchmark and on the areas; external reported; manual check of the 20
most frequently removed drugs.

**R8b (filter).** R8 with neoplasms also recognised by name: a disease is neoplastic if it is under the three MONDO
roots (as R8) or its name contains one of: cancer, carcinoma, neoplasm, tumor, tumour, leukemia, leukaemia, lymphoma,
sarcoma, glioma, blastoma, melanoma, myeloma, adenoma, mesothelioma, meningioma, neurilemmoma, schwannoma, carcinoid,
seminoma, teratoma, myelodysplastic. Criteria as R8 (hidden < 5 % on benchmark and areas; manual check of 20 new
random hidden website entries, at most 2 wrong). Implementation for all three: `evaluation/r6_check.py`,
`evaluation/r8_check.py` (with a `b` argument) and `evaluation/s1_status.py`; `web/build.py` only for what is adopted.

**Results of R6b and R8b (08-11-2026): neither adopted.** R6b (223 entries): the removed entries still hit (benchmark
8 of 24, areas 10 of 16), and the manual check shows that most «approved by no source» drugs are approved somewhere
the four sources miss (setiptiline, efonidipine and aranidipine in Japan, pirlindole in Portugal and Russia,
demexiptiline in France, magnesium salicylate over the counter in the US, «cobalamin» is vitamin B12): proving that a
drug was never approved anywhere is not possible with these data, so no approval-status filter. R8b: hidden candidates
hit 24.2 % on the areas (23 of 95): neoplasms ending in «-oma» without a listed word (pilocytic astrocytoma, acoustic
neuroma, neurofibroma, plasmacytoma, atrial myxoma) were still treated as non-neoplastic.

## Registered 08-11-2026, before measuring any hit rate: R8c (neoplasms from MONDO's own neoplasm branch)

R8 with the authoritative classification instead of the cut-down hierarchy or a word list: a graph disease is
neoplastic if any of its MONDO identifiers is in the full MONDO ontology (`data/raw/mondo/mondo.obo`, is_a) under
«neoplasm» (MONDO:0005070) or «neoplastic disease or syndrome» (MONDO:0023370): 4,471 graph nodes, against 2,519 in
R8. Before registering, this classification (not any hit rate) was checked on the disease names of the R8 and R8b
samples: all neoplasms there fall in the branch except Hodgkin's paragranuloma and seborrhoeic keratosis, and the
non-neoplastic ones (pemphigus, Kabuki syndrome, osteoarthritis, Graves disease, Barrett oesophagus, LEOPARD
syndrome) stay out. Criteria as R8: hidden candidates below 5 % on the benchmark and on the areas; external reported;
manual check of 20 new random hidden website entries (seed 2), at most 2 wrong. `evaluation/r8_check.py c`.

**Result (08-11-2026): not adopted by the rule.** Hidden candidates hit 9.1 % on the benchmark (3 of 33), 2.3 % on the
areas (1 of 43), 0 % on the external exam (0 of 98), against 35 %, 30 % and 5.6 % for the other shared-genes
candidates; 1,288 website candidates on 504 pages would be hidden. The manual check passes (at most 1–2 doubtful of
20: anagrelide off Glanzmann thrombasthenia, ibrutinib off «immunodeficiency», ramucirumab off microcephaly are right).
The four hidden hits are all classification misses, not legitimate non-cancer uses: ruxolitinib, uracil mustard and
mechlorethamine on the general «polycythemia» term (which includes polycythaemia vera, a myeloproliferative neoplasm,
but is not in MONDO's neoplasm branch) and doxorubicin on Hodgkin's paragranuloma (a lymphoma). Awaiting the
author's decision.

**S1 result (08-11-2026): not adopted.** 913 drugs would be relabelled (227 of them on the pages, 2,725 entries). Of the
20 sampled, 16 were confirmed by an independent source (14 well-documented marketed drugs; tenidap approved by
non-US regulators but never launched; methylpentynol marketed 1956–1960s); 4 were not — serotonin and tramiprosate
(ChEMBL alone), sulbentine and hachimycin (ATC alone). Criterion 18/20 not met. Every failure rests on a single
non-agency source.

**Author's decision on R8c (08-11-2026): adopted** (P91), with the two misclassified terms of its hidden hits added to
the neoplastic set by hand (the general «polycythemia», Hodgkin's paragranuloma). Implemented as the measurement was
made: the candidate is hidden inside the top 25 (counted with the hidden drugs; no other drug takes its place).

## Registered 08-11-2026, after S1's result: S1b (approval needs an agency or two sources)

S1 with a stricter definition, decided from the pattern of S1's failures (all four rested on a single non-agency
source): a drug DrugBank does not call approved counts as *approved in some country* if DrugCentral records an approval
by an agency, or if ChEMBL (maximum phase «approval») **and** a WHO ATC code both say so. Check, fixed before drawing
it: a new random sample of 20 drugs on the pages (seed 1; the 20 drugs of S1's sample excluded), each looked up in an
independent public source; adopted if at least 18 are confirmed as approved or marketed in some country.
`evaluation/s1_status.py b`.

**Result (08-11-2026): adopted** (P92). 20 of 20 confirmed (16 well-documented approved drugs: ensartinib, mitiglinide,
lobeglitazone, dapoxetine, gepirone, trelagliptin…; four looked up: lonidamine approved in Italy in 1987, dexrabeprazole
marketed in India, ethadione marketed as Petidion, carbutamide marketed in Germany as Nadisan). Applied to the built
pages without a rebuild (`evaluation/s1b_apply.py`; `web/build.py` computes the same `status_shown`): 2,086 entries of
168 drugs now read «approved in some country» (1,121 «investigational», 714 «experimental», 251 «withdrawn» before).
**Clarification of the wording:** the implementation (and so the checked sample) counts any DrugCentral record,
including its «year introduced» rows, not only rows naming an agency; nine drugs depend on such a row alone
(anecortave acetate — approved by the Australian TGA in 2005 —, azapropazone, clomethiazole, roxatidine, loprazolam,
brotizolam, epalrestat, doxifluridine, lysergide), all of them marketed somewhere, so the code was kept.

## Registered 08-11-2026, before building it: R6 (drugs never approved, or withdrawn everywhere we can tell)

**Problem** (same scan): of 54,075 shown entries, 1,154 are DrugBank «experimental» drugs (never approved: ethadione,
tretamine, mefenorex) and 298 are DrugBank «withdrawn» without «approved» (azapropazone, metharbital); others are
withdrawn in both the US and the EU according to the current-status table (P55: pegaptanib). «Withdrawn in some
market» alone is not a reason (flecainide, thalidomide are in use), and an empty current status does not mean
marketed (tolcapone).

**Rule.** A drug is not shown as a direct extension or candidate if its DrugBank group is «experimental», or
«withdrawn» without «approved», or its current status (P55) is non-active (withdrawn, revoked, expired, lapsed,
discontinued) in both the US and the EU. «Investigational» drugs stay (some are approved in one country:
talaporfin in Japan, belotecan in Korea) and keep their label.

**Criteria, fixed before running** (those of every filter, P27): the removed subset must have a hit rate below 5 % on
the benchmark (zero-shot seeds 1–5) and on the nine areas, and its external-exam hit rate is reported; plus a manual
check of the 20 most frequently removed drugs against their current status. Adopted only if both hold.
Implementation: `web/build.py`, `evaluation/r6_check.py` → `docs/R6_UNAVAILABLE_DRUGS.md`; DECISIONS on completion.

**Result (08-11-2026): not adopted.** 3,650 drugs covered (3,535 DrugBank «experimental», 76 «withdrawn», 39 non-active
in the US and the EU); 1,945 shown entries on 1,474 pages would go. The removed shown entries hit almost as often as
the kept ones (benchmark 28.5 % against 37.0 %, areas 30.9 % against 34.4 %, external 6.2 % against 8.1 %), far above
5 %. The manual check explains it: DrugBank «experimental» is not «never approved» — many of these drugs are approved
in one country and carry indications for that reason (ripasudil and carmofur in Japan, melevodopa in Italy, ipidacrine
in Russia, bupranolol in Germany, acefylline in several European countries). Drugs are shown with their status label,
as before.

---

## Registered 09-11-2026, on the work PC, before any run: G3 (disease genes without animal models) and F1 (proposals framed by the feature they treat)

**Origin.** The first E1 reply (09-11, STATUS) made two points, both confirmed on the live pages: the pages do not
explain how a disease's genes are chosen, and the proposals are not framed by the clinical feature they address. On
«neurofibromatosis» 142 of 158 associated genes come from Open Targets animal models (`ot_assoc:animal_model`,
IMPC knockout mice with a similar phenotype; `GENES_ANIMAL` in `graph.py`), most unrelated to NF1, and they feed the
shared-genes line (carbetocin through Noonan syndrome). Its direct extensions are antihypertensives from
«hypertension» (R7 showed this is a PrimeKG disease–disease edge, and that extensions from a feature are mostly right
treatments of that feature, so they are kept); sorafenib appears only in its trial list, mapped to the whole disease.
G3 changes evidence and is measured; F1 only changes how the same candidates are presented.

### G3: disease genes without animal models

**Report before any result:** for all 10,042 page diseases, and for the test diseases of the benchmark, the areas and
the external exam: genes per source (`disease_protein`, Open Targets genetic, animal, expression), the number of
diseases whose genes are ≥ 50 % animal-model only, and how many shared-genes candidates on the website rest on at
least one animal-only gene.

**Variants, fixed now** (A and B change only the shared-genes line, in the evaluation and on the website, as R1b and
G1; the model is not touched):
- **G3a, animal models out of the line:** a gene–disease edge whose only source is `ot_assoc:animal_model` does not
  count for the shared-genes line, on either side of the comparison; the hypergeometric test is recomputed over the
  remaining edges (same population rule: non-hub genes with at least one disease; ≥ 3 shared genes; p < 10⁻⁵).
- **G3b, human evidence only:** as G3a, and edges whose only source is `ot_assoc:rna_expression` do not count either
  (PrimeKG `disease_protein` and Open Targets genetic association, genetic literature and somatic mutation remain).
- **G3c, model column:** metapath 22 («similar all (OT)», Table S2) recomputed with the G3a gene sets, model retrained
  with the production settings (`PRODUCTION`, five seeds), every other column unchanged.

**Decision rules, fixed now.** G3a and G3b: the four rules of G1 (removed candidates < 5 % on the benchmark and on the
areas, P29; on the external exam removed candidates hit no more than those kept; ≥ 20 added candidates not below the
current section beyond the 95 % interval; the section's external-exam hit rate not lower beyond the interval), with
G1's handling of uninformative sets. Choice: G3b if it passes, else G3a. G3c: adopted only if the paired difference in
Recall@100 (bootstrap over diseases, `evaluation/evidence_ci.py`) has a 95 % interval whose lower bound is above
−0.005 on both the benchmark and the areas, and the external-exam Recall@100 is not lower beyond its interval; if
adopted, the leaderboard and the benchmark prediction files are rebuilt (new release).
**Reported, not deciding:** the permutation null of the shared-genes line for the adopted variant (P38), and the
«neurofibromatosis» and the 22-10 / 08-11 reviewed pages before and after.

**Display, independent of the rule** (no hit rate; checked by hand): each disease page lists its genes grouped by
source with one line on what each source means (human genetics, PrimeKG curated associations, mouse models,
expression) and says which sources the shared-genes line uses; the Method page (three languages) explains the same.
Check: 10 random pages read in full, every gene in the right group.

**Implementation.** `evaluation/g3_animal_genes.py` (reuses `evaluation.evidence_ci` and the G1 code) →
`docs/G3_ANIMAL_GENES.md`; DECISIONS P93; if adopted, `web/build.py` and the Method page.

### F1: proposals framed by the feature they treat (display only)

No candidate is added, removed or reordered; the measured hit rates do not change. What changes is what each shown
proposal says about itself.
- **F1a, «for: …».** Each shown candidate names the disease it comes from (already in the page data: the neighbour
  diseases of a direct extension, the diseases of a shared-genes line). When that disease is a **feature** of the
  page's disease, the candidate says «for a feature of this disease: <name>», and the page groups such candidates by
  feature under the main list. A neighbour N is a feature of the page's disease D when N, through its MONDO
  cross-references (UMLS CUI), matches one of D's HPO phenotypes (current HPO annotations,
  `sources/hpo_current.py`, through HPO's UMLS cross-references). No threshold is tuned on hit rates.
- **F1b, trials with their own condition.** Each trial listed on a page shows the condition as registered on
  ClinicalTrials.gov (`sources/ctgov.py`, through the NCT identifiers of the Open Targets clinical records), so that
  a trial on plexiform neurofibromas or on MPNST is not read as a trial on the whole disease.
- **F1c, reaching the specific forms.** A page whose node merges several MONDO terms (as «neurofibromatosis», five
  terms) says so next to the title. Linking a predisposition syndrome to the tumours it predisposes to (NF1 → MPNST)
  is done only if MONDO or another open source states that relation; checking this is the first step, and without
  such a source F1c is only the note on merged terms.

**Checks, fixed now** (as R5–R8, by hand on the live data, seed 1): F1a — 20 random «feature» labels, at least 18
right; 20 random extensions not labelled as a feature, at most 2 that should have been. F1b — 20 random trials, the
shown condition matches ClinicalTrials.gov in all 20. F1a and F1b are released only if their checks pass; F1c's note
needs no check. Pages that the E1 experts are rating keep their candidates (F1 changes no ranking), so E1 is not
affected. Implementation: `web/build.py`, `web/public/app.js`, i18n texts (three languages); check results in
`docs/F1_FEATURE_FRAMING.md`; DECISIONS P94.

**Amendment, 09-11-2026 (home PC), before any F1 sample was drawn or checked.** (1) F1a route: the current HPO release
(`hp.obo` v2026-09-01, the release of the annotations already used; downloaded to `data/raw/hpo/`) no longer carries
UMLS cross-references, so the UMLS route cannot be built. Instead a neighbour N is a feature of D when one of N's MONDO
terms cross-references an HPO term (`xref: HP:` in MONDO) that is one of D's current HPO phenotypes, or, failing that,
when N's name or a MONDO exact synonym equals that phenotype's name or an HPO exact synonym (case-insensitive). Exact
match only (no HPO ancestors). The checks and their criteria are unchanged. (2) F1b source: `sources/ctgov.py` only
holds phase 2–3 trials with posted results; the Open Targets clinical records (`clinical_report`, AACT) carry every
trial's NCT id and its conditions as registered, and they are the records the page's trial lists come from, so they
are used; the check against ClinicalTrials.gov is unchanged. (3) F1c: HPO annotates NF1 with «malignant peripheral
nerve sheath tumor»; an HPO phenotype of D that is itself a disease with a page (same matching as (1)) is linked from
D's page as «features of this disease with their own page», which is the open-source statement F1c requires. Code:
`web/framing.py`, `evaluation/f1_apply.py`.

**Results (09-11-2026, home PC).** G3a and G3b do not pass (rule 1: removed candidates hit 5.5 % and 5.1 % on the
benchmark; rule 3: added candidates below the section); G3c does not pass (lower bounds −0.0117 benchmark, −0.0061
areas); the shared-genes line and the model stay as they are (`docs/G3_ANIMAL_GENES.md`, `docs/G3C_FEATURE.md`).
The gene display is released (check passed). F1a fails both checks and is not released; F1b passes (20/20, with the
registered ClinicalTrials.gov source; the amendment's Open Targets text failed first and was dropped); F1c released
(`docs/F1_FEATURE_FRAMING.md`). DECISIONS P93, P94.

---

## Registered 09-11-2026 (home PC, night), before any run: F2 (trials found through their registered conditions)

**Origin.** Checking the NF group's remark on sorafenib: it was tested in malignant peripheral nerve sheath tumour
(MPNST) inside two sarcoma trials (NCT00245102, phase 2, MPNST arm; NCT00837148, phase 2, MPNST among the registered
conditions), but the MPNST page (36459) lists neither: the Open Targets records attach those trials to other terms.
The page trial lists come only from Open Targets' disease mapping.

**Change (display only; no candidate, ranking, model column or practical-information count changes).** For every
Open Targets clinical-trial record (`clinical_report`, type CLINICAL_TRIAL), the conditions as registered on
ClinicalTrials.gov (API v2) are mapped to graph diseases by two routes: (1) the record's condition MeSH terms
(`conditionBrowseModule.meshes`, direct terms only, not ancestors) → MONDO by SSSOM exact match
(`sources.ids.xref_to_mondo`, as `sources/ctgov.py`); (2) the registered condition string equal (case-insensitive,
whitespace normalised) to a graph disease name or a MONDO exact synonym. Exact terms only: a trial registered for
«sarcoma» is not shown on a sarcoma subtype. A page then shows, under its trial list, the trials registered for its
disease (or its twins) that the list does not already contain, as «also registered for this disease», each with NCT
id, phase and registered conditions (drugs as mapped by Open Targets).

**Check, fixed now** (seed 1, by hand against ClinicalTrials.gov): 20 random added (page, trial) entries; the page's
disease must be one of the trial's registered conditions or a direct synonym of one; criterion at least 19 of 20 right.
Reported, not deciding: the number of added entries and pages, by route, and the MPNST page before and after (the two
sorafenib trials must appear; if they do not, the reason is reported). Released only if the check passes.
Implementation: `sources/ctgov.py` (conditions with MeSH for all record NCT ids), `web/framing.py`, `app.js`, i18n;
results in `docs/F2_TRIAL_CONDITIONS.md`; DECISIONS P95.

**Result F2 (09-11-2026):** 16/20 right, not passed, not released (`docs/F2_TRIAL_CONDITIONS.md`): the four errors
all come from route (1), because ClinicalTrials.gov's condition MeSH list includes terms it derives, not only the
registered conditions; the six route-(2) entries were right.

**Registered 09-11-2026, after seeing F2's sample (post hoc, declared as such): F2b.** As F2 with route (2) only (the
registered condition string equal to the disease name or a MONDO exact synonym). Check: a new random sample of 20
added entries (seed 2, drawn from F2b's own entries, the F2 sample's entries excluded), same criterion (≥ 19 of 20).
Released only if it passes. Results in `docs/F2B_TRIAL_CONDITIONS.md`; DECISIONS P95.

**Result F2b (09-11-2026):** 20/20, passed and released (`docs/F2B_TRIAL_CONDITIONS.md`, P95).

## Registered 11-11-2026, on the work PC, before any download of embeddings: N3 in full (Bioteque embeddings as model columns)

Completes N3 (above) now that Bioteque is back online. Read before registering, and nothing else: Bioteque's
documentation and its list of embeddings (`downloads/embeddings/embedding_universe.csv`, 1,041 metapath–dataset
embeddings, 128 dimensions each, with the number of nodes and the network-preservation score). No embedding was
downloaded and no hit rate or Recall was looked at. BQsupports is **not** used: the metapaths are fixed here.

**Excluded, by rule:** every metapath with a disease node (DIS: 249 of 1,041, including CPD-trt-DIS and the side-effect
paths CPD-cau-DIS), every metapath through PHC (ATC classes, which encode therapeutic use) and the cell-line
sensitivity paths (CLL, cancer-specific). What remains links drugs to genes and to other drugs only.

**Embeddings used, fixed now** (metapath, dataset; nodes with an embedding, drugs / genes; network preservation, cosine):

| | Metapath | Dataset | Drugs | Genes | Preservation |
|---|---|---|---|---|---|
| B1 | CPD-int-GEN | curated_targets | 7,338 | 2,244 | 1.00 |
| B2 | CPD-int-GEN-ppi-GEN | curated_targets-string | 5,098 | 11,588 | 0.97 |
| B3 | CPD-dwr-GEN | lincs_hetionet | 11,258 | 5,646 | 0.96 |
| B4 | CPD-upr-GEN | lincs_hetionet | 10,711 | 6,117 | 0.97 |
| B5 | CPD-dwr+upr-GEN-dwr+upr-CPD | lincs_hetionet-lincs_hetionet | 12,223 | – | 0.97 |

**Matching.** Drugs: Bioteque uses standard InChIKeys; OREVID drugs (DrugBank IDs) get theirs from
DrugBank, or through UniChem or ChEMBL when DrugBank has none; biologics without an InChIKey
have no embedding. Genes: Bioteque uses reviewed UniProt entries; OREVID genes map to them through HGNC's UniProt
cross-references; a gene with several entries takes, for each feature, the best of its entries. **Report before any
result:** for each embedding, the share of OREVID drugs, of benchmark test drugs and of the external exam's positive
pairs whose drug has an embedding, and the share of disease genes that have one.

**Columns, fixed now** (five, added to the production model; all computed per split from that split's training graph):
- **B1–B4, drug to disease genes:** for drug c and disease d, the mean of the three highest cosine similarities between
  c and the genes of d that have an embedding in that space (fewer if fewer exist); 0 when c has no embedding or no gene
  of d has one. The genes of d are the production model's (all sources, `GENES_ALL`; G3 was not adopted on 09-11).
- **B5, drug to the drugs of related diseases:** the highest cosine similarity between c and any other drug that the
  split's training graph indicates for a disease linked to d by metapath 4 (indicated for a disease that shares genes)
  or 6 (indicated for a neighbouring disease in the ontology; Table S2); 0 when none has an embedding. Masked exactly as
  those metapaths are, so a test disease's own indications never enter.

**Adoption rule (I4's, fixed now):** the five columns are adopted together only if Recall@100 on the no-prior-use
subset improves with a 95 % interval excluding 0 on **both** the benchmark (zero-shot, five seeds) and the areas, and
overall zero-shot Recall@100 does not fall by more than 0.01. **Reported, not deciding:** each column alone; the
external exam (all and non-obvious); the dated 2015 temporal test (T2); coverage-weighted results (pairs whose drug has
an embedding). If coverage of benchmark test drugs is below 30 % in every embedding, N3 is reported as uninformative
and not run further.

**Terms** (Patrick Aloy, 22-10): cite the Bioteque article (Fernández-Torras et al., Nat Commun 2022), do not modify the
embeddings, do not redistribute them; the code downloads them from Bioteque (`sources/bioteque.py`). Implementation:
`sources/bioteque.py` (download + matching → `data/ext/bioteque/`), `evaluation/n3_bioteque.py` →
`docs/N3_BIOTEQUE.md`; DECISIONS P96; if adopted, `graph.py` / `evaluation/txgnn.py` feature set, leaderboard, a new
release and the Method page.

**Result (run 11-11-2026, decided 12-12-2026):** not adopted (P96). Coverage passed the 30 % floor; no-prior-use Recall@100 +0.0274 (+0.0000 to +0.0760) on the benchmark and +0.0112 (−0.0190 to +0.0448) on the areas, so the rule's «interval excluding 0 on both» fails on both. External exam +0.0007; dated 2015 temporal test +0.0053 (−0.0038 to +0.0150), reported only. `docs/N3_BIOTEQUE.md`.

---

## Registered 11-11-2026 (home PC), before any download: Q1 (targets predicted from chemical structure, QSAR)

**Origin.** Author's request (11-11). Measured off-targets (P1/P1b) found new drugs better than chance on the
temporal set but added nothing to the model; chemical similarity as metapaths did not help (TXGNN_EVALUATION).
Q1 asks whether targets *predicted* from structure, which reach drugs with few or no measured activities, do.

**Training data, fixed now:** ChEMBL 37 (`chembl_37_sqlite.tar.gz`, EBI FTP; CC BY-SA 3.0, attribution): activities
with `pchembl_value` ≥ 6 (IC50, Ki, Kd, EC50), on targets of type SINGLE PROTEIN in *Homo sapiens*, no
`data_validity_comment`, not flagged `potential_duplicate`; compounds with a standard InChIKey and canonical SMILES;
each activity keeps the year of its document. ChEMBL's published per-target conformal models (ChEMBL 32) are not used:
they cannot be restricted by year and need old library versions.

**Model, fixed now (nearest neighbour, as SEA-like target prediction):** Morgan fingerprints radius 2, 2,048 bits (as
`sources/structure.py`). For drug c and target t, score(c, t) = the highest Tanimoto similarity between c and any
compound active on t, excluding compounds that share c's InChIKey connectivity block (first 14 characters: c itself,
its salts and stereoisomers). t is a **predicted target** of c when score ≥ 0.5. Predicted off-targets = predicted
targets that are not c's targets in the graph (`TARGET`). Drugs: graph drug nodes with an InChIKey and SMILES
(ChEMBL, as N3's matching); targets → genes through ChEMBL's UniProt mapping (`chembl_uniprot_mapping.txt`) and HGNC.
No threshold is tuned on any result.

**Column, fixed now:** Q(c, d) = log(1 + number of genes of d (`GENES_ALL`, the graph the model sees) among c's
predicted off-targets), as P1's column. For the temporal test only activities from documents published before 2015
are used (and the cutoff graph's genes and targets).

**Gate (P1b's, fixed now):** the column alone ranks the candidates; Recall@100 against random on (i) the benchmark's
no-prior-use positives (zero-shot 1–5) and (ii) the dated temporal 2015 no-prior-use positives
(`evaluation/p1_offtargets.py` `gate_sets`). **Passes** if the difference with random has a 95 % interval above 0 on
either set. **Model test, only if the gate passes:** the column added to the production model with I4's rule
(no-prior-use Recall@100 up with a 95 % interval excluding 0 on both the benchmark and the areas; overall zero-shot not
down by more than 0.01). **Reported, not deciding:** coverage (PrimeKG drugs with ≥ 1 predicted target and with ≥ 1
predicted off-target; share whose nearest active neighbour has Tanimoto ≥ 0.5, the applicability domain), the
external exam, and a hand check of 20 random predicted off-targets against ChEMBL / the literature.
Showing predicted targets on the website is a separate decision, not covered here. Implementation:
`sources/chembl_qsar.py` (download, extraction, predictions → `data/ext/qsar_targets.parquet`), `evaluation/q1_qsar.py`
→ `docs/Q1_QSAR.md`; DECISIONS P100 (P97 is MC1: both were numbered on different computers).

## Registered 13-11-2026, on the work PC, before any download: MC1, BL1–BL3, MX1, CC1 (from Every Cure's awesome list)

**Origin.** The 30 entries of https://github.com/everycure-org/awesome-ai-drug-repurposing (the list that includes
OREVID since 25-10) were checked against what OREVID already uses (DrugMechDB, Drug Repurposing Hub, PrimeKG, Open
Targets, Hetionet) or has ruled out (literature-mined graphs; rare-disease diagnosis; language models). Four items are
registered here; nothing was downloaded and no result was looked at.

### MC1: MeDIC (Medicines, Diseases, Indications and Contraindications; Every Cure / RENCI, NAR 2026)

Curated indications and contraindications taken only from regulatory sources, mapped to ontologies (MONDO among them),
downloadable from https://medic.renci.org (doi:10.1093/nar/gkaf1312).

**Step 0, licence (before anything else).** Record MeDIC's licence from the site or its repository. If it allows reuse
with attribution, MC1a–c may all run; if it is unclear or restrictive, only MC1a runs (an exam keeps the data local and
publishes only counts and scores) and the author asks Every Cure; MC1b and MC1c wait for that answer.

**Mapping.** Drugs by DrugBank / UNII / InChIKey / name, as `sources/drugcentral.py`; diseases by MONDO, else by the
cross-references MeDIC gives (UMLS, MeSH, DOID) → MONDO through `sources.ids.xref_to_mondo` (SSSOM exact). **Report
first:** MeDIC rows read, drugs and diseases mapped, graph pairs, and their overlap with PrimeKG indications, confirmed
Open Targets approvals, DrugCentral / MED-RT (L1) and the external exam.

- **MC1a, exam (as L1, P73).** Positives: MeDIC indications that are neither PrimeKG indications nor confirmed Open
  Targets approvals. Production model vs popularity, Recall@100 per disease, paired difference resampling diseases;
  **claim** if the interval is above 0. Reported: the same restricted to pairs that L1 does not already contain
  (MeDIC-only), and TxGNN on those pairs (split-1 model, as the external exam).
- **MC1b, approval status on the pages (display, as S1b, P92).** A drug that the pages call experimental,
  investigational or withdrawn but that MeDIC lists with a regulatory indication counts as an agency source for S1b
  («approved in some country»). Check: 20 random drugs that change label (seed 1) confirmed by hand on the regulator's
  page; released only if at least 19 of 20 are right (S1's 18/20 failed; S1b's agency rule is the bar).
- **MC1c, contraindications in the risk warning (display).** MeDIC contraindications join PrimeKG's in the warning
  rule (P15) for shown candidates. Reported: how many shown candidates gain a warning. Check: 20 random new warnings
  (seed 1) read against the label; released only if at least 18 of 20 are right.

Implementation: `sources/medic.py`, `evaluation/l_exams.py` (MC1a), `web/build.py` (MC1b, MC1c) →
`docs/MC1_MEDIC.md`; DECISIONS P97.

### BL1–BL3: three more published models on OREVID-bench

The preprint's Limitations say the comparison covers one graph neural network, one embedding model and simple
baselines. Three methods with public code are added as OREVID-bench entries (comparison only; nothing is adopted into
OREVID, and no ensemble is tried):
- **BL1 BioPathNet** (Hu et al., Nat Biomed Eng 2025; https://github.com/emyyue/BioPathNet), path-based GNN;
- **BL2 DREAMwalk** (Bang et al., Nat Commun 2023; https://github.com/eugenebang/DREAMwalk), multi-layer random walks;
- **BL3 KGML-xDTD** (Ma et al., GigaScience 2023; https://github.com/chunyuma/KGML-xDTD), graph learning with paths.

**Protocol, fixed now (as I5).** Each model is trained on every split's PrimeKG training edges (the graph TxGNN and
RotatE see), with its official code and defaults; hyperparameters only from a small grid written in the model's
`docs/` file before it is run, chosen on zero-shot seed 1 alone, then unchanged on seeds 2–5, the nine areas and the
external exam. Predictions in OREVID-bench format, evaluated with `bench.py` and `cluster_ci.py`, added to the
leaderboard. **Stop rules:** a model whose method cannot take PrimeKG without changing the method itself (e.g.
KGML-xDTD's dependence on RTX-KG2 and its own pretrained paths) is reported as «not adaptable» with the reason; if one
split takes more than 6 hours on the RTX 3060, only zero-shot seeds 1–5 are run and that is stated. Results go to the
leaderboard and, if the JCIM review allows, to Table 1. Implementation: `benchmark/baselines/<model>/` (wrapper and
conversion only), `docs/BL_BASELINES.md`; DECISIONS P98.

### MX1: Every Cure's MATRIX (comparison)

OREVID's goal includes an honest comparison with MATRIX (https://github.com/everycure-org/matrix, on EC-KG,
https://github.com/everycure-org/ec-kg). Retraining MATRIX on OREVID-bench is out of scope. **Step 1, feasibility
report:** licence of code, graph and any published scores; whether Every Cure publishes ranked drug–disease scores;
how many of OREVID's test diseases and drugs map to them; and which of OREVID's exams are **absent from MATRIX's
training data** (EC-KG includes many indication sources, so the external exam and L1 may be in it). **Run only if** a
set of at least 50 positive pairs is absent from both systems' training data; then Recall@100 per disease, paired
difference resampling diseases, reported both ways (no adoption: comparison only). Otherwise the report states why no
fair comparison exists. Implementation: `evaluation/mx1_matrix.py` → `docs/MX1_MATRIX.md`; DECISIONS P99.

### CC1: two clinical repurposing successes as positive controls (reported only)

From the list's «Clinical successes»: **lenalidomide (with dexamethasone) for Rosai–Dorfman–Destombes disease** and
**botulinum toxin A for major depressive disorder**. Report, for the production model and for the 2015 temporal model:
the drug's rank on the disease's page, the section it falls in (shown, hidden, below the top 25), its evidence lines,
and whether the pair is already a training label (then it is not a control). Two cases decide nothing; they are
reported in `docs/CC1_CONTROLS.md` and may be cited as illustrations only.

## Registered 12-12-2026 (home PC), before any run: R8d (cancer-predisposition syndromes) and R10 (labels that warn against a candidate)

**Origin.** Before writing to clinicians, the author asked for a review of 22 disease pages as an expert in each
disease would read them (12-12; notes kept on the home PC, not public). Only 3–4 pages held up. Two kinds of wrong
entries matter most because they are dangerous or plainly absurd for a clinician, and both have a mechanical cause:

1. **Chemotherapy on Diamond-Blackfan anaemia** (tegafur, capecitabine, docetaxel, daunorubicin…, through genes shared
   with gastric, prostate and breast carcinomas and leukaemias). R8c (P91) should hide them, but R8c counts as
   neoplastic every descendant of the graph root «hereditary neoplastic syndrome», and Diamond-Blackfan anaemia sits
   there through «polymalformative genetic syndrome with increased risk of developing cancer». The page is treated as
   a cancer, so R8c does not act. 183 graph diseases (105 with a page) are neoplastic for R8c only through that root
   or through MONDO:0023370 «neoplastic disease or syndrome», and not under «cancer», «benign neoplasm» or MONDO:0005070
   «neoplasm». They are mixed: pure predisposition (Diamond-Blackfan anaemia, dyskeratosis congenita,
   Li-Fraumeni syndrome, xeroderma pigmentosum) next to syndromes whose own manifestations are tumours (tuberous
   sclerosis, neurofibromatosis, «susceptibility to» a given cancer).
2. **Candidates the drug's own label warns against**: antidepressants (reboxetine, moclobemide, MAO inhibitors) on
   bipolar disorder, through anxiety disorder; vigabatrin and lamotrigine on myoclonic-atonic epilepsy; alteplase and
   tenecteplase on abdominal aortic aneurysm, through myocardial infarction and stroke. Nothing in the model reads
   the safety sections of labels; the P15 risk rule only uses PrimeKG contraindications of related diseases.

Not registered here (noted for later): antithyroid drugs on rheumatoid arthritis and insulin on multiple sclerosis
(the drug acts on what the diseases do not share: a «target among the shared genes» rule, R9, needs its own
registration); local anaesthetics on psoriasis through a PrimeKG indication for «dermatitis»; eye drugs on retinitis
pigmentosa through thousands of mostly animal-model genes (as G3).

### R8d: a cancer-predisposition syndrome is neoplastic only if tumours are a common manifestation

**Definition, fixed now.** A graph disease is neoplastic for R8c if it is (a) a descendant of the graph roots «cancer»
or «benign neoplasm», or under MONDO:0005070 «neoplasm» in the full MONDO (as R8c); or (b) neoplastic for R8c only
through «hereditary neoplastic syndrome» or MONDO:0023370, **and** tumours are a common manifestation: its name
contains a word of R8b's list (`NAME_WORDS` in `evaluation/r8_check.py`) or «polyposis», «hamartoma»,
«neurofibromatosis», «tumor», «tumour»; or the current HPO annotations (`data/ext/hpo_current.parquet`) give a
phenotype under HP:0002664 «Neoplasm» (`data/raw/hpo/hp.obo`, is_a) with frequency obligate, very frequent or
frequent (HP:0040280–HP:0040282), or a fraction or percentage of at least 30 %. Annotations without a frequency do
not count. Everything else of R8c (cancer drugs = ATC L01/L02; a candidate is hidden only if every significant
shared-genes disease that brings it is neoplastic; direct extensions are never hidden) is unchanged.

**Report first:** how many of the 183 nodes (105 pages) stay neoplastic and how many leave, with their names, and
explicitly Diamond-Blackfan anaemia, Li-Fraumeni syndrome, xeroderma pigmentosum, tuberous sclerosis,
neurofibromatosis type 1 and familial adenomatous polyposis (reported, not deciding).

**Criteria (as R8c):** on the pages that leave the neoplastic set, the newly hidden candidates must hit below 5 % on
the benchmark and on the areas (external reported); if fewer than 20 newly hidden candidates fall in the test sets,
those rates are reported and the decision rests on the manual check alone. **Manual check:** 20 random newly hidden
website entries (seed 3); wrong = the drug is an approved treatment, a guideline treatment or in a phase 2–3 trial
for a tumour or other manifestation of that syndrome (checked on ClinicalTrials.gov, the label or a guideline);
released only if at most 2 of 20 are wrong. The author decides on adoption.

Implementation: `evaluation/r8_check.py d` → `docs/R8D_PREDISPOSITION.md`; `web/build.py` (`cancer_rule_sets`);
DECISIONS P101.

**Result (12-12-2026):** not released (P101). 90 of the 183 nodes leave the neoplastic set (35 with a page), 101 candidates on 17 pages would be newly hidden; the hit rates are uninformative (0 of 13 on the areas) and the manual check fails, 13 of 20 wrong: for a cancer-predisposition syndrome the hidden drugs are the treatments of its own tumours. `docs/R8D_PREDISPOSITION.md`.

### R10: a candidate whose current US label warns against its use in the page's disease is removed and shown as a risk

**Source, fixed now.** openFDA drug labels already downloaded for N4 (`data/raw/openfda/drug-label-*.json.zip`, the
October 2026 files; public domain), read with `sources/drug_status.py`'s matching of drugs (`moiety`, single-substance
labels before combination products) and diseases (`disease_names`: graph name, twins, Open Targets exact synonyms;
names shorter than 4 characters left out). Sections read: `contraindications`, `boxed_warning`,
`warnings_and_cautions`, `warnings`. A new cache, `data/ext/fda_safety.parquet`, keeps those sections per label.

**Rule, fixed now.** For a candidate drug c on the page of disease d (shared-genes candidates and direct extensions,
the website's top 25): c is **flagged** if a sentence of those sections names d (whole-word match as `_pat`, with
`_qualifier_ok` for «type 1 / type 2») in a single-substance current label of c. Names of d's direct broader terms
are **not** used (a label warning about «seizures» would flag every epilepsy). Negated sentences («has not been
associated with…») do not flag. A flagged candidate leaves the list (no other drug takes its place, as R8c) and
appears under a «The label warns against this use» note with the sentence and the DailyMed link. Drugs already
indicated for d are not candidates and are untouched.

**Report first (not deciding):** flags per page (mean, maximum), pages with at least one flag, and whether the
motivating pairs are flagged: reboxetine, moclobemide and the other antidepressants shown on bipolar disorder;
vigabatrin and lamotrigine on myoclonic-atonic epilepsy; alteplase on abdominal aortic aneurysm.

**Criteria.**
(a) **Precision, manual:** 50 random flagged website pairs (seed 10), each read on the label page: right = the quoted
section warns against, restricts or calls for caution in using the drug in that disease; wrong = the match is
incidental (the disease named as an indication of another product, in a list of conditions studied, as an adverse
reaction frequency table heading, or a different disease with a shared word). Gate: at most 2 of 50 wrong (as D1's
release check).
(b) **It must not remove treatments:** on the benchmark (zero-shot 1–5), the areas and the external exam, flagged
candidates in the top 25 must hit less often than unflagged ones, and the hits removed must be under 2 % of all hits
in the top 25 of each test (reported with disease-level intervals).
Released only if (a) and (b) both pass; the author decides on adoption.

Relation to MC1c (MeDIC contraindications in the risk warning, registered 13-11): independent; if both are adopted,
a candidate flagged by either is removed. Relation to D1 (P56, «may worsen this disease» not released): D1 inferred
risk from contraindications of related diseases; R10 reads the label of the drug for the disease itself.

Implementation: `sources/fda_safety.py`, `evaluation/r10_labels.py` → `docs/R10_LABEL_WARNINGS.md`; `web/build.py`;
DECISIONS P102.

**Result (12-12-2026):** not released (P102). 330 flags on 176 pages; criterion (b) fails in the opposite direction (flagged candidates hit 69.9 % against 35.1 % on the benchmark and would remove 7-18 % of the top-25 hits) and criterion (a) fails (39 of 50 wrong). None of the five motivating pairs is flagged. `docs/R10_LABEL_WARNINGS.md`.

---

## Registered 12-12-2026 (home PC, night), before any run: R9 (a drug whose axis the page's disease does not share)

**Origin.** Error 3 of the page review (12-12): the rheumatoid arthritis page proposes methimazole, carbimazole and
dibromotyrosine through Graves disease and thyrotoxicosis; the multiple sclerosis page proposes insulin lispro and
glargine through type 1 diabetes. The shared genes are real (HLA, PTPN22, CTLA4 and the other autoimmunity genes), but
the drug acts on an organ axis the page's disease has nothing to do with.

**What this is not.** «The drug's target must be among the shared genes» was already tested and failed: P29 (expert
review) measured it and the removed subset hit 23 % against 22 % kept, no effect. R9 therefore keeps that filter only
as a control, re-measured on today's pipeline, and decides on a narrow curated rule of R5's shape instead.

- **R9a, control (reported, never adopted).** A shared-genes candidate whose drug has no target (`TARGET`) among the
  genes shared between the page's disease and the via disease. Reported: its hit rate against the kept candidates on
  the benchmark (zero-shot 1–5), the areas and the external exam, and how many website entries it would remove. This
  repeats P29 on the current graph and rules; if it again shows no difference, the «mechanistic coherence» family is
  closed and recorded as such.

- **R9b, axis-specific drugs (decided).** As R5 (P89), with a second table fixed now,
  `resources/axis_specific_drugs.csv`, built mechanically from the DrugBank ATC text of each graph drug:

  | ATC text (any level, lower-case substring) | Axis genes | Not counted when the text also says |
  |---|---|---|
  | `antithyroid preparations` | TPO, TSHR, TG, SLC5A5, DUOX2 | – |
  | `insulins and analogues` | INS, INSR, IGF1R | `glp-1`, `excl. insulins` |

  The second column of exclusions is part of the mechanical rule and was fixed before any hit rate was computed: a
  drug sold in a combination product inherits the partner's ATC text, which is how liraglutide and lixisenatide
  (GLP-1 agonists, widely studied in obesity, NASH and Alzheimer disease) first appeared in the list. The table that
  results has **16 drugs**: 7 thyroid (methimazole, carbimazole, propylthiouracil, methylthiouracil,
  benzylthiouracil, dibromotyrosine, potassium perchlorate) and 9 insulins. Matching by target instead of ATC was
  rejected because DrugBank gives dibromotyrosine, methylthiouracil, benzylthiouracil and insulin beef no useful
  target, and dibromotyrosine is one of the motivating cases.

  A candidate of that table is removed from a page when the page's disease — with its twins and its descendants, as
  R5 — has at least one associated gene (`GENES_ALL`) and none of them is an axis gene of the drug. Pages with no gene
  at all are untouched, and a drug already indicated, off-label or contraindicated there is not a candidate anyway.
  Removed candidates are listed under the page's «excluded» note, as R5's are.

  **Classes deliberately left out**, so the list is not widened after seeing results: thyroid hormones (liothyronine
  augments antidepressants in depression, a real off-label use the rule would hide), vasopressin and analogues
  (desmopressin releases von Willebrand factor and is used in haemophilia A, which the thirst axis does not explain),
  oral glucose-lowering drugs (metformin is studied in cancer and PCOS) and corticosteroids. Adding any of them needs
  its own registration.

**Criteria for R9b, fixed now (R5's).** (a) The removed subset must hit below 5 % on the benchmark (zero-shot 1–5) and
on the nine areas, with the external exam reported; if fewer than 20 removed candidates fall in a test set, that rate
is reported and the decision rests on the manual check. (b) Manual check: 20 random removed website entries (seed 9);
wrong = the drug is approved, a guideline treatment or in a phase 2–3 trial for that disease or a more specific form
of it. At most 2 of 20 wrong. Released only if both pass; the author decides on adoption.

**Reported, not deciding:** the motivating pairs (methimazole, carbimazole and dibromotyrosine on rheumatoid
arthritis; insulin lispro and glargine on multiple sclerosis) and whether each is removed; the number of pages and
entries affected; and the overlap between what R9a and R9b would remove.

Implementation: `resources/axis_specific_drugs.csv`, `evaluation/r9_axis.py` → `docs/R9_AXIS.md`; `web/build.py`
(`enzyme_rules` gains the second table) if adopted; DECISIONS P103.

**Result (12-12-2026):** R9b passes both criteria (20/20 manual, removed subset 0 % where measurable, all five motivating pairs removed) and is **adopted by the author's decision**: 95 entries off 40 pages, deployed with a note on each page saying why (`app.js?v=44`). R9a confirms P29 (removed candidates hit 22.7 % against 28.5 % kept) and is not adopted; the mechanistic-coherence family is closed. `docs/R9_AXIS.md`, `docs/R9_APPLIED.md`, DECISIONS P103.

---

## Registered 12-12-2026 (home PC, night), before any run: R8e (cancer drugs that do not match the syndrome's own tumours)

**Origin.** R8d failed its manual check (P101, 13 of 20 wrong) and the failure showed where the line actually is. On
Li-Fraumeni syndrome doxorubicin arrives through breast carcinoma, which **is** one of its tumours, so hiding it was
wrong. On Diamond-Blackfan anaemia the chemotherapy arrives through gastric, prostate and breast carcinoma, and none
of those is a tumour of that syndrome (its HPO annotations are acute myeloid leukaemia, colon adenocarcinoma, colon
cancer, malignant genitourinary tract tumour and myelodysplasia). R8e hides a cancer drug only when the tumours that
bring it are not the syndrome's own.

**Scope, fixed now.** Only pages whose disease is neoplastic for R8c **only** through «hereditary neoplastic
syndrome» or MONDO:0023370 (the 183 nodes of R8d, 105 with a page) **and** has at least one HPO neoplasm phenotype.
A syndrome with no neoplasm annotation is left alone: that is the R8d lesson, since Hoyeraal-Hreidarsson syndrome,
dysplastic nevus syndrome and Richter syndrome have none and are exactly where R8d hid the treatments of their own
tumours. Every other page keeps R8c unchanged.

**The syndrome's own tumours, fixed now.** The current HPO annotations of the page's disease (and its twins) under
HP:0002664 «Neoplasm», **at any frequency** (R8d showed a frequency threshold misleads). Each phenotype is turned
into graph diseases with the matching already released for F1c (`web/framing.py`: a disease stands for an HP term
through its MONDO `xref: HP:` or through an exact name or MONDO exact-synonym match), and the set is widened in both
directions along the ontology (`sources/hierarchy.py`): descendants, so «colon cancer» covers colon adenocarcinoma,
and ancestors, so a broad annotation such as «sarcoma» still protects osteosarcoma. Widening in both directions makes
the rule hide less, which is the safe side.

**Rule, fixed now.** On a page in scope, a shared-genes candidate is hidden when R8c's conditions hold (the drug is
ATC L01 or L02, it is not a direct extension, and every disease through which it passes the shared-genes test
(`valid_similar`) is neoplastic under R8c) **and** none of those diseases is a tumour of the syndrome as defined
above. A hidden candidate leaves the list and no other drug takes its place, as in R8c.

**Report first (not deciding):** how many of the 105 pages are in scope and how many are left alone for want of an
HPO neoplasm annotation; the tumours and the hidden candidates of Diamond-Blackfan anaemia, Li-Fraumeni syndrome,
dyskeratosis congenita, isolated hemihyperplasia, Hoyeraal-Hreidarsson syndrome and dysplastic nevus syndrome; and
the candidates R8d would have hidden that R8e keeps.

**Criteria (R8c's, as R8d).** (a) Hidden candidates must hit below 5 % on the benchmark (zero-shot 1–5) and on the
nine areas, external reported; if fewer than 20 hidden candidates fall in a test set, the rates are reported and the
decision rests on the manual check. (b) Manual check: 20 random newly hidden website entries (seed 5); wrong = the
drug is approved, a guideline treatment or in a phase 2–3 trial for a tumour or other manifestation of that syndrome,
checked on ClinicalTrials.gov, the label or a guideline, and cross-checked against the syndrome's HPO neoplasm
phenotypes and the drug's approvals as in P101. At most 2 of 20 wrong. Released only if both pass; the author decides.

Implementation: `evaluation/r8_check.py e` → `docs/R8E_SYNDROME_TUMOURS.md`; `web/build.py` (`cancer_rule_sets`,
`cancer_only`) if adopted; DECISIONS P104.

---

## Registered 12-12-2026 (home PC, night), before any run: R8f (ask about the drug, and read the whole tumour list)

**Origin.** R8e failed its manual check 7 of 20 (P104) for two reasons it also made visible. R8f keeps R8e's scope
rule — only the 183 nodes neoplastic through the syndrome branch, and only those with at least one tumour, so a
syndrome with no annotation is left alone — and changes the two broken parts.

**1. The question is about the drug, not about the disease that brings it.** On a page in scope, an L01/L02
candidate is hidden when every disease through which it passes the shared-genes test is neoplastic under R8c **and
the drug itself treats none of the syndrome's tumours**: no PrimeKG indication and no Open Targets clinical record at
phase 2 or later (phase 2, phase 3 or approved) for any disease in the syndrome's tumour set. This is what saves
melphalan on «neuroblastoma, susceptibility» and olaparib on «pancreatic cancer, susceptibility to», which R8e hid
because they arrived through another tumour.

**2. The tumour set is the union of three sources, fixed now:**
- the current HPO annotations under HP:0002664 «Neoplasm» at any frequency (R8e's source);
- the Orphanet phenotypes of the same disease (`data/ext/orphadata_phenotypes.parquet`) under the same HPO branch and
  at any frequency, which is what returns colorectal cancer to Peutz-Jeghers syndrome;
- **the tumour written in the page's own name**: the disease name with the qualifiers «susceptibility to»,
  «susceptibility», «predisposition to», «familial», «hereditary», «syndrome», «classic or attenuated» and leading or
  trailing punctuation removed; if what is left is the name or an exact MONDO synonym of a graph disease that is
  neoplastic under R8c, that disease is a tumour of the syndrome. This reads «nasopharyngeal carcinoma, susceptibility
  to» as nasopharyngeal carcinoma.
All three are matched to graph diseases as F1c does and widened along the ontology in both directions, as in R8e.

**Criteria (R8c's, unchanged).** (a) Hidden candidates hit below 5 % on the benchmark and on the areas, external
reported; with fewer than 20 hidden candidates in a test set the decision rests on the manual check. (b) 20 random
newly hidden website entries (seed 6), at most 2 wrong, where wrong = the drug is approved, a guideline treatment or
in a phase 2–3 trial for a tumour or other manifestation of that syndrome, cross-checked against the syndrome's
annotations and the drug's approvals as in P101 and P104. Released only if both pass.

**Reported, not deciding:** what each of the three sources adds; the six named syndromes of R8e plus Peutz-Jeghers
syndrome, familial adenomatous polyposis, dyskeratosis congenita, «neuroblastoma, susceptibility» and «pancreatic
cancer, susceptibility to»; and the entries R8e hid that R8f keeps.

**Known limit, stated now:** where all three sources are silent the rule still hides. Dyskeratosis congenita is the
clearest case — neither HPO nor Orphanet gives it the myelodysplasia and acute myeloid leukaemia it is known for, and
its name carries no tumour — so AML drugs will be hidden there and that will count as wrong in the check. If R8f
fails on cases of that kind only, the next step is not a fourth source but a display rule (R8g) that groups these
candidates instead of hiding them.

Implementation: `evaluation/r8_check.py f` → `docs/R8F_SYNDROME_TUMOURS.md`; `web/build.py` if adopted; DECISIONS P105.

---

## Registered 12-12-2026 (home PC, night), before any run: R8g (say what the cancer drugs on a predisposition syndrome are for)

**Origin.** R8d, R8e and R8f all failed, and together they say why: on a cancer-predisposition syndrome almost every
cancer drug can be defended as a treatment of one of the tumours the syndrome causes, so no filter is honest. What is
wrong is the page, which offers them as if they treated the syndrome itself. R8g changes what the page says and
removes nothing.

**Scope, fixed now.** Pages whose disease is neoplastic for R8c only through «hereditary neoplastic syndrome» or
MONDO:0023370 — the 183 nodes of R8d, 105 with a page. These are exactly the pages where R8c does not act, which is
why the chemotherapy on Diamond-Blackfan anaemia is there at all. No other page changes.

**Rule, fixed now (display only).** On such a page, a shown candidate that is an ATC L01 or L02 drug, is not a direct
extension, and passes the shared-genes test only through diseases that are neoplastic under R8c, is listed in a block
of its own under the candidate table, headed «cancer drugs, proposed through tumours that share genes with this
disease», with one sentence saying that they are treatments of those tumours and not of the disease of the page, and
that on a syndrome that predisposes to cancer they are relevant only if that tumour appears. Nothing is removed, the
order does not change, and the hit rates are untouched, so no hit-rate criterion applies.

**Check, fixed now.** 20 random entries of the new block (seed 7): right = the drug is an L01/L02 antineoplastic or
endocrine-therapy agent and every disease that brings it to the page is a neoplasm, so the sentence is true of it;
wrong = either is false. At most 2 of 20 wrong. **Reported:** pages and entries moved, the block of Diamond-Blackfan
anaemia, Li-Fraumeni syndrome and dyskeratosis congenita, and the pages in scope that gain no block.

Implementation: `web/build.py` (a `tumour_drug` flag on the candidate), `web/public/app.js`, i18n in three languages,
`evaluation/r8g_check.py` → `docs/R8G_TUMOUR_BLOCK.md`; DECISIONS P106.

**Result (12-12-2026):** adopted and deployed (P106). 398 entries on 43 pages; all 398 verified against the sentence, 0 wrong. `docs/R8G_TUMOUR_BLOCK.md`.

---

## Registered 12-12-2026 (home PC, night), before any run: R13 (a candidate the drug's own label already indicates)

**Origin.** Error 4 of the page review: certolizumab pegol is offered as a *candidate* for psoriasis although the FDA
approved it for plaque psoriasis in 2018 and its label says so; the same shape of error was noted for 5-fluorouracil
and irinotecan on pancreatic ductal adenocarcinoma. Nothing damages a specialist's trust faster than being offered a
drug they already prescribe. PrimeKG's indications are from 2023 DrugBank and Open Targets' approvals are incomplete,
but the current US labels are in the repository already (openFDA, October 2026) and N4 (P53) validated how to read
them.

**Rule, fixed now (display and data, no model change).** For every drug shown as a **candidate** on a page, the pair
is read with N4's reader (`sources/drug_status.find`): a current, single-substance US label of that drug whose
«indications and usage» names the page's disease — graph name, twin names or Open Targets exact synonyms, whole word,
the name within 120 characters after an indication cue («indicated for», «treatment of», …), the sentence not negated,
and N4's type-1 / type-2 qualifier check. When it does, the drug stops being a candidate on that page and is listed
among the page's approved uses as «approved according to the current US label», with the sentence and the DailyMed
link. Direct extensions and the exploratory list are not touched, and **the rule is applied on the website only**: it
reads a source that knows today's answer, so it must never enter the benchmark, the areas or the external exam, where
hidden indications are the positives. For that reason no hit-rate criterion applies, as for S1b (P92), F2b (P95) and
R8g (P106).

**Check, fixed now.** 20 random moved pairs (seed 8), each read on its DailyMed page: right = that label indicates
the drug for the page's disease or for a more specific form of it; wrong = the match is incidental, is about another
product, or the disease named is a different one. **At most 1 of 20 wrong**, a stricter bar than the usual 2 because
the rule asserts an approval and removes a candidate. Released only if it passes.

**Reported, not deciding:** pairs moved, pages affected, and whether certolizumab pegol on psoriasis, 5-fluorouracil
and irinotecan on pancreatic ductal adenocarcinoma are among them.

Implementation: `evaluation/r13_label_approvals.py` → `data/ext/label_approved_pairs.parquet`,
`docs/R13_LABEL_APPROVALS.md`; `web/build.py` if released; DECISIONS P107.

---

## Registered 12-12-2026 (home PC, night), before any run: R5d (nucleic-acid and gene therapies, the narrow part of R5b)

**Origin.** The Charcot-Marie-Tooth page offers nusinersen, an antisense oligonucleotide that raises SMN2 protein in
spinal muscular atrophy. It cannot do anything in a disease that is not caused by SMN1/SMN2. R5 (P89) would remove it,
but R5's table holds only enzyme replacement therapies and chaperones; the 68 therapies of R5b sit unused in
`resources/gene_specific_drugs_not_adopted.csv` because R5b and R5c blocked approved uses on complications and
umbrella terms — **tafamidis on «polyneuropathy», burosumab on «osteomalacia», CFTR modulators on CF-related
diabetes** (P86). Those three are a stabiliser, an antibody and small-molecule modulators: drugs whose effect reaches
beyond the gene. R5d keeps only the rows whose mechanism is the gene itself.

**Table, fixed now.** The rows of `resources/gene_specific_drugs_not_adopted.csv` whose `kind` is `antisense
oligonucleotide`, `siRNA`, `gene therapy` or `splicing modifier` — 28 drugs — copied unchanged into
`resources/gene_therapy_drugs.csv` with their genes. The rows whose kind is `protein replacement`, `CFTR modulator`,
`stabiliser`, `antibody` or `read-through agent` stay out, and so do the three drugs that failed in P86.

**Rule, fixed now.** R5's, unchanged: the drug is removed from a page when the disease, its twins and its descendants
have at least one associated gene (`GENES_ALL`) and none of them is a gene of that therapy; pages with no gene are
untouched; a drug already indicated, off-label or contraindicated there is not a candidate anyway. Removed drugs are
listed under the page's note, as R5's and R9b's are.

**Criteria, fixed now (R5's and R9b's).** (a) The removed subset must hit below 5 % on the benchmark (zero-shot 1–5)
and on the nine areas, external reported; with fewer than 20 removed candidates in a test set the decision rests on
the manual check. (b) 20 random removed website entries (seed 11), at most 2 wrong, where wrong = the drug is
approved, a guideline treatment or in a phase 2–3 trial for that disease or a more specific form of it. **Reported:**
nusinersen on Charcot-Marie-Tooth, and every removed pair whose disease is a complication or an umbrella term of the
disease the therapy is approved for, which is what sank R5b.

Implementation: `resources/gene_therapy_drugs.csv`, `evaluation/r5d_check.py` → `docs/R5D_GENE_THERAPIES.md`;
`web/build.py` (a third table for `enzyme_rules`) if adopted; DECISIONS P108.

**Result (12-12-2026):** adopted and deployed (P108). 327 entries on 311 pages; removed subset 0 % where measurable, manual check 0 of 20 wrong.

---

## Considered and **not** registered, 12-12-2026 (home PC, night): R9c (anti-VEGF agents as an axis)

The retinitis pigmentosa page offers pegaptanib, ranibizumab, aflibercept, verteporfin and brolucizumab through
macular degeneration, which the review called one of its worst entries. The obvious move was a third row in R9b's
axis table — ATC «antineovascularisation agents» with the VEGF-pathway genes — but the gene sets were checked first
and they rule it out in both directions:

| Page | Genes | VEGF-pathway genes present |
|---|---|---|
| retinitis pigmentosa | 1,755 | FLT1, PGF |
| exudative vitreoretinopathy | 1,796 | FLT1, PGF |
| retinopathy of prematurity | 275 | none |
| neovascular glaucoma | 215 | none |

The rule would be **inert where it is needed** — retinitis pigmentosa already carries FLT1 and PGF among the
1,755 genes that G3 showed are mostly animal models — and **harmful where it is not**: anti-VEGF injection is the
treatment of retinopathy of prematurity and of neovascular glaucoma, and both pages would lose it. R9b works on the
thyroid and insulin axes because the pages it acts on (rheumatoid arthritis, multiple sclerosis) have small, mostly
human gene sets without those genes. The axis table must not be extended to a class whose pathway genes are common in
animal-model gene sets. Not registered, not run.

---

## Registered 12-12-2026 (home PC, night), before any run: R14 (contraindications and class warnings as a risk note)

**Origin.** Error 3 of the page review: candidates that can worsen the disease appear with no warning at all — the
antidepressants on bipolar disorder are the clearest case. R10 tried to read this out of the labels automatically and
failed (P102, 39 of 50 wrong, and flagged candidates hit more), because naming a disease in a safety section usually
means the drug is used near it. R14 does the opposite: two **curated** sources, no automatic reading, and it warns
without removing anything, so no hit rate can move.

**Source 1, MED-RT (VA / NLM, public domain, already in `data/ext/medrt.parquet`).** Its `CI_with` relation, 5,371
drug–disease pairs. A shown candidate whose pair is there gets a risk note citing MED-RT.

**Source 2, four class warnings quoted from current US labels**, fixed now in `resources/class_warnings.csv`; each row
is a drug class by its DrugBank ATC text, a disease (the page's disease, its twins or a descendant of it), and the
sentence of a current label that supports it:

| ATC text | Disease | Quoted from |
|---|---|---|
| `antidepress` | bipolar disorder | «Activation of Mania/Hypomania: Screen patients for bipolar disorder.» (sertraline) |
| `beta blocking agents, non-selective` | asthma | «bronchial asthma» among the contraindications (propranolol) |
| `antipsychotic` | dementia | «Increased Mortality in Elderly Patients with Dementia-Related Psychosis» (boxed warning, fluphenazine) |
| `thiazolidinedione` | heart failure | «Initiation in patients with established NYHA Class III or IV heart failure» among the contraindications (pioglitazone) |

**Not covered, said plainly:** thrombolytics on abdominal aortic aneurysm and vigabatrin or lamotrigine on
myoclonic-atonic epilepsy, the other two cases of the review. The US labels contraindicate thrombolytics for an
**intracranial** aneurysm, not an abdominal aortic one, and say nothing about myoclonic seizures for vigabatrin or
lamotrigine; MED-RT has alteplase against brain aneurysm and tenecteplase against coronary aneurysm, neither of which
is the page's disease. Writing those rows from memory is not acceptable, so they wait for a citable source.

**Rule (display only).** A matching candidate keeps its place and gains a risk note that says what the warning is and
where it comes from, next to the existing P15 warning. Nothing is removed and nothing is reordered.

**Check, fixed now.** 20 random new notes (seed 13), at most 2 wrong: right = the drug belongs to that class or the
MED-RT pair is that drug and that disease, and the quoted source says what the note says. **Reported:** notes added,
pages affected, and the bipolar disorder page before and after.

Implementation: `resources/class_warnings.csv`, `evaluation/r14_warnings.py` → `docs/R14_WARNINGS.md`; `web/build.py`,
`app.js` and i18n if released; DECISIONS P109.

---

## Registered 13-12-2026 (home PC, night), before any run: R15 (a page with no candidate says what is known instead)

**Origin.** Error 5 of the page review: «pàgines buides o gairebé buides» — PMM2-CDG and Wolfram syndrome show
nothing. They are not empty: PMM2-CDG has 2 associated genes, acetazolamide in a phase 3 trial and 12 proposed
targets; Wolfram syndrome has 5 genes, seven drugs in phase 2 and 3 trials and 12 targets. What the page shows is an
empty table under «candidates», a one-line warning that there is little information, and a line saying 25 candidates
were hidden. 4,440 of the 10,042 pages have no candidate and no direct extension.

**Rule, fixed now (display only).** When a page has no candidate and no direct extension, the empty table is replaced
by a short block that states, from the page's own data and nothing else:
- that no drug passes the evidence rules, and how many of the model's top 25 were hidden for want of evidence;
- how many genes the disease has, and that the shared-genes line needs at least three in common with a disease that
  has an approved drug, which a disease with few genes rarely reaches;
- what is known anyway: the drugs already in trials for it, with their phase, and the number of proposed targets,
  each pointing at the section below that holds them.
Nothing is added, removed or reordered, and every number comes from the page's own fields.

**Check, fixed now.** 20 random pages of the 4,440 (seed 15): right = every number and claim in the block matches
that page's data (genes, hidden count, trial drugs and phases, targets) and the page indeed has no candidate and no
extension. At most 1 of 20 wrong, since the claims are arithmetic. **Reported:** how many of the 4,440 have trials
or targets to show and how many have neither.

Implementation: `web/public/app.js` and i18n in three languages (no change to `web/build.py`: the fields are already
on the page), `evaluation/r15_check.py` → `docs/R15_EMPTY_PAGES.md`; DECISIONS P110.

**Result (13-12-2026):** adopted and deployed (P110). 4,445 pages; all verified, 0 fail.

---

## Registered 13-12-2026 (home PC, night), before any run: R16 (the specific-therapy rules read human evidence only)

**Origin.** Cerliponase alfa, an enzyme replacement for TPP1 deficiency, is still offered on the Parkinson disease
page although R5 (P89) exists to stop exactly that. The reason is in the gene sets: Parkinson disease has 615
associated genes, TPP1 among them, but **only through an Open Targets animal model** — 282 of its genes are
animal-model links and TPP1 is not in the 325 with human evidence. The same holds for retinitis pigmentosa, where
1,651 of 1,755 genes come from mouse models. R5, R9b (P103) and R5d (P108) ask «is this gene a gene of the disease?»
and a mouse knockout answers yes for almost anything, so on a gene-rich page they never fire.

**Change, fixed now.** The gene test of those three rules — and only of those three; the shared-genes evidence line
is untouched, G3 decided that (P93) — reads **human evidence only**: `disease_protein` (PrimeKG's curated
associations) plus Open Targets `genetic_association`, `genetic_literature` and `somatic_mutation`. Open Targets
`animal_model` and `rna_expression` no longer count. In code, `GENES_SPECIFIC` in `web/build.py` stops being
`GENES_ALL`. Everything else of the three rules is unchanged: the disease, its twins and its descendants, pages with
no gene left alone, drugs already indicated untouched.

**Criteria, fixed now (R5's, applied to what changes).** The subset this adds to the removals must (a) hit below 5 %
on the benchmark (zero-shot 1–5) and on the nine areas, external reported, with the manual check deciding when fewer
than 20 of them fall in a test set; and (b) pass a manual check of 20 random newly removed website entries (seed 16),
at most 2 wrong, where wrong = the drug is approved, a guideline treatment or in a phase 2–3 trial for that disease
or a more specific form. **Reported:** entries added per table, pages affected, cerliponase alfa on Parkinson disease,
and any page that loses a therapy whose only link to the gene was a mouse model but where the therapy is in fact used.

Implementation: `web/build.py` (`GENES_SPECIFIC`), `evaluation/r16_check.py` → `docs/R16_HUMAN_GENES.md`;
DECISIONS P111.

**Result (13-12-2026):** adopted and deployed (P111). 380 entries added on 238 pages; 0 of 20 wrong, removed subset 0 % where measurable.

---

## Registered 13-12-2026 (home PC, night), before any run: R17 (the gene must *cause* the disease, not be associated with it)

**Origin.** R16 (P111) fixed most of it but not cerliponase alfa on Parkinson disease: TPP1 reaches that page through
a more specific form with human evidence, and «associated with human evidence» is not «causes». An enzyme replacement
works where the enzyme is deficient. GenCC (the Gene Curation Coalition, already in the repository for G1,
`data/ext/gencc.parquet`, 6,751 supported gene–disease pairs) is the curated answer to exactly that question, and it
gives TPP1 for neuronal ceroid lipofuscinosis and not for Parkinson disease, GBA for Gaucher disease, GLA for Fabry
disease and SMN1 for spinal muscular atrophy.

**Change, fixed now.** The gene test of R5, R9b and R5d — and only of those three — becomes: the therapy's gene must
be **GenCC `supported`** for the page's disease, for one of its twins or for one of its descendants. Pages with **no
GenCC-supported gene at all** are left alone, exactly as pages with no gene are left alone today, because there the
source says nothing rather than no. Everything else is unchanged.

**Criteria, fixed now (R5's, applied to what changes against R16).** (a) The entries this adds to the removals must
hit below 5 % on the benchmark and on the areas, external reported, with the manual check deciding when fewer than 20
fall in a test set; (b) 20 random newly removed website entries (seed 17), at most 2 wrong, where wrong = the drug is
approved, a guideline treatment or in a phase 2–3 trial for that disease or a more specific form. **Also reported, and
able to sink the item on its own:** the entries R16 removes that R17 would **bring back**, since GenCC's silence must
not undo removals that are already right, and cerliponase alfa on Parkinson disease and pegademase on pancreatic
ductal adenocarcinoma.

Implementation: `web/build.py` (a GenCC-based gene set for `GENES_SPECIFIC`), `evaluation/r17_check.py` →
`docs/R17_GENCC_GENES.md`; DECISIONS P112.

**Result (13-12-2026):** not adopted (P112). 2 of the 5 newly removed benchmark candidates are hidden treatments (40 %, limit 5 %), and 61 correct removals would be brought back. R16 stays.

---

## Considered and **not** registered, 13-12-2026 (home PC, night): two ideas that have no source yet

- **Photosensitisers out of the candidate lists.** Talaporfin appears on glioblastoma and on idiopathic pulmonary
  fibrosis, porfimer sodium on Li-Fraumeni syndrome. They are photodynamic agents: without a laser aimed at the
  lesion they do nothing. A rule in R9b's shape needs the class defined mechanically, and it cannot be: the ATC text
  «photodynamic» gives 6 drugs but not talaporfin (no ATC in the graph) and not verteporfin (classed as an
  antineovascularisation agent), and searching the current US labels for «laser light», «photodynamic therapy» or
  «photoactivated» gives only aminolevulinic acid and porfimer sodium, because the others have no US label here.
  Adding talaporfin by hand is curation without a paper trail. It needs a source for the class — DrugCentral's or
  ChEMBL's mechanism of action would be the place to look.
- **Antipsychotics on the epilepsies.** Loxapine is on the temporal lobe epilepsy page and antipsychotics lower the
  seizure threshold, which would be a fifth row of `resources/class_warnings.csv`. The sentence has to be quoted from
  a label, and the safety sections we hold for loxapine and chlorpromazine do not contain it (they may be beyond the
  20,000 characters kept per section). It needs the full label text, not the cache.

Still without any source after the night: thrombolytics on abdominal aortic aneurysm, and vigabatrin or lamotrigine
on myoclonic-atonic epilepsy (R14 states why).

---

## Registered 13-12-2026 (home PC), before any run: R18 (photosensitisers, which do nothing without a laser)

**Origin.** Talaporfin is a candidate on glioblastoma and on idiopathic pulmonary fibrosis, porfimer sodium is in the
tumour block of Li-Fraumeni syndrome. They are photodynamic agents: inert until a laser is aimed at the lesion. Last
night the class could not be defined mechanically (the plan says so under «Considered and not registered»); ChEMBL's
`drug_mechanism` table, in the ChEMBL 37 database downloaded for Q1, closes that gap.

**Class, fixed now.** A drug is a photosensitiser when **either** its ChEMBL mechanism of action contains
«photosensit» or «photodynamic» (temoporfin, talaporfin, fimaporfin, padeliporfin, padoporfin), **or** the indications
text of a current single-substance US label mentions «laser light», «laser illumination», «photodynamic therapy»,
«light activation» or «photoactivated» (aminolevulinic acid, porfimer sodium). The ATC route is **not** used: ATC
L01XD mixes photodynamic with radiation sensitisers and would pull in efaproxiral. Verteporfin stays out of the class
because neither source names it (ChEMBL calls it a DNA inhibitor), which is the conservative side.

**Rule, fixed now.** A photosensitiser is removed from a page unless the drug itself has, for that disease, one of its
twins, one of its descendants or one of its ontology neighbours, a PrimeKG indication or an Open Targets clinical
record at phase 2 or later. In other words it is shown only where photodynamic therapy has actually been tried on
that disease or next to it. Removed entries are listed under the page's note, as R5's, R9b's and R5d's are.

**Criteria, fixed now (R5's).** (a) The removed subset must hit below 5 % on the benchmark (zero-shot 1–5) and on the
nine areas, external reported; with fewer than 20 removed candidates in a test set the decision rests on the manual
check. (b) 20 random removed website entries (seed 18), at most 2 wrong, where wrong = the drug is approved, a
guideline treatment or in a phase 2–3 trial for that disease or a more specific form. **Reported:** the drugs in the
class and where each source found them, entries and pages affected, and talaporfin on glioblastoma and on idiopathic
pulmonary fibrosis.

Implementation: `resources/photosensitisers.csv` (built by the script, not by hand), `evaluation/r18_check.py` →
`docs/R18_PHOTOSENSITISERS.md`; `web/build.py` if adopted; DECISIONS P113.

**R18b, «where it has been tried» widened (declared post hoc, before its own sample).** R18 passes at the bar, 2 of 20 wrong, and both errors are the same thing: porfimer sodium is indicated for non-small cell lung carcinoma, and «lung sarcomatoid carcinoma» and «lymphoepithelioma-like lung carcinoma» are subtypes of it that sit two ontology steps away, so the one-step neighbourhood missed them. In R18b the set of diseases where a photosensitiser counts as tried is the diseases it is indicated or trialled for, **their descendants**, their twins and their one-step ontology neighbours with the descendants of those. Same criteria, new sample of 20, seed 20.

**Result (13-12-2026):** R18 adopted and deployed (P113), 381 entries on 311 pages, 2 of 20 wrong at a bar of 2. R18b not adopted: inert (14 entries) because porfimer sodium is indicated for the broad term «lung cancer».

---

## Registered 13-12-2026 (home PC), before any run: R13f, the last round of R13

R13 was withdrawn after four rounds (P107). Each round found a real bug in the label reader, and the fifth failure is
of its own kind: a disease named as a **risk** inside an indication sentence is read as the indication —
«postmenopausal women with osteoporosis at high risk for fracture» as an indication for bone fracture, and «to reduce
the risk of myocardial infarction, stroke, and unstable angina» as one for unstable angina.

**Change, fixed now.** In `find()`, and only when R13 calls it (`strict_population=True`, which N4 does not use), a
match is rejected when the text before it ends in «risk(s) of/for …» within 80 characters or «at … risk …» within 30.
Nothing else changes: same class of pairs, same rule, same bar of **at most 1 of 20 wrong**, new sample, seed 22.

**Stopping rule, fixed now.** This is the last round. If R13f fails, the idea is abandoned and recorded as abandoned;
no sixth variant is registered, whatever the next sample's errors turn out to be. If it passes, the pairs are applied
again and the item is released as R13f.

DECISIONS P107 (the same row, updated).

---

## Registered 13-12-2026 (home PC), before any run: R19 (MONDO's own hierarchy for the specific-therapy rules) and R17b

**Origin.** R17 was not adopted (P112) because two of the five candidates it newly removed in the benchmark were
real treatments: pegademase on «congenital combined immunodeficiency» and sebelipase alfa on «lysosomal lipid storage
disorder». Both are umbrella terms whose specific disease is a descendant — adenosine deaminase deficiency, lysosomal
acid lipase deficiency — and GenCC does link the gene to the specific disease. The rules never saw it:
`sources/hierarchy.py` is built from Open Targets parents and reaches 36 descendants of «congenital combined
immunodeficiency», **without** adenosine deaminase deficiency, while MONDO's own `is_a` reaches 67 **with** it.

**R19, fixed now.** The descendant set used by the gene test of R5, R9b, R5d and R16 — and only there; page
navigation and every other use of `sources/hierarchy.py` stay as they are — is taken from MONDO's `is_a` graph
(`data/raw/mondo/mondo.obo`), mapped to graph nodes through their MONDO ids, in union with the current one. The
union, never the replacement, so no descendant that the rules see today is lost.

**Criteria for R19, fixed now.** It can only make the gene sets larger and so remove **less**, so the risk is losing
good removals. (a) Report the entries it brings back, with the hit rate of that subset on the benchmark, the areas
and the external exam. (b) Manual check of 20 random brought-back entries (seed 23): wrong = the drug should have
stayed removed, that is its gene has nothing to do with the disease, its twins or its descendants. At most 2 of 20
wrong. Released only if (b) passes.

**R17b, conditional and fixed now.** If R19 is released, R17 is run again on top of it, unchanged in every other
respect: the gene test asks GenCC whether the gene causes the disease, pages with no GenCC-supported gene are left
alone, and the criteria are R17's — the newly removed subset below 5 % on the benchmark and on the areas, and 20
random newly removed entries (seed 24) with at most 2 wrong. **Reported:** whether pegademase on congenital combined
immunodeficiency and sebelipase alfa on lysosomal lipid storage disorder are kept this time, and cerliponase alfa on
Parkinson disease and pegademase on pancreatic ductal adenocarcinoma.

Implementation: `sources/hierarchy.py` (`mondo_children`), `web/build.py`, `evaluation/r19_check.py` →
`docs/R19_MONDO_HIERARCHY.md` and `docs/R17B_GENCC_GENES.md`; DECISIONS P114 (R19) and P112 (R17b, same row).

---

## Registered 13-12-2026 (home PC), before any run: R20 (drugs that lower the seizure threshold, on the epilepsies)

**Origin.** Loxapine sits on the temporal lobe epilepsy page with no warning, and the review named it. R14 could not
cover it because the sentence was not in the four safety sections we had cached for loxapine and chlorpromazine; it
is there for 79 other drugs, which is enough to make the rule per-drug and sourced by each drug's own label instead
of by a hand-written class.

**Why this is not R10.** R10 (P102) flagged a candidate whenever any safety section named the page's disease, and it
failed because a label names a disease when the drug is used in it or near it. R20 names one hazard, matches it to
one family of diseases, quotes the sentence, and **removes nothing**: it is a risk note, like R14's.

**Class, fixed now.** A drug is in it when `contraindications`, `boxed_warning`, `warnings_and_cautions` or
`warnings` of a current single-substance US label contains a sentence matching `(lower|reduce)\w* (the )?(seizure|
convulsive) threshold`, or «history of seizures» within 120 characters of «caution». The sentence found is the one
quoted on the page, with the label's name and its DailyMed link.

**Scope, fixed now.** Pages whose disease is «epilepsy», «seizure» or a descendant of either under R19's hierarchy
(MONDO's `is_a` in union with the Open Targets parents), or whose name contains «epilep» or «seizure». Nothing else.

**Rule, fixed now (display only).** A shown candidate or direct extension of such a page that is in the class gets a
risk note saying the label warns it can lower the seizure threshold, with the quoted sentence and the link. Nothing
is removed and nothing is reordered, so no hit rate can move and none is measured.

**Check, fixed now.** 20 random notes (seed 25): right = the quoted sentence is about seizures or the convulsive
threshold and the page's disease is an epilepsy or a seizure disorder; wrong = either is false, for instance a
sentence that only mentions seizures as an adverse event of the drug in another context. At most 2 of 20 wrong.
**Reported:** drugs in the class, pages and notes, and loxapine on temporal lobe epilepsy.

Implementation: `evaluation/r20_seizure.py` → `data/ext/seizure_warnings.parquet`, `docs/R20_SEIZURE.md`;
`web/build.py`, `app.js` and i18n if released; DECISIONS P115.

**R20b, the scope and the cache (declared post hoc, before its own sample).** R20 failed 8 of 20, all of them pages that are not epilepsies: «descendants of epilepsy or seizure» under MONDO's hierarchy includes spastic paraplegias, Charcot-Marie-Tooth variants and intellectual disability. In R20b a page is in scope when **its current HPO annotations include a seizure phenotype** (HP:0001250 «Seizure» or a descendant of it) or its name contains «epilep» or «seizure». The class gains the labels' `precautions` section, which is where older labels, loxapine's among them, keep the sentence. Same rule, same bar of at most 2 of 20 wrong, new sample, seed 26.

**R20c, the narrowest scope, and the last attempt (declared post hoc, before its own sample).** R20b failed 11 of 20: HPO annotates a seizure phenotype for any syndrome in which seizures have been reported, so Behçet disease and autism came into scope and the note landed on prednisone and risperidone, which treat them. In R20c a page is in scope **only when its own name contains «epilep», «seizure», «spasms» or «convulsi»** — nothing from the ontology, nothing from the phenotypes. Same class, same rule, same bar of at most 2 of 20 wrong, new sample, seed 27. **Stopping rule: if R20c fails, the idea is abandoned and recorded as abandoned; no fourth variant.**

## What to update after each item

DECISIONS (new entries P41…, one per item), STATUS, the Claude Doc of the preprint (re-export to
`docs/preprint/`; new version on Preprints.org), the website (Method page and help texts in three languages)
and, for I1/I5, OREVID-bench (leaderboard and a release with the new prediction files).
