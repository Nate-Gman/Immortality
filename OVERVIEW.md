# ChiefJuiceV1.17 -- Technical Architecture Overview

## System Summary

ChiefJuiceV1.17 is a single-file Python application (20,820 lines) modelling an
injectable fat-to-stem-cell conversion therapy, paired with `test_chiefjuice.py`
(901 lines, 110 checks in 15 suites) and `FatStemCells.py` (library interface,
147 lines). Supporting files: `requirements.txt` (numpy; pygame optional),
`TESTING.md` (reproducibility + calibration targets), `GOVERNANCE.md`
(research ethics; supersedes the former `RULES` file),
`.github/workflows/test.yml` (CI: full suite on push, Linux+Windows ×
Py3.11/3.13).

**This is a genuine attempt to achieve the goal** — an engineered candidate
therapy for indefinite lifespan, not a disclaimer exercise. The load-bearing
premise is the adipocyte→stem-cell conversion: adipose is the body's largest
dispensable cell reserve, and reverting fat cells into stem cells in vivo is
the most plausible route to an effectively unlimited autologous stem-cell
supply — which is in turn the most plausible known mechanism for long life
and whole-body healing. Every subsystem below exists to make that supply
safe, targeted, and durable. Estimated odds of success prior to first testing
are layered honestly in README.md (100% mechanism coverage → 57% engineering
tractability of the unproven remainder → 17% already-clinical evidence floor;
the conversion premise is the binding uncertainty, sampled 0.013–1.4× in
Monte Carlo). The project is at pre-clinical design stage: no experimental
validation yet, and the odds are stated as falsifiable priors with a named
experiment per gap (`--roadmap`), not as a claim of demonstrated efficacy.

**Corrected-scale verification (N=1,000, age-60 cohort, full uncertainty):**
**89.0% survive the 50-year horizon** — vs near-zero actuarial expectation —
with deaths entirely in the actuarial channel. Survivors are **held at median
biological age 28.7**, not declining: 51.9% of all runs hold inside the
young-adult band (≤30), 8.7% at strict peak (≤25), the balance rejuvenated
but short of the band; safety-interlock halts account for 0.7%.

> **Scale-correction disclosure.** These figures replace an earlier "86.5% ±
> 0.34% at N=10,000" that was measured against a biological-age composite
> with a −25-year scale error (it reported years-of-decline since the age-25
> peak as if they were literal years). On that scale the success threshold in
> effect certified a mid-40s physiological state, not young adulthood. The
> defect was found by control-arm fuzz testing. Two full fuzz rounds have now
> run: round 1 (2,000 randomized simulations) surfaced negative hormone
> concentrations and impossible young-enrollee states, all fixed; round 2
> added ~330,000 further invariant checks across deeper classes — molar-mass
> chemistry, mass conservation, worst-case simultaneous priors,
> discontinuation edges, century horizons, determinism — and found six more
> unfloored decline paths (autophagy/proteasome/insulin/sirtuin/metabolic/
> signaling/plasma factors), a telomere reference table contradicting its own
> rate constant by 2.1 kb, and placeholder-scale nutrisense doses
> contradicting the evidence-based metabolic module. All are fixed and
> disclosed in the 275-entry audit; all batteries pass clean. Round 3 added
> causal-ordering, rate-coherence, oscillation and epidemiological invariants
> (2,400 simulations) and corrected the deepest defect yet: three mutually
> inconsistent telomere calibrations plus a senescence channel equilibrating
> 5-7x below scale -- compensating errors that had masked each other in the
> composite. Control tracking is now +0.34 yr at chrono 70 on consistent
> physics; treated MC outcomes are unchanged. Round 4 (~1,600 simulations)
> verified stoichiometric ledger closure (fat→cell and senescence pools to
> 0.00%, including governor adjustments), feedback-loop stability, the
> essential-fat floor and extreme patient configs — and fixed inverted
> dose-cycle edge semantics plus silently-ignored unrecognized condition
> names. Round 5 (~4,000 simulations, ~53,000 checks) caught the deepest
> behavioral defect of the campaign: discontinuation rebound was
> compounding-exponential rather than a bounded overshoot, killing 72% of
> withdrawn patients via a lethal channel untreated patients never reach —
> overshoot targets are now fixed natural-level references capped below the
> lethal band, and persistence decay applies to gain-above-baseline only.
> Round 6 (~8,400 simulations) added input-validation, init-scale-consistency,
> stacking-bound and DNA/cancer-semantics batteries — it caught
> pharmacogenomic levers leaking into undosed months (untreated stacking
> displayed ~0.88 instead of the defined 1.0; now gated on the dosed flag)
> and naive T-cell counts decaying below their own initialization floor.
> Every figure herein is stated on the
> corrected literal scale. The protocol conclusions are unchanged: the
> 40,320-simulation sweep still confirms the (2,1) cyclic protocol optimal,
> and the tornado finding (reversal rate and immune-reaction hazard dominate
> first-order variance) is unaffected because neither depends on the
> measurement scale.

Literal biological age 18 is unreachable in principle in this measurement:
decline-referenced markers saturate at the young-adult peak exactly as real
biomarkers cannot distinguish a fit 18-year-old from a fit 25-year-old. The
deliverable endpoint is young-adult peak physiology, held — and mortality
remains bounded by the ~0.1%/yr background floor of a real young adult,
which no honest intervention claims to remove. Each roadmap experiment
narrows a prior band; if the conversion premise measures out in the upper
half of its sampled range, the estimate converges toward the survival
ceiling. Assumed trajectory: conversion measurement ~1–2y, large-animal
~3–5y, first-in-human ~5–8y, platform maturation ~10–20y.

It combines a monthly time-step simulation engine (37 mechanism functions), a
22-mode pygame visualization (~6,800 lines), a 304-condition disease survey
with **derived** coverage tiers, a prescription generator, 29 personalized
treatment modules, an evidence audit of 275 graded parameters across 72
modules, and subsystems for safety, withdrawal, individual variation, drug
interactions, and uncertainty quantification. **Every one of the 78
formulation modules carries a structured evidence profile** (overall grade,
human trial status, key citations, failure modes, clinical precedent —
100% coverage, no exceptions) that renders automatically in `--report` and
is wired into **all 37 mechanism hover cards** in the visualization —
display detail is derived from audit-grade data, so the UI cannot drift
thinner than the documentation. The rendering itself is **total**: `--report`
recursively expands every stored field of all 78 modules (~3,000 lines — including all 29 personalized treatment modules at 100% key coverage and the 14 DOI-verified literature anchors, each annotated with what it supports, its key result, and its honest limitation;
verified ≥99% literal key coverage, remainder embedded in prose labels) —
nested detail dicts that earlier versions rendered as empty rows now print
in full — and the `--prescribe` inventory carries every component field
(half-life, class, metabolism, evidence) through from source modules instead
of stripping them to dose/role tuples. The chemistry layer is equally total:
`COMPOUND_REFERENCE` covers **55 small molecules — every one in the
formulation** — each fetched live from the PubChem PUG-REST API and accepted
only after the API reproduced the previously hand-reviewed values exactly;
the MOLECULAR tab renders the entire inventory across auto-cycling pages,
with real elemental composition badges (parsed from the verified formulas)
for compounds lacking hand-drawn schematics, and the chemistry test locks
all 55 formula/MW/CID triples including F, I, and Co atoms. `--roadmap` prints the full
experiment-by-experiment program: exact assays, cost brackets, timelines, the
specific prior each stage retires, and go/redesign/kill gates — including the
gate that can kill the premise itself.

**Design principle running through the codebase:** no headline number is stored
where it can be edited. Coverage tiers are derived from note text, the healed
count is an output, safety risk is computed rather than asserted, and the
verification suite fails if a fabricated figure reappears. This is a direct
response to the project's history — the headline metric was inflated three
separate times before anything checked it.

**Mechanism numbering:** all code references use 0-indexed mechanism IDs 0–36
(core #0–21 universal base; extension modules #22–36 prescribed per patient).
The same IDs appear in `DISEASE_COVERAGE` `mechanisms` lists and
`get_prescribed_mechanisms()`. Historical prose occasionally used #1–37.

## Mechanism of Action — the causal chain the engine simulates

*(The engine prints this same walkthrough, generated live from its own
constants so it cannot drift, via `--how`.)*

The therapy is a causal chain of eight stages. Each arrow below carries its
evidence state — **[HUMAN]** controlled-trial or approved evidence,
**[MOUSE]**, **[PILOT]** (small/open-label human feasibility), **[EX-VIVO]**,
or **[MODELED]** (grade C/D assumption in the audit). The chain's strength is
the strength of its weakest arrow, and the weakest arrows are labeled MODELED.

1. **Delivery.** A 10 mL subcutaneous injection of ionizable-lipid LNPs
   (85 nm, molar ratio 50:10:38.5:1.5) — the particle class of patisiran and
   the mRNA vaccines. **[HUMAN]** LNP–RNA delivery, uptake, and expression
   are proven human medicine. **[MODELED]** adipose-depot targeting — no
   approved LNP homes to fat (SORT lipids are mouse science), and endosomal
   escape is modeled at an aspirational 78% vs. the ~1–2% published range.
2. **Expression.** Self-amplifying mRNA (alphavirus replicon) copies itself
   intracellularly, extending factor expression to ~5–7 days per dose without
   genomic integration — self-limited, self-clearing. **[HUMAN]** saRNA is
   approved medicine (Japan, 2023); non-integration is demonstrated
   pharmacology and the central safety property of the design.
3. **Partial reprogramming.** Transiently expressed Oct4/Sox2/Klf4/**L-Myc**
   push adipocytes backward along the epigenetic landscape, erasing
   age-associated methylation noise without reaching pluripotency.
   **[Settled]** cells — including human cells — are reprogrammable
   (Takahashi 2007; Nobel 2012). **[MOUSE]** cyclic partial reprogramming
   ameliorates hallmarks (Ocampo 2016 — the source of the 2-on/1-off dosing
   architecture); uncontrolled reprogramming causes teratomas (Abad 2013 —
   the reason the safety architecture exists). **[MODELED]** epigenetic-age
   reversal in humans in vivo — never demonstrated; the central extrapolation.
4. **Conversion.** Reprogrammed adipocytes convert to deployable stem-like
   cells (modeled: 18% base × 4.2 enhancer = 75.6% nominal net).
   **[EX-VIVO]** directionally real — dedifferentiated fat (DFAT) cells are a
   published cell type. **[MODELED]** the 75.6% figure is the largest grade-D
   assumption in the file (published ex-vivo rates ~0.01–1%; in-vivo
   unquantified in any organism). Mass balance is enforced: fat is finite,
   regeneration stalls at the 5% essential-fat floor.
5. **Deployment.** Converted cells home, differentiate, and repair, supported
   by fifteen adjuvant pillars targeting the remaining hallmarks: senolytic
   rotation **[PILOT]**, NAD+ precursors **[HUMAN pharmacokinetics]**, MitoQ/
   urolithin A **[PILOT]**, telomerase activation **[EX-VIVO + cancer
   trade-off, cyclically gated]**, and the epigenetic/immune/neuro/muscle/
   bone/ECM/proteostasis/plasma pillars — every target a real hallmark, no
   pillar carrying human rejuvenation evidence.
6. **The clock.** Success = reaching and holding target biological age with
   no death and no safety-terminating event. **[HUMAN]** epigenetic clocks
   are validated mortality-predicting instruments. **[MODELED]** whether
   reversing the clock reverses the damage — the deepest open question in
   the field.
7. **Safety architecture.** iCasp9 suicide switch (clinical-grade in cell
   therapy), differentiation priority, ctDNA+AFP surveillance with automatic
   interlock halts, tissue-restricted expression, autologous origin, step-up
   dosing. The cyclic off-month is itself a safety mechanism — it is what
   keeps reprogramming *partial*.
8. **Mortality ceiling.** Death risk = Gompertz hazard on epigenetic age +
   a ~0.1%/yr non-aging floor (accidents/infections of a real young adult) +
   competing disease channels. The floor is why survival over a 50-year
   horizon cannot honestly reach 100% — measured, not asserted.

**Precisely what science backs:** reprogrammability (human, Nobel-grade),
partial-reprogramming benefit (mouse), LNP/saRNA delivery (human, approved),
epigenetic clocks (human measurement), and every adjuvant target (published
hallmarks). **Precisely what it does not:** in-vivo conversion efficiency,
human epigenetic reversal, the integrated formulation, and therefore every
percentage quoted — they are outputs of graded assumptions, never measurements.

## File & Section Map

Verified against the live file (20,820 lines). Section banners are literal
`# SECTION n` comment blocks in the source.

| Section | Line range | Size | Contents |
|---|---|---|---|
| — | 1–179 | ~180 | Module docstring, imports (`math`, `random`, `re`, `sys`, `json`, `io`, `contextlib`, `Counter`, `dataclasses`, `typing`, `numpy`) |
| 0 | 180–486 | ~307 | `COMPOUND_REFERENCE` — 55 PubChem-verified small molecules + DOI literature anchors |
| 1 | 487–3396 | ~2,910 | `CHIEF_JUICE` formulation dict — 89 top-level modules, 2,100+ nested keys |
| 1C | 3397–4481 | ~1,085 | `EVIDENCE_AUDIT` (275 entries) + `get_evidence_summary()` + `print_evidence_audit()` |
| 1B | 4482–5573 | ~1,092 | `DISEASE_COVERAGE_TIERS` / `_CATEGORY_ORDER` / `DISEASE_COVERAGE` (304 conditions) + `get_healing_progress()` + `HEALING_TARGET` |
| — | 5574–6830 | ~1,257 | `PERSONALIZED_TREATMENTS` (29 modules) + `_CONDITION_TO_TREATMENT` + derived-tier resolver (`_derive_tier`/`_derive_coverage`/`_derive_tractability`) + integrity locks + `PROJECT_OWNER_CONDITIONS` + `get_prescribed_mechanisms` + `EXTENSION_FIELD_PROFILE` + `apply_patient_profile` |
| 2 | 6831–7872 | ~1,042 | `BIO` dict — 506 keys (478 scalar constants + 28 structured tables) |
| 3 | 7873–8510 | ~638 | `BodyState` dataclass (168 fields) + `SimulationResult` dataclass (75 fields) |
| 4 | 8511–10346 | ~1,836 | 50 top-level functions: 36 numbered mechanism models + failure/variability/safety/regeneration subsystems |
| 5 | 10347–11671 | ~1,325 | `initialize_body()` + `simulate_chief_juice()` monthly engine + `_GOVERNED_AGE_FIELDS` governor + `MONTE_CARLO_PRIORS`/`RECOMMENDED_PROTOCOL` + `run_monte_carlo`/`optimize_protocol` |
| 6 | 11672–11899 | ~228 | `run_comparative_simulation()` |
| 7 | 11900–13581 | ~1,682 | Report functions (formulation, feasibility, math-proof, prescription, roadmap, uncertainty, audit, JSON export, simulation report) |
| 8 | 13582–20515 | ~6,934 | `run_visualization()` — 22-mode pygame GUI |
| 9 | 20516–20820 | ~305 | `main()` argparse CLI + `if __name__ == "__main__"` |

## Section 1: Formulation Constants (`CHIEF_JUICE` dict, lines 491–3396)

The complete recipe as a nested dictionary — 89 top-level modules, 2,100+
nested keys. Scalar metadata entries: `name` ("ChiefJuiceV1.17"), `version`
("1.17"), `tagline`, `mechanism` (one-line summary), `delivery` ("Subcutaneous
LNP suspension injection"), `storage` ("Lyophilized powder, reconstitute with
sterile saline"), `dose_ml` (10.0), `dose_frequency_days` (30),
`loading_doses` (3), `cost_per_dose_usd` (850), `shelf_life_months` (24).

### Module inventory (all 89 top-level keys)

Core formulation modules:

| Key | Contents |
|---|---|
| `reprogramming` | saRNA Yamanaka factors (OSKM, L-Myc/Lin28 swap), enhancer stack (18% base × 4.2 = 75.6% net), mRNA dosing schedule, reprogramming time |
| `adipostem_pro` | Modified Yamanaka cocktail, EV payload, TH5487 analog, TET2 activator, anti-reversion peptide, enhanced conversion efficiency, anti-reversion efficiency |
| `lnp` | 31 keys: composition, molar ratio, diameter/zeta potential/PDI, encapsulation %, N/P ratio, pKa, endosomal escape, PEG shedding, 6 tissue variants |
| `multi_tissue_targeting` | LNP variants uptake note, targeting strategy, dose split, off-target % |
| `growth_factors` | 17 keys: EGF, FGF2, VEGF, HGF, IGF1, PDGF, GCSF, BDNF + dose/PK detail |
| `telomerase` | TA65, cycloastragenol, resveratrol, astragaloside IV; telomere gain bp/division, activation fold |
| `senolytics` | Dasatinib, quercetin, fisetin, navitoclax; clearance efficiency, rounds/year, rotation |
| `metabolic` | NMN, NR, metformin, rapamycin, urolithin A, MitoQ, alpha-ketoglutarate |
| `dna_repair` | NAD+, poly-ADP-ribose, niacin, folate, B12; repair rate boost fold, pathway detail |
| `immune` | IL-7, IL-15, RANKL inhibitor, thymus regen factors; thymic regen rate, immune age reversal |
| `epigenetic` | Alpha-ketoglutarate, vitamin C, SAM modulator; epigenetic age reversal yr/dose |
| `exosomes` | 22 keys: source, dose, diameter, buoyant density, cargo, surface markers, biodistribution |
| `neuro` | 24 keys: BDNF/NGF/GDNF enhancers, dancing molecules, cell-permeable peptides, neural exosomes |
| `muscle` | 18 keys: myostatin inhibitor, myofibril packing, calcium handling, fiber-type shift, cross-bridge kinetics |
| `bone` | 20 keys: teriparatide/abaloparatide analogs, CCN3, alendronate, denosumab analog, sclerostin inhibitor, hydrogel |
| `hemo` | CRISPR hemoglobin editor, synthetic O2 carriers, HSC erythropoiesis activator; O2/RBC bounds |
| `proteoclear` | Autophagy boost, aggregate clearance, proteasome activity, amyloid/tau reduction |
| `nutrisense` | mTOR inhibition, insulin sensitivity, sirtuin, IGF1 reduction, AMPK activation |
| `commrepair` | Signaling repair %/mo, young plasma factor restoration, pro-aging factor removal |
| `oxidshield` | ROS reduction, oxidative damage repair, antioxidant capacity, lipid peroxidation |
| `hormonebalance` | DHEA/GH/sex-hormone/thyroid restoration, circadian rhythm |
| `plasmasync` | Plasma exchange frequency, young factor restoration, pro-aging clearance |
| `ecm` | Hyaluronic acid, collagen peptides, MMP inhibitor, LOX activator; collagen synthesis/decline |
| `memory` | CI994 HDAC inhibitor, methylene blue, J147, Dihexa, Noopept, donepezil analog, GL-II-73 |
| `lung` | Alveolar stem cell activator, HIF2 inhibitor, ECM hydrogel, RNAi, vascular optimizer |
| `immunoeternal` | 15 keys: CRISPR HSC editor, CCN3, CAR-T NK mRNA, RNAi autoimmunity silencer, HSCT mimetic, NK booster |
| `eternal_youth_pro` | Anti-necrotic compound, epitalon, CCN3, exercise mimetic, spermidine; necroptosis inhibition |
| `oncocure` | CRISPR oncogene corrector, mRNA vaccine payload, CAR-T NK, RNAi, angiogenesis inhibitor |
| `aging_clocks` | Primary/secondary/tertiary/backup epigenetic clocks + additional biomarkers |

15 healing-gap extension modules (#22–36), each with `evidence` field
distinguishing real precedent from speculative extrapolation:

| ID | Key | Contents |
|---|---|---|
| 22 | `tolerance` | Tolerogenic pMHC nanoparticles, Treg induction, autoreactive CAAR ablation, tTG blocker, islet tolerizing vaccine, microbiome consortium |
| 23 | `genefix` | Base/prime editor mRNA, tissue-specific guide library, hepatocyte LNP, HSC mobilizer, exon-skipping ASO; correction efficiency |
| 24 | `enthesis` | Chondrogenic factors, IL-17A/IL-23 dual blocker, localized sclerostin modulator, synovial fibrosis resolver, nerve sensitization reset, osteoclast resorption, disc chondrocyte regen |
| 25 | `endoregen` | Pituitary/islet organoid seeding, adrenal cortex + parathyroid regen factors, HPA/HPG/HPT axis recoupler |
| 26 | `nerveregen` | Schwann reprogramming factors, NGF/GDNF depot, remyelination accelerator, nodes of Ranvier repair, diabetic microvascular repair; axon regrowth mm/day |
| 27 | `mucosarepair` | Intestinal stem cell (Lgr5+) expansion, tight-junction peptide, gluten tolerizing nanoparticle, IL-13/IL-5 blocker, short-bowel adaptation |
| 28 | `circuitreset` | Fear-extinction enhancer, hippocampal neurogenesis booster, synaptic pruning normalizer, prefrontal-amygdala connectivity, DMN reset |
| 29 | `sensoryregen` | Photoreceptor progenitor (CRX/NRL), RPE sheet, cochlear hair-cell (ATOH1) factor, optic nerve regrowth, vestibular hair cell |
| 30 | `limbregen` | Blastema induction cocktail, positional memory factors, nerve-dependency substitute, scarless healing shifter, bioelectric patterning, scaffold, limb-field induction, ex-vivo bioreactor; `axial_growth_mm_per_day` = 1.5, pattern fidelity 70% |
| 31 | `fibroclear` | Activated fibroblast clearance (FAP-CAR-T), collagen crosslink dissolver, TGF-β3 dominance, antifibrotic core (pirfenidone), relaxin-2, architecture rescaffold, senolytic myofibroblast purge |
| 32 | `repeatedit` | Cas9-nickase contraction system, MSH3 knockdown, allele-selective ASO, RNA foci dissolver, methylation eraser |
| 33 | `reservoirpurge` | Provirus excision (CRISPR), cccDNA nuclease, latency reversal, reservoir-directed immunity, neuronal latency clearance, CCR5 ablation |
| 34 | `tissueforge` | Segment blastema inducer, luminal scaffold, enteric nervous system seeding, lymphatic valve patterning, vascular pedicle builder |
| 35 | `delivermax` | Engineered BBB capsid, focused ultrasound, HSC ex-vivo editing, liver LNP, immune-evasion coat, intrathecal convection; coverage ceilings (hepatic 90%, HSC 85%, CNS 35%, ganglia 20%) |
| 37 | `chromobalance` | XIST dosage silencer, dCas9-KRAB gene dosage, imprint-reset ASO, large-cargo locus replacement, trisomy selective pressure |

Safety, quality, platform & commercial modules:

| Key | Contents |
|---|---|
| `safety_system` | Tumor-suppressor boost, suicide gene, differentiation priority, immune surveillance, teratoma mitigation, monitoring, contraindications |
| `oncoshield` | p53 checkpoint, PTEN support, CRISPRi oncogene suppressor, chk1, shelterin modulator, epigenetic safeguard, biosensors, ctDNA probes |
| `teratoma_prevention` | 6 mechanisms + risk level |
| `cmyc_safety` | c-Myc oncogenicity problem + 5 solutions + preferred approach |
| `telomerase_cancer_safety` | Telomerase-reactivation cancer risk + 6 layers |
| `immune_evasion` | Autologous advantage, surface marker preservation, tolerance maintenance, anti-rejection protocol |
| `immune_memory` | Preserving adaptive memory during immune reset |
| `immune_paradox` | Immunosuppression-for-redosing vs surveillance-for-safety contradiction + solutions |
| `senolytic_resistance` | Resistance problem + rotation/backup solutions |
| `hormonal_cycling` | Hormone pulsatility problem + cycling solutions |
| `epigenetic_memory` | Somatic memory reversion problem + erasure solutions |
| `liver_sequestration` | LNP liver-uptake problem + sequestration reduction |
| `mtdna_heteroplasmy` | mtDNA heteroplasmy problem + reduction per treatment |
| `microbiome` / `microbiome_enhanced` | Microbiome disruption problem; precision probiotic/prebiotic/postbiotic/FMT |
| `stem_cell_homing` | Homing efficiency problem + solutions |
| `bbb_enhanced` | BBB penetration problem + 7 mechanisms |
| `stacking` | 15 pairwise synergy descriptors (telomere-epigenetic, epigenetic-senolytic, etc.) |
| `drug_interaction_enhanced` | PBPK model, AI prediction, TDM, CYP panel, staggered schedule, hotspots |
| `pkpd_enhanced` | PBPK + population PK + AI PK + multi-tissue PK + PD + adaptive PK |
| `monitoring` | 18 keys: biosensors, ctDNA, clock/telomere/organ/immune/neural/muscle monitoring |
| `personalized_medicine` | Age/gender/comorbidity adjustments, genetic profiling, AI dose engine |
| `stability_enhanced` | Drug holiday, adaptive frequency, clonal monitoring, checkpoints, biomarker-driven dosing |
| `manufacturing` / `manufacturing_enhanced` | Scale, production time, QC; process steps + PAT + continuous manufacturing |
| `formulation_process` | 15 keys: facility requirements + 11-step GMP process (saRNA synthesis → LNP → QC → fill-finish) |
| `cost_strategy` / `cost_enhanced` | Cost breakdown, reduction strategy, $850→$25 trajectory, insurance pathway, global access |
| `regulatory_pathway` / `regulatory_enhanced` | FDA/EMA/PMDA/NMPA/MHRA paths, RMAT, IND strategy, breakthrough therapy |
| `regulatory_precedents` | 6 precedents: Kymriah, Zolgensma, Comirnaty, ARCT-154, CASGEVY, Lonafarnib |
| `clinical_enhanced` / `clinical_roadmap` | Bridging data, first-in-human strategy, adaptive platform trial, go/no-go criteria |
| `verification_status` | Honest summary: what is grounded vs not established vs largest gaps |

### Section 1C: Evidence Audit (`EVIDENCE_AUDIT`, lines 3414–4481)

Every load-bearing parameter graded against published science — 275 entries
across 72 distinct modules, each with: `module`, `parameter`, `modeled` value,
`published` value, `grade` (A–D), `source` (citation), `note`.

| Grade | Meaning | Count |
|---|---|---|
| A | Replicated human clinical data | 37 |
| B | Preliminary human data | 86 |
| C | Animal or in-vitro data only | 79 |
| D | Speculative — no measured evidence | 73 |

(A+B = 123/275 = 44.7% human-grounded; `get_evidence_summary()` computes these
live — the table above is a snapshot.)

`get_evidence_summary()` returns grade counts + speculative fraction.
`print_evidence_audit()` / `--audit` prints all 275 entries grouped by grade
with modeled vs published values, citations, and an honest verdict.

## Section 1B: Disease Coverage Survey (lines 4482–5573)

Per-condition cross-reference of all 37 mechanisms against 304 real
diseases/conditions in 10 categories (`DISEASE_COVERAGE_CATEGORY_ORDER`):
`your_conditions` (the owner's personally listed conditions from Problems.md),
`neuro_degenerative`, `genetic_congenital`, `autoimmune_inflammatory`,
`chronic_organ`, `cancer_hematologic`, `infectious_sequelae`,
`mental_neurodevelopmental`, `other_chronic`, `common_acute`.

Each entry fields:

| Field | Content |
|---|---|
| `name` | Condition name, verbatim from the source survey |
| `tier` | HEALED/MANAGED/PARTIAL/GAP — **derived at import time** by `_derive_tier()` from the entry's own `note`; never read from the literal |
| `claimed_tier` | Whatever the source literal asserted — preserved for audit |
| `tier_basis` | The specific phrase that decided the tier |
| `mechanisms` | 2–5 mechanism IDs (0–36) most responsible for the tier |
| `note` | Condition-specific healing note explaining how mechanisms reverse it |
| `precedent` | Optional `"clinical"` flag — explicit claim that an approved therapy achieves *this entry's* endpoint |
| `orig_tier` | Pre-upgrade tier, when a personalized module lifts it |

Tier semantics:

- `HEALED` — root-cause mechanism(s) with strong real-world precedent; durable
  reversal
- `MANAGED` — substantially controlled/slowed, real precedent, but full
  reversal of pre-existing structural damage uncertain
- `PARTIAL` — only part of pathology addressed, or enabling tech
  preclinical/unproven in humans
- `GAP` — no credible mechanism even in this model plausibly reverses the root
  cause

### The derivation resolver (lines 5488–5710)

`_derive_tier(note, mechanisms, precedent)` scans each note against four phrase
lists in precedence order:

1. `_GAP_NOTE_PHRASES` → GAP (explicit "model has no route" statements only —
   deliberately narrow; "there is no amputation plane" describes anatomy, not
   absence)
2. Hard hedge / unproven phrases → PARTIAL
3. Soft hedges ("extrapolat", "assumes", "at scale", "unsolved") → PARTIAL
   **unless** the entry carries `"precedent": "clinical"` (explicit checkable
   claim that an approved therapy achieves the entry's own endpoint — relieves
   soft hedges only)
4. `_MANAGED_NOTE_PHRASES` → MANAGED
5. Otherwise → HEALED

Two independent axes derived at import alongside tier:

- `_derive_coverage(note, mechanisms)` → COVERED if a mechanism is aimed at the
  root cause (a completeness claim about the formulation, not efficacy)
- `_derive_tractability(tier_basis, note)` → TRACTABLE if the remaining blocker
  matches a named experimental path (delivery platform, first-in-human trial,
  in-vivo translation, cell replacement, chromosome-scale cargo, morphogenesis,
  mechanistic stratification); FUNDAMENTAL reserved for blockers needing new
  physics or unrecoverable information

Resolved totals (`get_healing_progress()`):

```python
{'healed': 53, 'goal': 304, 'total_surveyed': 304, 'pct_of_goal': 17.4,
 'remaining': 251,
 'tier_counts': {'HEALED': 53, 'MANAGED': 8, 'PARTIAL': 228, 'GAP': 15},
 'split': {'common_acute': {'healed': 33, 'total': 57, 'pct': 57.9},
           'severe_chronic': {'healed': 20, 'total': 247, 'pct': 8.1}},
 'covered': 304, 'pct_covered': 100.0, 'uncovered': [],
 'tractable': 143, 'fundamental': [108 entries], 'pct_tractable': 57.0,
 'roadmap': {workstream: [conditions...]}}
```

`HEALING_TARGET` = `{'goal': 304, ...}` — aspirational; denominator tracks the
survey so `pct_of_goal` can't inflate by adding conditions.

The evidence split is the figure to quote: **33/57 (58%)** of common/acute
conditions earn HEALED honestly (mostly conditions medicine already cures) vs
**20/247 (8%)** of the original severe/chronic survey. The combined 53/304
(17%) headline more than doubles the severe/chronic figure purely by enlarging
the denominator — report the split, not the headline.

### Integrity history (why derivation exists)

The healed count was gamed three times before it became derived:

1. A `PERSONALIZED_TREATMENTS` entry with a huge `conditions` list (a real
   per-condition treatment doesn't apply to 15+ unrelated diseases)
2. Bulk-overwriting `DISEASE_COVERAGE` literal `tier` values, leaving
   self-contradictory data (`tier=HEALED`, `note="no real reversal mechanism"`)
3. Bulk-extending the allowlist added to block #2 — silently turning the
   safeguard into dead code

Lesson encoded: any safeguard keyed on a field that can be bulk-edited will be
bulk-edited. `tier` is no longer stored at all. An import-time assertion also
pins the expected count of `"precedent": "clinical"` flags (37) — the one
remaining data edit that can raise HEALED without changing biology.

**Scope limit:** the engine does not model individual conditions — it models
generic aging biology plus extension modules. Two patients with different
diagnoses produce nearly identical trajectories; a tier is a reasoned
literature claim, not a simulation output.

## Section — Personalized Treatments (lines 5574–6830)

`PERSONALIZED_TREATMENTS`: 29 condition-specific targeted formulation modules
added ON TOP of the base regimen. Each contains:

| Field | Content |
|---|---|
| `conditions` | Which survey conditions it applies to |
| `label` | Module name (e.g. "PrionClear", "AlzClear", "MSRemyelinate") |
| `components` | Unique additives with dose, unit, biological role |
| `target` | What the formulation achieves |
| `tier_upgrade` | e.g. `GAP_TO_MANAGED`, `PARTIAL_TO_HEALED` — applied at runtime, original kept in `orig_tier` |
| `evidence` | Supporting clinical/preclinical evidence |
| `formulation_method` | Step-by-step manufacturing: expression system (E. coli/CHO/HEK293T), purification (Ni-NTA/Protein A/SEC/HPLC), LNP variant, encapsulation, delivery route, dosing schedule |

`get_personalized_treatments(patient_conditions)` maps condition names →
treatment keys via a reverse lookup built at import.

## Section — Prescription logic (inside 5574–6830)

`get_prescribed_mechanisms(patient_conditions)` — mechanisms #0–21 are the
universal base (every patient); #22–36 are prescribed only when a matching
diagnosis exists in `DISEASE_COVERAGE` (case-insensitive exact match on survey
names). A healthy patient receives #0–21 only.

`PROJECT_OWNER_CONDITIONS` — default patient profile for the visualization:
`["Ankylosing spondylitis", "Celiac disease", "Type 1 diabetes", "Neuropathy",
"PTSD", "Pituitary gland disorder"]`.

`EXTENSION_FIELD_PROFILE` maps mechanism ID → `[(field, healthy_baseline,
disease_baseline)]` — a patient without the diagnosis sits at the healthy
baseline; a diagnosed patient starts at a realistic disease baseline (e.g.
ankylosing spondylitis tracks the Problems.md severity). Module 35 (DeliverMax)
and 23 (GeneFix) have no baseline split (coverage is a platform property;
`gene_correction_pct` starts at 0 either way); module 30 (LimbRegen) state
lives in `missing_structures` from the `regrow` argument.

`apply_patient_profile(state, prescribed)` writes those baselines.

## Section 1D: Prescription Generator (functions live in Section 7, lines 11940–12422)

`generate_prescription()` (line 11940) / `print_prescription_report()` (line
12113) combine all
formulation components into a personalized manufacturing manifest:

1. Patient profile — matched conditions from the 304-condition checklist
2. Condition healing details — tier, mechanisms, healing note per condition
3. Base formulation — mechanisms #0–21, always included
4. Extension modules — #22–36, prescribed per patient conditions
5. Personalized add-ons — condition-specific additives with full formulation
   instructions
6. Complete manufacturing manifest — all components with doses, units, roles

Healing proofs exist for the 29 `PERSONALIZED_TREATMENTS` modules only (they
cite specific trials/FDA approvals with proof levels FDA-approved / Phase 1–3 /
Preclinical), not for survey entries.

## Section 2: Biological Constants (`BIO` dict, lines 6835–7872)

480 published biological parameters used by the simulation models, organized by
body system:

- **Adipose tissue**: adipocyte density (1e6/g), total adipocytes, SVF stem
  cells, fat mobilization rate, engraftment fraction, essential fat floor (5%)
- **Cell division kinetics**: doubling time, reprogramming time, Hayflick
  limit, telomerase-extended divisions
- **Telomere biology**: newborn/adult/aged lengths, shortening rates,
  critical/crisis thresholds, shelterin proteins, telomerase gain
- **DNA damage & repair**: lesion rates by type, 6 repair pathways, mutation
  rates, repair efficiency
- **Senescence**: markers (p16, p21, SA-β-gal, SASP), burden by age, lethal
  threshold, resistance rate
- **Mitochondrial**: mtDNA (16,569 bp), 37 genes, OXPHOS complexes, ATP,
  heteroplasmy threshold, mitophagy, ROS
- **Stem cells**: 7 types with descriptions, pool kinetics, quiescence
  fraction, exhaustion rate
- **Immune**: total immune cells (1.8e12), T/B/NK/macrophage/neutrophil counts,
  Treg fractions, thymus mass by age, naive T-cell decline
- **Inflammation**: CRP/IL-6/TNF-α by age, inflammaging rate, NF-κB, NRF2
  decline
- **Organ function**: heart/liver/kidney/brain/lung/skin/pancreas/muscle/bone
  stats
- **Cancer statistics**: lifetime risk, incidence by age, mortality, telomerase
  reactivation, ctDNA sensitivity by stage
- **Pharmacokinetics**: LNP biodistribution, saRNA/mRNA expression windows,
  drug half-lives for 15+ compounds
- **Nutrition**: RDAs for 11 nutrients, caloric needs, regeneration demands
- **Growth factor & drug PK**: half-lives (EGF, FGF2, VEGF, IGF1, BDNF, G-CSF,
  metformin, rapamycin, dasatinib, navitoclax, quercetin, fisetin, ...)
- **Exosome biology**: size, density, cargo, surface markers, biogenesis,
  uptake, biodistribution
- **LNP biophysics**: diameter, zeta potential, PDI, encapsulation, N/P, pKa,
  endosomal escape, PEG shedding
- **Aging rates**: Gompertz mortality doubling, acceleration by decade, max
  documented lifespan (122 y), healthspan-lifespan gap
- **Regenerative capacity**: turnover by tissue (epidermis 28d, intestinal 5d,
  liver 30d, peripheral nerve 1 mm/day, fracture 8 wk)
- **12 hallmarks of aging** (9 original + 3 added 2023)
- **6 epigenetic clocks** with CpG counts (Horvath 353, GrimAge ~1030,
  PhenoAge 513, DunedinPACE 173)
- **Rejuvenation setpoint control**: `max_bio_age_reversal_per_month_yr` = 0.5,
  deadband, loading phase, `min_biological_age_floor` = 18
- **Regenerative substrate**: cells per pct point, nutrient floors, cofactor
  repletion rates, `biomass_conversion_efficiency` = 0.45
- **Adiposity as liability**: inflammation threshold, obesity penalties
- **Safety hazards**: 8 per-month hazard rates (`hazard_*`: teratoma 0.35,
  ectopic 0.28, transformation 0.40, cytokine storm 0.30, off-target 0.22,
  structural 0.25, hypoglycemia 0.18, immune reaction 0.20), 32 mitigation
  efficacies (`mitig_*`: 0.35–0.90, incl. `mitig_cyclic_partial_reprogramming`
  0.60 — earned only when the dosing cycle includes off-months;
  `mitig_no_dsb_editing` 0.40 — the editing stack creates no double-strand
  breaks; `mitig_passage_limited_expansion` 0.50 — capped doublings;
  `mitig_stealth_polymer` 0.50 — blunts anti-PEG redosing responses;
  `mitig_step_up_dosing` 0.45 + `mitig_tocilizumab_rescue` 0.55 — CRS
  prevention and rescue; `mitig_guide_screening` 0.45 — empirical off-target
  screening; `mitig_premedication` 0.35 — infusion-reaction cover;
  `mitig_mmp_inhibitor_rescue` 0.45 — MMP inhibitor standby for wall
  thinning; `mitig_bioelectric_patterning` 0.40 — blastema placement;
  `mitig_tissue_restricted_expression` 0.45 — adipose-restricted factor
  expression; `mitig_autologous_origin` 0.35 — self-MHC, no allorejection;
  `mitig_islet_encapsulation` 0.40 — retrievable immunoisolation device;
  `mitig_anakinra_rescue` 0.40 — second-line CRS escalation;
  `mitig_biosensor_early_warning` 0.40 — pre-symptomatic intervention),
  `safety_halt_threshold_pct` = 5
- **Discontinuation & rebound**: overshoot multipliers (senescence ×1.6,
  inflammation ×1.4), persistence fractions by mechanism type
- **Individual variation**: `responder_sd` 0.22, `nonresponder_fraction` 0.14
  (efficacy ×0.35), `hyperresponder_fraction` 0.08 (efficacy ×1.45, risk
  ×1.9), pgx SDs (clearance 0.30, immune reactivity 0.35, regen 0.25)
- **Drug interactions**: `interaction_immunosupp_surveillance` 0.55,
  `interaction_senolytic_reprogramming` 0.18,
  `interaction_mtor_regeneration` 0.22, nutrient demand multipliers
- **Structural regeneration**: `blastema_seed_fraction` 0.002,
  `min_reserve_to_initiate_blastema`, appendage anatomy (`appendages`: 12
  structures, (mass_kg, axial_length_cm) for a 70 kg adult — fingertip
  0.005/1.5, finger 0.030/8.0, thumb 0.045/6.5, hand 0.400/19.0,
  forearm_and_hand 1.600/45.0, arm 3.500/73.0, toe 0.035/5.0, foot 1.000/26.0,
  lower_leg_and_foot 4.500/48.0, leg 11.000/85.0, ear 0.015/6.0, nose
  0.020/4.0)
- **Supply-chain accelerators**: ex-vivo expansion, local delivery, scaffold
  retention, anabolic support
- **Female reproductive aging**: menopause onset 51, transition 5 yr,
  sex-hormone drop 35%
- **Monte Carlo / protocol**: see `MONTE_CARLO_PRIORS` and
  `RECOMMENDED_PROTOCOL` in Section 5

## Section 3: Data Structures (lines 7878–8510)

### `BodyState` (~161 dataclass fields)

Complete simulated-body state at a point in time. Grouped:

- **Identity/demographics**: `age_years`, `epigenetic_age_years`,
  `body_weight_kg`, `body_fat_pct`, `sex`
- **Core biomarkers**: `telomere_length_bp`, `dna_damage_lesions`,
  `senescent_burden_pct`, `mitochondrial_function_pct`, `stem_cell_pool_pct`,
  `inflammation_level`, `immune_function_pct`, `naive_t_cells`,
  `thymus_function_pct`
- **10 organ scores**: `heart`, `liver`, `kidneys`, `brain`, `lungs`, `skin`,
  `muscles`, `bones`, `pancreas`, `immune_system`
- **Treatment state**: `doses_administered`, `months_on_chief_juice`,
  `fat_mobilized_kg`, `stem_cells_generated`, `senescent_cells_cleared`,
  `telomere_restored_bp`, `dna_lesions_repaired`, `treatment_intensity`
- **Cancer**: `cancer_risk_pct`, `cancer_detected`, `cancer_cured`,
  `ctDNA_level`, `oncogene_suppression_pct`
- **Neural**: `cognitive_function_pct`, `neurogenesis_rate_pct`,
  `myelination_pct`, `paralysis_recovery_pct`, `mental_health_score`,
  `neurotransmitter_balance_pct`
- **Muscle/bone**: `specific_force_n_per_cm2`, `muscle_mass_index`,
  `muscle_strength_gain_pct`, `bone_strength_mpa`, `bone_density_pct`,
  `bone_strength_gain_pct`
- **Memory**: `memory_capacity_pct`, `recall_speed_pct`, `dementia_risk_pct`
- **Lung/oxygen**: `gas_exchange_efficiency_pct`, `lung_fibrosis_pct`,
  `lung_disease_resistance_pct`, `o2_per_rbc_billion`, `rbc_lifespan_days`,
  `oxygen_capacity_pct`
- **Necroptosis/cosmetic**: `necroptosis_rate_pct`, `wrinkle_score`,
  `gray_hair_pct`
- **Stacking**: `stacking_multiplier`
- **Proteostasis**: `autophagy_rate_pct`, `proteasome_activity_pct`,
  `protein_aggregates_pct`
- **Nutrient sensing**: `insulin_sensitivity_pct`, `mtor_activity_pct`,
  `sirtuin_activity_pct`, `metabolic_efficiency_pct`
- **Communication**: `signaling_efficiency_pct`, `pro_aging_factors_pct`
- **Oxidative stress**: `ros_level_pct`, `antioxidant_capacity_pct`,
  `lipid_peroxidation_pct`
- **Hormonal**: `dhea_level_pct`, `gh_level_pct`, `sex_hormone_balance_pct`,
  `thyroid_function_pct`, `circadian_rhythm_pct`
- **Plasma exchange**: `plasma_young_factors_pct`, `plasma_pro_aging_pct`
- **Extension module fields** (#22–36): `autoimmune_tolerance_pct`,
  `autoreactive_burden_pct`, `gene_correction_pct`,
  `enthesis_inflammation_pct`, `axial_bone_pathology_pct`,
  `joint_mobility_pct`, `endocrine_gland_function_pct`,
  `peripheral_nerve_conduction_pct`, `mucosal_barrier_integrity_pct`,
  `neurocircuit_balance_pct`, `sensory_epithelium_pct`, `missing_structures`
  dict, `blastema_established` dict, `fibrosis_burden_pct`,
  `architecture_integrity_pct`, `repeat_expansion_burden_pct`,
  `toxic_transcript_pct`, `latent_reservoir_pct`,
  `absent_tissue_regrowth_pct`, `tissue_functional_integration_pct`,
  `delivery_coverage_hepatic_pct`, `delivery_coverage_hsc_pct`,
  `delivery_coverage_cns_pct`, `delivery_redosing_available`,
  `chromosomal_dosage_error_pct`
- **Setpoint**: `target_biological_age` (default 18.0 — a floor on
  rejuvenation, not a goal), `treatment_intensity` (hysteresis)
- **Deployable reserve**: `stem_cell_reserve` (a COUNT credited only by
  fat→stem-cell conversion), `stem_cells_consumed_by_regen`,
  `regen_stalled_months`
- **Nutrients**: `nutrient_protein_pct`, `nutrient_vitamin_c_pct`,
  `nutrient_iron_pct`, `nutrient_zinc_pct`, `nutrient_calcium_pct`,
  `nutrient_b12_folate_pct`, `nutrient_support`, `accelerated_regen`,
  `dose_cycle_on_months`, `dose_cycle_off_months`,
  `biomarkers_capped_this_month`
- **Discontinuation**: `discontinued_at_month`, `months_since_discontinuation`
- **Individual variation**: `response_multiplier`, `clearance_multiplier`,
  `immune_reactivity_multiplier`, `regen_capacity_multiplier`,
  `adverse_risk_multiplier`, `responder_class`, `active_interactions`,
  `delivery_hazard_factor`, `immune_hazard_factor` (shared-hazard
  correlators — see `safety_model`)
- **Safety**: `risk_teratoma_pct`, `risk_ectopic_tissue_pct`,
  `risk_transformation_pct`, `risk_cytokine_storm_pct`,
  `risk_off_target_edit_pct`, `risk_structural_failure_pct`,
  `risk_hypoglycemia_pct`, `risk_immune_reaction_pct`, `safety_halted`,
  `safety_halt_months`, `adverse_events`
- **Mortality (competing risk)**: `mortality_hazard_integral`,
  `mortality_hazard_threshold` (actuarial survival draw),
  `disease_hazard_integral`, `disease_hazard_threshold`,
  `disease_hazard_integrals` (per-pathology contributions)
- **Flags**: `alive`, `cause_of_death`

Computed properties:

| Property | Definition |
|---|---|
| `cumulative_severe_risk_pct` | `1 − Π(1 − rᵢ/100)` over the 8 hazard risks — independent survivals, never a sum |
| `dominant_risk` | Hazard class contributing most |
| `nutrient_adequacy_pct` | `min` of the 6 nutrient levels — Liebig's law (scarcest caps regeneration) |
| `limiting_nutrient` | Which nutrient caps |
| `organ_average` | Mean of the 10 organ scores |
| `biological_age_estimate` | `max(biological_age_raw, min_biological_age_floor)` — floored at 18, non-linear; do not interpolate against it |
| `biological_age_raw` | Unfloored mean of **15 component ages**: telomere, senescence, mito, stem-cell, inflammation, organ, cognitive, memory, lung, muscle, bone, proteostasis, ROS, DHEA, signaling — each linear in one biomarker |

`check_alive()` + `disease_mortality_step()`: mortality is now a proper
**competing-risk** system. The dominant channel is an actuarial all-cause
Gompertz draw calibrated to SSA period life tables (60y median ~82
male/unspecified, ~85 female via `mortality_female_hazard_scale` = 0.75,
per-`patient_seed` quantile draw) plus a `mortality_nonaging_hazard_per_year`
= 0.001 floor for accidents/infection a perfect rejuvenation would not
touch. The 10 pathology channels (senescence ≥30%, inflammation ≥5,
telomere <2000 bp, organ ≤20, stem pool ≤5%, gas exchange ≤20%, bone ≤50
MPa, aggregates ≥80%, ROS ≥350, cancer risk >50 uncured) accrue
`rate × severity²` per month past their danger levels into
`disease_hazard_integrals` (monotone: resolving a pathology stops accrual
but does not erase hazard already incurred). Death fires when the combined
integral crosses a second survival draw; the largest contributor names the
cause — risks compete instead of being checked in a fixed order. Only
severity ≥2 (3× danger) remains an instant catastrophic death via
`check_alive()`. Net cohort effect: untreated 60y median ~82.7, ~80%
actuarial + ~20% terminal cancer — matching the real ~20-25% cancer share
of late-life deaths.

### `SimulationResult`

Time-series lists for all biomarkers (months, chronological/epigenetic/
biological age, telomere, senescence, mito, stem pool, inflammation,
organ_average, immune, body_fat, doses, alive, cancer_risk, cognitive,
myelination, mental_health, specific_force, bone_strength, memory,
gas_exchange, o2_per_rbc, necroptosis, stacking, paralysis, wrinkles,
gray_hair, autophagy, proteasome, aggregates, insulin_sensitivity, mtor,
sirtuin, metabolic_efficiency, signaling, pro_aging, ros, antioxidant,
lipid_peroxidation, dhea, gh, sex_hormone, thyroid, circadian,
plasma_young/pro_aging) plus: `final_state`, `total_doses`,
`total_stem_cells`, `total_senescent_cleared`, `total_fat_used_kg`,
`peak/lowest_biological_age`, `years_gained`, `immortal`, `regen_progress`
(monthly {appendage: pct}), `regen_completed_month`, `stem_cell_reserve`,
`total_cells_consumed_by_regen`, `regen_stalled_months`,
`cumulative_severe_risk_pct`, `safety_halt_months`, `adverse_events`,
`risk_breakdown` (per-hazard-class totals for the RISK view),
`risk_trajectory` (monthly cumulative-incidence series — monotone
non-decreasing by construction; exported so reviewers can verify the curve
directly rather than trusting the final figure).

## Section 4: Biological Models (lines 8511–10346)

Each mechanism is an independent function that modifies `BodyState`. Effect
magnitudes are **modeled values** (post-correction), not measured outcomes;
evidence grades are in `EVIDENCE_AUDIT`.

| # | Function | Effect (modeled) |
|---|---|---|
| 0 | `telomere_dynamics` | +10 bp/division telomerase gain (maintenance-plus; never demonstrated in humans) |
| 1 | `senescence_model` | Clears p16/p21+ cells at 50%/round senolytic efficacy (modeled; mouse data) |
| 2 | `fat_dynamics` / `stem_cell_pool_model` | Adipocyte → stem-cell conversion (75.6% modeled vs ≤1% published ex-vivo; grade D); returns `fat_consumed_kg` for mass balance |
| 3 | `mitochondrial_model` | 5%/mo biogenesis + 2× mitophagy (urolithin A) |
| 4 | `epigenetic_age_model` | −0.25 yr/dose methylation reversal (TRIIM-anchored optimistic) |
| 5 | `compute_stacking_multiplier` | Multiplicative synergy across mechanisms (invented; grade D) |
| 6 | `dna_damage_model` | 1.3× repair rate, 15% mutation reduction (NAD+/PARP) |
| 7 | `immune_rejuvenation_model` | Thymic regrowth 2%/mo, +3 yr immune age reversal (TRIIM-anchored) |
| 8 | `cancer_risk_model` | Multi-layer safeguards, 25% risk reduction (modeled; not 95%). Detection now returned on the OncoCure-active path (the old `False` return made `cancer_cured` unreachable); malignancy-named `patient_conditions` enrol with detectable cancer so the cure transition is exercisable |
| 9 | `neural_model` | BDNF/NGF/GDNF, +2%/mo neurogenesis (debated in adults) |
| 10 | `muscle_strength_model` | Myostatin inhibition, +25% specific force (50 N/cm², within human range) |
| 11 | `bone_strength_model` | Osteo-anabolic restoration within physical limits |
| 12 | `proteostasis_model` | 2× autophagy, Hsp70 (spermidine/rapamycin-class) |
| 13 | `nutrient_sensing_model` | mTOR inhibition, AMPK 2.5×, sirtuin +50% |
| 14 | `communication_model` | Exosome signaling repair, 5%/mo (investigational) |
| 15 | `oxidative_stress_model` | 30% ROS reduction (MitoQ/NAC; antioxidant RCTs mixed) |
| 16 | `hormonal_model` | DHEA/GH/thyroid/melatonin partial restoration (70–80%, sex-adjusted) |
| 17 | `lung_model` | +20% gas exchange (no therapy achieves this in fibrotic lung) |
| 18 | `oxygen_capacity_model` | +10% O2 capacity (Hb capped at 4 O2/Hb ≈ 1.1e9 O2/RBC) |
| 19 | `memory_model` | +20% memory support, 10% dementia reversal (no therapy reverses dementia) |
| 20 | `necroptosis_model` | 40% necroptosis inhibition (preclinical; tumor-suppressive pathway) |
| 21 | `cosmetic_model` | 40% wrinkle reduction, 30% gray hair reversal (no injectable achieves this) |
| 22 | `autoimmune_tolerance_model` | Tolerogenic pMHC NPs + Treg induction, 85% autoreactive clone depletion (CAAR-T preclinical) |
| 23 | `gene_correction_model` | In-situ base/prime editing, 60% monogenic correction (liver-grade; most tissues far lower) |
| 24 | `axial_enthesis_model` | IL-17/23 blockade + chondrogenesis, 80% enthesitis resolution; fusion resorption 75% (grade D — no human precedent) |
| 25 | `endocrine_gland_regeneration_model` | Pituitary/islet/adrenal/parathyroid organoid regen, 70% function (VX-880 islet precedent is grade B) |
| 26 | `peripheral_nerve_regeneration_model` | Schwann reprogramming + NGF/GDNF, 2 mm/day axon regrowth, 65% conduction restoration |
| 27 | `mucosal_barrier_model` | Lgr5+ expansion + tight-junction repair, 85% villous restoration (TAK-101 precedent; in-vivo regrowth grade D) |
| 28 | `neurocircuit_plasticity_model` | Fear-extinction + neurogenesis adjunct, 70% circuit normalization (MDMA/psilocybin therapy data; not standalone) |
| 29 | `sensory_epithelium_model` | CRX/NRL + ATOH1, 55% photoreceptor/50% hair-cell regen (mammalian regen at scale unproven) |
| 30 | `structural_regeneration_model` | LimbRegen blastema induction, 1.5 mm/day, 70% pattern fidelity (Xenopus precedent; no mammal regenerates) — see §5 |
| 31 | `fibrosis_reversal_model` | FibroClear FAP-CAR-T + pirfenidone, 75% scar resorption (mouse cardiac fibrosis precedent) |
| 32 | `repeat_expansion_model` | Cas9-nickase CAG contraction, 65% repeat reduction (patient cells; never in living brain); 35% residual floor |
| 33 | `latent_reservoir_model` | CRISPR provirus excision, 70% clearance (EBT-101 Phase 1; no sustained remission); ~3% residual |
| 34 | `internal_tissue_regrowth_model` | TissueForge scaffold intestine regen, 65% segment regrowth (rodent; no human segment regrown); functional integration lags anatomy |
| 35 | `delivery_platform_model` | DeliverMax coverage ceilings — liver 90%, HSC 85%, CNS 35%, ganglia 20% (encodes real delivery limits) |
| 37 | `chromosomal_dosage_model` | XIST silencing, 60% dosage normalization (in vitro; adult neuroarchitecture persists) |

Supporting/failure models in the same span: `plasma_exchange_model` (30%
pro-aging clearance; mouse parabiosis), `inflammation_model`,
`organ_repair_model`, `safety_model`, `discontinuation_rebound_model`,
`assign_individual_variation`, `drug_interaction_model`,
`assess_benefit_risk`, `nutrient_dynamics_model`,
`regeneration_supply_factor`.

## Section 5: Simulation Engine (lines 10347–11671)

`simulate_chief_juice()` runs a monthly time-step simulation:

1. `initialize_body(age, weight, fat_pct, patient_conditions, target_age, sex,
   regrow)` — builds BodyState (default 60 y, 70 kg, 25% fat), applies
   `EXTENSION_FIELD_PROFILE` disease baselines for prescribed modules, sets
   sex-specific hormonal baselines, populates `missing_structures` from
   `regrow`, draws individual variation from `patient_seed`
2. **Loading phase**: `loading_doses` = 3 high-concentration doses in week 1
3. **Maintenance phase**: 1 dose per `maintenance_interval_days` = 30 for the
   horizon, subject to `dose_cycle` on/off months and the safety interlock
4. Each month: snapshot `_GOVERNED_AGE_FIELDS` → apply all 37 mechanism
   functions → `nutrient_dynamics_model` → `drug_interaction_model` →
   `safety_model` → `rebalance_biomarkers` → setpoint governor → rebound if
   discontinued → death checks → record time-series
5. Death conditions: telomere <2000 bp, senescence ≥30%, inflammation ≥5.0,
   organ failure, stem-cell critical
6. Returns `SimulationResult` with full time-series

### Rejuvenation setpoint governor

The individual repair models are aggressive enough that, unconstrained, they
drove every patient's biological age to a hardcoded floor within ~2 months
regardless of starting age — the floor, not the biology, determined the
outcome, and no other holding age was reachable.

The governor runs once per month after the mechanism functions and enforces
two limits with a single interpolation:

- the requested holding age (`target_age`)
- the maximum plausible reversal rate (`max_bio_age_reversal_per_month_yr` =
  0.5, scaled by the patient's responder multiplier)

Because `biological_age_raw` is a mean of terms each linear in one biomarker,
the factor that lands biological age exactly on the binding limit is

```
alpha = (bio_before - month_floor) / (bio_before - bio_after)
```

Applying `alpha` to every field in `_GOVERNED_AGE_FIELDS` (24 fields: the 14
non-organ markers + 10 organ scores) is exact rather than iterative.

Two details that matter:

- `biological_age_raw` is the **unfloored** value. `biological_age_estimate`
  floors at 18, which is non-linear; interpolating against the floored value
  silently undershot the requested age (asking for 25 landed at 23.9).
- `target_age` is a floor on rejuvenation, not a goal to be aged up to. A
  patient already younger than their target is held where they are.

`rebalance_biomarkers()` additionally clamps each governed field at its
target-age ideal (`_biomarker_value_at_age` closed-form inverses), because the
15-component mean could otherwise be hit by incoherent components — in
testing, bone/muscle were driven to ≈ −21 years subsidising inflamed organs.
`biomarkers_capped_this_month` counts caps for diagnostics.

**Ungoverned mode** (`simulate_chief_juice(governor_active=False)` /
`--no-governor`) skips both `rebalance_biomarkers` and the alpha
interpolation, exposing the raw mechanism outputs: biological age plunges to
the floor within ~5 months. This is deliberately available as a transparency
tool — it demonstrates precisely how load-bearing the governor is, i.e.,
that the multi-year "rejuvenation trajectory" is governor arithmetic, not
biology. The regression suite pins both behaviours.

### Supply-limited structural regeneration (LimbRegen, mechanism #30)

`structural_regeneration_model()` regrows missing appendages and is the only
mechanism whose outcome the fat→stem-cell chain actually gates. Two
independent budgets bind it:

- **Cells** — `stem_cell_reserve` is a COUNT, credited only by engrafted
  fat-derived cells and debited to seed a blastema (`blastema_seed_fraction`
  of the structure's cells) and then to maintain it monthly. Below
  `min_reserve_to_initiate_blastema` nothing starts.
- **Biomass** — growth debits mass from fat above the essential floor via
  `biomass_conversion_efficiency` (0.45), because regrown tissue is real
  matter. An 11 kg leg cannot be built out of less than 11 kg of raw material
  — why whole limbs need `hypercaloric_support` and above-knee amputation
  derives only PARTIAL.

Runs before `fat_dynamics()` so its biomass draw is debited the same month,
and deliberately outside the setpoint governor — regrowing a hand is not a
component of biological age and must not be scaled back to hold an age
target.

Growth rate is pinned to `axial_growth_mm_per_day` (1.5 mm/day) — the
peripheral nerve regeneration rate the formulation already cites for
neuropathy; a regrown limb without innervation is useless, so nerve growth is
the binding physical constraint. Progress caps at `pattern_fidelity_pct` =
70%. `regen_stalled_months` counts months where supply could not fund work.

### Fat mass balance

`stem_cell_pool_model()` returns `fat_consumed_kg` as a third value, and
`fat_dynamics()` accepts it and debits exactly that mass. The two functions
previously computed independent, disagreeing fat draws and never exchanged a
value, and `fat_dynamics()` floored body fat at 5% *after* subtracting — so
fat was created from nothing every month. Conversion now halts at
`essential_body_fat_pct` instead. Verified: over a 50-year run, fat debited
for stem-cell production equals fat removed from the body to 0.0000 kg.

### Failure, variability & uncertainty subsystems

- **`safety_model()`** — 8 hazard classes compounded monthly, mitigated by
  safeguards `CHIEF_JUICE` already claimed (32 `mitig_*` efficacies);
  `safeguards_active=False` shows the unmitigated formulation. The `risk_*`
  fields are **cumulative incidence** — P(event has occurred) — monotone
  non-decreasing by construction: a paused treatment adds no hazard and a
  prospective hazard may fall, but accumulated incidence cannot decay (an
  earlier version decayed it during pauses and resumed dosing; now the
  `safety_halted` interlock at `safety_halt_threshold_pct` = 5% is a
  **permanent** DSMB-style stop). Residual risk never zero by construction;
  `risk_breakdown` tracks per-class totals for the RISK view. Hazard classes
  are **correlated within a patient**: `delivery_hazard_factor` (lognormal,
  sd 0.35) scales teratoma/off-target/ectopic/structural/immune hazards
  jointly — a bad delivery lot fails them together — and
  `immune_hazard_factor` (sd 0.30) scales cytokine-storm and
  immune-reaction jointly. Both are drawn per `patient_seed` in
  `assign_individual_variation`; independent-per-class hazards would
  understate the joint tail.
- **`discontinuation_rebound_model()`** — withdrawal dynamics.
  Suppression-dependent markers overshoot untreated baseline (senescence
  ×1.6, inflammation ×1.4); gains decay per per-mechanism persistence
  fractions. Structural regrowth explicitly exempt.
- **`assign_individual_variation()`** — draws responder class
  (non-responder 14%/×0.35, typical, hyper-responder 8%/×1.45/risk×1.9) and
  pharmacogenomic multipliers from `patient_seed`. Reversal-rate ceiling is
  scaled per patient — a fixed ceiling made every responder class rejuvenate
  identically.
- **`drug_interaction_model()`** — three internal contradictions
  (immunosuppression 0.55 vs surveillance, senolytics 0.18 vs reprogramming,
  mTOR 0.22 vs regeneration), returning penalty multipliers in
  `active_interactions`.
- **`assess_benefit_risk()`** — weighs residual risk against baseline disease
  burden; returns TREAT / CAUTION / DO NOT TREAT.
- **`nutrient_dynamics_model()` + `regeneration_supply_factor()`** — draws
  down the 6 nutrient fields under regenerative load; `nutrient_adequacy_pct`
  (Liebig minimum) caps throughput; supplementation repletes between cycles.
- **`run_monte_carlo()` / `MONTE_CARLO_PRIORS`** — samples 17 uncertain
  parameters (fold-ranges 0.013–4.0 around BIO) plus the patient population,
  returns percentiles; restores `BIO` in a `finally`. Interval WIDTH is the
  output that matters. The prior set includes
  `net_conversion_efficiency_pct` (0.013–1.4) — spanning ~1% (the published
  ex-vivo ceiling) through the modeled 75.6% scenario — so the uncertainty
  bands price in the possibility that the central premise barely works at
  all. Priors: `adipocytes_per_gram` 0.5–2.0,
  `stem_cell_engraftment_pct` 0.3–3.0, `ex_vivo_expansion_fold` 0.3–3.0,
  `blastema_seed_fraction` 0.4–2.5,
  `blastema_maintenance_fraction_per_month` 0.5–2.0,
  `regen_cells_per_pct_point` 0.4–2.5,
  `max_bio_age_reversal_per_month_yr` 0.5–1.5, `adipose_inflammation_fold`
  0.5–2.0, `hazard_teratoma_per_month_pct` 0.3–4.0,
  `hazard_expansion_transformation_pct` 0.3–4.0,
  `hazard_ectopic_tissue_per_month_pct` 0.3–4.0,
  `hazard_immune_reaction_per_month_pct` 0.3–4.0,
  `mitig_icasp9_suicide_switch` 0.7–1.15, `mitig_clonal_release_testing`
  0.7–1.15, `interaction_immunosupp_surveillance` 0.5–1.6,
  `biomass_conversion_efficiency` 0.6–1.6,
  `mitig_cyclic_partial_reprogramming` 0.5–1.2.
- **`optimize_protocol()` / `RECOMMENDED_PROTOCOL`** — robust protocol search
  ranking by 5th-percentile utility rather than median, since the two select
  measurably different protocols. Stored result: 25% body fat, 2-on/1-off
  dosing, supplemented, non-accelerated; re-verified 150 runs under the
  premise-inclusive priors (quality p5 83.5/median 90.7/p95 91.1; risk p5
  0.118%/median 0.810%/p95 3.215%; 17.3% of runs exceed 2%; **corrected-scale
  outcome: 89.0% survival, median survivor biological age 28.7 held, 51.9%
  held ≤30, 8.7% ≤25 (N=1,000)** — the wider risk band is the honest cost of
  sampling the conversion premise and shared hazard factors). The 2-on/1-off cycle now also earns the
  `mitig_cyclic_partial_reprogramming` teratoma reduction (60% when the cycle
  includes off-months) — cyclic induction is the protocol that avoided
  teratomas in mice (Ocampo 2016; Chondronasiou 2022), and maintenance dosing
  drops the Myc-family factor; twelve further evidence-backed mitigations
  cover the editing, expansion, infusion, CRS, vascular, placement,
  tissue-restriction, allorejection, and islet-escape failure modes. Under `accelerated_regen` the dose also
  carries a conversion-independent ex-vivo ASC channel
  (`ex_vivo_asc_cells_per_dose` = 2×10⁸, tracked in
  `state.ex_vivo_cells_supplied`) — a hybrid supply floor for low
  conversion draws. `accelerate_if`: risk weight < 7.9.

## Section 6: Comparative Analysis (lines 11672–11899)

`run_comparative_simulation()` runs two simulations in parallel — control
(natural aging, no ChiefJuice) vs treated — for the COMPARISON visualization
mode and `--compare` CLI.

## Section 7: Reporting (lines 11900–13581)

| Function | Output |
|---|---|
| `print_formulation_report()` | Complete recipe with doses and rationale (`--report`) |
| `print_feasibility_report()` | Clinical evidence grounding with literature citations (`--feasibility`) |
| `print_math_proof()` | Arithmetic-consistency check (consistent math ≠ biological proof) (`--proof`) |
| `print_evidence_audit()` | All 275 audit entries by grade (`--audit`) |
| `print_prescription_report()` | Personalized prescription manifest + healing proofs (`--prescribe`) |
| `print_simulation_report()` | Text summary of a run (`--sim`) |
| `print_roadmap()` | Workstreams × unlocked conditions (`--roadmap`) |
| `print_uncertainty_report()` | Monte Carlo percentile table (`--uncertainty`) |
| `export_results_json()` | Full simulation results to JSON (`--export`) |

## Section 8: Pygame Visualization (lines 13582–20515, ~6,930 lines)

`run_visualization()` launches a 1400×880 interactive window with 22 view
modes (`MODES` list). It pre-runs simulation + control before launch, and
samples the Monte Carlo once at startup for the RISK view (never per frame).

**Framework:**

- `hover_regions` system: each frame, draw functions append `(x, y, w, h,
  title, details)` tuples; mouse hover triggers `draw_tooltip()` with smart
  positioning — comprehensive tooltips on all interactive elements across all
  22 modes (vial layers, syringe, LNP zoom, recipe rows, pipeline stages,
  organ targets, mechanism tiles, synergy nodes, disease-category nodes,
  comparison bars, biomarker charts, Gantt bars, safety systems,
  manufacturing steps, PK parameters, dosing schedules, clinical endpoints,
  adverse events, science tables, condition tiers, sim metrics)
- `MECH_NODES`: shared (name, color) list for all 37 mechanisms, used by
  SYNERGY and CONDITIONS so mechanism references are visually consistent
- `ANIM_SPEED` control (default 3× slowdown for readability)
- 10 consistent color constants (`C_ACCENT`, `C_GOOD`, `C_BAD`, `C_WARN`,
  ...) + `TIER_COLORS` mapping the 4 coverage tiers
- `_panel()` semi-transparent rounded rectangles; `_wrap_text()` pixel-bound
  text wrapping
- Mode-index constants (`ABOUT_IDX`, `SIM_IDX`, `CONDITIONS_IDX`) computed
  via `MODES.index(...)` — scroll/keyboard handling stays correct as modes
  are added
- Independent scroll states (e.g. `conditions_scroll_offset`)

**The 22 modes by category:**

- **Formulation** — OVERVIEW (vial/syringe/LNP zoom/metrics), RECIPE
  (formulation table + manufacturing + dosing timeline), DELIVERY (injection
  pipeline + biodistribution), LNP (cross-section + cargo), MOLECULAR
  (chemical structures)
- **Biology** — CELLULAR (endosomal escape + nuclear reprogramming), BODY
  (organ targeting), MECHANISMS (37 animated diagrams), SYNERGY (pathway
  network + disease-category ring)
- **Results** — COMPARISON (treated vs untreated), BIOMARKERS (time series +
  radar + metric panel), TIMELINE (50-yr Gantt), SIM (live playback)
- **Safety & quality** — SAFETY (multi-layer shield + QC — the formulation's
  *claims*), MANUFACTURING (7-step GMP), PHARMACOLOGY (PK/PD + dose-response),
  DOSING (schedule + personalization)
- **Evidence & computed risk** — CLINICAL (endpoints + organ scores +
  adverse-event table driven by `sim_result.risk_breakdown`, not literals),
  SCIENCE (validation + chemistry + citations), RISK (the decision-relevant
  view: left = simulated residual risk per hazard class, center = p5–p95
  spread with ROBUST/FRAGILE labels, right = `RECOMMENDED_PROTOCOL` +
  verification stats), CONDITIONS (scrollable survey, tier-colored, "How
  healed" notes), ABOUT (500+ lines of formulation database, audit summary,
  adversarial fix log, regulatory precedents, literature references)

**SAFETY vs RISK is a deliberate separation:** SAFETY renders static
`CHIEF_JUICE` safety dicts (claims); RISK renders computed simulation output.
The gap between the two panels is the point.

## Section 9: Main / CLI (lines 20516–20820)

`main()` with `argparse`. Default (no flags) → `run_visualization()`.
Dispatch order: `--report` → `--feasibility` → `--proof` → `--audit` →
`--roadmap` → `--optimize` → `--uncertainty` → `--list-conditions` →
`--prescribe` → (`--sim` / `--compare` / `--export`) → `--visual`.
`--conditions` feeds `--prescribe`; `--regrow` feeds LimbRegen;
`--no-safeguards` / `--accelerated` / `--no-supplements` / `--no-nutrition`
toggle protocol; `--age`/`--years`/`--target-age`/`--sex` parameterize;
`--runs`/`--risk-weight` tune Monte Carlo / optimizer;
`--conversion-efficiency-pct` overrides `BIO["net_conversion_efficiency_pct"]`
— `0` exercises total premise failure, `1` the published ex-vivo ceiling;
`--no-governor` runs the mechanism-only (ungoverned) trajectory.

## Data Flow

```
CHIEF_JUICE dict (recipe)  +  BIO dict (biology)
        |
        v
initialize_body() ── EXTENSION_FIELD_PROFILE ── assign_individual_variation
        |
        v
simulate_chief_juice()
   |-- per month: 37 mechanism functions modify BodyState
   |-- nutrient_dynamics → drug_interaction → safety_model
   |-- rebalance_biomarkers → setpoint governor (exact alpha interpolation)
   |-- LimbRegen cell/biomass debits (outside governor)
   |-- death checks / immortality detection
        |
        v
SimulationResult (time-series arrays + final_state + risk_breakdown)
        |
        +---> print_simulation_report()  [text]
        +---> print_formulation_report() [--report]
        +---> print_feasibility_report() [--feasibility]
        +---> print_math_proof()         [--proof]
        +---> print_evidence_audit()     [--audit]
        +---> print_prescription_report()[--prescribe ← DISEASE_COVERAGE + PERSONALIZED_TREATMENTS]
        +---> print_roadmap()            [--roadmap]
        +---> print_uncertainty_report() [--uncertainty ← run_monte_carlo]
        +---> export_results_json()      [--export]
        +---> run_visualization()        [pygame, default]
                  |
                  +---> 22 draw functions read sim_result + control_result
                        (+ DISEASE_COVERAGE for CONDITIONS/SYNERGY)
                  +---> hover_regions populated each frame
                  +---> draw_tooltip() renders on mouse hover
```

## Verification

`test_chiefjuice.py` — 110 checks across 15 suite functions; each suite loads a
fresh module instance so `BIO` mutations cannot leak between suites.

| Suite | Checks |
|---|---|
| `test_survey_integrity` | Derived tiers match note text; tamper resistance vs bulk overwrite; counts/splits |
| `test_time_series_alignment` | Monthly series stay index-aligned; no off-by-one drift between sim clock and recorded biomarkers |
| `test_mass_balance` | Fat debit = fat removed to 0.0000 kg; essential-floor halt |
| `test_setpoint` | Holding ages reached/held exactly; floor semantics; rate limit |
| `test_regeneration` | Cell-count gating, biomass gating, stall accounting, completion caps |
| `test_safety` | Hazard compounding, mitigations, 5% interlock halt, non-zero residual |
| `test_withdrawal` | Decay, differential persistence, rebound overshoot |
| `test_variation` | Responder classes from `patient_seed`; per-patient rate scaling |
| `test_interactions_and_benefit_risk` | 3 contradictions; TREAT/CAUTION/DO NOT TREAT verdicts |
| `test_no_fabricated_zeros` | Source scan for hardcoded reassuring literals (catches the *class* of bug — e.g. the CLINICAL view once asserted `Teratoma 0.0%` while the engine computed non-zero residuals) |
| `test_doc_consistency` | Doc-quoted numbers match code outputs |
| `test_uncertainty` | Monte Carlo priors restored; percentile sanity |
| `test_evidence_audit_and_honesty` | Audit counts/grades; speculative fraction; honesty locks |
| `test_chemistry_reference_integrity` | Compound formulas/weights vs `COMPOUND_REFERENCE`; citations resolve to real literature |
| `test_critique_regressions` | External-review pins: cumulative risk cannot decay during pauses (unit calls + live `risk_trajectory`); DSMB halt permanent; cancer cure reachable (malignancy enrollees start detected, treated → cured, untreated → not); untreated 60y median ~82 actuarial with p90−median >4y (no kill wall) and female > male by the ~SSA gap; 0% conversion → 0 cells; 1% (published ceiling) → ~76× weaker; `--no-governor` exposes the raw overshoot (~5 months to floor); shared hazard factors correlate failure classes |
| `test_cli_report_regression` | `--report` exits 0; growth-factor metadata renders without corrupting components |

```
python test_chiefjuice.py           # all suites
python test_chiefjuice.py --quick   # skip Monte Carlo
```

Non-zero exit on failure, so it can gate a commit. It exists because the
headline metric was inflated three separate times before anything checked it.

## Module Interface

`FatStemCells.py` loads `ChiefJuiceV1.17.py` via `importlib.util` (the dotted
filename prevents a normal import) and re-exports:

```python
from FatStemCells import (
    CHIEF_JUICE, BIO, BodyState, SimulationResult,
    simulate,                      # -> simulate_chief_juice
    run_comparative_simulation,
    initialize_body,
    print_report,                  # -> print_formulation_report
    print_simulation_report,
    print_feasibility_report,
    print_math_proof,
    export_results_json,
    # All 30+ biological model functions:
    telomere_dynamics, dna_damage_model, senescence_model,
    mitochondrial_model, stem_cell_pool_model, inflammation_model,
    organ_repair_model, immune_rejuvenation_model, epigenetic_age_model,
    fat_dynamics, cancer_risk_model, neural_model, muscle_strength_model,
    bone_strength_model, memory_model, lung_model, oxygen_capacity_model,
    necroptosis_model, cosmetic_model, compute_stacking_multiplier,
    proteostasis_model, nutrient_sensing_model, communication_model,
    oxidative_stress_model, hormonal_model, plasma_exchange_model,
    autoimmune_tolerance_model, gene_correction_model,
    axial_enthesis_model, endocrine_gland_regeneration_model,
    peripheral_nerve_regeneration_model, mucosal_barrier_model,
    neurocircuit_plasticity_model, sensory_epithelium_model,
    # Survey & audit:
    DISEASE_COVERAGE, DISEASE_COVERAGE_TIERS, DISEASE_COVERAGE_CATEGORY_ORDER,
    EVIDENCE_AUDIT, get_evidence_summary, print_evidence_audit,
    get_healing_progress,           # the ONLY supported way to read healed count
    HEALING_TARGET, run_visualization,
)
```

Tiers in `DISEASE_COVERAGE` are DERIVED at import — `get_healing_progress()`
is the only supported way to read the healed count; it is an output, not a
figure that can be asserted.

## Performance

- Simulation: ~2 s for 50-year monthly time-step (600 iterations × 37
  mechanisms + failure models)
- Visualization pre-run: ~4 s (two simulations + Monte Carlo before GUI
  launch)
- GUI: 60 FPS with 22 animated modes, ~150+ hover regions per frame
- Memory: ~50 MB for full time-series arrays + visualization surfaces

## Validation & Review History

- 16 reviews with simulation testing (review #15 was an honesty pass; #16 an
  exhaustive completeness pass — every module detail and stat listed)
- REVIEW #15 CORRECTION: the old "31 domains at 100% / 20/20 verified /
  22/22 validated" self-scores were REMOVED — self-assigned, not evidence,
  and masked real chemistry errors
- REVIEW #16 EXPANSION: `EVIDENCE_AUDIT` grew 58 → **275 graded parameters
  across 72 modules** (A=37, B=86, C=79, D=73 — run `--audit`), and `BIO`
  grew 213 → **506 keys** (478 scalar constants + 28 structured tables)
  covering every body system
- What is actually verified: **110/110 internal-consistency checks pass**
  (mass balance, setpoint control, safety interlocks, survey integrity,
  honesty locks, Monte Carlo, doc consistency). Consistent math is not
  biological proof.
- Chemistry/doses corrected to published values where published values exist
  (review #15: 2i media concentrations, L-Myc swap, hemoglobin O2 cap,
  bone/muscle physics limits, navitoclax/urolithin A/MitoQ/rapamycin/TA-65/
  alendronate/folate/IL-7 doses, TH5487 misattribution, Nutlin-3a
  rescue-only, fake 'drugs' flagged)
- 25 critical issues found and fixed across reviews #10–14, plus review
  #15's honesty pass (31 removed self-scores, impossible magnitudes replaced)
- 6 regulatory precedents (Kymriah, Zolgensma, Comirnaty, ARCT-154, CASGEVY,
  Lonafarnib)
- 22 visualization modes with comprehensive hover tooltip coverage
- 53/304 conditions HEALED (17%), derived from per-condition notes — 251 not
  yet healed, 15 still GAP
- 29 personalized treatment modules with step-by-step formulation
  instructions and healing proofs for unique condition-specific additives
- Six rounds of randomized biochemistry fuzz verification (~373,000 invariant
  checks, ~20,000 simulations) — defects found and fixed include the
  biological-age scale error, unfloored decline paths, telomere triple
  inconsistency, subtherapeutic doses, dose-cycle edge inversion,
  compounding-exponential withdrawal rebound, level-vs-gain decay,
  pharmacogenomic lever leakage, and naive-T floor violations (full
  inventory in TESTING.md and the audit trail)
- **Nothing is experimentally validated.** 27% of audited parameters are
  grade-D speculative. The formulation is a computational scenario, not a
  therapy.

---


---

# Complete Reference Appendices

*Generated against ChiefJuiceV1.17.py @ 20,820 lines. Every table below is a
snapshot of live source — regenerate by re-reading the dataclass/dict
definitions if the file changes.*

## Appendix A — `BodyState`: all 168 fields

`BodyState` (lines 7878–8415) is the complete per-patient physiological state,
mutated in place by every model each simulated month. Fields are grouped by
subsystem; defaults shown are the dataclass literals (initialize_body
overwrites most of them per-patient).

### Identity, enrollment & flags (10 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `age_years` | float | 60.0 | chronological age |
| `epigenetic_age_years` | float | 60.0 | biological/epigenetic age |
| `sex_hormone_balance_pct` | float | 60.0 | sex hormones |
| `alive` | bool | True | Flags |
| `cause_of_death` | str | "" |  |
| `target_biological_age` | float | 18.0 | this value by the controller in simulate_chief_juice(): above the band the; patient is dosed, b |
| `treatment_intensity` | float | 0.0 | 1.0 while actively dosing, 0.0 while holding. Carries hysteresis state so; the controller does  |
| `sex` | str | "unspecified" | Patient sex: adjusts hormonal-axis baselines and the hormone module's; target profile. "female" |
| `discontinued_at_month` | Optional[int] | None | Discontinuation: month treatment stopped (None = still on therapy), and how; long since. Reboun |
| `months_since_discontinuation` | int | 0 |  |

### Core aging biomarkers (13 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `telomere_length_bp` | float | 5000.0 | average telomere length |
| `dna_damage_lesions` | float | 5.0e6 | Coarse PERSISTENT unrepaired-lesion burden per representative cell.; Human steady-state measure |
| `senescent_burden_pct` | float | 15.0 | % of cells that are senescent |
| `mitochondrial_function_pct` | float | 52.0 |  |
| `stem_cell_pool_pct` | float | 30.0 | % of youthful stem cell pool |
| `inflammation_level` | float | 2.05 | normalized (1.0 = young) |
| `immune_function_pct` | float | 35.0 | composite immune score |
| `naive_t_cells` | float | 1.0e10 |  |
| `thymus_function_pct` | float | 10.0 |  |
| `immune_system` | float | 35.0 |  |
| `telomere_restored_bp` | float | 0.0 |  |
| `dna_lesions_repaired` | float | 0.0 | per-representative-cell repaired-lesion count |
| `dna_lesions_produced` | float | 0.0 | per-representative-cell new-lesion count |

### Organ function scores (0–100) (9 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `heart` | float | 58.0 | Organ function scores (0-100) |
| `liver` | float | 62.0 |  |
| `kidneys` | float | 55.0 |  |
| `brain` | float | 60.0 |  |
| `lungs` | float | 57.0 |  |
| `skin` | float | 45.0 |  |
| `muscles` | float | 52.0 |  |
| `bones` | float | 50.0 |  |
| `pancreas` | float | 48.0 |  |

### Body composition & mass ledgers (10 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `body_weight_kg` | float | 70.0 |  |
| `body_fat_pct` | float | 25.0 |  |
| `fat_mobilized_kg` | float | 0.0 | raw fat drawn for stem-cell conversion |
| `regen_biomass_draw_kg` | float | 0.0 | raw fat drawn for structural tissue synthesis |
| `regen_tissue_built_kg` | float | 0.0 | finished structural tissue mass |
| `dietary_fat_input_kg` | float | 0.0 | compensatory dietary fat replacement |
| `support_fat_input_kg` | float | 0.0 | hypercaloric/anabolic support input |
| `baseline_fat_input_kg` | float | 0.0 | ordinary age-related dietary fat gain |
| `metabolic_mass_loss_kg` | float | 0.0 | mass oxidized/excreted or otherwise not retained |
| `stem_cells_generated` | float | 0.0 | total stem cells created from fat |

### Senescence cell-count ledger (6 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `senescent_cells_cleared` | float | 0.0 | approximate nucleated-cell count |
| `senescent_cells_formed` | float | 0.0 | approximate nucleated-cell count |
| `senescent_cells_initial_pool` | float | 0.0 | cells present at enrollment (incl. obesity penalty) |
| `senescent_cells_cleared_natural` | float | 0.0 | endogenous immune clearance |
| `senescent_cells_cleared_therapeutic` | float | 0.0 | governor-scaled senolytic clearance |
| `senescent_cells_governor_adjusted` | float | 0.0 | Signed residual imposed by the biological-age controller. This is not a; biological flow; expos |

### Cancer & DNA repair ledger (5 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `cancer_risk_pct` | float | 5.0 | annual cancer risk percentage |
| `cancer_detected` | bool | False |  |
| `cancer_cured` | bool | False |  |
| `ctDNA_level` | float | 0.0 | circulating tumor DNA level |
| `oncogene_suppression_pct` | float | 0.0 |  |

### Neural & cognitive (9 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `cognitive_function_pct` | float | 70.0 | Neural function (NeuroRejuvenex / NeuroRegenex) |
| `neurogenesis_rate_pct` | float | 0.1 |  |
| `myelination_pct` | float | 76.0 |  |
| `paralysis_recovery_pct` | float | 0.0 |  |
| `mental_health_score` | float | 60.0 | 0-100, 100 = optimal |
| `neurotransmitter_balance_pct` | float | 65.0 |  |
| `memory_capacity_pct` | float | 64.0 | Memory function (MemoMax) |
| `recall_speed_pct` | float | 70.0 |  |
| `dementia_risk_pct` | float | 15.0 |  |

### Musculoskeletal & physical (8 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `specific_force_n_per_cm2` | float | 10.8 | force per unit cross-section |
| `muscle_mass_index` | float | 100.0 | relative to young adult |
| `muscle_strength_gain_pct` | float | 0.0 | cumulative % increase from treatment |
| `bone_strength_mpa` | float | 140.0 | compressive strength |
| `bone_density_pct` | float | 70.0 | relative to young adult |
| `bone_strength_gain_pct` | float | 0.0 | cumulative % increase from treatment |
| `wrinkle_score` | float | 60.0 | 0 = no wrinkles, 100 = severe |
| `gray_hair_pct` | float | 40.0 |  |

### Pulmonary & oxygen (6 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `gas_exchange_efficiency_pct` | float | 46.0 | Lung function (PulmoMax) |
| `lung_fibrosis_pct` | float | 20.0 |  |
| `lung_disease_resistance_pct` | float | 30.0 |  |
| `o2_per_rbc_billion` | float | 0.82 | billion O2 molecules per RBC |
| `rbc_lifespan_days` | float | 120.0 |  |
| `oxygen_capacity_pct` | float | 82.0 | relative to young adult |

### Hallmark-of-aging fields (14 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `necroptosis_rate_pct` | float | 17.5 | Necroptosis / cell death (EternalYouth Pro) |
| `stacking_multiplier` | float | 1.0 | accumulates over treatment |
| `autophagy_rate_pct` | float | 50.0 | autophagy activity |
| `proteasome_activity_pct` | float | 60.0 | proteasome function |
| `protein_aggregates_pct` | float | 30.0 | misfolded protein burden (0=clean) |
| `insulin_sensitivity_pct` | float | 60.0 | insulin sensitivity |
| `mtor_activity_pct` | float | 120.0 | mTOR (higher = overactive) |
| `sirtuin_activity_pct` | float | 50.0 | sirtuin activity |
| `metabolic_efficiency_pct` | float | 70.0 | overall metabolic efficiency |
| `signaling_efficiency_pct` | float | 70.0 | intercellular signaling |
| `pro_aging_factors_pct` | float | 30.0 | pro-aging factors in blood |
| `ros_level_pct` | float | 150.0 | ROS production (100 = young baseline) |
| `antioxidant_capacity_pct` | float | 60.0 | antioxidant defense |
| `lipid_peroxidation_pct` | float | 30.0 | oxidative lipid damage |

### Endocrine & plasma (6 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `dhea_level_pct` | float | 30.0 | DHEA relative to young |
| `gh_level_pct` | float | 50.0 | growth hormone |
| `thyroid_function_pct` | float | 80.0 | thyroid |
| `circadian_rhythm_pct` | float | 70.0 | circadian health |
| `plasma_young_factors_pct` | float | 50.0 | young blood factors |
| `plasma_pro_aging_pct` | float | 40.0 | pro-aging factors in plasma |

### Extension fields — autoimmune/genetic (3 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `autoimmune_tolerance_pct` | float | 20.0 | 0=full autoreactivity, 100=full tolerance restored |
| `autoreactive_burden_pct` | float | 60.0 | residual autoreactive immune clone burden |
| `gene_correction_pct` | float | 0.0 | cumulative % of pathogenic monogenic alleles corrected in situ |

### Extension fields — axial/enthesis (3 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `enthesis_inflammation_pct` | float | 70.0 | entheseal/axial inflammatory burden (spondyloarthritis) |
| `axial_bone_pathology_pct` | float | 40.0 | pathological new-bone (syndesmophyte) burden |
| `joint_mobility_pct` | float | 30.0 | range of motion; low = ankylosed/fused, 100 = fully mobile joint |

### Extension fields — endocrine glands (1 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `endocrine_gland_function_pct` | float | 40.0 | composite pituitary/adrenal/parathyroid/islet organ function |

### Extension fields — peripheral nerve (1 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `peripheral_nerve_conduction_pct` | float | 55.0 | composite peripheral nerve conduction velocity |

### Extension fields — mucosal barrier (1 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `mucosal_barrier_integrity_pct` | float | 50.0 | gut epithelial/villous barrier integrity |

### Extension fields — neurocircuits (1 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `neurocircuit_balance_pct` | float | 45.0 | composite fear/mood circuit regulation score |

### Extension fields — sensory epithelium (1 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `sensory_epithelium_pct` | float | 50.0 | composite photoreceptor/hair-cell epithelium health |

### Structural regeneration (LimbRegen) (6 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `stem_cell_reserve` | float | 0.0 | somewhere it actually binds: LimbRegen draws from this reserve, and a; patient without the fat  |
| `ex_vivo_cells_supplied` | float | 0.0 | GMP ASC co-infusion channel (harvestable adipose required) |
| `stem_cells_consumed_by_regen` | float | 0.0 |  |
| `regen_stalled_months` | int | 0 |  |
| `missing_structures` | dict | field(default_factory=dict) | --- Structural regeneration targets (LimbRegen, mechanism #31) ----------; {appendage_name: pro |
| `blastema_established` | dict | field(default_factory=dict) |  |

### Fibrosis & tissue architecture (2 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `fibrosis_burden_pct` | float | 0.0 | fibrosis_burden_pct is the fraction of affected tissue occupied by mature; scar; architecture_i |
| `architecture_integrity_pct` | float | 100.0 |  |

### Repeat expansion & latent reservoirs (6 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `repeat_expansion_burden_pct` | float | 0.0 | 100 = full pathogenic expansion |
| `toxic_transcript_pct` | float | 0.0 | RNA foci / mutant protein load |
| `latent_reservoir_pct` | float | 0.0 | 100 = untreated reservoir size |
| `absent_tissue_regrowth_pct` | float | 100.0 | 100 = nothing missing |
| `tissue_functional_integration_pct` | float | 100.0 |  |
| `chromosomal_dosage_error_pct` | float | 0.0 | 100 = full trisomic overexpression |

### DeliverMax coverage (4 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `delivery_coverage_hepatic_pct` | float | 15.0 | --- DeliverMax (#36): achieved target-cell coverage --------------------; Tracked per compartme |
| `delivery_coverage_hsc_pct` | float | 10.0 |  |
| `delivery_coverage_cns_pct` | float | 2.0 |  |
| `delivery_redosing_available` | bool | False |  |

### Nutrient pools (8 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `nutrient_protein_pct` | float | 100.0 | vitamin cofactors. Regeneration draws these down, and the scarcest one caps; the rate no matter |
| `nutrient_vitamin_c_pct` | float | 100.0 |  |
| `nutrient_iron_pct` | float | 100.0 |  |
| `nutrient_zinc_pct` | float | 100.0 |  |
| `nutrient_calcium_pct` | float | 100.0 |  |
| `nutrient_b12_folate_pct` | float | 100.0 |  |
| `nutrient_support` | bool | True | Supplementation supplied alongside the injectable. Off = the patient eats a; normal diet and re |
| `accelerated_regen` | bool | False | an intensive clinical programme, not something that happens automatically,; and switching it on |

### Dosing schedule (5 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `doses_administered` | int | 0 | ChiefJuice state |
| `months_on_chief_juice` | int | 0 |  |
| `dose_cycle_on_months` | int | 0 | Dosing schedule. 0 off-months = continuous. A cycle lets the scarce; cofactor (vitamin C under  |
| `dose_cycle_off_months` | int | 0 |  |
| `dose_cycle_configured` | bool | False | distinguishes "no cycle" (continuous dosing) |

### Diagnostics & rebound state (3 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `biomarkers_capped_this_month` | int | 0 | from an explicit (0, N) all-off schedule; How many biomarkers were capped at the holding age la |
| `rebound_senescence_target_pct` | float | -1.0 | suppressed) marker every month makes the pull compounding -- target =; 1.6x current each month  |
| `rebound_inflammation_target` | float | -1.0 |  |

### Individual variation (PGx) (9 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `response_multiplier` | float | 1.0 | --- Individual variation (this patient, not the average patient) --------; Multipliers drawn on |
| `clearance_multiplier` | float | 1.0 | fast/slow metabolizer |
| `immune_reactivity_multiplier` | float | 1.0 |  |
| `regen_capacity_multiplier` | float | 1.0 |  |
| `adverse_risk_multiplier` | float | 1.0 |  |
| `delivery_hazard_factor` | float | 1.0 | and immune-reaction classes TOGETHER; a patient with a reactive immune; axis tends to fail immu |
| `immune_hazard_factor` | float | 1.0 |  |
| `responder_class` | str | "typical" | typical / non-responder / hyper-responder |
| `active_interactions` | list | field(default_factory=list) | Internal formulation conflicts currently in effect (see drug_interaction_model). |

### Safety risk ledger (11 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `risk_teratoma_pct` | float | 0.0 | --- SAFETY -------------------------------------------------------------; Cumulative probabilit |
| `risk_ectopic_tissue_pct` | float | 0.0 |  |
| `risk_transformation_pct` | float | 0.0 |  |
| `risk_cytokine_storm_pct` | float | 0.0 |  |
| `risk_off_target_edit_pct` | float | 0.0 |  |
| `risk_structural_failure_pct` | float | 0.0 |  |
| `risk_hypoglycemia_pct` | float | 0.0 |  |
| `risk_immune_reaction_pct` | float | 0.0 |  |
| `safety_halted` | bool | False | Safety interlock state. |
| `safety_halt_months` | int | 0 |  |
| `adverse_events` | list | field(default_factory=list) |  |

### Mortality hazard machinery (7 fields)

| Field | Type | Default | Role |
|---|---|---|---|
| `mortality_hazard_integral` | float | 0.0 | Death when the integral reaches the threshold; the threshold is -ln(u); for u ~ U(0,1) drawn in |
| `mortality_hazard_threshold` | float | 0.6931471805599453 | -ln(0.5) |
| `salvage_rescue_roll` | float | 1.0 | drawn ~U(0,1) at init; 1.0 = never |
| `salvage_attempted` | bool | False |  |
| `disease_hazard_integral` | float | 0.0 | instant-death thresholds were the last deterministic walls. When the; combined integral reaches |
| `disease_hazard_threshold` | float | 0.6931471805599453 |  |
| `disease_hazard_integrals` | dict | field(default_factory=dict) |  |

## Appendix B — `BIO`: all 506 constants

`BIO` (lines 6835–7872) holds every biological rate, threshold, census figure
and PK parameter the models run on. 478 scalar constants grouped by subsystem
below; the 28 non-scalar entries (structured tables) are listed at the end.

### Demography & actuarial mortality (18 constants)

| Constant | Value |
|---|---|
| `bmi_normal_range_high` | 24.9 |
| `bmi_normal_range_low` | 18.5 |
| `bmi_obese_threshold` | 30 |
| `bmi_overweight_threshold` | 25 |
| `caloric_need_kcal_per_day_70kg` | 2500 |
| `cancer_mortality_pct` | 33 |
| `gompertz_beta_baseline` | 0.08 |
| `healthspan_vs_lifespan_gap_years` | 10 |
| `life_expectancy_at_birth_us` | 79 |
| `managed_lifestyle_hazard_mult` | 0.85 |
| `maximum_documented_lifespan_years` | 122 |
| `median_lifespan_global_years` | 73 |
| `mortality_doubling_age_gompertz` | 8 |
| `mortality_female_hazard_scale` | 0.75 |
| `mortality_gompertz_a` | 7e-05 |
| `mortality_gompertz_b` | 0.084 |
| `mortality_nonaging_hazard_per_year` | 0.001 |
| `mortality_nonaging_infection_share` | 0.4 |

### Body composition & anatomy (38 constants)

| Constant | Value |
|---|---|
| `anabolic_fat_replenish_kg_per_month` | 1.8 |
| `avg_body_fat_kg_70kg` | 17.5 |
| `avg_body_fat_pct` | 25 |
| `bone_mass_kg_70kg` | 4.5 |
| `brain_blood_flow_pct_cardiac_output` | 15 |
| `brain_mass_grams` | 1400 |
| `brown_adipose_tissue_g_adult` | 100 |
| `cardiac_output_resting_L_min` | 5 |
| `coronary_blood_flow_pct_cardiac_output` | 4 |
| `ejection_fraction_normal_pct` | 60 |
| `essential_body_fat_pct` | 5 |
| `extracellular_water_pct` | 20 |
| `heart_mass_grams` | 300 |
| `heart_rate_resting_bpm` | 70 |
| `hypercaloric_fat_replenish_kg_per_month` | 0.6 |
| `intracellular_water_pct` | 40 |
| `kidney_mass_grams_total` | 300 |
| `lean_body_mass_kg_70kg` | 52.5 |
| `liver_blood_flow_pct_cardiac_output` | 25 |
| `liver_mass_grams` | 1500 |
| `lung_mass_grams` | 1000 |
| `max_healthy_body_fat_pct` | 35 |
| `nephron_count_per_kidney` | 1e+06 |
| `obesity_baseline_inflammation` | 0.9 |
| `obesity_insulin_penalty_pct` | 30 |
| `obesity_organ_penalty_pct` | 12 |
| `obesity_senescence_penalty_pct` | 6 |
| `organ_mass_kg_70kg` | 7 |
| `pancreas_mass_grams` | 100 |
| `plasma_volume_ml_70kg` | 3000 |
| `skeletal_muscle_mass_kg_70kg` | 28 |
| `skin_mass_kg_70kg` | 5 |
| `skin_surface_area_m2` | 1.8 |
| `stroke_volume_mL` | 70 |
| `subcutaneous_fat_pct_of_total_fat` | 90 |
| `total_blood_volume_ml_70kg` | 5000 |
| `total_body_water_pct_70kg` | 60 |
| `visceral_fat_pct_of_total_fat` | 10 |

### Cell census & anatomy (34 constants)

| Constant | Value |
|---|---|
| `atp_molecules_per_cell` | 1e+09 |
| `atp_production_per_mitochondrion_per_sec` | 100 |
| `b_cells_total` | 5e+10 |
| `cell_diameter_um_typical` | 15 |
| `cell_volume_typical_pL` | 3 |
| `cells_per_gram_soft_tissue` | 5e+08 |
| `chromosomes_diploid` | 46 |
| `dna_bases_per_cell` | 6.4e+09 |
| `dna_length_per_cell_m` | 2 |
| `genes_protein_coding` | 20000 |
| `hb_molecules_per_rbc` | 2.7e+08 |
| `hemoglobin_concentration_g_dL` | 15 |
| `hemoglobin_per_rbc_pg` | 30 |
| `macrophages_total` | 1e+10 |
| `mitochondria_per_cell` | 1000 |
| `mrna_molecules_per_cell` | 200000 |
| `naive_t_cells_young` | 1e+11 |
| `neuron_count_adult` | 8.6e+10 |
| `neutrophils_total` | 2e+11 |
| `nk_cells_total` | 2e+10 |
| `nucleated_cells_reference` | 3e+12 |
| `platelet_count_per_uL` | 250000 |
| `proteins_per_cell` | 1e+09 |
| `rbc_count_per_uL` | 5e+06 |
| `ribosomes_per_cell` | 1e+07 |
| `svf_stem_cells_per_gram` | 500000 |
| `synapse_count_adult` | 1e+14 |
| `t_cells_total` | 3e+11 |
| `total_atp_production_per_day` | 50 |
| `total_cell_divisions_per_day` | 1e+12 |
| `total_cells_in_body` | 3.7e+13 |
| `total_immune_cells_70kg` | 1.8e+12 |
| `total_adipocytes_70kg` | 1.75e+10 |
| `total_rbc_count_70kg` | 2.5e+13 |
| `wbc_count_per_uL` | 7000 |

### Telomere biology (17 constants)

| Constant | Value |
|---|---|
| `critical_telomere_bp` | 2000 |
| `initial_telomere_bp` | 8000 |
| `max_divisions_before_senescence` | 50 |
| `max_divisions_with_telomerase` | 999999 |
| `replicative_doublings_per_month` | 0.02 |
| `stem_cell_exhaustion_age_pct` | 90 |
| `telomerase_telomere_gain_bp` | 10 |
| `telomere_crisis_threshold_bp` | 1000 |
| `telomere_length_adult_25_bp` | 8000 |
| `telomere_length_adult_60_bp` | 6700 |
| `telomere_length_adult_90_bp` | 5600 |
| `telomere_length_newborn_bp` | 10000 |
| `telomere_loss_per_division_bp` | 50 |
| `telomere_loss_per_year_bp` | 25 |
| `telomere_senesce_threshold_bp` | 2000 |
| `telomere_shortening_oxidative_bp_per_year` | 15 |
| `telomere_shortening_replication_bp` | 50 |

### DNA damage & repair (12 constants)

| Constant | Value |
|---|---|
| `ctdna_detection_sensitivity_stage_1_pct` | 40 |
| `ctdna_detection_sensitivity_stage_4_pct` | 80 |
| `dna_damage_events_per_cell_per_hour` | 400 |
| `dna_lesions_per_cell_per_day` | 10000 |
| `dna_repair_efficiency_baseline` | 0.997 |
| `dna_repair_efficiency_boosted` | 0.9991 |
| `mitochondrial_dna_circular_bp` | 16569 |
| `mitochondrial_mutation_rate_per_division` | 3e-05 |
| `mtdna_copies_per_cell` | 1000 |
| `mutation_rate_per_division_baseline` | 1e-07 |
| `mutation_rate_per_division_boosted` | 3e-08 |
| `parp1_molecules_per_cell` | 1e+06 |

### Senescence & immune aging (27 constants)

| Constant | Value |
|---|---|
| `cmv_senescent_t_cell_expansion_pct` | 25 |
| `crp_aged_mg_L` | 2 |
| `crp_young_mg_L` | 0.5 |
| `il6_aged_pg_mL` | 3 |
| `il6_young_pg_mL` | 1 |
| `inflammaging_rate_per_year` | 0.03 |
| `naive_t_cell_decline_per_year_pct` | 3 |
| `naive_t_cell_fraction_age_25_pct` | 60 |
| `naive_t_cell_fraction_age_60_pct` | 20 |
| `nf_kappa_b_activation_fold_aged` | 3 |
| `sasf_secretion_fold` | 10 |
| `senescent_burden_at_25_pct` | 1 |
| `senescent_burden_at_40_pct` | 5 |
| `senescent_burden_at_80_pct` | 25 |
| `senescent_burden_at_age_60_pct` | 15 |
| `senescent_burden_lethal_pct` | 30 |
| `senescent_cell_accumulation_pct_per_year` | 0.5 |
| `senolytic_resistance_rate_pct_per_round` | 15 |
| `thymopoiesis_rate_60_pct_per_month` | 10 |
| `thymopoiesis_rate_young_pct_per_month` | 100 |
| `thymus_function_at_60_pct` | 10 |
| `thymus_mass_grams_60` | 3 |
| `thymus_mass_grams_young` | 30 |
| `tnf_alpha_aged_pg_mL` | 2.5 |
| `tnf_alpha_young_pg_mL` | 1 |
| `treg_fraction_aged_pct` | 3 |
| `treg_fraction_young_pct` | 5 |

### Mitochondria & proteostasis (20 constants)

| Constant | Value |
|---|---|
| `autophagy_decline_per_year_pct` | 0.8 |
| `autophagy_young_pct` | 100 |
| `heteroplasmy_threshold_disease_pct` | 60 |
| `mito_biogenesis_rate_per_month` | 5 |
| `mito_decline_per_year_pct` | 0.8 |
| `mito_function_at_60_pct` | 52 |
| `mito_function_baseline_pct` | 100 |
| `mitochondrial_genes` | 37 |
| `mitochondrial_proteins_total` | 1300 |
| `mitophagy_rate_baseline_per_day` | 0.5 |
| `proteasome_activity_young_pct` | 100 |
| `proteasome_decline_per_year_pct` | 0.6 |
| `protein_aggregate_accumulation_per_year_pct` | 0.8 |
| `protein_aggregate_lethal_pct` | 80 |
| `protein_aggregates_young_pct` | 0 |
| `protein_half_life_avg_hr` | 48 |
| `protein_need_regen_g_per_day` | 120 |
| `protein_synthesis_delay_hr` | 2 |
| `protein_synthesis_rate_per_sec` | 10 |
| `ros_production_mito_pct` | 90 |

### Stem cells, conversion & regeneration (28 constants)

| Constant | Value |
|---|---|
| `adipocyte_reprogramming_time_days` | 7 |
| `adipocytes_per_gram` | 1e+06 |
| `asc_harvest_min_fat_pct` | 12 |
| `biomass_conversion_efficiency` | 0.45 |
| `blastema_doubling_time_days` | 3.5 |
| `blastema_maintenance_fraction_per_month` | 0.15 |
| `blastema_seed_fraction` | 0.002 |
| `ex_vivo_asc_cells_per_dose` | 2e+08 |
| `ex_vivo_expansion_fold` | 150 |
| `fat_releasable_pct_per_dose` | 2 |
| `full_conversion_day` | 7 |
| `liver_regen_capacity_pct` | 70 |
| `liver_regen_time_70pct_resection_days` | 30 |
| `local_delivery_engraftment_mult` | 8 |
| `min_reserve_to_initiate_blastema` | 5e+07 |
| `net_conversion_efficiency_pct` | 75.6 |
| `peripheral_nerve_regen_rate_mm_per_day` | 1 |
| `regen_cells_per_pct_point` | 3e+07 |
| `scaffold_retention_maintenance_mult` | 0.35 |
| `stem_cell_asymmetric_division_pct` | 70 |
| `total_stem_cells_young_adult` | 2e+09 |
| `stem_cell_decline_per_year_pct` | 1.5 |
| `stem_cell_division_time_hr` | 24 |
| `stem_cell_engraftment_pct` | 2 |
| `stem_cell_homing_time_days` | 3 |
| `stem_cell_niche_repopulation_days` | 30 |
| `stem_cell_pool_at_60_pct` | 30 |
| `stem_cell_pool_critical_pct` | 5 |
| `stem_cell_quiescence_fraction` | 0.75 |

### Inflammation, hormones & metabolism (32 constants)

| Constant | Value |
|---|---|
| `adipose_inflammation_fold` | 6 |
| `adipose_inflammation_threshold_pct` | 25 |
| `circadian_decline_per_year_pct` | 0.4 |
| `circadian_young_pct` | 100 |
| `dhea_decline_per_year_pct` | 2.5 |
| `dhea_young_pct` | 100 |
| `gh_decline_per_year_pct` | 1.5 |
| `gh_young_pct` | 100 |
| `inflammation_at_60` | 2.05 |
| `inflammation_baseline_young` | 1 |
| `inflammation_increase_per_year` | 0.03 |
| `inflammation_lethal` | 5 |
| `inflammation_regen_penalty` | 0.18 |
| `insulin_resistance_increase_per_year_pct` | 0.7 |
| `insulin_resistance_onset_age` | 40 |
| `insulin_sensitivity_young_pct` | 100 |
| `interaction_mtor_regeneration` | 0.22 |
| `menopause_onset_age` | 51 |
| `menopause_sex_hormone_drop_pct` | 35 |
| `menopause_transition_years` | 5 |
| `metabolic_decline_per_year_pct` | 0.4 |
| `metabolic_efficiency_young_pct` | 100 |
| `mitig_high_fidelity_nuclease` | 0.78 |
| `mtor_activity_young_pct` | 100 |
| `mtor_increase_per_year_pct` | 0.5 |
| `rebound_inflammation_overshoot_mult` | 1.4 |
| `sex_hormone_decline_per_year_pct` | 1 |
| `sex_hormone_young_pct` | 100 |
| `sirtuin_activity_young_pct` | 100 |
| `sirtuin_decline_per_year_pct` | 0.8 |
| `thyroid_decline_per_year_pct` | 0.5 |
| `thyroid_young_pct` | 100 |

### Hallmarks of aging (16 constants)

| Constant | Value |
|---|---|
| `antioxidant_capacity_young_pct` | 100 |
| `antioxidant_decline_per_year_pct` | 0.8 |
| `lipid_peroxidation_increase_per_year_pct` | 1 |
| `lipid_peroxidation_young_pct` | 5 |
| `necroptosis_at_60_pct` | 17.5 |
| `necroptosis_rate_per_year_pct` | 0.5 |
| `nrf2_activity_decline_per_year_pct` | 0.8 |
| `plasma_pro_aging_factor_young_pct` | 5 |
| `plasma_pro_aging_increase_per_year_pct` | 1.5 |
| `plasma_young_factor_pct` | 100 |
| `pro_aging_factor_accumulation_per_year_pct` | 1.2 |
| `pro_aging_factors_young_pct` | 0 |
| `ros_increase_per_year_pct` | 1.5 |
| `ros_level_young_pct` | 100 |
| `oxidative_damage_lethal_pct` | 150 |
| `signaling_decline_per_year_pct` | 0.5 |
| `signaling_efficiency_young_pct` | 100 |

### Organ-system physiology (69 constants)

| Constant | Value |
|---|---|
| `alveolar_surface_area_m2` | 70 |
| `baseline_bone_strength_mpa` | 200 |
| `baseline_o2_per_rbc_billion` | 1 |
| `baseline_specific_force_n_per_cm2` | 30 |
| `beta_cell_count_adult` | 1e+09 |
| `beta_cell_loss_per_year_t1d_pct` | 5 |
| `beta_cell_mass_grams` | 1.5 |
| `bone_density_decline_per_year_pct_after_peak` | 0.7 |
| `bone_density_peak_age` | 30 |
| `bone_fracture_healing_weeks` | 8 |
| `bone_strength_at_60_mpa` | 140 |
| `bone_strength_decline_per_year_pct` | 1 |
| `brain_oxygen_consumption_pct_total` | 20 |
| `cognitive_decline_per_year_pct` | 0.5 |
| `cognitive_function_at_60_pct` | 70 |
| `cognitive_function_young_pct` | 100 |
| `dementia_threshold_pct` | 30 |
| `epidermis_turnover_days` | 28 |
| `skin_cell_turnover_days` | 28 |
| `exosome_biodistribution_lung_pct` | 5 |
| `fev1_at_60_pct_predicted` | 80 |
| `fev1_decline_per_year_ml` | 25 |
| `fracture_risk_osteoporosis_mult` | 3 |
| `fracture_threshold_mpa` | 50 |
| `gas_exchange_efficiency_young_pct` | 100 |
| `gastric_mucosa_turnover_days` | 7 |
| `gfr_at_60_ml_min` | 70 |
| `gfr_decline_per_year_ml_min` | 1 |
| `gfr_normal_ml_min` | 100 |
| `hippocampal_volume_decline_per_year_pct` | 0.5 |
| `intestinal_epithelium_turnover_days` | 5 |
| `islet_count_adult` | 1e+06 |
| `lung_decline_per_year_pct` | 0.9 |
| `lung_function_at_60_pct` | 46 |
| `lung_vital_capacity_young_L` | 4.8 |
| `max_o2_per_rbc` | 1.08e+09 |
| `memory_at_60_pct` | 64 |
| `memory_capacity_young_pct` | 100 |
| `memory_decline_per_year_pct` | 0.6 |
| `mitig_islet_encapsulation` | 0.4 |
| `mitig_islet_mass_titration` | 0.75 |
| `muscle_fiber_count_adult` | 6e+11 |
| `muscle_mass_decline_per_year_pct` | 1 |
| `muscle_regen_after_injury_weeks` | 4 |
| `muscle_strength_decline_per_year_pct` | 1.5 |
| `myelination_decline_per_year_pct` | 0.4 |
| `myelination_young_pct` | 100 |
| `nephron_loss_per_year` | 5000 |
| `neurogenesis_baseline_per_month_pct` | 0.1 |
| `neuron_loss_per_year` | 100000 |
| `o2_binding_sites_per_hb` | 4 |
| `o2_capacity_at_60_pct` | 82 |
| `o2_capacity_decline_per_year_pct` | 0.3 |
| `organ_failure_threshold` | 20 |
| `organ_function_at_60` | 58 |
| `organ_function_decline_per_year` | 0.7 |
| `organ_function_young` | 100 |
| `osteoporosis_t_score_threshold` | -2.5 |
| `paralysis_recovery_baseline_pct` | 0 |
| `rbc_lifespan_days` | 120 |
| `rbc_production_rate_per_day` | 2e+11 |
| `respiratory_failure_threshold_pct` | 20 |
| `reticulocyte_pct_baseline` | 1.5 |
| `sarcopenia_threshold_pct` | 60 |
| `serum_albumin_g_dL` | 4.2 |
| `serum_total_protein_g_dL` | 7 |
| `skin_collagen_decline_per_year_pct` | 1 |
| `specific_force_at_60_n_per_cm2` | 10.8 |
| `specific_force_decline_per_year_pct` | 0.8 |
| `total_alveoli` | 4.8e+08 |

### Cancer biology (11 constants)

| Constant | Value |
|---|---|
| `baseline_cancer_risk_per_year_pct` | 1.5 |
| `cancer_incidence_age_50_per_year` | 0.5 |
| `cancer_incidence_age_60_per_year` | 1.5 |
| `cancer_incidence_age_70_per_year` | 3 |
| `cancer_incidence_age_80_per_year` | 5 |
| `cancer_mutation_burden_average` | 50 |
| `cancer_risk_at_60_pct_per_year` | 1.7 |
| `cancer_risk_lethal_pct` | 100 |
| `lifetime_cancer_risk_pct` | 40 |
| `telomerase_cancer_promotion_factor` | 0.3 |
| `telomerase_net_gain_bp_per_month` | 20 |
| `telomerase_reactivation_cancer_pct` | 90 |

### Safety hazards, mitigations & interactions (47 constants)

| Constant | Value |
|---|---|
| `delivery_hazard_sd` | 0.35 |
| `disease_hazard_exponent` | 2 |
| `disease_hazard_rate_per_month` | 0.05 |
| `hazard_cytokine_storm_per_month_pct` | 0.3 |
| `hazard_ectopic_tissue_per_month_pct` | 0.28 |
| `hazard_expansion_transformation_pct` | 0.4 |
| `hazard_hypoglycemia_per_month_pct` | 0.18 |
| `hazard_immune_reaction_per_month_pct` | 0.2 |
| `hazard_off_target_edit_per_month_pct` | 0.22 |
| `hazard_structural_failure_pct` | 0.25 |
| `hazard_teratoma_per_month_pct` | 0.35 |
| `immune_hazard_sd` | 0.3 |
| `intensified_exposure_hazard_mult` | 1.3 |
| `interaction_immunosupp_surveillance` | 0.55 |
| `interaction_senolytic_reprogramming` | 0.18 |
| `mitig_anakinra_rescue` | 0.4 |
| `mitig_autologous_origin` | 0.35 |
| `mitig_bioelectric_patterning` | 0.4 |
| `mitig_biosensor_early_warning` | 0.4 |
| `mitig_capsid_rotation` | 0.72 |
| `mitig_clonal_release_testing` | 0.85 |
| `mitig_closed_loop_glucose` | 0.85 |
| `mitig_cyclic_partial_reprogramming` | 0.6 |
| `mitig_episomal_nonintegrating` | 0.8 |
| `mitig_fibrosis_activated_protease` | 0.88 |
| `mitig_forced_differentiation` | 0.75 |
| `mitig_glucose_responsive_graft` | 0.9 |
| `mitig_guide_screening` | 0.45 |
| `mitig_icasp9_suicide_switch` | 0.82 |
| `mitig_immune_surveillance` | 0.55 |
| `mitig_infection_mortality` | 0.35 |
| `mitig_mmp_inhibitor_rescue` | 0.45 |
| `mitig_no_dsb_editing` | 0.4 |
| `mitig_p53_tumor_suppressor` | 0.7 |
| `mitig_passage_limited_expansion` | 0.5 |
| `mitig_premedication` | 0.35 |
| `mitig_spatial_confinement` | 0.75 |
| `mitig_staged_latency_reversal` | 0.72 |
| `mitig_stealth_polymer` | 0.5 |
| `mitig_step_up_dosing` | 0.45 |
| `mitig_tissue_restricted_expression` | 0.45 |
| `mitig_tissue_targeted_delivery` | 0.68 |
| `mitig_tocilizumab_rescue` | 0.55 |
| `mitig_transient_immunosuppression` | 0.6 |
| `mitig_vascular_surveillance` | 0.7 |
| `safety_halt_threshold_pct` | 5 |
| `salvage_rescue_fraction` | 0.1 |

### Withdrawal & persistence (9 constants)

| Constant | Value |
|---|---|
| `persist_epigenetic_age` | 0.35 |
| `persist_fibrosis_clearance` | 0.8 |
| `persist_gene_correction` | 0.95 |
| `persist_immune_tolerance` | 0.45 |
| `persist_nutrient_status` | 0.2 |
| `persist_organ_repair` | 0.7 |
| `persist_structural_regrowth` | 1 |
| `rebound_months_to_peak` | 18 |
| `rebound_senescence_overshoot_mult` | 1.6 |

### Individual variation (pharmacogenomics) (11 constants)

| Constant | Value |
|---|---|
| `hyperresponder_efficacy_mult` | 1.45 |
| `hyperresponder_fraction` | 0.08 |
| `hyperresponder_risk_mult` | 1.9 |
| `nonresponder_efficacy_mult` | 0.35 |
| `nonresponder_fraction` | 0.14 |
| `pg_dose_adjustment_recovery` | 0.5 |
| `pgx_clearance_sd` | 0.3 |
| `pgx_immune_reactivity_sd` | 0.35 |
| `pgx_regen_capacity_sd` | 0.25 |
| `responder_sd` | 0.22 |
| `response_stratification_recovery` | 0.3 |

### Nutrient economy (16 constants)

| Constant | Value |
|---|---|
| `nutrient_drain_scale` | 1.5 |
| `nutrient_floor_for_regen_pct` | 25 |
| `nutrient_refill_diet_pct_per_month` | 1.8 |
| `nutrient_refill_supported_pct_per_month` | 6 |
| `rda_b12_ug` | 2.4 |
| `rda_calcium_mg` | 1000 |
| `rda_folate_ug` | 400 |
| `rda_iron_mg` | 8 |
| `rda_magnesium_mg` | 400 |
| `rda_niacin_mg` | 16 |
| `rda_protein_g_per_kg` | 0.8 |
| `rda_selenium_ug` | 55 |
| `rda_vitamin_c_mg` | 90 |
| `rda_vitamin_d_iu` | 600 |
| `rda_zinc_mg` | 11 |
| `vitamin_c_need_regen_mg` | 300 |

### LNP & exosome delivery (16 constants)

| Constant | Value |
|---|---|
| `exosome_biodistribution_brain_pct` | 2 |
| `exosome_biodistribution_liver_pct` | 50 |
| `exosome_biodistribution_spleen_pct` | 10 |
| `exosome_circulation_half_life_hr` | 1 |
| `exosome_density_g_cm3` | 1.13 |
| `lnp_circulation_half_life_hr` | 18 |
| `lnp_encapsulation_efficiency_target_pct` | 90 |
| `lnp_endosomal_escape_time_hr` | 1 |
| `lnp_half_life_hr` | 18 |
| `lnp_liver_uptake_pct_iv` | 80 |
| `lnp_liver_uptake_pct_sc` | 20 |
| `lnp_np_ratio_optimal` | 12 |
| `lnp_pdi_target` | 0.2 |
| `lnp_peg_shedding_time_hr` | 24 |
| `lnp_pka_optimal` | 6.44 |
| `lnp_spleen_uptake_pct` | 5 |

### Drug pharmacokinetics (half-lives & expression) (28 constants)

| Constant | Value |
|---|---|
| `alendronate_half_life_days` | 10 |
| `bdnf_half_life_hr` | 2 |
| `cytoplasmic_mrna_half_life_hr` | 12 |
| `dasatinib_half_life_hr` | 4 |
| `denosumab_half_life_days` | 25 |
| `egf_half_life_hr` | 2 |
| `epo_half_life_hr` | 8 |
| `fgf2_half_life_hr` | 1.5 |
| `fisetin_half_life_hr` | 3 |
| `gcsf_half_life_hr` | 3.5 |
| `igf1_half_life_hr` | 12 |
| `il7_half_life_hr` | 2 |
| `metformin_half_life_hr` | 6 |
| `mrna_expression_duration_days` | 3 |
| `navitoclax_half_life_hr` | 26 |
| `nintedanib_half_life_hr` | 10 |
| `pirfenidone_half_life_hr` | 3 |
| `quercetin_half_life_hr` | 12 |
| `rapamycin_half_life_hr` | 60 |
| `reprogramming_factor_half_life_hr` | 8 |
| `resveratrol_half_life_hr` | 5 |
| `romosozumab_half_life_days` | 13 |
| `sarna_expression_duration_days` | 7 |
| `spermidine_half_life_hr` | 2 |
| `ta65_half_life_hr` | 2 |
| `teriparatide_half_life_hr` | 1 |
| `valproic_acid_half_life_hr` | 12 |
| `vegf_half_life_hr` | 1 |

### Epigenetic clocks & age anchors (13 constants)

| Constant | Value |
|---|---|
| `bio_age_peak_anchor_years` | 25 |
| `epigenetic_age_gain_per_year_baseline` | 1 |
| `epigenetic_age_reversal_per_dose_yr` | 0.5 |
| `epigenetic_clock_cpg_sites_dunedinpace` | 173 |
| `epigenetic_clock_cpg_sites_grimage` | 1030 |
| `epigenetic_clock_cpg_sites_horvath` | 353 |
| `epigenetic_clock_cpg_sites_phenoage` | 513 |
| `epigenetic_reversal_gain_per_month` | 0.12 |
| `horvath_clock_max_age` | 120 |
| `max_target_age` | 100 |
| `min_biological_age_floor` | 18 |
| `target_age_deadband_years` | 0.5 |
| `young_adult_peak_band_ceiling` | 25 |

### Aging-rate & reprogramming kinetics (11 constants)

| Constant | Value |
|---|---|
| `aging_hallmark_count` | 12 |
| `aging_rate_acceleration_after_40` | 1.5 |
| `aging_rate_acceleration_after_60` | 2 |
| `aging_rate_acceleration_after_80` | 3 |
| `aging_rate_baseline_per_year` | 1 |
| `loading_phase_months` | 6 |
| `maintenance_interval_days` | 30 |
| `max_bio_age_reversal_per_month_yr` | 0.5 |
| `partial_reprogramming_reversal_per_month_yr` | 0.1 |
| `peak_reprogramming_day` | 4 |
| `stacking_global_multiplier` | 1.2 |

### Non-scalar `BIO` entries

| Key | Type |
|---|---|
| `aging_hallmarks` | list |
| `appendages` | dict |
| `brain_regen_capacity` | str |
| `cancer_immunoediting_phases` | list |
| `dna_damage_types` | dict |
| `dna_repair_pathways` | dict |
| `epigenetic_clocks` | dict |
| `exosome_biogenesis_pathway` | str |
| `exosome_cargo_types` | list |
| `exosome_diameter_nm_range` | list |
| `exosome_uptake_mechanisms` | list |
| `heart_regen_capacity` | str |
| `kidney_regen_capacity` | str |
| `lnp_diameter_range_nm` | list |
| `lnp_endosomal_escape_range_pct` | list |
| `lnp_zeta_potential_range_mv` | list |
| `oxphos_complexes` | list |
| `regen_nutrient_demand` | dict |
| `sasp_factors` | list |
| `senescence_markers` | list |
| `senescent_cell_types` | list |
| `shelterin_complex_proteins` | list |
| `sirtuin_family_members` | list |
| `sirtuin_nad_dependency` | bool |
| `spinal_cord_regen_capacity` | str |
| `stem_cell_types` | dict |
| `telomerase_expression_somatic` | bool |
| `telomerase_expression_stem_cells` | bool |

## Appendix C — Section-4 function reference (all 52 top-level functions)

Lines 8511–10346 contain 52 top-level functions: 37 numbered mechanism models
(IDs #0–35 plus #37 — #36 is an unused reservation — plus supporting
failure/variability/regeneration subsystems).
Signatures are verbatim; contracts are one-line summaries of verified
behavior (post-fuzz-campaign state).

| Line | Function | Signature | Contract |
|---|---|---|---|
| 8515 | `clamp()` | `(x, lo=0.0, hi=1.0)` | Bounds helper used by every model. |
| 8519 | `telomere_total_loss_bp_per_year()` | `()` | Single source of truth for untreated attrition: 25 bp/yr base + division-driven loss. Used identically by init, the bio-age inversion, and monthly dynamics (round-3 reconciliation). |
| 8529 | `telomere_dynamics()` | `(current_bp, age_years, divisions, telomerase_active)` | One-month telomere step: base loss + per-division loss (50 bp each, 0.02 divisions/mo), telomerase gain when active; returns (new_bp, divisions). |
| 8549 | `dna_damage_model()` | `(current_lesions, repair_boosted)` | Exact stepping solution for persistent per-cell lesions: U(t+dt)=Ueq+(U−Ueq)e^(−k·dt), k=−ln(1−repair_eff). Returns (new_lesions, repaired, produced); count conservation verified. |
| 8585 | `senescence_model()` | `(current_pct, telomere_bp, inflammation, senolytic_dose, immune_function=35)` | Senescent burden dynamics: accumulation from short telomeres/inflammation, natural clearance ∝ immune function (0.3%/mo coefficient, round-3 recalibrated), senolytic pulse clearance (quarterly), SASP feedback. Returns 5-tuple incl. formed/cleared cell counts for the ledger. |
| 8647 | `mitochondrial_model()` | `(current_pct, rejuvenation_active)` | Biogenesis +5%/mo and mitophagy 2× under treatment vs 0.8%/yr decline untreated; floored at 10%. |
| 8658 | `stem_cell_pool_model()` | `(current_pct, chief_juice_active, fat_available_kg, essential_fat_kg=0, accelerated=False)` | The conversion engine: draws fat above the essential floor, converts at `net_conversion_efficiency_pct` (75.6% modeled, grade D), returns (pool_pct, fat_consumed_kg, cells_generated) — the mass-balance handoff to `fat_dynamics`. |
| 8713 | `inflammation_model()` | `(current, senescent_burden, chief_juice_active, body_fat_pct=25)` | Inflammaging: rises with senescent burden (SASP), adipose inflammation above 25% fat (6× fold), treated reduction; floored. |
| 8747 | `organ_repair_model()` | `(organ_score, stem_cell_pool, chief_juice_active, organ_name='')` | Each of 9 organ scores repairs toward 100 proportional to stem-cell pool under treatment; disease-baseline aware via organ_name. |
| 8765 | `immune_rejuvenation_model()` | `(immune_pct, thymus_pct, naive_t_cells, chief_juice_active)` | Thymic regrowth 2%/mo + naive-T replenishment from thymic output under treatment; untreated exponential decay floored at the 1e9 init floor (round-6 fix). Returns (immune, thymus, naive_t). |
| 8806 | `epigenetic_age_model()` | `(current_epigenetic, chronological, chief_juice_active, doses, target_age=18)` | Methylation-clock age: −0.5 yr/dose modeled reversal vs +1 yr/yr chronological gain untreated; governor-clamped. |
| 8850 | `fat_dynamics()` | `(current_fat_pct, weight_kg, chief_juice_active, fat_consumed_kg, tissue_mass_built_kg, hypercaloric_support, anabolic_support)` | Explicit mass ledger: debits conversion draw + regen biomass, credits dietary/support/baseline inputs, metabolic loss; essential-fat floor 5%; returns `FatMassFlow` record. |
| 8941 | `cancer_risk_model()` | `(current_risk, telomerase_active, oncoshield_active, oncocure_active, senescent_burden, stem_cell_pool, stacking_mult)` | Competing-risk cancer dynamics: untreated Gompertz-like incidence × SASP/stem factors; OncoShield prevention and OncoCure cure branches scale with stacking; returns (risk, ctDNA, detected) with detection = risk>50 under treatment / >70 untreated. |
| 8980 | `neural_model()` | `(cognitive, myelination, mental_health, neurotransmitter, paralysis, cj, stem_pool, stacking)` | NeuroRejuvenex/NeuroRegenex: cognitive/myelination/neurotransmitter recovery + paralysis reversal ∝ stem pool; mental health composite. |
| 9015 | `muscle_strength_model()` | `(current_force, cj, mito_function, stacking, months_treated)` | Specific force (N/cm²): myostatin inhibition + mitochondrial support; capped at 30 N/cm² physiological max. |
| 9037 | `bone_strength_model()` | `(current_mpa, cj, stem_pool, stacking, months_treated)` | Compressive strength (MPa): osteoanabolic restoration capped at 200 MPa baseline; gain tracked cumulatively. |
| 9058 | `memory_model()` | `(capacity, recall, dementia_risk, cj, cognitive, stacking)` | MemoMax: memory capacity/recall support + dementia-risk reduction tied to cognitive function. |
| 9082 | `lung_model()` | `(gas_exchange, fibrosis, resistance, cj, immune, stacking)` | PulmoMax: gas-exchange recovery, fibrosis resolution, disease-resistance score. |
| 9106 | `oxygen_capacity_model()` | `(o2_per_rbc, rbc_lifespan, capacity_pct, cj, lung_function, ...)` | HBO/hemo module: O2 carriage per RBC capped at 4 sites/Hb ≈ 1.08e9 molecules (physical bound), RBC lifespan, capacity %. |
| 9130 | `necroptosis_model()` | `(current_pct, cj, stacking)` | EternalYouth Pro: programmed-necrosis inhibition; flagged preclinical (necroptosis is tumor-suppressive). |
| 9146 | `cosmetic_model()` | `(wrinkles, gray_hair, cj, stacking)` | Wrinkle/gray-hair cosmetic scores — explicitly the weakest-evidence module. |
| 9162 | `compute_stacking_multiplier()` | `(months_treated, chief_juice_active, stem_pool, telomere_bp, mito_function, immune_function)` | Multiplicative synergy product of 4 health-weighted factors × 1.2 global × 6-month ramp; returns exactly 1.0 undosed. Pharmacogenomic levers applied by caller only in dosed months (round-6). |
| 9191 | `proteostasis_model()` | `(autophagy, proteasome, aggregates, cj, stacking)` | 2× autophagy/proteasome activation vs 0.8%/yr declines; aggregate burden accumulates untreated, cleared under treatment; floors at 10%. |
| 9222 | `nutrient_sensing_model()` | `(insulin_sens, mtor, sirtuin, metabolic_eff, cj, stacking)` | NutriSense: mTOR inhibition, AMPK/insulin-sensitizer, sirtuin activation; floors per round-2 audit. |
| 9257 | `communication_model()` | `(signaling, pro_aging, cj, stacking)` | Intercellular signaling repair + pro-aging factor removal (young-factor restoration). |
| 9280 | `oxidative_stress_model()` | `(ros, antioxidant, lipid_perox, cj, mito_function, stacking)` | OxidShield: ROS reduction, antioxidant capacity (floor 5% constitutive), lipid-peroxidation repair. |
| 9316 | `hormonal_model()` | `(dhea, gh, sex_hormone, thyroid, circadian, cj, stacking)` | HormoneBalance: partial axis restoration sex-adjusted (menopause-aware); floors at physiologic minimums (round-1 fix). |
| 9355 | `plasma_exchange_model()` | `(young_factors, pro_aging, cj, stacking)` | PlasmaSync: 30% pro-aging clearance, young-factor restoration (mouse-parabiosis extrapolation). |
| 9386 | `autoimmune_tolerance_model()` | `(tolerance_pct, autoreactive_pct, cj, prescribed, stacking)` | Tolerance module (#22): tolerogenic induction + autoreactive clone depletion; only active when prescribed. |
| 9407 | `gene_correction_model()` | `(current_pct, cj, prescribed, stacking)` | GeneFix (#23): in-situ editing accumulation; liver-grade ceiling, tissue-limited elsewhere. |
| 9424 | `axial_enthesis_model()` | `(enthesis_inflam, bone_path, joint_mobility, cj, prescribed, stacking)` | Enthesis (#24): IL-17/23 blockade + chondrogenesis; enthesitis resolution, syndesmophyte resorption, mobility restoration. |
| 9464 | `endocrine_gland_regeneration_model()` | `(gland_pct, stem_pool, cj, prescribed, stacking)` | EndoRegen (#25): pituitary/islet/adrenal/parathyroid organoid regen ∝ stem pool. |
| 9482 | `peripheral_nerve_regeneration_model()` | `(conduction_pct, stem_pool, cj, prescribed, stacking)` | NerveRegen (#26): Schwann reprogramming + NGF/GDNF; conduction restoration ∝ pool. |
| 9498 | `mucosal_barrier_model()` | `(integrity_pct, stem_pool, cj, prescribed, stacking)` | MucosalRepair (#27): Lgr5+ expansion + tight-junction repair ∝ pool. |
| 9514 | `neurocircuit_plasticity_model()` | `(balance_pct, cj, prescribed, stacking)` | CircuitReset (#28): fear-extinction + neurogenesis adjunct; composite circuit score. |
| 9529 | `sensory_epithelium_model()` | `(sensory_pct, stem_pool, cj, prescribed, stacking)` | SensoryRegen (#29): photoreceptor/hair-cell regen ∝ pool. |
| 9546 | `assess_benefit_risk()` | `(result, control, patient_conditions)` | Compares treated vs control outcomes against disease burden; returns TREAT / CAUTION / DO NOT TREAT verdict dict. |
| 9610 | `drug_interaction_model()` | `(state, prescribed, safeguards_active)` | Three internal contradictions (immunosuppression↔surveillance 0.55, senolytics↔reprogramming 0.18, mTOR↔regeneration 0.22); clamped ≥0 (round-2 hardening); returns penalty dict into `active_interactions`. |
| 9665 | `assign_individual_variation()` | `(state, patient_seed)` | Per-patient draws: responder class (non-responder 14%/×0.35, typical, hyper-responder 8%/×1.45/risk×1.9), PGx response [0.15,2.2], clearance [0.35,2.5], immune/regen/adverse multipliers, correlated delivery/immune hazard factors (lognormal). |
| 9725 | `_natural_marker_levels()` | `(state)` | Computes the untreated-equivalent senescence/inflammation levels for withdrawal-time overshoot snapshots (round-5 fix). |
| 9763 | `discontinuation_rebound_model()` | `(state, prescribed)` | Post-stop dynamics: overshoot targets are withdrawal-time snapshots `max(1.6×withdrawn, untreated-equivalent)` capped at 90% lethal band; `persist_*` fractions decay gain-above-baseline only (round-5 fixes). |
| 9854 | `safety_model()` | `(state, month, chief_juice, prescribed, safeguards_active=True, surveillance=...)` | 8 hazard classes compounded monthly × `adverse_risk_multiplier` × correlated hazard factors; `mitig_*` efficacies attenuate; cumulative incidence monotone; 5% interlock = permanent DSMB halt; appends `risk_breakdown`/`risk_trajectory`. |
| 9995 | `nutrient_dynamics_model()` | `(state, regen_demand)` | Draws 6 nutrient pools down under regenerative load; Liebig minimum (`nutrient_adequacy_pct`) caps throughput; supplementation refills between cycles. |
| 10027 | `regeneration_supply_factor()` | `(state)` | Combined supply multiplier: stem pool × nutrient adequacy × regen capacity for `_regen_stack`. |
| 10053 | `fibrosis_reversal_model()` | `(fibrosis_pct, architecture_pct, stem_pool, cj, prescribed, stacking)` | FibroClear (#31): activated-fibroblast clearance + collagen crosslink dissolution + architecture rescaffold. |
| 10089 | `repeat_expansion_model()` | `(repeat_pct, toxic_pct, cj, prescribed, stacking)` | RepeatEdit (#32): Cas9-nickase contraction; ~35% residual floor (repeat expansions can't fully contract). |
| 10117 | `latent_reservoir_model()` | `(reservoir_pct, immune_pct, cj, prescribed, stacking)` | ReservoirPurge (#33): provirus/cccDNA excision; ~3% residual floor. |
| 10138 | `internal_tissue_regrowth_model()` | `(regrowth_pct, integration_pct, stem_pool, cj, prescribed, stacking)` | TissueForge (#34): segment regrowth then functional integration lagging anatomy. |
| 10169 | `delivery_platform_model()` | `(hepatic, hsc, cns, cj, stacking)` | DeliverMax (#35): per-compartment coverage ceilings (liver 90%, HSC 85%, CNS 35%, ganglia 20%); gates whether downstream modules can act. |
| 10199 | `chromosomal_dosage_model()` | `(dosage_error_pct, cj, prescribed, stacking)` | ChromoBalance (#37): XIST/dCas9 dosage normalization; adult architecture persists — partial correction only. |
| 10218 | `appendage_cell_budget()` | `(name, body_weight_kg=70)` | Cell/mass budget for a regrow target: mass → cells via soft-tissue density; returns (total_cells, seed_cells, length_cm). |
| 10236 | `structural_regeneration_model()` | `(missing_structures, blastema_established, stem_cell_reserve, cj, prescribed, ...)` | LimbRegen (#30): supply-limited blastema growth — cell reserve AND biomass budgets both bind; 1.5 mm/day nerve-limited rate; caps at 70% pattern fidelity; runs outside governor; `persist_structural_regrowth=1.0` (regrowth never decays). |

## Appendix D — `SimulationResult`: all 75 fields

`SimulationResult` (lines 8416–8510) is what `simulate_chief_juice()` returns:
monthly time-series arrays plus scalar ledgers and the final `BodyState`.
`alive[]` records *completed* months only — a death truncates the series at
the mortality check; `final_state.alive` + `cause_of_death` carry the truth.

#### Time axis & headline ages

| Field | Type | Default | Role |
|---|---|---|---|
| `months` | List[float] | — | simulated month index (0 = enrollment baseline) |
| `chronological_age` | List[float] | — | calendar age = start_age + months/12 |
| `epigenetic_age` | List[float] | — | methylation-clock age estimate |
| `biological_age` | List[float] | — | composite decline-referenced age on the corrected literal scale (anchor: age-25 peak = 25) |
| `peak_biological_age` | float | 0.0 | — |
| `lowest_biological_age` | float | 999.0 | — |
| `years_gained` | float | 0.0 | — |
| `immortal` | bool | False | — |

#### Core biomarker series

| Field | Type | Default | Role |
|---|---|---|---|
| `telomere_length` | List[float] | — | mean telomere length, bp |
| `senescent_burden` | List[float] | — | % of nucleated cells senescent |
| `mitochondrial_function` | List[float] | — | % of young-adult mitochondrial function |
| `stem_cell_pool` | List[float] | — | % of youthful stem-cell pool |
| `inflammation` | List[float] | — | normalized inflammation level (1.0 = young) |
| `organ_average` | List[float] | — | mean of the 9 organ-function scores |
| `immune_function` | List[float] | — | composite immune score 0-105 |
| `body_fat_pct` | List[float] | — | total body fat % |
| `body_weight_kg` | List[float] | — | total body mass |
| `dna_damage` | List[float] | — | persistent unrepaired lesions per representative cell |
| `dna_repaired_cumulative` | List[float] | — | cumulative repaired-lesion count (ledger) |

#### Dosing & survival series

| Field | Type | Default | Role |
|---|---|---|---|
| `doses` | List[int] | — | doses administered this month (0 in off-cycle/halted months) |
| `alive` | List[bool] | — | True through the last completed month; death truncates the series |
| `cancer_risk` | List[float] | — | modeled annual cancer-risk % |
| `stacking_factor` | List[float] | — | — |

#### Neural, physical & cosmetic series

| Field | Type | Default | Role |
|---|---|---|---|
| `cognitive_function` | List[float] | — | composite cognitive score % |
| `myelination` | List[float] | — | myelin integrity % |
| `mental_health` | List[float] | — | composite mental-health score 0-100 |
| `specific_force` | List[float] | — | muscle specific force N/cm2 |
| `bone_strength` | List[float] | — | bone compressive strength MPa |
| `memory_capacity` | List[float] | — | memory capacity % |
| `gas_exchange` | List[float] | — | pulmonary gas-exchange efficiency % |
| `o2_per_rbc` | List[float] | — | O2 molecules carried per RBC (billions) |
| `necroptosis` | List[float] | — | programmed-necrosis rate % |
| `paralysis_recovery` | List[float] | — | paralysis recovery % |
| `wrinkles` | List[float] | — | wrinkle score 0-100 |
| `gray_hair` | List[float] | — | gray-hair % |

#### Hallmark series

| Field | Type | Default | Role |
|---|---|---|---|
| `autophagy` | List[float] | — | autophagy activity % |
| `proteasome` | List[float] | — | proteasome activity % |
| `protein_aggregates` | List[float] | — | misfolded-protein burden % |
| `insulin_sensitivity` | List[float] | — | insulin sensitivity % |
| `mtor_activity` | List[float] | — | mTOR activity % |
| `sirtuin_activity` | List[float] | — | sirtuin activity % |
| `metabolic_efficiency` | List[float] | — | metabolic efficiency % |
| `signaling_efficiency` | List[float] | — | intercellular signaling % |
| `pro_aging_factors` | List[float] | — | pro-aging plasma factors % |
| `ros_level` | List[float] | — | ROS production % (100 = young) |
| `antioxidant_capacity` | List[float] | — | antioxidant defense % |
| `lipid_peroxidation` | List[float] | — | oxidative lipid damage % |

#### Endocrine & plasma series

| Field | Type | Default | Role |
|---|---|---|---|
| `dhea_level` | List[float] | — | DHEA % of young |
| `gh_level` | List[float] | — | growth hormone % of young |
| `sex_hormone_balance` | List[float] | — | sex-hormone balance % |
| `thyroid_function` | List[float] | — | thyroid function % |
| `circadian_rhythm` | List[float] | — | circadian health % |
| `plasma_young_factors` | List[float] | — | young plasma factors % |
| `plasma_pro_aging` | List[float] | — | pro-aging plasma factors % |

#### Final state & mass ledgers

| Field | Type | Default | Role |
|---|---|---|---|
| `final_state` | Optional[cj.BodyState] | None | BodyState at last completed month (None if died at init) |
| `total_doses` | int | 0 | cumulative doses administered |
| `total_stem_cells` | float | 0.0 | cumulative stem cells generated (ledger) |
| `total_senescent_cleared` | float | 0.0 | cumulative senescent cells cleared |
| `total_fat_used_kg` | float | 0.0 | cumulative fat drawn for conversion |
| `total_regen_biomass_draw_kg` | float | 0.0 | cumulative fat drawn for tissue synthesis |
| `total_regen_tissue_built_kg` | float | 0.0 | cumulative finished tissue mass |
| `total_dietary_fat_input_kg` | float | 0.0 | compensatory dietary fat input |
| `total_support_fat_input_kg` | float | 0.0 | hypercaloric/anabolic support input |
| `total_baseline_fat_input_kg` | float | 0.0 | ordinary dietary fat gain |
| `total_metabolic_mass_loss_kg` | float | 0.0 | mass oxidized/excreted |
| `total_cells_consumed_by_regen` | float | 0.0 | cells consumed building/regrowing tissue |

#### Regeneration bookkeeping

| Field | Type | Default | Role |
|---|---|---|---|
| `regen_progress` | List[dict] | — | per-structure regrowth progress dicts |
| `regen_completed_month` | dict | — | month each structure completed (or absent) |
| `stem_cell_reserve` | List[float] | — | engrafted stem-cell reserve count over time |
| `regen_stalled_months` | int | 0 | months regrowth wanted but lacked supply |

#### Risk & adverse-event bookkeeping

| Field | Type | Default | Role |
|---|---|---|---|
| `cumulative_severe_risk_pct` | float | 0.0 | sum of severe-hazard incidences (diagnostic, not survival) |
| `safety_halt_months` | int | 0 | months the safety interlock was tripped |
| `adverse_events` | List[tuple] | — | (month, class, severity) tuples |
| `risk_breakdown` | dict | — | per-hazard-class cumulative incidence dict |
| `risk_trajectory` | List[float] | — | cumulative severe-risk % over time |
