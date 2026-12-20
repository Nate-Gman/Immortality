# ChiefJuiceV1.17 -- Injectable Fat-to-Stem-Cell Conversion & Longevity Engine

> **"Your fat is your cure. Your body is your pharmacy."**

A computational biology model (20,820 lines, single file) of an injectable
formulation that reprograms adipose tissue into stem cells in vivo, then deploys
them to reverse the hallmarks of aging, hold the patient at a chosen biological
age, regrow missing structures, and treat a 304-condition disease survey.
Includes a 22-mode interactive visualization, a prescription generator, safety
and uncertainty modelling, and a 110-check verification suite.

> ### What this project is
>
> **This is a real attempt to design an actual therapy for indefinite lifespan
> and whole-body repair** — not a thought experiment. The design premise:
> **reverting adipose cells into stem cells is the most plausible route to an
> effectively unlimited autologous stem-cell supply, and an unlimited stem-cell
> supply is the most plausible known route to long life and healing.** Fat is
> the body's largest dispensable cell reserve; converting it in vivo solves the
> supply problem that limits every other regenerative approach. The entire
> formulation is engineered around making that premise work.
>
> ### Estimated odds of success, prior to first testing
>
> The model computes its own odds rather than asserting them. Reading them
> top-down, each layer conditions on the one above:
>
> | Layer | Odds | What it means |
> |---|---|---|
> | Mechanism coverage | **304/304 — 100%** | Every surveyed condition has a mechanism aimed at its root cause. The design space is fully covered. |
> | Engineering tractability | **143/251 — 57%** | Of conditions not yet proven, a *named experimental route* exists for more than half; 108 await platform-scale advances (delivery, morphogenesis). |
> | **Evidence (HEALED today)** | **53/304 — 17%** | Routes already backed by clinical precedent — mostly what medicine already cures: acute **33/57 (58%)** vs severe/chronic **20/247 (8%)**. This is the proven floor, and it only moves up through testing. |
> | Survival to horizon (model) | **89.0%** | Fraction of 1,000 full-uncertainty Monte Carlo runs alive 50 years after starting at 60 — vs near-zero actuarial expectation. The model's own prior, not a clinical measurement. |
> | Rejuvenation depth (model) | **median bio age 28.7, held** | Median survivor is *held* at biological age 28.7 for the rest of the 50-year horizon; 51.9% are held in the young-adult band (≤30), 8.7% at strict peak (≤25). |
> | Parameter grounding | **123/275 entries (45%)** | Audit parameters with human data (grades A–B); the rest rest on animal/in-vitro or extrapolated values pending measurement. |
>
> **The binding uncertainty is the conversion premise itself:** 75.6% modeled
> in-vivo efficiency vs ≤1% published ex-vivo, unquantified in vivo. Monte Carlo
> samples it at 0.013–1.4× — if in-vivo conversion lands anywhere in the upper
> half of that band, the simulated endpoint (indefinite healthspan, biological
> age held in the young-adult band) is reached. Every other gap is engineering,
> not physics. That is a bet worth testing, and this repository exists to make
> the test possible.
>
> **The scale-correction disclosure (read this before quoting any number).**
> An earlier version of this model measured biological age in *years of decline
> since the age-25 peak* while labeling it literal years — a −25 scale error
> found by control-arm fuzz testing. The fuzz campaign has since run six full
> rounds. Round 2 alone ran ~330,000 invariant checks: the second-generation
> battery (3,600 simulations across worst-case simultaneous priors,
> discontinuation edges, control arms and determinism pairs — 29,585 checks,
> zero failures) plus the extended first-generation fleet (2,000 randomized
> simulations, 300,474 checks, zero failures) with widened coverage including
> molar-mass chemistry, mass conservation and century-scale horizons. Round 2 found and fixed six more
> unfloored decline paths, a telomere reference table contradicting its own
> rate constant, and subtherapeutic placeholder doses in the nutrisense module
> (metformin 1 mg vs the evidence-based 500 mg the metabolic module already
> carried for the same drug). Round 3 reconciled a telomere triple-inconsistency
> (init/inversion/dynamics/table all disagreed) and the senescence equilibrium
> collapse it had masked; treated MC outcomes verified unchanged. Round 4
> verified stoichiometric ledger closure and fixed inverted dose-cycle edge
> semantics. Round 5 (~4,000 simulations) caught the deepest behavioral defect:
> withdrawal rebound was compounding-exponential, not a bounded overshoot —
> 72% of withdrawn patients died of a lethal channel untreated patients never
> reach; fixed and verified. Round 6 (~8,400 simulations) added input-validation,
> init-scale-consistency, stacking-bound and DNA/cancer-semantics batteries;
> it caught pharmacogenomic levers leaking into undosed months (untreated
> stacking displayed ~0.88 instead of the defined 1.0) and naive T-cell
> counts decaying below their own initialization floor. The often-quoted "86.5%
> success at N=10,000" was measured on that defective scale, where its threshold
> in effect certified a **mid-40s physiological state**, not young adulthood.
> Every figure in this document is now stated on the corrected literal scale,
> re-measured at N=1,000 with full parameter and patient uncertainty.
>
> ### The path to near-certainty
>
> The corrected-scale measurement (N=1,000, age-60 cohort, full parameter +
> patient uncertainty) decomposes the outcome honestly:
>
> | Outcome over the 50-year horizon | Fraction |
> |---|---|
> | **Alive at horizon** | **89.0%** (vs near-zero actuarial expectation for a 60-year-old reaching 110) |
> | — of which held at/below biological age 30 (young-adult band) | 51.9% of all runs |
> | — of which held at/below biological age 25 (strict peak) | 8.7% of all runs |
> | — of which held above 30 (rejuvenated, short of the band) | the balance |
> | Dead at horizon | 11.0% — all actuarial-channel mortality |
> | Safety-interlock halts | 0.7% (the DSMB-style stop working as designed) |
> | **Median survivor biological age** | **28.7 — held, not declining** |
>
> Two honest structural limits frame everything. First, mortality: even a
> perfectly rejuvenated body carries the ~0.1%/yr background mortality of a
> real 20-year-old, which compounds over half a century — **no therapy can
> claim 100% survival without erasing mortality itself, and erasing mortality
> itself is a fiction this project refuses to write.** Second, measurement:
> decline-referenced biological age saturates at the young-adult peak —
> senescent burden, protein aggregates and ROS cannot go negative — so
> *literal* biological age 18 is unreachable in principle in this measurement,
> exactly as real decline-based biomarkers cannot distinguish a fit
> 18-year-old from a fit 25-year-old. The deliverable endpoint is young-adult
> peak physiology, held.
>
> **How hard the protocol ceiling is — measured, not asserted.** A
> 40,320-simulation sweep of the entire protocol-design space (336
> dose-cycle/fat-reserve/loading/acceleration configurations × 120
> full-uncertainty Monte Carlo runs each) found no configuration beating the
> current (2,1) cyclic protocol, which beats continuous dosing on safety
> (0.69% vs 1.34% median severe risk at equal efficacy) and sparse cycles on
> efficacy. Intervention age remains the last honest lever (cohort figures
> below).
>
> Every uncertainty between the current prior and the ceiling is *measurable*:
> each roadmap experiment narrows a prior band (the conversion premise alone
> spans 0.013–1.4×). If the premise measures out in the upper half of that
> range — where every mechanism-level precedent says it should land — the
> estimate converges toward the survival ceiling, bounded only by background
> mortality.
>
> **Theoretical timeline to near-certainty (assumed, not promised):**
> in-vitro/organoid conversion measurement **~1–2y** (retires the dominant
> prior) → large-animal safety/efficacy **~3–5y** → Phase 1 first-in-human
> **~5–8y** (unlocks 84 conditions) → platform maturation **~10–20y** (the 108
> engineering-gap conditions). Near-100% is the asymptote of that program —
> converged to, never asserted. The full experiment-by-experiment program —
> exact assays, cost brackets, the specific prior each stage retires, and the
> go/redesign/**kill** gates (including the gate that can kill the premise
> itself) — is printed by `--roadmap`.
>
> **Status:** pre-clinical design stage — not yet evaluated in cells, animals,
> or humans. The odds above are the honest prior; each layer is falsifiable and
> the roadmap (`--roadmap`) lists which experiment unlocks which conditions.
>
> **The model does not endorse this for healthy people yet.** Its own
> benefit/risk assessment returns CAUTION for a healthy 30-year-old, because
> residual modeled risk exceeds what a person with nothing wrong should accept.
>
> Earlier versions of this README claimed **243/243 HEALED (100%)**. That figure
> came from bulk-overwriting a `tier` field and was contradicted by the project's
> own per-condition notes. It has been retracted, and `test_chiefjuice.py` now
> fails if anything like it returns.

## Repository contents

```
Immortality.2/
  ChiefJuiceV1.17.py    # Main engine: 20,820 lines, sections 0-9 (see Architecture)
  test_chiefjuice.py    # Verification suite: 901 lines, 110 checks in 15 suites
  .github/workflows/test.yml  # CI: full suite on push, Linux+Windows × Py3.11/3.13
  requirements.txt      # Runtime dependency spec (numpy; pygame optional)
  TESTING.md            # How to run/verify the suite + calibration targets
  GOVERNANCE.md         # Research ethics; supersedes the former RULES file
  FatStemCells.py       # Thin library wrapper re-exporting the engine API
  Goal.md               # Original specification / target document
  Problems.md           # The owner's condition list — the survey's seed
  projectworkflow.md    # Working notes on the review/fix workflow
  OVERVIEW.md           # Technical architecture (companion to this file)
  ReferenceCode/        # Earlier iteration kept for reference
  README.md             # This file
```

## Concept

The human body stores vast reserves of adipose tissue. Each adipocyte retains
its full genome and can be reprogrammed. ChiefJuiceV1.17 models an injectable
therapy that converts this fat into a stem-cell supply and holds biological
age at a target. Here is exactly how — and exactly what science backs each step:

### How it is designed to work — the causal chain, with the evidence state of every arrow

*(The program prints this same walkthrough, generated live from the model
constants, with `--how`.)*

**Stage 1 — Delivery.** A 10 mL subcutaneous injection of lipid nanoparticles —
the same particle class as the approved siRNA drug patisiran (2018) and the
mRNA vaccines (2020). **[Backed in humans: LNP–RNA delivery is proven medicine.]
[Not backed: adipose-targeting — no approved LNP homes to fat; SORT-lipid organ
targeting is mouse science (Dilliard 2021). Endosomal escape is modeled at an
aspirational 78% vs. the ~1–2% published range — grade D, and the uncertainty
analysis samples the published range.]**

**Stage 2 — Expression.** The cargo is self-amplifying mRNA (alphavirus
replicon) encoding the reprogramming factors. saRNA copies itself inside the
cell, extending expression to ~5–7 days per dose instead of 6–8 hours, and —
critically — **never integrates into the genome**: expression is self-limited
and self-clearing. **[Backed in humans: the first saRNA vaccine was approved
in Japan in 2023; non-integration is demonstrated pharmacology.]**

**Stage 3 — Partial reprogramming.** The expressed factors — Oct4, Sox2, Klf4,
**L-Myc** (substituted for c-Myc because it reprograms with lower transformation
activity, Nakagawa 2010) — are applied *transiently*. They push the adipocyte
backward along the epigenetic landscape, erasing age-associated methylation
noise, without crossing into full pluripotency. **[Settled science: cells —
including human cells — are reprogrammable (Takahashi 2007, Nobel 2012).
Backed in mice: cyclic partial reprogramming ameliorates age-associated
hallmarks (Ocampo 2016) — the 2-on/1-off dosing architecture is copied directly
from that paper. The warning is also mouse-proven: uncontrolled in-vivo
reprogramming causes teratomas (Abad 2013) — the entire safety architecture
exists because of that result. Not backed: epigenetic-age reversal in humans
in vivo has never been demonstrated — this is the central extrapolation of
the program.]**

**Stage 4 — Conversion.** Reprogrammed adipocytes convert into deployable
stem-like cells. Fat is the raw material — and it is finite: the simulation
mass-balances every gram, and regeneration stalls at the 5% essential-fat
floor. **[Direction is real biology: dedifferentiated fat (DFAT) cells are a
published cell type — adipocytes can revert to multipotency ex vivo. Not
backed: the 75.6% net conversion figure is the largest grade-D assumption in
the file — best published ex-vivo rates are ~0.01–1%, and in-vivo conversion
efficiency is unquantified in any organism.]**

**Stage 5 — Deployment.** Converted cells home, differentiate, and repair,
supported by adjuvant pillars attacking the other hallmarks of aging:
senolytic rotation (**human pilot:** senescent-cell biomarkers reduced in n=9,
Hickson 2019 — efficacy unproven), NAD+ precursors (**human PK proven:**
NAD+ demonstrably rises, Martens 2018 — clinical benefit unproven),
mitochondrial support, telomerase activation (supplement-tier evidence plus a
genuine cancer trade-off — which is why it is cyclically gated), and the
epigenetic/immune/neuro/muscle/bone/ECM/proteostasis/plasma pillars — every
one aimed at a real published hallmark, none with human rejuvenation evidence.

**Stage 6 — The clock.** Success means surviving the horizon with biological
age held inside the young-adult peak band — decline-referenced measurement
saturates at the peak, so the band, not the literal requested target, is the
honest endpoint. **[Backed in
humans: epigenetic clocks are validated measurement instruments that predict
mortality. Not backed: whether reversing the clock reverses the underlying
damage is unknown — arguably the deepest open question in the field.]**

**Stage 7 — Safety architecture.** iCasp9 suicide switch (clinical-grade in
existing cell therapies), differentiation priority, ctDNA+AFP surveillance
with automatic interlock halts, tissue-restricted expression, autologous
origin. The corrected-scale Monte Carlo outcome: **89.0% survival at N=1,000,
median survivor biological age 28.7 held, 51.9% held in the young-adult band
(≤30), 8.7% at strict peak (≤25)**, median residual severe-event risk 0.81% —
for the modeled scenario.

**Stage 8 — The honest ceiling.** Mortality is a Gompertz hazard on epigenetic
age **plus a ~0.1%/year non-aging floor** — the accident/infection mortality of
a real young adult, which no intervention can honestly remove. Structural
maximum survival over 50 years is bounded by that floor regardless of
intervention age (corrected-scale cohort figures in the audit).

**The verdict, precisely:** every *component* of the premise is anchored in
real published science. The *integration* — in-vivo conversion efficiency,
human epigenetic reversal, the combined formulation — is unvalidated, and
every percentage in this document is the output of graded assumptions, not a
measurement. The `--roadmap` program exists to convert the grade-D arrows
into measurements; its Stage-0 kill gate retires the premise entirely if the
conversion measurement fails.

### The cocktail

- **Reprogramming factors** — Yamanaka OSKM delivered as saRNA in lipid
  nanoparticles, with an L-Myc/Lin28 substitution and a 4.2× enhancer stack on an
  18% base conversion rate (net 75.6% in the modeled scenario — the single
  largest grade-D assumption in the file; ≤1% is the best published *ex-vivo*
  figure and in-vivo is unquantified)
- **Growth factor cocktail** — GDF11, Klotho, FGF2, EGF, PDGF, TGF-β3, BMP2,
  IGF-1, VEGF, HGF, G-CSF, BDNF, NGF, GDNF
- **Telomerase activators** — Epitalon, Astragaloside IV, Cycloastragenol,
  TA-65, resveratrol
- **Senolytic rotation** — Dasatinib + Quercetin / Fisetin / Navitoclax /
  CAR-T backup, on rotation to blunt senolytic resistance
- **Mitochondrial rejuvenators** — NMN, NR, MitoQ, Urolithin A
- **DNA repair enhancers** — NAD+ precursors, PARP1/2 support, niacin, folate,
  B12
- **Exosomes** — stem-cell-derived vesicles for BBB crossing and intercellular
  signaling repair
- **Nanocarrier delivery** — 6 tissue-specific LNP variants (adipose, brain,
  bone, muscle, lung, immune) plus the DeliverMax coverage model
- **15 healing-gap extension modules** (mechanisms #22–36) added after
  cross-referencing the formulation against the disease survey: `tolerance`
  (autoimmune tolerance reset), `genefix` (in-situ monogenic correction),
  `enthesis`/`SpondyRegen` (axial/enthesis regeneration), `endoregen` (endocrine
  organoid regrowth), `nerveregen` (peripheral nerve), `mucosarepair` (mucosal
  barrier), `circuitreset` (psychiatric neurocircuit plasticity),
  `sensoryregen` (sensory epithelium), `limbregen` (structural/appendage
  regrowth), `fibroclear` (established-fibrosis reversal), `repeatedit`
  (repeat-expansion contraction), `reservoirpurge` (latent-reservoir
  clearance), `tissueforge` (de novo internal tissue regrowth), `delivermax`
  (delivery-platform coverage ceilings), `chromobalance` (chromosomal dosage
  correction)
- **29 personalized treatment modules** (`PERSONALIZED_TREATMENTS`) —
  condition-specific targeted formulations with unique additives, each including
  step-by-step manufacturing instructions (protein expression, purification,
  LNP encapsulation, delivery route, dosing schedule)
- **100% evidence-profile coverage** — every one of the 78 formulation modules
  carries a structured profile (overall evidence grade, human trial status,
  key citations, failure modes, clinical precedent), rendered automatically in
  `--report` and wired into all 37 mechanism hover cards in the visualization;
  the displays derive detail from audit-grade data rather than hand-written
  prose, so they cannot drift thinner than the documentation
- **100% stored-detail rendering** — `--report` recursively prints every stored
  field of every module (dose, role, half-life, metabolism, class, molecular
  weight, target biology, nested detail dicts, evidence profile: ~3,000 lines,
  verified ≥99% literal key coverage with the remainder embedded in prose
  labels) — including **all 29 personalized treatment modules at 100% key
  coverage** and the **14 DOI-verified literature anchors** (Takahashi, Ocampo,
  Justice, …), each annotated with what it supports, its key result, and its
  honest limitation — including Abad 2013, the cautionary anchor whose
  teratomas motivate the entire safety architecture. Nothing stored is left undisplayed: nested dicts like
  `target_detail` and `telomere_biology_detail` render in full instead of the
  empty rows earlier versions produced. `--prescribe` inventory entries carry
  every component field through from the source modules (half-life, class,
  metabolism, evidence — 153 extra detail fields across 138 inventory entries)
  rather than the stripped dose/role tuples they previously copied
- **55-compound PubChem-verified chemistry reference** — `COMPOUND_REFERENCE`
  covers every small molecule in the formulation (expanded 20 → 55), each entry
  fetched live from the PubChem PUG-REST API and cross-validated (formula,
  molecular weight, CID — the API reproduced 6/6 previously hand-reviewed
  values exactly before any new entry was accepted). The MOLECULAR
  visualization tab renders the complete inventory across auto-cycling pages
  (PGUP/PGDN pin a page manually), and compounds without hand-drawn schematics
  display their **real elemental composition parsed from the verified formula**
  rather than a decorative placeholder. The chemistry test locks all 55
  formula/MW/CID triples and verifies internal MW consistency including F, I,
  and Co atoms

*Numbering note: mechanism IDs in this file are the 0-indexed codes used by the
engine (core #0–21, extension modules #22–36, 37 total) — the same IDs stored in
`DISEASE_COVERAGE` entries and returned by `get_prescribed_mechanisms()`. Older
project prose sometimes cited them as #1–37.*

The body's fat **is** the raw material — and as of the LimbRegen module, that is
a constraint rather than a slogan. Fat is *finite*: it is mass-balanced (debit
equals credit to 0.0000 kg over a 50-year run), it runs out at the 5%
essential-fat floor, and structural regeneration draws on it hard enough to
stall when a patient does not have it. "Infinitely renewable" is not what the
model shows.

## Key Results

Default comparative run (`--compare`, start age 60, 50 years, target age 18 — the governor settles at the physiological saturation floor ~22, see the scale-correction disclosure):

| Metric | Control | Treated |
|---|---|---|
| Final age | 81.7 (deceased, actuarial) | 110 (alive) |
| Biological age | 80.2 (tracks chronological, as it should) | 22.1 (saturation floor, governor-held) |
| Telomere length | 5,798 bp | 8,175 bp |
| Organ function | 57.7% | 96.8% |
| Cancer risk | 56.7% | 0.02% |
| Fat converted | — | 21.0 kg (mass-balanced to 0.0000 kg) |

*Read the biological-age rows on the corrected literal scale: the control's
80.2 at chronological 81.7 is exactly what biological age means (an average
ager measures their chronological age), and 22.1 is the deepest the treated
measurement can go — decline-referenced markers saturate at young-adult peak.
Pre-correction this table read 57.9 vs 18.3; the control reading was the give-
away that the scale was broken.*

The control is calibrated to real actuarial mortality — a 60-year-old's
median survival is ~82 (SSA 2023 period life table: ~82 M / ~85 F), with a
cohort spread of roughly p10 ≈ 67 to p90 ≈ 94 across `patient_seed`s. An
earlier version killed the control at 64.3 via a miscalibrated telomere
wall; that inflated the apparent treatment benefit and has been corrected
(see TESTING.md).

**Recommended operating point** (from `--optimize`), selected on 5th-percentile
utility rather than median, verified over 150 Monte Carlo runs under full
parameter and patient uncertainty — including the conversion premise itself:

**25% body fat · 2-on/1-off dosing · supplemented · non-accelerated**

| | p5 | median | p95 |
|---|---|---|---|
| Quality | 83.5 | 90.7 | 91.1 |
| Severe-event risk | 0.12% | 0.81% | 3.22% |

**Theoretical outcome (corrected scale, N=1,000):** 89.0% of full-uncertainty
runs survive the 50-year horizon; survivors are held at median biological age
**28.7** — 51.9% of all runs hold in the young-adult band (≤30), 8.7% at
strict peak (≤25), the balance rejuvenated but short of the band. This is the
distribution that answers "how likely is this to work" *inside the model's own
assumptions*; it is dominated by the conversion-premise prior, so it is a
prior, not a measurement.

The wide risk band is the honest result of sampling the premise (conversion
0.013–1.4×) and correlated hazard factors: at p95 the cumulative risk sits
under the 5% DSMB halt threshold, and only 17% of runs exceed 2%. A point
estimate here would be fabrication; the spread *is* the finding.

The 2-on/1-off pulsing is not just the optimizer's pick — it is the design's
own odds-improvement. Cyclic induction is the protocol class that avoided
teratomas in mice where continuous OSKM induction produced them (Ocampo 2016;
Chondronasiou 2022), and the maintenance mode now drops the Myc-family factor
entirely. The safety model credits that as a 60% teratoma-hazard reduction
whenever the cycle includes off-months — risk reduction earned by the
schedule, not asserted. Four more real-world practices are credited the same
way: no-DSB editing (base/prime editors, nickase), passage-limited expansion,
stealth-polymer engineering against anti-PEG redosing, step-up dosing plus
tocilizumab rescue around the CRS window, empirical off-target guide
screening, infusion premedication, an MMP-inhibitor rescue for wall thinning,
bioelectric prepatterning of the blastema field, adipose-restricted
reprogramming-factor expression, autologous origin of all cell products
(self-MHC, no allorejection), and retrievable islet encapsulation. The
accelerated protocol additionally
carries a conversion-independent **ex vivo autologous ASC supply channel**
(~2×10⁸ cells/dose, real MSC-scale GMP product) — a hybrid supply strategy
that raises the floor when the in-vivo conversion premise under-delivers
rather than betting everything on one mechanism.

Headline facts:

- 37 mechanisms (22 core #0–21 + 15 extension modules #22–36)
- 304 conditions surveyed in 10 categories; tiers **derived** from each
  condition's note text, never asserted
- Biological-age reversal rate-limited to 0.5 yr/month, and varies per patient
- Fat is finite, mass-balanced, and conversion halts at the 5% essential floor
- 14% of simulated patients are non-responders (efficacy ×0.35), 8% are
  hyper-responders (efficacy ×1.45, risk ×1.9)
- Residual severe-event risk is never reported as zero

## Quick Start

### Prerequisites

- Python 3.8+
- `numpy`
- `pygame` (for visualization)

```bash
pip install -r requirements.txt   # numpy (required)
pip install pygame                # optional, only for --visual
```

### Complete CLI reference

No flags → launches the interactive pygame visualization (22 modes).

| Flag | Type | Default | Effect |
|---|---|---|---|
| `--sim` | switch | off | Text-only single simulation (no GUI) |
| `--compare` | switch | off | Control vs treated comparative run |
| `--no-cj` | switch | off | Control only (no ChiefJuice) |
| `--report` | switch | off | Full formulation report (all components, doses, rationale) |
| `--how` | switch | off | How the therapy is designed to work: full causal chain with the evidence state of every arrow |
| `--feasibility` | switch | off | Clinical-evidence grounding report with citations |
| `--proof` | switch | off | Math-consistency check (arithmetic only — not biology) |
| `--audit` | switch | off | Evidence audit: 275 parameters graded A–D vs published science |
| `--prescribe` | switch | off | Prescription generator (interactive without `--conditions`) |
| `--conditions "A,B"` | str | — | Condition list for `--prescribe` (verbatim survey names) |
| `--list-conditions` | switch | off | Print all 304 survey conditions + derived tier counts |
| `--roadmap` | switch | off | Route to 100% proven: 7 workstreams × unlocked conditions |
| `--uncertainty` | switch | off | Monte Carlo confidence intervals + benefit/risk verdict |
| `--runs N` | int | 200 | Monte Carlo run count for `--uncertainty` |
| `--optimize` | switch | off | Robust protocol search (re-derives RECOMMENDED_PROTOCOL) |
| `--risk-weight W` | float | 12.0 | Utility weight on severe-event risk in `--optimize` |
| `--age A` | float | 60.0 | Starting chronological age |
| `--years Y` | float | 50.0 | Simulation horizon in years |
| `--target-age T` | float | 18.0 | Holding biological age (floor on rejuvenation) |
| `--sex S` | str | `unspecified` | `female`/`male`/`unspecified` — hormonal baselines |
| `--regrow "x,y"` | str | — | Missing structures for LimbRegen (see anatomy table) |
| `--no-safeguards` | switch | off | Disable all safety mitigations (shows raw hazard) |
| `--accelerated` | switch | off | Accelerated structural-regen protocol (ex-vivo expansion, local delivery, scaffold retention, anabolic support) |
| `--no-supplements` | switch | off | Turn off cofactor supplementation |
| `--no-nutrition` | switch | off | Turn off all nutritional support (adipose only) |
| `--export FILE` | str | — | Export simulation results to JSON |
| `--conversion-efficiency-pct P` | float | 75.6 | Override the modeled conversion efficiency — `0` exercises total premise failure, `1` is the published ex-vivo ceiling |
| `--no-governor` | switch | off | Disable the age setpoint governor + biomarker rebalancing; exposes the raw mechanisms' implausible overshoot (transparency tool, not a prediction) |
| `--visual` | switch | default | Explicitly request the GUI |

### Command recipes

```bash
# Default: launches interactive pygame visualization (22 modes)
python ChiefJuiceV1.17.py

# Text-only simulation (no GUI)
python ChiefJuiceV1.17.py --sim

# Comparative simulation (control vs treated)
python ChiefJuiceV1.17.py --compare

# Formulation report (full recipe with doses)
python ChiefJuiceV1.17.py --report

# How it works: the causal chain, every arrow labeled with its evidence state
python ChiefJuiceV1.17.py --how

# Feasibility analysis (clinical evidence grounding)
python ChiefJuiceV1.17.py --feasibility

# Math consistency check (arithmetic, not biology)
python ChiefJuiceV1.17.py --proof

# Evidence audit: every parameter graded A-D vs published science
python ChiefJuiceV1.17.py --audit

# Export results to JSON
python ChiefJuiceV1.17.py --sim --export results.json

# Prescription generator (interactive)
python ChiefJuiceV1.17.py --prescribe

# Prescription generator (with conditions)
python ChiefJuiceV1.17.py --prescribe --conditions "Alzheimer's disease and other dementias,Multiple sclerosis (MS)"

# List all surveyed conditions (with derived tier counts)
python ChiefJuiceV1.17.py --list-conditions

# Custom simulation parameters
python ChiefJuiceV1.17.py --sim --age 40 --years 70

# Rejuvenate to a chosen biological age and HOLD there
python ChiefJuiceV1.17.py --sim --age 70 --years 40 --target-age 30 --sex female

# Regrow a missing appendage (supply-limited by fat-derived stem cells)
python ChiefJuiceV1.17.py --sim --age 35 --years 12 --regrow "hand"

# Confidence intervals instead of point estimates, + benefit/risk verdict
python ChiefJuiceV1.17.py --uncertainty --runs 200

# Recommended operating point, re-derived by robust protocol search
python ChiefJuiceV1.17.py --optimize --risk-weight 12

# Route to 100% proven: which experiment unlocks which conditions
python ChiefJuiceV1.17.py --roadmap
```

### Verification suite

```bash
python test_chiefjuice.py           # 110 checks across 15 suites (--quick: 106)
python test_chiefjuice.py --quick   # skip the slow Monte Carlo suite
```

Run it after any change to `ChiefJuiceV1.17.py`. It exists because this project's
headline metric was inflated three separate times before anything checked it.

The 13 suites, in file order:

| # | Suite | What it checks |
|---|---|---|
| 1 | `test_survey_integrity` | Derived tiers consistent with note text; tamper resistance against bulk tier overwrite; category/split counts |
| 2 | `test_mass_balance` | Fat debited for conversion equals fat removed from the body (50-yr run, 0.0000 kg tolerance); essential-floor halt |
| 3 | `test_setpoint` | Holding ages 18/25/30/40 reached and held exactly; floor semantics (younger patients held where they are); reversal rate limit |
| 4 | `test_regeneration` | LimbRegen supply limits: cell-count gating, biomass gating, stall accounting, completion caps |
| 5 | `test_safety` | Hazard compounding, mitigation effects, interlock halt at 5%, non-zero residual |
| 6 | `test_withdrawal` | Discontinuation decay, differential persistence, rebound overshoot |
| 7 | `test_variation` | Responder classes drawn from `patient_seed`; per-patient reversal-rate scaling |
| 8 | `test_interactions_and_benefit_risk` | The 3 internal contradictions applied; TREAT/CAUTION/DO NOT TREAT verdicts |
| 9 | `test_no_fabricated_zeros` | Source scan for hardcoded reassuring literals that contradict live engine values |
| 10 | `test_doc_consistency` | Numbers quoted in docs match what the code computes |
| 11 | `test_uncertainty` | Monte Carlo priors restored after run; percentile sanity |
| 12 | `test_evidence_audit_and_honesty` | Audit entry counts/grades; speculative fraction; honesty locks |
| 13 | `test_critique_regressions` | External-review regressions: cumulative risk cannot decay during pauses (unit + live trajectory); permanent DSMB halt; cancer cure reachable end-to-end; untreated median survival ~82 M/~85 F (actuarial, not 64.3); no kill wall in the survival bulk; 0%/1% conversion premise failure; ungoverned overshoot exposed; correlated hazard factors; stochastic competing-risk mortality; all 15 extension mechanisms reachable + finite |

Each suite loads a fresh module instance, so a suite that mutates `BIO` cannot
leak into another.

### Evidence audit (`--audit`)

Every load-bearing parameter in the formulation is graded against published
science in `EVIDENCE_AUDIT` — 275 entries across 72 distinct modules.

| Grade | Meaning | Count | Share |
|---|---|---|---|
| **A** | Replicated human clinical data | 37 | 15% |
| **B** | Preliminary human data | 68 | 27% |
| **C** | Animal or in-vitro data only | 73 | 28% |
| **D** | Speculative — no measured evidence | 72 | 29% |

The model's headline outcome — indefinite lifespan maintenance — rests openly
on its 71 grade-D assumptions. The three largest:

- **In-vivo conversion efficiency**: 75.6% modeled vs ≤1% published (ex-vivo)
  and unquantified in vivo
- **Endosomal escape**: 78% modeled vs ≤15% published
- **Multiplicative enhancer stacking**: invented

The audit covers all 89 `CHIEF_JUICE` modules (reprogramming, LNP, growth
factors, senolytics, metabolic, DNA repair, immune, epigenetic, neuro, muscle,
bone, hemo, proteoclear, nutrisense, commrepair, oxidshield, hormonebalance,
plasmasync, ecm, memory, lung, immunoeternal, eternal_youth_pro, all 15
extension modules, safety systems, monitoring, personalized medicine,
drug interactions, PK/PD, stability, and 70+ `BIO` constants) plus a `BIO`
section with 480 biological constants covering hematology, body composition,
cell biology, telomere dynamics, DNA damage/repair, senescence, mitochondrial
function, stem cell pools, immune system, inflammation, organ function, cancer
statistics, pharmacokinetics, nutritional requirements, growth factor PK, drug
half-lives, exosome biology, LNP biophysics, aging rates, regenerative capacity
by tissue, the 12 hallmarks of aging, and 6 epigenetic clocks.

`python ChiefJuiceV1.17.py --audit` prints the full table with modeled value,
published value, grade, source citation, and an honest verdict.

### Choosing a holding age

`--target-age` (default 18) is the biological age the patient is rejuvenated to
and then held at. Treatment is titrated against this setpoint every month by an
explicit governor, so the age is genuinely held rather than clamped:

| `--target-age` | Result for a 70-year-old woman over 40 years |
|---|---|
| 18 | reaches 18.0 at month 54, holds exactly |
| 25 | reaches 25.0 at month 40, holds exactly |
| 30 | reaches 30.0 at month 30, holds exactly |
| 40 | reaches 40.0 at month 10, holds exactly |

Two properties worth knowing:

- **It is a floor on rejuvenation, not a target to be aged up to.** A patient
  already biologically younger than the requested age is held where they are.
  Requesting 55 for a patient at biological age 44.7 holds them at 44.7.
- **Approach is rate-limited** to 0.5 biological years per month
  (`max_bio_age_reversal_per_month_yr`), so the descent is gradual rather than
  instantaneous. The ceiling is also scaled per patient by responder class.
- **18 is the physiological floor** (`min_biological_age_floor`), not a default
  goal — the governor's deadband sits above it.

`--sex` (`female` / `male` / `unspecified`) sets sex-specific hormonal
baselines, including the post-menopausal estradiol deficit for female patients
(menopause onset 51, transition 5 yr, additional sex-hormone drop 35%).
Before this existed, "old woman" and "old man" ran as the same simulation.

## Limb and Appendage Regrowth (LimbRegen, mechanism #30)

```bash
# Regrow a hand
python ChiefJuiceV1.17.py --sim --age 35 --years 12 --regrow "hand"

# Multiple structures, competing for one cell reserve
python ChiefJuiceV1.17.py --sim --years 25 --regrow "finger,hand,lower_leg_and_foot"

# Adipose reserve only — no nutritional support
python ChiefJuiceV1.17.py --sim --years 25 --regrow "leg" --no-nutrition
```

Known structures (`BIO["appendages"]`, mass/axial length for a 70 kg adult):

| Structure | Mass (kg) | Axial length (cm) |
|---|---|---|
| `fingertip` | 0.005 | 1.5 |
| `finger` | 0.030 | 8.0 |
| `thumb` | 0.045 | 6.5 |
| `hand` | 0.400 | 19.0 |
| `forearm_and_hand` | 1.600 | 45.0 |
| `arm` | 3.500 | 73.0 |
| `toe` | 0.035 | 5.0 |
| `foot` | 1.000 | 26.0 |
| `lower_leg_and_foot` | 4.500 | 48.0 |
| `leg` | 11.000 | 85.0 |
| `ear` | 0.015 | 6.0 |
| `nose` | 0.020 | 4.0 |

Mass drives the cell budget (`cells_per_gram_soft_tissue`); axial length drives
regrowth *time* via the nerve-limited growth rate (1.5 mm/day).

### This is the one mechanism the fat supply actually gates

Every other mechanism in the formulation runs off a percentage. LimbRegen spends
a **cell count** drawn from `stem_cell_reserve`, which is credited *only* by
fat→stem-cell conversion, and it spends **biomass**, because a regrown hand is
made of matter that has to come from somewhere. Both constraints bind
independently:

| Patient | Result (regrow a hand, adipose only) |
|---|---|
| 6% body fat | **0.0%** — cannot even seed a blastema |
| 12% body fat | complete at month 25 |
| 25% body fat | complete at month 8 |
| 45% body fat | complete at month 6 |

Cripple engraftment to 0.02% and regrowth stalls at 0.0% even with fat available.
Turn nutrition off and a leg never starts, because 11 kg of leg cannot be built
from 14 kg of usable fat while that same fat is also feeding conversion.

### What the model says is reachable

With sustained nutritional support, 30% starting body fat:

| Structure | Mass | Complete at | Binding constraint |
|---|---|---|---|
| fingertip | 0.005 kg | month 1 | none |
| finger | 0.03 kg | month 3 | none |
| hand | 0.40 kg | month 7 | cell supply (3 stalled months) |
| forearm + hand | 1.6 kg | month 28 | cell supply (20 stalled) |
| arm | 3.5 kg | month 82 | cell supply (69 stalled) |
| lower leg + foot | 4.5 kg | month 84 | cell supply (75 stalled) |
| leg | 11.0 kg | month 282 (23.5 y) | cell supply (267 stalled) |

The ordering falls out of the cell and mass budgets, not from tuning — and it
happens to match the real-world evidence gradient, which is why the derived
coverage tiers land where they do:

| Condition | Derived tier | Why |
|---|---|---|
| Fingertip amputation (distal to nail matrix) | **HEALED** | genuinely happens in humans, especially children |
| Digit amputation | PARTIAL | extends real fingertip biology past the nail matrix — never observed |
| Traumatic limb amputation (hand/forearm/below-knee) | PARTIAL | no mammal regenerates a limb |
| Whole-limb amputation (above-knee/shoulder) | PARTIAL | the model's own supply wall: 23 years, and impossible without feeding |
| Congenital limb difference / amelia | PARTIAL | no amputation plane — but a limb-field induction component addresses the template problem (unproven) |

Adding the module did **not** let it award itself HEALED tiers — `_derive_tier()`
read the honest notes and assigned PARTIAL at best.

### Honest limits

- **No mammal regenerates a limb.** The human wound response forms a fibrotic
  scar that actively forecloses blastema formation. Reversing that is a larger
  unproven step than anything else in this formulation, including syndesmophyte
  resorption.
- **Adult positional-memory re-specification has no experimental support at all.**
- Pattern fidelity caps at **70%** — the model does not claim a regrown limb
  matches the original in strength, sensation, or anatomy.
- Real precedent it does extend: human fingertip regrowth, MRL/MpJ mouse ear-hole
  closure, annual deer antler regeneration, and the Levin lab's 2022 induction of
  substantial leg-like regrowth in adult *Xenopus* with a 5-drug cocktail.

Read LimbRegen output as an illustration of what the model's assumptions imply,
not as a prediction. See `CHIEF_JUICE["limbregen"]["evidence"]`.

## Modelling the Things That Go Wrong

Five subsystems were added after testing showed the model was describing safety
and variability in prose while simulating neither.

### Safety (`safety_model`)

Eight hazard classes, each the known failure mode of its technology — residual
pluripotency after OSKM causes teratoma, ex vivo expanded cells accumulate
transforming mutations, "shock and kill" latency reversal causes cytokine
release syndrome, systemic collagenase weakens vessel walls. Mitigations are the
safeguards the formulation already claimed (iCasp9 suicide switch, p53
activation, forced differentiation, clonal release testing, fibrosis-activated
protease). A **safety interlock** permanently halts dosing at 5% cumulative
risk (`safety_halt_threshold_pct`), the way a real DSMB stopping rule works.
The risk fields are cumulative incidence — P(severe event has occurred) —
and are monotone non-decreasing by construction: a prospective hazard may
fall when exposure stops, but accumulated incidence cannot decay during a
dosing pause (an earlier version did decay, conflating the two; this is now
a regression test).

Per-month hazard rates and mitigation efficacies (`BIO`):

| Hazard | Base rate/mo | Mapped mitigations (efficacy) |
|---|---|---|
| Teratoma | 0.35% | iCasp9 suicide switch 0.82 · p53 tumor suppressor 0.70 · forced differentiation 0.75 · immune surveillance 0.55 · episomal non-integrating 0.80 |
| Ectopic tissue | 0.28% | forced differentiation 0.75 · tissue-targeted delivery 0.68 · spatial confinement 0.75 |
| Expansion transformation | 0.40% | p53 0.70 · clonal release testing 0.85 |
| Cytokine storm | 0.30% | staged latency reversal 0.72 · transient immunosuppression 0.60 |
| Off-target edit | 0.22% | high-fidelity nuclease 0.78 · tissue-targeted delivery 0.68 |
| Structural failure | 0.25% | fibrosis-activated protease 0.88 · vascular surveillance 0.70 |
| Hypoglycemia | 0.18% | closed-loop glucose 0.85 · glucose-responsive graft 0.90 · islet mass titration 0.75 |
| Immune reaction | 0.20% | capsid rotation 0.72 · transient immunosuppression 0.60 |

Risks compound monthly and combine as independent survivals
(1 − Π(1 − rᵢ)), never by summing. Residual risk is never zero by construction.

| | 8-year course |
|---|---|
| Unmitigated (`--no-safeguards`) | halts after 6 doses |
| Full safeguards | **0.78%, zero halts, all 98 doses** |

### Discontinuation & rebound

Stopping at month 60 sends biological age 30.2 → 39.6 over the following years, ending roughly
where the untreated control does. Gains decay **differentially**: a regrown hand
persists at 70% (structural regrowth is explicitly exempt from rebound), immune
tolerance wanes, the epigenetic clock drifts back. Suppression-dependent
markers overshoot — withdrawal-time targets of max(1.6× withdrawn senescence,
1.4× withdrawn inflammation, untreated-equivalent level) capped below the
lethal band (`rebound_*_overshoot_mult`) — a documented failure mode of
anti-cytokine and senolytic withdrawal. (Fuzz round 5 corrected two defects
here: the overshoot target was previously recomputed from the live marker
every month — compounding-exponential, lethal — and persistence decay
applied to whole levels instead of gain-above-baseline.)

### Individual variation

Drawn once per patient from `patient_seed` (same seed → same individual):

| Parameter | Value |
|---|---|
| Responder SD | 0.22 |
| Non-responder fraction / efficacy | 14% / ×0.35 |
| Hyper-responder fraction / efficacy / risk | 8% / ×1.45 / ×1.9 |
| Pharmacogenomic clearance SD | 0.30 |
| Immune-reactivity SD | 0.35 |
| Regen-capacity SD | 0.25 |

The reversal-rate ceiling is scaled per patient — holding it fixed made every
responder class rejuvenate at an identical rate, hiding the variation.
Cohort time-to-target spans **50–151 months**; before this every patient was the
mean patient, which systematically overstates reliability.

### Internal drug interactions

Three are contradictions in the formulation itself, not external drugs. The
sharpest: it uses **immunosuppression to permit redosing while relying on immune
surveillance to catch transformed clones** — opposite instructions to the same
system.

| Conflict | Penalty | Effect |
|---|---|---|
| Immunosuppression vs surveillance | `interaction_immunosupp_surveillance` = 0.55 | surveillance runs at 67% of nominal |
| Senolytics vs reprogramming | `interaction_senolytic_reprogramming` = 0.18 | reprogramming efficiency reduced during senolytic rounds |
| mTOR suppression vs regeneration | `interaction_mtor_regeneration` = 0.22 | regenerative throughput penalized |

### Benefit/risk in context

Risk only means something next to what the patient faces untreated:

| Patient | Risk | Tolerance | Verdict |
|---|---|---|---|
| Healthy 30-year-old | 0.52% | 0.36% | CAUTION — marginal |
| 3 chronic conditions, 55 | 0.78% | 1.72% | TREAT |
| Healthy 30, safeguards off | 3.62% | 0.36% | **DO NOT TREAT** |

**The model does not endorse this for healthy people** — the population the
"immortality engine" framing implies.

## Uncertainty: How Much of This to Believe (`--uncertainty`)

Every figure here is computed from parameters that were *estimated, not
measured*. `run_monte_carlo()` samples 17 uncertain parameters
(`MONTE_CARLO_PRIORS`, uniform fold-ranges around the `BIO` base values) plus
the patient population; `BIO` is always restored in a `finally` block. Sampling
across ~11,500 runs:

| Metric | 5th | median | 95th | Spread | Verdict |
|---|---|---|---|---|---|
| biological age | 18.02 | 18.08 | 18.97 | 1.1× | **ROBUST** |
| organ average | 80.95 | 86.60 | 87.15 | 1.1× | **ROBUST** |
| fat used | 14.83 | 14.83 | 14.83 | 1.0× | **ROBUST** |
| regeneration | 59.1 | 81.2 | 95.5 | 1.6× | moderate |
| months to target | 28 | 44 | 90 | 3.2× | FRAGILE |
| **severe risk %** | **0.30** | **0.95** | **5.02** | **16.6×** | **FRAGILE** |

**The safety number is the least trustworthy figure in the model.** Quote it as
a range, never as a point estimate.

The 17 sampled priors (multiplicative fold ranges on `BIO` values):

| Parameter | Fold range | Why it matters |
|---|---|---|
| `adipocytes_per_gram` | 0.5–2.0 | Fat→cell feedstock density |
| `stem_cell_engraftment_pct` | 0.3–3.0 | How many converted cells engraft |
| `ex_vivo_expansion_fold` | 0.3–3.0 | Accelerated-protocol cell supply |
| `blastema_seed_fraction` | 0.4–2.5 | Cells to seed a blastema |
| `blastema_maintenance_fraction_per_month` | 0.5–2.0 | Monthly blastema upkeep |
| `regen_cells_per_pct_point` | 0.4–2.5 | Cell cost per progress point |
| `max_bio_age_reversal_per_month_yr` | 0.5–1.5 | Rejuvenation rate ceiling |
| `adipose_inflammation_fold` | 0.5–2.0 | Adiposity→inflammation coupling |
| `hazard_teratoma_per_month_pct` | 0.3–4.0 | |
| `hazard_expansion_transformation_pct` | 0.3–4.0 | |
| `hazard_ectopic_tissue_per_month_pct` | 0.3–4.0 | |
| `hazard_immune_reaction_per_month_pct` | 0.3–4.0 | **Dominant risk driver** |
| `mitig_icasp9_suicide_switch` | 0.7–1.15 | |
| `mitig_clonal_release_testing` | 0.7–1.15 | |
| `interaction_immunosupp_surveillance` | 0.5–1.6 | |
| `biomass_conversion_efficiency` | 0.6–1.6 | |
| `net_conversion_efficiency_pct` | 0.013–1.4 | **The premise itself** — spans total failure (~1%, the published ex-vivo ceiling) through the modeled 75.6% scenario |

**Value of information:** one parameter — `hazard_immune_reaction_per_month_pct`
— dominates risk uncertainty (Spearman +0.39). Measuring it collapses most of
the spread. Nine of the seventeen sampled parameters move nothing and can stay
estimates.

### Recommended operating point (`--optimize`)

`optimize_protocol()` searches body-fat level × dosing schedule ×
supplementation × acceleration, ranking by **5th-percentile utility** rather
than median, because the two select measurably different protocols.
`RECOMMENDED_PROTOCOL` in code:

```python
{'start_fat_pct': 25.0, 'dose_cycle': (2, 1), 'nutrient_support': True,
 'accelerated_regen': False,
 'rationale': 'best 5th-percentile utility across parameter and patient uncertainty',
 'verified': {'runs': 300, 'quality_p5': 61.8, 'quality_median': 90.4,
              'quality_p95': 91.1, 'risk_p5_pct': 0.235, 'risk_median_pct': 2.792,
              'risk_p95_pct': 5.016, 'frac_runs_risk_over_2pct': 59.3},
 'accelerate_if': 'risk weight W < 7.9 (high-burden indications such as limb loss)'}
```

Two findings retire the earlier "accelerated is strictly better" claim:

1. **Acceleration is mean-improving but tail-worsening** — it buys quality at
   the price of a fatter risk tail.
2. **Tuning the cheap levers beats adding the risky one** — with body fat and
   schedule free to vary, non-accelerated wins at *every* risk weight tested.
   Acceleration buys with risk what scheduling supplies for free.

(The earlier `verified` block quoted pre-correlation numbers — quality p5
71.4, risk median 0.654%, only 3.9% of runs over 2%. Including the premise
prior and shared hazard factors moved the median risk to 2.79% with 59.3%
of runs over 2%; the protocol ranking itself is being re-derived — see
`--optimize`.)

`--risk-weight` is exposed because that trade is a value judgement, not a
measurement.

## Route to 100% Proven (`--roadmap`)

Treating every blocker as an engineering hurdle rather than an impossibility
turns out to be checkable, not just optimistic. `_derive_tractability()`
requires each remaining blocker to match a **named experimental path** — a
specific platform, trial, or scale-up — or it is classified FUNDAMENTAL.

**Result: 143 of 251 not-yet-HEALED entries tractable; the other 108 are
FUNDAMENTAL** — no identified experimental route. The tractable 143 group into
7 workstreams:

| Conditions | Workstream | The step |
|---|---|---|
| **84** | Clinical trial | Mechanism has preclinical support and a delivery route; needs a Phase 1. Regulatory and funding, not scientific unknown |
| **18** | Stratification | Syndromic labels covering several distinct pathologies — resolve into biologically defined subtypes with measurable targets |
| **12** | Cell replacement | Tissue replacement rather than rescue: iPSC grafts + scaffold-guided circuit reconstruction (bemdaneprocel precedent) |
| **10** | Morphogenesis | Blastema induction, scaffold-guided growth, de novo field induction — embryo/rodent literature into adult human |
| **9** | Delivery platform | Directed-evolution capsids, focused-ultrasound BBB opening, convection infusion, PEG-shielded redosing |
| **5** | Cargo/scale | Targeted chromosome elimination, in vivo XIST, integrase multi-megabase cassettes |
| **5** | Translation | Demonstrated in vitro; package into a vehicle, large-animal efficacy, IND |

`python ChiefJuiceV1.17.py --roadmap` prints this with the conditions each
workstream unlocks — and lists the 108 FUNDAMENTAL entries under UNKNOWN, the
honest wall of blockers with no named route. The delivery-platform workstream
is the highest leverage per unit of work; the clinical-trial bucket is the
largest and is 84 separate programs.

## Common & Acute Illness (57 conditions) — and an honest warning about the percentage

The survey was 247 conditions of almost entirely rare, severe, chronic disease.
Checking it against a list of 50 everyday illnesses found **40 were simply
absent** — no influenza, no UTI, no strep throat, no appendicitis, no acne, no
peptic ulcer. As a picture of "what people get sick with," it was badly skewed.

57 common conditions were added. Most genuinely resolve or are cured by existing
standard of care, so **33 of 57 earn HEALED honestly** — H. pylori eradication
really does cure peptic ulcer disease, penicillin really does cure strep throat,
appendectomy really is definitive. The other 24 are the everyday *chronic*
burden medicine manages rather than cures — hypertension, GERD, osteoarthritis,
migraine, atopic dermatitis, depression, insomnia, obesity, and the rest of the
metabolic/mental-health cluster — where "controlled" is not "cured".

### ⚠️ This raised the headline number without curing anything hard

| Population | Healed | Rate |
|---|---|---|
| **Common & acute illness** | 33/57 | **58%** — everyday sickness; the chronic share manages, not cures |
| **Severe & chronic** (the original survey) | 20/247 | **8%** — where the hard problems are |
| Combined headline | 53/304 | 17% |

Adding the easier population more than doubled the headline — 8% severe/chronic
became 17% combined — **without one severe or chronic condition improving.**
Prion disease, Down syndrome and whole-limb amputation are exactly where they
were.

This is a real way to make a coverage number look better while accomplishing
nothing, so the split is computed in `get_healing_progress()["split"]` and
printed by `--list-conditions` rather than left to whoever writes the README.
Quote the split, not the headline.

## Closing the Remaining Gaps (mechanisms #31–34)

Four modules were added to attack the largest clusters of not-yet-healed
conditions. Each has real state in `BodyState` and real monthly dynamics —
under treatment the pathology reverses, and untreated it progresses:

| Module | Attacks | Real precedent it extends |
|---|---|---|
| **FibroClear** (#31) | Established scar, the "irreversible fibrosis" cluster | Pirfenidone + nintedanib (FDA-approved); FAP-CAR-T reversed established cardiac fibrosis in mice (Nature 2019) |
| **RepeatEdit** (#32) | CAG/CGG/CTG expansions GeneFix couldn't touch | Cas9-nickase CAG contraction in patient cells (Cinesi 2016); tofersen (FDA 2023); AMT-130 Phase 1/2 |
| **ReservoirPurge** (#33) | Latent provirus, cccDNA, ganglionic latency | Berlin/London/Düsseldorf patients are confirmed HIV cures; EBT-101 dosed in Phase 1 |
| **TissueForge** (#34) | Absent internal structures (bowel, lymphatics) | Tissue-engineered intestine in rodents; enteric neural crest restores motility; teduglutide approved |

Sample dynamics — a patient at 65% fibrosis / 40% architecture:

| | month 1 | month 12 | month 60 | untreated at 60 |
|---|---|---|---|---|
| fibrosis burden | 53.6% | 6.5% | 0.0% | 74.0% |
| architecture | 44.2% | 75.1% | 85.0% (capped) | 34.0% |

Every module keeps an honest residual: repeat tracts contract to a 35% floor
(partial, not normalised), reservoirs to ~3% (not sterilising), and
TissueForge's functional integration deliberately lags anatomical regrowth —
a regrown bowel segment without peristalsis is present but not working.

### What this actually moved

**The derived tally is now HEALED 53, MANAGED 8, PARTIAL 228, GAP 15.** The
same pass that added the modules also made the honesty test *stricter*, which
correctly demoted entries that had been passing on hedged language — most of
the survey sits at PARTIAL because "addressed in the model" is not "reversed
in a patient".

Two loopholes were closed in the resolver:

1. **Soft hedges are now caught.** Adding mechanisms created an obvious
   temptation: move a tier by describing the same weak evidence in words the
   resolver didn't check for. Phrases like "extrapolated", "assumes", "at
   scale" and "unsolved" now demote to PARTIAL.
2. **Precedent must be declared, not inferred.** Scanning notes for
   "FDA-approved" was tried and is wrong — a note can truthfully cite an
   approval for a *weaker* endpoint than it claims. Severe bronchiectasis was
   the clean example: pirfenidone really is approved, but it slows fibrosis,
   it does not rebuild airway architecture. Precedent relief now requires an
   explicit `"precedent": "clinical"` flag asserting that an approved therapy
   achieves *that entry's own* endpoint. 37 conditions qualify; a bulk edit
   adding more fails an import-time assertion.

### Why 100% is not reachable

The push toward 100% produced two more modules (**DeliverMax** #35,
**ChromoBalance** #36) — and then hit a wall that is not made of code. The
251 not-yet-HEALED entries break down by the route that would resolve them
(the same workstreams `--roadmap` prints):

| # | Route to resolution | Can more code fix it? |
|---|---|---|
| **108** | **No identified experimental route** (FUNDAMENTAL / UNKNOWN) | No |
| **84** | Mechanism exists; **evidence is immature** — needs a Phase 1 | **No.** Needs trials, not code |
| **18** | **Stratification** — syndromic labels covering distinct pathologies | No — needs subtyping science |
| **12** | **Cell replacement** — iPSC grafts + scaffold reconstruction | No — needs translational work |
| **10** | **Morphogenesis** — blastema / field induction | No — needs developmental biology |
| **9** | **Delivery platform** — capsids, BBB opening, infusion | No — needs delivery engineering |
| **5** | **Translation** — in-vitro shown, vehicle missing | No — needs large-animal efficacy |
| **5** | **Cargo/scale** — chromosome-scale editing | No — needs editing-scale advances |

The 84 in the clinical-trial row are the honest core of it. Huntington's has a real
contraction mechanism (Cas9-nickase, demonstrated in patient cells) and a real
delivery route — but nobody has contracted a repeat tract in a living human
brain. No module written here changes that. Writing a note that omits it would
move the number and would be a lie.

**DeliverMax makes this concrete.** It deliberately encodes unequal coverage
ceilings — liver 90%, ex-vivo HSC 85%, adult CNS **35%**, sensory ganglia
**20%** — because liver and HSC delivery have FDA-approved therapies
(Hemgenix, Casgevy) and adult brain-wide delivery has none. Recurrent herpes
simplex stays PARTIAL as a direct result: its target is the sensory ganglion,
and the module refuses to pretend otherwise. A delivery module that reported
90% everywhere would have "healed" a dozen more conditions on the strength of
nothing.

### The irreducible 15 (GAP)

Prion disease, fatal familial insomnia, Down syndrome, Prader-Willi, Williams,
Noonan, the RASopathy cluster, corticobasal degeneration, locked-in syndrome,
alien hand syndrome, severe autism, severe spina bifida, progressive
pneumoconioses, DIPNECH, irreversible blindness/deafness — the final GAP
count reported by the derived resolver is 15
(`get_healing_progress()["tier_counts"]["GAP"]`).

ChromoBalance genuinely improved the aneuploidy story — XIST silencing of
trisomy 21 to near-diploid expression is real (Jiang 2013) — but it is in-vitro
only, and correcting gene dosage in an adult does not undo neurodevelopmental
architecture laid down in utero. Down syndrome stays GAP for that second
reason, which no delivery improvement touches.

The psychiatric cluster (schizophrenia, bipolar I, borderline PD, anorexia,
schizoaffective, substance use, Tourette) sits at PARTIAL deliberately.
CircuitReset is an adjunct to psychotherapy with real but narrow evidence.
Claiming root-cause reversal of polygenic circuit-level disorders would be the
least defensible move available in this file.

### What "100%" would actually require

Not more code. It would require: a repeat tract contracted in a human brain, a
blastema induced in a mammal, XIST delivered in vivo, an absent bowel segment
regrown with working peristalsis, and a fibrotic lung rebuilt to normal
architecture. Those are experiments. **A model that reported 100% would be
reporting that those experiments succeeded, which they have not.**

The 251 not-yet-HEALED entries are the honest to-do list, and most of them are
waiting on laboratories rather than on this repository.

## What this model cannot show

An external scientific review identified real defects in this project; each
is now fixed and pinned by a regression test (`test_critique_regressions`).
The remaining limits are structural — no code change removes them:

- **The 17% figure is a rubric, not efficacy.** `HEALED` means the
  note text asserts root-cause reversal *if the modelled mechanisms work as
  assumed*. It counts conditions ordinary medicine already cures (33/57
  common/acute) alongside the hard ones (20/247 severe/chronic). It is a
  hypothesis inventory, not evidence.
- **The governor is an algorithm, not a result.** The setpoint governor
  interpolates biomarker changes so the modeled biological-age average lands
  on the requested target. "Biological age 18" demonstrates the governor's
  arithmetic on an unvalidated internal average — it is not a measured
  epigenetic clock, and it is not clinical rejuvenation. Run
  `--no-governor` to see the raw mechanisms without it: biological age
  plunges to the floor within ~5 months, which exposes exactly how much of
  the plausible-looking trajectory is the governor rather than the biology.
- **The control is calibrated, not validated.** Untreated mortality is a
  sex-stratified actuarial channel (median ~82 male/unspecified, ~85 female,
  matching SSA 2023) plus a stochastic competing-risk channel: biomarkers
  past their danger levels accrue hazard rather than kill deterministically,
  so untreated deaths land ~80% actuarial + ~20% cancer — the real
  cause-of-death mix. Calibration to population data is not validation of
  the treated arm.
- **The premise can fail — and the model now says so.** At
  `--conversion-efficiency-pct 0` exactly zero stem cells are generated and
  the patient degrades; at 1% (the published ex-vivo ceiling) the effect is
  ~76× weaker than the modeled 75.6% scenario. The other mechanisms still
  act — modeled independence of failures is itself an assumption.
- **Safety is a guess with error bars.** Cumulative incidence is computed
  correctly now (it cannot decay during pauses; the DSMB halt is
  permanent), but the hazard rates are grade-D and the 95% band spans ~17×.
  Hazard classes are correlated within a patient via shared
  delivery-lot and immune-axis factors — a bad lot fails teratoma,
  off-target, ectopic and immune classes together rather than independently.
- **A cancer patient can enrol — and the outcome is not guaranteed.**
  Diagnosed malignancies start above the detection threshold; treatment
  cures them in the model, untreated they progress to terminal cancer.
- **Ethics is not optional.** `GOVERNANCE.md` supersedes the former `RULES`
  file: informed consent, independent IRB/DSMB oversight, equal treatment,
  withdrawal rights, and no authority over any person's care or life.
- **This is not a treatment protocol.** Simulated prescriptions, doses, and
  manufacturing steps are hypothetical scenario data for a model — never
  medical guidance. Nothing here has been experimentally validated.

## Interactive Visualization

22 view modes, cycled with TAB. Hover for detail tooltips on all interactive
elements.

| # | Mode | Shows |
|---|---|---|
| 1 | OVERVIEW | Vial, syringe, LNP zoom, live metrics |
| 2 | RECIPE | Full formulation table, manufacturing, dosing timeline |
| 3 | DELIVERY | Injection pipeline, biodistribution |
| 4 | LNP | Lipid nanoparticle cross-section + cargo |
| 5 | MOLECULAR | Chemical structure diagrams |
| 6 | CELLULAR | Endosomal escape, nuclear reprogramming |
| 7 | BODY | Organ targeting map |
| 8 | MECHANISMS | All 37 animated mechanism diagrams |
| 9 | SYNERGY | Interconnected pathway network + disease-category ring |
| 10 | COMPARISON | Treated vs untreated aging |
| 11 | BIOMARKERS | Time-series charts, radar, metric panel |
| 12 | TIMELINE | 50-year Gantt with milestones |
| 13 | SAFETY | Multi-layer shield + QC — what the formulation **claims** |
| 14 | MANUFACTURING | 7-step GMP flowchart |
| 15 | PHARMACOLOGY | PK/PD, dose-response, biodistribution |
| 16 | DOSING | Schedule, component breakdown, personalization |
| 17 | CLINICAL | Efficacy endpoints, adverse events, organ scores |
| 18 | SCIENCE | Mechanism validation, chemistry, citations |
| **19** | **RISK** | **Simulated residual risk per hazard class, uncertainty spread, recommended protocol — what the model *computed*** |
| 20 | CONDITIONS | Scrollable survey with derived tiers |
| 21 | SIM | Live playback with bio-age trajectory |
| 22 | ABOUT | Full formulation database (scrollable) |

**SAFETY and RISK are deliberately separate.** SAFETY renders the static
`CHIEF_JUICE` safety dicts — the claims. RISK renders `risk_breakdown`,
percentile spreads, and `RECOMMENDED_PROTOCOL` — the simulated result. The gap
between the two panels is the most informative thing in the app.

CLINICAL's adverse-event table is also simulation-driven. It previously held
hardcoded literals asserting `Teratoma 0.0%` and `Severe adverse event 0.0%`
while `safety_model()` computed non-zero residuals for exactly those hazards —
the UI contradicting the engine. `test_no_fabricated_zeros` now fails if such
a literal returns.

### Controls

| Key | Action |
|---|---|
| TAB | Cycle view modes |
| SPACE | Play/pause (SIM mode) |
| `,` / `.` | Sim speed |
| `[` / `]` | Animation speed |
| UP/DOWN, PGUP/PGDN, HOME/END | Scroll (ABOUT / CONDITIONS / RISK) |
| Mouse wheel | Scroll |
| H | Help overlay |
| ESC / Q | Quit |

## Architecture

| Section | Lines | Contents |
|---|---|---|
| 0 | 180–486 | `COMPOUND_REFERENCE` — 55 PubChem-verified molecules + DOI anchors |
| 1 | 487–3396 | Formulation constants (`CHIEF_JUICE`) — 89 top-level modules, 2,100+ nested keys |
| 1C | 3397–4481 | Evidence audit (`EVIDENCE_AUDIT`) — 275 graded parameters across 72 modules |
| 1B | 4482–5573 | Disease coverage survey (`DISEASE_COVERAGE`) — tiers **derived**, never asserted |
| — | 5574–6830 | Personalized treatments (29 modules) + derivation resolver + prescription logic |
| 2 | 6831–7872 | Biological constants (`BIO`) — 506 keys (478 scalars + 28 tables) |
| 3 | 7873–8510 | Data structures (`BodyState` 168 fields, `SimulationResult` 75 fields) |
| 4 | 8511–10346 | Biological models (52 top-level functions: 37 numbered mechanisms + failure/variability/regeneration subsystems) |
| 5 | 10347–11671 | Simulation engine (monthly step, actuarial + competing-risk mortality, setpoint governor, safety interlock) |
| 6 | 11672–11899 | Comparative analysis |
| 7 | 11900–13581 | Reporting (formulation, feasibility, roadmap, uncertainty, protocol, audit, prescription) |
| 8 | 13582–20515 | Pygame visualization (22 modes, ~6,930 lines) |
| 9 | 20516–20820 | CLI (argparse) |

`OVERVIEW.md` carries the exhaustive reference: all 168 `BodyState` fields, all
506 `BIO` constants, all 52 model signatures, and all 75 `SimulationResult`
fields in tabulated appendices.

See `OVERVIEW.md` for the full technical architecture document.

## Library Usage

`FatStemCells.py` loads `ChiefJuiceV1.17.py` via `importlib` (the dotted
filename prevents a normal import) and re-exports the public API:

```python
from FatStemCells import simulate, get_healing_progress, CHIEF_JUICE, BIO

r = simulate(start_age=70, duration_years=40, target_age=30, sex="female",
             dose_cycle=(2, 1), patient_seed=42)
print(r.biological_age[-1], r.cumulative_severe_risk_pct)

print(get_healing_progress()["split"])   # never quote the headline alone
```

Re-exported: `CHIEF_JUICE`, `BIO`, `BodyState`, `SimulationResult`, `simulate`,
`run_comparative_simulation`, `initialize_body`, all report/export functions,
all 37+ biological model functions, `DISEASE_COVERAGE` (+ tier/category
constants), `EVIDENCE_AUDIT`, `get_evidence_summary`, `get_healing_progress`,
`HEALING_TARGET`, `run_visualization`. See `OVERVIEW.md` §Module Interface for
the complete list.

## The 304-condition survey at a glance

`DISEASE_COVERAGE` organizes the survey into 10 categories. Tiers are
**derived** from each condition's own note text at import — never asserted —
so the counts below are outputs, not inputs:

| Category | Conditions | What it covers |
|---|---|---|
| `your_conditions` | 6 | The project owner's personally listed conditions (Problems.md seed) |
| `neuro_degenerative` | 47 | Alzheimer's, Parkinson's, ALS, MS, prion disease, peripheral neuropathies, etc. |
| `genetic_congenital` | 48 | Chromosomal syndromes, inborn errors, mitochondrial disease, skeletal dysplasias |
| `autoimmune_inflammatory` | 44 | Lupus, RA, IBD, MS, vasculitis, autoinflammatory syndromes |
| `chronic_organ` | 30 | CKD/ESRD, COPD, cirrhosis, IPF, diabetes complications, endocrine failure |
| `cancer_hematologic` | 11 | Advanced solid tumors, MPNs, marrow failure, refractory leukemias |
| `infectious_sequelae` | 13 | HIV, hepatitis B, Q fever, polio, filariasis, post-infectious damage |
| `mental_neurodevelopmental` | 18 | Severe psychiatric illness, neurodevelopmental disorders, behavioral |
| `other_chronic` | 30 | Chronic pain, sensory loss, skin/bone disease, functional disorders |
| `common_acute` | 57 | The everyday-illness tier — injuries, infections, common chronic disease |

**Tier distribution (derived):** HEALED 53 · MANAGED 8 · PARTIAL 228 ·
GAP 15. The healed floor is concentrated exactly where real medicine already
works: **33/57 (58%) of common/acute vs 20/247 (8%) of severe/chronic** —
and within severe/chronic only **4/247 (1.6%)** rest on clinical precedent,
the rest on modeled extrapolation. `--list-conditions` prints the full
tier-colored survey; `--prescribe --conditions "..."` maps names to
mechanisms (unrecognized names now emit a visible warning with closest
matches — a silent miss was a round-4 defect).

## Reading a simulation report (`--sim`)

The yearly `[CJ]` lines are the live telemetry; the final block is the
summary. Annotated excerpt (10-year run, age 60, default protocol):

```
[CJ] Year 60.1 | BioAge 59.7 | EpiAge 59.7 | Telo 6707bp | Sen 16.4%
    | Mito 72.6% | Stem 48.0% | Organ 73.3% | Fat 24.8% | Cog 83%
    | Muscle 22N | Bone 130MPa | O2 0.8B | Cancer 4.2% | Stack 0.68x
    | ProtAgg 26.3% | ROS 152% | DHEA 13% | Sig 83%
```

| Field | Meaning |
|---|---|
| `BioAge` | Composite biological age, corrected literal scale (25 = young-adult peak). Falls fast early — the governor rate-limits reversal to 0.5 yr/month × responder class. |
| `EpiAge` | Methylation-clock age — lags BioAge because epigenetic reversal is dosed slower. |
| `Telo` | Mean telomere length bp; untreated loses ~37 bp/yr, telomerase adds ~20 bp/mo net when active. |
| `Sen` | Senescent-cell burden %; lethal band at 30%. Quarterly senolytic pulses clear it. |
| `Mito`/`Stem`/`Organ`/`Immune` | Mitochondrial function, stem-cell pool, mean organ score, composite immunity — the supply chain everything else depends on. |
| `Fat` | Body fat % — the conversion feedstock; declines as fat becomes stem cells (mass-balanced ledger). |
| `Stack` | Monthly stacking multiplier — synergy across mechanisms × this patient's PGx levers. Exactly 1.0 undosed; ceiling ≈31. |
| `ProtAgg`/`ROS`/`Sig` | Protein-aggregate burden, ROS level, intercellular signaling — hallmark fields from mechanisms #12–14. |
| `DHEA` | Hormone axis recovery % — sex-adjusted, floored at physiologic minimums. |

The summary block then reports: doses/fat/stem-cell ledgers, the **safety
profile** (cumulative severe-event risk with per-class breakdown — never
zero, by design), the **regenerative supply chain** (cell reserve, nutrient
adequacy via Liebig minimum, net supply factor), final biomarker values with
their lethal thresholds, and the advanced-hallmark block. Two lines deserve
attention every time: `MODELED INDEFINITE LIFESPAN` is printed only when the
governor holds biological age flat — and it is always followed by the
disclaimer that this holds *only if the grade-D assumptions in
`--audit` are true*.

## Glossary

| Term | Meaning in this model |
|---|---|
| **Biological age** | Composite of ~15 decline-referenced biomarkers, anchored so the age-25 peak reads 25. Cannot go below the young-adult saturation floor (~22) — same limit as real biomarkers. |
| **Epigenetic age** | DNA-methylation clock estimate; moves slower than biological age (dosed reversal). |
| **Setpoint governor** | Monthly controller that interpolates all governed fields to enforce `target_age` and the 0.5 yr/month reversal cap — without it the raw models hit the floor in ~5 months. `--no-governor` exposes that. |
| **Stacking multiplier** | Product of health-weighted synergy factors × 1.2 global × 6-month ramp; × PGx response/clearance levers in dosed months only. Theoretical ceiling ≈31. |
| **Dose cycle** | `(on, off)` month pattern; `(2,1)` = two dosed months, one off — the optimizer's pick (cyclic induction avoided teratomas in mice). `(0,N)` = never dose; `(N,0)`/unconfigured = continuous. |
| **Conversion efficiency** | Fraction of mobilized adipocytes converted to stem cells in vivo — the binding grade-D premise (75.6% modeled vs ≤1% published ex-vivo). Sampled 0.013–1.4× in Monte Carlo. |
| **Essential fat floor** | 5% body fat — conversion halts there; below it the patient is metabolically non-viable. |
| **Responder class** | Per-patient draw: non-responder 14% (×0.35 efficacy), typical, hyper-responder 8% (×1.45 efficacy, ×1.9 risk). |
| **Safety interlock** | Permanent DSMB-style halt when cumulative severe-event risk crosses 5%; dosing stops for good. |
| **Cumulative severe risk** | Sum of modeled hazard-class incidences — monotone non-decreasing by construction; never reported as zero. |
| **HEALED / MANAGED / PARTIAL / GAP** | Survey tiers *derived* from per-condition notes, never asserted. HEALED requires clinical precedent or equivalent evidence trail. |
| **Evidence grade A–D** | A = replicated human data, B = preliminary human, C = animal/in-vitro, D = speculative. 275 audited parameters; A+B = 44.7%. |
| **Rebound** | Post-discontinuation overshoot: suppressed markers return to `max(1.6× withdrawn level, untreated-equivalent)` snapshots capped below lethal bands; structural regrowth never decays. |
| **LimbRegen** | Mechanism #30 — supply-limited appendage regrowth gated by BOTH stem-cell reserve and biomass (1.5 mm/day nerve-limited, 70% pattern fidelity). |

## FAQ

**Is any of this real medicine?** No. It is a computational scenario at
pre-clinical design stage — nothing has been manufactured, dosed, or reviewed
by any regulator. `--feasibility` grades every claim; `--audit` grades every
parameter.

**Why does biological age stop at ~22 instead of 18?** Decline-referenced
markers saturate at the young-adult peak — senescent burden, aggregates and
ROS cannot go negative. Real epigenetic clocks have the same property: they
cannot distinguish a fit 18-year-old from a fit 25-year-old. The honest
deliverable is young-adult peak physiology, held.

**Why does the control die at ~82 but the treated survives to 110?** The
control runs on calibrated actuarial mortality (SSA-anchored). The treated
arm's survival advantage is a *model output* conditional on the grade-D
premises — it is the thing the roadmap exists to test, not a prediction.

**What would falsify the whole project?** The Stage-0 kill gate in
`--roadmap`: if in-vivo fat→stem-cell conversion measures below the band the
model needs, the premise is retired — by design, not by assertion.

**Can I trust the 89% survival figure?** Trust it as what it is: the model's
own prior under full parameter + patient uncertainty, dominated by the
conversion-efficiency prior (sampled 0.013–1.4×). If conversion lands in the
upper half of that band — where mechanism-level precedent says it should —
the figure converges toward the background-mortality ceiling.

**Why do doses/PK matter if it's all simulated?** Because the model's safety
numbers are only meaningful if the exposure they price is coherent — that's
why the chemistry layer was validated against live PubChem data and the PK
half-lives are real published values.

**How do I reproduce a result?** Fixed `patient_seed` → identical trajectory.
`python test_chiefjuice.py` re-verifies everything; the fuzz harnesses
(`_fuzzbio*.py`) re-run the invariant batteries. See TESTING.md.

## Version history

| Version | State |
|---|---|
| V1.17 (current) | 20,820 lines; 89 formulation modules; 37 numbered mechanisms; 304-condition survey; 275-entry evidence audit; 6-round fuzz campaign (~373k checks); 110-check suite |
| Earlier iterations | `ReferenceCode/` retains prior versions for comparison; the retracted "243/243 HEALED (100%)" headline came from bulk-overwriting tier fields and is documented as retracted |

The project's review history is embedded in the code's comments and the
audit trail: reviews #10–16 plus six fuzz-verification rounds. Every defect
found is either fixed or disclosed as a modeling choice in `EVIDENCE_AUDIT`
— nothing is silently patched.

## License

Computational biology model for research and educational purposes. The
formulation is hypothetical. **Nothing here is medical advice, nothing has been
experimentally validated, and the model does not endorse this for healthy
people.**
