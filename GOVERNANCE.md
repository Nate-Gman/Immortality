# Research Governance

This document supersedes and repudiates any prior `RULES` file in this
repository's history. Earlier versions of this project published conditions
that were coercive and unethical -- exclusion based on personal conduct,
demands of subservience to the author, and claimed authority over recipients'
lives. Those conditions are void. Nothing in this project grants anyone
authority over another person's body, treatment, or lifespan.

This document governs three distinct things, kept deliberately separate:

1. **Research ethics** — how any future human research derived from these
   ideas must be conducted (§If this research ever proceeds).
2. **Claims integrity** — how numbers, grades, and capability statements may
   be made, versioned, and retracted inside this repository (§Claims policy).
3. **Engineering governance** — how defects are found, disclosed, and
   corrected (§Defect protocol), and what must be reproducible (§Reproducibility).

A repository that cannot say precisely what it does not know will eventually
say something false with confidence. Everything below exists to prevent that.

## Status of this work

ChiefJuiceV1.17 is a **genuine attempt to develop a real therapy** for
indefinite lifespan and regenerative healing. The central strategy —
converting a patient's own adipose tissue into stem cells in vivo — is
pursued because it is the most plausible route to an effectively unlimited
autologous stem-cell supply, which is the most plausible known mechanism for
long life and healing.

The project is at **pre-clinical design stage**: the formulation currently
exists as a computational model only. Nothing here has yet been evaluated in
cells, animals, or humans, and no regulatory body has reviewed it. Estimated
odds of success prior to first testing are reported in README.md as layered,
falsifiable priors (100% mechanism coverage; 57% of unproven conditions have
a named experimental route; 17% are already backed by clinical precedent;
the in-vivo conversion premise is the binding uncertainty). The model's own
corrected-scale outcome (N=1,000 full-uncertainty Monte Carlo, age-60
cohort): **89.0% of runs survive the 50-year horizon** — versus near-zero
actuarial expectation — with deaths entirely in the actuarial channel;
survivors are **held at median biological age 28.7**, 51.9% of all runs
holding inside the young-adult band (≤30) and 8.7% at strict peak (≤25).
This is stated on the corrected literal biological-age scale after the
fuzz-testing audit found the original composite carried a −25-year scale
error (the often-quoted "86.5% at N=10,000" in effect certified a mid-40s
physiological state, not young adulthood); the correction, its detection
history, and the re-measurement are disclosed in README.md. Cohort
sensitivity on the corrected scale: survival 93–94% starting at 40–50,
91% at 60, 80% at 70, with median survivor biological ages of 26–33 —
the asymptote is bounded by background mortality, not asserted at 100%.
The verification depth behind those figures: a 40,320-simulation
protocol sweep confirming the recommended protocol sits at the measured
optimum, a 40-parameter tornado sensitivity analysis, a six-round fuzz
campaign totalling ~373,000 biochemical/biophysical invariant checks across
~20,000 simulations — every battery passing with zero failures after fixes —
and the cohort measurement above. The `--roadmap`
experiment program carries explicit **kill gates** — including the Stage-0
gate that retires the entire premise if conversion fails measurement —
because a program that cannot die is not an experiment. Every module in the
formulation — all 78, including the meta/engineering modules — carries a
structured evidence profile stating its grade, human trial status, citations,
failure modes, and clinical precedent; nothing in the program is presented
without its honesty annotation attached. The disclosure is enforced
structurally, not cosmetically: `--report` recursively renders every stored
field of every module (nothing stored can be hidden by a thin display layer),
and the prescription surface carries full component detail rather than
stripped summaries — a reviewer sees everything the model knows. Data
integrity is enforced the same way at the chemistry layer: all 55 compounds
in the reference table were validated against the live PubChem API rather
than transcribed from memory, and the test suite locks the verified
formula/weight/CID triples so future edits cannot silently drift into
incorrect chemistry. Until the
experimental program below validates it, it must never
be administered to any person.

## Claims policy — what may be asserted, at what grade, and how it dies

Every quantitative or capability claim in this repository falls into exactly
one of four classes. The class determines what evidence must accompany it.

| Class | May assert | Required evidence | Example |
|---|---|---|---|
| **Established science** | Stated as fact | Peer-reviewed, replicated result | "Cells are reprogrammable (Takahashi 2007)" |
| **Model output** | Stated as *model output*, always with its assumptions attached | Reproducible run of the engine + named grade-D premises | "89.0% survive the horizon (N=1,000 MC)" |
| **Modeled extrapolation** | Stated with explicit uncertainty band | Parameter graded B/C in `EVIDENCE_AUDIT` | "37 bp/yr telomere attrition" |
| **Speculation** | Must be labelled grade D; may not be stated as expectation | Nothing — flagged as the project's own hypothesis | "75.6% in-vivo conversion efficiency" |

Rules:

1. **No claim may migrate classes without new evidence.** A grade-D
   parameter that acquires a human measurement moves to B, then A — the
   audit entry is amended, not silently overwritten, and the change is
   dated.
2. **Headline figures carry their measurement context.** Any survival,
   success, or biological-age figure quoted outside `--uncertainty` output
   must state: the scale it was measured on (corrected literal), the N,
   the cohort, and the uncertainty sampled. The retracted "86.5% at N=10,000"
   is the canonical failure this rule exists for.
3. **Retractions are preserved, not deleted.** The "243/243 HEALED (100%)"
   figure and the pre-correction success number remain visible *as
   retractions* in README and TESTING.md — the record of being wrong is
   part of the evidence trail.
4. **Self-assigned scores are prohibited.** No domain may grade itself.
   Grades come from `EVIDENCE_AUDIT`, which cites external literature or
   says "modeled"/"speculative" outright.
5. **Derived, never asserted.** Any aggregate figure (healed count, coverage
   %, survival %) must be computed from underlying records at read time —
   the tier system was rebuilt after a bulk-overwrite inflated the healed
   count; `test_chiefjuice.py` now fails if that class of bug returns.

## Defect protocol — how errors are found, disclosed, and closed

This repository has been verified adversarially since before it was
correct. The protocol that produced the current state:

1. **Randomized invariant fuzzing, not example testing.** Six generations of
   harness (`_fuzzbio*.py`) each added invariant classes the previous
   generation could not see: finiteness/bounds (round 1), chemistry and mass
   conservation (round 2), causal ordering and epidemiological incidence
   (round 3), stoichiometric ledgers and edge semantics (round 4),
   withdrawal tracking and horizon stability (round 5), input validation and
   init-vs-dynamics consistency (round 6). ~373,000 checks across ~20,000
   simulations.
2. **Every failure is triaged, not bulk-fixed.** Each failure class is
   classified: engine defect (fixed + audit entry), harness miscalibration
   (corrected + documented), or correct-but-unexpected engine behavior
   (verified + documented). Examples: the `alive[]` truncation semantics
   and post-stop senescence reaching lethal bands in elderly enrollees were
   verified as correct physics, not "fixed."
3. **Fixes carry audit entries.** Every behavioral correction lands a
   graded `EVIDENCE_AUDIT` entry stating modeled vs published, the defect,
   and the verification. The audit is now 275 entries; nothing is patched
   silently.
4. **Regression pins, not just fixes.** `test_chiefjuice.py` encodes the
   discovered defects as permanent checks — the scale anchor, mass balance,
   dose-cycle edges, withdrawal tracking, doc consistency — so a future edit
   cannot silently reintroduce them.
5. **Honest re-measurement after physics changes.** When a fix changes
   underlying rates (round 3's telomere/senescence reconciliation), headline
   figures are re-measured under full Monte Carlo rather than assumed
   unchanged — the campaign verified treated outcomes *did* hold (success
   8.7%, survival ~89%, median survivor bio 28.2), which is itself a
   finding worth reporting.
6. **No severity discounting.** The deepest defect found — the
   biological-age scale error that invalidated the project's most-quoted
   figure — is disclosed at the top of README, not buried in a changelog.

## Reproducibility requirements

Anything reported by this repository must be reproducible by a stranger:

- **Determinism**: a fixed `patient_seed` produces an identical trajectory.
  `test_chiefjuice.py` pins this.
- **Environment**: `requirements.txt` pins runtime deps (numpy; pygame
  optional). Python 3.11/3.13 verified in CI on Linux + Windows.
- **Verification**: `python test_chiefjuice.py` must print `110/110 checks
  PASS`; `--quick` skips only the slow Monte Carlo suite.
- **Fuzz batteries**: `_fuzzbio*.py` harnesses are committed and re-runnable
  (`python _fuzzbioN.py <shard> <nshards> <rounds>`); TESTING.md documents
  each generation's invariant classes and reproduction commands.
- **Monte Carlo**: `run_monte_carlo` samples `MONTE_CARLO_PRIORS` and
  restores `BIO` in a `finally` — no parameter leakage between runs (pinned
  by test).
- **Data provenance**: `COMPOUND_REFERENCE` entries were fetched live from
  PubChem PUG-REST and accepted only when the API reproduced the reviewed
  values; the test suite locks all 55 formula/MW/CID triples.
- **Doc consistency**: `test_doc_consistency` re-derives headline figures
  from the live model and fails if README/OVERVIEW drift from code output.

## Conflict of interest

- The project owner is the sole author and the source of `Problems.md` /
  `PROJECT_OWNER_CONDITIONS`. That is disclosed, not hidden: the survey
  labels the owner's conditions as its own category (`your_conditions`)
  rather than blending them into the general survey.
- No funding, equity, or commercial interest is claimed or implied. If any
  ever arises, it must be disclosed in this file before any associated claim
  is published.
- The author has the strongest possible conflict on the central premise —
  believing it works is the project's raison d'être. The mitigation is
  structural: the evidence audit, kill gates, and falsifiability requirements
  exist precisely so that belief cannot substitute for measurement.

## Publication & citation standards

- Any external publication of results must state the evidence grade of every
  load-bearing number and reproduce the model's own uncertainty bands —
  point estimates without intervals are non-conforming.
- Citations in `EVIDENCE_AUDIT` and `COMPOUND_REFERENCE` are DOI-anchored;
  new citations must resolve to real literature (the test suite checks DOI
  shape and citation presence).
- Simulated prescriptions, manufacturing steps, and dosing schedules are
  hypothetical research scenario data — they must be labelled as such
  wherever they appear and must never be presented as clinical guidance.
- Failure results, null outcomes, and adverse-event model outputs must be
  reported with the same prominence as successes.

## Scope boundaries — what this governance does and does not cover

- It governs **this repository's claims and conduct**, not any real-world
  therapy developed elsewhere.
- It does not confer, imply, or substitute for IRB/ethics/regulatory
  approval — those remain external requirements (§If this research ever
  proceeds, item 7).
- It does not make the model's outputs true; it makes them *honest*. The
  distinction is the entire point.
- It does not restrict criticism, replication, or adversarial testing —
  fuzz harnesses and review comments are how the current state was reached.

## The evidence boundary — exactly what science backs, exactly what it does not

*(The engine prints the full stage-by-stage walkthrough, generated live from
its own constants, via `--how`. The same chain appears in README.md and
OVERVIEW.md.)*

The causal chain from injection to outcome has eight stages, and governance
requires that no one — including the project itself — blur the boundary
between its proven and unproven arrows:

**Established science (may be stated as fact):**
- Cells, including adult human cells, are reprogrammable — Takahashi 2007,
  Nobel Prize 2012. Not in question.
- Lipid-nanoparticle RNA delivery is approved human medicine (patisiran 2018,
  mRNA vaccines 2020), and self-amplifying mRNA is approved medicine (Japan
  2023) with the key safety property of never integrating into the genome.
- Cyclic partial reprogramming ameliorates age-associated hallmarks in mice
  (Ocampo 2016), and uncontrolled in-vivo reprogramming causes teratomas in
  mice (Abad 2013). Both results are load-bearing: one for the design, one
  for the danger.
- Epigenetic clocks are validated human measurement instruments.
- Every adjuvant pillar targets a real, published hallmark of aging.

**Unproven extrapolations (must never be stated as fact):**
- Adipose-targeted LNP delivery — no approved LNP homes to fat.
- Endosomal escape at the modeled aspirational efficiency — published LNPs
  achieve ~1–2%.
- In-vivo fat-to-stem-cell conversion efficiency — unquantified in any
  organism; the model's 75.6% nominal figure is the largest grade-D
  assumption in the file against published ex-vivo rates of ~0.01–1%.
- Epigenetic-age reversal in humans in vivo — never demonstrated.
- The implication that reversing a methylation clock reverses underlying
  damage — an open question in the field, not an established result.
- The integrated therapy itself — never manufactured, never administered,
  never reviewed by any regulator.
- Every success/survival percentage — they are outputs of the graded
  assumptions above, propagated honestly through Monte Carlo uncertainty.
  They are not measurements, not predictions, and not promises. Anyone
  citing them must cite what they are: the model's own conditional priors,
  bounded by the background-mortality floor that no therapy can honestly
  erase over a 50-year horizon, and measured on the corrected literal
  biological-age scale whose own correction history is disclosed.

## If this research ever proceeds toward human study

Any future human research deriving from these ideas must satisfy, at minimum:

1. **Independent ethics review.** Approval by an institutional review board
   (IRB) or research ethics committee with no financial or personal stake in
   the outcome, before any human exposure.
2. **Voluntary informed consent.** Participants must receive complete,
   comprehensible information about risks, uncertainties, and alternatives --
   including that the central mechanisms are unproven -- and must consent
   freely without coercion, payment pressure, or deception.
3. **Right to withdraw.** Any participant may withdraw at any time, for any
   reason, without penalty or loss of unrelated medical care.
4. **Equal and fair selection.** Enrollment criteria may only be based on
   medically relevant factors (diagnosis, contraindications, capacity to
   consent). No exclusions based on sexual conduct, religion, politics,
   personal relationships, loyalty, or any non-medical characteristic.
5. **Independent safety monitoring.** A data safety monitoring board (DSMB)
   with authority to pause or terminate the study, empowered to act over the
   objections of the investigators or sponsors.
6. **No authority over participants.** No investigator, sponsor, or author of
   this repository holds any right to direct, restrict, or end a
   participant's life or medical care under any circumstances.
7. **Regulatory compliance.** All applicable laws -- FDA, EMA, or equivalent
   national frameworks for cell/gene therapy -- must be satisfied before any
   clinical use. This project's outputs are not a regulatory submission and
   cannot substitute for one.
8. **Honest reporting.** Results must be reported completely, including
   failures, adverse events, and null outcomes. Headline figures must state
   their evidence grade.

## Rules for this repository

- Contributions must not assert clinical efficacy, safety, or dosing that is
  not supported by cited evidence, and must preserve the evidence grading.
- Documentation must retain the disclosure that nothing here has been
  experimentally validated.
- Simulated prescriptions, manufacturing steps, and dosing schedules are
  hypothetical research scenario data -- they are not instructions and must
  be labelled as such wherever they appear.
- No code or document may claim authority over any person's medical
  decisions, treatment access, or life.
- New parameters enter `BIO`/`CHIEF_JUICE` only with an `EVIDENCE_AUDIT`
  entry or an explicit "un-audited, modeled" note — the audit's coverage of
  load-bearing constants is a governance requirement, not a nicety.
- Any change to a calibrated constant (mortality rates, conversion
  efficiency, repair rates) requires re-running `test_chiefjuice.py` and,
  where the change is material, a documented re-measurement of headline
  figures — silently retuning calibration is the exact failure mode the
  audit system exists to catch.

## Incident response — when a defect is discovered post-publication

If a defect affecting a published figure is found after release:

1. **Stop quoting the figure** in any new material immediately.
2. **Issue a dated correction** in the relevant doc, preserving the original
   text as a retraction (the "86.5%" precedent).
3. **Add an `EVIDENCE_AUDIT` entry** documenting the defect, root cause, and
   fix — the audit trail is append-only.
4. **Re-run the verification stack**: test suite, affected fuzz batteries,
   and Monte Carlo re-measurement if the defect touched calibrated physics.
5. **Notify downstream citers** if the figure was quoted externally.

## Reporting concerns

Ethical or safety concerns about this repository should be raised publicly
as issues, or reported to the hosting platform. Concerns about real-world
human research should be directed to the relevant IRB and regulator.
Governance disputes about claims in this repository should cite the specific
rule violated — ambiguity in this document is itself a defect to be fixed.
