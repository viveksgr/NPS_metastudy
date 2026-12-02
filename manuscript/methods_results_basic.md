# Behaviour, pain signatures and the coarse neural space — Methods and Results

Methods and results for the "basic" analyses — the ones behind Fig. 1, Fig. 2,
Fig. 3, Extended Data Fig. 1 and Extended Data Fig. 2. These are the analyses
originally written in `Basic_code.m` and now produced by `build_dataframes.m`
plus `fig_lmm_covariate_grid.m`.

Two parts, as before:

- **Part I — Detailed record.** Everything that was done and why, at full
  detail: every design choice, the alternatives set aside, the caveats, and the
  complete tables. The reference for answering reviewers and for reproducing
  the analysis.
- **Part II — Paper text.** Concise Methods and Results for the manuscript,
  built on `manuscript/Results_draft.md` and checked against Part I. Starts at
  the end of this file.

Numbers are from `outputs/` as of the current build. Where a figure panel was
rendered from an earlier run and its annotations no longer match the CSV, this
is flagged explicitly in §9.

---

# Part I — Detailed record

## Summary

- **Every intervention class produces real relief, and the classes are not
  equally strong.** Across 42 arms the omnibus one-way test on reported
  analgesia is significant (*F*(7,34) = 4.62, permutation *P* = 0.0019,
  ω² = 0.376). At the arm level six of eight classes individually beat zero;
  Control (2 rated arms) and Social (3 arms) do not.
- **The signatures separate the classes far more sharply than self-report
  does.** NPS gives ω² = 0.577 (permutation *P* = 0.0002) against ω² = 0.376
  for reported analgesia. SIIPS is the weakest of the three (ω² = 0.325,
  *P* = 0.0052). Interventions that feel similar look different in the brain.
- **NPS and SIIPS are not independent axes.** Across 43 arms their effect sizes
  correlate at *r* = 0.787 (*P* = 3.8 × 10⁻¹⁰), and the MANOVA on the joint
  plane finds exactly one discriminant dimension. The "NPS–SIIPS plane" is
  effectively one dimension plus noise.
- **The negative ROI axis carries the Fig. 3 result; the positive one does
  not.** CPos and CNeg are statistically independent across arms (*r* = 0.072,
  *P* = 0.65) and both predict relief *within* arms (CPos β = 0.225,
  *P* = 4.3 × 10⁻⁴; CNeg β = 0.489, *P* = 1.3 × 10⁻¹³). But only CNeg separates
  the intervention classes (*F*(7,35) = 4.67, permutation *P* = 0.0031,
  ω² = 0.379); CPos does not (*F* = 1.24, *P* = 0.30, ω² = 0.038). Its apparent
  class effects in Fig. 3c come from a collapsed random effect — see §5.
- **Only remifentanil, conditioning and mindfulness move NPS.** The same three,
  minus mindfulness, move SIIPS. No placebo class moves either signature, while
  all of them produce reported relief.
- **Planned contrasts, with the error term pooled across all eight classes:**
  Placebo vs Remifentanil separates on all three measures (NPS *P* = 0.0001);
  Mindfulness vs Placebo separates on NPS (*P* = 0.0025) but not on reported
  analgesia (*P* = 0.082); Mindfulness vs Remifentanil separates on nothing.
- **Preprocessing works as intended.** The share of subject-level global-mean
  variance attributable to study falls from 0.22 (raw) to 0.10 (L2-rescaled) to
  0.07 (WM/CSF-normalised).
- **Coverage is the main structural limit.** The median arm images 71.9% of the
  analysis grid; only 76.3% of brain voxels are imaged by every study.

---

## General methods

### Data and the unit of inference

1758 subject-level observations from **43 study arms across 37 studies**,
covering eight *a priori* intervention classes. One arm
(`Brascher_2016_control`, 22 subjects) has imaging but no behavioural ratings,
so behavioural analyses use **42 arms / 36 studies / 1736 subjects**.

| class | arms | studies | subjects | % of sample | rated arms |
|---|---|---|---|---|---|
| Cognitive | 7 | 7 | 267 | 15.2 | 7 |
| Conditioning | 4 | 4 | 130 | 7.4 | 4 |
| Control | 3 | 3 | 106 | 6.0 | **2** |
| Mindfulness | 4 | **3** | 160 | 9.1 | 4 |
| Placebo | 8 | 8 | 665 | 37.8 | 8 |
| Placebo+C | 11 | 11 | 274 | 15.6 | 11 |
| Remifentanil | 3 | 3 | 65 | 3.7 | 3 |
| Social | 3 | 3 | 91 | 5.2 | 3 |
| **total** | **43** | **37** | **1758** | | **42** |

Two entries in that table do real damage and should be quoted whenever the
corresponding class is discussed:

- **Control contributes only two arms to every behavioural analysis.** Its
  reported-analgesia estimate is a mean of two numbers.
- **Mindfulness has four arms but only three studies.** Two of them
  (`MPA2_heat_regulation`, `MPA2_pressure_regulation`) are the *same 52
  subjects* scanned under two modalities. Any model that treats arms as
  independent counts those subjects twice.

**Class varies only between arms.** No study ever randomised a subject to two
different classes, so an arm is the smallest unit that can carry a class label
and the effective sample size for any class comparison is 43, not 1758. Six
studies contribute two arms each, and all six are matched-*n* crossovers:

| study | arms |
|---|---|
| Atlas 2012 | Remifentanil (17) vs Placebo (17) |
| Bingel 2011 | Remifentanil (22) vs Placebo+C (22) |
| Habermann 2025 | Control (55) vs Cognitive (55) |
| Woo 2017 | Conditioning (29) vs Control (29) |
| MPA2 | Mindfulness (52) vs Mindfulness (52) |
| Necka | Cognitive (37) vs Placebo (37) |

These twelve arms are the only within-subject class contrasts in the corpus,
and note that the MPA2 pair is not one — it is mindfulness against itself.

### Measures

- **`analgesia`** — change in subjective rating, sign-forced so that larger =
  more relief, and **normalised per arm by its own within-arm SD**. Consequently
  the within-arm SD is exactly 1 by construction and the arm mean *is* a
  one-sample Cohen's *d*. This is why the "d" and "raw" rows of
  `outputs/sig_class_omnibus.csv` are identical for analgesia and differ for the
  signatures.
- **`NPS`, `SIIPS`** — the Neurologic Pain Signature and the
  Stimulus-Intensity-Independent Pain Signature, applied per subject. These are
  **not** standardised; within-arm SDs span 6.6–26.4 (NPS) and 504–2816 (SIIPS).
  Any arm-level summary must therefore divide by the arm's own SD before classes
  are compared, or the comparison is dominated by scanner and scaling
  differences.

Sign conventions: `analgesia` larger = more relief; NPS and SIIPS **more
negative** = more reduction of the pain pattern. The figures preserve each
convention rather than flipping signs, and sort each panel so the most analgesic
class is leftmost (analgesia descending, signatures ascending).

### Preprocessing

Each subject contributes one contrast image, low-pain minus high-pain at matched
stimulus intensity. Three nested pipelines are built so the QC panel can show
what each stage buys (`build_contrast_objects`):

1. **raw** — as supplied.
2. **L2-rescaled** — each subject's image divided by its RMS. Removes
   per-study scaling, which in the raw cell spans orders of magnitude.
3. **WM/CSF-normalised** (`data_cell2`) — the analysis pipeline. Regresses out
   white-matter and CSF compartment means on top of the L2 rescaling.

Only `data_cell2` is carried downstream; the other two exist solely for
Extended Data Fig. 1b.

**One irreversible consequence.** The WM/CSF step shifts out-of-field-of-view
voxels off exactly zero, which destroys the only marker of what each study
actually imaged. Coverage therefore has to be harvested at alignment time, in
`build_contrast_objects`, and cached (`outputs/coverage_fracsub.mat`). It cannot
be recovered from `data_cell2` afterwards.

### The two mixed models in use — and a discrepancy to resolve

Every class model in this set has the same shape:

```
<response> ~ -1 + <8 class dummies> + (1|StudyID)
```

The `-1` with a complete set of dummies means **each class coefficient is that
class's mean, not a contrast against a reference level**, and each *P* value is
a one-sample test of "does this class differ from zero". Satterthwaite degrees
of freedom throughout. None of the stars in Fig. 1d, Fig. 2c,d or Fig. 3c,d is a
between-class comparison.

**`StudyID` is the hand-curated paper-level id (37 studies, 36 with ratings)**,
which merges the six crossover studies into one level each.

> **Resolved 2026-10-13.** `fig_lmm_covariate_grid` — which produces Fig. 1d,
> Fig. 2c,d and EDF2 — previously inherited `StudyID` from
> `createMixedDesignFullDummyTable`, which numbers levels **by arm** (43). That
> made the six crossover studies twelve independent "studies", including the
> MPA2 pair, which is the same 52 participants scanned under two modalities.
> It now overwrites `StudyID` with the paper-level id, matching
> `build_dataframes`. The panel that changed most is reported analgesia for
> **Control**, which moves from β = 0.493 (7th of 8) to β = 1.118 (2nd of 8) —
> two of its three arms are the crossover partners in Woo 2017 and
> Habermann 2025, so the arm-level version was splitting a study in half.

Residual differences between `outputs/lmm_covariate_grid.csv` and
`outputs/lmm_coefficients.csv` are now third-decimal only (NPS Remifentanil
−1.401 vs −1.396) and come from the z-scoring sample: the covariate grid
standardises NPS and SIIPS over all 1758 rows, `build_dataframes` over the 1736
with ratings. Reported analgesia, which is not re-standardised, is identical.

---

## 1. Sample composition — Fig. 1a,b

**Fig. 1a** is a schematic, not a result: it sketches the claim the paper
builds toward, that interventions converge on overlapping relief
("analgesia readout", horizontal) while diverging in the directions orthogonal
to it ("analgesia null space", vertical). The three boxes on the left name the
three bases used to look for that divergence — pain signatures (Fig. 2), the
grand-mean brain contrast (Fig. 3), and functional components (later figures).
Source: `manuscript/fig_neural_space_schematic.svg`.

**Fig. 1b** is the subject count per class, from the table above. The pie is
dominated by Placebo (37.8%) and Placebo+C (15.6%); Remifentanil is 3.7% of
subjects but is the class with the largest signature effects. Subject share and
inferential weight are close to unrelated here, because inference runs on arms.

## 2. Reported analgesia — Fig. 1c,d

### Methods

**Fig. 1c** plots, for each of the 42 rated arms, the within-arm mean divided by
the within-arm SD — a one-sample Cohen's *d* — with its standard error. Arms are
grouped by class and sorted within class. No model is fitted; this is the raw
per-arm effect, and it is the honest picture of how much the arms within a class
disagree.

**Fig. 1d** fits the mixed model above with `analgesia` as the response and
plots each class coefficient with its CI, over a violin of the subject-level
partial residuals. The dots are subjects, so the spread of the violin is
*within-arm* variability, which is not the variability the class *P* values are
based on. Read the error bar, not the violin.

### Results

Arm-level class means (*d*; SD across arms in parentheses):

| class | rated arms | mean *d* | SD |
|---|---|---|---|
| Conditioning | 4 | +1.830 | 0.664 |
| Remifentanil | 3 | +1.113 | 0.430 |
| Placebo+C | 11 | +1.088 | 0.500 |
| Mindfulness | 4 | +0.900 | 0.476 |
| Cognitive | 7 | +0.773 | 0.527 |
| Social | 3 | +0.554 | 0.422 |
| Control | 2 | +0.499 | 0.137 |
| Placebo | 8 | +0.401 | 0.174 |

One-sample tests at the arm level (does the class mean beat zero, treating arms
as the observations):

| class | *k* | *t* | *P* |
|---|---|---|---|
| Placebo+C | 11 | *t*(10) = 7.22 | < 0.0001 |
| Placebo | 8 | *t*(7) = 6.52 | 0.0003 |
| Cognitive | 7 | *t*(6) = 3.88 | 0.0081 |
| Conditioning | 4 | *t*(3) = 5.52 | 0.0117 |
| Mindfulness | 4 | *t*(3) = 3.78 | 0.0324 |
| Remifentanil | 3 | *t*(2) = 4.48 | 0.0464 |
| Control | 2 | *t*(1) = 5.15 | 0.122 |
| Social | 3 | *t*(2) = 2.27 | 0.151 |

**Six of eight classes clear zero on their own arms.** Control and Social do
not, and in both cases the effect size is moderate (+0.50, +0.55) while *k* is 2
and 3 — these are power failures, not null results, and should be described that
way.

The subject-level LMM is more generous because it borrows strength across arms:

| class | β | SE | *P* | *P* (+ site & modality) |
|---|---|---|---|---|
| Conditioning | 1.786 | 0.195 | 1.4 × 10⁻¹² | 2.5 × 10⁻⁷ |
| Control | 1.118 | 0.184 | 1.1 × 10⁻⁸ | 3.4 × 10⁻⁴ |
| Placebo+C | 1.100 | 0.132 | 3.9 × 10⁻¹⁰ | 7.4 × 10⁻⁴ |
| Cognitive | 1.012 | 0.138 | 1.2 × 10⁻⁹ | 3.4 × 10⁻⁴ |
| Remifentanil | 0.893 | 0.201 | 1.7 × 10⁻⁵ | 0.012 |
| Mindfulness | 0.838 | 0.252 | 0.0025 | 0.026 |
| Social | 0.562 | 0.254 | 0.035 | 0.203 |
| Placebo | 0.263 | 0.135 | 0.058 | 0.449 |

Note that Placebo is the one class that is significant on arms (*P* = 0.0003)
but not in the LMM (*P* = 0.058), and Control is the reverse. The orderings
differ too. This is not a contradiction — the two models weight arms differently
— but the paper should pick one and report it consistently. The arm-level test is
the conservative one.

## 3. Signature responses — Fig. 2a–d

### Methods

**Fig. 2a,b** are the per-arm forest plots for NPS and SIIPS, built exactly like
Fig. 1c: within-arm mean over within-arm SD, with SE. The division is essential
here because the raw signature scales differ by orders of magnitude between
studies.

**Fig. 2c,d** are the class LMMs for NPS and SIIPS, z-scored per model.
Brackets marked "(\*)", "\*\*" and "ns" are pairwise class comparisons added on
top of the one-sample stars.

### Results

Arm-level class means (*d*, SD across arms):

| class | NPS | SIIPS |
|---|---|---|
| Remifentanil | −1.372 (0.516) | −1.184 (0.682) |
| Conditioning | −0.864 (0.511) | −0.740 (0.762) |
| Mindfulness | −0.820 (0.678) | −0.532 (0.521) |
| Social | −0.268 (0.257) | −0.144 (0.175) |
| Placebo+C | −0.137 (0.262) | −0.210 (0.266) |
| Placebo | −0.075 (0.159) | −0.163 (0.171) |
| Cognitive | −0.104 (0.286) | −0.102 (0.513) |
| Control | +0.405 (0.329) | +0.269 (0.266) |

Subject-level LMM (`outputs/lmm_covariate_grid.csv`, unadjusted column):

| class | NPS β (SE) | *P* | SIIPS β (SE) | *P* |
|---|---|---|---|---|
| Remifentanil | −1.401 (0.163) | 6.2 × 10⁻¹⁵ | −0.720 (0.178) | 7.8 × 10⁻⁵ |
| Conditioning | −0.664 (0.147) | 3.1 × 10⁻⁵ | −0.473 (0.169) | 0.0066 |
| Mindfulness | −0.611 (0.181) | 0.0020 | −0.420 (0.218) | 0.063 |
| Social | +0.009 (0.185) | 0.964 | +0.080 (0.221) | 0.718 |
| Cognitive | +0.125 (0.104) | 0.235 | +0.082 (0.119) | 0.493 |
| Placebo | +0.186 (0.102) | 0.075 | +0.060 (0.118) | 0.613 |
| Placebo+C | +0.189 (0.099) | 0.062 | +0.057 (0.116) | 0.622 |
| Control | +0.332 (0.136) | 0.016 | +0.123 (0.150) | 0.414 |

**Three classes move NPS: remifentanil, conditioning, mindfulness.** Two move
SIIPS: remifentanil and conditioning, with mindfulness at *P* = 0.063. Control
*increases* NPS (β = +0.332, *P* = 0.016), but that rests on three arms, two of
them crossover partners, and it does not survive adjustment for site and
modality (*P* = 0.411). Treat it as suggestive.

The headline contrast with Fig. 1 is the point: **every class produces relief,
but the two placebo classes, cognitive and social produce it without measurably
moving either pain signature.**

## 4. Signature geometry and behaviour — Fig. 2e,f

### Methods

**Fig. 2e** plots the 43 arms in the (NPS *d*, SIIPS *d*) plane with
per-arm SEs on both axes. Two lines are drawn: the ordinary least-squares
regression of SIIPS on NPS (solid), and the first canonical discriminant
direction from a one-way MANOVA of the eight classes on the joint pair (dashed).
These answer different questions — the solid line is "how do the two signatures
covary across arms", the dashed is "along which direction in this plane do the
classes separate".

**Fig. 2f** is the subject-level model `analgesia ~ 1 + NPS_z + SIIPS_z +
(1|StudyID)`: how much does each signature contribute to predicting relief when
both are in the model.

### Results

Across 43 arms, **NPS and SIIPS effect sizes correlate at *r* = 0.787**
(*P* = 3.8 × 10⁻¹⁰), slope 0.736. The MANOVA returns **exactly one** significant
discriminant dimension (*P* = 1.75 × 10⁻⁴; the second dimension *P* = 0.93).

This is worth stating plainly: the joint NPS–SIIPS space is, for these data,
**one dimension**. Describing it as a two-dimensional plane in which
interventions occupy different positions overstates what is there. Whatever
separates the classes in this space separates them along a single axis, and both
signatures load on it.

Relating each to behaviour at the arm level:

| | *r* with reported analgesia | *P* | *n* |
|---|---|---|---|
| NPS | −0.390 | 0.011 | 42 |
| SIIPS | −0.231 | 0.140 | 42 |

So the draft's claim — NPS covaries with reported relief across arms, SIIPS does
not — is supported.

At subject level, with both in the model, **both carry weight** (Fig. 2f):

| | β | SE | *P* |
|---|---|---|---|
| NPS (z) | −0.124 | 0.026 | 2.3 × 10⁻⁶ |
| SIIPS (z) | −0.083 | 0.026 | 0.0017 |

The two levels disagree because they ask different questions: the arm-level
correlation asks whether arms with bigger signature changes report more relief
(SIIPS: no), the subject-level model asks whether, within arms, subjects with
bigger signature changes report more relief (SIIPS: yes, modestly). Both are
reportable; they must be labelled.

## 5. Grand-mean contrast and the coarse neural space — Fig. 3

### Methods

**Fig. 3b — what the map actually is.** `voxelwiseLM` fits

```
X = [ones(N,1), Z, M]        M = per-arm intercepts
```

and tests column 1. **This is a one-sample test of the grand-mean low-minus-high
pain contrast across all 1758 subjects, with one intercept per arm. It is not a
group comparison.** The `C` (placebo indicator) and `StudyID` arguments are
accepted by the function and never enter the design — the contrast regressor is
commented out in `voxelwiseLM` and the `st_vec`-driven design is built but
unused. Do not read the map as a placebo contrast and do not "fix" the arguments
expecting it to change.

Fixed-effects OLS, **df = 1715**, thresholds *t* = [2.700, 2.380] for the
positive and negative tails respectively. Being fixed-effects and
subject-weighted, large arms dominate; out-of-FOV voxels contaminate rather than
drop out, which is what makes the coverage map in EDF1 a necessary companion
rather than a nicety.

**Fig. 3a,c,d — the two ROI axes.** The map is parcellated with
`canlab2024_coarse_fmriprep20_2mm`, restricted to voxels imaged by ≥ 95% of
studies, dropping any region that keeps less than half its volume: **518 → 459
regions, 84.7% of voxels retained**. Each region takes the **median** *t* across
its voxels. Regions are then split by sign against the *asymmetric* thresholds:

- `idx_pos`: median *t* > +2.700 → **8 regions**
- `idx_neg`: median *t* < −2.380 → **67 regions**

Each subject's `CPos` is their mean contrast over the 8 positive regions;
`CNeg` is **minus** their mean over the 67 negative regions, negated so that for
both axes larger = more analgesia. Fig. 3c and 3d are the class LMMs on these
two columns.

Three things about this construction need to be said out loud:

1. **The split is 8 regions against 67.** CPos is an average of eight medians;
   CNeg of sixty-seven. They are not symmetric objects and should not be
   described as "the positive and negative halves" of anything.
2. **The thresholds differ** (+2.700 vs −2.380), so the asymmetry is partly the
   threshold's doing, not only the data's.
3. **The regions were selected using all arms**, including the ones later
   compared. For a class-blind axis this is mild, but it should be stated.

**Fig. 3e** is the (CPos, CNeg) analogue of Fig. 2e, with the same two lines.

### Results

Arm-level class means (*d*, SD across arms):

| class | CPos | CNeg |
|---|---|---|
| Remifentanil | +0.489 (0.457) | +1.053 (0.748) |
| Conditioning | +0.381 (0.557) | +0.594 (0.300) |
| Placebo+C | +0.273 (0.356) | +0.089 (0.365) |
| Control | +0.238 (0.500) | +0.045 (0.449) |
| Mindfulness | +0.185 (0.285) | +0.962 (0.970) |
| Cognitive | +0.176 (0.290) | +0.064 (0.281) |
| Placebo | +0.122 (0.077) | +0.066 (0.232) |
| Social | −0.167 (0.143) | +0.292 (0.231) |

Class LMMs:

| class | CNeg β (SE) | *P* | CPos β (SE) | *P* (**invalid**, see below) |
|---|---|---|---|---|
| Remifentanil | 0.378 (0.059) | 2.4 × 10⁻⁹ | 0.130 (0.043) | 0.0025 |
| Mindfulness | 0.331 (0.064) | 1.6 × 10⁻⁵ | 0.081 (0.027) | 0.0033 |
| Conditioning | 0.224 (0.053) | 9.9 × 10⁻⁵ | 0.201 (0.030) | 5.6 × 10⁻¹¹ |
| Social | 0.111 (0.065) | 0.097 | −0.071 (0.036) | 0.051 |
| Control | 0.066 (0.054) | 0.225 | 0.004 (0.038) | 0.909 |
| Cognitive | 0.036 (0.038) | 0.346 | 0.046 (0.021) | 0.030 |
| Placebo+C | 0.023 (0.035) | 0.509 | 0.076 (0.021) | 3.1 × 10⁻⁴ |
| Placebo | 0.018 (0.037) | 0.633 | 0.049 (0.013) | 3.2 × 10⁻⁴ |

### Why the CPos random effect collapsed, and what it costs

`CPos ~ -1 + class + (1|StudyID)` returns a study random-effect SD of **exactly
zero** and Satterthwaite df of **1736 for every class** — subject-level df. The
variance component hit the boundary and was truncated, so the model silently
became a fixed-effects regression on 1736 non-independent rows. Four candidate
causes, tested in `cpos_diag.m`:

**(A) Does CPos have between-study variance at all?** Yes, but the least of any
response here. One-way variance components on the subject-level scores:

| response | σ²_study | ICC | σ²_study after removing class means | ICC\|class |
|---|---|---|---|---|
| analgesia | 0.253 | 0.199 | 0.087 | 0.078 |
| SIIPS (z) | 0.201 | 0.197 | 0.089 | 0.098 |
| NPS (z) | 0.191 | 0.188 | 0.060 | 0.071 |
| CNeg | 0.018 | 0.143 | 0.008 | 0.064 |
| **CPos** | **0.007** | **0.057** | **0.003** | **0.028** |

**(B) Do the class fixed effects absorb it?** Partly, and this is structural:
class is constant within **31 of 36 studies**, so the eight class dummies and
the study random effect are nearly collinear. Removing class means absorbs 53%
of CPos's between-study variance. But it absorbs 56–69% for the other four
responses too, so this is a general feature of the design, not the reason CPos
in particular fails.

**(C) The actual cause: CPos is a far noisier subject-level score.** CPos
averages **8** regions, CNeg **67**. Split-half reliability across the
constituent ROIs (200 random splits, Spearman–Brown corrected to the full
axis):

| axis | nROI | split-half *r* | reliability of full axis | mean inter-ROI *r* |
|---|---|---|---|---|
| CPos | 8 | 0.654 | **0.791** | 0.321 |
| CNeg | 67 | 0.938 | **0.968** | 0.310 |

About **21% of every subject's CPos score is ROI-sampling noise**, against 3%
for CNeg. Crucially the *per-region* quality is the same — mean inter-ROI
correlation 0.321 vs 0.310 — so this is purely a count effect. Given the same
per-region quality, CPos would reach reliability 0.883 at 16 regions, 0.938 at
32 and 0.969 at 67. That noise is entirely within-study, so it inflates the
denominator of the ICC and leaves nothing for the study term to claim.

**(D) Is one study responsible?** No. All **36 of 36** leave-one-study-out
refits still collapse to zero.

So the mechanism is: a genuinely small between-study signal (ICC 0.057),
roughly halved again by the near-collinear class dummies (0.028), divided by a
within-study variance inflated by 21% pure measurement noise. With 36 levels
the REML estimate lands at or below zero and is truncated. **The fix is not a
different optimiser** — there is no positive variance component to find.

**The consequence is larger than the *P* values.** At the arm level — the unit
at which class actually varies — CPos does not distinguish the classes at all:

| axis | scaling | *F*(7,35) | *P* | permutation *P* | ω² |
|---|---|---|---|---|---|
| CPos | raw | 1.24 | 0.310 | 0.298 | 0.038 |
| CPos | *d* | 1.31 | 0.275 | 0.267 | 0.049 |
| CNeg | raw | **4.67** | **0.0009** | **0.0031** | **0.379** |
| CNeg | *d* | **3.71** | **0.0044** | **0.0104** | **0.311** |

So Fig. 3c's stars are not merely anticonservative — they report a class effect
that **does not exist at the unit of inference**. The eight-region positive axis
separates interventions no better than chance. **Fig. 3c should be removed, or
re-presented explicitly as a null**, with Fig. 3d (CNeg) carrying the result.

This does not retract CPos entirely: it still predicts relief *within* arms at
the subject level (β = 0.225, *P* = 4.3 × 10⁻⁴, below), which is a different and
legitimate claim — subjects who activate those regions more report more relief,
even though arms given different interventions do not differ in how much they
activate them.

**Fig. 3e is the interesting panel.** Across 43 arms CPos and CNeg correlate at
***r* = 0.072 (*P* = 0.65)** — essentially orthogonal, in sharp contrast to the
*r* = 0.787 between NPS and SIIPS. The MANOVA again finds one discriminant
dimension (*P* = 0.012), but it runs nearly vertically, i.e. the classes
separate mainly along CNeg, while the regression line is flat.

Both axes independently predict relief at the subject level
(`analgesia ~ 1 + CPos + CNeg + (1|StudyID)`):

| | β | SE | *P* |
|---|---|---|---|
| intercept | 0.028 | 0.083 | 0.740 |
| CPos | 0.225 | 0.064 | 4.3 × 10⁻⁴ |
| CNeg | 0.489 | 0.065 | 1.3 × 10⁻¹³ |

and at the arm level CPos correlates with relief (*r* = +0.353, *P* = 0.022)
while CNeg does not (*r* = +0.202, *P* = 0.200).

**What Fig. 3 can and cannot claim.** The signature plane is one dimension;
the coarse ROI plane has two uncorrelated axes that both carry behavioural
weight *within* arms. That part stands. What does **not** stand is the stronger
reading that interventions occupy different positions on both axes: only CNeg
separates the classes. The defensible claim is therefore narrower and still
worth making — **suppression in negative-coding regions distinguishes
interventions that reported relief does not**, with remifentanil, mindfulness
and conditioning loading on it and both placebo classes absent, while the
positive axis predicts relief between individuals without distinguishing
interventions at all.

## 6. Do the classes differ from each other?

Everything above tests each class against zero. This section tests classes
against each other, and it is the part reviewers will press on.

### Methods

**Unit: the arm.** Each arm contributes one one-sample Cohen's *d*; classes are
compared on those 42–43 numbers. Subject-level tests are not an option here —
with ICC(arm) ≈ 0.23 on NPS the design effect is ≈ 10, so 1758 subjects are
worth ≈ 171 independent observations against a ceiling of *k*/ICC ≈ 184. Going
subject-level buys ~7% more information and costs the correctness of the df.

**Omnibus:** one-way ANOVA on the arm-level *d* values, with a permutation null
built by shuffling class labels **over arms** (10,000 shuffles). ω² is reported
alongside η² because η² is badly upward-biased at *k* = 8 and *N* = 42.

**Planned contrasts:** three pre-specified pairs — Mindfulness vs Remifentanil,
Mindfulness vs Placebo, Placebo vs Remifentanil. The contrast uses only the two
class means but **the standard error is built from the within-class mean square
of all eight classes**, giving df ≈ 34–35 instead of 5. This is the standard
ANOVA planned-contrast construction and is legitimate precisely because the
pairs were specified in advance.

A separate-variance test on each pair alone was tried first and **rejected as
unusable**. With 3–4 arms per class the exact permutation distribution is tiny:
Mindfulness vs Remifentanil admits only C(7,4) = 35 distinct splits, so the
smallest attainable two-sided *P* is 1/35 = 0.029, and if the two MPA2 arms are
collapsed it is C(6,3) = 20 splits with complements, floor *P* = **0.10**. That
comparison cannot return a significant result regardless of effect size.

Pooling assumes homogeneity of the arm-level spread across classes. Checked by
Brown–Forsythe: *P* = 0.18 (analgesia), 0.59 (NPS), 0.49 (SIIPS) — not rejected,
though per-class SDs still range about fourfold (NPS: Placebo 0.16, Mindfulness
0.68) and the test has little power itself.

### Results — omnibus

| measure | arms | *F*(7, df₂) | parametric *P* | permutation *P* | η² | ω² |
|---|---|---|---|---|---|---|
| NPS | 43 | 9.39 | 1.7 × 10⁻⁶ | **0.0002** | 0.652 | **0.577** |
| analgesia | 42 | 4.62 | 0.0010 | **0.0019** | 0.487 | **0.376** |
| SIIPS | 43 | 3.96 | 0.0028 | **0.0052** | 0.442 | **0.325** |

All three reject. **NPS separates the classes substantially better than
self-report does** (ω² 0.577 vs 0.376), and SIIPS worst. The interventions are
more distinguishable by their nociceptive signature response than by how much
relief people say they got.

### Results — planned contrasts (pooled error, all arms, uncorrected)

| contrast | mean A | mean B | diff | *t* | *P* |
|---|---|---|---|---|---|
| **analgesia** (df 34, pooled SD 0.46) | | | | | |
| Mind vs Remi | 0.900 | 1.113 | −0.213 | −0.61 | 0.55 |
| Mind vs Placebo | 0.900 | 0.401 | +0.499 | 1.78 | 0.082 |
| Placebo vs Remi | 0.401 | 1.113 | −0.712 | −2.30 | **0.028** |
| **NPS** (df 35, pooled SD 0.36) | | | | | |
| Mind vs Remi | −0.820 | −1.372 | +0.552 | 2.04 | 0.053 |
| Mind vs Placebo | −0.820 | −0.075 | −0.746 | −3.43 | **0.0025** |
| Placebo vs Remi | −0.075 | −1.372 | +1.298 | 5.41 | **0.0001** |
| **SIIPS** (df 35, pooled SD 0.42) | | | | | |
| Mind vs Remi | −0.532 | −1.184 | +0.652 | 2.03 | 0.053 |
| Mind vs Placebo | −0.532 | −0.163 | −0.369 | −1.43 | 0.15 |
| Placebo vs Remi | −0.163 | −1.184 | +1.021 | 3.59 | **0.0028** |

Permutation *P* values (20,000 label shuffles over arms) agree with the
parametric ones to within 0.005 throughout. Under max-|*t*| FWE across the three
contrasts, Placebo vs Remifentanil survives on NPS and SIIPS and Mindfulness vs
Placebo survives on NPS.

**Reading.** Placebo and remifentanil are separable on every measure.
Mindfulness separates from placebo on the nociceptive signature but not on
reported relief — the dissociation the paper is built around, in its simplest
form. Mindfulness and remifentanil are not separable on anything, but with 3 and
4 arms that is close to uninformative, and the apparent *P* = 0.053 trends on
NPS and SIIPS weaken to 0.16 and 0.11 when the two MPA2 arms are collapsed into
one. **Do not claim mindfulness resembles remifentanil on this evidence**; the
most that can be said is that the two are not distinguishable at this *k*.

Files: `outputs/planned_contrasts_pooled.csv` (primary),
`outputs/planned_pairwise_contrasts.csv` (separate-variance version with exact
permutation floors), `outputs/sig_class_omnibus.csv`,
`outputs/sig_pairwise_*.csv`.

## 7. Preprocessing QC and coverage — Extended Data Fig. 1

### Methods

**EDF1a** plots, per arm, each subject's global grey-matter mean in the analysis
pipeline. If preprocessing worked, these should centre on zero with no
systematic per-study offset.

**EDF1b** quantifies that: the share of subject-level global-mean variance
explained by study (`Global GM ~ 1 + Study`), one bar per preprocessing stage,
with CIs.

**EDF1d,e** are the coverage map. For each voxel, the percentage of the 37
studies that imaged it, computed from the cached alignment-time fractions
(`build_coverage_map`) and written to NIfTI in the **analysis grid** —
dimensions and affine verified identical, so the masks can restrict later
analyses without resampling.

### Results

| pipeline | ω² | 95% CI | η² | *F*(42, 1715) | *P* |
|---|---|---|---|---|---|
| raw | **0.204** | [0.171, 0.237]† | 0.223 | 11.70 | < 10⁻¹⁵ |
| L2-rescaled | **0.079** | [0.055, 0.106] | 0.101 | 4.58 | < 10⁻¹⁵ |
| WM/CSF-normalised | **0.047** | [0.028, 0.071] | 0.070 | 3.07 | 2.8 × 10⁻¹⁰ |

ω² is the quantity to report: η² = SS_between/SS_total describes this sample but
is biased upward by (*k*−1)/(*N*−1) = 0.024 here, so it overstates the residual
study effect by about a third at the final stage. ω² subtracts that bias and is
to η² what adjusted *R*² is to *R*². Intervals are exact, from inverting the
noncentral *F*; since they are intervals for the population variance share they
pair with ω², not with the sample η².

† The exact interval assumes equal within-group variance. The raw stage violates
that by six orders of magnitude (min/max within-arm variance ratio 4.1 × 10⁶),
so its honest interval is the pivotal bootstrap, [0.028, 0.325]. The two
rescaled stages have variance ratios of 83 and 54 and the two methods agree
there.

Paired bootstrap comparisons across stages (same resample evaluated at both)
show every step helps: raw → L2 Δω² = +0.125 (*P* = 0.043), L2 → WM/CSF
Δω² = +0.032 (*P* = 0.048), raw → WM/CSF Δω² = +0.157 (*P* = 0.009).

Each stage roughly halves the study-attributable variance. **A residual 4.7%
remains and is significant**, so the pipeline reduces but does not remove
between-study differences in global signal — a limitation to state, not a
success to claim. Grouping by paper (37 levels) instead of arm (43) changes
nothing here: ω² = 0.206 / 0.077 / 0.049. Unlike the class LMMs, this QC
question is insensitive to that choice.

Coverage:

- Median arm images **71.9%** of the analysis grid; range 64.7%
  (`Habermann_2025_control`) to 100%.
- **34 of 43 arms** cover less than 95% of the grid.
- **76.3%** of the 232,009-voxel brain mask is imaged by *every* study
  (`coverage_mask_p100.nii`, 177,073 voxels). Relaxing to 90% of studies gives
  222,014 voxels (`coverage_mask_p90.nii`).

This is why the voxelwise grand-mean map needs the coverage companion: it is a
fixed-effects test in which out-of-FOV voxels contaminate rather than drop, so
any voxel outside the 76% is informed by a changing subset of studies.

> One flag on `outputs/qc_mean_stats.csv`: the `LME_boundary` column is 1 for
> the raw and WM/CSF rows, meaning the study variance component collapsed in
> those fits too. The `p_class_LME` value of 0.033 for the WM/CSF pipeline comes
> from a boundary fit and should not be quoted.

## 8. Covariate adjustment — Extended Data Fig. 2

### Methods

The same class LMMs with two study-level nuisance covariates added:

- **OnArm** — 1 if the stimulus was applied to arm or hand, 0 otherwise. The
  zero group pools calf/leg with the two visceral (rectal distension) studies;
  with only 6 non-arm arms, finer coding is not estimable.
- **Thermal** — 1 for contact heat or laser, 0 for electrical, pressure or
  visceral. Modality has five levels but 34 of 43 arms are contact heat, so the
  binary is the only version that can be fitted.

Both are nuisance terms: they are in the model so the class betas are adjusted,
not because their own coefficients are of interest. Fixed effects are selected
**by name**, because `fitlme` orders them by table column, which puts the
covariates ahead of the class dummies — positional indexing would silently plot
two covariates and six classes.

### Results

Neither covariate approaches significance in any of the three models, and a
likelihood-ratio test says the pair does not belong at all (SIIPS: LR = 1.57,
df = 2, *P* = 0.456):

| outcome | OnArm β | *P* | Thermal β | *P* |
|---|---|---|---|---|
| analgesia | −0.036 | 0.874 | +0.171 | 0.258 |
| NPS | +0.196 | 0.215 | −0.000 | 0.997 |
| SIIPS | +0.226 | 0.232 | −0.087 | 0.510 |

Class effects are qualitatively unchanged but uniformly **less precise**:
adjusted SEs are 1.17–2.01× the unadjusted ones, because two covariates defined
at arm level are being fitted against 36–37 studies. Orderings are stable in all
three rows. Two classes lose significance under adjustment and none gains it
(analgesia Social 0.035 → 0.203; NPS Control 0.016 → 0.411). The largest single
coefficient shift is Placebo+C in every row (NPS −2.01 SE, SIIPS −1.27 SE,
analgesia −0.91 SE), which is expected: Placebo+C is the largest class and the
one most unevenly spread across stimulation sites.

The honest summary: **site and modality do not explain the class differences,
and the adjusted models are underpowered to say much more.**

## 9. Known issues, in priority order

1. ~~Decide the random effect.~~ **Done 2026-10-13.**
   `fig_lmm_covariate_grid` now uses the paper-level study id, so every model in
   this document shares one unit. Fig. 1d, Fig. 2c,d and EDF2 need re-rendering
   from `outputs/fig_lmm_covariate_grid.{pdf,png}`.
2. **Fig. 3c reports an effect that is not there.** CPos does not separate the
   classes at the arm level (*F* = 1.24, permutation *P* = 0.30, ω² = 0.038);
   its LMM *P* values come from a collapsed random effect and subject-level df.
   Remove the panel or label it a null, and let Fig. 3d carry the result. (§5)
3. **Consider widening the positive axis.** The 8-vs-67 region asymmetry is the
   proximate cause of (2): at equal per-region quality, 16 regions would lift
   CPos reliability from 0.79 to 0.88. Lowering the positive threshold from
   +2.700 toward the negative one (−2.380) would be defensible and symmetric,
   but it must be decided on principle, not after seeing whether it helps —
   note it in the record either way.
4. **State *k* wherever a small class is discussed.** Control has 2 rated arms,
   Remifentanil and Social 3 each, Mindfulness 4 arms but 3 studies. Several
   claims rest on 2–3 numbers.
5. **Describe the NPS–SIIPS space as one-dimensional.** *r* = 0.787, one
   discriminant dimension. The draft's "joint NPS–SIIPS space" overstates it.
6. **Drop the "mindfulness resembles remifentanil" line** unless a
   non-inferiority argument is made explicitly; see §6.
7. The six crossover studies are the only within-subject class contrasts and are
   currently unused. Two of them (Atlas 2012, Bingel 2011) are
   Remifentanil-vs-Placebo pairs and would make the strongest single claim in §6
   assumption-free.

## 10. File index

| file | what |
|---|---|
| `outputs/lmm_coefficients.csv` | all class LMMs, paper-level study |
| `outputs/lmm_covariate_grid.csv` | class LMMs ± site/modality, arm-level (figures) |
| `outputs/sig_class_omnibus.csv` | arm-level omnibus for all three measures |
| `outputs/sig_pairwise_*.csv` | all 28 pairwise contrasts, permutation FWE |
| `outputs/planned_contrasts_pooled.csv` | the three planned contrasts (primary) |
| `outputs/planned_pairwise_contrasts.csv` | separate-variance version + exact floors |
| `outputs/qc_mean_stats.csv` | preprocessing QC (EDF1b) |
| `outputs/coverage_by_arm.csv`, `coverage_by_region.csv` | coverage tables |
| `outputs/coverage_pct.nii`, `coverage_mask_p{90,100}.nii` | coverage maps, analysis grid |
| `data/contrast_axes.mat` | grand-mean *t* map, thresholds, ROI pos/neg split |
| `data/datamat_base.mat` | subject-level table incl. CPos/CNeg |

---

# Part II — Paper text

## Methods

**Dataset.** We assembled subject-level fMRI contrast images and paired pain
reports from 1,758 participants across 37 studies and 43 intervention arms,
grouped into eight *a priori* classes: remifentanil, conditioning, social,
mindfulness, cognitive, placebo, placebo-with-conditioning and no-treatment
control. Each participant contributed one contrast image comparing low- versus
high-pain conditions at matched stimulus intensity, together with the
corresponding change in subjective rating. One arm (22 participants) provided
imaging without ratings, so behavioural analyses use 42 arms from 36 studies
(1,736 participants).

**Preprocessing.** Contrast images were rescaled by their root-mean-square and
white-matter and CSF compartment means were regressed out. The share of
subject-level global-signal variance attributable to study fell from 0.22 before
rescaling to 0.10 after rescaling and 0.07 after compartment regression
(Extended Data Fig. 1a,b). Because compartment regression displaces
out-of-field-of-view voxels from zero, per-voxel coverage was recorded at
alignment and retained separately (Extended Data Fig. 1d,e); 76.3% of brain
voxels were imaged by every study.

**Measures.** Reported analgesia was signed so that larger values indicate more
relief and normalised within each arm by that arm's standard deviation, so an
arm mean is a one-sample Cohen's *d*. NPS and SIIPS responses were computed per
participant and, for arm-level analyses, likewise expressed as within-arm
standardised effects, since raw signature scales differ by orders of magnitude
between studies. More negative NPS and SIIPS values indicate greater reduction
of the corresponding pain pattern.

**Models.** Class effects were estimated with linear mixed models of the form
`response ~ −1 + class + (1|study)`, in which each coefficient is that class's
mean rather than a contrast against a reference level, with Satterthwaite
degrees of freedom. Because intervention class never varies within a
participant, between-class comparisons were made at the level of the study arm:
one standardised effect per arm, compared by one-way ANOVA with a permutation
null obtained by shuffling class labels over arms (10,000 permutations), and
summarised by ω², which corrects the upward bias of η² at these sample sizes.
Three contrasts specified in advance (mindfulness vs remifentanil, mindfulness
vs placebo, placebo vs remifentanil) were tested with the error term pooled
across all eight classes. Homogeneity of arm-level spread was not rejected
(Brown–Forsythe *P* ≥ 0.18).

**Brain contrast and regional axes.** A grand-mean analgesia contrast was
estimated across all participants with one intercept per arm (fixed effects,
df = 1,715; Fig. 3b). The thresholded map was parcellated into 459 regions
(restricted to voxels imaged by ≥ 95% of studies), and regions were split by the
sign of their median *t*: 8 positive-coding and 67 negative-coding regions. Each
participant's CPos and CNeg scores are their mean contrast across these two sets,
with CNeg sign-reversed so that larger values indicate more analgesia on both
axes.

## Results

### A large multi-study dataset of analgesic interventions

We assembled fMRI and behavioural data from 1,758 participants across 37 studies
and 43 intervention arms, grouped into eight *a priori* classes of analgesia
(Fig. 1a,b). Interventions produced a broad and consistent range of relief
(Fig. 1c). Treating each arm as the unit of observation, six of the eight
classes showed reliable analgesia on their own arms — placebo-with-conditioning
(*d* = 1.09, *t*(10) = 7.22, *P* < 0.0001), placebo (*d* = 0.40, *P* = 0.0003),
cognitive (*d* = 0.77, *P* = 0.0081), conditioning (*d* = 1.83, *P* = 0.012),
mindfulness (*d* = 0.90, *P* = 0.032) and remifentanil (*d* = 1.11,
*P* = 0.046); control (2 arms) and social (3 arms) did not reach significance at
moderate effect sizes, reflecting the small number of arms rather than absent
effects. A subject-level mixed model gave the same picture with narrower
intervals (Fig. 1d). At the level of experience, then, pharmacological and
diverse psychological interventions converge on a common analgesic outcome.

They do not, however, converge equally. Reported analgesia differed
significantly between classes (*F*(7,34) = 4.62, permutation *P* = 0.0019,
ω² = 0.38), with conditioning strongest and placebo weakest.

### Pain signatures only partially parametrise the interventions

In contrast to the uniform behavioural effect, signature responses were
selective. NPS decreased significantly only for remifentanil
(β = −1.40, *P* = 6.2 × 10⁻¹⁵), conditioning (β = −0.66, *P* = 3.1 × 10⁻⁵) and
mindfulness (β = −0.61, *P* = 0.0020), and increased modestly in the
no-treatment control (β = +0.33, *P* = 0.016; Fig. 2a,c). SIIPS decreased
significantly only for remifentanil (β = −0.72, *P* = 7.8 × 10⁻⁵) and
conditioning (β = −0.47, *P* = 0.0066), with mindfulness at *P* = 0.063
(Fig. 2b,d). Neither placebo class, nor the cognitive or social classes, moved
either signature despite producing reliable relief.

Strikingly, the signatures separated the classes *better* than self-report did
(NPS ω² = 0.58, permutation *P* = 0.0002; SIIPS ω² = 0.33, *P* = 0.0052;
reported analgesia ω² = 0.38). Interventions that feel comparably effective are
more distinguishable by their nociceptive response than by the relief they
produce.

Planned contrasts specified in advance, with the error term pooled across
classes, localised this: placebo and remifentanil separated on all three
measures (NPS *P* = 0.0001, SIIPS *P* = 0.0028, analgesia *P* = 0.028), whereas
mindfulness separated from placebo on NPS (*P* = 0.0025) but not on reported
analgesia (*P* = 0.082). Mindfulness and remifentanil were not distinguishable
on any measure, though with three and four arms this comparison has little
resolution.

The two signatures were themselves strongly related: across arms their effect
sizes correlated at *r* = 0.79 (*P* = 3.8 × 10⁻¹⁰), and a MANOVA of the eight
classes in the joint plane recovered a single discriminant dimension
(*P* = 1.8 × 10⁻⁴; second dimension *P* = 0.93; Fig. 2e). The NPS–SIIPS space is
therefore effectively one-dimensional here, and whatever separates interventions
within it does so along one axis. Relating the signatures to experience, NPS
covaried with reported relief across arms (*r* = −0.39, *P* = 0.011) whereas
SIIPS did not (*r* = −0.23, *P* = 0.14); at the subject level both carried
independent weight (NPS β = −0.124, *P* = 2.3 × 10⁻⁶; SIIPS β = −0.083,
*P* = 0.0017; Fig. 2f).

Together these results show that the signatures map onto behaviour, but
incompletely, along a single axis, and in an intervention-specific manner —
motivating a search for a richer description of the neural space.

### A coarse neural space separates what the signatures merge

We next asked whether the brain contrast itself provides axes the signatures do
not. A grand-mean low-minus-high-pain contrast across all participants
(Fig. 3b) yielded 8 positive-coding and 67 negative-coding regions, from which
we derived two per-participant scores: mean activation in positive-coding
regions (CPos) and mean suppression in negative-coding regions (CNeg; Fig. 3a).

Unlike NPS and SIIPS, these two axes were statistically independent across arms
(*r* = 0.07, *P* = 0.65; Fig. 3e), and both predicted reported relief at the
subject level (CPos β = 0.225, *P* = 4.3 × 10⁻⁴; CNeg β = 0.489,
*P* = 1.3 × 10⁻¹³). They differed sharply, however, in whether they
distinguished interventions. Suppression in negative-coding regions separated
the classes (*F*(7,35) = 4.67, permutation *P* = 0.0031, ω² = 0.38) and was
strongest for remifentanil (β = 0.378, *P* = 2.4 × 10⁻⁹), mindfulness
(β = 0.331, *P* = 1.6 × 10⁻⁵) and conditioning (β = 0.224, *P* = 9.9 × 10⁻⁵),
and absent in both placebo classes (Fig. 3d). Activation in positive-coding
regions did not separate the classes at all (*F* = 1.24, permutation
*P* = 0.30, ω² = 0.04), despite predicting relief between individuals — a
dissociation between what varies across people and what varies across
interventions. A MANOVA in the joint plane separated the classes
(*P* = 0.012) along a direction running almost entirely through CNeg.

This is the first point at which interventions of comparable behavioural
potency occupy clearly different positions in a neural space: mindfulness and
remifentanil both load heavily on the suppression axis, whereas the placebo
classes produce equivalent relief without loading on it. Two interventions can
therefore reach the same reported outcome through measurably different neural
routes — a dissociation neither pain signature resolves, and one that a single
pair of coarse regional axes only begins to describe. This motivates the
component-level decomposition that follows.
