# Neural decoding of analgesic interventions — Methods and Results

Methods and results for every analysis in `run_displays.m`, in two parts:

- **Part I — Detailed record.** Everything that was done and why, at full
  detail: every design choice, the alternatives that were tried and set aside,
  caveats, and the complete tables. The reference for answering reviewers and
  for reproducing the analysis. Sections follow the script (0 QC; 1 main
  pairwise decoding, 1.1–1.4; 2 controls, 2a–2b; 3 RSA and Test 1; 4 reservoir),
  each with its own Methods and Results.
- **Part II — Paper text.** Concise Methods and Results for the manuscript,
  built on the author's draft and checked against Part I. Starts at the end of
  this file.

Numbers are from the full-resolution run of the reorganised `run_displays.m`
(2026-10-09). The basis decodes in sections 1.1 and 2a were loaded from the verified 2026-10-07 cache
of the same computation (identical data, code, settings and seed; see
`REUSE_BASIS` in the script), preserved as
`outputs/decode/basis_nullspace_R_FULL_2026-10-07.mat`. In section 1.4 the
relief loadings are from `run_ic_nullspace` (5000 permutations / 1000
bootstraps) and the Shapley values from `run_ic_shapley` (all 511 component
subsets, 1000 permutations / 1000 bootstraps). If a file in `outputs/` disagrees with a number here, check
whether it was last written by a FAST run (fewer permutations), which writes to
the same paths.

Figure names refer to files in `outputs/` (index at the end of Part I).

---

# Part I — Detailed record

## Summary

- **The pain signatures are the best pairwise decoders of intervention, and they
  are relief detectors.** NPS + SIIPS decodes intervention better than any other
  basis (0.616) but loses essentially all of it when its own relief axis is
  removed (7% retained; drop *p* = 0.005). Self-report has no null space at all.
- **The component space retains intervention information beyond relief.** The
  ICs keep 71% of their above-floor decoding after the relief axis is removed
  (null space *p* = 0.010).
- **This is not a dimensionality artifact.** Replacing the relief axis with a
  random direction of the same space gives the same retained fractions to within
  six points (10 / −34 / 74 / 95%). A random one-dimensional residual of
  NPS + SIIPS still decodes at 0.580; only removing relief collapses it.
- **The relief axis is distributed, and what survives it lives on the same
  components.** Seven of nine components load on the relief axis. Every
  component that still separates interventions after it is removed (ACC, motor)
  also loads on it; none separates interventions without loading on it. The
  dissociation is additional information within shared components, not separate
  systems.
- **Motor cortex carries half of what the null space decodes.** Splitting the
  decoding signal fairly among components (Shapley values), motor accounts for
  51% of null-space decoding (*p* = 0.002, surviving correction) but only 12% of
  full-space decoding: its intervention signal is masked by relief and becomes
  dominant once relief is removed. ACC follows (26% of the null space, surviving
  joint but not within-family correction; 33% of the full space, not surviving); ACC's information is largely
  shared with other components, so leaving it out alone costs little, whereas
  leaving motor out costs the null space 45% of its signal.
- **Only the component space supports eight-way decoding, and that survives
  removing relief** (IC 0.163, *p* = 0.026; null space *p* = 0.010). This is a
  capability of the space, not evidence that it carries more information.

---

## General methods

### Data

The dataset comprises 1758 subject-level observations from 42 study-arms across
37 studies, covering eight intervention classes: Cognitive, Conditioning,
Controllability, Mindfulness, Placebo, Placebo-conditioned, Remifentanil and
Social. Perceived analgesia ("relief") was available for 1736 observations from
36 studies; it is expressed in per-arm standard-deviation units with sign forced
positive, so that larger values mean more relief.

Neural coordinates were the nine components retained from an independent
component analysis (K = 10, one component excluded by a reliability criterion)
estimated in a coverage-restricted 459-region basis. Components were selected
by name from the selection record rather than by column position.

### The confound that shapes every design choice

Intervention is confounded with study: most classes are represented by one
study per arm, so "different intervention" usually also means different
laboratory, scanner, paradigm and sample. Three consequences apply throughout.

1. **Leave-one-study-out (LOSO) cross-validation.** Each fold holds out a whole
   study, so a decoder can succeed only by generalising across studies, and a
   per-scanner fingerprint cannot produce above-chance accuracy. LOSO does not
   remove what different studies *of the same intervention* share without it
   being the intervention's mechanism (laboratory conventions, paradigm,
   stimulus modality, baseline pain). Cross-validation corrects optimism, not
   bias.
2. **Between-arm permutation.** In each permutation every subject in a study-arm
   keeps one shared label, so the blocking of the real design survives into the
   null. Permuting across subjects manufactures studies containing mixed
   interventions, which the design cannot produce. Departures are stated where
   they occur (§4.7(a), §4.1).
3. **Each result against its own floor.** The *floor* is the mean of that
   result's permutation distribution. Floors are not the analytic chance level:
   they differ between feature sets (a higher-dimensional model fits shuffled arm
   structure more easily), between intervention classes (0.08–0.16 in eight-way
   recall) and between pairs, so a single shared chance line misranks results.

No observations were excluded to equalise sample sizes. Neural feature sets used
all 1758 observations and self-report the 1736 with a rating; restricting the
neural sets to the rated subsample would remove study 37 entirely, one of only
three Controllability studies.

### Classifiers and accuracy

**Pairwise.** For each of the 28 intervention pairs, a two-class linear
discriminant (pooled within-class covariance, uniform priors, threshold at the
midpoint of the projected class means) was trained per fold, with features
standardised on the training data. Out-of-fold predictions were pooled across
folds and scored as balanced accuracy (mean of the two class recalls; chance
0.5). An intervention's accuracy is the mean over the seven pairs that include
it; overall accuracy is the mean over all 28.

**Eight-way.** A single pseudo-linear discriminant with uniform priors over all
eight classes, trained per fold. Accuracy and per-class recall were computed
within each held-out study and averaged across studies.

### Inference

All *p*-values are permutation ranks: one-sided for accuracy against its floor,
two-tailed for everything else. Excess = accuracy − floor. In per-intervention
bar plots the dashed line is the 95th percentile of that bar's permutation
distribution (the height it must clear for *p* < 0.05) and the dotted line its
mean. Error bars are bootstrap standard errors — resampling studies for decoding,
subjects within arm for component statistics — and describe spread; they are not
the test. Where a bootstrapped statistic is biased (variance ratios), intervals
are centred on the observed value (± 1.96 SD) rather than taken from bootstrap
percentiles.

Differences between conditions are tested directly as paired differences
recomputed within each permutation replicate (both conditions use identical
shuffles, verified by a per-shuffle fingerprint), never inferred from one result
being significant and another not.

---

## 1. Main result: pairwise decoding

### 1.1 Feature bases: full model, null space and a random direction

#### Methods

**Feature bases.**

| basis | dims | what it is |
|---|---|---|
| raw pain | 1 | the self-reported relief rating |
| NPS + SIIPS | 2 | the two established multivariate pain signatures |
| CPos + CNeg | 2 | the positive and negative contrast axes |
| ICs | 9 | the retained independent components |
| ICs + products | 45 | the ICs plus all 36 pairwise products |

Products were formed from standardised components and standardised again, so no
product is dominated by the scale of its inputs. Squares were not included: this
is the off-diagonal of a quadratic expansion, i.e. a linear- versus quadratic-
discriminant comparison.

**Relief axis and null space, per basis.** For each basis with at least two
dimensions, features were standardised and whitened by the residual covariance
Σ estimated within intervention × study cells, `Z = X Σ^(−1/2)`, so that
orthogonality is defined in a metric that discounts within-cell noise rather
than in arbitrary feature units. The relief axis `ŵ` was estimated *in that
basis* by a linear mixed model,

```
relief ~ feature_1 + … + feature_d + (1 | study)
```

fit on rated observations and normalised to unit length. Because intervention is
confounded with study, `ŵ` is a within-study axis throughout. The on-axis part was
removed, `Z_null = Z − (Z ŵ) ŵᵀ`, and the residual returned to the basis's own
coordinates, `X_null = Z_null Σ^(1/2)`. Each basis therefore loses exactly one
dimension. Raw pain, being one-dimensional, is spanned by its own relief axis
and has no null space; it is reported as having none rather than as decoding at
zero.

**Decoding and comparison.** Each basis was decoded pairwise, in full and after
projection, on identical rows, folds and permutations (2000 permutations; 1000
study-bootstrap resamples). Removing a dimension lowers the permutation floor as
well as the accuracy — a lower-dimensional discriminant fits shuffled arm
structure less easily — so full and projected results were compared as excess
over their own floors rather than as raw accuracy. The **drop** (excess full −
excess null) was tested as a paired, two-tailed permutation difference. The
**retained fraction** is excess null / excess full.

`ŵ` was fit in-sample (all rated observations, then applied to all
observations), so a held-out study's projection has seen that study's relief,
though never its intervention label. The train-only version is in §4.1.

**Random-direction control.** The retained fraction tracks residual dimensionality (1, 1, 8 and 44
dimensions → 7, −27, 71 and 95%), so it is open to the objection that a large
residual simply does not notice losing a direction. Within each basis, the
projection was repeated 200 times with `ŵ` replaced by a direction drawn uniformly
on the unit sphere of the same whitened space, and pairwise decoding repeated
after each removal. All directions were drawn before any decoding, because the
decoder re-seeds the random-number generator on each call.

Every residual in this comparison has the same dimensionality (*d* − 1), rows,
folds and arm structure, so all share a permutation floor and no permutation is
needed per draw. The dimension-fair retained fraction

```
retained vs random = (acc after removing ŵ − floor_null) / (mean acc after removing a random direction − floor_null)
```

shares its numerator with the retained fraction above and replaces the full-basis
denominator with a dimension-matched one (`floor_null` is that basis's null-space
floor). Agreement between the two indicates that the full-versus-null pattern is
not a dimensionality artifact. The rank of the `ŵ`-removed accuracy within the random
distribution is also reported but is weak by construction: different
one-dimensional residuals of a two-dimensional space differ widely in accuracy.

#### Results

The main figure, `fig_basis_randdir`, shows three bars per basis, each as
excess over its own permutation floor: the full model (± study-bootstrap SE),
the null space after removing that basis's relief axis (± SE), and the same
space after removing a random direction instead (mean of 200 directions,
± study-bootstrap SE of that mean; it shares the null-space floor). The
bootstrap draws are the same studies for every direction and for ŵ (each
decoder call reseeds and draws its bootstrap first; ŵ's SE here reproduces
§1.1's null-space SE exactly), so averaging across directions within a draw
gives the bootstrap distribution of the mean, paired with the null bar. An
earlier version whiskered this bar at the 2.5–97.5th percentiles *across
directions*. That is a spread, not a confidence interval: it says how much it
matters which direction is removed, and in a two-dimensional basis its lower
end is simply the directions lying close to ŵ. It is kept in the CSV
(`rand025`, `rand975`), not drawn.
Brackets mark significant paired drops from full to null space.

All five bases decoded intervention pairwise above their own floors (Table 1;
`fig_basis_randdir`, dark bars). NPS + SIIPS was the strongest
(0.616; excess +0.125, *p* = 0.001), followed by the ICs with products (+0.103,
*p* < 0.001), the ICs (+0.097, *p* = 0.001), raw pain (+0.093, *p* = 0.018) and
CPos + CNeg (+0.055, *p* = 0.043).

Removing each basis's own relief axis separated them sharply
(`fig_basis_randdir`, red bars; brackets mark the paired drop tests). The signature-based bases lost essentially
everything: NPS + SIIPS fell to +0.009 above its floor (*p* = 0.37), a drop of
0.117 that was itself significant (*p* = 0.005), and CPos + CNeg fell *below* its
floor (−0.015, *p* = 0.72; drop *p* = 0.035). The component bases did not: the ICs
retained +0.069 (*p* = 0.010), 71% of their full-model excess, with a drop that
did not reach significance (0.028, *p* = 0.053); the ICs with products retained
95% (drop 0.005, *p* = 0.38).

**Table 1.** Pairwise decoding, full model and null space (excess = accuracy −
own floor; drop *p* is the paired test).

| basis | dims | full acc | excess (*p*) | null acc | excess (*p*) | drop (*p*) | retained |
|---|---|---|---|---|---|---|---|
| raw pain | 1 → 0 | 0.580 | +0.093 (0.018) | — | no null space | — | — |
| NPS + SIIPS | 2 → 1 | 0.616 | +0.125 (0.001) | 0.502 | +0.009 (0.37) | 0.117 (0.005) | 7% |
| CPos + CNeg | 2 → 1 | 0.546 | +0.055 (0.043) | 0.477 | −0.015 (0.72) | 0.070 (0.035) | −27% |
| ICs | 9 → 8 | 0.573 | +0.097 (0.001) | 0.545 | +0.069 (0.010) | 0.028 (0.053) | 71% |
| ICs + products | 45 → 44 | 0.550 | +0.103 (< 0.001) | 0.545 | +0.098 (0.001) | 0.005 (0.38) | 95% |

Raw pain has no null space, which reframes its respectable full-model
performance (+0.093, comparable to the ICs): self-report decodes intervention to
the extent that interventions differ in how much relief they produce, and offers
nothing once that is removed. The same is very nearly true of the two-dimensional
signature bases.

The IC drop (0.028, bootstrap 95% CI 0.005–0.051; *p* = 0.053) is a failure to
reject in the pre-specified paired permutation test, not evidence of no loss —
the point estimate is a 29% reduction and its bootstrap interval excludes zero.
The two disagree because the permutation null is wider than the bootstrap
spread. What is established is that the IC null space
decodes on its own terms and that its loss is not demonstrably different from
zero. Because each basis loses one dimension, retained fraction also tracks
residual dimensionality; that objection is tested directly by the random-direction bars below.

**The relief axis, not the lost dimension, is what costs the signatures their
decoding.** Replacing the relief axis with a random direction of the same space
(`fig_basis_randdir`, blue bars) changed the retained fractions by at most six
percentage points:

| basis | dims | full | ŵ removed | random removed, mean [2.5–97.5] | retained ÷ full | retained ÷ random |
|---|---|---|---|---|---|---|
| NPS + SIIPS | 2 → 1 | 0.616 | 0.502 | 0.580 [0.464, 0.638] | 7% | 10% |
| CPos + CNeg | 2 → 1 | 0.546 | 0.477 | 0.536 [0.470, 0.573] | −28% | −34% |
| ICs | 9 → 8 | 0.573 | 0.545 | 0.569 [0.542, 0.588] | 71% | 74% |
| ICs + products | 45 → 44 | 0.550 | 0.545 | 0.550 [0.541, 0.557] | 95% | 95% |

Both retained columns here subtract the same null-space floor from every term,
so they differ only in the accuracy in the denominator. The "÷ full" column
therefore differs very slightly from Table 1's retained fraction, which
subtracts each run's own floor (CPos + CNeg −28% here, −27% there; ≤ 0.7
points for every basis).

The decisive comparison is the signature basis: a random one-dimensional
residual of NPS + SIIPS decoded at 0.580, close to the full 0.616 and well above
its null-space floor of 0.493, so one-dimensional residuals are not inherently
uninformative. The collapse to 0.502 is specific to removing the relief axis.

With study-bootstrap uncertainty (excess over the shared null floor, 95% CI =
±1.96 SE; difference = ŵ removed − mean random removed, paired SE):

| basis | ŵ removed | random removed (mean) | difference | spread across directions [2.5–97.5] | rank *p* |
|---|---|---|---|---|---|
| NPS + SIIPS | +0.009 [−0.027, 0.045] | +0.087 [0.053, 0.121] | −0.078 [−0.114, −0.041] | [−0.029, 0.145] | 0.24 |
| CPos + CNeg | −0.015 [−0.054, 0.024] | +0.044 [0.016, 0.072] | −0.059 [−0.102, −0.016] | [−0.023, 0.081] | 0.13 |
| ICs | +0.069 [0.030, 0.108] | +0.093 [0.056, 0.130] | −0.024 [−0.046, −0.002] | [0.066, 0.113] | 0.07 |
| ICs + products | +0.098 [0.058, 0.137] | +0.103 [0.065, 0.142] | −0.006 [−0.012, 0.001] | [0.094, 0.110] | 0.16 |

The mean random-direction removal is clearly above floor in every basis,
including NPS + SIIPS, whose spread across directions does reach below zero
(one-tailed *p* against the null space's 2,000 permutation accuracies, which
share its floor, rows, folds and dimensionality: NPS + SIIPS 0.0005, CPos + CNeg
0.029, ICs 0.001, ICs + products 0.0005; CSV `p_random_vs_floor`; these are the
stars on the blue bars). The test is conservative: those draws are the null
distribution of one decoder, and a mean over 200 directions varies less under
the null.
That lower tail is the directions lying near ŵ: sweeping the removed direction
through 180° of the whitened NPS–SIIPS plane in 2° steps
(`fig_basis_randdir_nps_siips_angle`, `basis_randdir_nps_siips_angle.csv`) gives
excess from −0.038 (26°) to +0.146 (122°); ŵ sits at 38°, and 13% of
directions are as costly as ŵ or costlier. In a two-dimensional space
"removing a random direction" sometimes means removing ŵ's neighbourhood, so
the spread is wide by construction.

Removing the relief axis cost more than removing a typical direction in every
basis — three to seven times the mean random cost where defined, with paired
bootstrap intervals excluding zero for the signatures and the ICs. It was not,
however, the single costliest direction: in the rank test ŵ sat inside each
basis's random distribution (*p* = 0.07–0.24, two-tailed). An earlier version
of this paragraph said "costliest single direction"; that was wrong. The IC
result agrees with §1.4 (relief is the dominant direction of intervention
difference in component space) and is not in tension with the IC null space
retaining significant decoding; both hold.

---

### 1.2 Per-intervention pairwise decoding

#### Methods

The IC row of §1.1, disaggregated: each intervention's accuracy is the mean
balanced accuracy over the seven pairs that include it, tested against its own
permutation distribution. Read from the same run as §1.1, not a second decode.

#### Results

Overall IC pairwise accuracy was 0.573 against a floor of 0.476 (*p* = 0.001;
`fig_decode_pairwise_loso`). Five of eight interventions were decodable at
*p* < 0.05 (one-tailed permutation; all five survive Benjamini–Hochberg
correction across the eight, *q* ≤ 0.038), and Remifentanil showed a trend
(*p* = 0.052; marked (*) in the figure).

| intervention | acc (95% CI) | floor | *p* | *q* |
|---|---|---|---|---|
| Controllability | 0.658 (0.590–0.726) | 0.471 | 0.005 | 0.012 |
| Placebo-conditioned | 0.593 (0.564–0.621) | 0.485 | 0.001 | 0.008 |
| Placebo | 0.590 (0.547–0.633) | 0.482 | 0.004 | 0.012 |
| Cognitive | 0.589 (0.548–0.630) | 0.481 | 0.008 | 0.015 |
| Conditioning | 0.576 (0.522–0.630) | 0.477 | 0.024 | 0.038 |
| Remifentanil | 0.564 (0.499–0.629) | 0.471 | 0.052 | 0.069 |
| Social | 0.532 (0.504–0.560) | 0.470 | 0.14 | 0.16 |
| Mindfulness | 0.483 (0.413–0.554) | 0.471 | 0.43 | 0.43 |

Controllability was the most distinctive intervention. Mindfulness was not
distinguishable from the others on average, and Social was not significant.
Remifentanil was marginal; with three studies and 65 observations its null is
wide (95th percentile 0.565).

### 1.3 Pairwise discriminability matrix

#### Methods

The 28 pairwise accuracies arranged as a symmetric 8 × 8 matrix. There is no
single multiclass decision rule, so cell (*i*, *j*) is the accuracy of separating
*i* from *j*: high is distinguishable, low is confusable. The diagonal is
undefined (no decoder separates a class from itself; the within-class noise floor
is provided by the RSA in §3.1). A version with classes ordered by hierarchical
clustering is also shown. No values are printed on the image; they are in
`decode_pairwise_pairs.csv`.

#### Results

Ten of 28 pairs were decodable at *p* < 0.05, four after Benjamini–Hochberg
correction across the 28 (*q* = 0.045) (`fig_decode_pairwise_matrix`). The
most separable all involved Controllability — versus Conditioning (0.719),
Placebo-conditioned (0.699) and Placebo (0.696), all *p* ≤ 0.007 — together with
Cognitive versus Conditioning (0.677, *p* = 0.006). Placebo and
Placebo-conditioned were among the least separable pairs (0.520, *p* = 0.33), as
expected for two variants of the same intervention.

Several pairs involving Mindfulness fell well *below* their floors (versus
Remifentanil 0.312, versus Conditioning 0.381; floors ≈ 0.47). Below-floor
accuracy under LOSO is not negative information about the interventions: it
arises when a class's held-out study differs systematically from its training
studies, so that the boundary learned from the others is reversed for the one
held out. With three Mindfulness studies these cells describe heterogeneity
between Mindfulness studies and should not be read as evidence about
Mindfulness itself.

### 1.4 How the components map onto the relief axis and the null space

#### Methods

The geometry of §1.1's IC row — whitening, the relief axis `ŵ`, the projection —
was examined one component at a time. Two properties of the construction
constrain what can be asked of it.

*The null space has no privileged components.* It is eight-dimensional and any
orthonormal basis of it is equivalent, so "which component lies in the null
space" is not well posed. It is characterised instead by what was removed (the
relief axis) and by what intervention information remains.

*On-axis differentiation is the same for every component.* The projection is
rank one, so each component's on-axis part is one scalar signal multiplied by a
component-specific constant; Cohen's *d* is scale-invariant, so on-axis
differentiation is numerically identical for all components (*d* = 0.452) and is
reported once, for the axis.

**Loading on the relief axis.** Each component's contribution was quantified as
its **pooled within-study Pearson correlation with relief**: each study's mean
was subtracted from both the component score and relief, and a single
correlation was computed over all 1736 rated observations. This is not an
average of per-study correlations: it weights each study by its size and its
within-study variance, and is the correlation of the residuals after removing
study fixed effects — the same within-study logic as the mixed model that
defines `ŵ`. Demeaning by arm instead of study changes it negligibly (*r* = 0.997
across components). The fitted weight vector was not used because `ŵ`
lives in the whitened space and is a backward model (a filter): a component can
receive a large weight for suppressing shared noise while carrying no relief
signal itself. The classical forward quantities — the Haufe pattern Σ`ŵ` and the
structure coefficient corr(component, fitted score) — agree with each other and
with the within-study correlation (*r* = 0.999), so all three order the
components identically. The within-study correlation was chosen because only it
admits a usable null: under permutation the refitted axis is an arbitrary
direction in nine dimensions, every component correlates about 0.5 with an
arbitrary projection of all nine, and the null of the structure coefficient spans
roughly ±0.6. The null permuted relief **within each study-arm** (5000
permutations), which destroys the subject-level coupling while preserving study
structure, arm means and sample sizes. This departs from the between-arm scheme
deliberately: relief is a subject-level continuous measure, not a class label, so
permuting it within an arm creates no impossible design, and it is the matched
null for a within-study axis. Because arm means are held fixed, the test is of
subject-level coupling within arms. Two-tailed *p* =
2 × min(*P*(null ≥ observed), *P*(null ≤ observed)), with the +1 correction.

This test treats subjects as the unit. As a check with studies as the unit,
per-study correlations (36 studies with *n* > 3) were Fisher-transformed and
combined in a DerSimonian–Laird random-effects meta-analysis. It agreed for
eight of nine components — insula, ACC, motor, thalamus, vmPFC–amygdala and PAG
loaded (*p* = 0.0006–0.039), superior parietal and visual did not — and moved
default-mode from *p* = 0.028 to 0.052, the component already flagged as
correction-sensitive. Under it the *null space only* category remains empty.

**Differentiation before and after projection.** This statistic uses effect
sizes on the component *scores*, not decoding accuracies. For component *j* and
intervention pair (*a*, *b*), *d_ab* = (mean_a − mean_b) / pooled within-class
SD. Each class *k* then gets one value, the mean of its seven pairwise *d*
oriented with *k* first (*d_kb* for every *b* ≠ *k*): positive means class *k*
scores higher on that component than the other classes on average. The eight
class values sum to zero exactly, because every pair contributes +*d_ab* to *a*
and −*d_ab* to *b*. If within-class SDs were equal, class *k*'s value would be
(8/7) × (its mean − the mean of the eight class means) / SD: a standardised
position of each class along the component. The statistic is the spread of
those eight positions, their root-mean-square (equivalently their SD, since
they are centred).

It was computed twice with the same formula: on the original scores
(*Diff_full*) and on the projected scores (*Diff_null*), where the pooled SD is
also recomputed on the projected data. **No *d* compares before with after;**
the before/after comparison is the difference *Diff_full* − *Diff_null*. Each was
tested against a between-arm permutation of class labels (5000), each component
against its own null. The difference was tested by applying the *same* label
shuffle to both versions in each replicate and recomputing the difference,
giving a paired two-tailed null.

Because each component has its own null — the nulls differ with reliability —
raw *Diff_null* values are not comparable across components; expressed as excess
over each component's own null mean, ACC and motor sit at +0.22 and +0.20 and
every other component at +0.08 or less. *d* is reported as a descriptive
complement; the figures use the Shapley values below.

This is an effect size, not a decoder output, but it is close to what the
decoders read: per intervention pair, a component's *d* matches the pairwise
discriminant's forward (Haufe) pattern at median *r* = 0.999 across components
before projection and 0.996 after. It measures what a component *carries* and is
not penalised for information it shares with other components.

**What null-space decoding needs: leaving one component out.** For each
component *j*, the §1.1 pipeline was rerun on the other eight: standardise,
whiten, refit the relief axis in those eight, project it out, and decode the
resulting seven-dimensional null space pairwise (LOSO, between-arm permutation,
2000 permutations, 1000 study-bootstrap resamples). The importance of *j* is the
**drop in above-floor accuracy** relative to the all-component run,
excess(all nine) − excess(without *j*), where excess = accuracy − that run's own
permutation floor; positive means decoding is worse without *j*. The
all-component run reproduces §1.1's IC null-space result exactly (0.545). The
same was done without projection, for the full space.

The component is removed *before* the projection. The projected data have rank 8
in 9 columns, so any eight of their columns span the same space; dropping a
column after projection removes no information, and every component would score
zero.

All runs share seed, rows, permutation count and bootstrap count, so permutation
replicate *r* is the same between-arm label shuffle in every run (verified by a
per-shuffle fingerprint) and bootstrap draw *b* resamples the same studies. Each
drop was therefore tested paired — two-tailed, against the same drop recomputed
within each permutation replicate — with a paired bootstrap standard error.

Leaving a component out measures its **unique** contribution: a component whose
information the others duplicate scores near zero however much it carries. The
two measures therefore answer different questions — what a component carries
(*d*) and what decoding cannot do without (leave-one-out) — and are reported
together. To check that leave-one-out was not simply ranking components by how
unique they are, each component's redundancy was measured as the R² of its
prediction from the other eight (total, and between arm means).

**Each component's share of decoding: Shapley values (the measure in the
figures).** *d* credits a component with everything it carries, so information
shared by several components is counted once for each; leaving one out credits
only what no other component carries, so shared information is credited to no
one. The Shapley value is the standard resolution: a component's marginal
contribution, averaged over every subset of the other components, so that
shared information is divided among the components that carry it and unique
information goes entirely to its owner.

For every non-empty subset *S* of the nine components (511 subsets) the §1.1
pipeline was run on *S* alone. In the full space, intervention was decoded
pairwise from *S*. In the null space, *S* was standardised and whitened, the
relief axis refit within *S* by the same mixed model, projected out, and the
residual decoded. The value of a subset, *v*(*S*), is its excess over its own
permutation floor; *v* = 0 for the empty set, and for one-component subsets in
the null space, which have no null space. Component *j*'s Shapley value is

*φ_j* = Σ over subsets *S* not containing *j* of
|*S*|! (9 − |*S*| − 1)! / 9! × [*v*(*S* ∪ {*j*}) − *v*(*S*)],

and the nine values sum exactly to *v*(all nine components), so each can be
expressed as a **share** of that space's decoding signal. The all-component run
reproduces §1.1 exactly (0.573 full, 0.545 null).

Every subset was decoded on the same rows with the same seed, permutation count
(1000) and bootstrap count (1000), so permutation replicate *r* is the same
between-arm label shuffle in all 511 subsets (verified by fingerprint) and
bootstrap draw *b* resamples the same studies. Because *φ_j* is a fixed weighted
sum of subset values, recomputing that sum within each permutation replicate
gives its paired two-tailed null, and within each bootstrap draw its standard
error. Error bars on shares are SE(*φ_j*) divided by the observed total. The
alternative — the bootstrap SE of the share itself — is dominated by the
variability of the denominator (null-space total 0.069 ± 0.020), which inflates
every share in resamples where the total approaches zero, and was not used.

**Classification.** Components were partitioned by crossing two tests at
α = 0.05: whether the component loads on the relief axis (two-tailed), and
whether its null-space Shapley value is significantly positive. This gives
*relief axis + null space*, *relief axis only*, *null space only* and *neither*.
**The partition is uncorrected across 18 tests and is descriptive**; it was
checked under within-family and joint Benjamini–Hochberg correction.

Error bars are a within-arm subject bootstrap (1000) with the geometry held fixed.
Each random block (relief permutation, relief bootstrap, class permutation,
differentiation bootstrap) has its own seed, so no block's size affects another's
*p*-values.

#### Results

**The relief axis is distributed.** Seven of nine components loaded significantly
on it (`fig_ic_readout_axis`, panel A): insula (*r* = −0.099, *p* = 0.0004),
anterior cingulate (−0.096, *p* = 0.0004), motor (+0.088, *p* = 0.0004), thalamus
(−0.086, *p* = 0.002), vmPFC–amygdala (+0.076, *p* = 0.002), periaqueductal grey
(−0.075, *p* = 0.002) and default-mode (+0.053, *p* = 0.028). Superior parietal
(+0.043, *p* = 0.12) and visual (+0.025, *p* = 0.53) did not. With relief signed
positive, the significant loadings divide into a descending set — insula,
cingulate, thalamus, PAG, which decrease as relief increases — and an ascending
set (motor, vmPFC–amygdala, default-mode). That the axis draws on most of the
component set is itself why an eight-dimensional null space remains: removing a
single distributed direction leaves most of the space intact.

**In the null space, motor carries half of the decoding signal**
(`fig_ic_nullspace_map`, y-axis; shares in the supplementary
`fig_ic_shapley`). Its Shapley share of null-space decoding was 51%
(*φ* = 0.035 ± 0.006, *p* = 0.002), followed by anterior cingulate (26%,
*p* = 0.020), vmPFC–amygdala (22%, *p* = 0.13) and PAG (14%, *p* = 0.10); insula,
superior parietal and visual each contributed 2–4%, and default-mode (−5%) and
thalamus (−15%) were negative — adding them made null-space decoding worse on
average. Motor's share survived correction (within-family *q* = 0.018, joint
*q* = 0.006); anterior cingulate's survived joint correction across all 18 tests
(*q* = 0.045) but not within-family correction (*q* = 0.090).

**The full space is shared out differently.** There anterior cingulate held the
largest share (33%, *p* = 0.026, *q* = 0.23), followed by vmPFC–amygdala (18%),
insula (17%), superior parietal (14%) and motor (12%), with no share surviving
correction. Motor's share rose from 12% of the full-space signal to 51%
of the null-space signal: its contribution to telling interventions apart is
largely masked while the relief axis is present and becomes the dominant one
once relief is removed.

**Table 2a.** Shapley shares of pairwise decoding (φ in units of above-floor
accuracy; shares sum to 100% within each space; *p* = paired permutation).

| component | full: φ (share) | *p* | null: φ (share) | *p* | category |
|---|---|---|---|---|---|
| IC8 motor | +0.012 (12%) | 0.31 | **+0.035 (51%)** | **0.002** | relief axis + null space |
| IC7 ACC | +0.032 (33%) | 0.026 | +0.018 (26%) | 0.020 | relief axis + null space* |
| IC9 vmPFC–amygdala | +0.018 (18%) | 0.13 | +0.016 (22%) | 0.13 | relief axis only |
| IC1 PAG | +0.003 (3%) | 0.77 | +0.010 (14%) | 0.10 | relief axis only |
| IC3 insula | +0.017 (17%) | 0.45 | +0.002 (2%) | 0.92 | relief axis only |
| IC2 sup. parietal | +0.014 (14%) | 0.34 | +0.003 (4%) | 0.87 | neither |
| IC5 visual | +0.003 (3%) | 0.71 | +0.002 (2%) | 0.85 | neither |
| IC4 default-mode | +0.005 (5%) | 0.66 | −0.004 (−5%) | 0.73 | relief axis only† |
| IC6 thalamus | −0.005 (−6%) | 0.75 | −0.011 (−15%) | 0.29 | relief axis only |
| total | +0.097 (100%) | | +0.070 (100%) | | |

\* *relief axis only* under within-family correction (*q* = 0.090); survives joint correction (*q* = 0.045). † *neither* under joint correction.

The Shapley values sit between the two bounding measures, as they should:
anterior cingulate, which leave-one-out credited with little because others
duplicate its information, recovers a quarter of the null-space signal; motor,
which both measures rank highly, remains the dominant contributor.

**Intervention information survives on two components (descriptive, *d*).** After projection,
anterior cingulate (*Diff_null* = 0.385, *p* = 0.002) and motor (0.381,
*p* = 0.002) still differentiated interventions, at +0.22 and +0.20 above their
own null means against +0.08 or less for every other component; vmPFC–amygdala was marginal
(0.226, *p* = 0.045) and did not survive correction. Insula, which had the
largest relief loading and differentiated interventions before projection (0.397,
*p* = 0.032), retained 67% and was no longer significant (0.264, *p* = 0.16).

**Table 2b.** Descriptive: intervention differentiation (*d*) before and after removing the relief axis.

| component | *r* with relief (*p*) | Diff full (*p*) | Diff null (*p*) | change *p* | retained | category |
|---|---|---|---|---|---|---|
| IC3 insula | −0.099 (0.0004) | 0.397 (0.032) | 0.264 (0.16) | 0.11 | 67% | relief axis only |
| IC7 ACC | −0.096 (0.0004) | 0.513 (0.0008) | 0.385 (0.002) | 0.14 | 75% | both |
| IC8 motor | +0.088 (0.0004) | 0.232 (0.15) | 0.381 (0.002) | 0.011 | 164% | both |
| IC6 thalamus | −0.086 (0.002) | 0.280 (0.35) | 0.142 (0.65) | 0.074 | 51% | relief axis only |
| IC9 vmPFC–amygdala | +0.076 (0.002) | 0.215 (0.070) | 0.226 (0.045) | 0.61 | 105% | both* |
| IC1 PAG | −0.075 (0.002) | 0.184 (0.39) | 0.157 (0.18) | 0.93 | 85% | relief axis only |
| IC4 default-mode | +0.053 (0.028) | 0.260 (0.062) | 0.195 (0.27) | 0.093 | 75% | relief axis only* |
| IC2 sup. parietal | +0.043 (0.12) | 0.253 (0.030) | 0.224 (0.29) | 0.012 | 88% | neither |
| IC5 visual | +0.025 (0.53) | 0.217 (0.009) | 0.192 (0.079) | 0.009 | 89% | neither |

\* changes category under correction: vmPFC–amygdala becomes *relief axis only*
(within-family and joint BH); default-mode becomes *neither* (joint BH only).

**No component contributes to null-space decoding without also loading on the
relief axis** (`fig_ic_nullspace_map`). This held for the Shapley values and for
*d*, under every correction scheme, and with studies rather than subjects as the
inferential unit for the relief loadings. The intervention information that survives removal of the
relief axis is therefore not carried by components orthogonal to relief, but by
components on the relief axis that carry more than it: the dissociation between
intervention identity and relief magnitude is additional information within
shared components, not anatomical segregation into separate systems.

**Motor cortex is revealed by the projection.** It loaded on the relief axis as
strongly as any component yet did not differentiate interventions before
projection (*Diff_full* = 0.232, *p* = 0.15); afterwards it was the
joint-strongest differentiator (0.381, *p* = 0.002), an increase that was itself
significant (*p* = 0.011). Its intervention signal was masked by covariation with
relief rather than dependent on it. Insula is the converse — the largest
contributor to the relief axis and the component whose intervention signal does
not survive its removal — and anterior cingulate is substantial on both counts.

**The conservative bound: decoding cannot do without motor** (leave one
component out; `fig_ic_nullspace_loco`, reservoir §4.6). Leaving motor out reduced null-space
decoding by 0.031, 45% of the null space's above-floor signal (*p* = 0.0045;
within-family *q* = 0.041, joint *q* = 0.012). No other removal reached
significance:

| component | *d* null (*p*) | drop, full space (*p*) | drop, null space (*p*) | drop as % of null excess | R² from the other eight (between arms) |
|---|---|---|---|---|---|
| IC8 motor | 0.381 (0.002) | +0.004 (0.65) | **+0.031 (0.0045)** | 45% | 0.58 |
| IC7 ACC | 0.385 (0.002) | +0.005 (0.59) | +0.013 (0.12) | 19% | **0.83** |
| IC9 vmPFC–amygdala | 0.226 (0.045) | +0.005 (0.50) | +0.011 (0.30) | 16% | 0.59 |
| IC1 PAG | 0.157 (0.18) | +0.005 (0.42) | +0.005 (0.41) | 7% | 0.56 |
| IC3 insula | 0.264 (0.16) | +0.008 (0.60) | −0.000 (1.00) | 0% | 0.64 |
| IC5 visual | 0.192 (0.079) | −0.005 (0.39) | −0.003 (0.69) | −4% | 0.53 |
| IC2 sup. parietal | 0.224 (0.29) | −0.002 (0.85) | −0.006 (0.61) | −8% | 0.49 |
| IC4 default-mode | 0.195 (0.27) | −0.007 (0.37) | −0.009 (0.29) | −14% | 0.47 |
| IC6 thalamus | 0.142 (0.65) | −0.008 (0.46) | −0.015 (0.13) | −22% | 0.63 |

The two measures broadly agree (Spearman 0.73 across components), and
leave-one-out did not simply reward unique components: redundancy did not predict
a smaller drop (Spearman between uniqueness and drop −0.42 between arms, −0.07
total). They disagree informatively on anterior cingulate, which carries the most
null-space information by *d* but is the most redundant component — 83% of its
between-arm variance is predictable from the other eight — so decoding loses
little without it. Motor is the one component that both carries the information
and cannot be replaced.

**In the full space no single component is necessary.** No removal reduced
full-space decoding significantly (all *p* ≥ 0.37): with the relief axis present,
intervention information is shared across components. Motor's pattern across the
two spaces repeats the *d* result from a second direction — removing it costs the
full space nothing (+0.004) but costs the null space nearly half its signal.

Superior parietal and visual fall into *neither*. That is a failure to reject,
not evidence of absence; the visual component also has very low arm-level
reliability (ICC = 0.02), so its position should not be interpreted. The nine
*Diff_null* values obey one linear constraint (the projected data have rank 8 in
9 columns) and are a profile rather than nine independent findings.

---

## 2. Control analyses

### 2a Multiclass (eight-way) decoding

#### Methods

Each basis of §1.1 was also decoded eight-way, in full and after projection
(1000 between-arm permutations), from the same run. Per-class recall and the
confusion matrix (rows true, columns predicted) are shown for the ICs and for the
ICs with products.

Eight class means cannot be separated in fewer than seven dimensions, so one- and
two-dimensional bases are capped near their floors here regardless of content.
Only the ICs and the ICs with products clear this constraint in both full and
projected forms, and only their rows are interpreted. Eight-way decoding is
therefore reported as a *capability* of a representational space — whether it
has room to separate all eight interventions at once — not as a comparison of how
much each basis knows, for which §1.1 is the appropriate analysis.

#### Results

Only the two component bases exceeded their floors (`fig_basis_compare_multiclass`):
the ICs at 0.163 (floor 0.119, *p* = 0.026) and the ICs with products at 0.177
(floor 0.124, *p* = 0.005). Raw pain (0.128, *p* = 0.38), NPS + SIIPS (0.122,
*p* = 0.45) and CPos + CNeg (0.139, *p* = 0.26) did not — the expected consequence
of separating eight class means with one or two dimensions, not a measure of
their content (NPS + SIIPS was the best basis pairwise).

**Eight-way IC decoding survived removal of the relief axis unchanged** (null
space 0.169, *p* = 0.010; change −0.006, *p* = 0.57;
`fig_basis_nullspace_excess_multiclass`), as did the ICs with products
(*p* = 0.006; change *p* = 0.84). The capacity of the component space to separate
all eight interventions at once is not carried by relief. This contrasts with
the pairwise IC loss of 29% (§1.1): pairwise decoding can lean on a single good
direction, and relief is one, whereas eight-way discrimination needs several
dimensions of structure, which deleting one direction barely affects.

Per intervention (`fig_decode_bygroup_loso`; floors 0.088–0.160), only
Controllability was recalled above its own threshold (0.509, floor 0.154,
*p* = 0.004), with Placebo-conditioned marginal (0.198, *p* = 0.052). After
projection Placebo-conditioned also cleared its floor (0.246, *p* = 0.017). With
products, Controllability alone did (0.311, *p* = 0.011). The eight-way omnibus is
therefore driven substantially by Controllability (`fig_decode_confusion_loso`).

The IC omnibus is marginal rather than fragile: leaving out one study at a time
moves it between 0.146 and 0.175 against a floor near 0.119. Adding the 36
products did not improve it reliably (difference *p* = 0.41) and lowered mean
component reliability (ICC 0.078 → 0.054); AIC favoured products in 23 of 28
pairwise comparisons but BIC in none, and cross-validation agreed with BIC.

---

### 2b Relief-matched decoding across bases

#### Methods

The behavioural counterpart of §1.1. Instead of projecting the *neural* relief
axis out of each basis, subjects were matched on the relief they *reported*:
observations were divided into seven equal-count relief bands, and every pairwise
comparison was made within a band, so that above-floor decoding cannot reflect
one intervention simply producing more relief than another. This was run for
NPS + SIIPS, CPos + CNeg, the ICs and the ICs with products; raw pain was
excluded, since decoding relief after matching on it is circular.

Relief-matched decoders train on about a seventh of the data, so each basis was
compared with an **N-matched** control: all subjects, with each training set
thinned at random to the per-band size, averaged over ten draws. Geometry
(standardisation, whitening) was fit on training studies only; decoding was
pairwise and LOSO on the 1736 rated observations (36 studies). Each condition was
tested against its own between-arm permutation floor (1000 permutations), with
study-bootstrap standard errors (1000 resamples). The relief-matched minus
N-matched difference was tested paired: within a basis both conditions see the
same label shuffle on each replicate, so the difference was recomputed per
replicate (two-tailed), with a shared-bootstrap standard error and, as a check,
a signed-rank test across the 28 pairs.

#### Results

Matching on reported relief cost no basis anything detectable beyond the loss of
training data (`fig_basis_reliefmatched`):

| basis | dims | N-matched: excess (*p*) | relief-matched: excess (*p*) | difference (paired *p*) |
|---|---|---|---|---|
| NPS + SIIPS | 2 | +0.119 (0.001) | +0.097 (0.010) | −0.023 (0.43) |
| CPos + CNeg | 2 | +0.058 (0.013) | +0.041 (0.080) | −0.017 (0.51) |
| ICs | 9 | +0.066 (0.005) | +0.063 (0.018) | −0.004 (0.88) |
| ICs + products | 45 | +0.049 (0.014) | +0.020 (0.24) | −0.029 (0.21) |

The ICs lost essentially nothing (−0.004). NPS + SIIPS still decoded intervention
well above its floor after matching (+0.097, *p* = 0.010) — in contrast with §1.1,
where removing its *neural* relief axis left nothing. The two manipulations
remove different things: matching equalises the relief subjects *reported*, while
the projection removes the direction in brain space that tracks relief. That NPS +
SIIPS survives the first and not the second says that its intervention
information lies along the neural relief axis but is not reducible to differences
in reported relief — interventions can differ in signature response at matched
ratings. The ICs with products did not survive matching (*p* = 0.24), plausibly
because banded training sets are small for a 45-dimensional discriminant; their
difference from the N-matched control was not significant (*p* = 0.21).

---

## 3. Representational similarity and the separation split

### Methods

**3.1 RSA.** An 8 × 8 dissimilarity matrix of squared Mahalanobis distances
between intervention means, computed on two disjoint, equal-size random halves of
each class (32 subjects per class per half) so that the diagonal — within-class,
across-half distance — is a sampling-noise floor matched to the off-diagonal.
Averaged over 500 random splits; the test is whether between-class distance
exceeds within-class distance, against a label-permutation null and a
signed-rank test across classes. Because intervention is confounded with study,
this is descriptive.

**3.2 Separation split (Test 1).** For every pair of class means in whitened
space, the difference vector Δ was split into an on-axis part, *a* = (ŵᵀΔ)², and
a null-space part, *b* = ‖Δ − (ŵᵀΔ)ŵ‖². Null-space separation was tested against
a label-permutation null (2000). Note that *b*/(*a* + *b*) > 0.5 is not evidence
of enrichment — under isotropy it equals (*k* − 1)/*k* = 0.889 — so the
per-dimension ratio *r* = [*b*/(*k* − 1)]/*a* is compared with its isotropic value
of 1. Uncertainty by study bootstrap (1000).

### Results

**3.1.** Interventions occupied reliably distinct neural locations
(`fig_rsa_rdm`): mean between-class distance 1.847 against a within-class floor of
0.705 (gap 1.142; permutation *p* = 0.002, signed-rank across classes
*p* = 0.004).

**3.2.** Separation between interventions in the null space far exceeded label
noise (mean *b* = 0.921 against a permutation mean of 0.157, *p* < 0.001) — the
soft claim holds. It was not enriched per dimension: the per-dimension ratio was
*r* = 0.27 [0.18, 1.25] against an isotropic value of 1 (*p* = 0.99), so each
null-space dimension carries about a quarter of the separation that the single
relief dimension does. This is the same picture as §1.1's random-direction control from the opposite
direction: relief is the single most important direction of difference between
interventions, and the remaining eight dimensions together still carry more
separation (b = 220% of *a*) than it does.

Pairs varied widely. Controllability versus Placebo differed entirely in the null
space (*a* ≈ 0, *f* = 1.00, angle 89.9°), as did Placebo-conditioned versus Social
(*f* = 1.00); Conditioning versus Placebo differed mainly along the relief axis
(*f* = 0.13, angle 20.9°).

---

## 4. Supporting analyses (reservoir)

Kept because each answers a question a reviewer is likely to ask. They are not
part of the main argument; each is reported with how much weight it can bear.

### 4.1 Train-only null space

**Methods.** The §1.1 IC geometry — standardisation, whitening, `ŵ` — refit on
the training folds only, so no held-out study contributes to its own projection.
Pairwise (28 targets) and one-versus-rest (8 targets), 2-class balanced accuracy;
labels permuted across subjects (for pairwise decoding the subject-level floor
has come out *higher* than the arm-level one, so this is not the lenient
direction). Comparisons at matched dimensionality: random 1-D directions
(`rand1`) and random 8-D subspaces (`randk1`).

**Results.** The in-sample result of §1.1 holds without leakage:

| features | dims | pairwise (*p*) | one-vs-rest (*p*) |
|---|---|---|---|
| full | 9 | 0.560 (0.002) | 0.558 (0.002) |
| readout | 1 | 0.551 (0.004) | 0.560 (0.002) |
| null | 8 | 0.537 (0.006) | 0.538 (0.002) |
| best 1-D discriminant in the null space | 1 | 0.531 (0.012) | 0.541 (0.002) |
| floor | | 0.501 | 0.501 |

Pairwise, the readout axis outperformed random one-dimensional directions
(+0.036, *p* = 0.045) — the train-only counterpart of §1.1's finding that relief
is the costliest direction — whereas the null space was not distinguishable from
random eight-dimensional subspaces (*p* = 0.20). The null space carries
intervention information; it is not a privileged subspace.

### 4.2 Component × intervention maps

**Methods.** (a) Each pair decoded from one component alone — one-dimensional,
so no cell is advantaged by dimensionality — aggregated to each class's seven
pairs, against each cell's own between-arm floor (2000 permutations). (b) Signed
Cohen's *d* per component and class, positive meaning the class scores higher;
signed *d* equals the Haufe pattern and the structure coefficient here
(*r* = 0.999) and is used instead of discriminant weights, which are filters.
Correction over the 72-cell grid by Benjamini–Hochberg (primary) and studentised
maximum-statistic family-wise error.

**Results.** (a) No cell of the decoding map survived BH; one survived FWER —
anterior cingulate × Remifentanil (0.699; `fig_per_ic_by_class`). (b) In the
pattern map three cells survived BH (`fig_ic_pattern_by_class`): anterior
cingulate × Remifentanil (*d* = −1.13), visual × Remifentanil (+0.53) and
vmPFC–amygdala × Placebo (−0.37); the first two also survived FWER. The robust
cell is ACC × Remifentanil: the opioid lowers the NPS-aligned cingulate signal,
in the direction expected. Visual × Remifentanil should not be interpreted — the
visual component has the lowest reliability of any (ICC = 0.020), and a strong
effect on an unreliable component is more plausibly an acquisition difference
between the Remifentanil studies.

### 4.3 Eight-way decoding from one dimension

**Methods.** Eight-way decoding from the full space, the readout axis alone and
the null space alone, against random 1-D and 8-D controls; train-only geometry,
subject-level permutation.

**Results.** The readout axis alone decoded at chance (0.126, floor 0.125,
*p* = 0.49) — below a random one-dimensional direction (0.153) — while the full
space (0.194) and null space (0.185) decoded well. **This is a dimensionality
artifact, not a null result:** eight class means cannot be separated along a
line. The same readout axis is significant in every two-class analysis (§2b,
§4.1). Retained as the clearest demonstration of why the main analysis is
pairwise.

### 4.4 Component specificity

**Methods.** Per component, arm-level reliability (ICC) against intervention
differentiation (RMS *d*), each against its own null, with the participation
ratio across classes as a specificity index (1 = one intervention, 8 = all
equally; null ≈ 5.3). Two-tailed: a "common factor" requires class means
significantly *tighter* than chance, not merely a failure to separate them.

**Results.** All nine components were reliable above their nulls (ICC
0.020–0.149, all *p* ≤ 0.0014; `fig_ic_reliability`). Four differentiated
interventions (`fig_ic_specificity`): anterior cingulate (*p* < 0.001), visual
(0.004), superior parietal (0.015) and insula (0.016). **None was a common
factor**: no component's class means were tighter than chance. The remaining
five are undetermined — their consistency across interventions is absence of
evidence for difference, not evidence of sameness, which would require an
equivalence test (not run). No component's participation ratio differed from its
null except default-mode (3.45, *p* = 0.036, i.e. more focal; driven by
Remifentanil).

### 4.5 Predisposition in the within-subject crossover studies — provisional

**Methods.** In the five crossover studies (current IDs 2, 4, 6, 8, 15), the same
subject appears in two arms on the same scanner, so study, scanner and person
cancel. A mixture model trained with the crossover study held out was applied to
both arms; the question is whether a subject's loading on an intervention in the
off arm predicts their loading on it in the on arm. Per-study Pearson *r*,
pooled by fixed-effect meta-analysis.

**Results.** Pooled *r* = +0.29 [0.14, 0.43], *p* = 0.0003, but heterogeneous
(Cochran's *Q* = 8.7, df = 4, *p* = 0.07; *I*² = 54%). Two studies carried it
(study 6, *r* = +0.41, *p* = 0.002; study 8, *r* = +0.56, *p* = 0.002); studies 2
and 4 were near zero.

**Do not cite yet.** Studies 2 and 4 are precisely the two Remifentanil
crossovers, whose subject alignment across arms has not been verified — and
misaligned pairs would produce exactly a near-zero correlation. Excluding them
gives *r* = +0.39 [0.22, 0.53], but that exclusion is post hoc. Resolve the
alignment first.

---

### 4.6 Leave one component out — the conservative bound

**Methods.** As described in §1.4: each component removed before the projection,
the geometry rebuilt from the other eight, and the drop in above-floor pairwise
accuracy tested paired against the all-component run (2000 permutations, 1000
bootstrap resamples).

**Results.** Only motor's removal reduced null-space decoding (+0.031, 45% of the
null-space excess, *p* = 0.0045, surviving correction); no single removal reduced
full-space decoding (all *p* ≥ 0.37). Because it credits only information no
other component carries, this is a lower bound on each component's contribution;
§1.4's Shapley values split shared information instead.

---

### 4.7 Relief-matched decoding, ICs only — superseded by §2b

Kept for the eight-way version (a) and for the readout and null-space
conditions in (b); the N-matched and relief-matched IC conditions in (b) are
§2b's ICs row.

#### Methods

These analyses ask whether interventions remain decodable when matched on the
relief subjects actually reported. They complement the null-space projection,
which removes the *neural* relief axis, by matching on the *behavioural* one.
Both require a relief rating, so they use the 1736 rated observations from 36
studies.

**(a) Eight-way within relief bands.** Observations were binned into seven
equal-count relief bands and intervention decoded eight-way within each band
(classes with fewer than five observations in a band excluded there), LOSO,
uniform priors, 500 permutations. *This analysis permutes labels across subjects
within each band rather than between arms*, because bands cut across arms. For
eight-way decoding the subject-level floor has been lower than the arm-level one
(0.092 vs 0.118), so its *p*-values may be optimistic; §2b is the
relief-matched result to cite.

**(b) Pairwise, with an N-matched control.** All 28 pairs decoded under five
conditions on identical folds, with standardisation, whitening and `ŵ` fit on
training studies only:

| condition | what it is |
|---|---|
| full | all nine components, all observations |
| full_strat | the same, with every comparison made within one relief band |
| full_nmatch | full, with training sets subsampled to full_strat's per-band size (10 draws) |
| null | the eight directions orthogonal to the fold's relief axis |
| readout | position along the fold's relief axis alone |

full_strat trains on about a seventh of the data, so its proper comparison is
full_nmatch, not full. Between-arm permutation (500), separately per condition;
condition differences by paired signed-rank across the 28 pairs. (Accuracies
differ slightly from §1.1 because the geometry here is refit within each fold
and the sample is the rated subset.)

#### Results

**(a).** Eight-way decoding within relief bands exceeded its floor overall
(0.154 vs 0.118, *p* = 0.014; `fig_test0_byband_loso`), with two of seven bands
individually significant (bands 3 and 5, *p* = 0.050 and 0.010). Per
intervention only Conditioning exceeded its floor (0.259 vs 0.129, *p* = 0.012;
`fig_test0_bygroup_loso`). Given the subject-level null these are best read as
supportive, not decisive.

**(b).** Every condition decoded above its own floor (`fig_test02_pairwise_nmatch`):

| condition | dims | accuracy | 95% CI (studies) | floor | *p* |
|---|---|---|---|---|---|
| full | 9 | 0.560 | [0.532, 0.596] | 0.468 | 0.008 |
| full_nmatch | 9 | 0.526 | — | 0.458 | 0.004 |
| full_strat | 9 | 0.530 | [0.495, 0.562] | 0.465 | 0.018 |
| null | 8 | 0.537 | [0.498, 0.577] | 0.468 | 0.008 |
| readout | 1 | 0.551 | [0.509, 0.601] | 0.492 | 0.038 |

**Matching on actual relief cost nothing once sample size was matched:**
full_strat versus full_nmatch differed by +0.004 (*p* = 0.89). The apparent loss
relative to full (−0.031, *p* = 0.065) is a sample-size effect. Intervention
identity is therefore not carried by differences in how much relief the
interventions produced, the behavioural counterpart of §1.1's null-space result.
In this train-only analysis the null space (−0.024 versus full, *p* = 0.11) and
the readout axis alone (−0.010, *p* = 0.80) were each not demonstrably worse
than the full space.

---

## Limitations

1. **Study and intervention are confounded.** LOSO removes per-scanner
   fingerprints but not what different studies of the same intervention share
   without it being the intervention's mechanism. All between-intervention
   results, including the null space, are subject to this.
2. **The relief axis is statistical, not anatomical.** `ŵ` is the direction in
   component space that best predicts reported relief within studies; removing it
   removes what is linearly predictable of relief, not a specified circuit.
3. **The §1.1 projection is fit in-sample.** The train-only version (§4.1) agrees.
4. **The component classification (§1.4) is uncorrected.** Under correction
   motor remains in *relief axis + null space* under every scheme; ACC's
   null-space share survives joint correction across all 18 tests (*q* = 0.045)
   but not within-family correction (*q* = 0.090). The empty *null space only* cell holds under every scheme and
   every per-component measure (Shapley, *d*), but was not itself tested
   against chance.
5. **The IC drop in §1.1 (0.028, 95% CI 0.005–0.051; paired permutation *p* = 0.053) is a failure to reject**, not evidence
   that removing relief costs nothing; its point estimate is a 29% loss.
6. **Eight-way IC decoding is marginal** (*p* = 0.026; leave-one-study-out range
   0.146–0.175) and largely driven by Controllability.
7. **Three Mindfulness studies** produce strongly below-floor pairwise
   accuracies, indicating heterogeneity within that class.
8. **Permutation schemes differ in two places** (§4.7(a), §4.1), as stated there.
9. **One ICA solution.** K = 10 components are not nested across solutions; the
   component-level results describe this decomposition.

---

## Figure and file index

All under `outputs/`. Section numbers match `run_displays.m`.

| § | figure | data |
|---|---|---|
| 0 | `ica/fig_ic_reliability` | `ica/ic_reliability.csv` |
| 1.1 | **`decode/fig_basis_randdir`** (full model / null space / random direction removed, per basis); supplementary: `fig_basis_compare`, `fig_basis_compare_excess`, `fig_basis_nullspace_null`, `fig_basis_nullspace_excess` | `decode/basis_nullspace.csv`, `decode/basis_randdir.csv` |
| 1.2 | **`decode/fig_decode_pairwise_loso`** | `decode/decode_pairwise_pairs.csv` |
| 1.3 | **`decode/fig_decode_pairwise_matrix`**, `…_clustered` | `decode/decode_pairwise_pairs.csv` |
| 1.4 | **`ica/fig_ic_nullspace_map`** (\|relief *r*\| vs null-space Shapley value); supplementary: `ica/fig_ic_shapley` (Shapley shares, full vs null) | `ica/ic_shapley.csv`, `ica/ic_nullspace.csv` |
| 2a | **`decode/fig_decode_bygroup_loso`**, **`fig_decode_confusion_loso`**; `…_icprod`, `fig_basis_compare_multiclass`, `…_excess`, `fig_basis_nullspace_excess_multiclass` | `decode/decode_bygroup_loso.csv`, `…_icprod.csv`, `decode/basis_nullspace.csv` |
| 2b | **`decode/fig_basis_reliefmatched`** | `decode/basis_reliefmatched.csv` |
| 3.1 | `rsa/fig_rsa_rdm` | `rsa/rsa_rdm.csv` |
| 3.2 | `test1/fig_test1_ab_overall`, `fig_test1_ab_bygroup` | — |
| 4.1 | `test2/fig_test2_dimfair_pairwise`, `…_onevsrest` | `test2/test2_dimfair_*.csv` |
| 4.2 | `peric/fig_per_ic_by_class`, `fig_ic_pattern_by_class` | `peric/*.csv` |
| 4.3 | `test2/fig_test2_acc_overall_loso` | `test2/test2_R_loso.mat` |
| 4.4 | `ica/fig_ic_specificity` | `ica/ic_specificity.csv` |
| 4.5 | `predisposition/fig_predisposition_both` | — |
| 4.6 | `ica/fig_ic_nullspace_loco` (leave one component out) | `ica/ic_nullspace_loco.csv` |
| 4.7 | `test0/fig_test0_byband_loso`, `fig_test0_bygroup_loso`; `test2/fig_test02_pairwise`, `fig_test02_pairwise_nmatch` | `test0/test0_bygroup_loso.csv`, `test2/test02_pairwise_bypair.csv` |

Bold = main figure panels (§1) and control panels (§2).

---

# Part II — Paper text

Concise Methods and Results for the manuscript, built on the author's draft.
Figure mapping assumed: Fig. 6a = §1.1, 6b = §1.2, 6c = §1.3, 6d = §1.4;
Extended Data Fig. 4a = §2a, 4b = §2b. Every number here is from Part I.

## Methods

**Decoding analyses in the full space.** We decoded intervention class from
five feature sets: (a) reported pain relief; (b) the NPS and SIIPS pain
signatures; (c) the CPos and CNeg axes defined on the mean contrast; (d) scores on
the nine retained independent components (ICs); and (e) the IC scores together
with their 36 pairwise products. For each of the 28 pairs of interventions we
trained a two-class linear discriminant (LDA; pooled within-class covariance,
with a 10⁻⁶ ridge for numerical stability). To prevent unequal class sizes from
driving performance, we used uniform priors and scored balanced accuracy (the
mean of the two class recalls). Cross-validation was leave-one-study-out (LOSO):
in each of 37 folds a whole study was held out and the decoder trained on the
remaining 36 studies (36 folds for reported pain, available in 36 studies), with
features z-scored using the mean and SD of the training studies, recomputed in
every fold. Because most studies contain a single intervention, predictions were
pooled across folds before computing each pair's balanced accuracy (Fig. 6c); an
intervention's accuracy is the mean of its seven pairwise accuracies (Fig. 6b).
Each feature set was tested against its own permutation null (2000
permutations), in which intervention labels were shuffled between study arms so
that all subjects in an arm keep one shared label; results are reported as
accuracy above this permutation floor, with study-bootstrap standard errors
(1000 resamples).

**Decoding analyses in the null space.** To construct the analgesic null space of
each feature set, we first whitened it: features were standardized and
transformed by Σ^(−½), where Σ is the covariance of the residuals after removing
each intervention × study cell mean, so that within-cell noise is spherical. We
then estimated the relief axis ŵ as the unit-normalized fixed-effect weights of a
linear mixed model predicting reported relief from the whitened features, with a
random intercept for study. The null space is the residual after removing each
subject's projection onto this axis, Z_null = Z − (Zŵ)ŵᵀ, which was returned to
the original coordinates and decoded as above. Each null space has one dimension
fewer than its full space; reported pain, being one-dimensional, has none.
Null-space decoding was tested against its own permutation floor, and the drop
from the full space by a paired permutation test in which both used identical
label shuffles (arm-level, 2000 permutations; Fig. 6a). Because ŵ was estimated
on all subjects, we confirmed the IC result with a version in which
standardization, whitening and ŵ were refit within each training fold (Extended
Data).

To test whether any loss of decoding reflected removing the relief axis
specifically, rather than simply losing one dimension, we repeated the
projection within each feature set with ŵ replaced by 200 directions drawn
uniformly on the unit sphere of the same whitened space. These residuals have
exactly the dimensionality of the null space and share its permutation floor,
but are orthogonal to an arbitrary direction rather than to the relief axis
(Fig. 6a). We report the mean accuracy over directions, with standard errors
from the same study resamples as the null space, so that the difference between
the two is a paired bootstrap estimate, and the rank of the relief-axis result
among the 200 directions.

**Relief loadings and Shapley values of ICs.** For each IC we computed two
quantities. Its loading on the relief axis was the pooled within-study Pearson
correlation between component score and relief: each study's mean was
subtracted from both, and a single correlation computed across all subjects.
Its significance was assessed against 5000 permutations in which relief ratings
were shuffled among subjects within each arm, preserving study structure and arm
means. Its contribution to null-space decoding was quantified by its Shapley value.
The null-space decoding pipeline was rerun on each of the 511 non-empty subsets
of the nine ICs, the value v(S) of a subset being its decoding accuracy above its
own permutation floor; each IC's Shapley value is its marginal
contribution, v(S ∪ {IC}) − v(S), averaged over all subsets of the remaining
ICs. Information shared by several ICs is thereby divided among them rather than
double-counted or discarded, and the nine values sum to the null space's total
decoding signal, so each can be expressed as a share of that total. Because
all subsets used identical label shuffles and bootstrap resamples, applying the
same calculation within each replicate gave paired p-values (1000 permutations)
and standard errors (1000 resamples) (Fig. 6d).

**Control analyses.** For multiclass decoding (Extended Data Fig. 4a) we used a
single pseudo-linear discriminant with uniform priors over the eight classes,
LOSO, with accuracy computed within each held-out study and averaged across
studies, and arm-level permutation tests (1000 permutations). Eight class means
cannot be separated in fewer than seven dimensions, so feature sets with one or
two dimensions are expected to remain at their floors; this analysis tests the
capacity of the IC space rather than comparing feature sets.

Relief-matched decoding (Extended Data Fig. 4b) asked whether interventions
remain decodable among subjects who reported the same relief. Subjects with a
relief rating (1736 subjects, 36 studies) were divided into seven equal-count
relief bands and every pairwise comparison was made within a band, for each
neural feature set (reported pain was excluded, as decoding it after matching on
it would be circular). Because each band contains roughly a seventh of the data,
each feature set was compared with an N-matched control in which training sets
were randomly thinned to the per-band size (10 draws). Standardization and
whitening were fit within training folds, both conditions were tested against
arm-level permutation floors (1000 permutations), and their difference by
paired permutation.

**Statistics.** All tests are permutation tests, which have no degrees of
freedom; the number of permutations is reported instead. Intervention labels
were always shuffled between study arms (every subject in an arm keeps one
shared label), except for relief loadings, where relief was shuffled among
subjects within each arm. Decoding against the permutation floor was tested
one-tailed (accuracy greater than the floor); all differences (full versus null
space, relief-matched versus N-matched) and Shapley values were tested
two-tailed, using paired permutations in which both quantities were computed
from identical label shuffles. Effect sizes are reported as balanced accuracy
above the permutation floor, Pearson *r* or Shapley value *φ*, each with a 95%
confidence interval computed as ±1.96 standard errors: bootstrap standard errors
for pairwise decoding and Shapley values (1000 resamples of whole studies) and
for relief loadings (1000 resamples of subjects within arms), and the standard
error of the mean across held-out studies for eight-way decoding. *P* values are exact permutation *P* values; the smallest attainable
value is 1/(*N* + 1) for one-tailed and 2/(*N* + 1) for two-tailed tests with *N*
permutations. Where a family of tests is reported, *q* is the
Benjamini–Hochberg false discovery rate across that family. Results with
0.05 ≤ *P* < 0.1 are described as trends and marked (*) in figures.

## Results

**Pairwise decoding.** All five feature sets decoded intervention above their
permutation floors (Fig. 6a; one-tailed permutation tests, 2,000 permutations
each): reported pain relief, balanced accuracy 0.580, 0.093 above floor (95% CI
0.046 to 0.141), *P* = 0.018; NPS + SIIPS, 0.616, 0.125 above floor (0.077 to
0.174), *P* = 0.001; CPos + CNeg, 0.546, 0.055 (0.015 to 0.094), *P* = 0.044;
ICs, 0.573, 0.097 (0.059 to 0.135), *P* = 0.001; ICs with products, 0.550, 0.103
(0.063 to 0.142), *P* = 0.0005.

Removing each feature set's own relief axis separated them (Fig. 6a). NPS +
SIIPS fell to 0.009 above floor (−0.027 to 0.045; *P* = 0.37, one-tailed
permutation test), a drop of 0.117 (0.073 to 0.161; *P* = 0.005, two-tailed
paired permutation test, 2,000 permutations), and CPos + CNeg fell below its
floor (−0.015; −0.054 to 0.024; *P* = 0.72), a drop of 0.070 (0.025 to 0.115;
*P* = 0.035, two-tailed paired permutation test). The ICs retained 0.069 above
floor (0.030 to 0.108; *P* = 0.010, one-tailed permutation test), 71% of their
full-space signal; their drop of 0.028 (0.005 to 0.051) did not reach
significance in the paired permutation test (*P* = 0.053, two-tailed), although
its bootstrap interval excluded zero. The ICs with products retained 0.098 above
floor (0.058 to 0.137; *P* = 0.001), 95% of their signal (drop 0.005, −0.001 to
0.011; *P* = 0.38, two-tailed paired permutation test). Reported pain, being
one-dimensional, has no null space. The loss was specific to the relief axis:
removing a random direction of the same space instead left NPS + SIIPS at 0.087
above floor (mean of 200 directions; 95% CI 0.053 to 0.121; *P* = 0.0005,
one-tailed permutation test, 2,000 permutations), 0.078 more than
removing the relief axis (0.041 to 0.114; paired study bootstrap), although the
relief axis was not an outlier among individual directions (rank *P* = 0.24,
two-tailed, 200 directions); and the fraction of signal retained, computed against random-direction removal
rather than the full model, changed by at most six percentage points (10%, −34%,
74% and 95%, against 7%, −27%, 71% and 95%; descriptive comparison).

Five of eight interventions were pairwise-decodable from the ICs and a sixth
showed a trend (Fig. 6b; one-tailed permutation tests, 2,000 permutations; *q*
across the eight interventions): Controllability, balanced accuracy 0.658 (95% CI 0.590 to 0.726;
floor 0.471), *P* = 0.005, *q* = 0.012; Placebo-conditioned, 0.593 (0.564 to
0.621), *P* = 0.001, *q* = 0.008; Placebo, 0.590 (0.547 to 0.633), *P* = 0.004,
*q* = 0.012; Cognitive, 0.589 (0.548 to 0.630), *P* = 0.008, *q* = 0.015; and
Conditioning, 0.576 (0.522 to 0.630), *P* = 0.024, *q* = 0.038; Remifentanil
showed a trend (0.564, 0.499 to 0.629; *P* = 0.052, *q* = 0.069). Social (0.532,
0.504 to 0.560; *P* = 0.14) and Mindfulness (0.483, 0.413 to 0.554; *P* = 0.43)
were not decodable. Of the
28 pairs, 10 were decodable at *P* < 0.05 and 4 survived correction (*q* = 0.045;
one-tailed permutation tests, 2,000 permutations; Fig. 6c): Conditioning versus
Controllability (0.719, *P* = 0.005), Controllability versus
Placebo-conditioned (0.699, *P* = 0.005), Controllability versus Placebo
(0.696, *P* = 0.007) and Cognitive versus Conditioning (0.677, *P* = 0.007). The
two placebo classes could not be told apart (0.520, floor 0.489; *P* = 0.33).

**Components.** Seven of nine ICs loaded on the relief axis (pooled within-study
Pearson correlation, *r*(1,699); two-tailed within-arm permutation tests, 5,000
permutations; Fig. 6d). Loadings decreased with relief for insula
(*r* = −0.099, 95% CI −0.142 to −0.055; *P* = 0.0004), ACC (−0.096, −0.145 to
−0.046; *P* = 0.0004), thalamus (−0.086, −0.133 to −0.038; *P* = 0.002) and PAG
(−0.075, −0.121 to −0.030; *P* = 0.002), and increased for motor cortex (0.088,
0.044 to 0.132; *P* = 0.0004), vmPFC–amygdala (0.076, 0.032 to 0.120;
*P* = 0.002) and default-mode network (0.053, 0.007 to 0.098; *P* = 0.028);
superior parietal (0.043, −0.005 to 0.090; *P* = 0.12) and visual (0.025, −0.021
to 0.071; *P* = 0.53) components did not load.

Of the null space's total decoding signal (0.070 above floor), motor cortex
accounted for 51% (Shapley value *φ* = 0.035, 95% CI 0.024 to 0.047; *P* = 0.002,
two-tailed paired permutation test, 1,000 permutations; *q* = 0.018 across the
nine components) and ACC for 26% (*φ* = 0.018, 0.008 to 0.028; *P* = 0.020;
*q* = 0.090). No component contributed to null-space decoding without
also loading on the relief axis.

**Controls.** In eight-way decoding (chance 0.125; one-tailed permutation tests,
1,000 permutations; Extended Data Fig. 4a), only the IC feature sets exceeded
their floors: ICs, accuracy 0.163, 0.044 above floor (95% CI 0.010 to 0.077),
*P* = 0.026; ICs with products, 0.177, 0.053 (0.028 to 0.079), *P* = 0.005;
NPS + SIIPS, 0.122, 0.001 (−0.039 to 0.041), *P* = 0.45. IC decoding was
unchanged by removing the relief axis (null space 0.169, 0.050 above floor,
0.009 to 0.092, *P* = 0.010; change −0.006, *P* = 0.57, two-tailed paired
permutation test). Matching subjects on reported relief cost no feature set more
than the accompanying loss of training data (Extended Data Fig. 4b;
relief-matched minus N-matched, two-tailed paired permutation tests, 1,000
permutations): ICs −0.004 (95% CI −0.030 to 0.023; *P* = 0.88), NPS + SIIPS
−0.023 (−0.049 to 0.004; *P* = 0.43), CPos + CNeg −0.017 (−0.049 to 0.014;
*P* = 0.51), ICs with products −0.029 (−0.072 to 0.014; *P* = 0.21). After
matching, NPS + SIIPS (0.097 above floor, 0.054 to 0.139; *P* = 0.010) and the
ICs (0.063, 0.028 to 0.098; *P* = 0.018) still decoded intervention (one-tailed
permutation tests).
