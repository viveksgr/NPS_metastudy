# Component decomposition of the analgesia contrast — Methods and Results

This document has two parts.

- **Part I — Detailed record.** Everything that was done and why, at full
  length, in the order of `run_ica.m`, including the choices that were
  reconsidered and the analyses that failed. This is the working record, not
  manuscript prose.
- **Part II — Paper text.** Concise Methods and Results for the manuscript,
  checked against Part I. Starts at the end of this file.

**Figure mapping.** Fig. A a = schematic (no analysis); A b = §A1; A c = §A2;
A d = §A3; A e = §A4. Fig. B a = §B1 backbone; B b = §B1 per-class minis;
B c, B d = §B2; B e = §B2b or §B2c. Extended Data a = §S1; b = §S11 left panel; c = §S11 right
panel. Every number in Part II is from Part I.

Numbers are from the full-resolution run of the reorganised `run_ica.m`
(2026-10-10) at 5000 permutations / 1000 bootstraps. **Several files in
`outputs/` were stale before that run** — `ica_class_profiles_tests.csv` and
`ica_coupling_backbone.csv` still held a K = 18 / K = 20 solution. `outputs/` is
keyed by function name, not by solution, so a figure from a different K sits
there looking current. If a file disagrees with a number here, check its IC
labels: a stale one names components that are not in the current `IC_NAMES`.

Figure names refer to files in `outputs/` (index at the end of Part I).

---

# Part I — Detailed record

## Summary

- **Ten components, nine reported, six of which separate the interventions.**
  A one-way ANOVA on the 43 arm means distinguishes the eight classes for
  ACC, superior parietal, DLPFC, visual, vmPFC-amygdala and insula — and the
  same six survive BH correction, so the descriptive screen and the corrected
  test agree.
- **The components split cleanly into two spatial camps, and that split
  predicts nearly everything else.** Each component's map correlates with the
  grand-mean low-minus-high-pain contrast (`rContrast`); across the nine, that
  single number predicts the pain beta at *r* = −0.90, the NPS correlation at
  −0.95 and the SIIPS correlation at −0.96.
- **The components are not redundant, and they are not two super-components
  either.** The largest IC–IC score correlation is 0.38 (9% shared variance),
  far below the 0.6–0.7 a split component would show. Within-camp pairs average
  *r* = +0.013 and cross-camp pairs −0.045, so the spatial split is close to
  independent of the subject-level covariance — it adds information rather than
  restating it.
- **Interventions differ in the ORGANISATION of their coupling
  reconfiguration, not in which edges move.** PR_eig — how many independent
  modes an arm's coupling change spans — differs across classes
  (*F*(7,35) = 3.32, *p* = .0082, permutation *p* = .0084, ICC = 0.30).
  Remifentanil and Mindfulness reconfigure through ~2.6 modes, Social and
  Placebo through ~4.2.
- **No single connection carries it.** PR_edge is flat (*F* = 0.61, *p* = .745),
  and the per-edge model finds 0 of 36 edges after correction. The two cohere:
  this is a weak, distributed, coordinated effect, which is exactly what PR_eig
  exists to detect and what an edge-by-edge test cannot see.
- **Clustering is real but modest, and only ACC has a class effect that an arm
  bootstrap separates from zero.** Design effects per component run 1.9 to 6.5;
  the class ICC excludes zero for ACC alone (0.53 [0.27, 0.65]), which is the
  honest scale of what 43 arms can pin down.
- **The PR_eig result leans on Placebo.** Dropping any single arm leaves it at
  *p* ≤ .021; dropping the Placebo class takes it to *p* = .074. Report that.

---

## General methods

### Data and units

The 1758 subjects come from 43 acquisitions ("arms") in 37 studies. One arm
(Control, *n* = 22) has imaging but no behavioural ratings, so analyses
involving pain use 1736 subjects in 42 arms.

**Study is nearly confounded with intervention** — 34 of 37 studies contribute
a single arm — which determines the analysis unit throughout. Where a question
is *between* classes, the unit is the **arm**, unweighted: an arm is one
acquisition regardless of whether it scanned 10 or 461 subjects. Where a
question is *within* a cluster (how two components co-vary, how a component
tracks pain), subject-level data is used with study or arm centering.

Subject-level models are not available here even when they look tempting. At
ICC ≈ 2% with 43 clusters the clustering is not estimable: REML drives the
variance component to the zero boundary, df reverts to ~1758, and *p* inflates
by orders of magnitude. `(1|StudyID)` on arm-level data is degenerate for the
same reason — 83% of studies contribute one arm, so the study effect and the
residual are not separately identifiable, and the over-parameterised model
*inflates* the fixed effect rather than guarding it.

### Features

Per-subject contrast maps (low-pain minus high-pain, so positive = relief) were
averaged within atlas regions. Regions were restricted to voxels imaged by at
least **95% of studies**, and regions keeping less than half their volume were
dropped, leaving **459 of 518 regions**. Coverage can only take k/37 values, so
95% is exactly "at most one study missing" and any cut in (94.6, 97.3] gives
the same voxel set.

### Decomposition

Spatial ICA (FastICA, symmetric approach, tanh contrast, seed 7) on the
1758 × 459 matrix:

> **X** (subjects × regions) ≈ **A** (subjects × K) · **S** (K × regions)

so each subject's contrast map is a weighted sum of K spatial maps, with that
subject's weights in their row of **A**. FastICA whitens the sources to unit
variance, so a **map value is in SDs across regions** (not a *z*-statistic — no
null, no *p*). The **loadings** carry the amplitude and are *z*-scored to give
the IC1..IC10 columns. The score is exactly the subject's regional values
averaged with the map as weights (*r* = 1.000 with `Xc·S(k,:)'`), and
equivalently the relative activation of the component's suprathreshold regions
(*r* ≈ 0.94), expressed relative to that subject's whole-brain mean. K = 10
captures 38.2% of the variance.

### Choosing K — state this honestly

Split the studies into disjoint halves, run ICA on each, match maps by
|spatial correlation|, and count components reproducing at |*r*| ≥ 0.8:

| K | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
|---|---|---|---|---|---|---|---|---|
| n reproducing | 4 | 4 | 5 | 4 | 5 | 8 | 10 | 11 |

**There is no plateau.** The criterion does not select a K in this range; it
rises monotonically from K = 14 onward. K = 10 is therefore an
**interpretability choice, not a reproducibility one**, and it has a price: at
K = 10 only 5 of 10 components clear |*r*| ≥ 0.8. Nine of ten clear the weaker
0.45 bar used for selection, so "nine reproducible components" is true at 0.45
and false at 0.80 — always report the threshold with the count.

The alternative, fitting K = 18 and reporting a subset, was abandoned because
at 18 the solution fragments into three hypothalamic and three visual pieces
that cannot be named, and only 4 of 18 distinguished the interventions.

### Selection

A component is kept when it reproduces at |spatial *r*| ≥ **0.45** between
disjoint halves of the **studies** (not of the subjects — a within-study split
asks only "does this reproduce across people?", which a scanner signature
passes). Reliability is correlation of **maps**, not scores: the halves contain
disjoint subjects, so there are no common scores to correlate. `abs()` is
load-bearing, since each half is an independent fit with arbitrary signs.

Between-study reliabilities: 0.42, 0.53, 0.65, 0.68, 0.72, 0.74, 0.77, 0.81,
0.88, 0.89. The cut at 0.45 keeps **9 of 10**, dropping only the component
labelled `noise`.

**The two largest gaps are nearly the same size** (0.42→0.53 is 0.113,
0.53→0.65 is 0.122), so this cut is less clean than it looks: a threshold in
(0.53, 0.65] would also drop `acc`. `acc` is kept because reliability is a
floor for "does this exist", not a ranking of interest — and because `acc` is
the second most signature-coupled component in the set (*r*(NPS) = 0.59).

### Sign convention

ICA fixes each component only up to sign. Maps are oriented so their **strong
values are positive** (`tailAsym`, the suprathreshold-mass asymmetry at 2 SD of
the *z*-scored map — the same centering and cut the figures draw). No
behavioural or contrast direction enters the orientation, so a component reads
as "these regions" and direction of effect lives in exactly one place: the
loading-to-behaviour relationship, reported separately.

Two components are **dual-valued** and have no all-positive orientation:

- **`acc`** (`tailAsym` 0.22): cingulate and mid-insula (a24pr bilateral, p24,
  MI_R) against left amygdala and posterior temporal (AMY_BL/La_L, PHT_L,
  TPOJ2_L).
- **`dlpfc`** (0.31): right frontoparietal control (PGs, a47r, PFm, 9-46v, IP1,
  all R) against bilateral sensorimotor and mid-cingulate (3b, 1, 2, 4, 6d, 5m,
  p24pr, 24dd).

Both labels name the heavier lobe. Every other component is genuinely
positive-going (no region below −2 SD at all, for seven of nine).

### rContrast — the organising variable

`rContrast` is the correlation, across the 459 regions, between a component's
map and the **grand-mean contrast** (the average low-minus-high-pain map over
all subjects — the data's own mean, not a template). Positive = the component's
regions go **up** in the average contrast. It is purely spatial, uses no
threshold and no *t*-statistics, and is invariant to the arbitrary per-map
offset. It orders the rows of every Figure A panel; **no test depends on it.**

---

## Figure A — what the components are

All four panels share the `rContrast` row order, so a component sits in the same
position in each.

### A1. Component maps

#### Methods

Each kept component's map, *z*-scored across regions and thresholded at
|*z*| ≥ 2, one representative slice per component.

Thresholding is **display only** — nothing is tested. Against a Gaussian map
(4.6% beyond |*z*| > 2) the observed 3.1–7.4% is unremarkable, but kurtosis runs
2.7 to 23 and |*z*| > 3 gives 2–15 regions of 459 against a Gaussian ~1.2. The
maps are **heavy-tailed rather than sparse**: a handful of regions much further
out than normal, with an unremarkable bulk. This is what FastICA optimises.

#### Results

Nine components, named `pag`, `sup par`, `insula`, `dmn`, `visual`, `thal`,
`acc`, `dlpfc`, `vmpfc-amg`. Reconstruction energy is remarkably flat — 11.8%
down to 8.6% — so there is no dominant mode; ICA does not order by variance the
way PCA does.

| component | energy | between-study reliability | rContrast | dual? |
|---|---|---|---|---|
| dmn | 10.6% | 0.77 | 3.49 | +0.318 | |
| dlpfc | 8.9% | 0.74 | 3.31 | +0.310 | **yes** (0.31) |
| vmpfc-amg | 8.7% | 0.68 | 2.75 | +0.223 | |
| visual | 10.3% | 0.89 | 1.89 | +0.013 | |
| sup par | 11.2% | 0.72 | 3.02 | −0.005 | |
| pag | 11.8% | 0.81 | 2.64 | −0.260 | |
| thal | 9.9% | 0.88 | 6.91 | −0.282 | |
| insula | 11.0% | 0.65 | 7.61 | −0.423 | |
| acc | 9.1% | 0.53 | 7.64 | −0.484 | **yes** (0.22) |

`visual` (+0.013) and `sup par` (−0.005) are **near-orthogonal to the
contrast**, so which camp they fall in is arbitrary. Sorting rather than
grouping places them either side of the separator, where that is visible.

### A2. Component × intervention class profile

#### Methods

Each cell is the mean over **all subjects in that class** of the loading divided
by its SD across subjects — an uncentered effect size against the component's
own zero, so each class stands on its own.

**Nothing is centered, and it cannot be.** Class differences *are* between-arm
differences, so arm- or study-centering would make every cell exactly zero.
That also means each cell carries everything distinguishing those acquisitions
— scanner, population, task — not the intervention alone. The arm-level test
does not fix that confound; nothing in this design can. It only stops the
confound being amplified by pseudo-replication.

**The test is a one-way ANOVA on the 43 arm means**, df = (7, 35), with no
random effect. So the *picture* is at subject resolution and the *star* at
acquisition resolution — a gap that matters, because the Placebo column of the
image is 69% one *n* = 461 arm, which the test weights as 1 of 8.

Columns are ordered by class mean NPS (arm-averaged), most negative first.

#### Results

Six of nine components distinguish the eight classes, and **the same six
survive BH correction** — the descriptive screen and the corrected test agree.

| component | *F*(7,35) | *p* | *q* |
|---|---|---|---|
| acc | 6.75 | 4.4 × 10⁻⁵ | .0004 |
| sup par | 3.58 | .0052 | .023 |
| dlpfc | 3.05 | .0129 | .030 |
| visual | 2.96 | .0151 | .030 |
| vmpfc-amg | 2.90 | .0167 | .030 |
| insula | 2.62 | .0278 | .042 |
| dmn | 2.22 | .056 | .072 |
| thal | 2.02 | .080 | .090 |
| pag | 1.46 | .214 | .214 |

Class mean NPS, the column order: Remifentanil −31.1, Conditioning −16.2,
Mindfulness −14.8, Social −4.7, Placebo_C −2.5, Cognitive −2.4, Placebo −1.4,
Control +5.3.

Ordering the rows by `rContrast` and the columns by NPS makes a diagonal
structure visible that the alphabetical version hid: under Remifentanil the
down-in-contrast components go down and the up-in-contrast ones up, fading to
near-zero by Placebo and Control. How often a component's class mean has the
sign its camp predicts: Mindfulness 9/9, Remifentanil, Conditioning, Social and
Cognitive 7/9, Control 6/9, Placebo and Placebo_C 5/9 (chance ≈ 4.5/9). So the
camp predicts direction where there is an effect to predict and decays to
chance where NPS barely moves.

**The two components that break the pattern most often are `sup par` (5 of 8
classes) and `visual` (4 of 8)** — precisely the two whose `rContrast` is
indistinguishable from zero. Components with a real camp follow it; components
without one do not.

**The ANOVA does not test that gradient.** It asks only whether the eight class
means differ, and is blind to their order. A claim about the left-to-right trend
would need a separate test.

### A3. Component–component score correlations

#### Methods

Correlation matrix of the subject loadings, study-centered. The *maps* are the
ICA sources, so `corr(maps')` is ≈ 0 by construction and carries no
information; the loadings are unconstrained, so this is the only place
redundancy could show up.

**Significance is tested over arms, not subjects.** Correlate the loadings
within each arm of at least 20 subjects, Fisher-*z*, then one-sample *t* of the
mean *z* against zero across the 34 arms (df = 33), BH across the 36 pairs.
Testing over 1758 subjects instead makes the critical |*r*| **0.047** and passes
29 of 36 — including a pair at *r* = −0.05. Non-significant pairs are **faded,
not blanked**: a non-significant *r* is still an estimate, and blanking would
assert it is zero.

#### Results

**Max |*r*| off-diagonal = 0.379**, far below the 0.6–0.7 at which a split
component sits — evidence that K = 10 is not over-factoring. 22 of 36 pairs
survive BH over arms.

| pair | *r* | *q* |
|---|---|---|
| visual – acc | −0.379 | 4.3 × 10⁻¹⁰ |
| insula – dlpfc | −0.291 | 3.2 × 10⁻⁹ |
| sup par – vmpfc-amg | −0.277 | 9.8 × 10⁻⁷ |
| thal – acc | +0.262 | 9.8 × 10⁻⁷ |
| sup par – visual | +0.258 | 2.4 × 10⁻⁶ |

**Robust to how significance is asked.** Three tests on the same 36 pairs:
arm-level *t* 22 significant, study-level *t* 20, within-study permutation 28.
Arm and study agree on 34/36 calls. Every disagreement sits at |*r*| = 0.06–0.13;
the top 15 pairs are significant under all three.

**Centering barely matters.** Study-centered vs uncentered correlate at
*r* = 0.988, max difference 0.056, ceiling 0.379 vs 0.360 — so the IC–IC
covariance is overwhelmingly *within*-study rather than driven by between-study
offsets. Six of the seven largest shifts involve `thal`, whose associations are
the ones with a meaningful between-study component.

**The matrix is not blocky, and that is a result.** Within-camp pairs average
*r* = +0.013 and cross-camp pairs −0.045. Had it been blocky, the `rContrast`
split would merely be re-describing the loading covariance and the nine
components would really be two. Its absence says the spatial split and the
subject-level covariance are near-independent descriptions, so the split adds
information. It also argues against the components being organised along a
single pain axis — which would produce exactly the blocky matrix.

This is not an artifact of the decomposition: FastICA constrains the *maps* to
be near-orthogonal over regions, but the loading covariance is
`S·Cov(regions)·S'` and nothing pushes it toward diagonal.

### A4. Pain prediction versus signature resemblance

#### Methods

**Left axis** — standardised beta for predicting **pain** (the outcome is
−analgesia) from a **joint** model of all nine components, so each beta is
adjusted for the other eight. Predictors and outcome are *z*-scored and
study-centered, which is algebraically the within/fixed-effects estimator
(identical to 37 study dummies). 1736 subjects.

**Right axis** — `corr(IC scores, each subject's NPS or SIIPS value)`, a
score-level quantity, **not** a map overlap. Arm-averaged Fisher-*z* over the 33
usable arms with ±SE across arms; pooling subjects would give an invisible and
dishonest SE of ~0.024.

**The two sets of bars are not comparable in width**, and the betas are
*adjusted* while the correlations are *marginal*. That asymmetry is the point of
the juxtaposition — the question is whether the components that predict pain are
simply the ones resembling the signatures.

#### Results

`rContrast` predicts all three quantities across the nine components:
pain beta *r* = **−0.896**, *r*(NPS) −0.946, *r*(SIIPS) −0.960.

**Treat the latter two as a consistency check, not a finding.** A subject's NPS
is approximately `Σₖ A(i,k)·(sₖ · w_NPS)`, so that correlation behaves much like
the map's spatial overlap with the NPS pattern — and the grand-mean analgesia
contrast is itself anti-aligned with NPS. The relation is largely mechanical.

**The pain beta is the one that is not.** It is a within-study behavioural
relationship, not a spatial overlap, and it still tracks the camp at −0.896.
Six of nine betas exceed 2 SE: vmpfc-amg (3.0 SE), dlpfc (2.8), pag (2.5), thal
(2.4), acc (2.4), insula (2.3). Magnitudes are small — |β| ≤ 0.072 — so this is
a consistent direction, not a strong effect.

| component | pain β (SE) | *r*(NPS) | *r*(SIIPS) |
|---|---|---|---|
| dmn | −0.010 (0.024) | −0.343 | −0.372 |
| dlpfc | −0.066 (0.024) | −0.212 | −0.190 |
| vmpfc-amg | −0.072 (0.024) | −0.197 | −0.088 (*p* = .071) |
| visual | +0.000 (0.024) | −0.251 | −0.113 |
| sup par | −0.025 (0.024) | −0.186 | −0.227 |
| pag | +0.057 (0.023) | +0.202 | +0.219 |
| thal | +0.059 (0.025) | +0.213 | +0.270 |
| insula | +0.056 (0.025) | **+0.632** | +0.159 |
| acc | +0.063 (0.026) | +0.585 | +0.374 |

`vmpfc-amg`–SIIPS is the one correlation not distinguishable from zero across
arms (*p* = .071) despite a pooled −0.165 that looks solid — the largest single
case where the arm-level estimator changes a conclusion rather than a decimal.
The largest shift from pooling is SIIPS–insula, 0.278 pooled vs 0.159
arm-averaged.

---

## Figure B — the coupling topology

**Coupling here is the correlation between component scores across subjects
within a study — co-expression, not temporal connectivity.** State that in the
caption; "coupling" will otherwise be read as the functional-connectivity kind.

### B1. Coupling graph and per-class reconfiguration

#### Methods

**Backbone**: coupling edges over all subjects, study-centered, significance by
permutation with **whole arms** shuffled (5000 permutations). With study nearly
confounded with intervention, a subject-level null is the wrong
exchangeability.

**Minis**: one per class, showing that class's coupling **minus the across-class
mean** (unweighted over the eight classes, so each class counts once). Every
edge above threshold is drawn solid — significant ones at full width, the rest
thinner and fainter — so a strong edge sits in the pattern it belongs to rather
than being hidden.

Note the figure necessarily mixes two centerings: **edges** are study-centered,
**node colours** are not, because node colour shows class differences in
expression, which study-centering would annihilate.

Nodes are placed by **metric-stress MDS** on *d* = √(2(1−*r*)), a true Euclidean
metric, so edge length and edge weight agree and anticorrelated components are
far apart rather than adjacent.

#### Results

21 of 36 backbone edges are shown (significant and |*r*| ≥ 0.10).

**The 2-D layout is not a faithful map and the caption must say so.** Classical
MDS places only **40% of squared distance in 2-D** (eigenvalues 22/18/16/12%),
and the metric-stress layout used here has Kruskal stress-1 = **0.31**, distance
fidelity *r* = **0.58**, closest pair 29% of the plot extent. The coupling
geometry is close to full-dimensional. Read the edges, not the distances.

Qualitatively, Cognitive, Placebo and Social each resolve to one strong edge on
a sparse background; Control and Mindfulness to a strong pair; Remifentanil is
dense but faint throughout. **That is a description, not a result** — it is the
"focal vs diffuse" intuition that PR_edge tests and that PR_edge rejects (B2).

### B2. Participation ratios — the main coupling result

#### Methods

For one arm, **C** is the 9 × 9 correlation among component loadings across its
subjects, and **Dev = C − C̄** is how that arm departs from the across-arm mean.
The participation ratio **PR = (Σd²)² / Σd⁴** counts how many things contribute:

- **PR_edge**, over the 36 edge deviations (range 1–36). Low = the
  reconfiguration is **focal**, a few edges move; high = **diffuse**.
- **PR_eig**, over the 9 eigenvalues of Dev (range 1–9). Low = **one coherent
  mode**, a single network-wide rearrangement; high = **several independent
  modes**.

**PR_eig is the one to report**, because it is invariant to the ICA basis:
rotate the components and every edge changes but the eigenvalues do not.
PR_edge is a claim about the particular components extracted.

Everything is at the **arm** level — 43 arms, each with its own matrix and
therefore its own PR, giving a real within-class error term. Pooling subjects to
one matrix per class gives 8 numbers, no replication, and a *different estimand*
(PR(mean) ≠ mean(PR); the two correlate only *r* = 0.57 across classes). Tested
by one-way ANOVA, df = (7, 35), with an arm-label permutation null.

No minimum arm size: arm size does not predict PR (*r* = −0.05 over 43 arms) and
the effect **strengthens** as noisy small arms are dropped (*F* 3.32 → 4.58
dropping the three smallest → 4.76 at *n* ≥ 20), which is how a real effect
behaves and a small-*n* artifact does not.

ICC = (*F*−1)/(*F*+n̄−1) is a transform of *F*, **not a second result**; a
negative value when *F* < 1 is normal.

#### Results

**PR_eig differs across classes; PR_edge does not.**

| | *F*(7,35) | *p* | permutation *p* | ICC |
|---|---|---|---|---|
| **PR_eig** | **3.32** | **.0082** | **.0084** | 0.30 |
| PR_edge | 0.61 | .745 | .757 | 0.00 |

PR_edge is not marginal but flat: across all 43 leave-one-arm-out refits its
*p* never falls below .40.

Class means (PR_eig, modes):

| class | arms | PR_eig | PR_edge |
|---|---|---|---|
| Remifentanil | 3 | 2.59 | 15.07 |
| Mindfulness | 4 | 2.68 | 15.14 |
| Cognitive | 7 | 3.22 | 13.28 |
| Placebo_C | 11 | 3.52 | 14.01 |
| Conditioning | 4 | 3.54 | 13.67 |
| Control | 3 | 4.05 | 14.40 |
| Social | 3 | 4.15 | 11.65 |
| Placebo | 8 | 4.27 | 13.29 |

So the two interventions with the clearest pharmacological and attentional
mechanisms reconfigure coupling through the **fewest independent modes**
(~2.6), while Placebo and Social are the most fragmented (~4.2).

**Robustness.** Leave-one-arm-out: PR_eig worst *p* = .021. Leave-one-class-out:
worst *p* = **.074, dropping Placebo** — so the result leans on Placebo being
distinctly fragmented. Every other class can be dropped and it survives. This
must be reported alongside the main *p*.

**Why PR_edge fails and PR_eig does not** is visible in the variance
decomposition. Comparing the true between-arm SD with the sampling noise SD:
PR_edge 1.84 vs 1.13 — noise wins, 63% of the observed spread is sampling —
while PR_eig is 0.20 vs 0.64, signal wins, 93%.

**Sensitivity.** A graph-Laplacian route gives nothing new: the only Laplacian
measures that work are the same PR statistic after a monotone reweighting
(*r* ≈ 0.92 with PR_eig), and the same measure spans *F* = 0.80 to 4.06 purely
according to how correlations are turned into non-negative weights. Two things
are worth citing from it: **taking |*r*| destroys the effect**, so the result
lives in the *signed* structure; and the **Fiedler value** — the canonical
spectral measure of modular splitting — is null under every weighting.

### B2b. Which component carries the dimensionality effect

#### Methods

Leave-one-component-out. For each of the nine components in turn, every arm's
deviation matrix was rebuilt from the remaining eight, reconfiguration
dimensionality recomputed, and the same one-way ANOVA over the 43 arms repeated,
with 2000 arm-label permutations per drop.

Removing a component takes Dev from 9 × 9 to 8 × 8, so the range of the measure
changes and some loss of *F* is expected from the lost dimension alone — common
to all nine drops. **The interpretable quantity is the ranking among the drops,
not the comparison with the full-set value.**

Two different quantities are reported, because reading one as the other is the
obvious error. *Importance* is how much the class effect degrades on removal.
*Participation* is how much of the reconfiguration a component is involved in at
all — its share of ‖Dev‖² and its mean absolute loading on each arm's leading
eigenvector.

**Resampling.** 2000 bootstrap replicates resampling **arms within class**,
preserving the number of arms per class. Each replicate rebuilds the across-arm
mean matrix, repeats all nine drops, and records both the resulting *p* and
which component came out most damaging. Per-arm correlation matrices are
computed once from the real subjects and only re-selected, so a replicate costs
almost nothing.

Arms rather than studies are resampled because three classes contain only three
arms each: an unrestricted study bootstrap leaves a class with fewer than two
arms — and the ANOVA undefined — in **60%** of replicates (1206 of 2000), and
the survivors are the subset that happened to retain the small classes. The arm
bootstrap discards none. The two agree on the answer (superior parietal most
damaging in 48% of study replicates and 46–50% of arm replicates, mean rank 2.3
in both), so the choice changes nothing; the study version is retained only as
the cross-check that established this.

**What the error bars are.** The percentile interval of the bootstrap
distribution of the plotted statistic, −log₁₀ *p*. A *p*-value is a statistic
and has a sampling distribution, which is what the bars show. It is **not a
confidence interval on a parameter** — there is no population −log₁₀ *p* for it
to cover — and an interval crossing the α line is not a test.

#### Results

| dropped | *F* | *p*(perm) | boot CI of −log₁₀*p* | most-damaging in | mean rank | share ‖Dev‖² |
|---|---|---|---|---|---|---|
| **sup par** | 1.43 | **.211** | [0.20, 4.70] | **46%** | 2.4 | 0.133 |
| visual | 2.13 | .071 | [0.49, 5.95] | 13% | 3.8 | 0.096 |
| thal | 2.12 | .066 | [0.56, 5.74] | 17% | 4.2 | 0.124 |
| acc | 2.48 | .038 | [0.58, 5.99] | 7% | 4.7 | 0.102 |
| insula | 2.65 | .036 | [0.74, 6.65] | 6% | 5.6 | 0.119 |
| pag | 2.73 | .027 | [0.66, 6.28] | 7% | 5.4 | 0.113 |
| dmn | 2.86 | .018 | [0.88, 6.24] | 1% | 5.9 | 0.096 |
| dlpfc | 3.15 | .011 | [1.04, 6.72] | 2% | 6.3 | 0.092 |
| vmpfc-amg | 3.56 | **.003** | [0.91, 7.46] | 1% | 6.8 | 0.126 |

*(full nine-component solution: F(7,35) = 3.32, p = .008)*

**Superior parietal carries the effect.** Removing it collapses the class
difference from *p* = .008 to *p* = .21. Removing visual or thalamus leaves it
at *p* ≈ .07. Three of nine drops lose significance; the remaining six leave it
intact.

**At the other end, one component is actively unhelpful.** Removing
vmPFC–amygdala makes the effect *stronger* than the full set (*p* = .003 vs
.008), so it contributes noise to the class contrast rather than signal.

**Participation and importance are different things** (Spearman ρ = +0.23
between participation share and the *p* a drop leaves behind). vmPFC–amygdala
has one of the highest participation shares (0.126) and the highest leading-
eigenvector loading after superior parietal, yet is the least important
component for the class effect. A component can be heavily involved in how
coupling reconfigures while contributing nothing to how that reconfiguration
*differs between interventions*.

**Any single leave-one-out p is unstable, and the bars show it.** The bootstrap
intervals are very wide — superior parietal spans −log₁₀ *p* from 0.20 to 4.70,
i.e. *p* from 0.6 to 2 × 10⁻⁵ — and they overlap almost completely across
components. A different set of acquisitions would have produced quite different
individual *p*-values.

**What is stable is the ranking.** Superior parietal was the most damaging drop
in **46%** of replicates with mean rank 2.4, against 17% for thalamus, 13% for
visual, and ≤ 7% for everything else (mean ranks 4.7–6.8). So the claim the data
support is *superior parietal is the single most likely carrier, by a clear
margin but not decisively* — not that it is established as the carrier. It is
also not a formal test: no *p*-value is attached to the argmax of nine dependent
statistics.

**Classes do not differ in which components participate.** Running the same
arm-level ANOVA on each component's participation share and leading-eigenvector
loading gives 0 of 9 significant after correction on either measure (omnibus
permutation *p* = .41 and .24). The intervention effect is in how many
independent modes the reconfiguration spans, not in which components are
involved in it.

**Participation itself does not differ across classes.** Both participation
measures are per-arm quantities, so each can be tested across the eight classes
exactly as dimensionality is. Neither gives anything:

| measure | uncorrected | BH q<.05 | permutation omnibus |
|---|---|---|---|
| share ‖Dev‖² | 1/9 (pag, p = .036) | **0/9** | **p = .43** |
| leading eigenvector \|loading\| | 2/9 (pag .035, thal .045) | **0/9** | **p = .15** |

With nine tests, 0.45 are expected at uncorrected *p* < .05, so one and two are
within noise. An omnibus is reported in addition to BH because the measures are
compositional — shares sum to one within an arm, and so do squared eigenvector
loadings, so one component's participation can only rise if another's falls and
the nine tests are not independent. Permuting arm labels respects that
dependence.

**This is the third level at which the effect refuses to localise.** No
individual connection differs by class (0/36 after correction), no individual
component's coupling differs (0/9), and now no component's *participation* in
reconfiguration differs either. Interventions do not differ in which components
take part — only in how many independent modes the reconfiguration spans.

That is not in tension with the leave-one-out result, and the distinction is
worth stating explicitly: superior parietal is **necessary for the configuration
in which the class difference lives** without itself being **the thing that
differs**. Removing it changes the geometry the effect is expressed in; its own
degree of involvement is statistically indistinguishable across interventions.

### B2c. Which components the reconfiguration runs through

#### Methods

**What the measure is.** Every acquisition has its own 9 × 9 coupling matrix.
Subtracting the average acquisition's matrix gives **Dev**, that acquisition's
coupling *change*. Squaring every entry of Dev and summing gives the total
amount of reconfiguration in that acquisition. Each component owns 8 of the 36
connections, and its **involvement** is the fraction of that total sitting on
its 8 connections:

> involvement_k = Σⱼ Dev(k,j)² / Σ_all Dev²

The diagonal is zeroed, so a component's own variance never enters — only its
connections to the others. The denominator runs over the whole matrix, counting
each edge from both endpoints exactly as the numerators do, so the nine shares
**sum to 1** (asserted in code). The figure reports the mean over the 43 arms
with a 95% arm cluster bootstrap (2000 replicates, arms resampled within class).

**What the line is, and what above and below mean.** The dashed line is at
**1/9 = 0.111**, where every component would sit if reconfiguration were spread
evenly over all 36 connections.

- **Above the line** — this component's connections carry *more than their fair
  share* of the acquisition-to-acquisition change in coupling. The
  reconfiguration runs disproportionately through it: a hub of *change*.
- **Below the line** — its couplings with the rest are comparatively *stable*
  from one acquisition to the next; the change is happening elsewhere.

**Three things the axis is not.**

1. **Not coupling strength.** It measures how much a component's connections
   *move*, not how strong they are. Related but distinct (Spearman 0.67,
   Pearson 0.56): ACC is the second most strongly coupled component but only
   sixth most reconfigured; visual is fifth and eighth.
2. **Not absolute — it is compositional.** The shares sum to 1, so one
   component can only rise if others fall. "Below the line" means "less than
   its share of *this dataset's* reconfiguration", not stable in any absolute
   sense, and values are not comparable across datasets or across K.
3. **Not about intervention.** Classes do not differ in involvement (0 of 9
   components after correction; omnibus permutation *p* = .41, §B2b). This
   panel describes the topology, not analgesia, and the caption must not imply
   otherwise.

It is at least not an artifact of acquisition size: the largest rank
correlation between an arm's subject count and any component's involvement is
0.14.

#### Results

Components differ in involvement, **F(8, 378) = 3.78, p = 2.8 × 10⁻⁴**. Four of
nine bootstrap intervals exclude the equal-involvement line.

| component | involvement | 95% CI | vs 1/9 |
|---|---|---|---|
| sup par | 0.133 | [0.119, 0.148] | **above** |
| vmpfc-amg | 0.126 | [0.113, 0.141] | **above** |
| thal | 0.124 | [0.109, 0.138] | — |
| insula | 0.119 | [0.106, 0.132] | — |
| pag | 0.113 | [0.099, 0.126] | — |
| acc | 0.102 | [0.089, 0.114] | — |
| dmn | 0.096 | [0.083, 0.108] | **below** |
| visual | 0.096 | [0.081, 0.113] | — |
| dlpfc | 0.092 | [0.079, 0.104] | **below** |

**Involvement is not importance.** Superior parietal is both the most involved
component and the one whose removal destroys the class effect (§B2b), but the
agreement stops there: across all nine the rank correlation between involvement
and importance is only ≈ 0.2, and **vmPFC–amygdala is the second most involved
component and the least important**. Reporting involvement alone invites the
reader to infer importance, so the two belong together or not at all.

**This measure is basis-dependent**, in the way reconfiguration breadth is and
dimensionality is not: rotating the components would redistribute involvement
entirely. It is a statement about the particular components extracted and
belongs beside the maps rather than beside the invariant result.

### B3. MDS / SVD biplot — alternate geometry

Two panels: classical MDS of the component coupling, and an SVD biplot of the
intervention × component table, where the **inner product** of a component arrow
and an intervention point approximates that cell (read by projection, not by
distance to the arrowhead).

**The two panels have very different 2-D fidelity, which is itself worth
reporting.** The coupling geometry (Panel A) is near-full-dimensional — 40% of
squared distance in 2-D — whereas the intervention x component table (Panel B)
captures **83.2%** of the variance of Pdev in 2-D. So the biplot is a faithful
picture of the intervention profiles even though no 2-D layout is a faithful
picture of the coupling.

Panel A is a candidate for the **same** panel as B1, using classical MDS rather
than metric stress. Decide which geometry goes in the paper rather than showing
both.
The superseded `ica_biplot_graph` placed components and intervention means in
one force layout, which requires component–component and component–intervention
weights to be the same kind of number; they are not.

---

## Supplement

### S1. K sweep
Split-half reproducibility by study and by subject across K = 6–20. See
"Choosing K" above — this is the figure to show if a reviewer asks, and it does
**not** support K = 10 on reproducibility grounds.

### S2. Split-half map reliability at three granularities

#### Methods

Leakage-free labeled split-half |spatial correlation|, 15 repetitions, at three
split granularities: **within-study** (subjects split, stratified by study — the
optimistic bound, "does it replicate across people?"), **between-arm** (the 43
acquisitions split into disjoint halves), and **between-study** (the 37 papers
split into disjoint halves — the conservative bound, and the one `REL_THR`
applies to).

Error bars are **SD across the 15 splits, not a confidence interval**: they say
how much the number moves depending on which split is drawn, which is the
relevant instability for a threshold decision, but they are not an interval on a
population parameter.

#### Results

| component | within-study | between-arm | between-study |
|---|---|---|---|
| visual | 0.93 ± 0.02 | 0.87 ± 0.03 | 0.89 ± 0.02 |
| thal | 0.92 ± 0.03 | 0.89 ± 0.03 | 0.87 ± 0.05 |
| pag | 0.87 ± 0.09 | 0.79 ± 0.08 | 0.81 ± 0.09 |
| dmn | 0.83 ± 0.07 | 0.75 ± 0.11 | 0.74 ± 0.10 |
| dlpfc | 0.78 ± 0.21 | 0.77 ± 0.09 | 0.76 ± 0.13 |
| sup par | 0.74 ± 0.17 | 0.60 ± 0.21 | 0.68 ± 0.17 |
| vmpfc-amg | 0.74 ± 0.17 | 0.58 ± 0.18 | 0.64 ± 0.18 |
| insula | 0.71 ± 0.11 | 0.64 ± 0.16 | 0.63 ± 0.17 |
| acc | 0.49 ± 0.18 | 0.47 ± 0.17 | 0.49 ± 0.16 |
| *noise (dropped)* | 0.47 ± 0.19 | 0.49 ± 0.26 | 0.39 ± 0.24 |

**Arm and study granularity agree**, max difference 0.106 — as they must, since
31 of 37 studies contribute a single arm. The agreement is worth reporting
because a large gap would have meant the three multi-arm studies were carrying
the reliability.

**The one component where they diverge most is the one that gets dropped.**
`noise` is the only component whose between-arm reliability (0.49) materially
exceeds its between-study value (0.39) — i.e. it reproduces across acquisitions
better than across papers, which is the signature of something study-specific.
That is an independent reason to drop it, arrived at without reference to the
threshold.

**The error bars are large relative to the gaps between components.** `dlpfc`
has SD 0.21 within-study; `sup par` 0.21 between-arm. Individual rankings near
the middle of the distribution are not stable across splits, which is a further
reason to treat `REL_THR` as a floor rather than as a ranking.

### S11. Reliability and clustering, compact (the paper panel)

One figure, two ranked bar panels over **all ten** components — including the
one the selection drops, since the left panel is what justifies that decision.
Left: between-study split-half reliability with the `REL_THR` line. Right:
between-arm ICC. Each panel is ranked by its own value, so a component is not in
the same position in both. Computed by calling `ica_reliability_bar` and
`ica_icc_bars` with `'plot',false`, so neither statistic has a second
implementation.

| component | between-study reliability | kept | arm ICC [95% boot] | DEff |
|---|---|---|---|---|
| visual | 0.891 ± 0.024 | keep | 0.023 [0.009, 0.040] | 1.9 |
| thal | 0.872 ± 0.046 | keep | 0.134 [0.060, 0.215] | 6.0 |
| pag | 0.813 ± 0.094 | keep | 0.041 [0.006, 0.076] | 2.5 |
| dlpfc | 0.764 ± 0.132 | keep | 0.057 [0.012, 0.101] | 3.1 |
| dmn | 0.739 ± 0.104 | keep | 0.061 [0.027, 0.102] | 3.3 |
| sup par | 0.682 ± 0.175 | keep | 0.050 [0.019, 0.082] | 2.9 |
| vmpfc-amg | 0.641 ± 0.177 | keep | 0.044 [0.021, 0.073] | 2.6 |
| insula | 0.629 ± 0.165 | keep | 0.147 [0.061, 0.249] | 6.5 |
| acc | 0.492 ± 0.160 | keep | 0.148 [0.101, 0.212] | 6.5 |
| *noise* | 0.389 ± 0.244 | **DROP** | 0.039 [0.002, 0.075] | 2.5 |

**Reliability and clustering are near-independent** (Spearman **−0.27** over the
ten components), which is worth stating because it is not obvious: a component
can be highly reproducible and barely clustered (`visual`, 0.89 and ICC 0.02) or
the reverse (`acc`, 0.49 and ICC 0.15). The two panels are answering genuinely
different questions rather than two versions of "is this component any good".

**The error bars in the two panels are different objects** — SD across splits on
the left, a 95% arm cluster bootstrap on the right — and should not be compared
by width.

### S3. Per-component energy table
Reconstruction energy share per component. A component can be highly reliable
and predict nothing: `pag` is at 0.81 between-study but *p* = .214 in the class
ANOVA. Reliability is a floor for existence, not a ranking of interest.

### S5. Pain betas with and without the signatures
Whether a component still predicts pain once NPS and SIIPS are in the model.

### S6. Per-edge arm-level model — the negative control
34 arms × 36 edges, Fisher-*z* outcome, one-way per edge df = (7, 26), BH plus
max-*F* permutation. **6 of 36 at uncorrected *p* < .05 (1.8 expected), 0 of 36
after BH, 0 of 36 after max-*F*, best-edge omnibus *p* = .579.**

This is the companion to B2 and the two cohere: no single connection carries a
detectable difference, but the organisation of the reconfiguration does. That is
what a weak, distributed, coordinated effect looks like.

### S7. Valence biplot
Interventions and components in the space of positive- and negative-coding
regions. Components keep their delivered polarity, so an arrow in the negative
quadrant is a pain-coding component, not a plotting error.

### S10. Per-component intraclass correlations

#### Methods

**The figure shows the arm ICC only**, as vertical bars in the Figure A row
order with the same separator. The class ICC is computed and written to the CSV
but not drawn by default. Both are one-way random effects with the
unequal-group-size correction n0 = (N − Σn_i²/N)/(k−1):

- **Arm ICC** — of a component's variance across the 1758 subjects, the share
  that is between **arms**. The clustering coefficient, and a property of the
  data's structure rather than of any intervention.
- **Class ICC** — of the variance across the 43 **arm means**, the share that is
  between the 8 classes. This is *exactly* (F−1)/(F+n0−1) from the A2 ANOVA, so
  it re-expresses that test on a 0–1 scale and is **not independent evidence**.

Negative ICCs are not clamped: the estimator goes negative whenever F < 1, and
clamping would turn "no evidence of grouping" into "no grouping" and bias any
average over components.

**The star marks ICC > 0 (BH-corrected F test of ICC = 0) and marks all nine**,
so it does not discriminate — read the bar height. The exact test is
F(42, 1715), which an ICC of 0.023 already clears at *q* = 5 × 10⁻⁴ while the
top three sit below the floating-point floor. "Every component clusters" is the
honest reading.

**Intervals are the arm cluster bootstrap (2000 reps), not a subject
bootstrap.** Both ICCs are ratios involving between-group variance, so
resampling subjects *within* an arm holds every arm fixed and carries no
information about the quantity — it only adds a second layer of sampling noise
to each arm mean.

#### Results

| component | arm ICC | DEff | *F*(42,1715) | class ICC | *F*(7,35) |
|---|---|---|---|---|---|
| dmn | 0.061 [0.027, 0.102] | 3.3 | 3.49 | 0.191 [-0.351, 0.424] | 2.22 |
| dlpfc | 0.057 [0.012, 0.101] | 3.1 | 3.31 | 0.284 [-0.085, 0.393] | 3.05 |
| vmpfc-amg | 0.044 [0.021, 0.073] | 2.6 | 2.75 | 0.269 [-0.131, 0.421] | 2.90 |
| visual | 0.023 [0.009, 0.040] | 1.9 | 1.89 | 0.275 [-0.100, 0.368] | 2.96 |
| sup par | 0.050 [0.019, 0.082] | 2.9 | 3.02 | 0.333 [-0.040, 0.478] | 3.58 |
| pag | 0.041 [0.006, 0.076] | 2.5 | 2.64 | 0.081 [-0.368, 0.164] | 1.46 |
| thal | 0.134 [0.060, 0.215] | 6.0 | 6.91 | 0.165 [-0.310, 0.236] | 2.02 |
| insula | 0.147 [0.061, 0.249] | 6.5 | 7.61 | 0.238 [-0.351, 0.302] | 2.62 |
| acc | 0.148 [0.101, 0.212] | 6.5 | 7.64 | **0.526 [0.271, 0.647]** | 6.75 |

**Clustering is modest but far from negligible, and it is not uniform.** Design
effects run from 1.9 (`visual`) to 6.5 (`acc`, `insula`): at the high end a
1758-subject sample carries roughly the information of 270 independent
subjects. The three components with the strongest clustering — `acc`, `insula`,
`thal` — are also the three most correlated with NPS, which is what you would
expect if the signature-aligned components are the ones whose expression is set
largely by which acquisition a subject was scanned in.

**Only `acc` has a class ICC whose arm-bootstrap interval excludes zero**
(0.271–0.647). Every other component's interval includes zero, including
several whose A2 ANOVA is nominally significant — a direct, quantitative
statement of how little the 43 arms pin down a class effect, and a useful
corrective to reading the A2 stars as strong evidence.

**The subject bootstrap is reported alongside and should not be used.** It
biases the arm ICC up by +0.030 on average — more than half the interval width
— so **6 of 9 subject-bootstrap intervals do not contain their own point
estimate** (0 of 9 for the arm bootstrap). For the class ICC it gives intervals
1.4× too narrow, because a within-arm resample cannot see which arms were run.
Both are in the CSV precisely so the comparison is auditable.

### S9. Superseded coupling analyses — kept as documented dead ends
`ica_coupling_style` pools subjects to one matrix per class (8 numbers, no
replication, different estimand). `ica_coupling_pseudo` uses jackknife
pseudo-values, which fail structurally: every subject in a class gets ~the same
pseudo-value because the statistic pooled that class's arms, so the `(1|arm)`
variance component collapses and the model reverts to OLS over 1758 "independent"
subjects, turning a permutation *p* of .094 into an LMM *p* of .007.

---

## Known limitations

1. **K is not selected by the reproducibility criterion.** See "Choosing K".
   The honest framing is that K is a resolution choice, like parcellation grain.
2. **The class profile carries the study confound in full.** No centering is
   possible, so a class's profile reflects its acquisitions, not the
   intervention alone.
3. **PR_eig leans on Placebo** (*p* = .074 without it).
4. **The 2-D coupling layouts are not faithful** (40% of squared distance;
   stress-1 0.31).
5. **The pain-beta standard errors are optimistic on two counts**: OLS over
   subjects ignores arm clustering, and the df omits the 37 means consumed by
   study-centering (1727 used, 1690 correct). Neither changes a conclusion; a
   cluster-robust SE would fix both.
6. **`minArmN = 20` in A3/A4 is inherited from the coupling work**, where a
   9 × 9 matrix needs it. For the scalar correlations in A4 it costs 9 arms for
   nothing: dropping to 10 changes no *r* by more than 0.030 and slightly
   tightens the SEs.

---

## File index

| panel | function | figure | tables |
|---|---|---|---|
| A1 | `ica_slice_grid` | `fig_ica_slice_grid.*` | `ica_slice_grid.csv` |
| A2 | `ica_class_profiles` | `fig_ica_class_profiles.*` | `ica_class_profiles.csv`, `ica_class_profiles_tests.csv` |
| A3 | `ica_score_similarity` | `fig_ica_score_similarity.*` | `ica_score_similarity.csv`, `ica_score_similarity_rcontrast.csv` |
| A4 | `ica_ic_pain_vs_signature` | `fig_ica_ic_pain_vs_signature.*` | `ica_ic_pain_vs_signature.csv` |
| B1 | `ica_coupling_graph` | `fig_ica_coupling_graph.*` | `ica_coupling_backbone.csv`, `ica_coupling_by_class.csv` |
| B2 | `ica_coupling_pr` | `fig_ica_coupling_pr.*` | `ica_coupling_pr_tests.csv`, `ica_coupling_pr_arms.csv`, `ica_coupling_pr_classes.csv` |
| B2b | `ica_pr_loio` | `fig_ica_pr_loio.*` | `ica_pr_loio.csv` |
| B2c | `ica_node_involvement` | `fig_ica_node_involvement.*` | `ica_node_involvement_devshare.csv` |
| B3 | `ica_biplot_mds` | `fig_ica_biplot_mds.*` | `ica_biplot_mds_coupling.csv`, `ica_biplot_mds_presence.csv` |
| S1 | `ica_stability` | `fig_ica_stability_roi*.*` | `ica_stability_roi*.csv` |
| S2 | `ica_reliability_bar` | `fig_ica_reliability_bar.*` | `ica_reliability_bar_roi.csv`, `ica_component_selection.csv` |
| S3 | `ica_reliability` | — | `ica_reliability_roi.csv` |
| S5 | `ica_ic_pain_betas` | `fig_ica_ic_pain_betas.*` | `ica_ic_pain_betas.csv` |
| S6 | `ica_edge_lmm` | `fig_ica_edge_lmm.*` | `ica_edge_lmm.csv`, `ica_edge_lmm_arms.csv` |
| S7 | `ica_valence_biplot` | `fig_ica_valence_biplot.*` | `ica_valence_biplot.csv` |
| S10 | `ica_icc_bars` | `fig_ica_icc_bars.*` | `ica_icc_bars.csv` |
| S11 | `ica_rel_icc_bars` | `fig_ica_rel_icc_bars.*` | `ica_rel_icc_bars.csv` |
| build | `ica_build_datamat` | — | `ica_components_roi.csv` |

---

# Part II — Paper text

Concise Methods and Results for the manuscript. Figure mapping as above. Every
number here is from Part I.

## Methods

**Component decomposition.** Per-subject contrast maps (low-pain minus
high-pain, so positive values indicate relief) were averaged within the regions
of a 518-region atlas. Because the studies differ in field of view, regions were
first restricted to voxels imaged by at least 95% of studies and regions
retaining less than half their volume were discarded, leaving 459 regions.
Spatial independent component analysis (FastICA, symmetric approach, tanh
contrast) was applied to the resulting 1758 × 459 matrix, factoring it as
X ≈ A·S: each subject's contrast map is a weighted sum of K spatial maps (the
rows of S), with that subject's weights forming a row of the mixing matrix A.
Sources are whitened to unit variance, so map values are in units of standard
deviations across regions and the loadings carry the amplitude; loadings were
z-scored to give the component scores used throughout. A subject's score is the
subject's regional values averaged with the component map as weights, expressed
relative to that subject's whole-brain mean.

K = 10 components were fitted and K is reported as a resolution choice rather
than an estimated quantity: split-half reproducibility across disjoint halves of
the studies rises monotonically over the range tested (4, 4, 5, 4, 5, 8, 10 and
11 components reproducing at |r| ≥ 0.8 for K = 6 to 20) and so does not identify
an optimum (Extended Data a). K = 10 was chosen because larger solutions
fragment into components that cannot be named. Of the ten, nine were retained by
a reproducibility criterion: a component is kept if its map reproduces at
|spatial r| ≥ 0.45 between ICA re-run on disjoint halves of the 37 studies, with
the delivered maps used only to label which component in each half corresponds
to which (Extended Data b). Reliability is of the maps rather than the scores
because the two halves contain disjoint subjects. Components were oriented so
that the strong values of each map are positive, with no behavioural or contrast
information entering the orientation; two components are genuinely two-lobed and
are described as such.

**Component characterisation.** Study is nearly confounded with intervention in
this dataset — 34 of 37 studies contribute a single arm — so between-class
comparisons use the arm (one acquisition) as the unit, unweighted by its subject
count, whereas within-cluster questions use subject-level data with study or arm
centering. To ask whether a component distinguishes the interventions
(Fig. A c), scores were averaged within each of the 43 arms and compared across
the eight classes by one-way ANOVA, df = (7, 35), with Benjamini–Hochberg
correction across components. No centering is applied, because class differences
are between-arm differences and arm- or study-centering would remove the
quantity being tested; consequently each cell reflects everything that
distinguishes those acquisitions, not the intervention alone.

Component–component score correlations (Fig. A d) were computed on
study-centered loadings. Their significance was assessed at the arm level: the
correlation was computed within each arm of at least 20 subjects, Fisher-z
transformed, and the mean across the 34 qualifying arms tested against zero by a
one-sample t test with Benjamini–Hochberg correction across the 36 pairs.
Testing instead across 1758 subjects would set the critical |r| at 0.047.

Component contributions to pain (Fig. A e) were standardized coefficients from a
single joint model of all nine components predicting reported pain, with
predictors and outcome z-scored and study-centered, which is equivalent to
including study fixed effects; each coefficient is therefore adjusted for the
other eight. Correlations with the NPS and SIIPS signatures are between
component scores and each subject's signature response — not spatial overlaps —
and were arm-averaged over the 33 usable arms with standard errors across arms.
Components are ordered throughout Figure A by rContrast, the correlation between
a component's map and the grand-mean contrast, which is a spatial quantity used
for display only.

**Coupling and its reconfiguration.** Coupling was defined as the Pearson
correlation between component scores across subjects within a study — that is,
co-expression across people, not temporal connectivity. For the overall graph
(Fig. B a), nodes were positioned by metric-stress multidimensional scaling on
d = √(2(1−r)), a true Euclidean metric on centered unit-norm vectors, and edge
significance was assessed by a sign-flip permutation over arms (5000
permutations), an exact test of whether the mean coupling across acquisitions
differs from zero that leaves each acquisition intact.

For the per-class graphs (Fig. B b), coupling was recomputed within each class
and expressed as a deviation from the unweighted mean of the eight class
matrices. Significance was assessed by reassigning whole arms to classes,
preserving the number of arms per class, so that subjects never leave their
acquisition; a subject-label null is inappropriate here because study is
confounded with intervention.

Two summaries of how a class reconfigures its coupling were computed at the arm
level (Fig. B c, d). For each arm, C is the 9 × 9 correlation among component
scores across its subjects and Dev = C − C̄ is its departure from the across-arm
mean. The participation ratio PR = (Σd²)²/Σd⁴ counts how many elements
contribute. **Reconfiguration dimensionality** is the participation ratio of the
nine eigenvalues of Dev: low values mean the departure is one coherent
network-wide mode, high values mean several independent modes. **Reconfiguration
breadth** is the participation ratio of the 36 edge deviations: low values mean a
focal change in a few connections, high values a diffuse one. Dimensionality is
the primary measure because it is invariant to the ICA basis — rotating the
components changes every edge but not the eigenvalues — whereas breadth is a
statement about the particular components extracted. Each of the 43 arms
contributes one value, and classes were compared by one-way ANOVA, df = (7, 35),
with an arm-label permutation null and leave-one-arm-out and leave-one-class-out
refits as robustness checks.

## Results

**Nine reproducible components.** Of ten fitted components, nine reproduced at
|spatial r| ≥ 0.45 between disjoint halves of the studies and were retained;
between-study reliability of the retained set ranged from 0.49 to 0.89, and the
discarded component was also the only one whose reliability was appreciably
higher across acquisitions (0.49) than across papers (0.39), the signature of a
study-specific pattern (Extended Data b). Reconstruction energy was nearly flat
across components (11.8% to 8.6%), so the solution has no dominant mode. Two
components are two-lobed: one contrasts cingulate and mid-insula with left
amygdala and posterior temporal cortex, the other right frontoparietal cortex
with bilateral sensorimotor cortex and mid-cingulate.

**Six of nine components distinguish the interventions** (Fig. A c). Arm-level
ANOVA separated the eight classes for ACC (F(7,35) = 6.75, p = 4.4 × 10⁻⁵),
superior parietal (F = 3.58, p = .005), DLPFC (F = 3.05, p = .013), visual
(F = 2.96, p = .015), vmPFC–amygdala (F = 2.90, p = .017) and insula (F = 2.62,
p = .028); the same six survive Benjamini–Hochberg correction. DMN (p = .056),
thalamus (p = .080) and PAG (p = .214) did not.

**The components are not redundant, and they are not two super-components
either** (Fig. A d). The largest correlation between component scores was 0.38,
well below the 0.6–0.7 at which a single source split in two would appear, and
22 of 36 pairs were significant at the arm level. The strongest were
visual–ACC (r = −0.38), insula–DLPFC (−0.29) and superior parietal–vmPFC–amygdala
(−0.28). The correlation matrix shows no block structure corresponding to the
spatial division of the components by their alignment with the mean contrast
(mean within-group r = +0.013, between-group −0.045), indicating that the
spatial organisation and the subject-level covariance are near-independent
descriptions.

**Component alignment with the mean contrast predicts behavioural
contribution** (Fig. A e). Across the nine components, rContrast predicted the
pain coefficient at r = −0.90. Six of nine coefficients exceeded twice their
standard error, though all were small (|β| ≤ 0.072). Insula and ACC were the
components most correlated with NPS (r = 0.63 and 0.59).

**Components are coupled across subjects** (Fig. B a). Twenty-four of 36
component pairs showed coupling distinguishable from zero across acquisitions
(uncorrected p < .05; 22 of 36 after correction). The two-dimensional layout
captures only part of this structure — classical MDS places 40% of squared
distance in two dimensions — so the edges rather than the distances should be
read.

**Individual connections reconfigure weakly** (Fig. B b). Across the eight
classes and 36 edges, 26 of 288 deviations reached uncorrected p < .05 under the
arm-reassignment null. Only one survived correction within its class: increased
ACC–vmPFC–amygdala coupling under remifentanil (deviation +0.35 against an
across-arm mean of −0.04; p = .0002, q = .007).

**Interventions differ in the dimensionality of their reconfiguration, but not
in its breadth** (Fig. B c, d). Reconfiguration dimensionality differed across
classes (F(7,35) = 3.32, p = .008; arm-label permutation p = .008; ICC = 0.30):
remifentanil and mindfulness reconfigured coupling through approximately 2.6
independent modes, placebo and social through approximately 4.2. Reconfiguration
breadth did not differ (F = 0.61, p = .745). The dimensionality effect was robust
to dropping any single arm (worst p = .021) but weakened when the placebo class
was removed (p = .074), so it rests in part on placebo being distinctly
fragmented. A complementary per-edge analysis found no individual connection
differing across classes after correction (0 of 36), which is consistent: a weak
distributed effect on the organisation of coupling is detectable in a spectral
summary and not in any single edge.

**The dimensionality effect rests mainly on superior parietal cortex.** Removing
one component at a time and repeating the analysis on the remaining eight, the
class difference collapsed when superior parietal was removed (p = .21) and
weakened to p ≈ .07 without visual or thalamus; three of nine removals abolished
significance. Because removal also reduces the dimensionality of the measure,
these values are comparable with each other rather than with the full-set
result. Bootstrapping arms within class (2000 replicates) showed that individual
leave-one-out p-values are unstable — superior parietal's spans p = 0.6 to
2 × 10⁻⁵ — but that the ranking is not: superior parietal was the most damaging
removal in 46% of replicates (mean rank 2.4) against 17% for thalamus, 13% for
visual and ≤ 7% for the rest. Participation in reconfiguration did not predict
importance to the class difference (Spearman ρ = 0.23): vmPFC–amygdala was among
the components most involved in reconfiguration overall, yet removing it
strengthened the class effect (p = .003), indicating that its contribution was
noise with respect to intervention. Classes did not differ in which components
participated (0 of 9 components on either participation measure; omnibus
p = .41 and .24), only in how many independent modes the reconfiguration
spanned.

Which components participate in reconfiguration did not itself differ across
classes on either measure (0 of 9 after correction for both; permutation
omnibus p = .43 and .15), so the effect does not localise to a component any
more than it localises to an edge. Superior parietal is necessary for the
configuration in which the class difference is expressed without being the
quantity that differs.

**The reconfiguration runs disproportionately through superior parietal
cortex.** Expressing each acquisition's coupling change as the share of total
squared deviation carried by each component's connections — so that the nine
shares sum to one and 1/9 is the even-spread baseline — components differed
(F(8,378) = 3.78, p = 2.8 × 10⁻⁴). Superior parietal (0.133, 95% CI
[0.119, 0.148]) and vmPFC–amygdala (0.126 [0.113, 0.141]) lay above the
baseline and DMN (0.096 [0.083, 0.108]) and DLPFC (0.092 [0.079, 0.104]) below
it. This describes which components the reconfiguration passes through and is
not an intervention effect: classes did not differ in involvement. It is also
distinct from coupling strength (Spearman 0.67) and, being a property of the
particular component set, is not invariant to the decomposition.

**Clustering within acquisitions is modest but not negligible** (Extended Data
c). The share of each component's variance lying between arms ranged from 0.02
to 0.15, corresponding to design effects of 1.9 to 6.5. Reliability and
clustering were near-independent across components (Spearman ρ = −0.27).
