# Distinct neural pathways to analgesia — Results (draft)

> Draft results section, organized to the 5-part figure plan. Qualitative
> findings and orderings are as reported; `[…]` marks where exact test
> statistics (β/F/t, P, CI, N) should be inserted. Reconcile intervention/
> study counts with the abstract (abstract: 42 interventions; text below: 43).

## Results

### A large multi-study dataset of analgesic interventions

We assembled functional MRI and behavioural data from over 1,600 participants
across 37 studies and 43 intervention arms (some studies contributing two arms),
which we grouped into eight *a priori* categories of analgesia: remifentanil,
conditioning, social, mindfulness, cognitive, placebo, placebo-with-conditioning
(Placebo_C) and a no-treatment control (Fig. 1a). For every participant we
obtained a single brain contrast image comparing high- versus low-pain
conditions **at matched stimulus intensity**, together with the corresponding
change in subjective pain rating (Fig. 1b).

Behaviourally, the interventions produced a broad and consistent range of
analgesia. In a linear mixed model with intervention as a fixed effect and study
as a random effect (pain ~ −1 + group + (1|study); dummy coding without an
intercept, used throughout), all eight categories showed significant reductions
in reported pain (Fig. 1c), strongest for conditioning, followed by remifentanil,
placebo-with-conditioning and mindfulness [insert β ± CI, P per group]. Thus, at
the level of experience, pharmacological and diverse psychological interventions
converge on a common analgesic outcome.

### Pain signatures only partially parametrize the interventions

We first asked whether two established multivariate signatures — the
Neurologic Pain Signature (NPS; nociceptive) and the Stimulus-Intensity-
Independent Pain Signature (SIIPS) — track this behavioural analgesia. In
contrast to the uniform behavioural effect, signature responses were selective.
NPS decreased significantly only for remifentanil, conditioning and mindfulness,
and, notably, *increased* in the control condition (Fig. 2a). SIIPS decreased
significantly only for remifentanil and, more weakly, conditioning (Fig. 2b).
Neither signature therefore captures the full behavioural range, and the two
dissociate across interventions.

Despite this selectivity, the two signatures were themselves related. Across
study means NPS and SIIPS covaried, and an omnibus MANOVA in the joint NPS–SIIPS
space significantly separated studies (Fig. 2c) [Wilks' Λ, F, P]. At the subject
level, a mixed model (NPS ~ −1 + group + group×SIIPS + (1|study)) revealed a
significant within-subject NPS–SIIPS coupling in **every** intervention
(Fig. 2d), graded remifentanil > mindfulness > cognitive > placebo-with-
conditioning > conditioning > placebo > social > control [β, P per group]. A
positive nociceptive–affective coupling common to all groups indicates that
individuals carry a shared, idiosyncratic endogenous pain response that
different interventions engage to differing degrees.

Relating the signatures to experience, across study means NPS covaried with
reported pain whereas SIIPS did not (Fig. 2e) [r, P; N = 40 study means]. In a
subject-level model (pain ~ −1 + group + NPS×group + SIIPS×group + (1|study))
both signatures carried significant weight, but NPS dominated: NPS predicted
pain most strongly in conditioning, then placebo-with-conditioning and placebo,
whereas SIIPS predicted pain in mindfulness and placebo [β, P per group].
Together these results show that the signatures map onto behaviour, but
incompletely and in an intervention-specific manner — motivating a search for
additional neural dimensions of analgesia.

### Two dissociable spatial dimensions of analgesia

Examining the group-level contrast map directly, analgesia was accompanied by
both increases and decreases in regional activity (Fig. 3a). Critically, across
studies the magnitude of the positive (activation) response did **not**
correspond to the magnitude of the negative (deactivation) response (P > 0.6),
indicating that the two are not redundant readouts of a single analgesic axis
but potentially independent dimensions.

To quantify them we defined two per-subject markers: **Pos**, the mean signal
across regions that increased with analgesia, and **Neg**, the mean sign-
inverted signal across regions that decreased, so that higher values of each
denote stronger analgesia. The two markers behaved differently across
interventions. Pos was strongly positive for remifentanil and conditioning but
decreased for social and placebo (Fig. 3b; Pos ~ −1 + group + (1|study)),
whereas Neg was significant only for remifentanil, mindfulness and conditioning
and non-significant elsewhere (Neg ~ −1 + group + (1|study)) [β, P per group].
An omnibus MANOVA in the Pos–Neg plane separated studies; representing each
study as a complex number Pos + iNeg, both its radial magnitude and its angle
distinguished studies (Fig. 3b) [F/P for radius and angle], showing that
interventions differ not only in overall analgesic strength but in the *balance*
between the two dimensions.

This dissociation was sharper within subjects. Allowing the Pos–Neg relationship
to vary by group (Pos ~ −1 + group + group×Neg + (1|study)), the two markers were
positively coupled for remifentanil, oppositely coupled (anticorrelated) for
placebo, cognitive and social, and unrelated elsewhere (Fig. 3c) [β, P] — that
is, comparable behavioural analgesia is reached through different combinations of
the two dimensions in different interventions. Their link to experience also
differed: across study means Pos tracked pain but Neg did not, whereas at the
subject level (pain ~ −1 + group + Pos×group + Neg×group + (1|study)) pain was
anticorrelated with Pos only in placebo-with-conditioning, but with Neg in
conditioning, placebo-with-conditioning and mindfulness (Fig. 3d) [β, P].
Analgesia therefore occupies at least a two-dimensional neural space whose axes
are recruited differently by different interventions.

### A higher-dimensional decomposition into neural pathways

The Pos/Neg dichotomy is a coarse summary of a richer structure. Hierarchical
clustering of the deactivation regions across 518 atlas parcels already resolved
two distinct sub-clusters, suggesting more than two underlying dimensions. To
recover these data-driven dimensions without imposing predefined boundaries, we
applied spatial independent component analysis (ICA) to the subject × region
contrast matrix. A split-half reliability analysis identified a stable set of
components; we retained **nine reproducible components** (split-half reliability
0.68–0.92) and discarded a single low-reliability tenth component.

The nine components formed an interpretable set of pathways spanning brainstem,
subcortex and cortex (Fig. 4a): a midbrain/periaqueductal-grey component (IC1),
a lower-brainstem/medullary component (IC2), a nociceptive-cortex component
aligned with NPS (IC3; component–NPS loading r = 0.78), a thalamic component
(IC4), superior parietal (IC5), visual (IC6), posterior default-mode (IC7), a
pontine component including locus coeruleus/parabrachial (IC8), and a
hypothalamus–amygdala component (IC9). Two features argue that this is a
genuinely high-dimensional space rather than one dominated by a single pain
axis: reported pain correlated only weakly with **every** component (|r| ≤ 0.20),
and component energy was distributed evenly across the nine. We further verified
that the subcortical and brainstem components were not artefacts of variable
field-of-view coverage — all parcels were covered in all 37 studies, and each
component's loading variance was overwhelmingly within-study (between-study
η² ≤ 0.05).

To visualize how interventions engage this pathway space, we represented the
components as a force-directed graph, with nodes positioned by their cross-
subject coupling and one subgraph per intervention highlighting the coupling and
component expression specific to each category (Fig. 4b). Interventions
reorganized this structure, engaging and coupling different pathways [summarize
the salient per-category patterns, e.g. which components/edges are strong for
remifentanil vs. placebo vs. mindfulness].

### Reported pain is a low-dimensional readout of the pathway space

Finally we asked whether this high-dimensional representation carries information
beyond reported pain. Using linear discriminant analysis on the nine components,
intervention category was decodable well above chance. Crucially, decoding
survived (i) leave-one-study-out cross-validation and (ii) stratification into
matched bins of reported pain — interventions remained separable even among
participants reporting the *same* amount of pain (Fig. 5a) [accuracy vs. chance,
P]. A large fraction of the discriminative neural variance therefore does not
translate into differences in experienced pain.

We formalized this with representational similarity analysis. Decomposing the
between-intervention dissimilarity relative to the pain-readout (NPS-aligned)
axis, a substantial portion of the off-diagonal structure lay in the **null
space orthogonal to the readout direction** (Fig. 5b,c). Indeed, intervention
identity could be decoded from the null space of the pain readout alone,
demonstrating that reported pain is a low-dimensional projection of a higher-
dimensional neural analgesic space. We validated the decoding in the within-
study designs in which the same participants underwent two separate intervention
arms on the same scanner, confirming that the separation reflects within-subject
neural reorganization rather than between-study or scanner confounds (Fig. 5d)
[within-subject accuracy, P].
