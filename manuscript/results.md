# Analgesic interventions in the relief axis and its null space

## Abstract ideas

- **Question:** How much of the neural variation across analgesic interventions reflects the amount of relief, and how much distinguishes interventions beyond it?
- **Scope:** Compare pain signatures, regional activation and suppression, and independent components across 37 studies and eight intervention classes.
- **Main result:** After removing each representation's estimated relief axis, components retained 71% of intervention decoding above the permutation baseline; NPS + SIIPS retained 7%.
- **Supporting result:** Component decoding persisted when the relief axis was estimated in training studies alone. Matching on reported relief also preserved intervention information.
- **Interpretation:** Analgesic interventions differ along neural dimensions orthogonal to the estimated relief axis. These differences occur within components that also relate to relief.

## Introduction ideas

- Pain relief is a common outcome of diverse interventions; it need not imply a common pattern of brain changes.
- Pain signatures summarise selected dimensions of brain activity. Their sensitivity to relief does not establish how fully they describe differences between interventions.
- Frame the question geometrically: an estimated **relief axis** captures a linear readout of reported relief; its **null space** contains variation that does not change that fitted readout.
- Ask whether intervention identity remains distinguishable in this null space, and whether the relevant information occupies separate components or different combinations of shared components.
- Build the paper in three steps: establish behavioural and signature responses; characterise component expression and coupling; test intervention decoding before and after removing the relief axis.

## Condensed results

### 1. Relief and pain-signature responses varied across interventions

- The dataset contained 1,758 subject-level observations across 37 studies; 1,736 observations had pain ratings. Mean relief was positive in all eight classes, with six reaching significance in arm-level tests. Relief magnitude differed across classes (*P* = .0019).
- Signature reductions were selective: NPS decreased significantly for remifentanil, conditioning and mindfulness; SIIPS decreased for remifentanil and conditioning. Neither placebo class showed a significant reduction in either signature.
- NPS and SIIPS effects correlated across arms (*r* = .79). Their joint space supported one significant dimension of class separation; a second was not detected. Both signatures contributed to the subject-level model of relief.
- Regional activation and suppression scores both predicted relief, but only suppression significantly distinguished intervention classes (*P* = .0031; activation, *P* = .30).

### 2. Components captured differences in expression and coupling

- Nine of ten independent components met the study-split reproducibility threshold (absolute spatial *r* ≥ .45). Six differed across intervention classes after FDR correction, with the strongest effect in ACC (*F*(7,35) = 6.75, *q* = .0004).
- Component scores were only moderately correlated (maximum absolute *r* = .38). Across components, spatial alignment with the mean analgesia contrast tracked their coefficients for reported pain (*r* = −.90), although those coefficients were small (absolute β ≤ .072).
- The effective dimensionality of deviations in component coupling differed across classes (permutation *P* = .0084): approximately 2.6–2.7 modes for remifentanil and mindfulness versus 4.2–4.3 for social and placebo interventions. Coupling here describes co-expression across people, not temporal connectivity.
- This coupling result survived removing any single arm but weakened without the placebo class (*P* = .074). No individual connection differed across classes after correction in the per-edge omnibus analysis. These analyses characterise component organisation; they do not directly test the relief null space.

### 3. Intervention information persisted in the component null space

- All five representations decoded intervention pairs above their permutation baselines. NPS + SIIPS had the highest observed balanced accuracy (.616); components achieved .573.
- Removing the estimated relief axis reduced NPS + SIIPS decoding to .502 (*P* = .37), retaining 7% of its above-baseline accuracy (paired loss, *P* = .005). The regional activation–suppression representation also lost significant decoding.
- Component null-space decoding remained significant (.545, *P* = .010), retaining 71% of above-baseline accuracy. Adding pairwise component products increased retention to 95%. The estimated loss for components alone was 29%; its paired *P* = .053 does not establish unchanged performance.
- Random-direction removal left NPS + SIIPS at .580 on average, compared with .502 after relief-axis removal. This descriptive control supports a role for the selected direction, although random-direction rank tests were not significant.
- Null-space decoding persisted when the relief axis was fitted using training studies alone (.537, *P* = .008). Separately, relief-matched decoding remained significant for both components and NPS + SIIPS, with no detectable loss relative to sample-size-matched controls. Matching observed relief and removing a fitted neural readout therefore address different questions.
- In the decoding draft, the component labelled motor accounted for 51% of null-space decoding above baseline (Shapley *q* = .018); ACC accounted for 26% (*q* = .090 across components). Both also correlated with relief, supporting overlapping contributions to relief and intervention differentiation.
- Eight-way component decoding also survived projection (.169, *P* = .010), extending the result beyond pairwise comparisons.

**Central claim:** Neural components retain information distinguishing analgesic interventions after removal of an estimated linear relief readout. This supports a null space relative to that readout, without establishing independence from every aspect of pain relief or identifying causal mechanisms. Intervention differences remain partly confounded with study characteristics.

## Draft reconciliation notes

- The basic and ICA drafts report 43 imaging arms and 42 rated arms; the decoding draft reports 42 arms overall. Use observations rather than unique participants until repeated observations are reconciled.
- The ICA draft labels a component DLPFC; the decoding draft labels one motor. Confirm component correspondence before combining their anatomical interpretations. The basic draft's “no-treatment control” label also conflicts with “Controllability” in the decoding draft.
- Numbers above are condensed from the three supplied drafts, not re-estimated. Non-significant differences are not treated as equivalence, and the coupling result is kept separate from the direct null-space evidence.
