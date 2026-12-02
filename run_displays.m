%% RUN_DISPLAYS  Driver for the analgesia-geometry decoding analyses.
%
% Organised in the order the paper argues it.
%
%   0. QC               component reliability (a prerequisite, not a result)
%
%   1. MAIN -- PAIRWISE DECODING
%      1.1  feature bases: full model vs null space vs a random direction removed
%      1.2  the IC full model, decoding per intervention class (bar plot)
%      1.3  pairwise discriminability matrix (the pairwise "confusion matrix")
%      1.4  each component's relief loading vs its Shapley share of null-space
%           decoding
%
%   2. CONTROL ANALYSES
%      2a   multiclass (8-way) decoding
%      2b   relief-matched decoding (Test 0) for each basis
%
%   3. RSA AND TEST 1
%
%   4. RESERVOIR -- analyses worth keeping that are not in the main argument;
%      each block says why it is here and how much weight it can bear
%      (includes the predisposition crossover analysis, 4.5)
%
% ONE RUN FEEDS SECTIONS 1 AND 2a. run_basis_nullspace decodes every basis,
% full and projected, pairwise and 8-way, in a single call, and sections 1.1,
% 1.2, 1.3 and 2a all read from that one result (Rbn). This replaced four separate
% decoder calls that recomputed identical accuracies -- run_basis_compare was
% bit-identical to Rbn.full (to 15 digits), and the old basic-decode calls
% repeated the IC rows of it -- so an accuracy quoted in section 1.2 and the
% same accuracy in 1.1 now come from the same run and the same permutations,
% instead of agreeing in their point estimate and disagreeing in their p.
% The cost is that 1 and 2a must run in order.
%
% Sections that used to live here -- Step A readout weights, the crossover
% figure set, pooled predisposition, pain modelling, "the dream", and the NPS
% comparison -- are parked in scratch/purgatory_displays.m. The version of this
% file before the 2026-10-09 reorganisation is scratch/run_displays_pre_reorg_
% 2026-10-09.m; before the 2026-10-12 one, scratch/run_displays_pre_reorg2_
% 2026-10-12.m.
%
% Run from anywhere; `setup` puts common_functions/ and data/ on the path.
% Figures go to outputs/<folder>/ as vector PDF + .fig + PNG via save_fig. The
% output paths are UNCHANGED by the reorganisation, so nothing that already
% points at a figure breaks.
%
% Runtime: ~5 h at full resolution, ~4 h of it section 1.1's 8-way
% permutations; ~1 h with REUSE_BASIS=true, which loads 1.1 from its verified
% cache (see 1.1). FAST=true gives a ~40 min pass with coarse p-values and the
% same effects -- use it to check the script runs, never to quote a number.
% FAST WRITES TO THE SAME outputs/ AS A FULL RUN and overwrites the
% full-resolution files, including 1.1's cache; back outputs/ up first.

clearvars -except FAST REUSE_BASIS; clc;
setup;

S = load('datamat.mat'); T = S.tbl2; cl_mat = S.cl_mat;
GRP = nps_group_names();

% Neural coordinates: the ICs the reliability selection RETAINED, looked up by
% name. This used to be the positional slice VariableNames(14:end-1), which
% quietly assumed 13 base columns and that the single dropped component was the
% last one -- true of the current solution, but not a rule (components are
% energy-sorted, so the weakest is only usually last). ica_kept_coords reads
% outputs/ica/ica_component_selection.csv instead and errors if the snapshot
% and the selection disagree.
[C5, IC_LABELS] = ica_kept_coords(T);
fprintf('coordinates (%d): %s\n', numel(C5), strjoin(C5,' '));
fprintf('               %s\n', strjoin(IC_LABELS,' '));

% save_fig creates its own destination, but the raw save/writetable calls below
% do not, so make every folder up front.
SECTIONS = {'decode','ica','peric','test0','rsa','test1','test2','predisposition'};
for sec = SECTIONS
    d = nps_path('outputs', sec{1});
    if ~exist(d,'dir'), mkdir(d); end
end

if ~exist('FAST','var'), FAST = false; end   % <- set true for a quick pass
% NPpw/NPmc   pairwise / 8-way permutations for the basis decodes (1.1, 3);
%             NPpw also sets 0, 4.2 (2000 is the floor for FDR over 72 cells)
% NPic        permutations for per-component statistics (1.4, 4.4)
% NRAND       random directions for the random-direction bars (1.1)
if FAST, NP=100; NB=100; NPmix=500;  NPt1=200;  NPpw=200;  NPmc=100;  NPic=500;  NRAND=20;  NPsh=50;  NPrm=50;
else,    NP=500; NB=1000; NPmix=5000; NPt1=2000; NPpw=2000; NPmc=1000; NPic=5000; NRAND=200; NPsh=1000; NPrm=1000; end

% Per-intervention table for an 8-way decode result (run_decode_study struct).
decode_table = @(R) table(['Overall';R.GRP(:)], ...
    [R.OverallMean;R.AccMean], [R.OverallSE;R.AccSE], ...
    [numel(R.studyOverall);cellfun(@numel,R.studyByGroup(:))], ...
    [R.OverallAcc;R.Acc], [sum(R.scored);R.Nrec], ...
    'VariableNames',{'Group','StudyMean','StudySE','nStudies','PooledAcc','Nscored'});

fprintf('\n############ RUN_DISPLAYS  (FAST=%d) ############\n', FAST);


%% ###################################################################
%% 0. QC -- COMPONENT RELIABILITY
%% ###################################################################
%% A prerequisite, not a result. Does each IC measure anything reproducible?
%% Every later section uses these coordinates, so their reliability is checked
%% first; the ICCs are also what to consult before interpreting any single
%% component (IC5 visual, ICC ~0.02, is the standing example).
%%
%% Arm-level ICC(1) per component against a SUBJECT-RESHUFFLE null (subjects
%% randomly reassigned to arms, arm sizes preserved). Bars = ICC, dashed = that
%% component's own null 95th percentile (the null itself sits at ~0), error
%% bars = subject bootstrap spread.
%%
%% ALL ICs are included, IC10 (dropped by the reliability selection) too --
%% "does it measure anything" is exactly the question for a component you are
%% considering excluding.
%%
%% THIS IS NOT A FEATURE SELECTOR. It asks whether a component is reproducible,
%% NOT whether it differs between interventions. A component that is CONSISTENT
%% across interventions (PAG, thalamus) is a substantive result about shared
%% machinery, not a dud -- do not drop components on class-discrimination
%% grounds.
Ric = run_ic_reliability('N_PERM',NPpw,'N_BOOT',NB);
plotICReliability(Ric, 'Component reliability: arm-level ICC vs subject-reshuffle null');
save_fig('outputs/ica/fig_ic_reliability');
writetable(Ric.Table, nps_path('outputs/ica/ic_reliability.csv'));


%% ###################################################################
%% 1. MAIN -- PAIRWISE DECODING
%% ###################################################################
%% Pairwise (2-class, chance 0.5) is the primary analysis throughout because it
%% is the one setting where bases of different dimensionality can be compared:
%% a single dimension can separate two classes, but eight class means need >=7
%% dimensions, so an 8-way comparison caps every 1-2 dimensional basis at its
%% floor whatever it contains (control 2a).
%%
%% LOSO throughout: study is the unit of confounding (study == intervention for
%% most classes), so every fold holds a whole study out. Every p is a
%% permutation p against labels shuffled BETWEEN ARMS, keeping each arm's
%% subjects on one shared label so the blocking of the real design survives
%% into the null. Every floor is per-basis and per-cell -- never 0.5.

%% ===================================================================
%% 1.1 FEATURE BASES -- full model vs null space vs a random direction
%% ===================================================================
%% MAIN FIGURE: fig_basis_randdir. Per basis, three bars, all as excess over
%% their own floor: the full model; the null space (that basis's own relief
%% axis removed); and the same space with a RANDOM direction removed instead.
%%
%% Five bases: raw pain (self-report, 1 dim), NPS+SIIPS (2), CPos+CNeg (2), the
%% ICs (9), and the ICs plus all 36 pairwise products (45). For each basis:
%% whiten, fit w_hat (the within-study neural->relief axis) IN THAT BASIS,
%% remove it, decode intervention again (Rbn, run_basis_nullspace). Then remove
%% NRAND random unit directions of the same whitened space instead (Rrd,
%% run_basis_randdir).
%%
%% NO COMMON-ROW FILTER. Neural bases use all 1758 rows / 37 studies; raw pain
%% only the 1736 that have a rating. Forcing a shared sample means applying
%% has_behavior to the neural bases, and the rows it drops are study 37 entire
%% -- a whole Controllability arm, one of only three of that class -- which
%% moved 8-way IC decoding from p=.026 to p=.054. n is reported per basis.
%%
%% EXCESS OVER OWN FLOOR, NOT RAW ACCURACY. Removing a dimension lowers the
%% permutation FLOOR as well as the accuracy (a lower-dimensional LDA fits
%% shuffled arm structure less easily), so a raw full-minus-null difference
%% confounds lost signal with lost overfitting. The relief-removed and the
%% random-removed residuals have the SAME dimensionality, rows and folds, so
%% they share the null-space floor and no permutation is needed per random
%% draw.
%%
%% THE DROP IS TESTED, NOT INFERRED (bracket over full vs null). "p=.001 before,
%% p=.37 after" does not establish that the two differ. Both runs share
%% RNG_SEED, rows, arm structure and N_PERM, so replicate r is the SAME shuffle
%% in both and the difference is recomputed inside each replicate (two-tailed;
%% a basis CAN land below its own floor, and CPos+CNeg does). A per-shuffle
%% fingerprint verifies the pairing.
%%
%% THE RANDOM BAR ANSWERS THE DIMENSIONALITY OBJECTION. Each basis loses one
%% dimension, so retained fraction tracks residual dimensionality (1,1,8,44
%% dims -> 7%, -27%, 71%, 95%) and could be "a 44-D space does not notice
%% losing a direction". Recomputed with a dimension-MATCHED denominator (a
%% random removal of the same space) it barely moves (10/-34/74/95%). The
%% decisive case: a random 1-D residual of NPS+SIIPS still decodes (+0.087)
%% where the relief-removed one does not (+0.009). Read the bars, not the rank
%% p of w_hat inside the random distribution -- that distribution is wide by
%% construction for 2-D bases.
%%
%% RAW PAIN HAS NO NULL SPACE. A 1-D basis is spanned by its own relief axis, so
%% the self-report IS relief magnitude by construction: one bar, not a zero.
%%
%% CAVEAT: w_hat is fit IN-SAMPLE on the rated rows and applied to all rows, so
%% the projection has seen the held-out study's relief (never its intervention
%% label). The train-only version for the IC basis is reservoir 4.1, and agrees.
%%
%% RNG TRAP, silent: run_decode_pairwise reseeds the global stream on every
%% call; run_basis_randdir draws every random direction before decoding.
%% ===================================================================
% REUSE_BASIS (default false): load this section's result from disk instead of
% recomputing it. At full resolution run_basis_nullspace is ~4 h of the run,
% almost all of it the 8-way permutations. Every number it produces is seeded,
% so with unchanged data, code and settings a rerun is bit-identical to the
% cache. The load REFUSES unless (i) the cached permutation/bootstrap settings
% and seed equal the ones below, (ii) its components equal C5, and (iii) the
% datamat is older than the cache. It cannot see edits to the decoder code --
% set REUSE_BASIS=false after touching run_basis_nullspace, run_decode_pairwise,
% run_decode_study or ic_product_table.
if ~exist('REUSE_BASIS','var'), REUSE_BASIS = false; end
fRbn = nps_path('outputs/decode/basis_nullspace_R.mat');
if REUSE_BASIS && exist(fRbn,'file') == 2
    L = load(fRbn); fnL = fieldnames(L); Rbn = L.(fnL{1});   % saved as 'R' or 'Rbn'
    c = Rbn.cfg; fdm = dir(which('datamat.mat')); fca = dir(fRbn);
    assert(c.N_PERM==NPpw && c.N_PERM_MC==NPmc && c.N_BOOT==NB && c.RNG_SEED==7, ...
        'REUSE_BASIS: cached settings (%d/%d/%d, seed %d) differ from this run (%d/%d/%d, seed 7).', ...
        c.N_PERM, c.N_PERM_MC, c.N_BOOT, c.RNG_SEED, NPpw, NPmc, NB);
    assert(isequal(Rbn.coords(:), C5(:)), 'REUSE_BASIS: cached components differ from C5.');
    assert(fdm.datenum < fca.datenum, 'REUSE_BASIS: datamat.mat is newer than the cache.');
    fprintf(['\n*** SECTION 1.1 REUSED FROM CACHE (%s) -- settings, components and data ' ...
        'age verified ***\n'], fca.date);
else
    Rbn = run_basis_nullspace('COORDS',C5,'N_PERM',NPpw,'N_PERM_MC',NPmc,'N_BOOT',NB);
    save(fRbn,'Rbn','-v7.3');
end
writetable(Rbn.Table, nps_path('outputs/decode/basis_nullspace.csv'));

isPW    = strcmp(Rbn.Table.analysis,'pairwise');
hasNull = ~cellfun(@isempty, Rbn.null);
icIdx   = find(strcmp(Rbn.names,'ICs'));
prodIdx = find(strcmp(Rbn.names,'ICs + products'));
assert(isscalar(icIdx) && isscalar(prodIdx), ...
    'run_displays: could not find the ICs / ICs + products rows of Rbn by name.');

% SUPPLEMENTARY panels (the earlier 1.1 figure set; not in the main figure):
% (a) full model, raw accuracy and above own floor
plotBasisCompare(Rbn.full, Rbn.names, ...
    'Pairwise decoding of intervention by feature set','Dims',Rbn.dims);
save_fig('outputs/decode/fig_basis_compare');
plotBasisCompare(Rbn.full, Rbn.names, ...
    'Pairwise decoding, above each feature set''s own null', ...
    'Dims',Rbn.dims,'Mode','excess');
save_fig('outputs/decode/fig_basis_compare_excess');

% (b) null space (relief axis removed); raw pain has none and is omitted
plotBasisCompare(Rbn.null(hasNull), Rbn.names(hasNull), ...
    'Null spaces (relief axis removed)','Dims',Rbn.dimsNull(hasNull));
save_fig('outputs/decode/fig_basis_nullspace_null');

% (c) full vs null above own floor, with the paired drop test (no random bar)
plotBasisNullspace(Rbn,'Analysis','pairwise');
save_fig('outputs/decode/fig_basis_nullspace_excess');

nullPerm = cell(numel(Rbn.null),1);   % null-space permutation draws, for the random bars' stars
for b = find(hasNull(:))', nullPerm{b} = Rbn.null{b}.PermNullOverall; end
Rrd = run_basis_randdir('COORDS',C5,'N_RAND',NRAND, ...
    'NullFloor', Rbn.Table.floor_null(isPW), 'NullPermDraws', nullPerm);
% The floors are matched to bases by POSITION, which run_basis_randdir cannot
% check -- so check it here, by name.
assert(isequal(Rbn.Table.FeatureSet(isPW), Rrd.names(:)), ...
    'run_displays: Rbn and Rrd list the bases in different orders; the floors are misassigned.');
writetable(Rrd.Table, nps_path('outputs/decode/basis_randdir.csv'));
save(nps_path('outputs/decode/basis_randdir.mat'),'Rrd');
% 1.1 MAIN FIGURE: full model, null space and random-direction removal per
% basis, all as excess over floor; bootstrap SEs on full and null; bracket =
% the paired drop test. (Omit 'Rbn' for the older two-panel version with the
% retained fractions.)
plotBasisRandDir(Rrd, ...
    'Full model vs null space vs removing a random direction', 'Rbn', Rbn);
save_fig('outputs/decode/fig_basis_randdir');

%% ===================================================================
%% 1.2 THE IC FULL MODEL, PER INTERVENTION CLASS
%% ===================================================================
%% The IC row of 1.1, broken out by intervention: each bar is an intervention's
%% mean balanced accuracy over the 7 pairs it takes part in, each dot one of
%% those pairs, grey bar the mean over all 28. No geometry -- raw coordinates,
%% standardised per fold.
%%
%% THIS IS Rbn.full{ICs}, not a second decode. It used to be its own
%% run_decode_pairwise call with fewer permutations, which reproduced the same
%% accuracies with a different p. Reading it out of Rbn means the overall bar
%% here and the IC bar in 1.1 are the same number from the same run.
%%
%% Dashed line per bar = that bar's null 95th PERCENTILE (the p<.05 threshold),
%% dotted = null mean. Each intervention has its own null; they are not 0.5.
Rpw = Rbn.full{icIdx};
plotDecodeByGroup(Rpw, cl_mat, 'Pairwise decoding by intervention - ICs, LOSO', ...
    'yLabel','pairwise balanced accuracy');
save_fig('outputs/decode/fig_decode_pairwise_loso');
writetable(Rpw.PairTable, nps_path('outputs/decode/decode_pairwise_pairs.csv'));

%% ===================================================================
%% 1.3 PAIRWISE DISCRIMINABILITY MATRIX
%% ===================================================================
%% The pairwise analogue of a confusion matrix: cell (i,j) = how separable i is
%% from j, so LOW = confusable. Symmetric (separating i from j is the same
%% problem as j from i), diagonal blank (there is no "Placebo vs Placebo"
%% decoder -- section 3's RSA has the within-group noise floor). Diverging
%% colour centred on chance, NO numbers on the image: they are in the CSV of
%% 1.2. The clustered version reorders classes by similarity.
plotDecodePairwiseMatrix(Rpw, 'Pairwise discriminability - ICs, LOSO');
save_fig('outputs/decode/fig_decode_pairwise_matrix');
plotDecodePairwiseMatrix(Rpw, 'Pairwise discriminability - ICs, LOSO (clustered)', ...
    'Order','cluster');
save_fig('outputs/decode/fig_decode_pairwise_matrix_clustered');

%% ===================================================================
%% 1.4 HOW THE COMPONENTS MAP ONTO THE RELIEF AXIS AND THE NULL SPACE
%% ===================================================================
%% Same geometry as 1.1's IC row (whiten, fit w_hat, project), asked one
%% component at a time. "Which ICs are in the null space" has no answer as
%% asked -- it is 8-dimensional and any orthonormal basis of it is as good as
%% any other -- so the null space is characterised by what was REMOVED (each
%% component's relief loading) and by each component's SHARE of the decoding
%% that remains. Two figures.
%%
%% THE PER-COMPONENT STATISTIC IS A SHAPLEY VALUE (2026-10-10). For every
%% non-empty subset S of the nine components the 1.1 pipeline is rerun on S
%% alone -- full space: decode from S; null space: whiten S, refit the relief
%% axis IN S (LME), project, decode the residual -- and v(S) = excess over
%% that run's OWN floor (v = 0 for the empty set, and for one-component null
%% spaces, which do not exist). Component j's Shapley value is its marginal
%% contribution v(S+j) - v(S) averaged over all subsets of the others:
%% information several components share is SPLIT among them; information only
%% j has goes to j. The nine values sum EXACTLY to v(all nine) -- they
%% partition the decoding signal -- and the all-nine null run is 1.1's IC row
%% exactly (0.544977).
%%
%% WHY THIS AND NOT THE ALTERNATIVES (all tried on 2026-10-10):
%%   d / forward pattern credit a component with everything it carries, so
%%     shared information is double-counted; the LDA activation pattern also
%%     carries each component's reliability into its null and put IC5 visual
%%     (ICC .020) in 'null space only'.
%%   leave one out credits only what NOBODY ELSE carries, so redundant
%%     information is credited to no one -- it under-credited ACC, the most
%%     redundant component (83% of its between-arm variance predictable from
%%     the other eight). It is kept in the reservoir (4.6) as the conservative
%%     bound.
%%
%% INFERENCE FROM THE SAME RUNS: every subset shares seed, rows, N_PERM and
%% N_BOOT, so permutation replicate r is the same arm-level shuffle in all 511
%% subsets (fingerprint-checked) and bootstrap draw b the same studies. phi_j is
%% a fixed weighted sum of subset values, so the same sum within each replicate
%% gives its paired two-tailed p, and within each draw its SE (and the SE of the
%% share, phi over that draw's own total). COST: 511 full + 502 null decodes,
%% ~1 h at 1000 permutations on 24 cores (parfor).
%%
%% MAIN FIGURE (fig_ic_nullspace_map): |relief loading| vs null-space Shapley
%%     value, +-1 bootstrap SE on both
%%     axes, coloured by the 2x2 (relief loading x significant POSITIVE
%%     null-space Shapley value).
%%     x = |pooled within-study corr(IC, relief)| (sign kept as (+)/(-) in the
%%     label). NOT the weight vector: Rns.what lives in the WHITENED space and
%%     is a FILTER. corr(IC, relief) is proportional to the structure
%%     coefficient corr(IC, fitted score) (r=0.999, asserted in the function)
%%     and unlike it has a usable null, which permutes relief WITHIN ARM (relief
%%     is a subject-level measure, not a class label). A random-effects
%%     meta-analysis with studies as the unit agrees on 8/9 components (only
%%     DMN moves, .028 -> .052).
%%     y = phi_null, in units of above-floor pairwise accuracy -- already an
%%     excess over floor, so there is no per-component threshold to subtract.
%%     The 2x2 is uncorrected over 18 tests and descriptive.
%%
%% Rns also still carries Diff_full / Diff_null (Cohen's d) in its CSV as a
%% descriptive complement; plotICReadoutAxis and plotICNullspace are no longer
%% drawn but remain available.
%% ===================================================================
Rns = run_ic_nullspace('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPic,'N_BOOT',NB);
save(nps_path('outputs/ica/ic_nullspace.mat'),'Rns','-v7.3');
writetable(Rns.Table, nps_path('outputs/ica/ic_nullspace.csv'));

Rsh = run_ic_shapley('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPsh,'N_BOOT',NB);
save(nps_path('outputs/ica/ic_shapley.mat'),'Rsh','-v7.3');
writetable(Rsh.Table, nps_path('outputs/ica/ic_shapley.csv'));

% SUPPLEMENTARY (fig_ic_shapley): each component's share of the decoding
% signal, full vs null space, +-1 bootstrap SE, stars = paired permutation p
plotICShapley(Rsh, 'Share of pairwise decoding (Shapley), full vs null space');
save_fig('outputs/ica/fig_ic_shapley');
% 1.4 MAIN FIGURE: relief loading vs null-space Shapley value
plotICNullspaceMap(Rns, 'Relief axis vs null space, one point per component', ...
    'Decode', Rsh);
save_fig('outputs/ica/fig_ic_nullspace_map');

%% ###################################################################
%% 2. CONTROL ANALYSES
%% ###################################################################
%% (a) MULTICLASS: the same bases decoded 8-way. A capability check on the
%%     component space, not a ranking of bases.
%% (b) RELIEF-MATCHED: pairwise decoding with subjects matched on the relief
%%     they REPORTED -- the behavioural counterpart of 1.1's projection.

%% ===================================================================
%% 2a. CONTROL -- MULTICLASS (8-WAY) DECODING
%% ===================================================================
%% All eight interventions in one decision rule, chance 1/8. Every result here
%% comes from the 8-way half of Rbn (section 1.1), so the IC numbers below and
%% in the basis panels are one run.
%%
%% WHAT 8-WAY CAN AND CANNOT SAY. Eight class means need >=7 dimensions to
%% separate, so a 1-2 dimensional basis is pinned at its floor whatever it
%% contains: NPS+SIIPS sits ON its floor here while being the BEST basis
%% pairwise. That the ICs support 8-way discrimination and the signature pairs
%% cannot is a real property of those spaces -- "IC space has room to tell all
%% eight apart at once" is a legitimate CAPABILITY claim. It is NOT evidence
%% that the ICs carry more intervention information; pairwise says the reverse.
%%
%% The IC 8-way omnibus (p~.026) is MARGINAL, not fragile to one study: leave-
%% one-study-out spans 0.146-0.175 against a floor near 0.119.
%%
%% Per-intervention floors are NOT 1/8 (they span ~0.08-0.16) -- read each bar
%% against its own dashed line, which is that bar's null 95th percentile.
%% GLMM is off in these runs (it is a second inference route on the full model
%% only and plays no part in the paired drop test); the permutation is the test.

% -- 2a(i) ICs: per intervention, and confusion -------------------------------
Rmc = Rbn.fullMC{icIdx};
plotDecodeByGroup(Rmc, cl_mat, '8-way decoding by intervention - ICs, LOSO');
save_fig('outputs/decode/fig_decode_bygroup_loso');
% rows = true, cols = predicted; diagonal = recall
plotDecodeConfusion(Rmc, '8-way confusion - ICs, LOSO','Cmap','sky');
save_fig('outputs/decode/fig_decode_confusion_loso');
writetable(decode_table(Rmc), nps_path('outputs/decode/decode_bygroup_loso.csv'));

% -- 2a(ii) ICs + products ------------------------------------------------------
% 8-way is the setting that most rewards extra dimensions, so this is the
% GENEROUS test for the products -- and the only comparison 8-way can
% legitimately make between these two sets, since both clear the cap. The
% 45-D floor sits lower than the 9-D one; read each against its own line.
Rmc_prod = Rbn.fullMC{prodIdx};
plotDecodeByGroup(Rmc_prod, cl_mat, '8-way decoding by intervention - ICs + products, LOSO');
save_fig('outputs/decode/fig_decode_bygroup_loso_icprod');
plotDecodeConfusion(Rmc_prod, '8-way confusion - ICs + products, LOSO','Cmap','sky');
save_fig('outputs/decode/fig_decode_confusion_loso_icprod');
writetable(decode_table(Rmc_prod), nps_path('outputs/decode/decode_bygroup_loso_icprod.csv'));

% -- 2a(iii) all bases in 8-way, full and null space ----------------------------
% Only the ICs and ICs+products rows are evidence; the 1-2 D bases are capped
% and drawn grey in the null-space panel.
plotBasisCompare(Rbn.fullMC, Rbn.names, ...
    '8-way multiclass decoding of intervention by feature set','Dims',Rbn.dims);
save_fig('outputs/decode/fig_basis_compare_multiclass');
plotBasisCompare(Rbn.fullMC, Rbn.names, ...
    '8-way multiclass, above each feature set''s own null', ...
    'Dims',Rbn.dims,'Mode','excess');
save_fig('outputs/decode/fig_basis_compare_multiclass_excess');
plotBasisNullspace(Rbn,'Analysis','multiclass');
save_fig('outputs/decode/fig_basis_nullspace_excess_multiclass');


%% ===================================================================
%% 2b. CONTROL -- RELIEF-MATCHED DECODING, BY BASIS
%% ===================================================================
%% The behavioural counterpart of 1.1. There the NEURAL relief axis is
%% projected out of each basis; here subjects are MATCHED ON THE RELIEF THEY
%% REPORTED -- every pairwise comparison is made within one of 7 equal-count
%% relief bands -- so above-floor decoding cannot be "these interventions
%% simply worked better". Bases: NPS+SIIPS, CPos+CNeg, ICs, ICs+products. Raw
%% pain is left out on purpose: matching on relief and decoding from relief is
%% circular.
%%
%% Relief-matching trains on ~1/7 of the data, so each basis is compared with
%% its N-MATCHED control (all subjects, training thinned to the per-band size,
%% averaged over 10 draws), not with the full model. Both bars are excess over
%% their own arm-level permutation floor; the difference is tested PAIRED (same
%% shuffles within a basis, two-tailed) with a shared-bootstrap SE.
%%
%% The ICs row is the same analysis as reservoir 4.7(b). For ICs+products, banded and thinned
%% training sets are small for a 45-dimensional discriminant; the N-matched
%% control shares that handicap. Uses the 1736 rated rows / 36 studies.
%% ===================================================================
Rrm = run_basis_reliefmatched('COORDS',C5,'N_PERM',NPrm,'N_BOOT',NB);
save(nps_path('outputs/decode/basis_reliefmatched.mat'),'Rrm','-v7.3');
writetable(Rrm.Table, nps_path('outputs/decode/basis_reliefmatched.csv'));
plotBasisReliefMatched(Rrm, 'Relief-matched pairwise decoding by basis');
save_fig('outputs/decode/fig_basis_reliefmatched');



%% ###################################################################
%% 3. RSA AND TEST 1
%% ###################################################################

%% ===================================================================
%% 3.1 RSA -- model-free neural structure, before any readout/null split
%% ===================================================================
%% 8x8 split-half RDM (matched-N subsample so the diagonal is a real
%% within-group noise floor). Tests between-group > within-group distance, i.e.
%% do interventions sit in distinct neural locations at all.
Rrsa = run_rsa('COORDS',C5,'N_SPLIT',max(200,NP),'N_PERM',NP);
plotRSA(Rrsa,'Neural RDM across interventions');
save_fig('outputs/rsa/fig_rsa_rdm');
writetable(array2table(Rrsa.RDM,'RowNames',Rrsa.GRP,'VariableNames',Rrsa.GRP), ...
    nps_path('outputs/rsa/rsa_rdm.csv'),'WriteRowNames',true);

%% ===================================================================
%% 3.2 TEST 1 -- separation split into on-axis (a) vs null-space (b)
%% ===================================================================
%% Soft claim (b real, b >> a) holds; the hard claim (b enriched PER
%% DIMENSION) fails -- with k coordinates the null space already has k-1 of
%% them, so a random Delta lands mostly in it by construction. Report the
%% per-dimension comparison, not the raw fraction, or the geometry confirms
%% itself.
Rt1 = run_test1('MODE','all','COORDS',C5,'N_PERM',NPt1,'N_BOOT',NB);
plotTest1AB(Rt1, cl_mat, 'Test 1 - on-axis vs null-space separation (all pairs)');
save_fig('outputs/test1/fig_test1_ab_overall');
plotTest1AB(Rt1, cl_mat, 'Test 1 - separation split by intervention','byGroup',true);
save_fig('outputs/test1/fig_test1_ab_bygroup');


%% ###################################################################
%% 4. RESERVOIR
%% ###################################################################
%% Analyses worth keeping that are not part of the main argument. Each block
%% states WHY it is kept and HOW MUCH WEIGHT it can bear. Ordered by how much
%% I would want them to hand when a reviewer pushes.
%%
%% 4.6 (leave one component out) is the conservative bound on 1.4's Shapley
%% values. 4.7 is the IC-only relief-matched analysis that 2b supersedes.
%%
%% Deliberately NOT here: run_ic_contrast_pr (the transpose of 4.4, at null,
%% no plot) and the effective-dimensionality-of-class-means check (at null,
%% scratch only). Both are descriptive nulls that add nothing a reader needs.

%% ===================================================================
%% 4.1 TRAIN-ONLY NULL SPACE (dimension-fair Test 2)       -- KEEP: rigour
%% ===================================================================
%% WHY: 1.1 fits w_hat in-sample, so its projection has seen every held-out
%% study's relief. This is the version that refits the whole geometry --
%% standardisation, whitening, w_hat -- on the TRAINING folds only, so nothing
%% about a held-out study leaks into its own projection. It is the answer to
%% "your null space was defined with the test data". Same conclusion: both the
%% readout axis and the null space decode above their floors, 2-class.
%%
%%            pairwise (28)        one-vs-rest (8)      [2026-10-09 run]
%%   full     0.560  p=0.002       0.558  p=0.002
%%   readout  0.551  p=0.004       0.560  p=0.002
%%   null     0.537  p=0.006       0.538  p=0.002
%%
%% Within the same dimensionality, the readout beats random 1-D directions
%% pairwise (+0.036, p=0.045) -- the train-only twin of section 1.1's "relief
%% is the costliest direction" -- while the null space is not special among
%% random 8-D subspaces (p=0.20).
%%
%% The HARD claim (null space ENRICHED relative to a random subspace) fails
%% -- null ~ rand-8d -- and is not what this program argues.
%%
%% PERMUTATION: run_test2_dimfair shuffles labels at the SUBJECT level, unlike
%% sections 1 and 2. For PAIRWISE decoding the subject-level floor has come out
%% slightly HIGHER than the arm-level one (0.500 vs 0.477), so this is not the
%% lenient direction here -- but it is a different null from 1.1's, so compare
%% conclusions, not p-values.
%%
%% CAVEAT: LOSO removes per-scanner fingerprints but not whatever is shared by
%% different studies OF THE SAME INTERVENTION that is not its mechanism (lab,
%% paradigm, modality, baseline pain, sample).
for tg = {'pairwise','onevsrest'}
    target = tg{1};
    Rdf = run_test2_dimfair('TARGET',target,'COORDS',C5,'N_PERM',NP,'N_BOOT',NB);
    save(nps_path(sprintf('outputs/test2/test2_dimfair_%s.mat',target)),'Rdf');
    writetable(Rdf.table, nps_path(sprintf('outputs/test2/test2_dimfair_%s_bytarget.csv',target)));
    writetable(Rdf.cmp,   nps_path(sprintf('outputs/test2/test2_dimfair_%s_contrasts.csv',target)));
    plotTest2DimFair(Rdf, sprintf('Train-only null space - %s (%s)', target, upper(Rdf.mode)));
    save_fig(sprintf('outputs/test2/fig_test2_dimfair_%s',target));
end

%% ===================================================================
%% 4.2 PER-COMPONENT x INTERVENTION MAPS                   -- KEEP: anatomy
%% ===================================================================
%% WHY: 1.4 asks which components carry intervention signal after relief is
%% removed. This asks the full-space question one cell at a time -- which
%% component separates WHICH intervention -- and is where specific anatomical
%% claims would have to come from.
%%
%% (a) single-component decoding: each cell decodes a pair from ONE component
%%     (1-D, so no cell wins on dimensionality), aggregated to the class's 7
%%     pairs, against its own floor. Stringent by design.
%% (b) signed pattern: per cell, signed Cohen's d (equal to the Haufe pattern
%%     and the structure coefficient here, r=0.999), POSITIVE = that
%%     intervention sits higher. Keeps the sign the decoding map throws away.
%%
%% WEIGHT: low per cell. (a) decoding map: 0/72 cells survive BH, 1/72 max-stat
%% FWER (ACC x Remifentanil, 0.699). (b) pattern map: 3/72 BH -- ACC x
%% Remifentanil (d = -1.13), visual x Remifentanil (+0.53), vmPFC-amyg x
%% Placebo (-0.37) -- and the first two survive studentised max-t FWER. ACC x
%% Remifentanil is the robust one (the opioid lowers the NPS-aligned ACC signal
%% -- expected, so the easiest result to call unsurprising). Row strength correlates with ICC (+0.32),
%% so some structure is measurement quality; IC5 visual (ICC .020) is the
%% standing example of a striking cell not to interpret. Row tick labels carry
%% each component's ICC for exactly this reason. No values on the image.
Rpic = run_decode_per_ic('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPpw,'N_BOOT',NB);
save(nps_path('outputs/peric/decode_per_ic.mat'),'Rpic','-v7.3');
writetable(Rpic.TableClass, nps_path('outputs/peric/per_ic_by_class.csv'));
writetable(Rpic.TablePair,  nps_path('outputs/peric/per_ic_by_pair.csv'));
plotPerICMatrix(Rpic, 'Single-component decoding, above own floor');
save_fig('outputs/peric/fig_per_ic_by_class');

Rpat = run_ic_patterns('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPpw,'N_BOOT',NB);
save(nps_path('outputs/peric/ic_patterns.mat'),'Rpat','-v7.3');
writetable(Rpat.TableClass, nps_path('outputs/peric/ic_pattern_by_class.csv'));
writetable(Rpat.TablePair,  nps_path('outputs/peric/ic_pattern_by_pair.csv'));
plotPerICMatrix(Rpat, 'Component x intervention pattern', 'CBLabel','Cohen d');
save_fig('outputs/peric/fig_ic_pattern_by_class');

%% ===================================================================
%% 4.3 TEST 2 IN ITS ORIGINAL 8-WAY FORM              -- KEEP: cautionary
%% ===================================================================
%% WHY: the clearest demonstration in the project of a dimension-counting
%% artifact, and the reason everything above is pairwise. 8-way decoding from
%% ONE number puts 8 class means on a line, so every 1-D feature sits at its
%% floor: readout 0.126 (p=0.49), rand-1d 0.153, NPS alone 0.123, chance 0.125.
%% The SAME readout axis is significant in 4.1. Do NOT read the readout row as
%% a null result; the contrast with 4.1 is the point.
R2 = run_test2('MODE','loso','COORDS',C5,'N_PERM',NP,'N_BOOT',NB);
save(nps_path('outputs/test2/test2_R_loso.mat'),'R2');
plotTest2Acc(R2, cl_mat, 'Test 2, 8-way - decoding by subspace (LOSO)');
save_fig('outputs/test2/fig_test2_acc_overall_loso');

%% ===================================================================
%% 4.4 COMPONENT SPECIFICITY                         -- KEEP: descriptive
%% ===================================================================
%% WHY: answers "which components are intervention-specific and which are
%% shared machinery?" -- reliability (x) against differentiation (y), with the
%% participation ratio across classes as the specificity measure.
%%
%% WEIGHT: descriptive only. Under TWO-TAILED testing there are ZERO
%% significant common factors; the earlier "common factor" labels were
%% failure-to-reject promoted to a positive claim. A component that is
%% consistent across interventions is still worth reporting as such, but as an
%% absence of evidence for difference, not evidence of sameness (that needs an
%% equivalence test, not run).
Rspec = run_ic_specificity('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPic,'N_BOOT',NB);
writetable(Rspec.Table, nps_path('outputs/ica/ic_specificity.csv'));
plotICSpecificity(Rspec, 'Component specificity: reliability vs differentiation');
save_fig('outputs/ica/fig_ic_specificity');

%% ===================================================================
%% 4.5 PREDISPOSITION (within-subject crossover)      -- KEEP: provisional
%% ===================================================================
%% WHY: the only confound-free design in the dataset. In the five crossover
%% studies (IDs 2, 4, 6, 8, 15 in the current datamat) the same subject
%% appears in two arms on the same scanner, so study, scanner and person all
%% cancel. The mixture model is trained with the crossover study
%% fully held out; both arms of each subject are then projected. Question:
%% does a subject's OFF-arm loading on an intervention predict their ON-arm
%% loading on that same intervention?
%%
%% WEIGHT: provisional. The within-study row order in the current datamat is
%% not verified to be subject-aligned for the Remifentanil crossovers, so an
%% index-paired result there can flip sign as an artifact. 2026-10-09: pooled
%% r=+0.29 (p=.0003) but heterogeneous (Q=8.7, df=4, p=.07, I2=54%), and the two
%% near-zero studies (2, 4) are EXACTLY the two Remifentanil crossovers --
%% what misalignment would produce. Without them r=+0.39 [0.22, 0.53]. Do not
%% cite until the subject-ID alignment lands.
Rc = run_mixture_withinsubj('COORDS',C5,'N_PERM',NPmix);
plotPredispositionBoth(Rc, cl_mat, GRP, ...
    'Predisposition (crossover studies, both interventions)');
save_fig('outputs/predisposition/fig_predisposition_both');

fprintf('\n===== PREDISPOSITION (neural, class A) =====\n');
nS = numel(Rc); zz = zeros(1,nS); ww = zeros(1,nS);
for i = 1:nS
    x = Rc(i).pBA; y = Rc(i).pAA; n = Rc(i).n; [r,p] = corr(x,y);
    z = atanh(r); se = 1/sqrt(n-3); ci = tanh([z-1.96*se z+1.96*se]);
    fprintf('  study %s (n=%d): r=%+.2f [%+.2f,%+.2f] p=%.4f\n', ...
        Rc(i).study, n, r, ci(1), ci(2), p);
    zz(i) = z; ww(i) = n-3;
end
zb = sum(zz.*ww)/sum(ww); se = 1/sqrt(sum(ww));
fprintf('  pooled (fixed-effect): r=%+.2f [%+.2f,%+.2f] p=%.4f\n', ...
    tanh(zb), tanh(zb-1.96*se), tanh(zb+1.96*se), 2*(1-normcdf(abs(zb/se))));


%% ===================================================================
%% 4.6 LEAVE ONE COMPONENT OUT                 -- KEEP: conservative bound
%% ===================================================================
%% WHY: the strictest per-component decoding measure -- can null-space decoding
%% do WITHOUT component j? Remove j BEFORE the projection (whiten, refit w_hat
%% in the other eight, project, decode), and compare excess-over-floor with the
%% all-component run. After the projection would be degenerate: X_null has
%% rank 8 in 9 columns, so dropping one of its columns removes no information.
%%
%% WEIGHT: a lower bound. It credits only UNIQUE contribution, so redundant
%% information is credited to no one (ACC, the most redundant component, came
%% out non-significant though it carries the most null-space information).
%% Section 1.4's Shapley values split that shared information instead. Result
%% (2026-10-10): only motor's removal hurts null-space decoding (+0.031, 45% of
%% the null signal, p=.0045, survives BH); no single removal hurts FULL-space
%% decoding (all p >= .37). Paired throughout (shared shuffles and bootstrap
%% studies), p two-tailed, error bars +-1 paired bootstrap SE.
Rloco = run_ic_nullspace_loco('COORDS',C5,'LABELS',IC_LABELS,'N_PERM',NPpw,'N_BOOT',NB);
save(nps_path('outputs/ica/ic_nullspace_loco.mat'),'Rloco','-v7.3');
writetable(Rloco.Table, nps_path('outputs/ica/ic_nullspace_loco.csv'));
plotICNullspaceLoco(Rloco, 'What decoding needs: leave one component out');
save_fig('outputs/ica/fig_ic_nullspace_loco');

%% ===================================================================
%% 4.7 RELIEF-MATCHED DECODING, ICs ONLY (formerly "Test 0")  -- KEEP: superseded
%% ===================================================================
%% WHY: the IC-only relief-matched analyses, kept for the 8-way version (a) and
%% for (b)'s readout / null-space bars. (b)'s full_nmatch vs full_strat for the
%% ICs is exactly 2b's ICs row; cite 2b.
%%
%% Is intervention still decodable when subjects are MATCHED ON ACTUAL RELIEF?
%% Uses no readout map, so it cannot be argued with on geometric grounds -- it
%% complements the null-space projection (which removes the NEURAL relief axis)
%% by matching on the BEHAVIOURAL one.

% -- 4.7(a) 8-way, within relief bands -----------------------------------------
% Bin-by-bin balanced accuracy and per-intervention recall; study-level bars,
% per-study dots, uniform priors.
%
% PERMUTATION SCHEME DIFFERS FROM THE REST OF THIS FILE. run_test0_decode
% shuffles labels across SUBJECTS within each relief band, not between arms.
% Within-band arm-level shuffling is awkward (bands cut across arms), which is
% presumably why, but it means these p-values use the null this project
% otherwise rejects as design-violating, and for 8-way decoding the subject-
% level floor has been LOWER than the arm-level one (0.092 vs 0.118) -- so
% treat (a)'s p-values as optimistic. (b) below is arm-level; the
% relief-matched result to cite is 2b.
Rt0 = run_test0_decode('MODE','loso','COORDS',C5,'N_PERM',NP);
plotTest0Bars(Rt0, 'Relief-matched decoding by band - LOSO');
save_fig('outputs/test0/fig_test0_byband_loso');
plotTest0ByGroup(Rt0.byGroup, cl_mat, 'Relief-matched decoding by intervention - LOSO');
save_fig('outputs/test0/fig_test0_bygroup_loso');
writetable(removevars(Rt0.byGroup,'StudyVals'), ...
    nps_path('outputs/test0/test0_bygroup_loso.csv'));

% -- 4.7(b) pairwise, against the full model and its N-matched control ---------
% All bars 2-class balanced accuracy over the 28 pairs, identical folds and
% train-only geometry:
%   full         all 9 coordinates, all subjects
%   full_nmatch  the same, subsampled to full_strat's training size
%   full_strat   every comparison made WITHIN a band of actual relief
%   null         the 8 directions orthogonal to the readout axis
%   readout      position along the readout axis alone
% full_strat trains on ~1/N_BINS of the rows, so full_strat < full may be
% sample size rather than lost relief information; full_nmatch is the
% comparison that separates the two.
Rt02 = run_test02_pairwise('COORDS',C5,'N_PERM',NP,'PERM','both','N_BOOT',NB);
save(nps_path('outputs/test2/test02_pairwise.mat'),'Rt02');
writetable(Rt02.Table, nps_path('outputs/test2/test02_pairwise_bypair.csv'));
plotTest2DimFair(Rt02, 'Relief-matched vs full vs null space - pairwise (LOSO)', ...
    'Sets',{'full','full_strat','null','readout'});
save_fig('outputs/test2/fig_test02_pairwise');
plotTest2DimFair(Rt02, 'Relief-matched decoding with N-matched control', ...
    'Sets',{'full','full_nmatch','full_strat','null','readout'});
save_fig('outputs/test2/fig_test02_pairwise_nmatch');


fprintf('\n############ DONE - figures & CSVs in outputs/ ############\n');
