%% RUN_ICA  Master driver for the ICA pathway pipeline (run from repo root).
%
% Organised in PAPER ORDER. Section 0 builds the solution and selects the
% components; every later section is a figure panel or a supplement, and the
% flag block below is grouped the same way, so turning a figure on or off is
% one contiguous edit.
%
%   FIGURE A -- what the components are
%     A1  slice grid of the kept IC maps          ica_slice_grid
%     A2  IC x intervention class profile         ica_class_profiles
%     A3  IC-IC score correlation matrix          ica_score_similarity
%     A4  pain beta vs NPS/SIIPS correlation      ica_ic_pain_vs_signature
%
%   FIGURE B -- the coupling topology
%     B1  MDS coupling graph + per-class minis    ica_coupling_graph
%     B2  arm-level participation ratios          ica_coupling_pr
%     B2b which component carries PR_eig           ica_pr_loio
%     B3  MDS / SVD biplot (alternate for B1)     ica_biplot_mds
%
%   SUPPLEMENT  S1-S9, see the SUPPLEMENT section.
%
% A1-A4 share one row order (rContrast, see A2) so a component sits in the same
% place in all four panels.
%
% B1 AND B3 DO NOT USE THE SAME MDS, on purpose. B1 uses metric-stress MDS
% (stress-1 = 0.31, min node separation 32% of extent) because classical MDS
% collapses two components on top of each other here (separation 2.9%); B3 uses
% classical MDS because it needs the exact-Euclidean guarantee for the biplot.
% Either way the coupling geometry is close to FULL-DIMENSIONAL -- classical
% MDS puts only 40% of squared distance in 2-D, eigenvalues 22/18/16/12% -- so
% no 2-D layout is a faithful map. Read the edges, not the distances, and say
% so in the caption.
%
% ========================= HOW K = 10 WAS CHOSEN =========================
% READ THIS BEFORE DEFENDING K. K is fitted, not interpreted, and how many
% components to FIT and how many to REPORT are separate decisions. On this
% dataset the two criteria DISAGREE, and the choice made here is the
% interpretability one, not the reproducibility one. Say so in the paper.
%
% 1. THE CRITERION. Split the data in half, run ICA on each half, match the two
%    sets of maps one-to-one by |spatial correlation|, and count the components
%    that reproduce at |r| >= 0.8. The split is BY STUDY -- disjoint halves of
%    the 37 studies, so no study informs both sides. Study is nearly confounded
%    with intervention here, so a subject-wise split (same studies on both
%    sides) asks only "does this reproduce across people?", which a scanner or
%    single-study signature passes easily. See ica_stability 'Split'.
%
% 2. THE SWEEP (459-ROI coverage-restricted basis, nRep = 15, by study):
%       K      6   8  10  12  14  16  18  20
%       n      4   4   5   4   5   8  10  11
%    There is NO plateau. n_stable is flat at 4-5 through K = 14 and then rises
%    monotonically to the end of the sweep. The criterion does not select a K
%    anywhere in this range -- it just prefers more components, which is what
%    you expect when a larger K lets genuinely separate sources stop being
%    forced into mixtures.
%
% 3. SO K = 10 IS AN INTERPRETABILITY CHOICE, AND IT HAS A PRICE. At K = 10
%    only 5 of 10 components clear the |r| >= 0.8 bar between disjoint study
%    halves. Nine of ten clear the weaker REL_THR = 0.45 bar that actually does
%    the selecting (see below), so "9 reproducible components" is true at 0.45
%    and false at 0.80. Report the threshold with the count, every time.
%
% 4. WHY NOT FIT LARGE AND REPORT SMALL. That was the K = 18 solution, and it
%    was abandoned for a reason that is not statistical: at 18 the components
%    split into three hypothalamus and three visual fragments that no one could
%    name or reason about, and only 4 of 18 distinguished the interventions.
%    The whole point of an ICA basis here is that a human can hold it in mind.
%    K = 10 gives nine namable components, six of which carry class structure.
%
% 5. WHAT WOULD SETTLE IT. Re-run the sweep at higher nRep and extend past 20
%    to find where n_stable actually turns over; if it never does, the honest
%    framing is that K is a resolution choice, like a parcellation grain, and
%    the paper should show the K = 10 and K = 18 solutions side by side rather
%    than claim one is correct.
%
% Sweep output: outputs/ica_stability_roi_bystudy.csv (and _roi.csv for the
% subject-wise bound). Selection: outputs/ica_component_selection.csv.
% =========================================================================
%
% Requirements (edit paths in common_functions/ica_pipeline/ica_add_toolboxes.m):
%   FastICA, SPM12, CanlabCore, Neuroimaging_Pattern_Masks.
% Data (both written by build_dataframes.m):
%   data/contrast_cells.mat  (contrastCells [ROI], data_cell2 [voxel canlab objects],
%                             Group_labels, StudyID)
%   data/datamat_base.mat    (tbl2 base table with StudyLabel/dummies/pain/NPS/SIIPS)
%
% This script APPENDS the IC columns to that base table and writes
% data/datamat_ica/datamat.mat. run_displays.m reads data/datamat.mat, which is a
% published SNAPSHOT of that output, not a live mirror -- copy it over when you
% want run_displays to pick up a new ICA solution (see the reminder printed at
% the end).
%
% Outputs land in outputs/. As in build_dataframes, every figure is written
% three ways by save_fig -- .png (raster), .fig (editable) and .pdf (vector,
% except the brain-slice figures, which embed a raster) -- and every number a
% figure draws is also written as a CSV by save_stats, so a panel can be redrawn
% or checked without re-running the analysis. Heavy steps (voxel build/stability,
% montages) take a few minutes each; toolbox loads (atlas, voxel template) are
% cached in outputs/ica_cache/ so re-runs are fast. Set steps you don't need to
% false.
%
% STALE OUTPUTS ARE A REAL HAZARD HERE. outputs/ is a flat directory keyed by
% function name, not by solution, so a figure left over from a different K
% sits there looking current. If you change K or REL_THR, re-run EVERY panel
% you intend to quote -- or check the CSV: ica_class_profiles_tests.csv and
% ica_coupling_backbone.csv both carry the IC labels, so a stale one shows
% component names that are not in the current IC_NAMES.

clc; setup; ica_add_toolboxes;

% ========================== WHAT TO RUN ==================================
% --- 0. prerequisites (both needed by everything below) ---
DO_BUILD     = true;    % 0a. build ROI datamat (parcellates data_cell2 if needed)
DO_BUILD_VOXEL = false; %#ok<*UNRCH>   0b. also build the voxelwise datamat (slow, 3.5 GB load)
DO_SELECT    = true;    % 0c. between-study reliability -> which ICs to keep

% --- FIGURE A: what the components are ---
DO_A1_MAPS      = true;    % slice grid of the kept IC maps
DO_A2_CLASSPROF = true;    % IC x intervention class profile
DO_A3_SCORESIM  = true;    % IC-IC score correlation matrix
DO_A4_PAINSIG   = true;    % pain beta vs NPS/SIIPS correlation

% --- FIGURE B: the coupling topology ---
DO_B1_GRAPH     = true;    % MDS coupling graph + per-class minis
DO_B2_PR        = true;    % arm-level participation ratios (PR_eig / PR_edge)
DO_B2B_LOIO     = true;    % which component carries the PR_eig effect (leave-one-out)
DO_B3_BIPLOT    = true;    % MDS / SVD biplot (alternate geometry for B1)

% --- SUPPLEMENT ---
DO_S1_STABILITY = false;   % K sweep (slow: many ICA fits). Evidence for K.
DO_S2_RELBAR    = true;    % within- vs between-study reliability bars
DO_S3_TABLE     = true;    % per-IC energy + reliability table
DO_S4_MONTAGE   = false;   % full montages (sheets of 5)
DO_S5_ICBETAS   = true;    % IC pain betas with vs without NPS/SIIPS
DO_S6_EDGELMM   = false;   % per-edge arm-level model (documented null: 0/36)
DO_S7_VALENCE   = true;    % valence biplot (analgesia pos/neg-coding ROI space)
DO_S8_CVPAIN    = false;   % cross-validated pain prediction
DO_S9_SUPERSEDED= false;   % class-level coupling style + jackknife (both superseded)
DO_S10_ICC      = false;   % full ICC figure (adds the class-ICC panel). S11 is the paper one.
DO_S11_RELICC   = true;    % COMPACT: between-study reliability + arm ICC, one figure

% --- publish ---
DO_PUBLISH   = false;   % promote this solution to data/datamat.mat (run_displays)
% =========================================================================

% ======================= THE TWO NUMBERS THAT MATTER =====================
% K        how many components to FIT. See the header -- the reproducibility
%          sweep does NOT pick this; it is an interpretability choice.
% REL_THR  how many to REPORT. A component is kept when it reproduces at
%          |spatial r| >= REL_THR between disjoint halves of the STUDIES.
%          At K = 10 the between-study reliabilities are
%          0.42, 0.53, 0.65, 0.68, 0.72, 0.74, 0.77, 0.81, 0.88, 0.89.
%
%          THE TWO LARGEST GAPS ARE NEARLY THE SAME SIZE, so be honest that
%          this cut is less clean than it looks: 0.42 -> 0.53 is 0.113 and
%          0.53 -> 0.65 is 0.122. REL_THR = 0.45 sits in the first and keeps 9
%          (dropping only the component named 'noise'); any cut in (0.53, 0.65]
%          sits in the second and would also drop 'acc'. Both are defensible.
%          'acc' is kept because reliability is a floor for "does this exist",
%          not a ranking of interest, and because it is among the most
%          signature-coupled components in the set (r(NPS) = 0.59, second only
%          to insula at 0.63) -- dropping a component that tracks the signature
%          that closely in order to tidy a threshold would be exactly
%          backwards. Report which cut was used and what it gives.
%
% The component COUNT is an output of REL_THR, never an input. Set the
% threshold on its merits and report what it gives; tuning it until the count
% looks right makes the count an assumption rather than a finding. One
% threshold, applied to every figure.
K       = 10;
REL_THR = 0.45;

% SIGN ANCHOR (see ica_build_datamat). 'positive' orients every MAP so its
% strong values are positive, so a component reads as "these regions" and
% nothing more. No behavioural or contrast direction goes into the orientation,
% which is the point: under the older 'analgesia' anchor a negative map carried
% by a negative loading with a negative beta, meaning suppression of a region
% that codes pain negatively, was four sign flips deep and unreadable. Now the
% direction of effect lives in exactly one place -- the loading-to-behaviour
% relationship -- and is reported there instead of being folded into the map.
%
% WHAT ORIENTS THE MAP. Every map has both signs in it, so "positive" has to
% mean something about the TAILS: which lobe carries the values you would see in
% a thresholded montage. The anchor is tailAsym, the suprathreshold-mass
% asymmetry at 2 SD of the Z-SCORED map -- the same centering and the same cut
% ica_slice_grid draws, so the flag and the picture cannot disagree. (They did
% once: uncentered, IC7 scored 0.85 and looked single-signed while the
% displayed map was 8 positive regions against 6 negative. A source's overall
% level is an artefact of how fastica centers its input, not a spatial fact.)
% mapSkew, the standard ICA convention, is reported next to it; they agree.
%
% DUAL-VALUED COMPONENTS ARE THE EXCEPTION AND ARE FLAGGED. A genuinely
% two-lobed map has no all-positive orientation -- flipping it only swaps which
% lobe is which -- so components whose weaker lobe carries more than a quarter
% of the mass of the stronger (|tailAsym| < 0.6) are warned about BY NAME at
% build time and marked isDual in outputs/ica_components_roi.csv. Read those as
% bipolar maps. Every other component is genuinely positive-going.
%
% That cut is at the GAP in the distribution, per the same rule as REL_THR
% above: tailAsym here is 1.00 (x7), 0.89, 0.31, 0.22, so IC7 and IC8 are
% two-lobed (8/6 and 19/13 positive/negative regions at 2 SD) and nothing else
% is (0 or 2 negative regions elsewhere). Anything in (0.31, 0.89] says exactly
% that. A round 1/3 does NOT -- it falls below the gap and lets both pass as
% single-signed, which is the mistake this default was corrected from.
%
% BOTH DUAL COMPONENTS NEED NAMES THAT DESCRIBE TWO LOBES. IC8 is right
% frontoparietal control (PGs/47r/PFm/9-46v/IP1, all R) against bilateral
% sensorimotor and mid-cingulate (3b/1/2/4/6d/5m, p24pr, 24dd) -- hence the
% 'dlpfc' label, which names its HEAVIER lobe. IC7 is cingulate/mid-insula
% (a24pr bilateral, p24, MI_R) against left amygdala and posterior temporal
% (AMY_BL/La_L, PHT_L, TPOJ2_L), so 'acc' also names the heavier lobe.
%
% rContrast and rAnalg are still computed and saved for every component on the
% delivered orientation, so the behavioural direction is never lost -- it is
% just reported rather than baked in. 'analgesia', 'contrast' and 'peak' remain
% available and are documented in ica_build_datamat.
%
% CHANGING THIS ANCHOR DOES NOT CHANGE THE COMPONENTS. At fixed K and seed the
% decomposition is identical and only polarity moves, so IC names and slice
% positions carry over. The split-half reliabilities, the class-profile ANOVAs
% and the coupling participation ratios are all exactly sign-invariant; what
% does change is map polarity, the sign of the loadings, and anything read off
% them directionally (the pain betas, the class image's colour direction).
SIGNBY  = 'positive';
% =========================================================================

% ---- coverage restriction (see nps_analysis_atlas) ---------------------
% The studies have different fields of view, so some voxels are imaged by only
% a subset of them. COVERAGE excludes voxels below that %-of-studies cut from
% every ROI mean, and COV_MINFRAC drops ROIs that keep less than that fraction
% of their volume instead of letting a well-covered fragment stand in for the
% whole region. Coverage can only take k/37 values, so 95% is exactly "at most
% one study missing" and any cut in (94.6, 97.3] is the same voxel set. At the
% defaults the basis is 459 of 518 ROIs. Set COVERAGE = 0 for the old behaviour.
COVERAGE    = 95;
COV_MINFRAC = 0.5;
COV = {'Coverage',COVERAGE,'MinFrac',COV_MINFRAC};

BASE_MAT = nps_path('data/datamat_base.mat');                       % from build_dataframes
ROI_MAT = nps_path('data/datamat_ica/datamat.mat');
VOX_MAT = nps_path('data/datamat_ica_voxel/datamat_ica_voxel.mat');
DISP_MAT = nps_path('data/datamat.mat');                            % what run_displays reads

assert(exist(BASE_MAT,'file')==2, ...
    'run_ica: %s not found -- run build_dataframes first.', BASE_MAT);

% --- IC labelling + figure config (single source of truth) --------------
% DROP_IC is DERIVED from between-study reliability in step 0c, not hard-coded
% -- edit REL_THR above, not this list.
%
% IC_NAMES are indexed by IC NUMBER (so they survive dropping). Components are
% NOT nested across K, so these names belong to this K = 10 coverage-restricted
% fit and to no other; a re-fit at a different K invalidates every one of them.
% Anything left as 'ICk' prints as 'ICk'.
IC_NAMES = {'pag','sup par','insula','dmn','visual','thal','acc','dlpfc','vmpfc-amg','noise'};
DROP_IC  = {};                      % filled in by step 0c

% Representative slice per KEPT IC (mm), one row per IC in KEPT order; NaN row =
% auto-pick that IC's peak-|z| voxel. Empty = auto-pick every one. Size it to
% the KEPT count, not K.
SLICE_COORDS = [];


%% ======================================================================
%  0. PREREQUISITES -- build the solution and choose the components
%  ======================================================================

%% 0a/0b. Build ICA datamats ---------------------------------------------
% build_dataframes only appends contrastCells to contrast_cells.mat when its
% DO_PARC step ran; a rebuild that stopped short leaves data_cell2 there alone,
% and the ROI build then fails on the load. Repair it in place if so.
if DO_BUILD
    ica_ensure_contrastcells(COV{:});
    ica_build_datamat('roi',  'K',K, 'datamat',BASE_MAT, 'SignBy',SIGNBY, COV{:});   % -> ROI_MAT
    if DO_BUILD_VOXEL
        ica_build_datamat('voxel','K',K, 'datamat',BASE_MAT, 'SignBy',SIGNBY, COV{:});   % -> VOX_MAT
    end
end

%% 0c. Component selection -----------------------------------------------
% Which of the K fitted components get reported. Has to run BEFORE every step
% that takes 'drop', which is why it sits here rather than at the end: the
% selection is an input to the analyses, not a postscript to them.
% With DO_SELECT off, the cached decision in outputs/ica_component_selection.csv
% is re-used -- so a partial re-run analyses the same component set instead of
% silently reverting to all K.
if DO_SELECT
    RELBAR  = ica_reliability_bar(ROI_MAT,'roi','names',IC_NAMES, ...
        'thr',REL_THR,'order','contrast', COV{:});
    DROP_IC = ica_drop_below(RELBAR, REL_THR, 'Names',IC_NAMES);
else
    DROP_IC = ica_drop_below([], REL_THR, 'Names',IC_NAMES);
end
KEPT_IC = setdiff(1:K, cellfun(@(c) sscanf(c,'IC%d'), DROP_IC));
fprintf('\nreporting %d of %d components (between-study |r| >= %.2f)\n', ...
    numel(KEPT_IC), K, REL_THR);


%% ======================================================================
%  FIGURE A -- what the components are
%  ======================================================================
% All four panels share the rContrast row order set in A2, so a component is in
% the same position in each. rContrast is the correlation of an IC's MAP with
% the grand-mean low-minus-high-pain contrast: positive = that component's
% regions go UP in the average contrast, negative = down. It is a spatial
% quantity, computed at build time, and it orders the rows ONLY -- no test in
% any of these panels depends on it.

%% A1. Slice grid over the kept ICs --------------------------------------
if DO_A1_MAPS
    ica_slice_grid(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'coords',SLICE_COORDS, COV{:});   % -> outputs/fig_ica_slice_grid.*
end

%% A2. Per-IC profile across intervention classes ------------------------
% 'correct',false: the star is a descriptive screen for systematic effects, not
% a per-IC claim, so it goes on uncorrected p.
%
% THE TEST IS A ONE-WAY ANOVA ON THE 43 ARM MEANS, df = (7,35) -- not on
% subjects. The IMAGE, by contrast, is the mean over all subjects in a class.
% So the picture is at subject resolution and the star at acquisition
% resolution, and the gap matters: the Placebo column is 69% one n = 461 arm,
% which the test weights as 1 of 8.
%
% NOTHING IS CENTERED HERE, and it cannot be. Class differences ARE between-arm
% differences, so arm- or study-centering would make every cell exactly zero.
% That also means each cell carries everything that distinguishes those
% acquisitions -- scanner, population, task -- not the intervention alone.
%
% BOTH ORDERINGS ARE DISPLAY ONLY and neither can move an F or a p -- the rows
% are separate tests and the classes enter as a grouping factor.
%   rows    by rContrast, with a separator at the sign change. NB 'visual'
%           (+0.01) and 'sup par' (-0.01) are near-orthogonal to the contrast,
%           so their block is arbitrary; sorting (rather than grouping) puts
%           them either side of the separator where that is visible.
%   columns by class mean NPS, most negative first -- Remifentanil (-31.1),
%           Conditioning (-16.2), Mindfulness (-14.8), Social (-4.7),
%           Placebo_C (-2.5), Cognitive (-2.4), Placebo (-1.4), Control
%           (+5.3). Arm-averaged, the same unit as the test; the subject-mean
%           ordering is identical, so nothing hinges on that choice.
if DO_A2_CLASSPROF
    ica_class_profiles(ROI_MAT,'names',IC_NAMES,'comps',KEPT_IC, ...
        'correct',false,'order','contrast','classorder','nps', COV{:});
end

%% A3. IC score similarity -----------------------------------------------
% Correlation matrix of the subject loadings. The maps are the ICA sources, so
% corr(ica_maps') is ~0 by construction and carries no information -- this is
% the only place redundancy between components could show up, and a low ceiling
% here is evidence that K is not over-factoring.
%
% SIGNIFICANCE IS OVER ARMS, not subjects: per-arm correlation, Fisher-z, a
% one-sample t over the 34 arms with n >= 20, BH across the 36 pairs.
% Non-significant pairs are FADED rather than blanked (the r is still an
% estimate). Testing over 1758 subjects instead would make the critical |r|
% 0.047 and pass 29 of 36, including one pair at r = -0.05.
%
% The left strip is rContrast in a blue-yellow scale, deliberately unlike the
% matrix's blue-white-red so the two are not read on one scale.
if DO_A3_SCORESIM
    ica_score_similarity(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'order','contrast','sigunit','arm','signstrip',true, COV{:});
end

%% A4. IC pain beta vs signature correlation -----------------------------
% LEFT axis: standardized within-study beta for predicting PAIN (note the sign
% -- the outcome is -analgesia), from a JOINT model of all 9 ICs, so each beta
% is adjusted for the other eight.
% RIGHT axis: corr(IC SCORES, subject NPS/SIIPS) -- a score-level quantity, not
% a map overlap -- arm-averaged with +-SE over the 33 usable arms.
%
% THE TWO SETS OF BARS ARE NOT COMPARABLE IN WIDTH. The signature bars are
% across arms; the beta bars are OLS over subjects and so ignore the
% clustering. The beta df also omits the 37 means the study-centering consumed.
% Both are stated in the function help; neither changes a conclusion.
if DO_A4_PAINSIG
    ica_ic_pain_vs_signature(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'order','contrast','sigerr','arm', COV{:});
end


%% ======================================================================
%  FIGURE B -- the coupling topology
%  ======================================================================
% Coupling here is the correlation between IC SCORES ACROSS SUBJECTS within a
% study -- co-expression, not temporal connectivity. Say that explicitly in the
% caption; "coupling" will otherwise be read as the functional-connectivity
% kind.

%% B1. MDS coupling graph + per-class minis ------------------------------
% BACKBONE: significant coupling edges over all subjects. MINIS: one per class,
% showing that class's coupling MINUS the across-class mean, with every edge
% above thr drawn SOLID -- significant ones at full width, the rest thinner and
% fainter, so the strong edges sit in the pattern they belong to rather than
% being hidden.
%
% 'layout','mds' places nodes by classical MDS on d = sqrt(2(1-r)), a true
% Euclidean metric, so edge length and edge weight agree and anticorrelated
% components are far apart rather than on top of each other (the force layout
% took abs(r) and did the opposite). The 2-D fit is printed -- read it, because
% the coupling geometry is close to full-dimensional and no 2-D map is faithful.
%
% 'permunit','arm' shuffles whole arms, not subjects: with study nearly
% confounded with intervention, a subject-level null is the wrong exchangeability.
if DO_B1_GRAPH
    ica_coupling_graph(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nperm',5000,'permunit','arm','correct',false,'fdr',0.05,'layout','mds');
end

%% B2. Arm-level participation ratios ------------------------------------
% Do interventions differ in the ORGANISATION of their coupling reconfiguration
% -- how many edges move (PR_edge) and how many independent modes that amounts
% to (PR_eig)?
%
% THE ANSWER: PR_eig yes, PR_edge no.
%   PR_eig   F(7,35) = 3.32, p = .0082, arm-label permutation p = .0084,
%            ICC = 0.30. Robust to dropping any single arm (worst p = .021).
%            Remifentanil and Mindfulness reconfigure through ~2.6 modes,
%            Social and Placebo through ~4.2.
%   PR_edge  F = 0.61, p = .745, ICC = 0.000. Not marginal -- flat.
%
% PR_eig is the one that matters anyway: it is invariant to the ICA basis,
% whereas PR_edge is a claim about the particular components we extracted.
%
% CAVEAT TO REPORT WITH IT: dropping the Placebo class takes PR_eig to p = .074,
% so the result leans on Placebo being distinctly fragmented. Every other class
% can be dropped and it survives.
%
% ICC = (F-1)/(F+nbar-1) is a transform of F, NOT a second result, and a
% negative value for PR_edge is normal when F < 1.
%
% No minimum arm size -- all 43 arms. The effect strengthens as noisy small arms
% are removed (F 3.32 -> 4.58 dropping the 3 smallest -> 4.76 at n >= 20), which
% is the direction a real effect moves and a small-n artifact would not.
%
% 'laplacian',true is a sensitivity check, off by default: the only Laplacian
% measures that work are the same PR statistic after a monotone reweighting
% (r ~ 0.92 with PR_eig). It does establish that taking |r| destroys the effect
% -- the result is in the SIGNED structure -- and that the Fiedler value is
% null under every weighting.
if DO_B2_PR
    ica_coupling_pr(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nperm',5000,'nboot',1000, COV{:});   % -> outputs/fig_ica_coupling_pr.*
end

%% B2b. Which component carries the dimensionality effect ----------------
% Drop one component, rebuild every arm's Dev from the remaining 8, recompute
% PR_eig and redo the same one-way ANOVA. A component whose removal kills the
% effect was carrying it.
%
% COMPARE THE NINE DROPS WITH EACH OTHER, NOT WITH THE FULL SET: removing a
% component takes Dev from 9x9 to 8x8, so some change in F is expected from the
% lost dimension alone and is common to all nine. The full-set line is drawn
% for reference and labelled as such.
%
% RESULT: sup par carries it. Without sup par the effect collapses to p = .21;
% without visual or thal it drops to p ~ .07. Three of nine drops lose
% significance. At the other end, removing vmpfc-amg makes the effect STRONGER
% than the full set (p = .0025 vs .0082), so that component is adding noise to
% the class contrast rather than signal.
%
% TWO SENSES OF "IMPORTANT" AND THEY DISAGREE. Participation -- a component's
% share of ||Dev||^2, or its loading on each arm's leading eigenvector -- is not
% importance: Spearman between participation share and the p it leaves behind
% is only +0.23. vmpfc-amg has one of the highest participation shares (0.126)
% and is the single least important component for the class effect.
%
% NO P-VALUE IS ATTACHED TO "sup par IS THE MOST IMPORTANT". That is the argmax
% of nine dependent statistics on one dataset. The defensible claims are the
% ranking and the count of drops that lose significance.
% ERROR BARS ARE A BOOTSTRAP OF THE PLOTTED STATISTIC, NOT A CI. -log10 p is a
% statistic and has a sampling distribution worth seeing, but there is no
% population value for an interval to cover -- do not read one crossing the
% alpha line as a test. They come out very wide (sup par [0.20, 4.70], i.e. p
% from 0.6 to 2e-5), which is the honest message: any single leave-one-out p is
% unstable under resampling.
%
% THE STABLE PART IS THE RANKING, so the bootstrap also records how often each
% component is the most damaging drop. sup par wins 46% of replicates with mean
% rank 2.4; the next best are thal 17% and visual 13%, everything else <= 7%.
% That -- not "sup par carries it" -- is the claim the data support.
%
% BOOTSTRAP THE ARMS, NOT THE STUDIES. Three classes have only three arms, so an
% unrestricted study resample leaves a class with <2 arms and the ANOVA
% undefined 60% of the time; the surviving replicates are a biased subset.
% Resampling arms WITHIN class preserves the design and discards none. The two
% agree (sup par 50% vs 48% in an earlier study-bootstrap run), which is why
% 'study' is kept as a cross-check rather than removed.
if DO_B2B_LOIO
    ica_pr_loio(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nperm',2000,'nboot',2000,'bootunit','arm', ...
        'order','importance', COV{:});   % -> outputs/fig_ica_pr_loio.*
end

%% B3. MDS / SVD biplot (alternate geometry for B1) ----------------------
% Two panels: classical MDS of the IC coupling (same metric as B1), and an SVD
% biplot of the intervention x IC profile table. Kept separate from B1 because
% it is a candidate for the SAME panel -- decide which geometry goes in the
% paper and drop the other, rather than showing both.
%
% The superseded ica_biplot_graph put ICs and intervention means in ONE force
% layout, which requires IC-IC and IC-intervention weights to be the same kind
% of number. They are not. Do not go back to it.
if DO_B3_BIPLOT
    ica_biplot_mds(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'sigunit','arm','nperm',5000, COV{:});   % -> outputs/fig_ica_biplot_mds.*
end


%% ======================================================================
%  SUPPLEMENT
%  ======================================================================

%% S1. Split-half stability sweep over K ---------------------------------
% The evidence for K, and the figure to show if a reviewer asks. 'study' is the
% criterion that decides; 'subject' is the optimistic bound, and the gap
% between them is how much apparent reproducibility is within-study.
if DO_S1_STABILITY
    KSWEEP = [6 8 10 12 14 16 18 20];
    ica_stability('roi','Ks',KSWEEP,'nRep',15,'Split','study',  COV{:});  % -> ..._roi_bystudy.*
    ica_stability('roi','Ks',KSWEEP,'nRep',15,'Split','subject',COV{:});  % -> ..._roi.*
    if DO_BUILD_VOXEL
        ica_stability('voxel','Ks',[15 20],'nRep',6,'Split','study', COV{:});
    end
end

%% S2. Within- vs between-study reliability bars -------------------------
% Produced as a side effect of DO_SELECT; this re-runs it standalone when the
% selection is being read from cache.
% Three granularities per component -- within-study (across PEOPLE), between-arm
% (across ACQUISITIONS) and between-study (across PAPERS) -- with the REL_THR
% line drawn so the figure shows what the cut kept. Between-arm and
% between-study should be close, since 31 of 37 studies contribute one arm.
if DO_S2_RELBAR && ~DO_SELECT
    ica_reliability_bar(ROI_MAT,'roi','names',IC_NAMES, ...
        'thr',REL_THR,'order','contrast', COV{:});
end

%% S3. Per-IC energy + reliability table ---------------------------------
if DO_S3_TABLE
    ica_reliability(ROI_MAT,'roi', COV{:});   % -> outputs/ica_reliability_roi.csv
end

%% S4. Component montages (sheets of 5) ----------------------------------
if DO_S4_MONTAGE
    if DO_BUILD_VOXEL
        ica_montages(VOX_MAT,'voxel','perImage',5, COV{:});
    end
    ica_montages(ROI_MAT,'roi',  'perImage',5, COV{:});
end

%% S5. IC pain betas, with vs without NPS/SIIPS --------------------------
% Does an IC still predict pain once the signatures are in the model?
if DO_S5_ICBETAS
    ica_ic_pain_betas(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);
end

%% S6. Per-edge arm-level model ------------------------------------------
% WHICH SINGLE CONNECTIONS differ by intervention. 34 arms x 36 edges, Fisher-z
% outcome, one-way per edge df = (7,26), BH + max-F permutation.
% DOCUMENTED NULL: 6/36 at uncorrected p < .05 (1.8 expected), 0/36 after BH,
% 0/36 after max-F, best-edge omnibus p = .579. This is the companion to B2 and
% the two cohere: no single connection carries a detectable difference, but the
% ORGANISATION of the reconfiguration does. Report it as the negative control.
if DO_S6_EDGELMM
    ica_edge_lmm(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);
end

%% S7. Valence biplot ----------------------------------------------------
% 'flipics',false: the ICs keep their delivered polarity, so an arrow pointing
% into the negative quadrant is a pain-coding component, not a plotting error.
if DO_S7_VALENCE
    ica_valence_biplot('datamat',ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'flipics',false, COV{:});
end

%% S8. Cross-validated pain prediction -----------------------------------
% Does any IC/network feature beat NPS+SIIPS for within-study subjective pain?
if DO_S8_CVPAIN
    ica_cv_pain(ROI_MAT,'drop',DROP_IC);
end

%% S9. Superseded coupling analyses --------------------------------------
% BOTH ARE KEPT AS DOCUMENTED DEAD ENDS, not as results.
%   ica_coupling_style  pools subjects to ONE matrix per class: 8 numbers, no
%       replication, and a different estimand (PR(mean) is not mean(PR); the
%       two correlate only r = 0.57 across classes). B2 supersedes it.
%   ica_coupling_pseudo jackknife pseudo-values. Does not work, for a
%       structural reason worth keeping: every subject in a class gets ~the
%       same pseudo-value because the statistic pooled that class's arms, so
%       the (1|arm) variance component collapses and the LMM reverts to OLS
%       over 1758 "independent" subjects. It cross-checks itself and warns.
if DO_S9_SUPERSEDED
    ica_coupling_style(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'resample','subject', COV{:});
    ica_coupling_pseudo(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);
end


%% S10. Per-component intraclass correlations ---------------------------
% DRAWS THE ARM ICC ONLY ('kind','arm'), as vertical bars in the Figure A row
% order. The class ICC is still computed and written to the CSV; pass
% 'kind','both' to draw it too. Two different quantities:
%   ARM ICC    of a component's subject variance, how much is between ARMS?
%       This is the clustering coefficient -- the number that justifies every
%       arm-level choice in this pipeline. Here it runs 0.02 (visual) to 0.15
%       (acc, insula), i.e. design effects of 1.9 to 6.5: in the worst case a
%       1758-subject sample carries the information of ~270 independent ones.
%   CLASS ICC  of the 43 ARM-MEAN variance, how much is between the 8 classes?
%       The effect-size companion to the A2 ANOVA -- and EXACTLY a transform of
%       its F, (F-1)/(F+n0-1), so it is not a second result. Quote it beside
%       the F, never as independent support.
%
% NEGATIVE ICCs ARE NOT CLAMPED: the estimator goes negative when F < 1, which
% is a real outcome, and clamping would bias any average over components.
%
% ERROR BARS ARE THE ARM CLUSTER BOOTSTRAP, NOT A SUBJECT BOOTSTRAP, and the
% function demonstrates why rather than asserting it. Both ICCs are ratios of
% BETWEEN-group variance, so resampling subjects WITHIN an arm carries no
% information about them -- it only adds a second layer of noise to each arm
% mean. Measured: the subject bootstrap biases the arm ICC up by +0.030, more
% than half the interval width, so 6 of 9 subject-bootstrap intervals do not
% contain their own point estimate (0 of 9 for the arm bootstrap). Both are
% computed, printed side by side and saved; the comparison is the lesson.
% THE STAR MARKS ICC > 0 AND MARKS ALL NINE, so read the height, not the star.
% The exact test is F(42,1715); an ICC of 0.023 already gives F = 1.89,
% q = 5e-4, and the top three are at q < 1e-300. "Every component clusters" is
% the honest reading; what varies is the MAGNITUDE, and a design effect of 1.9
% versus 6.5 has very different consequences for any subject-level model.
if DO_S10_ICC
    ica_icc_bars(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nboot',2000,'bootunit','arm','order','contrast','kind','arm', COV{:});
end


%% S11. Reliability and clustering, compact ------------------------------
% THE PAPER VERSION of S2 and S10: one figure, two ranked bar panels, over ALL
% components including the one the selection drops -- a figure that has already
% removed it cannot show why it was removed.
%   LEFT   between-study split-half reliability, the most conservative
%          granularity and the one REL_THR applies to, with the threshold drawn.
%   RIGHT  between-arm ICC, the clustering coefficient.
%
% It recomputes nothing: both panels come from ica_reliability_bar and
% ica_icc_bars called with 'plot',false, so there is one implementation of each
% statistic and this cannot drift from S2/S10.
%
% EACH PANEL IS RANKED BY ITS OWN VALUE ('sort','each'), so both read as
% decreasing orders -- at the cost that a component is NOT in the same position
% in the two panels. 'sort','shared' aligns them on the reliability order.
%
% THE ERROR BARS ARE DIFFERENT OBJECTS: SD across splits on the left, a 95% arm
% cluster bootstrap on the right. Do not compare their widths.
%
% The two are near-independent on this data (Spearman -0.27 over 10 components):
% a component can be highly reproducible and barely clustered (visual: 0.89 and
% ICC 0.02) or the reverse (acc: 0.49 and ICC 0.15).
if DO_S11_RELICC
    ica_rel_icc_bars(ROI_MAT,'names',IC_NAMES,'drop',{}, ...
        'thr',REL_THR,'sort','each','nRep',15,'nboot',2000, COV{:});
end


%% ======================================================================
%  PUBLISH
%  ======================================================================
% OFF by default, and that is deliberate: data/datamat.mat is a hand-published
% snapshot rather than a live mirror, so a re-fit cannot silently change what
% the display and decoding analyses are looking at. ica_publish_datamat backs
% up the outgoing snapshot and refuses to publish if run_displays' positional
% coordinate slice (VariableNames(14:end-1)) is not exactly the set REL_THR
% retained -- the failure that slice cannot detect on its own.
if DO_PUBLISH
    ica_publish_datamat('From',ROI_MAT,'To',DISP_MAT);
end

fprintf('\n############ RUN_ICA done ############\n');
if exist(ROI_MAT,'file')==2 && ~DO_PUBLISH
    fprintf(['\nrun_displays.m reads %s, a published snapshot rather than a ' ...
             'live mirror.\nTo promote this ICA solution to it:\n' ...
             '    ica_publish_datamat()      %% checked + backs up the old one\n'], ...
             DISP_MAT);
end
