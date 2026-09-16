%% RUN_ICA  Master driver for the ICA pathway pipeline (run from repo root).
%
% Reproduces the ICA analyses end to end: build the datamat, sweep K, select the
% reproducible components, then every downstream figure on that selection.
%
% ========================= HOW K = 18 WAS CHOSEN =========================
% K is fitted, not interpreted. How many components to FIT and how many to
% REPORT are two separate decisions, and conflating them is what produced the
% previous K = 10 solution.
%
% 1. THE CRITERION. Split the data in half, run ICA on each half, match the two
%    sets of maps one-to-one by |spatial correlation|, and count the components
%    that reproduce. The split must be BY STUDY -- disjoint halves of the 37
%    studies, so no study informs both sides. Study is nearly confounded with
%    intervention here, so the older subject-wise split (same studies on both
%    sides) asks only "does this reproduce across people?", which a scanner or
%    single-study signature passes easily. See ica_stability 'Split'.
%
% 2. THE SWEEP (459-ROI coverage-restricted basis, nRep = 15). Components
%    reproducing at |r| >= 0.8 across disjoint study halves:
%       K      6   8  10  12  15  18  20  25  30
%       n      4   4   5   4   5  11  11  11   9
%    Flat at 4-5 up to K = 15, jumps to 11 at K = 18, flat again at 20 and 25,
%    degraded by 30. Mean |r| also peaks at 18, and the subject-wise split
%    agrees. 15 -> 18 is the ONLY step in the sweep that buys anything.
%
% 3. THE RULE. Take the SMALLEST K on the plateau -- parsimony at equal
%    reproducibility, rather than the argmax, which would drift to 20 or 25 on
%    noise. That is K = 18.
%
% 4. WHY NOT JUST FIT A SMALL K. At K <= 15 only 4-5 components reproduce
%    between studies, so a 9- or 10-component solution is ~5 real components
%    plus ~5 noise splits. Those splits are easy to interpret -- a story can be
%    told about any map -- which is exactly the trap. Fitting at 18 lets the
%    components separate cleanly; REL_THR then decides how many are reported.
%
% 5. CAVEAT. n_stable is not monotone in K and the 15 -> 18 jump is abrupt
%    (characteristic of ICA: too-low K forces components to be mixtures that
%    split inconsistently across halves). It is averaged over 15 splits x 2
%    halves, so not a seed artefact, but re-run the sweep at higher nRep before
%    publishing the curve.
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

clc; setup; ica_add_toolboxes;

DO_BUILD     = true;    % 1. build ROI datamat (parcellates data_cell2 if needed)
% 1b. also build (and analyse) the voxelwise datamat -- ~1 min + a 3.5 GB load.
% Off: the ROI basis is what every downstream step here actually uses.
% (%#ok<*UNRCH>: whichever way this is set, the other branch lints unreachable.)
DO_BUILD_VOXEL = false; %#ok<*UNRCH>
DO_STABILITY = true;    % 2. stability sweep over K (slow: many ICA fits)
DO_SELECT    = true;    % 3. within/between-study reliability -> which ICs to keep
DO_TABLE     = true;    % 4. per-IC energy + reliability table
DO_MONTAGE   = false;    % 5. montages
DO_GRAPH     = true;    % 6. coupling graph
DO_SLICEGRID = true;    % 7. compact 2xN slice grid (paper figure)
DO_CVPAIN    = false;    % 8. cross-validated pain prediction (network features vs NPS/SIIPS)
DO_ICBETAS   = true;    % 9. IC beta weights for pain, with vs without NPS/SIIPS
DO_ICSIG     = true;    % 10. IC pain beta vs signature correlation (dual axis)
DO_CLASSPROF = true;    % 11. per-IC profile across the 8 intervention classes
DO_VALENCE   = true;    % 12. valence biplot (analgesia pos/neg-coding ROI space)
DO_SCORESIM  = true;    % 13. IC score similarity matrix (redundancy vs coupling)
DO_COUPSTYLE = false;   % 14. coupling reconfiguration style (exploratory; NULL as of 2026-09-15)
DO_PUBLISH   = false;   % 15. promote this solution to data/datamat.mat (run_displays)

% ======================= THE TWO NUMBERS THAT MATTER =====================
% K        how many components to FIT. Chosen by between-study reproducibility
%          (see the header). Change it only with the sweep in front of you.
% REL_THR  how many to REPORT. A component is kept when it reproduces at
%          |spatial r| >= REL_THR between disjoint halves of the STUDIES.
%          At K = 10 the between-study reliabilities are
%          0.42, 0.53, 0.65, 0.68, 0.72, 0.74, 0.77, 0.81, 0.88, 0.89, so
%          anything in (0.42, 0.53] keeps 9 and drops the one component that
%          does not reproduce. 0.45 and 0.50 give the same answer.
%
%          PUT THE CUT AT A GAP, NOT AT A ROUND NUMBER. That lesson came from
%          K = 18, where the reliabilities were 0.262 then 0.583 ... 0.935 -- a
%          gap of 0.321 against a next-largest of 0.106. A round 0.70 or 0.80
%          there cut into the dense part of the distribution and discarded 3 of
%          the 4 components carrying systematic intervention structure (0.80
%          discarded all 4), including two at 0.58-0.61 that reproduce
%          perfectly respectably. Reliability is a floor for "does this exist",
%          not a ranking of interest -- the most reliable components here are
%          the tiny CSF-adjacent midline ones, which distinguish nothing.
%
% The component COUNT is an output of REL_THR, never an input. Set the
% threshold on its merits and report what it gives; tuning it until the count
% looks right makes the count an assumption rather than a finding. One
% threshold, applied to every figure.
K       = 10;
REL_THR = 0.45;

% SIGN ANCHOR (see ica_build_datamat). 'analgesia' flips every component so its
% LOADINGS correlate positively with the behavioural relief rating -- positive
% score = more analgesia, for every component, which is what lets the class
% image and the pain betas be read in one direction. 'contrast' is the older
% rule and anchors the MAP on the grand-mean contrast instead; the two can
% disagree for a given component, and both correlations are always reported
% (rContrast and rAnalg) so the disagreement stays visible.
%
% Components whose loading-analgesia correlation is not significant are warned
% about BY NAME at build time: their polarity is set by noise and will flip
% between runs. Behavioural correlations here are small (|r| ~ 0-0.2), so
% expect several. Do not read a flagged component's sign as a direction.
SIGNBY  = 'analgesia';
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
% DROP_IC is DERIVED from between-study reliability in step 3, not hard-coded --
% edit REL_THR above, not this list.
%
% IC_NAMES are indexed by IC NUMBER (so they survive dropping). They are
% placeholders until the K = 10 components have been inspected. The K = 18 names
% below are kept only as a record -- they do NOT carry over, because ICA
% components are not nested across K, and neither do the names from the
% pre-coverage-restriction K = 10 fit. Replace entry k with a real label after
% looking at outputs/fig_ica_roi_montages_*; anything left as 'ICk' prints as
% 'ICk'.
% IC_NAMES = cellstr(compose('IC%d', 1:K))';
IC_NAMES = {'pag','sup par','insula','dmn','visual','thal','acc','motor','vmpfc-amg','noise'};
 
% IC_NAMES = {'insula','visual#3','sup par','hypo#2','pag','thal','p-cingulate','fparietal','acc-dm',...
    % 'ifg','acc','vmpfc','visual#2','visual','pons','motor','amyg','hypo'};
DROP_IC  = {};                      % filled in by step 3

% Representative slice per KEPT IC (mm), one row per IC in KEPT order; NaN row =
% auto-pick that IC's peak-|z| voxel. Empty = auto-pick every one, which is
% where this has to start: hand-picked slices are tied to specific components
% and none of the old ones survive the re-fit. Size it to the KEPT count, not K.
SLICE_COORDS = [];

%% 1. Build ICA datamats -------------------------------------------------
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

%% 2. Split-half stability sweep over K ----------------------------------
% This is the evidence for K (see the header). 'study' is the criterion that
% decides; 'subject' is kept as the optimistic bound, and the gap between them
% is itself worth looking at -- it is how much of the apparent reproducibility
% is within-study.
if DO_STABILITY
    KSWEEP = [6 8 10 12 15 18 20 25 30];
    ica_stability('roi','Ks',KSWEEP,'nRep',15,'Split','study',  COV{:});  % -> ..._roi_bystudy.*
    ica_stability('roi','Ks',KSWEEP,'nRep',15,'Split','subject',COV{:});  % -> ..._roi.*
    if DO_BUILD_VOXEL
        ica_stability('voxel','Ks',[15 20],'nRep',6,'Split','study', COV{:});
    end
end

%% 3. Component selection ------------------------------------------------
% Which of the K fitted components get reported. Has to run BEFORE every step
% that takes 'drop', which is why it sits here rather than at the end: the
% selection is an input to the analyses, not a postscript to them.
% With DO_SELECT off, the cached decision in outputs/ica_component_selection.csv
% is re-used -- so a partial re-run analyses the same component set instead of
% silently reverting to all K.
if DO_SELECT
    RELBAR  = ica_reliability_bar(ROI_MAT,'roi','names',IC_NAMES, COV{:});
    DROP_IC = ica_drop_below(RELBAR, REL_THR, 'Names',IC_NAMES);
else
    DROP_IC = ica_drop_below([], REL_THR, 'Names',IC_NAMES);
end
KEPT_IC = setdiff(1:K, cellfun(@(c) sscanf(c,'IC%d'), DROP_IC));
fprintf('\nreporting %d of %d components (between-study |r| >= %.2f)\n', ...
    numel(KEPT_IC), K, REL_THR);

%% 4. Per-IC energy + reliability table ---------------------------------
if DO_TABLE
    ica_reliability(ROI_MAT,'roi', COV{:});   % -> outputs/ica_reliability_roi.csv (energy%, reliability)
end

%% 5. Component montages (sheets of 5) ----------------------------------
if DO_MONTAGE
    if DO_BUILD_VOXEL
        ica_montages(VOX_MAT,'voxel','perImage',5, COV{:});   % fig_ica_vox_montages_IC1-5 / 6-10 / 11-15
    end
    ica_montages(ROI_MAT,'roi',  'perImage',5, COV{:});   % fig_ica_roi_montages_IC1-5 / 6-10 / 11-15
end

%% 6. IC-IC coupling force-directed graph -------------------------------
if DO_GRAPH
    ica_coupling_graph(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nperm',1000,'fdr',0.05,'correct',true);   % permutation-significant edges
end

%% 7. Compact slice grid over the kept ICs (paper figure) ---------------
if DO_SLICEGRID
    ica_slice_grid(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'coords',SLICE_COORDS, COV{:});   % -> outputs/fig_ica_slice_grid.png
end

%% 8. Cross-validated pain prediction -----------------------------------
% Does any IC/network feature beat NPS+SIIPS for within-study subjective pain?
if DO_CVPAIN
    ica_cv_pain(ROI_MAT,'drop',DROP_IC);   % -> outputs/fig_ica_cv_pain.png
end

%% 9. IC beta weights for pain (with vs without NPS/SIIPS) --------------
if DO_ICBETAS
    ica_ic_pain_betas(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);   % -> outputs/fig_ica_ic_pain_betas.png
end

%% 10. IC pain beta vs signature correlation (dual axis) ----------------
if DO_ICSIG
    ica_ic_pain_vs_signature(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);   % -> outputs/fig_ica_ic_pain_vs_signature.png
end

%% 11. Per-IC profile across intervention classes -----------------------
% 'correct',false: the star is a descriptive screen for systematic effects, not
% a per-IC claim, so it goes on uncorrected p. Rows are ordered by profile
% similarity for readability only -- nothing is clustered or grouped.
if DO_CLASSPROF
    ica_class_profiles(ROI_MAT,'names',IC_NAMES,'comps',KEPT_IC, ...
        'correct',false,'order','profile', COV{:});   % -> outputs/fig_ica_class_profiles.png
end

%% 12. Valence biplot: analgesia pos/neg-coding ROI space ---------------
if DO_VALENCE
    ica_valence_biplot('datamat',ROI_MAT,'drop',DROP_IC,'names',IC_NAMES,'flipics',false, COV{:});   % -> outputs/fig_ica_valence_biplot.png
end

%% 13. IC score similarity ----------------------------------------------
% Correlation matrix of the subject loadings. The maps are the ICA sources, so
% corr(ica_maps') is ~0 by construction and carries no information -- this is
% the only place redundancy between components could show up, and a low ceiling
% here is evidence that K is not over-factoring.
if DO_SCORESIM
    ica_score_similarity(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);   % -> outputs/fig_ica_score_similarity.png
end

%% 14. Coupling reconfiguration style -----------------------------------
% Do interventions differ in HOW they reconfigure coupling -- focal vs diffuse
% (PR_edge), one coherent subnetwork mode vs several (PR_eig) -- rather than
% just in which edges move?
%
% OFF by default because the answer is currently NO. All 8 classes sit inside
% the permutation null on both axes, under an arm cluster bootstrap AND a
% subject bootstrap widened by the measured design effect, so the null is not
% an artifact of the resampling choice. The binding limit is arms per class
% (3,3,3,4,4,7,8,11): a reconfiguration style cannot be characterised from
% three acquisitions. Kept because the machinery is right and the question is
% good -- the powered version is a pooled 2-group contrast (expectancy =
% Placebo+Placebo_C+Conditioning, 23 arms, vs self-regulation =
% Cognitive+Mindfulness, 11 arms).
%
% NB the permutation null sits MID-RANGE (PR_edge ~13 of 36, PR_eig ~4 of 9),
% not at the extremes, so raw PR values mean nothing without it.
if DO_COUPSTYLE
    ica_coupling_style(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'resample','subject', COV{:});   % -> outputs/fig_ica_coupling_style.png
end

%% 15. Publish the snapshot run_displays reads --------------------------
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

%% ICA Biplot (ICs + intervention means; permutation-significant edges)
ica_biplot_graph(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES,'nperm',1000,'fdr',0.05,'thr',0.15,'signatures',false);