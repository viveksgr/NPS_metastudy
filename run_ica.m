%% RUN_ICA  Master driver for the ICA pathway pipeline (run from repo root).
%
% Reproduces the ICA analyses end to end:
%   1. Build ICA datamats (ROI-averaged and voxelwise) from data/contrast_cells.mat
%   2. Split-half stability sweep (how many components are reproducible)
%   3. Brain montages of the components, in sheets of 5
%   4. Force-directed IC-IC coupling graph + per-intervention minis
%   5. Compact 2xK slice grid (one representative slice per IC) for the paper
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
% Outputs land in outputs/. Heavy steps (voxel build/stability, montages) take a
% few minutes each; toolbox loads (atlas, voxel template) are cached in
% outputs/ica_cache/ so re-runs are fast. Set steps you don't need to false.

clc; setup; ica_add_toolboxes;

DO_BUILD     = true;    % 1. build datamats  (voxel build ~1 min + 3.5GB load)
DO_STABILITY = true;    % 2. stability sweep (slow: many ICA fits)
DO_TABLE     = true;    % 3. per-IC energy + reliability table
DO_MONTAGE   = true;    % 4. montages
DO_GRAPH     = true;    % 5. coupling graph
DO_SLICEGRID = true;    % 6. compact 2x9 slice grid (paper figure)
DO_CVPAIN    = true;    % 7. cross-validated pain prediction (network features vs NPS/SIIPS)
DO_ICBETAS   = true;    % 8. IC beta weights for pain, with vs without NPS/SIIPS
DO_ICSIG     = true;    % 9. IC pain beta vs signature correlation (dual axis)
DO_RELBAR    = true;    % 10. within- vs between-study reliability bars (re-runs ICA, ~1-2 min)
DO_CLASSPROF = true;    % 11. per-IC profile across the 8 intervention classes
DO_VALENCE   = true;    % 12. valence biplot (analgesia pos/neg-coding ROI space)
K = 10;

BASE_MAT = nps_path('data/datamat_base.mat');                       % from build_dataframes
ROI_MAT = nps_path('data/datamat_ica/datamat.mat');
VOX_MAT = nps_path('data/datamat_ica_voxel/datamat_ica_voxel.mat');
DISP_MAT = nps_path('data/datamat.mat');                            % what run_displays reads

assert(exist(BASE_MAT,'file')==2, ...
    'run_ica: %s not found -- run build_dataframes first.', BASE_MAT);

% --- IC labelling + figure config (single source of truth) --------------
% IC10 is unreliable + low energy, so it is dropped from the 9-node graph and
% the slice grid. IC_NAMES are indexed by IC number (so they survive dropping).
DROP_IC  = {'IC10'};
IC_NAMES = {'pag-br','l-br','nps_IC','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'};

% Representative slice per KEPT IC (mm), one row per IC in kept order; NaN row =
% auto-pick that IC's peak-|z| voxel. Overrides below chosen by hand:
%   IC3 (nps)    -> sagittal x=36 / axial z=44 : shows the negative parietal ROIs
%   IC6 (visual) -> sagittal x=-18 / axial z=22: superior occipital blob
SLICE_COORDS = nan(numel(IC_NAMES),3);
SLICE_COORDS(3,:) = [ 36 -58 44];
SLICE_COORDS(6,:) = [-18 -94 22];

%% 1. Build ICA datamats -------------------------------------------------
if DO_BUILD
    ica_build_datamat('roi',  'K',K, 'datamat',BASE_MAT);   % -> ROI_MAT
    ica_build_datamat('voxel','K',K, 'datamat',BASE_MAT);   % -> VOX_MAT (needs CanlabCore)
end

%% 2. Split-half stability ----------------------------------------------
if DO_STABILITY
    ica_stability('roi',  'Ks',[10 15 20 25],'nRep',15);   % -> outputs/fig_ica_stability_roi.png
    ica_stability('voxel','Ks',[15 20],      'nRep',6);    % -> outputs/fig_ica_stability_voxel.png
end

%% 3. Per-IC energy + reliability table ---------------------------------
if DO_TABLE
    ica_reliability(ROI_MAT,'roi');   % -> outputs/ica_reliability_roi.csv (energy%, reliability)
end

%% 4. Component montages (sheets of 5) ----------------------------------
if DO_MONTAGE
    ica_montages(VOX_MAT,'voxel','perImage',5);   % fig_ica_vox_montages_IC1-5 / 6-10 / 11-15
    ica_montages(ROI_MAT,'roi',  'perImage',5);   % fig_ica_roi_montages_IC1-5 / 6-10 / 11-15
end

%% 5. IC-IC coupling force-directed graph -------------------------------
if DO_GRAPH
    ica_coupling_graph(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'nperm',1000,'fdr',0.05,'correct',false);   % 9-node graph; permutation-significant edges
end

%% 6. Compact 2x9 slice grid (paper figure) -----------------------------
if DO_SLICEGRID
    ica_slice_grid(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES, ...
        'coords',SLICE_COORDS);   % -> outputs/fig_ica_slice_grid.png
end

%% 7. Cross-validated pain prediction -----------------------------------
% Does any IC/network feature beat NPS+SIIPS for within-study subjective pain?
if DO_CVPAIN
    ica_cv_pain(ROI_MAT,'drop',DROP_IC);   % -> outputs/fig_ica_cv_pain.png
end

%% 8. IC beta weights for pain (with vs without NPS/SIIPS) --------------
if DO_ICBETAS
    ica_ic_pain_betas(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);   % -> outputs/fig_ica_ic_pain_betas.png
end

%% 9. IC pain beta vs signature correlation (dual axis) -----------------
if DO_ICSIG
    ica_ic_pain_vs_signature(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES);   % -> outputs/fig_ica_ic_pain_vs_signature.png
end

%% 10. Within- vs between-study IC reliability --------------------------
if DO_RELBAR
    ica_reliability_bar(ROI_MAT,'roi','names',IC_NAMES);   % -> outputs/fig_ica_reliability_bar.png
end

%% 11. Per-IC profile across intervention classes -----------------------
if DO_CLASSPROF
    ica_class_profiles(ROI_MAT,'names',IC_NAMES);   % -> outputs/fig_ica_class_profiles.png
end

%% 12. Valence biplot: analgesia pos/neg-coding ROI space ---------------
if DO_VALENCE
    ica_valence_biplot('datamat',ROI_MAT,'drop',DROP_IC,'names',IC_NAMES,'flipics',false);   % -> outputs/fig_ica_valence_biplot.png
end

fprintf('\n############ RUN_ICA done ############\n');
if exist(ROI_MAT,'file')==2
    fprintf(['\nrun_displays.m reads %s, which is a published snapshot rather ' ...
             'than a live mirror.\nTo promote this ICA solution to it:\n' ...
             '    copyfile(''%s'', ''%s'')\n'], DISP_MAT, ROI_MAT, DISP_MAT);
end

%% ICA Biplot (ICs + intervention means; permutation-significant edges)
ica_biplot_graph(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES,'nperm',1000,'fdr',0.05,'thr',0.2,'signatures',false)