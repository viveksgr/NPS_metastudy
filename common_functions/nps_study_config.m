function cfg = nps_study_config(varargin)
% NPS_STUDY_CONFIG  Single source of truth for the study/intervention spec.
%
%   cfg = nps_study_config()
%   cfg = nps_study_config('Strict',true)     % error (not warn) on label drift
%
% Everything hard-coded about the dataset lives here: where the raw study
% folders are, which contrast column to pull from each study, which contrasts
% need their sign flipped, which intervention is excluded, and the hand-curated
% paper-level StudyID. Every consumer (build_dataframes and the run_* analyses)
% reads it from this one function, and it self-validates on the way out so a
% stale edit fails here rather than silently downstream.
%
% THE NEURAL-ONLY ARM (43 interventions, one without behaviour)
%   All 43 contrasts described by the harvest specs (ccode/Idx/idx_vec) are
%   RETAINED. Contrast 3 -- study folder becker_2016_pain_control, labelled
%   Brascher_2016_control (Control) -- has imaging for 22 subjects but no
%   behavioural ratings: its canlab_dataset carries a 22x7 Subj_Level.data whose
%   every column is NaN, so NPSMS_harvest_canlab_cols returns n = 0 for it.
%
%   It is kept because nearly every analysis here is neural-only (signatures,
%   ICA, the ROI axes, and in particular anything leave-one-study-out), and
%   those all gain a study from it. Only correlations with behaviour cannot use
%   it. So tbl2 has 43 intervention blocks / 1758 rows, and this arm's
%   `analgesia` cells are NaN.
%
%   CONSEQUENCE FOR CONSUMERS: any analysis touching behaviour must take the
%   complete-case subset explicitly, with `[~, T] = has_behavior(T);` as its
%   first line. Neural-only analyses take all the rows and must NOT filter.
%   fitlme and corr(...,'rows','complete') would drop the NaN rows themselves,
%   but fitcdiscr, the CV splits, zscore and the readout fits do not, and they
%   fail in three different ways -- an error, a NaN result, or a silently
%   shifted fold -- so the filter is explicit rather than implicit.
%
%   Historical note: earlier versions dropped this arm outright, giving 42
%   interventions / 1736 subjects, and the old Basic_code.m did it late via
%   `rem_st = 3` against 43-wide arrays. Anything cached under those counts
%   (data/datamat.mat, the old datamat_ica) is on the 42 layout.
%
% STUDYID IS AN EXTERNAL INPUT, NOT DERIVED
%   cfg.StudyID is the paper-level mapping curated by hand in
%   worksheets/Study_summary_completedx2.xlsx and is read from there. It is NOT
%   the naive per-folder running index: it merges arms of the same paper, so 42
%   interventions collapse to 36 studies. Notably intervention 26
%   (Atlas_2012_placebo) maps back to study 2 (Atlas_2012_remifentanil) and 28
%   (Bingel_2011_placebo) to study 4 -- the remifentanil crossovers. Do not try
%   to regenerate it from Idx; the running index gives 39 studies and misaligns.
%
%   The sheet still has only the 42 arms with a curated row, so the no-sheet
%   arm has no curated id and one is spliced in at its index with the value in
%   cfg.noBehavStudyID. Existing ids are arbitrary labels, so a fresh id past
%   the current maximum leaves every other study's id untouched. Adding a real
%   row to the worksheet is the durable fix; then drop the splice.
%
% Fields
%   .studydir/.studydir2  raw study roots (non-placebo / Zunhammer placebo)
%   .labelsFile .worksheet  label .mat and the curation spreadsheet
%   .ccode .Idx           per-study behavioural / imaging column picks (43-set)
%   .idx_vec              sign per non-placebo contrast (+1 = low-minus-high pain)
%   .nplac                number of Zunhammer placebo studies (appended, no flip)
%   .noBehavIdx .noBehavReason  the retained arms that have no behaviour, and why
%   .noSheetIdx           the arm with no worksheet row (a subset of noBehavIdx)
%   .noBehavStudyID       the paper-level id spliced in for that arm
%   .ColNames .Group_labels .StudyID    43-long, canonical order
%   .GRP                  the 8 class names, MATLAB-safe (Placebo_C not Placebo+C)
%   .cl_mat               8x3 group colours used by every figure
%   .nInterv .nStudy .nGroup
%
% See also BUILD_DATAFRAMES, BUILD_BEHAVIORAL_MATRIX, BUILD_CONTRAST_OBJECTS.

p = inputParser;
addParameter(p,'Strict',false,@islogical);
parse(p,varargin{:});

DB = 'C:\Users\sgrvi\Dartmouth College Dropbox\Vivek Sagar\Sagar_2025_Pain_Intervention_Meta_Analysis_PIMA';

cfg = struct();
cfg.studydir   = fullfile(DB,'Data','subjectlevel','included_studies');
cfg.studydir2  = fullfile(DB,'Data','subjectlevel','zunhammer2018_studies');
cfg.labelsFile = fullfile(DB,'Data','Postprocessing','labels_update9.mat');
cfg.ratingSort = fullfile(DB,'Data','Postprocessing','ratings_sort.mat');
cfg.worksheet  = nps_path('worksheets/Study_summary_completedx2.xlsx');
cfg.wsSheet    = 'Studies';

% ---- harvest specs, one cell per study folder (alphabetical, 22 folders) ----
% Scalars keep their brackets so the two specs read as aligned tables of index
% vectors alongside the 1:2 ranges.
%#ok<*NBRAK>
% ccode = behavioural Subj_Level column(s); Idx = imaging contrast column(s).
cfg.ccode = {[1],[3],[4],[21],[1],[12],[1:2],[1],[1:2],[17],[9],[19], ...
             [1],[3],[1:2],[1:2],[1],[1],[1],[1],[1],[1]}';
cfg.Idx   = {[1],[1],[1],[2],[1],[6],[1:2],[1],[1:2],[3],[1],[1], ...
             [1],[1],[1:2],[1:2],[1],[2],[1],[1],[1],[1]}';

% +1 where the stored contrast is already low-minus-high pain (analgesia),
% -1 where it must be flipped. One entry per non-placebo contrast (43-set).
cfg.idx_vec = [-1 1 1 1 -1 1 1 1 1 1 1 -1 -1 1 1 1 -1 -1 1 1 1 -1 1 1 1 1]';
cfg.nplac   = 17;      % Zunhammer placebo studies: already analgesia-signed

% Retained, not dropped: imaging is fine, no usable behavioural ratings.
%   3  Brascher_2016_control      -- Subj_Level.data is all-NaN upstream (n=0 ratings)
%   22 Roy_2009_emotionModulation -- the only pain-rating variable that exists for this
%      study is the MEAN-CENTRED regressor from the paper's Fig 2C analysis. Centring
%      alone would be recoverable, but the ratings were rescaled as well, and published
%      information bounds the arm's d only to [0.96, 2.85] -- about 3.3 between-arm SDs,
%      so it cannot be placed. See outputs/literature_check_all_arms.md, D5/D5a/D5b.
%      Its imaging (neg_vs_pos, the paper's own primary contrast, chosen to control
%      arousal) is unaffected and is kept.
cfg.noBehavIdx     = [3 22];
cfg.noBehavReason  = ['Brascher_2016_control (all-NaN ratings upstream) and ' ...
                      'Roy_2009_emotionModulation (only a mean-centred, rescaled ' ...
                      'regressor exists; d bounded to [0.96,2.85], unusable)'];

% The arm with no row in the curation worksheet. NOT the same set as noBehavIdx:
% Roy has a curated StudyID and stays in the sheet, it simply has no ratings.
% Only Brascher needs an id spliced in.
cfg.noSheetIdx     = 3;
cfg.noBehavStudyID = 37;   % own paper; not in the worksheet, see above

% ---- 8 classes + palette (order = sorted unique, matches every plot) ----
cfg.GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
           'Placebo','Placebo_C','Remifentanil','Social'};
cfg.cl_mat = [  0 113 188
              216  82  24
              236 176  31
              125  46 141
              118 171  47
               76 189 237
              161  19  46
              247 129 191]/255;

% ---- labels: read the 43-set, apply the drop ----
assert(exist(cfg.labelsFile,'file')==2, ...
    'nps_study_config: labels file not found:\n  %s', cfg.labelsFile);
L = load(cfg.labelsFile,'ColNames','Group_labels');
CN = L.ColNames(:); GL = L.Group_labels(:);
nRaw = numel(cfg.idx_vec) + cfg.nplac;                 % 26 + 17 = 43
assert(numel(CN)==nRaw && numel(GL)==nRaw, ...
    ['nps_study_config: labels file has %d ColNames / %d Group_labels but the ' ...
     'harvest specs describe %d contrasts (%d non-placebo + %d placebo).'], ...
    numel(CN), numel(GL), nRaw, numel(cfg.idx_vec), cfg.nplac);
% NB the labels file also carries stale group_/group_id/pl_labels_list (41-long)
% and its own copies of ccode/Idx. They are ignored here on purpose.
% All 43 are kept; the no-behaviour arms stay in place at cfg.noBehavIdx.
cfg.ColNames = CN; cfg.Group_labels = GL;

% ---- StudyID from the curation worksheet ----
assert(exist(cfg.worksheet,'file')==2, ...
    'nps_study_config: worksheet not found: %s', cfg.worksheet);
W = readtable(cfg.worksheet,'Sheet',cfg.wsSheet,'VariableNamingRule','preserve');
sid = W.('Study ID'); if ~isnumeric(sid), sid = str2double(string(sid)); end
iid = W.('Intervention ID'); if ~isnumeric(iid), iid = str2double(string(iid)); end
assert(numel(sid)==numel(CN)-1, ...
    ['nps_study_config: worksheet %s has %d rows but there are %d interventions ' ...
     'minus the neural-only arm = %d expected. Re-sync the sheet with the label ' ...
     'file (and if you have added a row for %s, drop the splice below).'], ...
    cfg.worksheet, numel(sid), numel(CN), numel(CN)-1, CN{cfg.noSheetIdx});
assert(all(isfinite(sid)), 'nps_study_config: non-numeric Study ID in the worksheet');
assert(isequal(iid(:)',1:numel(iid)), ...
    'nps_study_config: worksheet Intervention ID must be 1..%d in order', numel(iid));

% Splice the neural-only arm's id in at its position, so StudyID lines up with
% the 43 intervention blocks. A fresh id keeps every curated id unchanged.
assert(~ismember(cfg.noBehavStudyID, sid), ...
    ['nps_study_config: noBehavStudyID %d already appears in the worksheet. ' ...
     'Pick an unused id, or add a real row for %s and remove the splice.'], ...
    cfg.noBehavStudyID, CN{cfg.noSheetIdx});
sid = sid(:);
cfg.StudyID = [sid(1:cfg.noSheetIdx-1); cfg.noBehavStudyID; sid(cfg.noSheetIdx:end)];
assert(numel(cfg.StudyID)==numel(CN), ...
    'nps_study_config: StudyID came out %d long, expected %d', ...
    numel(cfg.StudyID), numel(CN));

% Label drift check: the sheet and the label file should name the same studies.
% Compared against CN with the neural-only arm removed, since the sheet has no
% row for it.
wlab = string(W.('New Label (Lastname_year_contrast)'));
CNws = CN; CNws(cfg.noSheetIdx) = [];
mism = find(~strcmp(strtrim(wlab(:)), strtrim(string(CNws(:)))));
if ~isempty(mism)
    msg = sprintf(['nps_study_config: %d label(s) differ between %s and the ' ...
        'labels file (order is still assumed to match). First: row %d, ' ...
        'sheet "%s" vs labels "%s".'], numel(mism), cfg.worksheet, mism(1), ...
        wlab(mism(1)), string(CNws{mism(1)}));
    if p.Results.Strict
        error('%s', msg);
    else
        warning('nps_study_config:labelDrift', '%s', msg);
    end
end

% ---- derived counts + final consistency ----
cfg.nInterv = numel(cfg.ColNames);
cfg.nStudy  = numel(unique(cfg.StudyID));
cfg.nGroup  = numel(cfg.GRP);
gl_safe = strrep(cfg.Group_labels,'+','_');
assert(all(ismember(gl_safe, cfg.GRP)), ...
    'nps_study_config: Group_labels contain classes outside cfg.GRP: %s', ...
    strjoin(setdiff(unique(gl_safe), cfg.GRP), ', '));
assert(size(cfg.cl_mat,1) >= cfg.nGroup, 'nps_study_config: cl_mat needs >= %d rows', cfg.nGroup);
end
