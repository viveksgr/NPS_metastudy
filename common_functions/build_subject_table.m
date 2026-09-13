function [tbl2, info] = build_subject_table(cfg, BigDat_n, Sgn_dat, nSub, varargin)
% BUILD_SUBJECT_TABLE  Assemble the subject-level base table (tbl2).
%
%   [tbl2, info] = build_subject_table(cfg, BigDat_n, Sgn_dat, nSub)
%
% Produces the 13-column base dataframe every downstream analysis starts from:
%
%   StudyID  StudyLabel  <8 group dummies>  analgesia  NPS  SIIPS
%
% 43 intervention blocks / 1758 rows, one of which (22 subjects) has imaging but
% no behaviour, so its analgesia cells are NaN.
%
% One row per subject, blocked by intervention in canonical order. This is the
% table ica_build_datamat inherits from and appends IC1..ICK to; run_displays
% then reads those IC columns positionally, so DO NOT reorder or insert columns
% here without checking run_displays.m (it slices VariableNames(14:end-1)).
% analgesia sits where the old `pain` column did, so that slice is unaffected.
%
% Inputs
%   cfg       from nps_study_config
%   BigDat_n  [nSubjMax x 43] sign-harmonized ratings from build_behavioral_matrix
%   Sgn_dat   struct of signature tables from apply_all_signatures (needs .NPS,
%             .SIIPS), each [nSubjMax x 43]
%   nSub      43x1 subjects per intervention (out.nSub from build_contrast_objects)
%
% Conventions enforced here
%   StudyID  is remapped from the per-intervention index (1..43) that
%            createMixedDesignFullDummyTable emits to cfg.StudyID, the
%            hand-curated PAPER-level id (37 studies). Without this remap the
%            crossover arms look like independent studies and any (1|StudyID)
%            random effect is wrong.
%   analgesia = -BigDat_n, oriented larger = MORE RELIEF. Asserted via
%            corr(analgesia,NPS) < 0: NPS is a pain signature, so relief must be
%            anti-correlated with it, and a positive value means the rating
%            polarity flipped upstream in build_behavioral_matrix.
%            Read it anywhere downstream with analgesia_from_table(T), which also
%            handles older tables that still carry a pain-oriented `pain` column.
%            The neural-only arm (cfg.noBehavIdx) gets NaN here; take the
%            complete-case subset with has_behavior(T) in any analysis that uses
%            behaviour, and leave all rows in place for neural-only ones.
%   NPS/SIIPS are raw (un-z-scored) here; the LMM section z-scores per model.
%
% Options
%   'Signatures'  extra Sgn_dat fields to append as columns (default none)
%   'Verbose'     default true
%
% See also NPS_STUDY_CONFIG, BUILD_BEHAVIORAL_MATRIX, CREATEMIXEDDESIGNFULLDUMMYTABLE.

p = inputParser;
addParameter(p,'Signatures',{},@(x)iscellstr(x)||isstring(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;

nSub = nSub(:);
assert(numel(nSub)==cfg.nInterv, ...
    'build_subject_table: nSub has %d entries, expected %d', numel(nSub), cfg.nInterv);
assert(size(BigDat_n,2)==cfg.nInterv, ...
    'build_subject_table: BigDat_n has %d columns, expected %d', ...
    size(BigDat_n,2), cfg.nInterv);
N = sum(nSub);

% ---- design skeleton: StudyID(1..43), StudyLabel, 8 dummies ----
[tbl2, ~, ~, ~, info] = createMixedDesignFullDummyTable(cfg.Group_labels, nSub);
assert(height(tbl2)==N, ...
    'build_subject_table: design table has %d rows, expected %d', height(tbl2), N);
% createMixedDesignFullDummyTable returns StudyID as a CATEGORICAL of the
% per-intervention block index. Converting to double gives the category INDEX,
% which equals the intended index only because the blocks are a contiguous
% 1..nInterv run -- categorical() orders numeric categories numerically, so a
% gap would silently shift the mapping with no error (indexing a double array
% with a categorical is legal and uses that same index). Hence the assert.
intervIdx = double(tbl2.StudyID);              % 1..43, one block per intervention
assert(isequal(unique(intervIdx)', 1:cfg.nInterv), ...
    ['build_subject_table: the design table''s block index is not a contiguous ' ...
     '1..%d run, so the paper-level StudyID remap below would be misaligned.'], ...
    cfg.nInterv);
tbl2.StudyID = cfg.StudyID(intervIdx);         % -> paper-level id (37 studies)
info.intervIdx = intervIdx;
info.nSub = nSub;

dummyNames = intersect(cfg.GRP, tbl2.Properties.VariableNames, 'stable');
assert(numel(dummyNames)==cfg.nGroup, ...
    ['build_subject_table: design table has %d of the %d expected group dummies ' ...
     '(missing: %s)'], numel(dummyNames), cfg.nGroup, ...
    strjoin(setdiff(cfg.GRP, dummyNames), ', '));

% ---- flatten the per-intervention matrices onto those rows ----
% Only the behavioural flatten tolerates a wholly empty arm, and only the one
% the config declares. The signatures must be complete for all 43, since the
% whole point of keeping that arm is that its imaging is fine.
tbl2.analgesia = -flatten_by_interv(BigDat_n, nSub, 'analgesia', cfg.noBehavIdx);
tbl2.NPS   = flatten_by_interv(as_matrix(Sgn_dat.NPS),   nSub, 'NPS');
tbl2.SIIPS = flatten_by_interv(as_matrix(Sgn_dat.SIIPS), nSub, 'SIIPS');
for s = cellstr(p.Results.Signatures)
    tbl2.(s{1}) = flatten_by_interv(as_matrix(Sgn_dat.(s{1})), nSub, s{1});
end

% The NaN analgesia rows must be exactly the neural-only arm's subjects -- no
% more (a study quietly lost its ratings) and no fewer (the flatten mis-placed
% the block).
nMissB = sum(isnan(tbl2.analgesia));
assert(nMissB == sum(nSub(cfg.noBehavIdx)), ...
    ['build_subject_table: %d rows have no analgesia but the neural-only arm(s) ' ...
     'account for %d subjects. Behavioural coverage does not match the config.'], ...
    nMissB, sum(nSub(cfg.noBehavIdx)));
assert(all(isnan(tbl2.analgesia(ismember(intervIdx, cfg.noBehavIdx)))), ...
    'build_subject_table: the NaN analgesia rows are not the declared arm''s rows');

% ---- polarity check ----
r = corr(tbl2.analgesia, tbl2.NPS, 'rows','complete');
assert(r < 0, ...
    ['build_subject_table: corr(analgesia,NPS) = %+.3f, expected negative. ' ...
     'analgesia must be oriented larger = more relief, and NPS is a pain ' ...
     'signature, so a positive value means the rating polarity flipped ' ...
     'upstream in build_behavioral_matrix.'], r);

if vb
    fprintf('[table] %d rows x %d cols | %d studies | corr(analgesia,NPS) = %+.3f\n', ...
        height(tbl2), width(tbl2), numel(unique(tbl2.StudyID)), r);
    fprintf('[table] missing: analgesia %d, NPS %d, SIIPS %d\n', ...
        sum(isnan(tbl2.analgesia)), sum(isnan(tbl2.NPS)), sum(isnan(tbl2.SIIPS)));
    fprintf('[table] neural-only arm(s) %s contribute %d rows with NaN analgesia\n', ...
        mat2str(cfg.noBehavIdx), nMissB);
end
end

% -------------------------------------------------------------------------
function M = as_matrix(X)
if istable(X), M = X{:,:}; else, M = X; end
end

function v = flatten_by_interv(M, nSub, name, allowEmpty)
% Column-major flatten with NaN padding removed, one block per intervention.
% Each column must contribute exactly nSub(i) finite values, and they must be
% the FIRST nSub(i) rows: an interior NaN would shift every later subject in
% that study relative to the design rows, which no downstream total-count
% assertion would catch.
%
% allowEmpty lists interventions permitted to be WHOLLY absent (the neural-only
% arms, for the behavioural flatten). Their block is left NaN and the row cursor
% still advances, so alignment holds. A partially present arm is still an error
% even when listed -- that would be the misalignment this guard exists for.
if nargin < 4, allowEmpty = []; end
nI = numel(nSub);
assert(size(M,2)==nI, 'flatten(%s): %d columns, expected %d', name, size(M,2), nI);
v = nan(sum(nSub),1); c = 0;
for i = 1:nI
    col = M(:,i); ok = ~isnan(col); k = nSub(i);
    if ismember(i, allowEmpty) && ~any(ok)
        c = c + k;      % leave this block NaN
        continue
    end
    assert(sum(ok)==k, ...
        ['flatten(%s): intervention %d has %d non-NaN values but %d subjects. ' ...
         'Behavioural and imaging subject counts disagree for this arm.'], ...
        name, i, sum(ok), k);
    assert(all(ok(1:k)) && ~any(ok(k+1:end)), ...
        ['flatten(%s): intervention %d has NaN gaps inside its first %d rows. ' ...
         'Row order is not subject-aligned and the flatten would mis-pair ' ...
         'subjects with design rows.'], name, i, k);
    v(c+1:c+k) = col(1:k); c = c + k;
end
end
