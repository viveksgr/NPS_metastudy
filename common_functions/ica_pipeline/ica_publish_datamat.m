function out = ica_publish_datamat(varargin)
% ICA_PUBLISH_DATAMAT  Promote the current ICA solution to data/datamat.mat.
%
%   ica_publish_datamat()                       % checked copy + backup
%   ica_publish_datamat('DryRun',true)          % report what it would do
%
% data/datamat.mat is what run_displays loads (by bare name -- setup puts data/
% on the path). It is a deliberately hand-published SNAPSHOT of
% data/datamat_ica/datamat.mat, not a live mirror, so that a re-fit cannot
% silently change what the display/decoding analyses are looking at. This is
% that publish step, with the checks the bare copyfile does not do.
%
% WHY A CHECK AND NOT A COPY. run_displays picks its coordinates positionally:
%
%     C5 = T.Properties.VariableNames(14:end-1);   % "9 ICs, minus IC10"
%
% which encodes two assumptions -- that exactly 13 base columns come first, and
% that the ONE component to exclude is the LAST one. Both are true of the
% current solution (13 base columns, and IC10 is the only component under
% REL_THR), but neither is a rule: components are energy-sorted, so the weakest
% is *usually* last, and nothing enforces it. If a threshold ever drops IC3
% instead, that slice keeps IC3 and discards a retained IC10 without erroring.
% So this asserts the layout and cross-checks the slice against the selection
% CSV, and refuses to publish when they disagree.
%
% The column at index 11 is 'analgesia' here and was 'pain' in older snapshots.
% That is FINE and must not be "fixed" by renaming: consumers read it through
% analgesia_from_table, which returns T.analgesia directly, or -T.pain with a
% warning for legacy tables. Renaming it back to 'pain' would re-introduce the
% sign flip that accessor exists to prevent.
%
% Name-value options:
%   'From'     ICA datamat to publish (default data/datamat_ica/datamat.mat)
%   'To'       published snapshot (default data/datamat.mat)
%   'Selection' selection CSV to cross-check (default
%              outputs/ica_component_selection.csv; '' to skip the check)
%   'BackupDir' where the previous snapshot is kept (default data/Temp)
%   'Force'    publish even if the positional-slice check fails (default false)
%   'DryRun'   report and change nothing (default false)
%
% See also RUN_DISPLAYS, ICA_BUILD_DATAMAT, ICA_DROP_BELOW.

p = inputParser;
addParameter(p,'From', nps_path('data/datamat_ica/datamat.mat'));
addParameter(p,'To',   nps_path('data/datamat.mat'));
addParameter(p,'Selection', nps_path('outputs/ica_component_selection.csv'));
addParameter(p,'BackupDir', nps_path('data/Temp'));
addParameter(p,'Force',false,@islogical);
addParameter(p,'DryRun',false,@islogical);
parse(p,varargin{:}); cfg = p.Results;
out = cfg.To;

BASE = {'StudyID','StudyLabel','Cognitive','Conditioning','Control','Mindfulness', ...
        'Placebo','Placebo_C','Remifentanil','Social','analgesia','NPS','SIIPS'};
% Optional base columns that build_dataframes step 7 appends after the
% required 13 (the pos/neg ROI axes, carried so decoding can use them as
% features). Present in tables built after that change, absent in older
% snapshots, so they are checked in order but not required.
BASE_OPT = {'CPos','CNeg'};
NBASE = numel(BASE);

assert(exist(cfg.From,'file')==2, ...
    'ica_publish_datamat: %s not found -- run run_ica step 1 first.', cfg.From);
S = load(cfg.From);
assert(isfield(S,'tbl2') && isfield(S,'cl_mat'), ...
    'ica_publish_datamat: %s must contain tbl2 and cl_mat (run_displays needs both).', cfg.From);
T = S.tbl2; v = T.Properties.VariableNames;

% ---- layout: 13 base columns, then IC1..ICK in order -------------------
assert(numel(v) > NBASE, ...
    'ica_publish_datamat: tbl2 has only %d columns, expected %d base + the ICs.', ...
    numel(v), NBASE);
nm = v(1:NBASE);
bad = find(~strcmp(nm, BASE));
if ~isempty(bad)
    error('ica_publish_datamat:baseLayout', ...
        ['base column %d is ''%s'', expected ''%s''. The base block must be ' ...
         'exactly these %d columns in this order, optionally followed by ' ...
         '%s, and then IC1..ICK.'], ...
        bad(1), nm{bad(1)}, BASE{bad(1)}, NBASE, strjoin(BASE_OPT,'/'));
end
% consume whichever optional base columns are present, in order
nOpt = 0;
while nOpt < numel(BASE_OPT) && numel(v) > NBASE+nOpt && ...
        strcmp(v{NBASE+nOpt+1}, BASE_OPT{nOpt+1})
    nOpt = nOpt + 1;
end
NBASE = NBASE + nOpt;
icv = v(NBASE+1:end);
icn = cellfun(@(x) sscanf(x,'IC%d'), icv, 'UniformOutput', false);
assert(all(cellfun(@isscalar, icn)) && isequal(cell2mat(icn), 1:numel(icv)), ...
    'ica_publish_datamat: columns %d..end must be IC1..ICK in order, found: %s', ...
    NBASE+1, strjoin(icv,' '));
K = numel(icv);

% ---- what run_displays will actually use, vs what was retained ---------
sliced = v(NBASE+1:end-1);                        % its 14:end-1
fprintf('[publish] %s\n', cfg.From);
fprintf('  tbl2 %d x %d  (%d base%s + IC1..IC%d)\n', height(T), width(T), NBASE, ...
    sprintf_if(nOpt>0, ', incl %s', strjoin(BASE_OPT(1:nOpt),'/')), K);
fprintf('  run_displays'' 14:end-1 slice -> %s\n', strjoin(sliced,' '));

okSlice = true;
if ~isempty(cfg.Selection) && exist(cfg.Selection,'file')==2
    Sel = readtable(cfg.Selection);
    assert(all(ismember({'IC','kept'}, Sel.Properties.VariableNames)), ...
        'ica_publish_datamat: %s has no IC/kept columns', cfg.Selection);
    keptIC = sort(Sel.IC(logical(Sel.kept)))';
    keptNm = arrayfun(@(k) sprintf('IC%d',k), keptIC, 'UniformOutput', false);
    fprintf('  retained by REL_THR              -> %s\n', strjoin(keptNm,' '));
    okSlice = isequal(sliced, keptNm);
    if okSlice
        fprintf('  [ok] the positional slice and the reliability selection agree\n');
    else
        msg = sprintf(['the positional slice (%s) is NOT the retained set (%s). ' ...
            'run_displays would analyse the wrong components. Fix run_displays ' ...
            'line 21 to select by name from outputs/ica_component_selection.csv ' ...
            'instead of 14:end-1, or re-publish with ''Force'',true if you know ' ...
            'why this is acceptable.'], strjoin(sliced,' '), strjoin(keptNm,' '));
        if cfg.Force
            warning('ica_publish_datamat:sliceMismatch', '%s', msg);
        else
            error('ica_publish_datamat:sliceMismatch', '%s', msg);
        end
    end
else
    warning('ica_publish_datamat:noSelection', ...
        ['no selection CSV at %s, so the positional slice could not be ' ...
         'cross-checked. run_displays will use %s.'], cfg.Selection, strjoin(sliced,' '));
end

if cfg.DryRun
    fprintf('  [dry run] nothing written\n');
    return
end

% ---- back up the outgoing snapshot ------------------------------------
if exist(cfg.To,'file')==2
    if ~exist(cfg.BackupDir,'dir'), mkdir(cfg.BackupDir); end
    bk = fullfile(cfg.BackupDir, sprintf('datamat_superseded_%s.mat', ...
        datestr(now,'yyyymmdd_HHMMSS')));   %#ok<TNOW1,DATST>
    [okc, msgc] = copyfile(cfg.To, bk);
    assert(okc, 'ica_publish_datamat: could not back up %s to %s (%s)', cfg.To, bk, msgc);
    fprintf('  backed up the previous snapshot -> %s\n', bk);
end

% ---- publish ----------------------------------------------------------
% Same four variables the previous snapshot carried, plus the sign-alignment
% vectors for provenance (extra fields are harmless: run_displays loads the
% struct and reads tbl2/cl_mat by name).
tbl2 = T; cl_mat = S.cl_mat;                                        %#ok<NASGU>
keep = {'tbl2','cl_mat'};
for f = {'ica_A','ica_maps','ic_align','ic_align_behav','p_behav'}
    if isfield(S,f{1}), eval([f{1} ' = S.(f{1});']); keep{end+1} = f{1}; end %#ok<AGROW>
end
tmp = [cfg.To '.tmp'];
if exist(tmp,'file'), delete(tmp); end
save(tmp, keep{:});
[okm, msgm] = movefile(tmp, cfg.To, 'f');
assert(okm, ['ica_publish_datamat: wrote %s but could not move it onto %s (%s) -- ' ...
    'something is holding the target open.'], tmp, cfg.To, msgm);
fprintf('  published -> %s  (%s)\n', cfg.To, strjoin(keep,', '));
fprintf('  run_displays will now read this. Decoding analyses NOT run.\n');
end

function s = sprintf_if(c, fmt, varargin)
% sprintf when the condition holds, '' otherwise -- keeps the report line
% readable without wrapping the fprintf in an if/else.
if c, s = sprintf(fmt, varargin{:}); else, s = ''; end
end
