function out = fix_atlas2012_rating_order(varargin)
% FIX_ATLAS2012_RATING_ORDER  Put both Atlas 2012 rating vectors in IMAGE order.
%
%   out = fix_atlas2012_rating_order()               % fix (idempotent)
%   out = fix_atlas2012_rating_order('DryRun',true)  % check and report only
%
% THE BUG (found 2026-12-02, same class as Kong 2009). Study 2 has two arms:
%   remifentanil  included_studies/atlas_2013_remi_open_hidden
%   placebo       zunhammer2018_studies/Atlas_et_al_2012
% Both arms' IMAGES are in alphabetical subject-ID order:
%   - the placebo object's fullpath is s_r_atlas_remi<ID>_placebo-control,
%     alphabetical (1022s1 1056s1 ... 2333 453 855b 975s1);
%   - the remifentanil object has no names, but its 17 images match the named
%     per-subject maps summarized_for_meta/atlas_remi<ID>pain_remi one-to-one
%     in that same alphabetical order (r .38-.87, best other subject <= .33).
% Both arms' RATINGS were in the lab's `wh_subjs` order from
% ratings/for_param_model.mat (855b 975s1 1090s2 1126 1348 1495 453 ...):
%   - remifentanil canlab_dataset carries those ids explicitly;
%   - the placebo canlab_dataset has no ids, but its values are exactly
%     HO+WO-HH-WH of matlab_repo.mat in wh_subjs order.
% Zunhammer's own import (github mzunhammer/PlaceboImagingMetaAnalysis,
% A_Import/import_studies/Atlas_et_al_2012.m) attaches these ratings to image
% folders BY NAME (ismember(wh_subjs, subdir)), so wh_subjs is subject identity
% and positional use put every Atlas rating on another person's image.
%
% WHAT IT DOES, per file: establish the current order (ids, or for the placebo
% file by reproducing its values from matlab_repo.mat), permute the rows to the
% image order, write the image-order ids into Subj_Level.id, and save. The
% original is copied first to <study>/_pre_fix_backup/<name>.bak -- OUTSIDE the
% ratings folder, because NPSMS_harvest_canlab_cols takes the FIRST canlab*.mat
% it finds there. Re-running is a no-op once ids are in image order.
%
% After this, regenerate the analgesia column (refresh_analgesia).
%
% See also REFRESH_ANALGESIA, NPSMS_HARVEST_CANLAB_COLS.

p = inputParser; addParameter(p,'DryRun',false,@islogical); parse(p,varargin{:});
dry = p.Results.DryRun;
ica_add_toolboxes;

cfg = nps_study_config();
REMI = fullfile(cfg.studydir,  'atlas_2013_remi_open_hidden');
PLAC = fullfile(cfg.studydir2, 'Atlas_et_al_2012');
fR = fullfile(REMI,'canlab_dataset_objects_for_pain_ratings','canlab_dataset_atlas_2013_remi_open_hidden.mat');
fP = fullfile(PLAC,'canlab_dataset_objects_for_pain_ratings','canlab_dataset.mat');

% ---- target order: the placebo image object's own file names ---------------
Lp = load(fullfile(PLAC,'fmri_data_objects_for_contrasts','contrast_data_objects.mat'));
nm = cellstr(Lp.DATA_OBJ_CON{1}.fullpath);
[~,b] = cellfun(@fileparts, nm, 'uni', 0);
tok = regexp(b, 'remi([0-9a-z]+)_placebo-control', 'tokens', 'once');
assert(all(~cellfun(@isempty,tok)), 'placebo image names not in the expected pattern');
target = strcat('remi', cellfun(@(t) t{1}, tok, 'uni', 0))';      % 1 x 17
assert(isequal(target, sort(target)), 'placebo images are not alphabetical -- recheck');
n = numel(target);
fprintf('[atlas] image order (%d): %s\n', n, strjoin(target,' '));

out = struct('file',{},'status',{},'perm',{});

% ---- remifentanil file: ids are explicit ------------------------------------
L = load(fR); D = L.DAT;
cur = regexprep(D.Subj_Level.id(:)', '_st_datobj$', '');
assert(numel(cur)==n && all(ismember(cur,target)), 'remi ids do not match the image set');
if isequal(cur, target)
    fprintf('[atlas] remi ratings already in image order -- no change\n');
    out(end+1) = struct('file',fR,'status',"already fixed",'perm',1:n);
else
    [~,perm] = ismember(target, cur);       % new row k = old row perm(k)
    fprintf('[atlas] remi ratings: reordering (perm %s)\n', mat2str(perm));
    D.Subj_Level.data = D.Subj_Level.data(perm,:);
    D.Subj_Level.id   = D.Subj_Level.id(perm);
    D.Subj_Level.descrip{end+1} = sprintf(['%s: rows reordered from wh_subjs order to the ' ...
        'alphabetical image order of contrast_data_objects.mat (fix_atlas2012_rating_order).'], ...
        datestr(now,'yyyy-mm-dd')); %#ok<TNOW1,DATST>
    if ~dry, backup_then_save(REMI, fR, D); end
    out(end+1) = struct('file',fR,'status',"reordered",'perm',perm);
end

% ---- placebo file: no ids; prove the current order from matlab_repo.mat -----
L = load(fP); D = L.DAT;
if ~isempty(D.Subj_Level.id) && isequal(D.Subj_Level.id(:)', target)
    fprintf('[atlas] placebo ratings already in image order -- no change\n');
    out(end+1) = struct('file',fP,'status',"already fixed",'perm',1:n);
else
    assert(isempty(D.Subj_Level.id), 'placebo file has ids that are not the image order -- inspect by hand');
    R = load(fullfile(PLAC,'canlab_dataset_objects_for_pain_ratings','matlab_repo.mat'), ...
        'wh_subjs','HO1','WO1','HH1','WH1');
    ws = cellfun(@(x) char(string(x)), R.wh_subjs, 'uni', 0);
    ws = regexprep(ws, '^(remi)?', 'remi');
    v  = R.HO1 + R.WO1 - R.HH1 - R.WH1;
    x  = D.Subj_Level.data(:,1);
    rc = corr(v(:), x);
    fprintf('[atlas] placebo values vs HO+WO-HH-WH in wh_subjs order: r = %.6f\n', rc);
    assert(rc > 0.99999, ['placebo values are NOT HO+WO-HH-WH in wh_subjs order; ' ...
        'the current order is unproven, refusing to permute']);
    assert(all(ismember(ws,target)) && numel(ws)==n, 'wh_subjs does not match the image set');
    [~,perm] = ismember(target, ws);
    fprintf('[atlas] placebo ratings: reordering (perm %s)\n', mat2str(perm));
    D.Subj_Level.data = D.Subj_Level.data(perm,:);
    D.Subj_Level.id   = target;
    D.Subj_Level.descrip = {sprintf(['%s: rows reordered from matlab_repo.mat wh_subjs order ' ...
        'to the alphabetical image order; id added (fix_atlas2012_rating_order).'], ...
        datestr(now,'yyyy-mm-dd'))}; %#ok<TNOW1,DATST>
    if ~dry, backup_then_save(PLAC, fP, D); end
    out(end+1) = struct('file',fP,'status',"reordered",'perm',perm);
end
if dry, fprintf('[atlas] DRY RUN -- nothing written\n'); end
end

function backup_then_save(studyRoot, f, DAT) %#ok<INUSD>
    bdir = fullfile(studyRoot, '_pre_fix_backup');
    if ~exist(bdir,'dir'), mkdir(bdir); end
    [~,nm,ext] = fileparts(f);
    bk = fullfile(bdir, [nm ext '.bak']);
    assert(~exist(bk,'file'), 'backup %s already exists -- refusing to overwrite it', bk);
    ok = copyfile(f, bk); assert(ok, 'backup failed: %s', bk);
    save(f, 'DAT');
    fprintf('[atlas] wrote %s  (original kept as %s)\n', f, bk);
end
