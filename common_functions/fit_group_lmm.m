function R = fit_group_lmm(tbl, response, varargin)
% FIT_GROUP_LMM  Fit the per-class mixed model used throughout the LMM analyses.
%
%   R = fit_group_lmm(tbl,'NPS')
%   R = fit_group_lmm(tbl,'NPS','Interact','SIIPS')
%   R = fit_group_lmm(tbl,'analgesia','Interact',{'NPS','SIIPS'})
%   R = fit_group_lmm(tbl,'analgesia','Fixed',{'NPS','SIIPS'},'Groups',{})
%
% Builds and fits
%
%   <response> ~ -1 + <groups> [+ <fixed>] [+ <v>:<group> for each v] + (1|StudyID)
%
% The -1 with a full set of group dummies means each group beta IS that group's
% mean, not a difference from a reference level. Satterthwaite df throughout.
%
% Why this exists: the original Basic_code.m retyped this formula about fifteen
% times and then sliced the coefficient table by hard-coded row numbers
% (stats(1:8,:), stats(9:end,:), stats([8:14],:)). Those indices silently encode
% how many groups the formula happened to list -- and the formulas were NOT
% consistent, some omitting Placebo. Here the blocks are located BY NAME, so
% R.rows.main and R.rows.<var> stay correct whatever the group set is.
%
% Inputs
%   tbl       subject-level table (needs StudyID, the group dummies, response)
%   response  response column name
%
% Options
%   'Groups'    group dummy names (default: the 8 from nps_study_config that are
%               present in tbl). Pass a subset to reproduce a reduced model, or
%               {} for no group main effects.
%   'Fixed'     plain fixed-effect covariates, no group interaction
%   'Interact'  covariates crossed with every group (v:group terms)
%   'Random'    random-effects term (default '(1|StudyID)')
%   'Intercept' keep an intercept (default false, i.e. -1). With the full set of
%               group dummies you want -1 so each beta is that group's mean; set
%               true for pooled covariate-only models like
%               analgesia ~ 1 + CPos + CNeg.
%   'Display'   print the model + coefficient table (default false)
%
% Output
%   R.lme       the LinearMixedModel
%   R.stats     fixedEffects coefficient table (Satterthwaite)
%   R.rows      struct of row index vectors into R.stats: .main, .fixed, and one
%               field per interacting variable
%   R.main      shorthand for R.stats(R.rows.main,:)
%   R.formula   the formula string
%   R.groups    the group names actually used
%
% See also BUILD_DATAFRAMES, PLOT_GROUP_LMM, NPS_STUDY_CONFIG.

p = inputParser;
addParameter(p,'Groups',[],@(x)isempty(x)||iscellstr(x)||isstring(x));
addParameter(p,'Fixed',{},@(x)iscellstr(x)||isstring(x)||ischar(x));
addParameter(p,'Interact',{},@(x)iscellstr(x)||isstring(x)||ischar(x));
addParameter(p,'Random','(1|StudyID)',@(x)ischar(x)||isstring(x));
addParameter(p,'Intercept',false,@islogical);
addParameter(p,'Display',false,@islogical);
parse(p,varargin{:});

vn = tbl.Properties.VariableNames;
assert(ismember(response,vn), 'fit_group_lmm: no column "%s" in the table', response);

groups = p.Results.Groups;
if isempty(groups) && ~iscell(groups)     % [] means "use the default 8"
    groups = intersect(nps_group_names(), vn, 'stable');
else
    groups = cellstr(groups);
end
missing = setdiff(groups, vn);
assert(isempty(missing), 'fit_group_lmm: group dummies not in table: %s', ...
    strjoin(missing, ', '));

fixed  = cellstr(p.Results.Fixed);   if isscalar(fixed)  && isempty(fixed{1}),  fixed  = {}; end
inter  = cellstr(p.Results.Interact);if isscalar(inter)  && isempty(inter{1}),  inter  = {}; end
missing = setdiff([fixed inter], vn);
assert(isempty(missing), 'fit_group_lmm: covariates not in table: %s', ...
    strjoin(missing, ', '));
assert(~isempty(groups) || ~isempty(fixed), ...
    'fit_group_lmm: need at least one group dummy or one fixed covariate');

% ---- assemble the formula ----
terms = {};
if ~isempty(groups), terms = [terms groups]; end
if ~isempty(fixed),  terms = [terms fixed];  end
for v = inter
    terms = [terms cellfun(@(g) sprintf('%s:%s', v{1}, g), groups, ...
        'UniformOutput', false)]; %#ok<AGROW>
end
R = struct();
lead = '-1'; if p.Results.Intercept, lead = '1'; end
R.formula = sprintf('%s ~ %s + %s + %s', response, lead, strjoin(terms,' + '), ...
    char(p.Results.Random));
R.groups = groups;

% ---- fit ----
R.lme = fitlme(tbl, R.formula);
[~,~,st] = fixedEffects(R.lme, 'dfmethod','satterthwaite');
R.stats = st;

% ---- locate coefficient blocks by name, never by position ----
nm = string(st.Name);
R.rows = struct();
R.rows.main  = find_rows(nm, groups, 'group main effects');
R.rows.fixed = find_rows(nm, fixed,  'fixed covariates');
for v = inter
    want = cellfun(@(g) sprintf('%s:%s', v{1}, g), groups, 'UniformOutput', false);
    % fitlme may print an interaction either way round (A:B or B:A)
    alt  = cellfun(@(g) sprintf('%s:%s', g, v{1}), groups, 'UniformOutput', false);
    idx = nan(numel(want),1);
    for k = 1:numel(want)
        j = find(nm==want{k} | nm==alt{k}, 1);
        assert(~isempty(j), ...
            'fit_group_lmm: interaction term "%s" not found among coefficients', want{k});
        idx(k) = j;
    end
    R.rows.(v{1}) = idx;
end
R.main = st(R.rows.main,:);

if p.Results.Display
    fprintf('\n%s\n', R.formula);
    disp(R.lme); disp(R.stats);
end
end

% -------------------------------------------------------------------------
function idx = find_rows(nm, want, what)
idx = nan(numel(want),1);
for k = 1:numel(want)
    j = find(nm==want{k}, 1);
    assert(~isempty(j), 'fit_group_lmm: %s -- "%s" not found among coefficients', ...
        what, want{k});
    idx(k) = j;
end
idx = idx(:);
end
