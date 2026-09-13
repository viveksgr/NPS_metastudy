function plot_group_lmm(R, cl_mat, block, varargin)
% PLOT_GROUP_LMM  Plot one named coefficient block from a fit_group_lmm result.
%
%   plot_group_lmm(R, cl_mat)                    % group main effects, violins
%   plot_group_lmm(R, cl_mat, 'main', 'Violin',false)
%   plot_group_lmm(R, cl_mat, 'SIIPS')           % the SIIPS:<group> slopes
%   plot_group_lmm(R, cl_mat, 'SIIPS', 'Slopes',true)   % plotInteractionSlopes
%
% Replaces the hard-coded row slices (stats(1:8,:), stats(9:end,:),
% stats([8:14],:)) that the original Basic_code.m used to pick blocks out of the
% coefficient table -- `block` names the block and R.rows resolves it.
%
%   block   'main' (default), 'fixed', or an interacting variable name
%
% Options
%   'Violin'  overlay subject violins for the main-effect panel (default true
%             for 'main', false otherwise; needs R.lme)
%   'Slopes'  use plotInteractionSlopes instead of plotFixedEffects
%   'Title'   passed through as FigureTitle where supported
%
% See also FIT_GROUP_LMM, PLOTFIXEDEFFECTS, PLOTINTERACTIONSLOPES.

if nargin < 3 || isempty(block), block = 'main'; end
p = inputParser;
addParameter(p,'Violin',[],@(x)isempty(x)||islogical(x));
addParameter(p,'Slopes',false,@islogical);
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});

assert(isfield(R,'rows') && isfield(R.rows,block), ...
    'plot_group_lmm: no coefficient block "%s" in this fit. Available: %s', ...
    block, strjoin(fieldnames(R.rows)', ', '));
rows = R.rows.(block);
assert(~isempty(rows), 'plot_group_lmm: block "%s" is empty for this fit', block);
S = R.stats(rows,:);

violin = p.Results.Violin;
if isempty(violin), violin = strcmp(block,'main'); end

if p.Results.Slopes
    plotInteractionSlopes(S, cl_mat, 'Model', R.lme);
elseif violin
    plotFixedEffects(S, cl_mat, 'specialIntercept', false, 'Model', R.lme, ...
        'PlotType','violin', 'ShowSubjects', true, 'ViolinWidth', 0.30);
else
    plotFixedEffects(S, cl_mat, 'specialIntercept', false);
end

ttl = char(p.Results.Title);
if ~isempty(ttl)
    try title(ttl,'Interpreter','none'); catch, end
end
end
