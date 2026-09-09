function ax = plotGlobalMeanBars(R, varargin)
% PLOTGLOBALMEANBARS  One panel of 8 intervention-group bars for a global readout.
%
%   plotGlobalMeanBars(R)                                  % R from run_globalmean_bygroup
%   plotGlobalMeanBars(R, 'Axes', ax, 'Colors', cl_mat)
%
% Bar height is the mean of the INTERVENTION-level means in that group and the
% error bar is the SEM across interventions, so the bar and its error bar are on
% the unit of inference used by R.anova. Each intervention is drawn as a jittered
% dot, sized by sqrt(nSubj) -- with groups this small (2-11 interventions) the
% dots, not the bar, are what should be read.
%
% Options
%   'Axes'      axes to draw into (default: new figure)
%   'Colors'    nG x 3 colours, rows matching sorted unique group names
%   'Title'     panel title (default R.label)
%   'YLabel'    y-axis label (default 'global mean (a.u.)')
%   'ShowStats' annotate the ANOVA / KW result in the panel (default true)
%   'JitterWidth' half-width of dot jitter (default 0.20)
%   'Order'     cellstr/string of group names giving display order
%
% See also RUN_GLOBALMEAN_BYGROUP, BUILD_GLOBALMEAN_CACHE.

p = inputParser;
addParameter(p,'Axes',[], @(x) isempty(x) || isgraphics(x,'axes'));
addParameter(p,'Colors',[], @(x) isnumeric(x) && (isempty(x) || size(x,2)==3));
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
addParameter(p,'YLabel','global mean (a.u.)',@(x)ischar(x)||isstring(x));
addParameter(p,'ShowStats',true,@islogical);
addParameter(p,'JitterWidth',0.20,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'Order',[],@(x) isempty(x) || iscellstr(x) || isstring(x));
parse(p,varargin{:});

G = R.byGroup; I = R.byInterv;
ord = 1:height(G);
if ~isempty(p.Results.Order)
    [tf,loc] = ismember(string(p.Results.Order), G.Group);
    assert(all(tf),'plotGlobalMeanBars: Order names not found in R.byGroup.Group');
    ord = loc;
end
G = G(ord,:);
nG = height(G);

C = p.Results.Colors;
if isempty(C), C = lines(nG); end
C = C(mod((1:nG)-1, size(C,1))+1, :);   % recycle if too few rows supplied

if isempty(p.Results.Axes)
    figure('Color','w','Position',[100 100 max(560, 78*nG) 400]);
    ax = gca;
else
    ax = p.Results.Axes;
end
hold(ax,'on');

% bars + SEM
for k = 1:nG
    bar(ax, k, G.mean(k), 0.68, 'FaceColor', C(k,:), 'FaceAlpha', 0.75, ...
        'EdgeColor', C(k,:)*0.6, 'LineWidth', 1);
end
for k = 1:nG
    if G.nInterv(k) > 1 && isfinite(G.sem(k))
        errorbar(ax, k, G.mean(k), G.sem(k), 'k', 'LineStyle','none', ...
            'LineWidth',1.2,'CapSize',7);
    end
end

% per-intervention dots
rng(7);   % reproducible jitter
for k = 1:nG
    sel = I.Group == G.Group(k);
    v = I.mean(sel); nn = I.nSubj(sel);
    if isempty(v), continue; end
    xj = k + (rand(numel(v),1)-0.5) * 2 * p.Results.JitterWidth;
    scatter(ax, xj, v, 12 + 3.2*sqrt(nn), C(k,:)*0.55, 'filled', ...
        'MarkerFaceAlpha',0.75, 'MarkerEdgeColor','w', 'LineWidth',0.4);
end

plot(ax, [0.4 nG+0.6], [0 0], '-', 'Color',[0.75 0.75 0.75], 'LineWidth',1);

% single-line labels: a '\n' inside a cellstr tick label eats a second tick slot
xlab = arrayfun(@(k) sprintf('%s (%d)', G.Group(k), G.nInterv(k)), ...
    (1:nG)', 'UniformOutput', false);
set(ax,'XTick',1:nG,'XTickLabel',xlab,'XTickLabelRotation',30, ...
       'TickLabelInterpreter','none');
xlim(ax,[0.4 nG+0.6]);
ylabel(ax, char(p.Results.YLabel));

ttl = char(p.Results.Title); if isempty(ttl), ttl = R.label; end
if p.Results.ShowStats && isfield(R,'anova')
    ttl = sprintf('%s\nANOVA F(%d,%d)=%.2f, p=%.3f | KW p=%.3f', ...
        ttl, R.anova.df1, R.anova.df2, R.anova.F, R.anova.p, R.kw.p);
end
title(ax, ttl, 'Interpreter','none','FontWeight','normal');
box(ax,'off'); hold(ax,'off');
end
