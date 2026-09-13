function fig = plotEta2Bars(R, varargin)
% PLOTETA2BARS  Variance share of study vs intervention class, across stages.
%
%   fig = plotEta2Bars(R)                    % R from run_eta2_bootstrap
%   plotEta2Bars(R, 'Colors', cl, 'Title', '...')
%
% Two panels, three bars each: eta2 = SS_between / SS_total from a one-way
% ANOVA, at each preprocessing stage, with bootstrap 95% CIs.
%
%   left   STUDY -- one observation per SUBJECT, grouped by arm (43 levels)
%   right  CLASS -- one observation per ARM (arm mean), grouped by class (8)
%
% THE DASHED LINE IS THE PERMUTATION NULL, NOT ZERO. eta2 is biased upward by
% (k-1)/(n-1): 0.024 for study, but 0.167 for class, where the unit is the arm.
% A bar's height above that line, not above the axis, is what counts.
%
% The bracket p is a PAIRED bootstrap difference -- the stages share subjects,
% so overlapping CIs do NOT mean "no difference".
%
% Options
%   'Colors'    3 x 3 bar colours (default a grey->blue ramp)
%   'Title'     figure title
%   'ShowPairs' brackets to draw: 'adjacent' (default), 'all', or 'none'
%
% See also RUN_ETA2_BOOTSTRAP, QC_PIPELINE_METRICS.

p = inputParser;
addParameter(p,'Colors',[0.62 0.62 0.62; 0.35 0.55 0.78; 0.13 0.33 0.58], ...
    @(x)isnumeric(x)&&size(x,2)==3);
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
addParameter(p,'ShowPairs','adjacent',@(x)any(strcmpi(x,{'all','adjacent','none'})));
parse(p,varargin{:});
C = p.Results.Colors;

sec = {'study','class'};
ttl = {sprintf('STUDY  (subject level, %d arms)', R.nArm), ...
       sprintf('INTERVENTION CLASS  (arm level, n=%d, %d classes)', R.nArm, R.nClass)};
nP = numel(R.names);
C = C(mod((1:nP)-1, size(C,1))+1, :);

fig = figure('Color','w','Position',[80 80 1000 460]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing','compact','Padding','compact');

for s = 1:2
    S = R.(sec{s});
    ax = nexttile(tl); hold(ax,'on');

    for r = 1:nP
        bar(ax, r, S.eta2(r), 0.62, 'FaceColor', C(r,:), 'EdgeColor','k', ...
            'LineWidth', 0.8);
    end
    % CI whiskers
    for r = 1:nP
        line(ax, [r r], [S.ci(1,r) S.ci(2,r)], 'Color','k','LineWidth',1.3);
        line(ax, r+[-.1 .1], [S.ci(1,r) S.ci(1,r)], 'Color','k','LineWidth',1.3);
        line(ax, r+[-.1 .1], [S.ci(2,r) S.ci(2,r)], 'Color','k','LineWidth',1.3);
    end

    % the null level -- the reference the bars must be read against
    hN = plot(ax, [0.4 nP+0.6], S.nullMean*[1 1], '--', ...
        'Color',[0.85 0.25 0.25], 'LineWidth',1.4);

    top = max(S.ci(2,:));
    % paired-difference brackets
    D = S.delta;
    keep = true(height(D),1);
    switch lower(p.Results.ShowPairs)
        case 'none', keep(:) = false;
    end
    % 'adjacent' is resolved below, by name -- D.from/D.to are stage NAMES.
    if strcmpi(p.Results.ShowPairs,'adjacent')
        fi = arrayfun(@(i) find(strcmp(R.names, D.from(i))), (1:height(D))');
        ti = arrayfun(@(i) find(strcmp(R.names, D.to(i))),   (1:height(D))');
        keep = (ti - fi) == 1;
    end
    di = find(keep);
    step = 0.085*max(top, eps);
    for j = 1:numel(di)
        i = di(j);
        a = find(strcmp(R.names, D.from(i)));
        b = find(strcmp(R.names, D.to(i)));
        yb = top + step*(j+0.4);
        line(ax, [a a b b], [yb-step*0.22 yb yb yb-step*0.22], 'Color','k','LineWidth',1);
        text(ax, (a+b)/2, yb, sprintf('p=%.3f', D.p(i)), ...
            'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8);
    end
    if ~isempty(di), top = top + step*(numel(di)+1.6); end

    set(ax,'XTick',1:nP,'XTickLabel',R.names,'XTickLabelRotation',18, ...
        'TickLabelInterpreter','none');
    xlim(ax,[0.4 nP+0.6]);
    ylim(ax,[0 max(top*1.10, S.nullMean*1.6)]);
    ylabel(ax, '\eta^2  (variance share)');
    title(ax, ttl{s}, 'FontWeight','bold','Interpreter','none');
    if s == 1
        legend(ax, hN, sprintf('permutation null (%.3f)', S.nullMean), ...
            'Location','northeast','Box','off','FontSize',8);
    else
        legend(ax, hN, sprintf('permutation null (%.3f)', S.nullMean), ...
            'Location','northwest','Box','off','FontSize',8);
    end
    box(ax,'off'); hold(ax,'off');
end

t = char(p.Results.Title);
if isempty(t)
    t = sprintf(['Variance attributable to study vs intervention class (%s, ' ...
        '%d bootstrap)'], R.metric, R.nBoot);
end
title(tl, t, 'FontWeight','bold','Interpreter','none');
end
