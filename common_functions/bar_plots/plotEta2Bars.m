function fig = plotEta2Bars(R, varargin)
% PLOTETA2BARS  Variance share of study vs intervention class, across stages.
%
%   fig = plotEta2Bars(R)                    % R from run_eta2_bootstrap
%   plotEta2Bars(R, 'Colors', cl, 'Title', '...')
%
% Two panels, three bars each: the share of variance explained by group in a
% one-way ANOVA, at each preprocessing stage, with 95%% CIs.
%
%   left   STUDY -- one observation per SUBJECT, grouped by arm (43 levels)
%   right  CLASS -- one observation per ARM (arm mean), grouped by class (8)
%
% PLOTS OMEGA2 BY DEFAULT, NOT ETA2. eta2 is biased upward by (k-1)/(N-1) --
% 0.024 for study but 0.167 for class -- so an eta2 bar must be read against a
% non-zero null, which is easy to get wrong. omega2 subtracts that bias, so ITS
% null is zero and the bar height IS the effect. The dashed reference line sits
% at 0 for omega2 and at the permutation null for eta2.
%
% The interval is .ciExact (inverting the noncentral F), an interval for the
% POPULATION variance share, which is what omega2 estimates -- so they pair.
% It assumes equal within-group variance; where that fails badly (the RAW
% stage, whose within-arm variances span six orders of magnitude) pass
% 'CI','pivotal' for the reflected bootstrap instead. The old percentile
% interval (R.ci) is NOT plotted: it is shifted up by about one nullMean, which
% is what made the error bars appear to float above the bars.
%
% The bracket p is a PAIRED bootstrap difference -- the stages share subjects,
% so overlapping CIs do NOT mean "no difference".
%
% Options
%   'Colors'    3 x 3 bar colours (default a grey->blue ramp)
%   'Title'     figure title
%   'ShowPairs' brackets to draw: 'adjacent' (default), 'all', or 'none'
%   'Statistic' 'omega2' (default) or 'eta2'
%   'CI'        'exact' (default, noncentral F) or 'pivotal' (basic bootstrap)
%
% See also RUN_ETA2_BOOTSTRAP, QC_PIPELINE_METRICS.

p = inputParser;
addParameter(p,'Colors',[0.62 0.62 0.62; 0.35 0.55 0.78; 0.13 0.33 0.58], ...
    @(x)isnumeric(x)&&size(x,2)==3);
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
addParameter(p,'ShowPairs','adjacent',@(x)any(strcmpi(x,{'all','adjacent','none'})));
addParameter(p,'Statistic','omega2',@(x)any(strcmpi(x,{'omega2','eta2'})));
addParameter(p,'CI','exact',@(x)any(strcmpi(x,{'exact','pivotal'})));
parse(p,varargin{:});
C = p.Results.Colors;
useOmega = strcmpi(p.Results.Statistic,'omega2');
useExact = strcmpi(p.Results.CI,'exact');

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

    if useOmega, val = S.omega2; else, val = S.eta2; end
    if useExact && isfield(S,'ciExact'), ci = S.ciExact; else, ci = S.ciBasic; end
    bad = ~all(isfinite(ci),1);                 % inversion can fail -> fall back
    if any(bad), ci(:,bad) = S.ciBasic(:,bad); end
    if useOmega, nullLvl = 0; else, nullLvl = S.nullMean; end

    for r = 1:nP
        bar(ax, r, val(r), 0.62, 'FaceColor', C(r,:), 'EdgeColor','k', ...
            'LineWidth', 0.8);
    end
    % CI whiskers
    for r = 1:nP
        line(ax, [r r], [ci(1,r) ci(2,r)], 'Color','k','LineWidth',1.3);
        line(ax, r+[-.1 .1], [ci(1,r) ci(1,r)], 'Color','k','LineWidth',1.3);
        line(ax, r+[-.1 .1], [ci(2,r) ci(2,r)], 'Color','k','LineWidth',1.3);
    end

    % the reference level: 0 for omega2 (bias already removed), else the null
    hN = plot(ax, [0.4 nP+0.6], nullLvl*[1 1], '--', ...
        'Color',[0.85 0.25 0.25], 'LineWidth',1.4);

    top = max(ci(2,:));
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
    ylim(ax,[min(0, 1.2*min(ci(1,:))), max(top*1.10, max(nullLvl*1.6, eps))]);
    if useOmega
        ylabel(ax, '\omega^2  (variance share, bias-corrected)');
    else
        ylabel(ax, '\eta^2  (variance share)');
    end
    title(ax, ttl{s}, 'FontWeight','bold','Interpreter','none');
    if useOmega
        lgd = 'null = 0 (bias removed)';
    else
        lgd = sprintf('permutation null (%.3f)', S.nullMean);
    end
    if s == 1
        legend(ax, hN, lgd, 'Location','northeast','Box','off','FontSize',8);
    else
        legend(ax, hN, lgd, 'Location','northwest','Box','off','FontSize',8);
    end
    box(ax,'off'); hold(ax,'off');
end

t = char(p.Results.Title);
if isempty(t)
    if useOmega, st = '\omega^2'; else, st = '\eta^2'; end
    if useExact, cl = 'noncentral-F CI'; else, cl = 'pivotal bootstrap CI'; end
    t = sprintf('Variance attributable to study vs intervention class (%s, %s, %s)', ...
        R.metric, st, cl);
end
title(tl, t, 'FontWeight','bold','Interpreter','tex');
end
