function plotICDifferentiation(R, ttl, varargin)
% plotICDifferentiation  How far apart the interventions sit along each
%                        component -- the differentiation axis on its own.
%
%   plotICDifferentiation(R, 'Intervention differentiation by component')
%   plotICDifferentiation(R, ttl, 'Sort','none')
%
%   R   - struct from run_ic_specificity
%   ttl - title
%
% THE QUANTITY. Each component has a profile of 8 signed effect sizes, one per
% intervention class (d_k = that class's mean standardized difference along the
% component, averaged over the 7 pairs it takes part in). Those 8 values sum to
% ZERO by construction -- every pair contributes +d to one class and -d to the
% other -- so the mean carries no information and the SPREAD is the whole
% statistic:
%
%     bar height = RMS(d) = sqrt(mean_k d_k^2)
%
% With a zero mean that is exactly the standard deviation of the profile, i.e.
% HOW FAR APART THE EIGHT INTERVENTIONS SIT ALONG THAT COMPONENT, in Cohen's d
% units.
%
% THE DASHED LINE IS PER BAR, and has to be: each component has its own noise
% floor under arm-level relabelling, and they differ a lot (a high-variance
% component spreads further by chance). Insula's raw 0.397 looks like clear
% second place until you see its own floor at 0.350. One shared threshold would
% misrank the components.
%
% READING IT. A bar clearly above its own line = interventions differ along
% that component. A bar at or below its line, in a component that is otherwise
% RELIABLY MEASURED (check the ICC, see run_ic_reliability), is a COMMON
% FACTOR: real signal, the same across every intervention. That is a claim
% about shared machinery, not a failed test -- PAG and thalamus are the cases.
%
% Caveat worth keeping: "at its own floor" is a failure to reject, not evidence
% of sameness. Components whose p sits just above the threshold are undetermined
% rather than common; only an equivalence test would license the stronger word.
%
% Options
%   'Sort'   'excess' (default) ascending by distance above its own null, so
%            the axis reads common-factor -> intervention-related; 'none' keeps
%            component order
%   'yLabel'
%
% See also RUN_IC_SPECIFICITY, RUN_IC_RELIABILITY, PLOTICSPECIFICITY.

    p = inputParser;
    addParameter(p,'Sort','excess',@(x)any(strcmpi(x,{'excess','none'})));
    addParameter(p,'yLabel','spread of interventions  (RMS Cohen''s d)', ...
        @(x)ischar(x)||isstring(x));
    parse(p,varargin{:});

    nC  = numel(R.coords);
    y   = R.Diff(:);
    thrHi = R.DiffNull975(:); thrLo = R.DiffNull025(:);
    pHi = R.pDiffHi(:); pLo = R.pDiffLo(:);
    hasCI = isfield(R,'DiffLo') && ~all(isnan(R.DiffLo));
    if hasCI, cLo = R.DiffLo(:); cHi = R.DiffHi(:); else, cLo = y; cHi = y; end
    nm  = cell(nC,1);
    for j = 1:nC
        if isempty(R.labels{j}), nm{j} = R.coords{j};
        else,                    nm{j} = sprintf('%s %s', R.coords{j}, R.labels{j});
        end
    end

    ord = (1:nC)';
    if strcmpi(p.Results.Sort,'excess'), [~,ord] = sort(y-thrHi,'ascend'); end
    y=y(ord); thrHi=thrHi(ord); thrLo=thrLo(ord); pHi=pHi(ord); pLo=pLo(ord);
    cLo=cLo(ord); cHi=cHi(ord); nm=nm(ord); cls=R.class(ord);

    colMap = containers.Map( ...
        {'intervention-related','common factor','undetermined','uninformative'}, ...
        {[0.78 0.25 0.15], [0.20 0.45 0.70], [0.72 0.72 0.72], [0.88 0.88 0.88]});

    figure('Position',[0.5 0.5 700 380]); hold on;
    set(gca,'Position',[0.13 0.30 0.82 0.58]);   % room for rotated labels
    for j = 1:nC
        bar(j, y(j), 0.66, 'FaceColor', colMap(cls{j}), 'EdgeColor','k');
    end
    if hasCI
        errorbar(1:nC, y, y-cLo, cHi-y, 'k', 'linestyle','none', ...
            'LineWidth',1.1,'CapSize',5);
    end

    hN = gobjects(0); hL = gobjects(0);
    for j = 1:nC
        h  = plot([j-0.36 j+0.36],[thrHi(j) thrHi(j)],'k--','LineWidth',1.3);
        h2 = plot([j-0.36 j+0.36],[thrLo(j) thrLo(j)],':','Color',[0.35 0.35 0.35], ...
            'LineWidth',1.2);
        if isempty(hN), hN = h; hL = h2; end
    end

    ymax = max([y; thrHi; cHi]); pad = 0.07*ymax;
    for j = 1:nC
        % two-tailed: mark whichever tail it is in
        if     pHi(j) <= 0.025, st = pStars(2*pHi(j)); col = [0.80 0.10 0.10];
        elseif pLo(j) <= 0.025, st = pStars(2*pLo(j)); col = [0.10 0.25 0.70];
        else,  st = '';
        end
        if isempty(st), continue; end
        text(j, max(y(j),cHi(j))+0.2*pad, st, 'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','Color',col);
    end

    set(gca,'XTick',1:nC,'XTickLabel',nm,'XTickLabelRotation',35, ...
        'TickLabelInterpreter','none');
    xlim([0.4 nC+0.6]); ylim([0 ymax+2.4*pad]);
    ylabel(p.Results.yLabel);
    xlabel(['dashed/dotted = that component''s own arm-shuffle null, 97.5th and 2.5th pct' ...
        newline 'error bars = within-arm subject bootstrap (spread only, NOT the test)' ...
        newline 'stars = two-tailed permutation test; red = differentiates, blue = converges'], ...
        'FontSize',7.5);
    legend([hN hL],{'null 97.5 pct','null 2.5 pct'},'Location','northwest', ...
        'Box','off','FontSize',7.5);
    title(ttl,'Interpreter','none'); box off; hold off;
end

% -------------------------------------------------------------------------
function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
