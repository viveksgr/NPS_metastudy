function plotBasisCompare(Rall, names, ttl, varargin)
% plotBasisCompare  Pairwise decoding accuracy across feature sets, each
%                   against its OWN permutation null.
%
%   plotBasisCompare(Rall, names, 'Pairwise decoding by feature set')
%   plotBasisCompare(Rall, names, ttl, 'Err','ci')
%
%   Rall  - cell array of run_decode_pairwise results, one per feature set
%   names - matching cellstr of display names
%   ttl   - title
%
% WHAT IS DRAWN
%   bar            mean pairwise balanced accuracy over the intervention pairs
%   dashed, PER BAR that feature set's OWN arm-level permutation floor. The
%                  floors are NOT common: a higher-dimensional set fits arm
%                  structure under shuffled labels more easily, so its chance
%                  level is genuinely lower (here 0.44 at 45 dims vs 0.49 at
%                  1-2 dims). One shared line would misrank the sets, which is
%                  the whole reason each is tested against its own null.
%   solid grey     analytic chance, 0.5
%   error bar      bootstrap over STUDIES; +/-1 SE by default ('Err','ci' for
%                  a 95% interval). It is not the test -- the permutation is.
%   asterisks      that set's permutation p against its own floor
%
% THE Y AXIS IS TRUNCATED near chance, because the accuracies live in a narrow
% band (0.52-0.61) and a zero-based axis renders every bar identical. The
% chance line is drawn solid so the truncation cannot be missed. If you want
% the un-truncated comparison, the honest version is BA minus each set's own
% floor, which starts at zero legitimately -- pass 'Mode','excess'.
%
% COMPARE THE BARS TO THEIR OWN DASHED LINES, not to each other: raw accuracy
% is not comparable across sets of different dimensionality, the distance
% above the set's own floor is.
%
% Options
%   'Err'   'se' (default) | 'ci'   bootstrap +/-1 SE or 95% interval
%   'Mode'  'raw' (default) | 'excess'   raw accuracy, or accuracy minus floor
%   'Dims'  vector of dimensionalities, appended to the tick labels
%
% See also RUN_DECODE_PAIRWISE, PLOTICDIFFERENTIATION.

    p = inputParser;
    addParameter(p,'Err','se',@(x)any(strcmpi(x,{'se','ci'})));
    addParameter(p,'Mode','raw',@(x)any(strcmpi(x,{'raw','excess'})));
    addParameter(p,'Dims',[],@isnumeric);
    % analytic chance: 0.5 for 2-class, 1/nClass for multiclass. Taken from the
    % results when they carry it, so a multiclass comparison does not silently
    % get a 2-class reference line.
    addParameter(p,'Chance',[],@(x)isempty(x)||isnumeric(x));
    parse(p,varargin{:});
    isExcess = strcmpi(p.Results.Mode,'excess');
    mult = 1; errName = '+/-1 bootstrap SE';
    if strcmpi(p.Results.Err,'ci'), mult = 1.96; errName = '95% bootstrap CI'; end

    nB = numel(Rall);
    y   = cellfun(@(R) R.OverallMean,  Rall(:));
    se  = cellfun(@(R) R.OverallSE,    Rall(:));
    flo = cellfun(@(R) R.PermFloor,    Rall(:));
    pv  = cellfun(@(R) R.pOverallUsed, Rall(:));

    nm = names(:);
    if ~isempty(p.Results.Dims)
        for j = 1:nB, nm{j} = sprintf('%s (%dD)', nm{j}, p.Results.Dims(j)); end
    end

    chance = p.Results.Chance;
    if isempty(chance)
        if isfield(Rall{1},'Chance'), chance = Rall{1}.Chance; else, chance = 0.5; end
    end
    if isExcess
        yv = y - flo; base = 0; chance = [];
    else
        yv = y; base = min([flo; y-mult*se]) - 0.02*max(1,chance/0.5);
    end

    % behavioural baseline distinguished from the neural sets
    cols = repmat([0.20 0.45 0.70], nB, 1);
    isBehav = contains(lower(string(names(:))), 'pain') | ...
              contains(lower(string(names(:))), 'self-report');
    cols(isBehav,:) = repmat([0.45 0.60 0.35], sum(isBehav), 1);

    figure('Position',[0.5 0.5 660 460]); hold on;
    set(gca,'Position',[0.13 0.34 0.82 0.52]);   % room for the rotated labels
                                                 % plus a two-line xlabel

    for j = 1:nB
        bar(j, yv(j)-base, 0.64, 'BaseValue', 0, 'FaceColor', cols(j,:), ...
            'EdgeColor','k');
    end
    % shift the tick labels back to true units rather than the plotted offset
    yt = get(gca,'YTick');
    set(gca,'YTickLabel', compose('%.2f', yt+base));

    errorbar(1:nB, yv-base, mult*se, 'k','linestyle','none', ...
        'LineWidth',1.2,'CapSize',7);

    hN = gobjects(0);
    if ~isExcess
        for j = 1:nB
            h = plot([j-0.34 j+0.34],[flo(j) flo(j)]-base,'k--','LineWidth',1.4);
            if isempty(hN), hN = h; end
        end
        hC = plot([0.4 nB+0.6],[chance chance]-base,'-','Color',[0.55 0.55 0.55], ...
            'LineWidth',1.1);
        chTxt = sprintf('chance (%.3g)', chance);
    else
        hN = plot([0.4 nB+0.6],[0 0],'k--','LineWidth',1.4);
        hC = gobjects(0);
    end

    top = max(yv-base + mult*se);
    pad = 0.07*top;
    for j = 1:nB
        s = pStars(pv(j));
        if isempty(s), continue; end
        text(j, yv(j)-base+mult*se(j)+0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','Color','r');
    end

    set(gca,'XTick',1:nB,'XTickLabel',nm,'XTickLabelRotation',25, ...
        'TickLabelInterpreter','none');
    xlim([0.4 nB+0.6]); ylim([0 top+2.2*pad]);
    if isExcess
        ylabel('pairwise balanced accuracy ABOVE own null');
    else
        ylabel('pairwise balanced accuracy');
    end
    xlabel(['dashed = that feature set''s OWN arm-level permutation floor  |  ' ...
        'stars = its permutation test' newline ...
        'error bars = ' errName ' over studies (not the test)  |  ' ...
        'compare each bar to ITS OWN line'], 'FontSize',7.5);
    if ~isExcess && ~isempty(hC)
        legend([hN hC],{'own permutation floor',chTxt}, ...
            'Location','northoutside','Orientation','horizontal','Box','off','FontSize',8);
    else
        legend(hN,'own permutation floor','Location','northoutside','Box','off','FontSize',8);
    end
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
