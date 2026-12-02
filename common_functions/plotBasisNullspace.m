function plotBasisNullspace(R, varargin)
% plotBasisNullspace  Decoding ABOVE EACH BASIS'S OWN FLOOR, before and after
%                     the relief axis is removed.
%
%   plotBasisNullspace(R)                     % R from run_basis_nullspace
%   plotBasisNullspace(R, 'Err','ci')
%
% WHY EXCESS OVER THE FLOOR AND NOT RAW ACCURACY. Removing a dimension lowers
% the PERMUTATION FLOOR as well as the accuracy: a lower-dimensional LDA fits
% shuffled arm structure less easily, so its chance level genuinely drops. A
% raw full-minus-null difference therefore mixes the loss of signal with the
% loss of overfitting, and can even come out backwards. Distance above each
% run's own floor puts the two on one ruler, and gives an axis whose zero means
% something ("indistinguishable from this basis's own null"), so unlike the raw
% version it can start at zero honestly.
%
% WHAT IS DRAWN
%   dark bar     full basis:       accuracy - its own permutation floor
%   light bar    null space:       accuracy - its own permutation floor
%                (the two floors are DIFFERENT numbers; that is the point)
%   dashed zero  each run's own floor, now a common baseline
%   error bar    bootstrap over STUDIES, +/-1 SE by default. Not the test.
%   stars ON a bar        that run's own permutation p vs its own floor
%   stars ON the bracket  the TWO-TAILED PAIRED permutation test on the drop
%
% THE BRACKET IS THE ONLY THING THAT LICENSES "IT COLLAPSED". Two bars where
% the left has stars and the right does not is NOT evidence that they differ --
% that is the difference-between-significances fallacy. The bracket tests the
% difference directly, recomputing it inside each shared label shuffle.
%
% A BASIS WITH NO NULL SPACE (raw self-report, 1-D) gets no second bar and is
% marked n/a. It is deliberately not drawn as a zero bar: "the residual carries
% nothing" and "there is no residual" are different statements, and a zero bar
% would assert the first while the truth is the second.
%
% STILL COMPARE WITHIN A BASIS. The excess scale fixes the full-vs-null
% comparison; it does NOT fix the across-basis one, because the residual
% dimensionalities differ (1-D for the signature pairs, 44-D for the products)
% and a 1-D residual has far less room to retain anything. Read the pairs, not
% the row.
%
% Options
%   'Err'     'se' (default) | 'ci'    bootstrap +/-1 SE or 95% interval
%   'Bracket' true (default) | false   draw the paired drop test
%   'Dims'    override the dimension annotations on the tick labels
%
% See also RUN_BASIS_NULLSPACE, PLOTBASISCOMPARE, RUN_IC_NULLSPACE.

    p = inputParser;
    addParameter(p,'Err','se',@(x)any(strcmpi(x,{'se','ci'})));
    addParameter(p,'Bracket',true,@islogical);
    addParameter(p,'Dims',[],@isnumeric);
    addParameter(p,'Analysis','pairwise', ...
        @(x)any(strcmpi(x,{'pairwise','multiclass'})));
    parse(p,varargin{:});
    isMC = strcmpi(p.Results.Analysis,'multiclass');

    % The two analyses carry DIFFERENT error bars and the label must say which:
    % run_decode_pairwise bootstraps over studies, run_decode_study takes the
    % SEM across per-study values. Neither is the test.
    if isMC
        Fc = R.fullMC; Nc = R.nullMC;
        dl = R.deltaMC; pd = R.pDeltaMC;
        errBase = 'SEM across studies';
    else
        Fc = R.full; Nc = R.null;
        dl = R.delta; pd = R.pDelta;
        errBase = 'bootstrap SE over studies';
    end
    mult = 1; errName = ['+/-1 ' errBase];
    if strcmpi(p.Results.Err,'ci'), mult = 1.96; errName = ['95% ' errBase]; end

    names = R.names(:); nB = numel(names);
    dims  = p.Results.Dims; if isempty(dims), dims = R.dims; end

    % Bases that cannot in principle answer this question (too few dimensions
    % for nClass means) are drawn desaturated. They are kept for figure
    % consistency with the pairwise panel, not as evidence.
    capF = false(nB,1); capN = false(nB,1);
    if isMC && isfield(R,'cappedFull')
        capF = logical(R.cappedFull(:)); capN = logical(R.cappedNull(:));
    end

    exF = nan(nB,1); seF = nan(nB,1); pF = nan(nB,1);
    exN = nan(nB,1); seN = nan(nB,1); pN = nan(nB,1);
    hasNull = false(nB,1); hasFull = false(nB,1);
    for b = 1:nB
        if isempty(Fc{b}), continue; end
        hasFull(b) = true; F = Fc{b};
        exF(b) = F.OverallMean - F.PermFloor; seF(b) = F.OverallSE;
        pF(b)  = F.pOverallUsed;
        if ~isempty(Nc{b})
            hasNull(b) = true; N = Nc{b};
            exN(b) = N.OverallMean - N.PermFloor; seN(b) = N.OverallSE;
            pN(b)  = N.pOverallUsed;
        end
    end

    nm = cell(nB,1);
    for j = 1:nB
        if hasNull(j)
            nm{j} = sprintf('%s (%dD -> %dD)', names{j}, dims(j), dims(j)-1);
        else
            nm{j} = sprintf('%s (%dD)', names{j}, dims(j));
        end
    end

    cF = [0.17 0.36 0.60];        % full basis
    cN = [0.62 0.76 0.90];        % null space
    w  = 0.32; off = 0.18;

    figure('Position',[0.5 0.5 820 520]); hold on;
    % Generous bottom margin: the tick labels carry the dimension change
    % ("9D -> 8D") and are long, so they rotate into the y-label unless the
    % axes is pushed up and right.
    set(gca,'Position',[0.095 0.40 0.86 0.44]);

    gF = [0.62 0.62 0.62]; gN = [0.84 0.84 0.84];   % desaturated = capped
    hF = bar(nan,nan,'FaceColor',cF,'EdgeColor','k');     % legend proxies
    hN = bar(nan,nan,'FaceColor',cN,'EdgeColor','k');
    for j = 1:nB
        if ~hasFull(j), continue; end
        if capF(j), c1 = gF; else, c1 = cF; end
        bar(j-off, exF(j), w, 'FaceColor',c1, 'EdgeColor','k');
        if hasNull(j)
            if capN(j), c2 = gN; else, c2 = cN; end
            bar(j+off, exN(j), w, 'FaceColor',c2, 'EdgeColor','k');
        end
    end
    errorbar(  (1:nB)'-off, exF, mult*seF, 'k','linestyle','none', ...
        'LineWidth',1.1,'CapSize',6);
    errorbar(  (1:nB)'+off, exN, mult*seN, 'k','linestyle','none', ...
        'LineWidth',1.1,'CapSize',6);

    hZ = plot([0.4 nB+0.6],[0 0],'k--','LineWidth',1.4);

    % ---- scale, computed from everything that will be drawn ----
    hi = max([exF(hasFull)+mult*seF(hasFull); ...
              exN(hasNull)+mult*seN(hasNull); 0]);
    lo = min([exF(hasFull)-mult*seF(hasFull); ...
              exN(hasNull)-mult*seN(hasNull); 0]);
    span = max(hi-lo, eps); pad = 0.055*span;

    % ---- per-bar stars: each run vs its OWN floor ----
    for j = 1:nB
        if ~hasFull(j), continue; end
        starAt(j-off, exF(j)+mult*seF(j)+0.25*pad, pF(j));
        if hasNull(j)
            starAt(j+off, exN(j)+mult*seN(j)+0.25*pad, pN(j));
        else
            text(j+off, 0.5*pad, 'n/a', 'HorizontalAlignment','center', ...
                'FontSize',7.5,'Color',[0.45 0.45 0.45]);
        end
    end

    % ---- bracket: the PAIRED test on the drop ----
    if p.Results.Bracket
        for j = 1:nB
            if ~hasNull(j) || isnan(pd(j)), continue; end
            yb = max(exF(j)+mult*seF(j), exN(j)+mult*seN(j)) + 1.5*pad;
            plot([j-off j-off j+off j+off],[yb-0.25*pad yb yb yb-0.25*pad], ...
                'k-','LineWidth',0.9);
            s = pStars(pd(j)); if isempty(s), s = 'n.s.'; end
            text(j, yb+0.1*pad, s, 'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom','FontWeight','bold', ...
                'FontSize',9,'Color',[0.75 0.1 0.1]);
            hi = max(hi, yb+2.2*pad);
        end
    end

    set(gca,'XTick',1:nB,'XTickLabel',nm,'XTickLabelRotation',18, ...
        'TickLabelInterpreter','none','FontSize',8.5);
    xlim([0.4 nB+0.6]); ylim([min(lo-pad,-pad) hi+2.4*pad]);
    if isMC
        ylabel('8-way accuracy above own floor','FontSize',9.5);
    else
        ylabel('pairwise balanced accuracy above own floor','FontSize',9.5);
    end
    xl = ['bars = distance above each run''s OWN arm-level floor (the two floors differ)  |  ' ...
        'error bars = ' errName newline ...
        'stars on a bar = that run vs its own floor  |  ' ...
        'stars on the bracket = TWO-TAILED PAIRED test on the drop'];
    if isMC && any(capF | capN)
        xl = [xl newline ...
            'GREY = too few dimensions to separate the class means at all; ' ...
            'shown for consistency, not as evidence'];
    end
    xlabel(xl, 'FontSize',7.5);
    legend([hF hN hZ],{'full basis','null space (relief axis removed)', ...
        'own permutation floor'},'Location','northoutside', ...
        'Orientation','horizontal','Box','off','FontSize',8);
    if isMC
        title(['8-way decoding before and after removing each basis''s relief ' ...
            'axis'],'Interpreter','none');
    else
        title(['Pairwise decoding before and after removing each basis''s ' ...
            'relief axis'],'Interpreter','none');
    end
    box off; hold off;
end

% -------------------------------------------------------------------------
function starAt(x, y, pv)
    s = pStars(pv); if isempty(s), return; end
    text(x, y, s, 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontWeight','bold','Color','r');
end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
