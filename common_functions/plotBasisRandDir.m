function plotBasisRandDir(R, ttl, varargin)
% plotBasisRandDir  Extended-data panel for run_basis_randdir: is the relief
%                   axis a special direction, or just a direction?
%
% PANEL A -- three bars per basis, on the accuracy scale:
%   full            decoding using the whole basis
%   w_hat removed   after deleting that basis's own neural->relief axis
%   random removed  mean over N_RAND arbitrary unit directions of the SAME
%                   space, whiskered at its 2.5-97.5 percentiles
%
% The third bar is what answers the objection. "The signatures only collapse
% because their residual is 1-D" is settled by seeing where a RANDOM 1-D
% residual of the same basis lands: if it sits near the full bar, then 1-D
% residuals are not inherently crippled and dimensionality is not what killed
% them.
%
% PANEL B -- the punchline, drawn only when run_basis_randdir was given
% 'NullFloor'. Two retained fractions per basis, sharing a numerator and
% differing only in the denominator:
%   vs full      run_basis_nullspace's own column; denominator is the full
%                d-dimensional basis, so it carries the dimensionality confound
%   vs random    denominator is a random direction-removal of the same space,
%                so BOTH sides are (d-1)-dimensional
% Agreement between the two bars is the result: the retained fraction was not
% a dimensionality artifact.
%
% NO PERMUTATION FLOOR IS DRAWN IN PANEL A, deliberately. All three bars of a
% basis are decoded on the same rows and folds and the last two have the same
% residual dimensionality, so they share a floor and it cancels out of every
% comparison made here. "Does the null space beat chance" is a different
% question and belongs to plotBasisNullspace, which does draw floors. Only the
% 0.5 two-class chance line is shown, as an anchor. (Panel B's floor is inside
% the numbers, not on the axis.)
%
% Stars on the w_hat bar mark its two-tailed rank p within that basis's own
% random-direction distribution -- weak by construction, see the warning in
% run_basis_randdir. They are drawn because this is a bar plot; the result is
% panel B, not the stars.
%
%   plotBasisRandDir(R, 'Cost of removing the relief axis')
%   plotBasisRandDir(R, ttl, 'yLabel','Pairwise balanced accuracy')
%
% See also RUN_BASIS_RANDDIR, PLOTBASISNULLSPACE, PLOTBASISCOMPARE.

p = inputParser;
addParameter(p,'yLabel','Pairwise balanced accuracy',@(x)ischar(x)||isstring(x));
% 'Rbn': the run_basis_nullspace result (section 1.1). When given, ONE panel is
% drawn instead: full model, null space and random-direction removal per basis,
% all as excess over floor, with bootstrap SEs on full and null -- see
% single_panel below. This is the section 1.1 main figure.
addParameter(p,'Rbn',[]);
parse(p,varargin{:});
if ~isempty(p.Results.Rbn), single_panel(R, p.Results.Rbn, ttl); return; end

keep = ~cellfun(@isempty, R.accRand);
idx  = find(keep);
nB   = numel(idx);
if nB == 0, error('plotBasisRandDir: no basis has a null space to plot.'); end

names = R.names(idx);
dims  = R.dims(idx);
aF = R.accFull(idx); aW = R.accWhat(idx);
aR = R.randMean(idx); lo = R.rand025(idx); hi = R.rand975(idx);
pv = R.pRand(idx);

hasRet = isfield(R,'retainedVsRandom') && any(~isnan(R.retainedVsRandom(idx)));
if hasRet
    rF = R.retainedVsFull(idx); rR = R.retainedVsRandom(idx);
end

cl = [0.72 0.72 0.75;    % full
      0.85 0.33 0.30;    % w_hat removed
      0.45 0.60 0.80];   % random removed

lab = arrayfun(@(k) sprintf('%s (%d\\rightarrow%d)', names{k}, dims(k), dims(k)-1), ...
    1:nB, 'UniformOutput', false);

% Explicit axes positions, not subplot(): each panel carries a northoutside
% legend, and at subplot's default width those two legends are wider than their
% axes and overlap each other across the middle of the figure.
if hasRet
    figure('Position',[0.5 0.5 1040 400]);
    ax1 = axes('Position',[0.075 0.26 0.375 0.52]); hold(ax1,'on');
else
    figure('Position',[0.5 0.5 620 360]);
    ax1 = axes('Position',[0.13 0.26 0.80 0.52]); hold(ax1,'on');
end

% ---------------- panel A: accuracy ----------------
w = 0.26;
h = gobjects(3,1);
for b = 1:nB
    x = b + [-w 0 w];
    h(1) = bar(ax1, x(1), aF(b), w*0.9, 'FaceColor', cl(1,:), 'EdgeColor','k');
    h(2) = bar(ax1, x(2), aW(b), w*0.9, 'FaceColor', cl(2,:), 'EdgeColor','k');
    h(3) = bar(ax1, x(3), aR(b), w*0.9, 'FaceColor', cl(3,:), 'EdgeColor','k');
    % whisker on the random bar only: the other two are single fitted values,
    % not distributions, and a matching error bar would imply a spread that was
    % never estimated.
    plot(ax1, [x(3) x(3)], [lo(b) hi(b)], 'k-', 'LineWidth', 1.2);
    plot(ax1, x(3)+[-1 1]*w*0.25, [lo(b) lo(b)], 'k-', 'LineWidth', 1.2);
    plot(ax1, x(3)+[-1 1]*w*0.25, [hi(b) hi(b)], 'k-', 'LineWidth', 1.2);
end

yl  = [min([aF;aW;lo;0.5]) max([aF;aW;hi;0.5])];
pad = 0.08*diff(yl);
hCh = plot(ax1, [0.4 nB+0.6], [0.5 0.5], 'k--', 'LineWidth', 1.1);
for b = 1:nB
    s = pStars(pv(b));
    if isempty(s), continue; end
    text(ax1, b, min(aW(b), aF(b)) - 0.35*pad, s, 'HorizontalAlignment','center', ...
        'VerticalAlignment','top', 'FontWeight','bold');
end

set(ax1,'XTick',1:nB,'XTickLabel',lab,'XTickLabelRotation',20, ...
    'TickLabelInterpreter','tex');
xlim(ax1,[0.4 nB+0.6]); ylim(ax1,[yl(1)-2.2*pad, yl(2)+pad]);
ylabel(ax1, p.Results.yLabel);
title(ax1, ttl, 'Interpreter','none');
legend(ax1, [h(1) h(2) h(3) hCh], ...
    {'full basis','relief axis removed','random direction (2.5-97.5)', ...
     'chance'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off', ...
    'FontSize',7.5,'NumColumns',2);
box(ax1,'off'); hold(ax1,'off');

if ~hasRet, return; end

% ---------------- panel B: retained fraction ----------------
ax2 = axes('Position',[0.585 0.26 0.375 0.52]); hold(ax2,'on');
w2 = 0.19;
g = gobjects(2,1);
for b = 1:nB
    g(1) = bar(ax2, b-w2, 100*rF(b), w2*1.7, 'FaceColor',[0.55 0.55 0.58], ...
        'EdgeColor','k');
    g(2) = bar(ax2, b+w2, 100*rR(b), w2*1.7, 'FaceColor',[0.30 0.55 0.45], ...
        'EdgeColor','k');
end
plot(ax2, [0.4 nB+0.6], [0 0], 'k-', 'LineWidth', 0.8);
yr = [min([0; 100*rF(:); 100*rR(:)]) max([100; 100*rF(:); 100*rR(:)])];
padr = 0.10*diff(yr);
hHund = plot(ax2, [0.4 nB+0.6], [100 100], ':', 'Color',[0.5 0.5 0.5], ...
    'LineWidth', 1.1);
set(ax2,'XTick',1:nB,'XTickLabel',lab,'XTickLabelRotation',20, ...
    'TickLabelInterpreter','tex');
xlim(ax2,[0.4 nB+0.6]); ylim(ax2,[yr(1)-padr, yr(2)+padr]);
ylabel(ax2,'Signal retained (%)');
title(ax2,'Dimension-fair check','Interpreter','none');
legend(ax2, [g(1) g(2) hHund], ...
    {'\div full basis (confounded by dims)', ...
     '\div random direction (dim-matched)','no loss'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off', ...
    'FontSize',7.5,'NumColumns',2,'Interpreter','tex');
box(ax2,'off'); hold(ax2,'off');
end

function single_panel(Rr, Rb, ttl)
% FULL vs NULL SPACE vs RANDOM-DIRECTION REMOVAL, one panel, excess over floor.
%
% Per basis, three bars:
%   dark    full model             accuracy - its own full-space floor,
%                                  +-1 study-bootstrap SE (1.1)
%   colour  relief axis removed    accuracy - its own null-space floor, +-1 SE
%   light   random direction removed  mean over N_RAND random unit directions
%                                  - the SAME null-space floor (identical
%                                  dimensionality, rows and folds, so the floor
%                                  is shared), +-1 study-bootstrap SE of
%                                  that mean (the 2.5-97.5 spread across
%                                  directions is in the CSV, not drawn)
% Stars on a bar: above its own floor (permutation p). Bracket over full and
% null: the paired permutation test of the DROP (1.1), drawn when p < .05.
% Raw pain has no null space and gets one bar.
%
% Comparing the colour bar with the light one is the dimension-fair test: for
% the signature pairs a random 1-D residual still decodes while the
% relief-removed one does not; for the ICs the two are close.
    assert(isequal(Rb.names(:), Rr.names(:)), ...
        'plotBasisRandDir: Rbn and the randdir result list the bases differently.');
    nB = numel(Rb.names);
    eF = nan(nB,1); sF = nan(nB,1); pF = nan(nB,1);
    eN = nan(nB,1); sN = nan(nB,1); pN = nan(nB,1);
    for b = 1:nB
        F = Rb.full{b};
        eF(b) = F.OverallMean - F.PermFloor; sF(b) = F.OverallSE; pF(b) = F.pOverallUsed;
        if ~isempty(Rb.null{b})
            N = Rb.null{b};
            eN(b) = N.OverallMean - N.PermFloor; sN(b) = N.OverallSE; pN(b) = N.pOverallUsed;
        end
    end
    eR = Rr.randMean - Rr.nullFloor;
    loR = Rr.rand025 - Rr.nullFloor; hiR = Rr.rand975 - Rr.nullFloor;
    % Stars on the random bar: its mean against the null space's permutation
    % distribution (run_basis_randdir 'NullPermDraws'; recomputed here from Rbn
    % for results saved before that field existed). Same floor, rows, folds
    % and dimensionality.
    if isfield(Rr,'pRandFloor')
        pR = Rr.pRandFloor(:);
    else
        pR = nan(nB,1);
        for b = 1:nB
            if ~isempty(Rb.null{b}) && ~isnan(Rr.randMean(b))
                pR(b) = perm_p(Rb.null{b}.PermNullOverall, Rr.randMean(b));
            end
        end
    end
    pD = nan(nB,1);
    if isfield(Rb,'pDelta'), pD = Rb.pDelta(:); end

    cF = [0.40 0.42 0.47]; cN = [0.85 0.33 0.30]; cR = [0.62 0.74 0.88];
    figure('Position',[0.5 0.5 640 400]);
    axes('Position',[0.12 0.26 0.84 0.56]); hold on;
    w = 0.26; h = gobjects(3,1);
    for b = 1:nB
        h(1) = bar(b-w, eF(b), w*0.9, 'FaceColor',cF, 'EdgeColor','k');
        if ~isnan(eN(b))
            h(2) = bar(b,   eN(b), w*0.9, 'FaceColor',cN, 'EdgeColor','k');
            h(3) = bar(b+w, eR(b), w*0.9, 'FaceColor',cR, 'EdgeColor','k');
        end
    end
    ok = ~isnan(sF); errorbar(find(ok)-w, eF(ok), sF(ok), 'k','LineStyle','none','LineWidth',1.1,'CapSize',4);
    ok = ~isnan(eN); errorbar(find(ok),   eN(ok), sN(ok), 'k','LineStyle','none','LineWidth',1.1,'CapSize',4);
    % Random bar: +-1 study-bootstrap SE of the MEAN over directions, the same
    % kind of error as the other two bars. Results computed before that SE
    % existed fall back to the 2.5-97.5 spread ACROSS directions, which is not
    % a CI (in a 2-D basis it reaches down to directions near w_hat itself).
    hasSE = isfield(Rr,'seRand') && any(~isnan(Rr.seRand));
    if hasSE
        loR = eR - Rr.seRand; hiR = eR + Rr.seRand; randLab = 'random direction removed (mean of directions)';
    else
        randLab = 'random direction removed (2.5-97.5 across directions)';
    end
    for b = find(~isnan(eR(:)))'
        plot([b+w b+w], [loR(b) hiR(b)], 'k-', 'LineWidth',1.1);
        plot(b+w+[-1 1]*0.05, [loR(b) loR(b)], 'k-', 'LineWidth',1.1);
        plot(b+w+[-1 1]*0.05, [hiR(b) hiR(b)], 'k-', 'LineWidth',1.1);
    end
    plot([0.4 nB+0.6], [0 0], 'k-', 'LineWidth',0.8);

    yAll = [eF+nz(sF); eF-nz(sF); eN+nz(sN); eN-nz(sN); loR; hiR];
    yl = [min([0; yAll]) max(yAll)]; pad = 0.10*diff(yl);
    for b = 1:nB
        put_star(b-w, eF(b), sF(b), pF(b), pad);
        if ~isnan(eN(b)), put_star(b, eN(b), sN(b), pN(b), pad); end
        if ~isnan(eR(b)), put_star(b+w, eR(b), hiR(b)-eR(b), pR(b), pad); end
        s = pStars(pD(b));
        if ~isempty(s)
            top = max([eF(b)+nz(sF(b)), eN(b)+nz(sN(b)), hiR(b)]) + 1.6*pad;
            plot([b-w b-w b b], [top-0.35*pad top top top-0.35*pad], 'k-', 'LineWidth',0.8);
            text(b-w/2, top, s, 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
                'FontWeight','bold','FontSize',8);
        end
    end
    lab = arrayfun(@(b) sprintf('%s (%d)', Rb.names{b}, Rb.dims(b)), 1:nB, 'UniformOutput', false);
    set(gca,'XTick',1:nB,'XTickLabel',lab,'XTickLabelRotation',15,'TickLabelInterpreter','none');
    xlim([0.4 nB+0.6]); ylim([yl(1)-1.2*pad, yl(2)+3*pad]);
    ylabel({'pairwise decoding','above own floor'});
    title(ttl,'Interpreter','none');
    legend(h, {'full model','relief axis removed (null space)', ...
        randLab}, 'Location','northoutside', ...
        'Orientation','horizontal','Box','off','FontSize',7.5);
    box off; hold off;
end

function put_star(x, d, se, p, pad)
    s = pStars(p); if isempty(s), return; end
    se = nz(se);
    if d >= 0, text(x, d+se+0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','FontSize',8);
    else,      text(x, d-se-0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontWeight','bold','FontSize',8);
    end
end

function y = nz(x), y = x; y(isnan(y)) = 0; end

% One-tailed permutation p, same form as run_decode_pairwise.
function p = perm_p(nullDraws, obs)
    v = nullDraws(~isnan(nullDraws));
    p = (1 + sum(v >= obs)) / (numel(v) + 1);
end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
