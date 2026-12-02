function plotICReadoutAxis(R, ttl, varargin)
% plotICReadoutAxis  What the relief axis is made of, and what is left once it
%                    is gone -- i.e. what the null space actually is, in ICs.
%
% PANEL A -- the relief axis as a pattern over components: the structure
% coefficient corr(IC_j, readout score), signed, sorted by magnitude. THIS IS
% THE DEFINITION OF THE NULL SPACE, by complement: the null space is the
% (k-1)-dimensional subspace orthogonal to this vector.
%
%   Why by complement, and not a list of "null-space components". The null
%   space is 8-dimensional and its basis vectors are an arbitrary rotation --
%   any orthonormal basis of it is as good as any other -- so there is no
%   well-posed "IC j is in the null space". What IS well posed is which
%   components the removed axis was built from (panel A) and which components
%   still separate interventions after it is gone (panel B).
%
%   Pattern, not filter. corr(IC, score) is the classical structure
%   coefficient and equals the Haufe pattern Sigma_x*w up to a per-axis
%   constant (r = 0.999 here, asserted in run_ic_nullspace). The raw whitened
%   weight vector is a FILTER and is not interpretable component by component.
%
% PANEL B -- intervention differentiation per component AFTER the axis is
% removed, in the SAME component order, so each component's two bars sit in the
% same column and can be read against each other.
%
% THE TWO PANELS MEASURE DIFFERENT THINGS AND SHARE NO SCALE. Panel A is a
% correlation with relief; panel B is an RMS effect size across classes. A tall
% bar in A and a tall bar in B is the interesting case -- a component that is
% part of the relief axis AND still separates interventions once it is gone --
% not a contradiction.
%
% Floors: panel A's dashed lines are the two-tailed 2.5/97.5 percentiles of
% relief shuffled within arm; panel B's is each component's own arm-level
% class-shuffle 97.5th percentile. Error bars are bootstraps (panel A refits
% the axis, panel B holds it fixed). Stars are permutation p, never the bars.
%
%   plotICReadoutAxis(R, 'What the relief axis is made of')
%   plotICReadoutAxis(R, ttl, 'Drop', {'IC10'})
%
% Options
%   'Drop'  cellstr of components to omit (e.g. {'IC10'} for the noise one)
%
% See also RUN_IC_NULLSPACE, PLOTICNULLSPACE.

p = inputParser;
addParameter(p,'Drop',{},@(x)iscellstr(x)||isstring(x)||ischar(x));
addParameter(p,'SortB','null',@(x)any(strcmpi(x,{'null','match'})));
addParameter(p,'Loco',[]);   % run_ic_nullspace_loco result -> panel B = its drops
parse(p,varargin{:});
drop = cellstr(p.Results.Drop);

keep = ~ismember(R.coords(:), drop);
idx  = find(keep);
nC   = numel(idx);

nm = cell(nC,1);
for q = 1:nC
    j = idx(q);
    if isempty(R.labels{j}), nm{q} = R.coords{j};
    else,                    nm{q} = sprintf('%s %s', R.coords{j}, R.labels{j});
    end
end

L   = R.ReadoutLoad(idx);
sdL = R.sdReadoutLoad(idx);
loL = R.ReadoutLoadNull025(idx); hiL = R.ReadoutLoadNull975(idx);
pL  = R.pReadoutLoad(idx);

Rl = p.Results.Loco; useLoco = ~isempty(Rl);
if useLoco
    % PANEL B = WHAT DECODING NEEDS: drop in above-floor pairwise accuracy when
    % the component is left out (before the projection), full space (dark) and
    % null space (light). Each drop is tested PAIRED against zero, so there is
    % no per-bar floor; error bars are +-1 paired bootstrap SE. Matched by name.
    g = @(f) arrayfun(@(q) Rl.(f)(strcmp(Rl.coords, R.coords{idx(q)})), (1:nC)');
    DFb = g('dropFull'); sdFb = g('seFull'); pFb = g('pFull');
    DNb = g('dropNull'); sdNb = g('seNull'); pNb = g('pNull');
    fFb = nan(nC,1); fNb = nan(nC,1); errMult = 1;
else
    DFb  = R.DiffFull(idx);  fFb = R.NullFull95(idx);
    sdFb = R.sdFull(idx);    pFb = R.pFull(idx);
    DNb  = R.DiffNull(idx);  fNb = R.NullNull95(idx);
    sdNb = R.sdNull(idx);    pNb = R.pNull(idx);
    errMult = 1.96;
end
nmB  = nm;

% ---- the 2x2 that the bar colour encodes --------------------------------
% Shared with plotICNullspaceMap via ic_nullspace_classes so the two figures
% cannot drift apart; see that function for the two tests and for why
% "classifies on the readout axis" is not one of them.
[cls, CLS_COL, CLS_NAME] = ic_nullspace_classes(R, idx, 0.05, Rl);

% Panel A by its own statistic, panel B by its own (below). They used to share
% one order; the bar COLOUR in panel B now carries panel A's verdict, so each
% panel can be sorted by the quantity it is about without the reader losing the
% link. 'SortB','match' restores the shared order.
[~,o] = sort(abs(L),'descend');
L=L(o); sdL=sdL(o); loL=loL(o); hiL=hiL(o); pL=pL(o); nm=nm(o);

figure('Position',[0.5 0.5 1040 400]);

% ---------------- panel A: the relief axis ----------------
ax1 = axes('Position',[0.075 0.30 0.375 0.52]); hold(ax1,'on');
% ONE neutral colour. The sign is already the direction of the bar, so
% colouring by sign is redundant -- and the old red/blue was close enough to
% panel B's category colours to invite reading a link that does not exist.
% Colour means CATEGORY in this figure, and only in panel B -- so panel A is
% kept markedly DARKER than panel B's light-grey 'neither', or a reader scans
% panel A and sees nine bars in the 'neither' colour.
for i = 1:nC
    bar(ax1, i, L(i), 0.68, 'FaceColor', [0.36 0.39 0.46], 'EdgeColor','k');
end
for i = 1:nC
    if ~isnan(sdL(i))
        errorbar(ax1, i, L(i), 1.96*sdL(i), 'k', 'LineStyle','none', ...
            'LineWidth',1.1,'CapSize',4);
    end
end
hN = gobjects(1);
for i = 1:nC
    plot(ax1, i+[-0.38 0.38], [hiL(i) hiL(i)], 'k--', 'LineWidth',1.0);
    hN = plot(ax1, i+[-0.38 0.38], [loL(i) loL(i)], 'k--', 'LineWidth',1.0);
end
plot(ax1, [0.4 nC+0.6], [0 0], 'k-', 'LineWidth',0.8);
yA = [min([L-1.96*nz(sdL); loL]) max([L+1.96*nz(sdL); hiL])];
padA = 0.14*diff(yA);
for i = 1:nC
    s = pStars(pL(i)); if isempty(s), continue; end
    if L(i) >= 0, yt = L(i)+1.96*nz(sdL(i))+0.18*padA; va = 'bottom';
    else,         yt = L(i)-1.96*nz(sdL(i))-0.18*padA; va = 'top'; end
    text(ax1, i, yt, s, 'HorizontalAlignment','center', ...
        'VerticalAlignment',va, 'FontWeight','bold');
end
set(ax1,'XTick',1:nC,'XTickLabel',nm,'XTickLabelRotation',45, ...
    'TickLabelInterpreter','none');
xlim(ax1,[0.4 nC+0.6]); ylim(ax1,[yA(1)-padA, yA(2)+padA]);
ylabel(ax1,'within-study corr(component, relief)');
title(ax1,'The relief axis (removed)','Interpreter','none');
legend(ax1, hN, 'null 2.5 / 97.5 (relief shuffled within arm)', ...
    'Location','northoutside','Box','off','FontSize',7.5);
box(ax1,'off'); hold(ax1,'off');

% ---------------- panel B: full vs null-space differentiation ----------------
% Sorted by DECREASING null-space differentiation, i.e. panel B uses its own
% statistic rather than inheriting panel A's order. That is affordable here
% only because the BAR COLOUR carries panel A's verdict: a reader can still see
% each component's relief-axis status without looking across. Pass
% 'SortB','match' to go back to a shared order.
[~,ob] = sort(DNb,'descend');
if strcmpi(p.Results.SortB,'match'), ob = (1:nC)'; end
DFb=DFb(ob); DNb=DNb(ob); fFb=fFb(ob); fNb=fNb(ob);
sdFb=sdFb(ob); sdNb=sdNb(ob); pFb=pFb(ob); pNb=pNb(ob);
cls=cls(ob); nmB=nmB(ob);

ax2 = axes('Position',[0.585 0.30 0.375 0.52]); hold(ax2,'on');
wB = 0.19;
for i = 1:nC
    c = CLS_COL(cls(i),:);
    bar(ax2, i-wB, DFb(i), wB*1.75, 'FaceColor', c,            'EdgeColor','k');
    bar(ax2, i+wB, DNb(i), wB*1.75, 'FaceColor', lighten(c,0.55), 'EdgeColor','k');
end
for i = 1:nC
    if ~isnan(sdFb(i))
        errorbar(ax2, i-wB, DFb(i), errMult*sdFb(i), 'k','LineStyle','none', ...
            'LineWidth',1.0,'CapSize',3);
    end
    if ~isnan(sdNb(i))
        errorbar(ax2, i+wB, DNb(i), errMult*sdNb(i), 'k','LineStyle','none', ...
            'LineWidth',1.0,'CapSize',3);
    end
end
% EACH BAR GETS ITS OWN FLOOR. The full and projected versions have different
% arm-shuffle nulls (removing a dimension lowers the null too), so one shared
% line across the pair would be wrong for at least one of them.
hF = gobjects(0);
if useLoco
    plot(ax2, [0.4 nC+0.6], [0 0], 'k-', 'LineWidth',0.8);
else
    for i = 1:nC
        plot(ax2, i-wB+[-0.16 0.16], [fFb(i) fFb(i)], 'k--', 'LineWidth',1.0);
        hF = plot(ax2, i+wB+[-0.16 0.16], [fNb(i) fNb(i)], 'k--', 'LineWidth',1.0);
    end
end
yAll = [DFb+errMult*nz(sdFb); DNb+errMult*nz(sdNb); DFb-errMult*nz(sdFb); ...
        DNb-errMult*nz(sdNb); fFb; fNb];
yB = [min([0; yAll]) max(yAll)];
padB = 0.14*diff(yB);
for i = 1:nC
    star_at(ax2, i-wB, DFb(i), errMult*nz(sdFb(i)), pStars(pFb(i)), padB);
    star_at(ax2, i+wB, DNb(i), errMult*nz(sdNb(i)), pStars(pNb(i)), padB);
end
set(ax2,'XTick',1:nC,'XTickLabel',nmB,'XTickLabelRotation',45, ...
    'TickLabelInterpreter','none');
xlim(ax2,[0.4 nC+0.6]); ylim(ax2,[yB(1)-(yB(1)<0)*padB, yB(2)+padB]);
if useLoco
    ylabel(ax2,{'drop in above-floor accuracy','when left out'});
    title(ax2,'What decoding needs: full (dark) vs null space (light)','Interpreter','none');
else
    if isfield(R,'statLabel'), yLab = R.statLabel; else, yLab = 'differentiation (RMS |d|)'; end
    ylabel(ax2,yLab);
    title(ax2,'Full (dark) vs null space (light)','Interpreter','none');
end

% Only the classes that actually occur get a legend entry -- a key listing an
% empty cell invites the reader to hunt for a bar that is not there. Which
% cells are empty is itself a result (here: nothing differentiates in the null
% space without also loading on the relief axis).
present = unique(cls(:))';
hL = gobjects(numel(present),1);
for q = 1:numel(present)
    hL(q) = bar(ax2, NaN, NaN, 'FaceColor', CLS_COL(present(q),:), 'EdgeColor','k');
end
if useLoco, legExtra = {}; else, legExtra = {'null 97.5 (own shuffle)'}; end
legend(ax2, [hL; hF(:)], [CLS_NAME(present), legExtra], ...
    'Location','northoutside','Box','off','FontSize',7,'NumColumns',2);
box(ax2,'off'); hold(ax2,'off');

if ~isempty(ttl)
    try, sgtitle(ttl,'FontWeight','bold','Interpreter','none'); catch, end
end
end

function star_at(ax, x, d, e, s, pad)
% Star beyond the end of the error bar, on whichever side the bar points.
    if isempty(s), return; end
    if d >= 0, text(ax, x, d+e+0.12*pad, s, 'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','FontSize',8);
    else,      text(ax, x, d-e-0.12*pad, s, 'HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontWeight','bold','FontSize',8);
    end
end

function c = lighten(c, f)
% Blend toward white. The light bar is the SAME category colour, so the pair
% reads as one component in two states rather than two unrelated series.
    c = c + (1-c)*f;
end

function y = nz(x), y = x; y(isnan(y)) = 0; end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
