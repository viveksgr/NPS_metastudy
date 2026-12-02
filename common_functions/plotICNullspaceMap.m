function plotICNullspaceMap(R, ttl, varargin)
% plotICNullspaceMap  One point per component: how strongly it loads on the
%                     relief axis, against how much intervention signal it
%                     still carries once that axis is gone.
%
% The compact version of plotICReadoutAxis -- the same two quantities, but as
% position in a plane instead of two panels of bars, so the 2x2 reads as
% regions rather than as a colour key. Same palette, shared via
% ic_nullspace_classes.
%
%   x   |within-study corr(component, relief)|  -- SIGN-INVARIANT: low = weak
%       coupling to relief, high = strong, whichever direction. The direction
%       is kept in the point's label as (+) / (-) ('ShowSign', default on):
%       (-) means the component goes DOWN as relief goes UP.
%   y   what the null-space DECODERS rely on, per component (R.statLabel): the
%       RMS over interventions of the pairwise-LDA activation pattern AFTER the
%       relief axis is removed (or RMS |d| if run_ic_nullspace was run with
%       'STAT','d')
%   colour       the 2x2 (see ic_nullspace_classes)
%   error bars   +-1 bootstrap SE on each axis (the SD of the within-arm subject
%                bootstrap distribution, i.e. the standard error of the
%                estimate). They describe spread and are not the test.
%
% |r| AND ITS ERROR BAR. The SE plotted on x is the bootstrap SE of the SIGNED
% correlation, which equals the SE of |r| whenever r is clearly away from zero
% (true for every component that loads significantly). For the two components
% near zero (superior parietal, visual) |r| is folded at 0 and the bar is only
% approximate -- they are also the two that do not load on the axis.
%
% THE SHADED BAND AND DASHED LINE ARE GUIDES, NOT THE TEST. Every component has
% its OWN null, so no single line is correct for all of them. Drawn are the
% MEDIAN across components of: the 95th percentile of |r| under the null (the
% height a two-tailed p<.05 has to clear) on x, and the 97.5th percentile of
% the null-space differentiation null on y. Significance is carried by the
% COLOUR, which uses each component's own test. Do not read a point's position
% against the guides as its result.
%
% All points are the same size. An earlier version sized them by ICC; dropped
% at the user's request -- reliability is in plotICReliability and in
% plotPerICMatrix's row labels.
%
%   plotICNullspaceMap(R, 'Relief axis vs null space')
%   plotICNullspaceMap(R, ttl, 'Drop', {'IC10'}, 'ShowSign', false)
%
% Options
%   'Drop'      cellstr of components to omit
%   'ShowSign'  true (default): append (+)/(-) to each label
%   'Alpha'     significance threshold for the 2x2 (default 0.05)
%
% See also RUN_IC_NULLSPACE, PLOTICREADOUTAXIS, IC_NULLSPACE_CLASSES.

p = inputParser;
addParameter(p,'Drop',{},@(x)iscellstr(x)||isstring(x)||ischar(x));
addParameter(p,'ShowSign',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Decode',[]); % run_ic_shapley result (y = phiNull) or run_ic_nullspace_loco (y = dropNull)
addParameter(p,'Loco',[]);   % older name for 'Decode'
% 'YRef' (d only): what is subtracted from each component's Diff_null.
%   'mean' (default)  its own permutation-null MEAN -> zero = chance, the same
%                     "excess over own floor" ruler as the decoding in 1.1
%   'p975'            its own null 97.5th percentile -> zero = the p<.05 line
%   'none'            raw Diff_null
addParameter(p,'YRef','mean',@(x)any(strcmpi(x,{'mean','p975','none'})));
parse(p,varargin{:});
drop = cellstr(p.Results.Drop);

keep = ~ismember(R.coords(:), drop);
idx  = find(keep);
nC   = numel(idx);

rSigned = R.ReadoutLoad(idx);
nm = cell(nC,1);
for q = 1:nC
    j = idx(q);
    if isempty(R.labels{j}), nm{q} = R.coords{j};
    else,                    nm{q} = sprintf('%s %s', R.coords{j}, R.labels{j});
    end
    if p.Results.ShowSign
        if rSigned(q) < 0, nm{q} = [nm{q} ' (' char(8722) ')'];
        else,              nm{q} = [nm{q} ' (+)'];
        end
    end
end

x  = abs(rSigned);         sx = R.sdReadoutLoad(idx);
Rl = p.Results.Decode; if isempty(Rl), Rl = p.Results.Loco; end
useLoco = ~isempty(Rl);
if useLoco
    % y = how much null-space decoding LOSES when the component is left out
    % (removed before the projection), matched BY NAME; tested against zero on
    % the shared permutations, so there is no per-component threshold to draw.
    % a Shapley result (phiNull) or a leave-one-out result (dropNull); both
    % are in units of above-floor pairwise accuracy and carry seNull / pNull
    if isfield(Rl,'phiNull'), vf = 'phiNull'; else, vf = 'dropNull'; end
    y = nan(nC,1); sy = nan(nC,1);
    for q = 1:nC
        j = find(strcmp(Rl.coords, R.coords{idx(q)}), 1);
        assert(~isempty(j), 'plotICNullspaceMap: %s missing from Loco.', R.coords{idx(q)});
        y(q) = Rl.(vf)(j); sy(q) = Rl.seNull(j);
    end
    isShap = strcmp(vf,'phiNull');
    [cls, COL, NAME] = ic_nullspace_classes(R, idx, p.Results.Alpha, Rl);
else
    y = R.DiffNull(idx); sy = R.sdNull(idx);
    % Each component has its OWN null (they differ with reliability), so a raw
    % value is not comparable across components. Subtract that component's
    % reference; the bootstrap SE is unchanged by subtracting a constant.
    switch lower(p.Results.YRef)
        case 'mean', yRef = mean(R.nullN(:,idx),1,'omitnan')';
        case 'p975', yRef = R.NullNull95(idx);
        otherwise,   yRef = zeros(nC,1);
    end
    y = y - yRef;
    [cls, COL, NAME] = ic_nullspace_classes(R, idx, p.Results.Alpha);
end

% typical thresholds -- guides only, see the header
if isfield(R,'nullLoad') && ~isempty(R.nullLoad)
    xTh = median(prctile(abs(R.nullLoad(:,idx)), 95, 1), 'omitnan');
else
    % older result structs without the raw null draws: the symmetric bound
    xTh = median(max(abs(R.ReadoutLoadNull025(idx)), abs(R.ReadoutLoadNull975(idx))), 'omitnan');
end
if useLoco || ~strcmpi(p.Results.YRef,'none'), yTh = 0;
else, yTh = median(R.NullNull95(idx),'omitnan'); end
yRefMode = lower(p.Results.YRef); if useLoco, yRefMode = 'loco'; end

sz = repmat(110, nC, 1);

FIGW = 700; FIGH = 500;
AXPOS = [0.135 0.145 0.825 0.665];   % explicit: the default left margin clips
                                     % the y label, which is long by necessity
figure('Position',[0.5 0.5 FIGW FIGH]);
axes('Position',AXPOS); hold on;

yl = [min([0; y-nz(sy)]) max([y+nz(sy); yTh])];
yl = yl + [-0.08 0.15]*diff(yl); if strcmp(yRefMode,'none'), yl(1) = 0; end
xl = [0 max([x+nz(sx); xTh])*1.18];

% guides first, so points sit on top
hB = fill([0 xTh xTh 0],[yl(1) yl(1) yl(2) yl(2)], [0.90 0.90 0.92], ...
    'EdgeColor','none');
if ~strcmp(yRefMode,'none')
    hY = plot(xl, [0 0], '-', 'Color',[0.35 0.35 0.35], 'LineWidth',0.9);
else
    hY = plot(xl, [yTh yTh], '--', 'Color',[0.45 0.45 0.45], 'LineWidth',1.0);
end

% bivariate error bars, +-1 bootstrap SE, under the points
cap = 0.012;   % cap half-length, as a fraction of the axis range
for i = 1:nC
    c = COL(cls(i),:);
    if ~isnan(sx(i))
        xa = max(0, x(i)-sx(i)); xb = x(i)+sx(i);
        plot([xa xb], [y(i) y(i)], '-', 'Color',c, 'LineWidth',1.1);
        plot([xa xa], y(i)+[-1 1]*cap*diff(yl), '-', 'Color',c, 'LineWidth',1.1);
        plot([xb xb], y(i)+[-1 1]*cap*diff(yl), '-', 'Color',c, 'LineWidth',1.1);
    end
    if ~isnan(sy(i))
        ya = max(yl(1), y(i)-sy(i)); yb = y(i)+sy(i);
        plot([x(i) x(i)], [ya yb], '-', 'Color',c, 'LineWidth',1.1);
        plot(x(i)+[-1 1]*cap*diff(xl), [ya ya], '-', 'Color',c, 'LineWidth',1.1);
        plot(x(i)+[-1 1]*cap*diff(xl), [yb yb], '-', 'Color',c, 'LineWidth',1.1);
    end
end

for i = 1:nC
    scatter(x(i), y(i), sz(i), COL(cls(i),:), 'filled', ...
        'MarkerFaceAlpha',0.90, 'MarkerEdgeColor','k', 'LineWidth',0.7);
end

% Labels are IDENTIFIERS, not values -- a scatter cannot be read without
% knowing which point is which. No numbers are printed in the axes area; those
% live in the CSV, per the project's plotting rule.
%
% PLACED BY COLLISION AVOIDANCE, not by a fixed offset: several components sit
% close together, and a fixed "label to the right" stacks them illegibly while
% the plot still "looks fine" at a glance.
place_labels(gca, x, y, sz, nm, xl, yl, AXPOS, FIGW, FIGH, nz(sx), nz(sy));

xlim(xl); ylim(yl);
xlabel('|within-study corr(component, relief)|');
if useLoco && isShap
    ylabel({'null space: Shapley value','(above-floor accuracy attributable)'});
elseif useLoco
    ylabel({'null space: drop in above-floor accuracy','when the component is left out'});
else
    if isfield(R,'statLabel'), yLab = R.statLabel; else, yLab = 'differentiation (RMS |d|)'; end
    switch yRefMode
        case 'mean', ylabel({['null space: ' yLab], 'minus its own null mean'});
        case 'p975', ylabel({['null space: ' yLab], 'minus its own null 97.5th pct'});
        otherwise,   ylabel({'null space', yLab});
    end
end
title(ttl,'Interpreter','none');

present = unique(cls(:))';
hL = gobjects(numel(present),1);
for q = 1:numel(present)
    hL(q) = scatter(NaN,NaN,110,COL(present(q),:),'filled','MarkerEdgeColor','k');
end
legend([hL(:)' hB hY], [NAME(present), ...
    {'typical relief threshold (guide)', yGuideName(useLoco, yRefMode)}], ...
    'Location','northoutside','Box','off','FontSize',7.5,'NumColumns',2);
box off; hold off;
end

% ==================== helpers ====================
function place_labels(ax, x, y, sz, nm, xl, yl, axPos, figW, figH, sx, sy) %#ok<INUSD>
% Greedy placement using each label's MEASURED extent. For every point, candidate
% slots are tried DIAGONALS FIRST (NE, NW, SE, SW), then N, S, E, W: the label
% is actually drawn there, its rendered Extent read back in data units, and it
% is kept only if it clears every point, every ERROR BAR and every label already
% placed. Measuring instead of estimating matters: an estimate of text width
% from character counts was wrong under batch rendering and let labels
% overlap. Diagonals come first because the error bars occupy exactly the E/W
% and N/S slots. Falls back to the NE slot if everything collides.
    fs = 8;
    xlim(ax, xl); ylim(ax, yl);                       % extents need final limits
    oldU = ax.Units; ax.Units = 'points'; ap = ax.Position; ax.Units = oldU;
    dxp = diff(xl)/ap(3); dyp = diff(yl)/ap(4);       % data units per point
    n = numel(nm);
    rx = sqrt(sz(:))/2*dxp; ry = sqrt(sz(:))/2*dyp;   % marker radius, data units
    padx = 2*dxp; pady = 2*dyp; thx = 1.5*dxp; thy = 1.5*dyp;

    obst = [x(:)-rx, y(:)-ry, 2*rx, 2*ry];            % points
    nPts = size(obst,1);
    for i = 1:n                                       % both arms of each error bar
        xa = max(xl(1), x(i)-sx(i)); xb = x(i)+sx(i);
        ya = max(yl(1), y(i)-sy(i)); yb = y(i)+sy(i);
        obst(end+1,:) = [xa, y(i)-thy, xb-xa, 2*thy]; %#ok<AGROW>
        obst(end+1,:) = [x(i)-thx, ya, 2*thx, yb-ya]; %#ok<AGROW>
    end
    placed = zeros(0,4);
    for i = 1:n
        ox = 0.75*rx(i)+padx; oy = 0.75*ry(i)+pady;
        % {x, y, HorizontalAlignment, VerticalAlignment}
        cand = { ...
            {x(i)+ox,         y(i)+oy,         'left',  'bottom'}, ...   % NE
            {x(i)-ox,         y(i)+oy,         'right', 'bottom'}, ...   % NW
            {x(i)+ox,         y(i)-oy,         'left',  'top'},    ...   % SE
            {x(i)-ox,         y(i)-oy,         'right', 'top'},    ...   % SW
            {x(i),            y(i)+ry(i)+pady, 'center','bottom'}, ...   % N
            {x(i),            y(i)-ry(i)-pady, 'center','top'},    ...   % S
            {x(i)+rx(i)+padx, y(i),            'left',  'middle'}, ...   % E
            {x(i)-rx(i)-padx, y(i),            'right', 'middle'}};      % W
        kept = false;
        % tier 1: clear of points, error bars and labels; tier 2 (where the
        % error bars criss-cross and nothing clears them): points and labels only
        for tier = 1:2
            if tier == 1, O = obst; else, O = obst(1:nPts,:); end
            for k = 1:numel(cand)
                c = cand{k};
                h = text(ax, c{1}, c{2}, nm{i}, 'FontSize',fs, ...
                    'HorizontalAlignment',c{3}, 'VerticalAlignment',c{4});
                e = h.Extent;                           % [x y w h], data units
                inside = e(1) >= xl(1) && e(1)+e(3) <= xl(2) && e(2) >= yl(1) && e(2)+e(4) <= yl(2);
                hitO = any(arrayfun(@(q) rects_hit(e, O(q,:)), 1:size(O,1)));
                hitP = ~isempty(placed) && any(arrayfun(@(q) rects_hit(e, placed(q,:)), 1:size(placed,1)));
                if inside && ~hitO && ~hitP
                    placed(end+1,:) = e; kept = true; break %#ok<AGROW>
                end
                delete(h);
            end
            if kept, break; end
        end
        if ~kept   % everything collides: NE, and say so in the command window
            h = text(ax, x(i)+ox, y(i)+oy, nm{i}, 'FontSize',fs, ...
                'HorizontalAlignment','left','VerticalAlignment','bottom');
            placed(end+1,:) = h.Extent; %#ok<AGROW>
            fprintf('plotICNullspaceMap: no collision-free slot for "%s"; placed NE.\n', nm{i});
        end
    end
end

function tf = rects_hit(a, b)
    tf = ~(a(1)+a(3) <= b(1) || b(1)+b(3) <= a(1) || ...
           a(2)+a(4) <= b(2) || b(2)+b(4) <= a(2));
end

function s = yGuideName(useLoco, yRefMode)
    if useLoco, s = 'zero'; else, s = 'typical null-space threshold (guide)'; end
    if ~useLoco && ~strcmp(yRefMode,'none'), s = 'own null reference (0)'; end
end

function y = nz(x), y = x; y(isnan(y)) = 0; end
