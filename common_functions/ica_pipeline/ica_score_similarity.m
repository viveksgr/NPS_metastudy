function res = ica_score_similarity(datamat_path, varargin)
% ICA_SCORE_SIMILARITY  Correlation matrix of the IC subject scores (loadings).
%
%   ica_score_similarity('data/datamat_ica/datamat.mat')
%   ica_score_similarity(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%   ica_score_similarity(ROI_MAT,'centered',false)      % raw, not study-centered
%
% WHY THIS IS THE ONLY SIMILARITY WORTH LOOKING AT. This is spatial ICA: the
% MAPS are the independent sources, so corr(ica_maps') is ~0 off-diagonal by
% construction and tells you nothing -- two components can never be "the same
% map" in that sense. The subject loadings are not constrained at all, so this
% matrix is where any redundancy between components would actually show up.
%
% READING IT. A pair around |r| ~ 0.3 is coupling, not duplication: it is the
% same quantity ica_coupling_graph draws as an edge, and 0.3 is 9% shared
% variance. A genuine split component -- one source the fit has divided in two
% because K is too high -- sits at |r| >= 0.6-0.7. So a matrix with a low
% ceiling is evidence that K is NOT over-factoring, and the entries in it are
% the coupling result rather than a problem to clean up.
%
% Components that LOOK alike in the montages need not appear here at all:
% thresholding at |z| > 2 and painting blobs makes two orthogonal maps in the
% same anatomical neighbourhood read as the same picture, and homotopic
% left/right pairs look near-identical while sharing no voxels.
%
% Loadings are study-centered by default, matching every other within-study
% analysis in this pipeline: without it the correlations partly reflect
% between-study offsets rather than how the components co-vary across subjects.
%
% SIGNIFICANCE IS TESTED OVER ARMS, NOT SUBJECTS, and pairs that fail are FADED
% rather than blanked (the r is still an estimate; it just is not distinguishable
% from zero). Correlating 1758 subjects makes the critical |r| 0.047, which
% passes 29 of these 36 pairs including one at r = -0.05 -- the same
% pseudo-replication that the arm-level rule elsewhere in this pipeline exists
% to avoid, since a class is a handful of acquisitions and subjects within an
% arm are not independent observations of a coupling. So the test is: correlate
% the loadings WITHIN each arm of at least 'minArmN' subjects, Fisher-z those,
% and ask whether the mean z differs from zero across the 34 arms (one-sample
% t, df = 33), BH-FDR across the 36 pairs. That gives 22 of 36 rather than 29,
% and it is the same arm-level Fisher-z quantity ica_edge_lmm models.
%
% WHAT IS DRAWN IS STILL THE POOLED WITHIN-STUDY r, because the two estimates
% agree to r = 0.989 with a maximum difference of 0.051, so the arm-averaged
% version would change no reading; both are written to the CSV. 'sigunit' can
% be set to 'subject' to reproduce the permissive version, which is only useful
% for showing how permissive it is.
%
% Name-value options:
%   'drop'      ICs to exclude, e.g. {'IC2','IC9'} or [2 9] (default none)
%   'names'     per-IC labels indexed by IC number (default: IC<k>)
%   'centered'  study-center the loadings before correlating (default true)
%   'order'     'contrast' (default) orders the ICs by rContrast, the
%               correlation of the IC map with the grand-mean contrast, so the
%               components whose regions go UP in the average low-minus-high-
%               pain contrast come first and a separator is drawn at the sign
%               change -- the SAME order and the same separator as
%               ica_class_profiles, so the two figures can be read together.
%               'ic' keeps IC order. Display only.
%   'signstrip' add a narrow strip down the left showing each IC's rContrast --
%               its map's correlation with the grand-mean contrast, the same
%               quantity that orders the rows (default true). Drawn in a
%               BLUE-YELLOW scale deliberately unlike the blue-white-red of the
%               matrix, because the two panels encode different things and must
%               not be read against one another: yellow = the IC's regions go
%               UP in the average low-minus-high-pain contrast, blue = DOWN.
%               The strip is continuous, not a binary +/- flag, so an IC that
%               is near-orthogonal to the contrast shows as near-neutral
%               instead of being assigned a side it does not have. Values go to
%               outputs/ica_score_similarity_rcontrast.csv.
%   'sigunit'   'arm' (default) tests each pair over arms (see above);
%               'subject' uses the pooled within-study correlation's own df,
%               which is the permissive version
%   'alpha'     significance level (default 0.05)
%   'correct'   BH-FDR across the pairs before deciding what fades (default
%               true)
%   'minArmN'   smallest arm that gets its own correlation (default 20),
%               matching ica_coupling_style / ica_edge_lmm
%   'fade'      opacity of non-significant cells (default 0.22; 1 = no fading)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'clim'      colour limit; default is the max |off-diagonal r|, so the scale
%               adapts to the matrix instead of wasting itself on the diagonal
%   'out'       figure stem (default outputs/fig_ica_score_similarity);
%               save_fig writes .png/.fig/.pdf, plus
%               outputs/ica_score_similarity.csv (one row per pair, centered
%               and raw r side by side)
%
% Returns res with .labels .ics .R (centered) .R_raw .R_arm .p .q .sig
% .rContrast and the ranked pair list.
%
% See also ICA_COUPLING_GRAPH, ICA_DROP_BELOW.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'centered',true,@islogical);
addParameter(p,'order','contrast',@(x)any(strcmpi(x,{'contrast','ic'})));
addParameter(p,'sigunit','arm',@(x)any(strcmpi(x,{'arm','subject'})));
addParameter(p,'signstrip',true,@islogical);
addParameter(p,'alpha',0.05);
addParameter(p,'correct',true,@islogical);
addParameter(p,'minArmN',20);
addParameter(p,'fade',0.22);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'clim',[]);
addParameter(p,'out',nps_path('outputs/fig_ica_score_similarity.png'));
parse(p,varargin{:}); cfg = p.Results;

D = load(datamat_path,'ica_A','tbl2','ic_align'); A = D.ica_A; T = D.tbl2;
K0 = size(A,2); sid = double(T.StudyID);
icAlign = nan(K0,1);
if isfield(D,'ic_align') && numel(D.ic_align)==K0, icAlign = D.ic_align(:); end

drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), dropn = drop(:)'; else, dropn = cellfun(@(s) sscanf(s,'IC%d'), drop); end
ics = setdiff(1:K0, dropn); K = numel(ics);
assert(K >= 2, 'ica_score_similarity: %d component(s) left after dropping', K);

lbl = cell(1,K);
for a = 1:K
    k = ics(a);
    if k <= numel(cfg.names) && ~isempty(cfg.names{k}), lbl{a} = cfg.names{k};
    else, lbl{a} = sprintf('IC%d',k); end
end

% ---- correlations -------------------------------------------------------
Az = zscore(A(:,ics));
Ac = Az;
for s = unique(sid)', m = sid==s; Ac(m,:) = Az(m,:) - mean(Az(m,:),1); end
R_raw = corr(Az);
R_c   = corr(Ac);
R = R_c; if ~cfg.centered, R = R_raw; end

offd = R - diag(diag(R));
mx = max(abs(offd(:)));
cl = cfg.clim; if isempty(cl), cl = max(mx, 0.05); end

iu = find(triu(true(K),1)); [ei,ej] = ind2sub([K K], iu);
nPair = numel(iu);

% ---- arm identity (not in tbl2; same reconstruction as ica_class_profiles) ----
rcache = cfg.roi_cells;
if isempty(rcache)
    rcache = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac);
end
SC = load(rcache,'contrastCells');
ni = cellfun(@(x) size(x,1), SC.contrastCells(:));
assert(sum(ni)==height(T), ...
    'ica_score_similarity: ROI cache has %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);

% ---- per-arm Fisher-z, then one-sample t over arms ----
% An arm is one acquisition regardless of how many subjects it scanned, so the
% arms are unweighted -- the conservative meta-analytic unit, and the same one
% ica_class_profiles and ica_edge_lmm use. A 9x9 correlation needs a sensible
% n, hence minArmN.
useArm = find(ni >= cfg.minArmN);
Zc = nan(K,K,numel(useArm));
for a = 1:numel(useArm)
    ra = corr(Az(arm==useArm(a),:));
    Zc(:,:,a) = atanh(min(max(ra,-0.999),0.999));
end
mz = mean(Zc,3,'omitnan');
sdz = std(Zc,0,3,'omitnan');
nOk = sum(~isnan(Zc),3);
R_arm = tanh(mz);
tstat = mz ./ (sdz ./ sqrt(nOk));
pArm = 2*tcdf(-abs(tstat), nOk-1);

% Subject-level comparison, always computed so the printout can show what the
% permissive version would have claimed. df accounts for the study-centering.
nEff = height(T) - numel(unique(sid));
tSub = R_c .* sqrt((nEff-2) ./ max(1-R_c.^2, eps));
pSub = 2*tcdf(-abs(tSub), nEff-2);

if strcmpi(cfg.sigunit,'arm'), pv = pArm; else, pv = pSub; end
% Init to 1, not NaN: the lower triangle and diagonal are never tested, and
% adding a NaN transpose to symmetrise would poison the tested half.
qv = ones(K,K); qv(iu) = bh_local(pv(iu)); qv = min(qv, qv');
sig = false(K,K);
if cfg.correct, sig(iu) = qv(iu) < cfg.alpha; else, sig(iu) = pv(iu) < cfg.alpha; end
sig = sig | sig';

lblS = string(lbl(:));
P = table(lblS(ei), lblS(ej), R_c(iu), R_raw(iu), R_arm(iu), ...
    pArm(iu), pSub(iu), qv(iu), sig(iu), nOk(iu), abs(R_c(iu)), ...
    'VariableNames',{'A','B','r_centered','r_raw','r_arm','p_arm','p_subject', ...
                     'q','significant','nArm','abs_r_centered'});
P = sortrows(P,'abs_r_centered','descend');

rcAl = icAlign(ics(:));
res = struct('labels',{lbl},'ics',ics,'R',R_c,'R_raw',R_raw,'R_arm',R_arm, ...
    'p',pv,'q',qv,'sig',sig,'rContrast',rcAl,'nArmUsed',numel(useArm), ...
    'sigunit',lower(cfg.sigunit),'corrected',cfg.correct, ...
    'centered',cfg.centered,'pairs',P,'maxAbsOffDiag',mx);

fprintf('\n== IC score similarity (%s loadings, %d components) ==\n', ...
    ternary(cfg.centered,'study-centered','raw'), K);
fprintf('max |r| off-diagonal = %.2f', mx);
if mx < 0.5
    fprintf('  -- no pair near the 0.6-0.7 a split component would show\n');
else
    fprintf('  -- at or above the range where a split component would sit; check K\n');
end
nshow = min(8, height(P));
for i = 1:nshow
    fprintf('   %-22s %+0.2f  %s\n', sprintf('%s-%s', P.A(i), P.B(i)), ...
        P.r_centered(i), ternary(P.significant(i), '', '(n.s., faded)'));
end
fprintf('\n   significance over %s', ternary(strcmpi(cfg.sigunit,'arm'), ...
    sprintf('%d ARMS (per-arm Fisher-z, one-sample t, df = %d)', ...
            numel(useArm), min(nOk(iu))-1), ...
    sprintf('%d subjects (within-study df = %d)', height(T), nEff-2)));
fprintf(', %s\n', ternary(cfg.correct, sprintf('BH q < %g', cfg.alpha), ...
                                       sprintf('uncorrected p < %g', cfg.alpha)));
fprintf('   pairs kept at full opacity: %d of %d\n', sum(P.significant), nPair);
fprintf('   for comparison, the subject-level test would keep %d of %d', ...
    sum(bh_local(pSub(iu)) < cfg.alpha), nPair);
fprintf('  (critical |r| = %.3f)\n', ...
    abs(tinv(cfg.alpha/2,nEff-2))/sqrt(nEff-2+tinv(cfg.alpha/2,nEff-2)^2));

% ---- display order ------------------------------------------------------
% Same rule and same separator as ica_class_profiles, so a row there and a row
% here are the same component in the same place.
if strcmpi(cfg.order,'contrast') && ~all(isnan(rcAl))
    [~, ord] = sort(rcAl, 'descend', 'MissingPlacement','last');
else
    ord = (1:K)';
end
ord = ord(:)';
nPosContrast = sum(rcAl > 0);
res.order = ord(:);

% ---- figure -------------------------------------------------------------
% Diagonal blanked: it is 1 by definition and would otherwise set the scale.
Rp = R(ord,ord); Rp(1:K+1:end) = NaN;
sigP = sig(ord,ord);
% Fade rather than blank: a non-significant r is still an estimate, it just is
% not distinguishable from zero, and blanking would assert it is zero.
alphaD = ones(K); alphaD(~sigP) = cfg.fade; alphaD(1:K+1:end) = 0;

showStrip = cfg.signstrip && ~all(isnan(rcAl));
% Explicit positions rather than 'axis square': the strip has to line up row for
% row with the matrix, and an inscribed square box would silently break that.
FW = max(820, 52*K+420); FH = max(620, 52*K+230);   % +80px of title room
figure('Position',[60 60 FW FH],'Color','w');
mh = 0.64; y0 = 0.22;
mw = mh*FH/FW;                       % square cells: equal pixels per row/col
if showStrip
    sw = 0.032; xS = 0.22; x0 = xS + sw + 0.015;
else
    xS = NaN; sw = 0; x0 = 0.22;
end
ax = axes('Position',[x0 y0 mw mh]);
him = imagesc(ax, Rp, [-cl cl]);
set(him, 'AlphaData', alphaD);   % imagesc will not take AlphaData inline
set(ax,'Color',[0.94 0.94 0.94]);          % diagonal / faded cells sit on grey
colormap(ax, bwr(129));
cb = colorbar(ax); cb.Position = [x0+mw+0.035 y0 0.024 mh];
set(ax,'Position',[x0 y0 mw mh]);          % colorbar shrinks the parent; undo
cb.Label.String = sprintf('r between IC scores (%s)', ...
    ternary(cfg.centered,'within-study','raw'));
set(ax,'XTick',1:K,'XTickLabel',lbl(ord), ...
    'YTick',1:K,'YTickLabel',ternary(showStrip,{},lbl(ord)), ...
    'XTickLabelRotation',45,'TickLabelInterpreter','none','FontSize',9);
hold(ax,'on');
for g = 0.5:1:(K+0.5)
    plot(ax,[g g],[0.5 K+0.5],'-','Color',[1 1 1],'LineWidth',0.5);
    plot(ax,[0.5 K+0.5],[g g],'-','Color',[1 1 1],'LineWidth',0.5);
end
% The contrast-sign separator, on both axes. A line, not a label.
if strcmpi(cfg.order,'contrast') && nPosContrast > 0 && nPosContrast < K
    b = nPosContrast + 0.5;
    plot(ax,[0.5 K+0.5],[b b],'-','Color',[0.15 0.15 0.15],'LineWidth',1.8);
    plot(ax,[b b],[0.5 K+0.5],'-','Color',[0.15 0.15 0.15],'LineWidth',1.8);
end

% ---- the rContrast strip -----------------------------------------------
% Same row order and the same separator as the matrix, so a row here and a row
% there are the same component. Continuous, not thresholded: the two ICs that
% are near-orthogonal to the contrast must read as neutral rather than be
% painted into a camp.
if showStrip
    axS = axes('Position',[xS y0 sw mh]);
    scl = max(abs(rcAl(~isnan(rcAl)))); if isempty(scl)||scl<=0, scl = 1; end
    imagesc(axS, rcAl(ord), [-scl scl]);
    colormap(axS, byw(129));
    set(axS,'XTick',[],'YTick',1:K,'YTickLabel',lbl(ord), ...
        'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0]);
    hold(axS,'on');
    for j = 0.5:1:(K+0.5)
        plot(axS,[0.5 1.5],[j j],'-','Color',[1 1 1],'LineWidth',0.5);
    end
    if strcmpi(cfg.order,'contrast') && nPosContrast > 0 && nPosContrast < K
        plot(axS,[0.5 1.5],(nPosContrast+0.5)*[1 1],'-', ...
            'Color',[0.15 0.15 0.15],'LineWidth',1.8);
    end
    % Its own colourbar, parked clear of the matrix tick labels. Small, but the
    % strip is meaningless without knowing which end is which.
    cbS = colorbar(axS,'Location','southoutside');
    set(axS,'Position',[xS y0 sw mh]);
    cbS.Position = [0.070 0.090 0.110 0.016];
    cbS.Ticks = [-scl 0 scl];
    cbS.TickLabels = compose('%+.2f',[-scl 0 scl]);
    cbS.Label.String = 'rContrast';
    cbS.Label.FontSize = 8;
    cbS.FontSize = 7;
    try, axS.Toolbar.Visible='off'; catch, end
end
% if K <= 20                                  % beyond that the cells are unreadable
%     for a = 1:K, for b = 1:K
%         if a==b, continue; end
%         v = R(a,b);
%         col = [0 0 0]; if abs(v) > 0.6*cl, col = [1 1 1]; end
%         text(ax, b, a, sprintf('%.2f', v), 'HorizontalAlignment','center', ...
%             'FontSize',7.5,'Color',col);
%     end, end
% end
ttl = {sprintf('IC score similarity  (max |r| off-diagonal = %.2f)', mx), ...
    sprintf('full opacity = %s over %s; faded = n.s.', ...
        ternary(cfg.correct, sprintf('BH q < %g', cfg.alpha), ...
                             sprintf('p < %g', cfg.alpha)), ...
        ternary(strcmpi(cfg.sigunit,'arm'), sprintf('%d arms', numel(useArm)), ...
                                            'subjects'))};
if showStrip, ttl{end+1} = 'left strip: rContrast -- yellow = up in contrast, blue = down'; end
title(ax, ttl, 'FontSize',11,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end

save_fig(cfg.out);
save_stats(P(:,{'A','B','r_centered','r_raw','r_arm','p_arm','p_subject', ...
    'q','significant','nArm'}), 'outputs/ica_score_similarity.csv');
% The strip draws one number per IC, so it gets its own (per-IC) file rather
% than being repeated down the pair table. Nothing is written on the pixels.
rowOf = nan(K,1); rowOf(ord) = (1:K)';
save_stats(table(ics(:), string(lbl(:)), rowOf, rcAl, ...
    'VariableNames',{'IC','Label','displayRow','rContrast'}), ...
    'outputs/ica_score_similarity_rcontrast.csv');
end

% -------------------------------------------------------------------------
function q = bh_local(p)
% Benjamini-Hochberg, local so this function has no dependency on bh_fdr.
p = p(:); m = numel(p); [ps,ix] = sort(p);
qs = ps.*m./(1:m)';
for i = m-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
q = nan(m,1); q(ix) = min(qs,1);
end

% -------------------------------------------------------------------------
function m = byw(n)
% blue -> near-white -> yellow, symmetric about zero. Deliberately NOT the bwr
% below: the strip and the matrix encode different quantities, and giving them
% visibly different palettes is what stops them being read on one scale.
if mod(n,2)==0, n = n+1; end
h = (n-1)/2; t = linspace(0,1,h+1)';
lo = [0.10+0.86*t, 0.25+0.71*t, 0.70+0.26*t];      % blue   -> near-white
hi = [0.96+0.02*t, 0.96-0.13*t, 0.96-0.85*t];      % near-white -> gold
m = [lo; hi(2:end,:)];
end

function m = bwr(n)
% blue-white-red, symmetric about zero
if mod(n,2)==0, n = n+1; end
h = (n-1)/2; t = linspace(0,1,h+1)';
lo = [0.19+0.81*t, 0.31+0.69*t, 0.58+0.42*t];      % blue  -> white
hi = [ones(h+1,1), 1-0.69*t, 1-0.75*t];            % white -> red
m = [lo; hi(2:end,:)];
end

function v = ternary(c,a,b)
if c, v = a; else, v = b; end
end
