function res = ica_biplot_mds(datamat_path, varargin)
% ICA_BIPLOT_MDS  The biplot figure with principled geometry: classical MDS for
% the IC coupling, and an SVD biplot for the intervention profiles.
%
%   ica_biplot_mds('data/datamat_ica/datamat.mat','drop',{'IC10'})
%   ica_biplot_mds(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%
% WHY THIS IS TWO PANELS AND NOT ONE. ica_biplot_graph put ICs and intervention
% means in a single force layout, which requires the IC-IC weights and the
% IC-intervention weights to be the same kind of number. They are not: one is a
% correlation between subject loadings, the other is a difference between class
% means in SD units, made "corr-like" by multiplying by an arbitrary constant
% (0.6/max). The force layout then mixes them, and three further things go
% wrong: it takes abs(), so a strongly ANTICORRELATED pair is drawn adjacent; it
% zeroes every weight below a threshold, so those pairs exert no force at all;
% and it descends to a seed-dependent local minimum with no goodness-of-fit.
% There is no honest single distance here, so this function does not invent one.
%
% PANEL A -- IC COUPLING, CLASSICAL MDS ON A TRUE METRIC.
%   d(j,k) = sqrt(2*(1 - r(j,k)))
% For unit-norm centered vectors this IS the Euclidean distance between them:
% ||x_j - x_k||^2 = 2 - 2r. So the 9x9 distance matrix is exactly Euclidean,
% cmdscale reproduces it with non-negative eigenvalues, and the fraction of
% squared distance captured in 2-D is an exact, reportable number rather than a
% hope. Two consequences worth the switch on their own:
%   - r = -1 is now the FARTHEST two components can be, not the closest. The
%     force layout's abs() had anticorrelated components sitting on top of each
%     other, which is the opposite of what the picture should say.
%   - every pair contributes, including weak ones. No threshold enters the
%     geometry, so nothing is silently excluded from the layout.
% Edge length and edge weight finally agree, so the drawn edges and the
% positions are telling the same story.
%
% PANEL B -- INTERVENTIONS x ICs, SVD BIPLOT.
% The natural joint display for a rows-by-columns table, and what "biplot"
% actually means. Pdev (ICs x classes) is factored as U*S*V' and both node sets
% are placed with a symmetric sqrt(S) scaling, so the INNER PRODUCT of an IC
% arrow and an intervention point approximates that cell of Pdev. Read it by
% projecting an intervention onto an IC's direction -- NOT by distance to the
% arrowhead. Distances among interventions, and among ICs, are ordinary
% distances between profiles and can be read as such. Variance explained by the
% two dimensions is exact and printed.
%
% PDEV IS BUILT FROM ARM MEANS HERE, unlike ica_biplot_graph. Each arm's mean
% loading is computed first, then a class is the unweighted mean of its arms.
% That matters: pooling subjects makes the Placebo column 69% one n=461
% acquisition. The permutation null shuffles ARM labels between classes,
% preserving arms per class, rather than shuffling subject labels across studies
% -- the subject-label null ignores the study/intervention confound and is
% anti-conservative (see the decode-permutation-floor rule).
%
% Name-value options:
%   'drop'      ICs to exclude (default {'IC10'})
%   'names'     per-IC labels indexed by IC number
%   'sigunit'   IC-IC edge test: 'arm' (default) is the per-arm Fisher-z
%               one-sample t used by ica_score_similarity; 'subject' is the
%               within-study permutation used by ica_coupling_graph, kept for
%               comparison and more permissive
%   'nperm'     permutations (default 5000) for the arm-label presence null and
%               for 'sigunit','subject'
%   'fdr'       alpha (default 0.05)
%   'correct'   BH-FDR before calling an edge significant (default true)
%   'minArmN'   smallest arm that gets its own correlation (default 20)
%   'edgethr'   |r| below which an edge is not DRAWN in panel A (default 0.10).
%               Display only -- it cannot move a node, because every pair is
%               already in the distance matrix.
%   'arrowscale' multiplier on the panel-B IC arrows for legibility (default
%               'auto'). Applies to arrows only, so it changes no direction and
%               no arrow-to-arrow comparison; it does rescale the projection,
%               which is why the factor is printed and saved.
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'out'       figure stem (default outputs/fig_ica_biplot_mds); save_fig
%               writes .png/.fig/.pdf, plus outputs/ica_biplot_mds_coupling.csv
%               and outputs/ica_biplot_mds_presence.csv
%
% Returns res with .XY_mds .eig .varexp2 .distfit .IC_xy .CLS_xy .Pdev .p_pres
%
% See also ICA_BIPLOT_GRAPH, ICA_SCORE_SIMILARITY, ICA_COUPLING_GRAPH.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{});
addParameter(p,'sigunit','arm',@(x)any(strcmpi(x,{'arm','subject'})));
addParameter(p,'nperm',5000);
addParameter(p,'fdr',0.05);
addParameter(p,'correct',true,@islogical);
addParameter(p,'minArmN',20);
addParameter(p,'edgethr',0.10);
addParameter(p,'arrowscale','auto');
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_biplot_mds.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- data, components, labels -----------------------------------------
D = load(datamat_path,'ica_A','tbl2'); T = D.tbl2;
allv = T.Properties.VariableNames; ish = startsWith(allv,'IC');
nums = cellfun(@(v) sscanf(v,'IC%d'), allv(ish)); [~,o] = sort(nums);
icv = allv(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv = icv(keep); nums = nums(keep); K = numel(icv);
assert(K>=3, 'ica_biplot_mds: need at least 3 components, have %d', K);
lbl = cell(1,K);
for a = 1:K
    k = nums(a);
    if k <= numel(cfg.names) && ~isempty(cfg.names{k}), lbl{a} = cfg.names{k};
    else, lbl{a} = sprintf('IC%d',k); end
end
IC = T{:,icv}; sid = double(T.StudyID);
[~,gi] = max(T{:,GRP},[],2);

% ---- arm identity (not in tbl2) ---------------------------------------
rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
SC = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), SC.contrastCells(:));
assert(sum(ni)==height(T), 'ica_biplot_mds: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni); nArm = numel(ni);
armClass = strrep(SC.Group_labels(:),'+','_');
[tf, armGi] = ismember(armClass, GRP);
assert(all(tf), 'ica_biplot_mds: unknown class label(s): %s', strjoin(armClass(~tf),', '));
assert(isequal(armGi(arm), gi), ...
    'ica_biplot_mds: %d rows disagree between the ROI cache arms and tbl2 classes', ...
    sum(armGi(arm)~=gi));

% ---- loadings: study-centered for coupling, z-scored for expression ----
Fz = zscore(IC);
Fc = Fz; for s = unique(sid)', m = sid==s; Fc(m,:) = Fz(m,:) - mean(Fz(m,:),1); end

% =======================================================================
% PANEL A: coupling -> true distance -> classical MDS
% =======================================================================
Cf = corr(Fc);
Cf = (Cf + Cf')/2; Cf(1:K+1:end) = 1;          % enforce exact symmetry for cmdscale
Dm = sqrt(max(2*(1 - Cf), 0)); Dm(1:K+1:end) = 0;

[Y, eg] = cmdscale(Dm);
nd = min(2, size(Y,2)); XYc = zeros(K,2); XYc(:,1:nd) = Y(:,1:nd);
pos = eg(eg > 0);
varexp2 = sum(eg(1:nd)) / sum(pos);
d2 = squareform(pdist(XYc));                    % distances actually realised in 2-D
iu = find(triu(true(K),1)); [ei,ej] = ind2sub([K K], iu);
distfit = corr(Dm(iu), d2(iu));

% ---- IC-IC edge significance ------------------------------------------
switch lower(cfg.sigunit)
    case 'arm'
        useArm = find(ni >= cfg.minArmN);
        Zc = nan(K,K,numel(useArm));
        for a = 1:numel(useArm)
            Zc(:,:,a) = atanh(min(max(corr(Fz(arm==useArm(a),:)),-0.999),0.999));
        end
        mz = mean(Zc,3,'omitnan'); sdz = std(Zc,0,3,'omitnan');
        nOk = sum(~isnan(Zc),3);
        pC = 2*tcdf(-abs(mz./(sdz./sqrt(nOk))), nOk-1);
        sigNote = sprintf('%d arms, Fisher-z t', numel(useArm));
    case 'subject'
        obs = abs(Cf); cnt = zeros(K);
        idx = arrayfun(@(s) find(sid==s), unique(sid), 'UniformOutput',false);
        for pp = 1:cfg.nperm
            Xp = Fc;
            for a = 1:numel(idx)
                rr = idx{a};
                for k = 1:K, Xp(rr,k) = Fc(rr(randperm(numel(rr))),k); end
            end
            cnt = cnt + (abs(corr(Xp)) >= obs);
        end
        pC = (1+cnt)/(cfg.nperm+1);
        sigNote = sprintf('%d subjects, within-study perm', height(T));
end
qC = ones(K); qC(iu) = bh_local(pC(iu)); qC = min(qC,qC');
if cfg.correct, sigC = qC < cfg.fdr; else, sigC = pC < cfg.fdr; end
sigC(1:K+1:end) = false;

% =======================================================================
% PANEL B: arm-mean class profiles -> SVD biplot
% =======================================================================
Am = zeros(nArm, K);
for a = 1:nArm, Am(a,:) = mean(Fz(arm==a,:),1); end
Pres = zeros(K,nG);
for g = 1:nG, Pres(:,g) = mean(Am(armGi==g,:),1)'; end   % unweighted over that class's arms
Pdev = Pres - mean(Pres,2);

[U,S,V] = svd(Pdev,'econ'); sv = diag(S);
nb = min(2, numel(sv));
ICxy  = U(:,1:nb) * sqrt(S(1:nb,1:nb));
CLSxy = V(:,1:nb) * sqrt(S(1:nb,1:nb));
if size(ICxy,2) < 2,  ICxy(:,2)  = 0; end
if size(CLSxy,2) < 2, CLSxy(:,2) = 0; end
varexpB = sum(sv(1:nb).^2) / sum(sv.^2);

% ---- presence null: shuffle ARM labels, preserving arms per class ------
cntP = zeros(K,nG);
for pp = 1:cfg.nperm
    ap = armGi(randperm(nArm));
    Pp = zeros(K,nG);
    for g = 1:nG, Pp(:,g) = mean(Am(ap==g,:),1)'; end
    Pdp = Pp - mean(Pp,2);
    cntP = cntP + (abs(Pdp) >= abs(Pdev));
end
pP = (1+cntP)/(cfg.nperm+1);
qP = reshape(bh_local(pP(:)), K, nG);
if cfg.correct, sigP = qP < cfg.fdr; else, sigP = pP < cfg.fdr; end

% ---- arrow scaling (legibility only) -----------------------------------
if ischar(cfg.arrowscale) || isstring(cfg.arrowscale)
    rIC = sqrt(mean(sum(ICxy.^2,2))); rCL = sqrt(mean(sum(CLSxy.^2,2)));
    ascl = 0.9 * rCL / max(rIC, eps);
else
    ascl = cfg.arrowscale;
end

% ---- report ------------------------------------------------------------
fprintf('\n== IC biplot, MDS geometry (%d components) ==\n', K);
fprintf(' PANEL A  classical MDS on d = sqrt(2(1-r)), a true Euclidean metric\n');
fprintf('   eigenvalues: %s\n', strjoin(compose('%.2f', eg(1:min(5,numel(eg)))')', ' '));
fprintf('   negative eigenvalues: %d (0 expected -- the metric is exactly Euclidean)\n', sum(eg < -1e-10));
fprintf('   squared distance captured in 2-D: %.1f%%\n', 100*varexp2);
fprintf('   corr(true distance, 2-D distance) = %.3f\n', distfit);
fprintf('   significant edges (%s, %s): %d of %d\n', sigNote, ...
    ternary(cfg.correct, sprintf('BH q<%g',cfg.fdr), sprintf('p<%g',cfg.fdr)), ...
    sum(sigC(iu)), numel(iu));
fprintf(' PANEL B  SVD biplot of arm-mean class deviations\n');
fprintf('   singular values: %s\n', strjoin(compose('%.3f', sv')', ' '));
fprintf('   variance of Pdev captured in 2-D: %.1f%%\n', 100*varexpB);
fprintf('   arm-label permutation (%d perms), significant cells: %d of %d\n', ...
    cfg.nperm, sum(sigP(:)), numel(sigP));
fprintf('   arrow scale factor (display only): %.2f\n', ascl);

% =======================================================================
% figure
% =======================================================================
figure('Position',[40 60 1420 660],'Color','w');

% ---- A ----
axA = axes('Position',[0.055 0.11 0.40 0.78]); hold(axA,'on');
mxA = max(abs(XYc(:)))*1.25 + eps;
for t = 1:numel(iu)
    i = ei(t); j = ej(t);
    if ~sigC(i,j) || abs(Cf(i,j)) < cfg.edgethr, continue; end
    w = abs(Cf(i,j)); a = 0.25 + 0.65*w/max(abs(Cf(iu)));
    lw = 0.6 + 4.4*w/max(abs(Cf(iu)));
    if Cf(i,j) > 0, col = [.85 .15 .15]; else, col = [.15 .3 .85]; end
    h = plot(axA, XYc([i j],1), XYc([i j],2), '-','LineWidth',lw,'Color',col);
    h.Color(4) = a;
end
plot(axA, XYc(:,1), XYc(:,2), 'o','MarkerSize',10, ...
    'MarkerFaceColor','w','MarkerEdgeColor','k','LineWidth',0.9);
% Push each label away from its NEAREST neighbour: two components can sit
% almost on top of each other legitimately (r near 1 is a short distance), and
% the labels must not then overprint each other.
for k = 1:K
    dk = vecnorm(XYc - XYc(k,:), 2, 2); dk(k) = inf;
    [~, nn] = min(dk);
    vv = XYc(k,:) - XYc(nn,:);
    if norm(vv) < eps, vv = [1 0]; end
    vv = vv/norm(vv); off = 0.06*mxA;
    text(axA, XYc(k,1)+vv(1)*off, XYc(k,2)+vv(2)*off, lbl{k}, ...
        'FontSize',9,'FontWeight','bold','Interpreter','none', ...
        'HorizontalAlignment', ternary(vv(1)>=0,'left','right'), ...
        'VerticalAlignment',   ternary(vv(2)>=0,'bottom','top'));
end
axis(axA,'equal'); xlim(axA,[-mxA mxA]); ylim(axA,[-mxA mxA]);
box(axA,'on'); grid(axA,'on'); axA.GridAlpha = 0.12;
xlabel(axA,'MDS 1'); ylabel(axA,'MDS 2');
title(axA, {'A. IC coupling: classical MDS, d = \surd(2(1-r))', ...
    sprintf('%.0f%% of squared distance in 2-D; distance fidelity r = %.2f', ...
    100*varexp2, distfit)}, 'FontSize',10.5,'FontWeight','bold');

% ---- B ----
axB = axes('Position',[0.545 0.11 0.40 0.78]); hold(axB,'on');
Aq = ICxy * ascl;
mxB = max([abs(Aq(:)); abs(CLSxy(:))])*1.3 + eps;
plot(axB,[-mxB mxB],[0 0],'-','Color',[.85 .85 .85]);
plot(axB,[0 0],[-mxB mxB],'-','Color',[.85 .85 .85]);
for k = 1:K
    nsig = sum(sigP(k,:));
    col = [.45 .45 .45]; lw = 1.0;
    if nsig > 0, col = [.15 .15 .15]; lw = 1.8; end
    quiver(axB,0,0,Aq(k,1),Aq(k,2),0,'Color',col,'LineWidth',lw,'MaxHeadSize',0.35);
    text(axB, Aq(k,1)*1.06, Aq(k,2)*1.06, lbl{k}, 'FontSize',9, ...
        'FontWeight',ternary(nsig>0,'bold','normal'),'Color',col,'Interpreter','none');
end
plot(axB, CLSxy(:,1), CLSxy(:,2), '^','MarkerSize',11, ...
    'MarkerFaceColor',[.95 .95 .95],'MarkerEdgeColor','k','LineWidth',1.0);
for g = 1:nG
    text(axB, CLSxy(g,1), CLSxy(g,2), ['  ' GRP{g}], 'FontSize',9, ...
        'FontWeight','bold','Interpreter','none');
end
axis(axB,'equal'); xlim(axB,[-mxB mxB]); ylim(axB,[-mxB mxB]);
box(axB,'on'); grid(axB,'on'); axB.GridAlpha = 0.12;
xlabel(axB,'biplot 1'); ylabel(axB,'biplot 2');
title(axB, {'B. Intervention profiles: SVD biplot of arm-mean deviations', ...
    sprintf('%.0f%% of Pdev in 2-D; project a triangle onto an arrow (not distance)', ...
    100*varexpB)}, 'FontSize',10.5,'FontWeight','bold');

try, axA.Toolbar.Visible='off'; axB.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);

% ---- stats out ---------------------------------------------------------
lblS = string(lbl(:)); clsS = string(GRP(:));
save_stats(table(lblS(ei), lblS(ej), Cf(iu), Dm(iu), d2(iu), pC(iu), qC(iu), sigC(iu), ...
    'VariableNames',{'A','B','r','dist_true','dist_2D','p','q','significant'}), ...
    'outputs/ica_biplot_mds_coupling.csv');

[fi,gj] = ndgrid(1:K,1:nG);
nArmC = arrayfun(@(g) sum(armGi==g), (1:nG)');
save_stats(table(lblS(fi(:)), clsS(gj(:)), nArmC(gj(:)), ...
    Pres(:), Pdev(:), pP(:), qP(:), sigP(:), ...
    'VariableNames',{'IC','Class','nArms','armMeanZ','deviation','p','q','significant'}), ...
    'outputs/ica_biplot_mds_presence.csv');

res = struct('labels',{lbl},'classes',{GRP}, ...
    'XY_mds',XYc,'eig',eg,'varexp2',varexp2,'distfit',distfit, ...
    'R',Cf,'dist',Dm,'p_coupling',pC,'q_coupling',qC,'sig_coupling',sigC, ...
    'IC_xy',ICxy,'CLS_xy',CLSxy,'svals',sv,'varexpB',varexpB,'arrowscale',ascl, ...
    'Pres',Pres,'Pdev',Pdev,'p_presence',pP,'q_presence',qP,'sig_presence',sigP);
end

% -------------------------------------------------------------------------
function q = bh_local(p)
p = p(:); m = numel(p); [ps,ix] = sort(p);
qs = ps.*m./(1:m)';
for i = m-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
q = nan(m,1); q(ix) = min(qs,1);
end

function v = ternary(c,a,b)
if c, v = a; else, v = b; end
end
