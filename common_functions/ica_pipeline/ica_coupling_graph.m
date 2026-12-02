function res = ica_coupling_graph(datamat_path, varargin)
% ICA_COUPLING_GRAPH  Force-directed graph of IC-IC loading coupling, with a
% per-intervention mini-graph showing how the coupling reshapes by group.
%
%   ica_coupling_graph('data/datamat_ica/datamat.mat')
%
% BACKBONE (top): nodes = ICs (white; position from overall study-centered
% coupling), and ONLY edges whose pooled coupling is significant are drawn
% (permutation test: each IC's loadings shuffled within study to null the
% coupling; BH-FDR across edges). Edge color = sign, width/opacity = |corr|.
%
% MINIS (below): one per intervention, showing that class's coupling MINUS the
% across-class mean. Every edge above 'thr' is drawn, solid; the ones whose
% deviation is significant (permutation test: subject class labels shuffled;
% BH-FDR per mini) are drawn at full width and opacity, and the rest thinner
% and fainter. So the strong lines are the significant reconfigurations and the
% faint ones are the rest of the pattern they sit in, rather than being hidden.
% red = increase, blue = decrease vs the mean.
% Node color still encodes each arm's IC/signature expression vs grand mean.
%
% Study-centering the loadings removes between-study offsets so coupling is
% within-study.
%
% CHOOSE THE PERMUTATION UNIT DELIBERATELY ('permunit'). The default 'subject'
% null shuffles people ACROSS studies, and with study nearly confounded with
% intervention that null is far too narrow: a "significant" mini edge then
% partly reflects which studies happened to contribute to that arm rather than
% the intervention. 'arm' fixes this and is what the rest of the pipeline uses.
%
%   'subject'  backbone: shuffle each IC's loadings within study.
%              minis   : shuffle subject class labels across everything.
%   'arm'      backbone: per-arm Fisher-z coupling, then a SIGN-FLIP
%              permutation over arms -- an exact test of "is the mean across
%              acquisitions non-zero" that keeps each arm intact.
%              minis   : reassign whole ARMS to classes, preserving arms per
%              class, so subjects never leave their acquisition.
%
% WHY THIS MATTERS AND WHAT TO EXPECT. The honest arm-level analyses elsewhere
% find NO per-edge effect of intervention (ica_edge_lmm: 0/36 after correction)
% and no per-node effect (0/9), while the subject-label null here calls many
% mini edges significant. Those cannot both be right, and the subject-label one
% is the anti-conservative one. With 'permunit','arm' the minis become honest,
% and at that point BH across 36 edges within each of 8 panels leaves little or
% nothing -- which is the correct answer. If you want the panels to show
% anything, use 'correct',false and label them UNCORRECTED in the caption:
% arm-permuted and uncorrected is a defensible descriptive display, whereas
% subject-permuted and corrected is a significance claim the data do not
% support.
%
% Name-value options:
%   'thr'         |value| threshold for DISPLAY only (default 0.10); layout comes
%                 from all significant edges, so thr prunes without moving nodes.
%                 Backbone: significant edges with |value|>=thr. Minis: edges with
%                 |Dev|>=thr, all SOLID -- non-significant ones thinner and
%                 fainter rather than dashed (see 'nsalpha'/'nswidth').
%   'nsalpha'     opacity multiplier for non-significant mini edges (default
%                 0.35) and
%   'nswidth'     their line-width multiplier (default 0.45). Both apply on top
%                 of the |value| scaling, so a faint edge is either weak or
%                 non-significant and a strong solid one is neither. Raise them
%                 to bring the non-significant edges back toward the
%                 significant ones.
%   'layout'      node positions, all computed once and shared by the
%                 backbone and the eight minis.
%                 'mds' (default) metric-stress MDS on d = sqrt(2(1-r)),
%                     taking the best of 'nstart' random starts by Kruskal
%                     stress-1. THIS IS NOT CLASSICAL MDS AND IS BETTER HERE:
%                     classical MDS maximises explained variance of SQUARED
%                     distances, which is not the same as minimising distance
%                     misfit, and on this data its objective collapses two
%                     components on top of each other. Measured, 9 components:
%                         layout          stress1   min node separation
%                         cmdscale         0.485          2.9% of extent
%                         metric stress    0.304         31.8%
%                         sammon           0.308         32.4%
%                     So 'mds' fits better AND separates 11x better. Being
%                     iterative it is seed-dependent, which is why it takes the
%                     best of many starts rather than one.
%                 'cmds' classical MDS (cmdscale). Deterministic, and the only
%                     one with the clean property that the metric is exactly
%                     Euclidean (no negative eigenvalues), so keep it when that
%                     guarantee matters more than legibility.
%                 'sammon' Sammon mapping -- like 'mds' but down-weights large
%                     distances, so local structure is preserved preferentially.
%                 'circle' equal spacing round a circle, ordered by rContrast
%                     (the same order as ica_class_profiles,
%                     ica_score_similarity and ica_ic_pain_vs_signature).
%                     Makes NO geometric claim at all, which is arguably the
%                     honest choice when the 2-D fit is poor, and guarantees no
%                     two labels can ever collide.
%                 'force' the original spring layout, which used abs(r) times
%                     the significance mask -- it drew anticorrelated pairs
%                     adjacent, dropped non-significant pairs from the geometry
%                     entirely, and had no fit statistic.
%                 Kruskal stress-1 is printed for whichever is used. On this
%                 data the coupling geometry is close to full-dimensional
%                 (classical MDS: 40%% of squared distance in 2-D, eigenvalues
%                 22/18/16/12%%), so NO 2-D layout is a faithful map -- read the
%                 edges, not the distances, whichever you pick.
%   'nstart'      random starts for 'mds'/'sammon' (default 20); the lowest
%                 stress-1 solution is kept, so the seed does not decide it
%   'seed'        RNG seed (default 7)
%   'out'         figure stem (default outputs/fig_ica_coupling_graph); save_fig
%                 writes .png/.fig/.pdf. Every edge tested -- backbone and per-
%                 arm deviation -- is written with its r, p and significance to
%                 outputs/ica_coupling_backbone.csv and
%                 outputs/ica_coupling_by_class.csv, so nothing the permutation
%                 test computed is left only in the picture.
%   'drop'        ICs to exclude, e.g. {'IC10'} or [10] (default none)
%   'names'       per-IC labels indexed by IC number
%   'signatures'  add NPS & SIIPS as square nodes (default false)
%   'nperm'       permutations for both significance tests (default 1000)
%   'fdr'         significance level (default 0.05): BH-FDR q if 'correct' is
%                 true, else the raw uncorrected p threshold
%   'correct'     apply BH-FDR (default true); false = raw uncorrected p<fdr

p = inputParser;
addParameter(p,'thr',0.10); addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_coupling_graph.png'));
addParameter(p,'drop',{});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'signatures',false);
addParameter(p,'nperm',1000); addParameter(p,'fdr',0.05);
addParameter(p,'permunit','subject',@(x)any(strcmpi(x,{'subject','arm'})));
addParameter(p,'minArmN',0);      % arm floor for 'permunit','arm' (backbone only)
addParameter(p,'layout','mds', ...
    @(x)any(strcmpi(x,{'mds','cmds','sammon','circle','force'})));   % node positions
addParameter(p,'nstart',20);      % random starts for the iterative layouts
addParameter(p,'nsalpha',0.35);   % opacity multiplier for non-significant mini edges
addParameter(p,'nswidth',0.45);   % line-width multiplier for the same
addParameter(p,'correct',true);   % true = BH-FDR; false = raw uncorrected p (fdr is the alpha)
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};

D = load(datamat_path); T = D.tbl2;
allv = T.Properties.VariableNames; ish = startsWith(allv,'IC');
nums = cellfun(@(v) sscanf(v,'IC%d'), allv(ish)); [~,o]=sort(nums);
icv = allv(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
if any(~keep), fprintf('dropping IC(s): %s\n', strjoin(icv(~keep),' ')); icv=icv(keep); nums=nums(keep); end
K = numel(icv);
IC = T{:,icv}; sid = double(T.StudyID); Dm = T{:,GRP}; [~,gi]=max(Dm,[],2);

% Arm identity: needed by 'permunit','arm'. Not in tbl2, so it comes from the
% ROI cache's cell sizes, and the class it implies is asserted against tbl2.
arm = []; armGi = [];
if strcmpi(cfg.permunit,'arm')
    SCc = load(ica_roi_cells(), 'contrastCells','Group_labels');
    niA = cellfun(@(x) size(x,1), SCc.contrastCells(:));
    assert(sum(niA)==height(T), ...
        'ica_coupling_graph: ROI cache has %d rows, datamat %d', sum(niA), height(T));
    arm = repelem((1:numel(niA))', niA);
    [tfA, armGi] = ismember(strrep(SCc.Group_labels(:),'+','_'), GRP);
    assert(all(tfA), 'ica_coupling_graph: unknown class label(s)');
    assert(isequal(armGi(arm), gi), ...
        'ica_coupling_graph: %d rows disagree between ROI-cache arms and tbl2 classes', ...
        sum(armGi(arm)~=gi));
end
ICc = IC; for s=unique(sid)', m=sid==s; ICc(m,:)=IC(m,:)-mean(IC(m,:),1); end   % study-centered

if cfg.signatures
    Sraw = [zscore(T.NPS) zscore(T.SIIPS)];
    Sc = Sraw; for s=unique(sid)', m=sid==s; Sc(m,:)=Sraw(m,:)-mean(Sraw(m,:),1); end
    ICcX = [ICc Sc]; ICx = [IC Sraw]; sqmask = [false(K,1); true; true];
else
    ICcX = ICc; ICx = IC; sqmask = false(K,1);
end
Klay = size(ICcX,2);
Colay = corr(ICcX);

Pres = zeros(Klay,8);
for g=1:8, m=gi==g; Pres(:,g)=mean(ICx(m,:),1)'; end
pmax = max(abs(Pres(:))) + eps;

% ---- significance tests --------------------------------------------------
useArmPerm = strcmpi(cfg.permunit,'arm');
if useArmPerm
    [sigB, pB] = backbone_sig_arm(ICcX, arm, cfg.nperm, cfg.fdr, cfg.correct, cfg.minArmN);
else
    [sigB, pB] = backbone_sig(ICcX, sid, cfg.nperm, cfg.fdr, cfg.correct); % KlayxKlay logical + p
end
Cg_all = zeros(Klay,Klay,8); for g=1:8, Cg_all(:,:,g)=corr(ICcX(gi==g,:)); end
Cbar = mean(Cg_all,3);
if useArmPerm
    [sigDev, Dev, pDev] = mini_sig_arm(ICcX, arm, armGi, cfg.nperm, cfg.fdr, cfg.correct);
else
    [sigDev, Dev, pDev] = mini_sig(ICcX, gi, Cbar, cfg.nperm, cfg.fdr, cfg.correct);% per-group logical + deviations + p
end
if cfg.correct
    fprintf('permutation unit: %s  (BH-FDR q<%g)\n', upper(cfg.permunit), cfg.fdr);
else
    fprintf('permutation unit: %s  (UNCORRECTED p<%g -- label the figure)\n', ...
        upper(cfg.permunit), cfg.fdr);
end
fprintf('  mini edges called significant: %d of %d\n', ...
    nnz(sigDev & repmat(triu(true(Klay),1),1,1,8)), 8*Klay*(Klay-1)/2);
fprintf('backbone edges shown (sig & |r|>=%.2f): %d/%d\n', cfg.thr, nnz(triu(sigB & abs(Colay)>=cfg.thr,1)), Klay*(Klay-1)/2);

% ---- layout ------------------------------------------------------------
% Positions are computed ONCE and reused by the backbone and all eight minis,
% so a node is in the same place in every panel and the minis are comparable.
% Neither mode depends on the display threshold thr, so changing thr prunes
% edges without moving anything.
mdsfit = struct('eig',[],'varexp2',NaN,'distfit',NaN,'stress1',NaN,'minSep',NaN);
Csym = (Colay+Colay')/2; Csym(1:Klay+1:end) = 1;
Dc = sqrt(max(2*(1-Csym),0)); Dc(1:Klay+1:end) = 0;
iuL = triu(true(Klay),1); dvec = Dc(iuL)';
stress1 = @(Zp) sqrt(sum((pdist(Zp)-dvec).^2)/sum(dvec.^2));

switch lower(cfg.layout)
case {'mds','sammon'}
    % Metric-stress (or Sammon) MDS. Iterative, so seed-dependent -- take the
    % best of nstart random starts by stress-1 and the seed stops mattering.
    if strcmpi(cfg.layout,'sammon'), crit = 'sammon'; else, crit = 'metricstress'; end
    bestZ = []; bestS = inf;
    for rr = 1:max(1,round(cfg.nstart))
        try
            Zc = mdscale(Dc, 2, 'Criterion', crit, 'Start', 'random', ...
                'Options', statset('Display','off'));
        catch
            continue
        end
        sv = stress1(Zc);
        if sv < bestS, bestS = sv; bestZ = Zc; end
    end
    if isempty(bestZ)
        warning('ica_coupling_graph:mdscale', ...
            'mdscale failed on every start; falling back to classical MDS');
        bestZ = cmdscale(Dc); bestZ = bestZ(:,1:2); bestS = stress1(bestZ);
    end
    XY = bestZ';
    fprintf('layout: %s MDS, best of %d starts, Kruskal stress-1 = %.3f\n', ...
        crit, cfg.nstart, bestS);
case 'circle'
    rcv = nan(Klay,1);
    if isfield(D,'ic_align') && numel(D.ic_align) >= max(nums)
        rcv(1:K) = D.ic_align(nums);
    end
    if all(isnan(rcv)), ordc = (1:Klay)'; else, [~,ordc] = sort(rcv,'descend','MissingPlacement','last'); end
    th = linspace(0,2*pi,Klay+1)'; th(end) = [];
    XY = zeros(2,Klay); XY(:,ordc) = [cos(th) sin(th)]';
    fprintf('layout: circle ordered by rContrast -- no geometric claim is made\n');
case 'cmds'
    [Ym, egv] = cmdscale(Dc);
    nd = min(2, size(Ym,2));
    XY = zeros(2, Klay); XY(1:nd,:) = Ym(:,1:nd)';
    posv = egv(egv > 0);
    mdsfit.eig = egv; mdsfit.varexp2 = sum(egv(1:nd))/sum(posv);
    fprintf('layout: classical MDS, %.0f%% of squared distance in 2-D\n', 100*mdsfit.varexp2);
    fprintf('  negative eigenvalues: %d (0 expected, the metric is exactly Euclidean)\n', ...
        sum(egv < -1e-9));
    if mdsfit.varexp2 < 0.5
        fprintf('  NB the coupling geometry is not 2-D -- eigenvalues %s\n', ...
            strjoin(compose('%.0f%%', 100*posv(1:min(4,numel(posv)))'/sum(posv))', ' '));
    end
otherwise
    A=abs(Colay).*sigB; A(1:Klay+1:end)=0; G=graph(A);
    f0=figure('visible','off'); pl=plot(G,'Layout','force','WeightEffect','inverse','Iterations',200);
    XY=[pl.XData; pl.YData]; close(f0);
end

% Fit and legibility, reported for every layout so they are comparable.
d2 = squareform(pdist(XY'));
mdsfit.stress1 = stress1(XY');
mdsfit.distfit = corr(Dc(iuL), d2(iuL));
ext = max(pdist(XY')); mdsfit.minSep = min(pdist(XY'))/max(ext,eps);
if ~strcmpi(cfg.layout,'circle')
    fprintf('  stress-1 = %.3f, distance fidelity r = %.2f, closest pair = %.0f%% of extent\n', ...
        mdsfit.stress1, mdsfit.distfit, 100*mdsfit.minSep);
end
if mdsfit.minSep < 0.08 && ~strcmpi(cfg.layout,'circle')
    warning('ica_coupling_graph:crowded', ...
        ['two nodes sit %.0f%% of the plot extent apart, so their labels will ' ...
         'collide. This is the 2-D projection, not their real distance. Try ' ...
         '''layout'',''mds'' (metric stress) or ''circle''.'], 100*mdsfit.minSep);
end

n=32; cmap=[ [linspace(0,1,n)';ones(n,1)], [linspace(0,1,n)';linspace(1,0,n)'], [ones(n,1);linspace(1,0,n)'] ];
scp=@(v) max(1,min(2*n,round((v/pmax+1)/2*(2*n-1))+1));      % group presence color

figure('Position',[30 30 1500 1180]);
lbl=cell(1,Klay);
for k=1:K, id=nums(k); if id<=numel(cfg.names)&&~isempty(cfg.names{id}), lbl{k}=cfg.names{id}; else, lbl{k}=num2str(id); end, end
if cfg.signatures, lbl{K+1}='NPS'; lbl{K+2}='SIIPS'; end

axes('Position',[0.20 0.52 0.55 0.40]); hold on;
drawEdgesMasked(XY,Colay,sigB,cfg.thr); drawNodesWhite(XY,Klay,lbl,sqmask); axis equal off;
text(min(XY(1,:)),max(XY(2,:))+0.4,'Overall backbone: significant coupling edges','FontWeight','bold','FontSize',11);
if cfg.signatures, text(min(XY(1,:)),max(XY(2,:))+0.15,'squares = NPS / SIIPS signatures','FontSize',9,'Color',[.3 .3 .3]); end

if cfg.correct, sigline=sprintf('edges: BH-FDR q<%g, %d %s perms', cfg.fdr, cfg.nperm, cfg.permunit);
else,           sigline=sprintf('edges: UNCORRECTED p<%g, %d %s perms', cfg.fdr, cfg.nperm, cfg.permunit); end
annotation('textbox',[0.775 0.49 0.215 0.17],'String', ...
    {sigline, ...
     sprintf('shown if |value| >= %.2f', cfg.thr), ...
     'backbone: significant coupling', '   red = +, blue = -', ...
     'minis: change vs mean; red +, blue -', ...
     '   bold = significant, faint = n.s.', ...
     'mini nodes: IC/signature expression', sprintf('   vs grand mean (\\pm%.2f)',pmax)}, ...
    'EdgeColor','none','FontSize',8,'FontWeight','bold','Interpreter','tex');

for g=1:8
    m=gi==g; r=ceil(g/4); c=mod(g-1,4);
    axes('Position',[0.03+c*0.245, 0.27-(r-1)*0.25, 0.225, 0.225]); hold on;
    drawEdgesSigDash(XY,Dev(:,:,g),sigDev(:,:,g),cfg.thr,cfg.nsalpha,cfg.nswidth);
    drawNodes(XY,Pres(:,g),cmap,scp,Klay,[],sqmask);
    title(sprintf('%s (n=%d)',GRP{g},sum(m)),'Interpreter','none','FontSize',10); axis equal off;
end
save_fig(cfg.out);

% ---- stats out ---------------------------------------------------------
% One row per node pair for the backbone, one per (pair x class) for the minis.
% `shown` is exactly the display rule the figure uses, so the CSV also records
% which of the significant edges actually made it into the picture.
iu = find(triu(true(Klay),1)); [ei,ej] = ind2sub([Klay Klay], iu);
lblS = string(lbl(:));
res.labels = lbl; res.coupling = Colay; res.p_backbone = pB; res.sig_backbone = sigB;
res.dev = Dev; res.p_dev = pDev; res.sig_dev = sigDev; res.classes = GRP;
save_stats(table(lblS(ei), lblS(ej), Colay(iu), pB(iu), sigB(iu), ...
    sigB(iu) & abs(Colay(iu))>=cfg.thr, ...
    'VariableNames',{'NodeA','NodeB','r','p','sig','shown'}), ...
    'outputs/ica_coupling_backbone.csv');

rows = cell(8,1);
for g=1:8
    Dg = Dev(:,:,g); Sg = sigDev(:,:,g); Pg = pDev(:,:,g); Cg = Cg_all(:,:,g);
    rows{g} = table(repmat(string(GRP{g}),numel(iu),1), repmat(sum(gi==g),numel(iu),1), ...
        lblS(ei), lblS(ej), Cg(iu), Cbar(iu), Dg(iu), Pg(iu), Sg(iu), ...
        abs(Dg(iu))>=cfg.thr, ...
        'VariableNames',{'Class','nSubj','NodeA','NodeB','r','r_meanArm','deviation','p','sig','shown'});
end
save_stats(vertcat(rows{:}), 'outputs/ica_coupling_by_class.csv');
end

% ===================== significance =====================
function [sig, pval] = backbone_sig(X, sid, nperm, q, correct)
% null: shuffle each column within study (destroys within-study coupling)
    K=size(X,2); obs=abs(corr(X)); studies=unique(sid);
    idx=arrayfun(@(s) find(sid==s), studies, 'UniformOutput',false);
    cnt=zeros(K);
    for p=1:nperm
        Xp=X;
        for a=1:numel(idx), rr=idx{a}; for k=1:K, Xp(rr,k)=X(rr(randperm(numel(rr))),k); end, end
        cnt=cnt+(abs(corr(Xp))>=obs);
    end
    pval=(1+cnt)/(nperm+1);
    sig=sig_mask(pval,q,correct);
end

function [sig, pval] = backbone_sig_arm(X, arm, nperm, q, correct, minArmN)
% Arm-level backbone. Each arm gets its own Fisher-z coupling matrix; the test
% is whether the MEAN across arms departs from zero, by sign-flip permutation.
% Flipping the sign of whole arms is exact under the null that the per-arm
% values are symmetric about zero, and it never breaks an acquisition apart.
    ua = unique(arm); ua = ua(arrayfun(@(a) sum(arm==a), ua) >= max(minArmN, size(X,2)+1));
    K = size(X,2); nA = numel(ua);
    Zc = nan(K,K,nA);
    for i = 1:nA
        Zc(:,:,i) = atanh(min(max(corr(X(arm==ua(i),:)),-0.999),0.999));
    end
    obs = abs(mean(Zc,3)); cnt = zeros(K);
    for p = 1:nperm
        sgn = reshape(sign(randn(nA,1)), 1, 1, nA);
        cnt = cnt + (abs(mean(Zc.*sgn,3)) >= obs);
    end
    pval = (1+cnt)/(nperm+1);
    sig  = sig_mask(pval, q, correct);
end

function [sig, Dev, pval] = mini_sig_arm(X, arm, armGi, nperm, q, correct)
% Arm-label null: reassign whole ARMS to classes, preserving arms per class, so
% every subject stays with its acquisition and the study/intervention confound
% is not quietly dissolved the way a subject-label shuffle dissolves it.
    K = size(X,2); nG = 8; nA = numel(armGi);
    gs = armGi(arm);
    Cg = zeros(K,K,nG);
    for g = 1:nG, Cg(:,:,g) = corr(X(gs==g,:)); end
    Cb = mean(Cg,3); Dev = Cg - Cb;
    cnt = zeros(K,K,nG);
    for p = 1:nperm
        ap = armGi(randperm(nA)); gp = ap(arm);
        Cp = zeros(K,K,nG);
        for g = 1:nG, Cp(:,:,g) = corr(X(gp==g,:)); end
        Cbp = mean(Cp,3);
        for g = 1:nG
            cnt(:,:,g) = cnt(:,:,g) + (abs(Cp(:,:,g)-Cbp) >= abs(Dev(:,:,g)));
        end
    end
    pval = (1+cnt)/(nperm+1); sig = false(K,K,nG);
    for g = 1:nG, sig(:,:,g) = sig_mask(pval(:,:,g), q, correct); end
end

function [sig, Dev, pval] = mini_sig(X, gi, Cbar, nperm, q, correct)
% null: shuffle subject class labels; stat = group coupling - mean coupling
    K=size(X,2); N=size(X,1); nG=8;
    Dev=zeros(K,K,nG); for g=1:nG, Dev(:,:,g)=corr(X(gi==g,:))-Cbar; end
    cnt=zeros(K,K,nG);
    for p=1:nperm
        gp=gi(randperm(N));
        Cgp=zeros(K,K,nG); for g=1:nG, Cgp(:,:,g)=corr(X(gp==g,:)); end
        Cbp=mean(Cgp,3);
        for g=1:nG, cnt(:,:,g)=cnt(:,:,g)+(abs(Cgp(:,:,g)-Cbp)>=abs(Dev(:,:,g))); end
    end
    pval=(1+cnt)/(nperm+1); sig=false(K,K,nG);
    for g=1:nG, sig(:,:,g)=sig_mask(pval(:,:,g), q, correct); end
end

function m = sig_mask(pval, q, correct)
% upper-triangle significance -> symmetric logical mask.
% correct=true: BH-FDR at q;  correct=false: raw uncorrected p<q.
    if nargin<3, correct=true; end
    K=size(pval,1); iu=find(triu(true(K),1)); pv=pval(iu);
    if correct
        [ps,ix]=sort(pv); mm=numel(ps); below=ps<=(1:mm)'/mm*q; kmax=find(below,1,'last');
        keep=false(numel(pv),1); if ~isempty(kmax), keep(ix(1:kmax))=true; end
    else
        keep = pv < q;                          % raw uncorrected
    end
    m=false(K); m(iu(keep))=true; m=m|m';
end

% ===================== drawing =====================
function drawEdgesMasked(XY,C,mask,thr)
    % draw an edge only if it is significant (mask) AND |value| >= thr
    if nargin<4||isempty(thr), thr=0; end
    K=size(C,1); keep=mask & triu(true(K),1) & (abs(C)>=thr);
    vals=abs(C(keep)); mx=max([vals;eps]);
    for i=1:K, for j=i+1:K
        if ~(mask(i,j) && abs(C(i,j))>=thr), continue; end
        w=abs(C(i,j)); a=0.30+0.70*w/mx; lw=0.8+4.2*w/mx;
        if C(i,j)>0, col=[.85 .15 .15]; else, col=[.15 .3 .85]; end
        h=plot(XY(1,[i j]),XY(2,[i j]),'-','LineWidth',lw,'Color',col); h.Color(4)=a;
    end, end
end
function drawEdgesSigDash(XY,C,sig,thr,nsa,nsw)
    % Above thr, every edge is SOLID; non-significant ones are drawn thinner and
    % fainter instead of dashed. Dashes read as a separate category at mini size
    % -- they break up short segments and compete with the node outlines -- and
    % the contrast is carried perfectly well by width and opacity, which are
    % already the encoding for |value|. Edges below thr are not drawn at all.
    if nargin<5||isempty(nsa), nsa=0.35; end
    if nargin<6||isempty(nsw), nsw=0.45; end
    K=size(C,1); vals=abs(C(triu(true(K),1) & abs(C)>=thr)); mx=max([vals;eps]);
    for i=1:K, for j=i+1:K
        w=abs(C(i,j)); if w<thr, continue; end
        a=0.30+0.70*w/mx; lw=0.8+4.2*w/mx;
        if C(i,j)>0, col=[.85 .15 .15]; else, col=[.15 .3 .85]; end
        if ~sig(i,j), a=nsa*a; lw=max(nsw*lw, 0.4); end
        h=plot(XY(1,[i j]),XY(2,[i j]),'-','LineWidth',lw,'Color',col); h.Color(4)=a;
    end, end
end
function drawNodesWhite(XY,K,lab,sq)
    if nargin<4||isempty(sq), sq=false(1,K); end
    % Under the MDS layout two strongly correlated components sit close on
    % purpose (short distance = high r), so their labels collide. Push each
    % label away from its nearest neighbour instead of always to the right.
    span = max(max(XY,[],2) - min(XY,[],2));
    if ~isfinite(span) || span <= 0, span = 1; end
    for k=1:K
        mk='o'; ms=10; if sq(k), mk='s'; ms=12; end
        plot(XY(1,k),XY(2,k),mk,'MarkerSize',ms,'MarkerFaceColor','w','MarkerEdgeColor','k','LineWidth',0.9);
        if isempty(lab), continue; end
        dk = vecnorm(XY - XY(:,k), 2, 1); dk(k) = inf;
        [~,nn] = min(dk);
        vv = XY(:,k) - XY(:,nn);
        if norm(vv) < eps, vv = [1;0]; end
        vv = vv/norm(vv); off = 0.035*span;
        if vv(1) >= 0, ha = 'left'; else, ha = 'right'; end
        if vv(2) >= 0, va = 'bottom'; else, va = 'top'; end
        text(XY(1,k)+vv(1)*off, XY(2,k)+vv(2)*off, lab{k}, 'FontSize',8, ...
            'FontWeight','bold','Interpreter','none', ...
            'HorizontalAlignment',ha,'VerticalAlignment',va);
    end
end
function drawNodes(XY,val,cmap,sc,K,lab,sq)
    if nargin<7||isempty(sq), sq=false(1,K); end
    for k=1:K
        mk='o'; ms=10; if sq(k), mk='s'; ms=12; end
        plot(XY(1,k),XY(2,k),mk,'MarkerSize',ms,'MarkerFaceColor',cmap(sc(val(k)),:),'MarkerEdgeColor','k','LineWidth',0.8);
        if ~isempty(lab), text(XY(1,k),XY(2,k),[' ' lab{k}],'FontSize',8,'FontWeight','bold','Interpreter','none'); end
    end
end
