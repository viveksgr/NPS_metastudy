function res = ica_biplot_graph(datamat_path, varargin)
% ICA_BIPLOT_GRAPH  Single-panel "biplot" force graph placing two kinds of node
% in one space (nodes white; only permutation-significant edges drawn):
%   circles   = ICs                (subject-level, study-centered loadings)
%   triangles = intervention means  (one node per group)
%
%   ica_biplot_graph('data/datamat_ica/datamat.mat','drop',{'IC10'})
%
% Edges (BH-FDR significant only):
%   IC<->IC        : study-centered loading coupling (null: shuffle each IC
%                    within study).  red = +, blue = -.
%   IC<->group     : how distinctively that intervention expresses the IC.
%                    red = above the average intervention, blue = below.
% Positions come from the full weight matrix so arms sit near the ICs that set
% them apart; only significant edges are shown.
%
% BOTH EDGE SETS ARE CORRELATIONS ('presmetric','pbis', the default), so one
% number type, one colour scale, and one 'thr' that means the same thing on
% both. That was not true before: the IC-group weights used to be class-mean
% differences in SD units multiplied by 'presscale'/max(|dev|) to look
% "corr-like", an invented constant (0.6) that pinned them at 0.600 while the
% real correlations
% topped out at 0.379 -- so arm edges were ~1.6x heavier than the strongest
% coupling edge purely by construction.
%
% WHAT THE IC-GROUP CORRELATION IS. The point-biserial correlation between an
% IC's subject scores and the 0/1 indicator for that class, computed with
% weights that make every ARM count equally within its class and every CLASS
% count equally overall (w_i = 1/(nG * armsInClass(g) * n_arm)). That weighting
% does three things at once:
%   1. It removes the class-size artifact. An unweighted point-biserial is
%      (class mean) * sqrt(p/(1-p)), so the SAME mean shift reads 4x larger for
%      Placebo (n=665, factor 0.780) than for Remifentanil (n=65, factor
%      0.196). Balanced, the factor is sqrt((1/8)/(7/8)) = 0.378 for every
%      class, so the classes are finally on equal terms.
%   2. It fixes the reference group for free. A raw one-vs-rest dummy compares
%      a class against a "rest" that is 39-45% Placebo; with equal class
%      weights the implicit reference becomes the unweighted mean of the other
%      seven, which is the neutral comparison.
%   3. It stops one acquisition speaking for a class. Weighting arms equally
%      within a class means Placebo's n=461 arm no longer supplies 69% of the
%      Placebo column.
%
% The result is exactly Pdev (the arm-mean class deviation) times a single
% constant per IC, 0.319-0.341 here -- so the RANKING is unchanged (Spearman
% 0.999) and only the units move, from "SD of loading" to "correlation". The
% scales then match: IC-IC |r| tops out at 0.379, IC-group at 0.328.
%
% The null moves with the statistic. Because the statistic is arm-balanced,
% 'pbis' uses an ARM-LABEL permutation (shuffle which arm belongs to which
% class, preserving arms per class). The legacy 'scaled' metric keeps its
% subject-label shuffle. That matters a lot: the subject-label null ignores the
% study/intervention confound and is anti-conservative -- it calls 34 of 72
% cells significant where the arm-label null calls 3.
%
% Name-value options:
%   'presmetric'  how IC<->group weights are built. 'pbis' (default) = the
%           class-balanced weighted point-biserial correlation described above;
%           'scaled' = the legacy Pdev*'presscale'/max. Also selects the
%           matching null.
%   'presscale'  the constant the 'scaled' metric normalises to (default 0.6,
%           the legacy value). IGNORED UNDER 'pbis', which produces a real
%           correlation and has nothing to scale. It sets the MAXIMUM absolute
%           IC-group weight, so it is purely a choice of units: every weight is
%           multiplied by it, the ranking and the permutation p-values are
%           untouched, and only which edges clear 'thr'/'layoutthr' changes.
%           There is no principled value -- that is the objection to 'scaled' --
%           so if you are comparing IC-group against IC-IC edges, set it to the
%           max |IC-IC r| (0.379 here) to put the two on the same footing, or
%           use 'pbis' and avoid the question. The value used is printed and
%           written to the 'scale' column of ica_biplot_presence.csv.
%   'thr'    |weight| threshold that gates DISPLAY only: an edge shows if it is
%           significant AND |weight|>=thr (default 0.10). Does not move nodes.
%           Under 'pbis' this is one threshold on one scale for both edge
%           types; under 'scaled' it means different things for each.
%   'roi_cells'  ROI cache for arm identity (default via ica_roi_cells);
%           'pbis' needs it, 'scaled' does not
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'layoutthr'  |weight| threshold for the force LAYOUT only (default 0.10);
%           fixes node positions so changing 'thr' prunes edges without reshaping
%   'seed'   RNG seed (default 7)
%   'drop'   ICs to exclude (default {'IC10'})
%   'names'  per-IC labels indexed by IC number
%   'nperm'  permutations for both significance tests (default 1000)
%   'fdr'    significance level (default 0.05): BH-FDR q if 'correct', else raw p
%   'correct'  apply BH-FDR (default true); false = raw uncorrected p<fdr
%   'signatures'  add NPS & SIIPS as square feature-nodes (default false); they
%            enter coupling/presence like ICs and get the same significant edges
%   'out'    figure stem (default outputs/fig_ica_biplot_graph); save_fig writes
%           .png/.fig/.pdf. Both edge sets go out with their weights, p-values
%           and significance: outputs/ica_biplot_coupling.csv (feature-feature)
%           and outputs/ica_biplot_presence.csv (feature-arm).

p = inputParser;
addParameter(p,'thr',0.10); addParameter(p,'seed',7); addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'nperm',1000); addParameter(p,'fdr',0.05);
addParameter(p,'signatures',false);   % add NPS & SIIPS as square feature-nodes
addParameter(p,'layoutthr',[]);       % |weight| threshold for the LAYOUT only; [] = auto by metric
addParameter(p,'presmetric','pbis',@(x)any(strcmpi(x,{'pbis','scaled'})));
addParameter(p,'presscale',0.6, ...   % the legacy constant, now adjustable
    @(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'correct',true);       % true = BH-FDR; false = raw uncorrected p (fdr is the alpha)
addParameter(p,'out',nps_path('outputs/fig_ica_biplot_graph.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed); THR = cfg.thr;
% The layout threshold lives on the weight scale, and that scale changed with
% the metric: the legacy weights were inflated to max 'presscale' (0.600 by
% default), the point-biserial
% ones top out at 0.328 with a median of 0.052. Keeping 0.10 under 'pbis' left
% five of the eight interventions with no edge at all.
LTHR = cfg.layoutthr;
if isempty(LTHR)
    if strcmpi(cfg.presmetric,'pbis'), LTHR = 0.05; else, LTHR = 0.10; end
end
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};

D = load(datamat_path); T = D.tbl2;
allv = T.Properties.VariableNames; ish = startsWith(allv,'IC');
nums = cellfun(@(v) sscanf(v,'IC%d'), allv(ish)); [~,o]=sort(nums);
icv = allv(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv=icv(keep); nums=nums(keep); K=numel(icv);
IC = T{:,icv}; sid = double(T.StudyID); Dm = T{:,GRP}; [~,gi]=max(Dm,[],2); nG=8;

% features = ICs, optionally + NPS & SIIPS (square nodes)
icnames = arrayfun(@(k) tern(nums(k)<=numel(cfg.names)&&~isempty(cfg.names{nums(k)}), ...
    @()cfg.names{nums(k)}, @()num2str(nums(k))), 1:K, 'UniformOutput',false);
if cfg.signatures
    Fraw=[IC zscore(T.NPS) zscore(T.SIIPS)]; featlbl=[icnames {'NPS','SIIPS'}]; featsq=[false(1,K) true true];
else
    Fraw=IC; featlbl=icnames; featsq=false(1,K);
end
Kf=size(Fraw,2);
Fc = Fraw; for s=unique(sid)', m=sid==s; Fc(m,:)=Fraw(m,:)-mean(Fraw(m,:),1); end   % study-centered
Fz = zscore(Fraw);                                           % for presence
Cf   = corr(Fc);                                             % feature-feature coupling
Pres = zeros(Kf,nG); for g=1:nG, Pres(:,g)=mean(Fz(gi==g,:),1)'; end
Pdev = Pres - mean(Pres,2);                                  % subject-pooled deviation (legacy)

usePB = strcmpi(cfg.presmetric,'pbis');
if usePB
    % Arm identity is not in tbl2; it comes from the ROI cache's cell sizes.
    rcache = cfg.roi_cells;
    if isempty(rcache), rcache = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
    SCc = load(rcache,'contrastCells','Group_labels');
    ni = cellfun(@(x) size(x,1), SCc.contrastCells(:));
    assert(sum(ni)==height(T), 'ica_biplot_graph: ROI cache %d rows, datamat %d', sum(ni), height(T));
    arm = repelem((1:numel(ni))', ni);
    armLab = strrep(SCc.Group_labels(:),'+','_');
    [tfA, armGi] = ismember(armLab, GRP);
    assert(all(tfA), 'ica_biplot_graph: unknown class label(s): %s', strjoin(armLab(~tfA),', '));
    assert(isequal(armGi(arm), gi), ...
        'ica_biplot_graph: %d rows disagree between ROI-cache arms and tbl2 classes', ...
        sum(armGi(arm)~=gi));
    Pscl = balanced_pbis(Fz, arm, armGi, ni, nG);            % a genuine correlation
else
    ni=[]; arm=[]; armGi=[];
    Pscl = Pdev * (cfg.presscale/(max(abs(Pdev(:)))+eps));   % legacy: see 'presscale'
end

n = Kf+nG;
Sw = zeros(n); Sw(1:Kf,1:Kf)=Cf; Sw(1:Kf,Kf+1:end)=Pscl; Sw(Kf+1:end,1:Kf)=Pscl'; Sw(1:n+1:end)=0;

% ---- layout from |weights| (uses layoutthr, independent of the display thr, so
% changing thr prunes edges WITHOUT moving the nodes) ----
A=abs(Sw); A(A<LTHR)=0; A(1:n+1:end)=0;
% A node with no supra-threshold edge is placed by repulsion alone and drifts
% to the frame, which READS as "far from everything" when it only means "no
% strong edge". Give any such node back its single strongest link, so the
% threshold can prune without ever orphaning a node.
iso = find(sum(A,2)==0);
for z = iso(:)'
    [~,b] = max(abs(Sw(z,:)));
    A(z,b) = abs(Sw(z,b)); A(b,z) = A(z,b);
end
if ~isempty(iso)
    fprintf('  layout: %d node(s) had no |w| >= %.2f; strongest edge restored\n', ...
        numel(iso), LTHR);
end
G=graph(A);
f0=figure('visible','off'); pl=plot(G,'Layout','force','WeightEffect','inverse','Iterations',300);
XY=[pl.XData; pl.YData]; close(f0);

% ---- significance ----
[sigC, pC] = coupling_sig(Fc, sid, cfg.nperm, cfg.fdr, cfg.correct);        % KfxKf
if usePB
    % Statistic and null must match: an arm-balanced statistic gets an
    % arm-label null, which is also the honest one under study == intervention.
    [sigP, pP] = presence_sig_arm(Fz, arm, armGi, ni, nG, Pscl, cfg.nperm, cfg.fdr, cfg.correct);
else
    [sigP, pP] = presence_sig(Fz, gi, Pdev, cfg.nperm, cfg.fdr, cfg.correct);   % KfxnG
end
mask = false(n);
mask(1:Kf,1:Kf)=sigC; mask(1:Kf,Kf+1:end)=sigP; mask(Kf+1:end,1:Kf)=sigP';
dff=nnz(mask(1:Kf,1:Kf) & abs(Sw(1:Kf,1:Kf))>=THR & triu(true(Kf),1));
dfa=nnz(mask(1:Kf,Kf+1:end) & abs(Sw(1:Kf,Kf+1:end))>=THR);
fprintf('\n== biplot graph (%s IC-group metric) ==\n', ...
    tern(usePB,@()'balanced point-biserial', ...
        @()sprintf('legacy %.3g/max scaled',cfg.presscale)));
if usePB
    fprintf('  IC-IC    |r|: max %.3f     IC-group |r|: max %.3f   (same scale)\n', ...
        max(abs(Cf(triu(true(Kf),1)))), max(abs(Pscl(:))));
    fprintf('  IC-group null: ARM-label permutation, %d perms, %d arms\n', cfg.nperm, numel(ni));
else
    fprintf('  IC-group weights are Pdev*%.3f -- NOT comparable to the IC-IC correlations\n', ...
        cfg.presscale/(max(abs(Pdev(:)))+eps));
    fprintf('  IC-group null: SUBJECT-label permutation (anti-conservative here)\n');
end
fprintf('  significant: IC-IC %d/%d, IC-group %d/%d\n', ...
    sum(sigC(triu(true(Kf),1))), Kf*(Kf-1)/2, sum(sigP(:)), numel(sigP));
fprintf('edges shown (sig & |w|>=%.2f): feature-feature %d, feature-arm %d\n', THR, dff, dfa);

% ---- draw ----
mk=repmat({'o'},n,1); ms=10*ones(n,1);
mk(featsq)={'s'}; ms(featsq)=12; mk(Kf+1:end)={'^'}; ms(Kf+1:end)=11;
lbl=[featlbl, GRP];

figure('Position',[40 40 1050 940],'Color','w');
axes('Position',[0.04 0.05 0.74 0.9]); hold on;
drawEdgesMasked(XY,Sw,mask,THR);
for k=1:n
    plot(XY(1,k),XY(2,k),mk{k},'MarkerSize',ms(k),'MarkerFaceColor','w','MarkerEdgeColor','k','LineWidth',0.9);
    text(XY(1,k),XY(2,k),[' ' lbl{k}],'FontSize',8,'FontWeight','bold','Interpreter','none');
end
axis equal off;
title('Joint biplot: ICs & intervention means (significant edges)','FontWeight','bold','FontSize',12);

axS=axes('Position',[0.80 0.55 0.19 0.16]); hold(axS,'on'); axis(axS,[0 1 0 4]); axis(axS,'off');
plot(axS,0.08,3,'o','MarkerSize',10,'MarkerFaceColor','w','MarkerEdgeColor','k'); text(axS,0.18,3,'IC','FontSize',9,'FontWeight','bold');
if cfg.signatures
    plot(axS,0.08,2,'s','MarkerSize',12,'MarkerFaceColor','w','MarkerEdgeColor','k'); text(axS,0.18,2,'signature (NPS/SIIPS)','FontSize',9,'FontWeight','bold');
end
plot(axS,0.08,1,'^','MarkerSize',11,'MarkerFaceColor','w','MarkerEdgeColor','k'); text(axS,0.18,1,'intervention mean','FontSize',9,'FontWeight','bold');
annotation('textbox',[0.80 0.30 0.19 0.20],'String', ...
    {tern(cfg.correct,@()sprintf('BH-FDR q<%g, %d perms',cfg.fdr,cfg.nperm), ...
                      @()sprintf('raw p<%g (uncorr), %d perms',cfg.fdr,cfg.nperm)), '', ...
     'IC-IC edges: coupling r','   red = +, blue = -', '', ...
     tern(usePB,@()'IC-arm edges: point-biserial r',@()'IC-arm edges: scaled deviation'), ...
     'vs the average intervention','   red = above, blue = below'}, ...
    'EdgeColor','none','FontSize',9,'FontWeight','bold');
save_fig(cfg.out);

% ---- stats out ---------------------------------------------------------
% `shown` mirrors the display rule (significant AND |weight| >= thr), so the CSV
% distinguishes "not significant" from "significant but below the threshold".
iu = find(triu(true(Kf),1)); [ei,ej] = ind2sub([Kf Kf], iu);
featS = string(featlbl(:)); clsS = string(GRP(:));
nSub = arrayfun(@(g) sum(gi==g), (1:nG)');
res.features = featlbl; res.classes = GRP;
res.coupling = Cf; res.p_coupling = pC; res.sig_coupling = sigC;
res.presence = Pres; res.presence_dev = Pdev; res.p_presence = pP; res.sig_presence = sigP;
save_stats(table(featS(ei), featS(ej), Cf(iu), pC(iu), sigC(iu), ...
    sigC(iu) & abs(Cf(iu))>=THR, ...
    'VariableNames',{'FeatureA','FeatureB','r','p','sig','shown'}), ...
    'outputs/ica_biplot_coupling.csv');

[fi,gj] = ndgrid(1:Kf, 1:nG);
if usePB, nArmC = arrayfun(@(g) sum(armGi==g), (1:nG)'); else, nArmC = nan(nG,1); end
save_stats(table(featS(fi(:)), clsS(gj(:)), nSub(gj(:)), nArmC(gj(:)), ...
    Pres(:), Pdev(:), Pscl(:), pP(:), sigP(:), sigP(:) & abs(Pscl(:))>=THR, ...
    repmat(string(lower(cfg.presmetric)),Kf*nG,1), ...
    repmat(tern(usePB,@()NaN,@()cfg.presscale),Kf*nG,1), ...
    'VariableNames',{'Feature','Class','nSubj','nArms','meanZ','deviation','weight', ...
                     'p','sig','shown','metric','scale'}), ...
    'outputs/ica_biplot_presence.csv');
end

% ===================== significance =====================
function [sig, pval] = coupling_sig(X, sid, nperm, q, correct)
    K=size(X,2); obs=abs(corr(X)); studies=unique(sid);
    idx=arrayfun(@(s) find(sid==s), studies,'UniformOutput',false);
    cnt=zeros(K);
    for p=1:nperm
        Xp=X; for a=1:numel(idx), rr=idx{a}; for k=1:K, Xp(rr,k)=X(rr(randperm(numel(rr))),k); end, end
        cnt=cnt+(abs(corr(Xp))>=obs);
    end
    pval=(1+cnt)/(nperm+1);
    iu=find(triu(true(K),1)); keepm=bh(pval(iu),q,correct);
    sig=false(K); sig(iu(keepm))=true; sig=sig|sig';
end

function rpb = balanced_pbis(X, arm, armGi, ni, nG)
% Class-balanced weighted point-biserial correlation between each column of X
% and each class indicator. Weights give every ARM equal weight inside its
% class and every CLASS equal weight overall, so (a) the sqrt(p/(1-p)) factor
% is the same sqrt((1/nG)/(1-1/nG)) for every class, killing the class-size
% artifact, (b) the implicit reference is the unweighted mean of the other
% classes rather than a subject-weighted "rest", and (c) a single large
% acquisition cannot speak for its class.
    K = size(X,2); nArm = numel(ni);
    Ag = accumarray(armGi(:), 1, [nG 1]);            % arms per class
    gsub = armGi(arm);                                % class of each subject
    w = 1 ./ (nG * Ag(gsub) .* ni(arm));              % sums to 1; 1/nG per class
    mx  = w' * X;  Xc = X - mx;
    sdw = sqrt(w' * (Xc.^2));
    rpb = zeros(K, nG);
    for g = 1:nG
        d  = double(gsub == g); md = sum(w(d==1));
        cv = w' * (Xc .* (d - md));
        rpb(:,g) = (cv ./ (sdw * sqrt(md*(1-md)) + eps))';
    end
end

function [sig, pval] = presence_sig_arm(X, arm, armGi, ni, nG, Pobs, nperm, q, correct)
% Null: reassign ARMS to classes at random, preserving arms per class. Keeps
% every arm's subjects together, so the study/intervention confound is not
% quietly dissolved the way a subject-label shuffle dissolves it.
    nArm = numel(ni); cnt = zeros(size(Pobs));
    for p = 1:nperm
        ap = armGi(randperm(nArm));
        cnt = cnt + (abs(balanced_pbis(X, arm, ap, ni, nG)) >= abs(Pobs));
    end
    pval = (1+cnt)/(nperm+1);
    keepm = bh(pval(:), q, correct); sig = reshape(keepm, size(Pobs));
end

function [sig, pval] = presence_sig(ICz, gi, Pobs, nperm, q, correct)
    [K,nG]=size(Pobs); N=size(ICz,1); cnt=zeros(K,nG);
    for p=1:nperm
        gp=gi(randperm(N)); Pp=zeros(K,nG);
        for g=1:nG, Pp(:,g)=mean(ICz(gp==g,:),1)'; end
        Pdp=Pp-mean(Pp,2); cnt=cnt+(abs(Pdp)>=abs(Pobs));
    end
    pval=(1+cnt)/(nperm+1); keepm=bh(pval(:),q,correct); sig=reshape(keepm,K,nG);
end

function keepm = bh(pv, q, correct)
    if nargin<3, correct=true; end
    pv=pv(:);
    if correct
        [ps,ix]=sort(pv); m=numel(ps); below=ps<=(1:m)'/m*q; kmax=find(below,1,'last');
        keepm=false(m,1); if ~isempty(kmax), keepm(ix(1:kmax))=true; end
    else
        keepm = pv < q;                          % raw uncorrected
    end
end

% ===================== drawing =====================
function drawEdgesMasked(XY,C,mask,thr)
    % draw an edge only if it is significant (mask) AND |value| >= thr
    if nargin<4||isempty(thr), thr=0; end
    K=size(C,1); keep=mask & triu(true(K),1) & (abs(C)>=thr);
    vals=abs(C(keep)); mx=max([vals;eps]);
    for i=1:K, for j=i+1:K
        if ~(mask(i,j) && abs(C(i,j))>=thr), continue; end
        w=abs(C(i,j)); a=0.30+0.70*w/mx; lw=0.5+5*w/mx;
        if C(i,j)>0, col=[.85 .15 .15]; else, col=[.15 .3 .85]; end
        h=plot(XY(1,[i j]),XY(2,[i j]),'-','LineWidth',lw,'Color',col); h.Color(4)=a;
    end, end
end
function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
