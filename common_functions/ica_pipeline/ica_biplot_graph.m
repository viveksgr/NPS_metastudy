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
%   IC<->group     : that arm's DISTINCTIVE expression of the IC (deviation from
%                    the across-arm mean; null: shuffle subject class labels).
%                    red = arm expresses it above the average arm, blue = below.
% Positions come from the (scaled) full weight matrix so arms sit near the ICs
% that set them apart; only significant edges are shown.
%
% Name-value options:
%   'thr'    |weight| threshold that gates DISPLAY only: an edge shows if it is
%           significant AND |weight|>=thr (default 0.10). Does not move nodes.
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
addParameter(p,'layoutthr',0.10);     % |weight| threshold for the LAYOUT only (fixes positions)
addParameter(p,'correct',true);       % true = BH-FDR; false = raw uncorrected p (fdr is the alpha)
addParameter(p,'out',nps_path('outputs/fig_ica_biplot_graph.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed); THR = cfg.thr; LTHR = cfg.layoutthr;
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
Pdev = Pres - mean(Pres,2);                                  % distinctive expression
Pscl = Pdev * (0.6/(max(abs(Pdev(:)))+eps));                 % corr-like for layout/display

n = Kf+nG;
Sw = zeros(n); Sw(1:Kf,1:Kf)=Cf; Sw(1:Kf,Kf+1:end)=Pscl; Sw(Kf+1:end,1:Kf)=Pscl'; Sw(1:n+1:end)=0;

% ---- layout from |weights| (uses layoutthr, independent of the display thr, so
% changing thr prunes edges WITHOUT moving the nodes) ----
A=abs(Sw); A(A<LTHR)=0; A(1:n+1:end)=0; G=graph(A);
f0=figure('visible','off'); pl=plot(G,'Layout','force','WeightEffect','inverse','Iterations',300);
XY=[pl.XData; pl.YData]; close(f0);

% ---- significance ----
[sigC, pC] = coupling_sig(Fc, sid, cfg.nperm, cfg.fdr, cfg.correct);        % KfxKf
[sigP, pP] = presence_sig(Fz, gi, Pdev, cfg.nperm, cfg.fdr, cfg.correct);   % KfxnG
mask = false(n);
mask(1:Kf,1:Kf)=sigC; mask(1:Kf,Kf+1:end)=sigP; mask(Kf+1:end,1:Kf)=sigP';
dff=nnz(mask(1:Kf,1:Kf) & abs(Sw(1:Kf,1:Kf))>=THR & triu(true(Kf),1));
dfa=nnz(mask(1:Kf,Kf+1:end) & abs(Sw(1:Kf,Kf+1:end))>=THR);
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
     'IC-IC edges: coupling','   red = +, blue = -', '', ...
     'IC-arm edges: distinctive','expression vs mean arm','   red = above, blue = below'}, ...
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
save_stats(table(featS(fi(:)), clsS(gj(:)), nSub(gj(:)), ...
    Pres(:), Pdev(:), Pscl(:), pP(:), sigP(:), sigP(:) & abs(Pscl(:))>=THR, ...
    'VariableNames',{'Feature','Class','nSubj','meanZ','deviation','weight','p','sig','shown'}), ...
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
