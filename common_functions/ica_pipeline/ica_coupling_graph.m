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
% MINIS (below): one per intervention. An edge is drawn only if that arm's
% coupling for it is SIGNIFICANTLY different from the across-arm mean
% (permutation test: subject class labels shuffled; BH-FDR per mini).
% red = significant increase, blue = significant decrease vs the mean.
% Node color still encodes each arm's IC/signature expression vs grand mean.
%
% Study-centering the loadings removes between-study offsets so coupling is
% within-study. NOTE: because arms are largely study-specific, a "significant"
% mini edge partly reflects the study composition of that arm, not intervention
% alone (the subject-label null mixes studies).
%
% Name-value options:
%   'thr'         |value| threshold for DISPLAY only (default 0.10); layout comes
%                 from all significant edges, so thr prunes without moving nodes.
%                 Backbone: significant edges with |value|>=thr. Minis: edges with
%                 |Dev|>=thr, drawn solid if significant, dashed if not.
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
[sigB, pB] = backbone_sig(ICcX, sid, cfg.nperm, cfg.fdr, cfg.correct); % KlayxKlay logical + p
Cg_all = zeros(Klay,Klay,8); for g=1:8, Cg_all(:,:,g)=corr(ICcX(gi==g,:)); end
Cbar = mean(Cg_all,3);
[sigDev, Dev, pDev] = mini_sig(ICcX, gi, Cbar, cfg.nperm, cfg.fdr, cfg.correct);% per-group logical + deviations + p
fprintf('backbone edges shown (sig & |r|>=%.2f): %d/%d\n', cfg.thr, nnz(triu(sigB & abs(Colay)>=cfg.thr,1)), Klay*(Klay-1)/2);

% ---- layout: positions from ALL significant coupling edges (independent of the
% display threshold thr, so changing thr prunes edges without moving nodes) ----
A=abs(Colay).*sigB; A(1:Klay+1:end)=0; G=graph(A);
f0=figure('visible','off'); pl=plot(G,'Layout','force','WeightEffect','inverse','Iterations',200);
XY=[pl.XData; pl.YData]; close(f0);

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

if cfg.correct, sigline=sprintf('edges: BH-FDR q<%g, %d perms', cfg.fdr, cfg.nperm);
else,           sigline=sprintf('edges: raw p<%g (uncorr), %d perms', cfg.fdr, cfg.nperm); end
annotation('textbox',[0.775 0.49 0.215 0.17],'String', ...
    {sigline, ...
     sprintf('shown if |value| >= %.2f', cfg.thr), ...
     'backbone: significant coupling', '   red = +, blue = -', ...
     'minis: change vs mean (solid=sig,', '   dashed=n.s.); red +, blue -', ...
     'mini nodes: IC/signature expression', sprintf('   vs grand mean (\\pm%.2f)',pmax)}, ...
    'EdgeColor','none','FontSize',8,'FontWeight','bold','Interpreter','tex');

for g=1:8
    m=gi==g; r=ceil(g/4); c=mod(g-1,4);
    axes('Position',[0.03+c*0.245, 0.27-(r-1)*0.25, 0.225, 0.225]); hold on;
    drawEdgesSigDash(XY,Dev(:,:,g),sigDev(:,:,g),cfg.thr); drawNodes(XY,Pres(:,g),cmap,scp,Klay,[],sqmask);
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
function drawEdgesSigDash(XY,C,sig,thr)
    % above thr: solid if significant, dashed (fainter/thinner) if not; hide < thr
    K=size(C,1); vals=abs(C(triu(true(K),1) & abs(C)>=thr)); mx=max([vals;eps]);
    for i=1:K, for j=i+1:K
        w=abs(C(i,j)); if w<thr, continue; end
        a=0.30+0.70*w/mx; lw=0.8+4.2*w/mx;
        if C(i,j)>0, col=[.85 .15 .15]; else, col=[.15 .3 .85]; end
        if sig(i,j), st='-'; else, st='--'; a=0.55*a; lw=0.8*lw; end
        h=plot(XY(1,[i j]),XY(2,[i j]),st,'LineWidth',lw,'Color',col); h.Color(4)=a;
    end, end
end
function drawNodesWhite(XY,K,lab,sq)
    if nargin<4||isempty(sq), sq=false(1,K); end
    for k=1:K
        mk='o'; ms=10; if sq(k), mk='s'; ms=12; end
        plot(XY(1,k),XY(2,k),mk,'MarkerSize',ms,'MarkerFaceColor','w','MarkerEdgeColor','k','LineWidth',0.9);
        if ~isempty(lab), text(XY(1,k),XY(2,k),[' ' lab{k}],'FontSize',8,'FontWeight','bold','Interpreter','none'); end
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
