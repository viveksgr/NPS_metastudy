function res = ica_reliability_bar(datamat_path, basis, varargin)
% ICA_RELIABILITY_BAR  Grouped-bar figure of within-study vs between-study
% split-half reliability for every IC. Both are leakage-free labeled split-half
% |spatial corr| (ICA re-run on each half, matched to the delivered maps):
%   within-study  : subjects split into two halves, STRATIFIED by study (same
%                   studies in both halves) -> does the IC replicate across people
%   between-study : the STUDIES are split into two halves (different studies in
%                   each) -> does the IC replicate across independent studies
% A component that is within-study reliable but between-study weak is study-
% specific; one high on both is a genuinely reproducible pathway.
%
%   ica_reliability_bar('data/datamat_ica/datamat.mat','roi')
%
% Writes the figure (png/fig/pdf via save_fig) and
% outputs/ica_reliability_bar_<basis>.csv.
%
% Options: 'nRep'(15), 'seed'(7), 'names', 'contrast_cells', 'out',
% 'Coverage'(95; 0 = unrestricted), 'MinFrac'(0.5).

p = inputParser;
addParameter(p,'nRep',15); addParameter(p,'seed',7);
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'out',nps_path('outputs/fig_ica_reliability_bar.png'));
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed); isvox = strcmpi(basis,'voxel');

M = load(datamat_path,'ica_maps'); ref = M.ica_maps; K = size(ref,1);
if isvox
    S=load(cfg.contrast_cells,'data_cell2','StudyID'); SID=S.StudyID; d2=S.data_cell2;
    ni=cellfun(@(o)size(o.dat,2),d2(:)); nvox=size(d2{1}.dat,1); N=sum(ni); vi=d2{1}.volInfo;
    X=zeros(N,nvox); c=0; for i=1:numel(d2), k=ni(i); X(c+1:c+k,:)=d2{i}.dat'; c=c+k; end; clear d2
    if cfg.Coverage>0, X = X(:, nps_coverage_mask(vi,'Coverage',cfg.Coverage)); end
else
    S=load(ica_roi_cells(cfg.contrast_cells,'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac),'contrastCells','StudyID'); SID=S.StudyID; CC=S.contrastCells;
    ni=cellfun(@(x)size(x,1),CC(:)); N=sum(ni); X=cat(1,CC{:});
end
sid=repelem(SID(:),ni); studies=unique(sid); nS=numel(studies);

Vw=nan(cfg.nRep,K); Vb=nan(cfg.nRep,K);
for r=1:cfg.nRep
    % within-study: split subjects, stratified by study
    h1=false(N,1);
    for s=studies', idx=find(sid==s); pp=randperm(numel(idx)); h1(idx(pp(1:round(numel(idx)/2))))=true; end
    Vw(r,:)=rel_pair(X,h1,ref,K);
    % between-study: split the studies into two disjoint halves
    ps=studies(randperm(nS)); hs=ismember(sid, ps(1:round(nS/2)));
    Vb(r,:)=rel_pair(X,hs,ref,K);
end
within=mean(Vw,1,'omitnan')'; between=mean(Vb,1,'omitnan')';
sew=std(Vw,0,1,'omitnan')'; seb=std(Vb,0,1,'omitnan')';
res=struct('within',within,'between',between,'sd_within',sew,'sd_between',seb);

fprintf('\n== IC split-half reliability: within vs between study (%s) ==\n', basis);
fprintf('%4s %10s %12s\n','IC','within','between');
for k=1:K, fprintf('IC%-2d %9.2f %12.2f\n',k,within(k),between(k)); end

lbl=arrayfun(@(k) tern(k<=numel(cfg.names)&&~isempty(cfg.names{k}), @()cfg.names{k}, @()sprintf('IC%d',k)), 1:K,'UniformOutput',false);
figure('Position',[50 50 1050 470],'Color','w'); ax=axes; hold(ax,'on');
hb=bar(ax,1:K,[within between],'grouped'); hb(1).FaceColor=[.35 .55 .75]; hb(2).FaceColor=[.85 .55 .35];
errorbar(ax,hb(1).XEndPoints,within',sew','k','linestyle','none','LineWidth',0.7);
errorbar(ax,hb(2).XEndPoints,between',seb','k','linestyle','none','LineWidth',0.7);
set(ax,'XTick',1:K,'XTickLabel',lbl,'FontSize',10,'XTickLabelRotation',30,'TickLabelInterpreter','none');
ylabel(ax,'split-half reliability  (|spatial corr|)'); ylim(ax,[0 1]); xlim(ax,[0.3 K+0.7]);
legend(hb,{'within-study','between-study'},'Location','southwest','FontSize',10);
title(ax,sprintf('IC reliability: within- vs between-study split-half (%s, %d reps)',basis,cfg.nRep),'FontSize',12,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);

save_stats(table((1:K)', string(lbl(:)), within, sew, between, seb, ...
    'VariableNames',{'IC','Label','within','sd_within','between','sd_between'}), ...
    sprintf('outputs/ica_reliability_bar_%s.csv', basis));
end

% ================= helpers =================
function v = rel_pair(X,mask,ref,K)
    v=nan(1,K); mA=ica_maps_f(X(mask,:),K); mB=ica_maps_f(X(~mask,:),K);
    if isempty(mA)||isempty(mB), return; end
    ai=assign_ref(ref,mA); bi=assign_ref(ref,mB);
    for k=1:K, if ai(k)>0&&bi(k)>0, v(k)=abs(corr(mA(ai(k),:)',mB(bi(k),:)')); end, end
end
function m = ica_maps_f(Xh,K)
    m=[];
    try
        ic=fastica(Xh,'numOfIC',K,'firstEig',1,'lastEig',K,'approach','symm', ...
            'g','tanh','verbose','off','maxNumIterations',400,'stabilization','on');
        if size(ic,1)==K, m=ic; end
    catch
    end
end
function idx = assign_ref(ref,m)
    K=size(ref,1); C=abs(corr(ref',m')); idx=zeros(K,1);
    for t=1:K
        [mx,ij]=max(C(:)); if ~isfinite(mx), break; end
        [i,j]=ind2sub(size(C),ij); idx(i)=j; C(i,:)=-inf; C(:,j)=-inf;
    end
end
function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
