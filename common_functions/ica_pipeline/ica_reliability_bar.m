function res = ica_reliability_bar(datamat_path, basis, varargin)
% ICA_RELIABILITY_BAR  Grouped-bar figure of split-half reliability per IC, at
% three granularities. All are leakage-free labeled split-half |spatial corr|:
% ICA is re-run on each half, the delivered maps are used ONLY to label which
% component in each half is "IC k", and the reported number is the correlation
% between the two INDEPENDENT halves -- never between a half and the full fit,
% which would be inflated because the full fit contains both halves.
%
%   within-study  : subjects split in two, STRATIFIED by study (the same
%                   studies appear in both halves) -> does the component
%                   replicate across PEOPLE? The optimistic bound.
%   between-arm   : the 43 ARMS split into two disjoint halves -> does it
%                   replicate across ACQUISITIONS? This is the unit every other
%                   analysis in the pipeline uses.
%   between-study : the 37 STUDIES split into two disjoint halves -> does it
%                   replicate across independent PAPERS? The conservative bound,
%                   and the one REL_THR applies to.
%
% A component high within-study but weak between-study is study-specific; one
% high on all three is a genuinely reproducible pathway. Between-arm and
% between-study are expected to be close here, because 34 of 37 studies
% contribute a single arm -- if they diverge, something is carried by the three
% multi-arm studies and is worth chasing.
%
% THIS IS RELIABILITY OF THE MAPS, NOT OF THE SCORES, and it has to be: the two
% halves contain DISJOINT subjects, so there are no common scores to correlate.
% The only space the halves share is the feature space. abs() is load-bearing --
% each half is an independent ICA fit with its own arbitrary signs.
%
% THE ERROR BARS ARE SD ACROSS THE nRep SPLITS, NOT A CONFIDENCE INTERVAL. They
% say how much the number moves depending on which split you happen to draw,
% which is the relevant instability for a decision made from it, but they are
% not an interval on a population parameter and should not be read as one.
%
%   ica_reliability_bar('data/datamat_ica/datamat.mat','roi')
%
% Writes the figure (png/fig/pdf via save_fig) and
% outputs/ica_reliability_bar_<basis>.csv.
%
% Options: 'nRep'(15), 'seed'(7), 'names', 'contrast_cells', 'out',
% 'Coverage'(95; 0 = unrestricted), 'MinFrac'(0.5), plus
%   'splits'  which granularities to draw, default {'within','arm','study'}
%   'order'   'contrast' (default) orders ICs by rContrast with a separator at
%             the sign change, matching ica_class_profiles / ica_icc_bars /
%             ica_score_similarity; 'ic' keeps IC order; 'value' sorts by the
%             between-study reliability. Display only.
%   'thr'     draw a dashed line at the selection threshold (default [] = none).
%             Pass REL_THR so the figure shows what was kept and what was not.

p = inputParser;
addParameter(p,'nRep',15); addParameter(p,'seed',7);
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'splits',{'within','arm','study'});
addParameter(p,'order','contrast',@(x)any(strcmpi(x,{'contrast','ic','value'})));
addParameter(p,'thr',[]);
addParameter(p,'plot',true,@islogical);   % false = compute and return, draw nothing
addParameter(p,'out',nps_path('outputs/fig_ica_reliability_bar.png'));
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed); isvox = strcmpi(basis,'voxel');

M = load(datamat_path,'ica_maps','ic_align'); ref = M.ica_maps; K = size(ref,1);
icAlign = nan(K,1);
if isfield(M,'ic_align') && numel(M.ic_align)==K, icAlign = M.ic_align(:); end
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
arm=repelem((1:numel(ni))',ni); nA=numel(ni);          % acquisition identity

Vw=nan(cfg.nRep,K); Va=nan(cfg.nRep,K); Vb=nan(cfg.nRep,K);
fprintf('splitting %d subjects / %d arms / %d studies, %d reps', N, nA, nS, cfg.nRep);
for r=1:cfg.nRep
    % within-study: split subjects, stratified by study (same studies both sides)
    h1=false(N,1);
    for s=studies', idx=find(sid==s); pp=randperm(numel(idx)); h1(idx(pp(1:round(numel(idx)/2))))=true; end
    Vw(r,:)=rel_pair(X,h1,ref,K);
    % between-arm: disjoint halves of the ARMS
    pa=randperm(nA); ha=ismember(arm, pa(1:round(nA/2)));
    Va(r,:)=rel_pair(X,ha,ref,K);
    % between-study: disjoint halves of the STUDIES
    ps=studies(randperm(nS)); hs=ismember(sid, ps(1:round(nS/2)));
    Vb(r,:)=rel_pair(X,hs,ref,K);
    fprintf('.');
end
fprintf(' done\n');
within=mean(Vw,1,'omitnan')';  sew=std(Vw,0,1,'omitnan')';
betweenArm=mean(Va,1,'omitnan')'; sea=std(Va,0,1,'omitnan')';
between=mean(Vb,1,'omitnan')';  seb=std(Vb,0,1,'omitnan')';
res=struct('within',within,'between',between,'betweenArm',betweenArm, ...
    'sd_within',sew,'sd_between',seb,'sd_betweenArm',sea,'nRep',cfg.nRep, ...
    'labels',{{}});

lbl=arrayfun(@(k) tern(k<=numel(cfg.names)&&~isempty(cfg.names{k}), @()cfg.names{k}, @()sprintf('IC%d',k)), 1:K,'UniformOutput',false);

res.labels = lbl;
fprintf('\n== IC split-half reliability (%s, %d reps; +- SD across splits) ==\n', basis, cfg.nRep);
fprintf('%-12s %16s %16s %16s\n','IC','within-study','between-arm','between-study');
for k=1:K
    fprintf('%-12s %8.2f +-%.2f %8.2f +-%.2f %8.2f +-%.2f\n', lbl{k}, ...
        within(k),sew(k), betweenArm(k),sea(k), between(k),seb(k));
end
fprintf(['\n   between-arm vs between-study: max |difference| = %.3f. They should be\n' ...
         '   close -- %d of %d studies contribute one arm -- so a large gap would mean\n' ...
         '   the multi-arm studies are carrying something.\n'], ...
    max(abs(betweenArm-between)), nS-(nA-nS), nS);
if ~isempty(cfg.thr)
    fprintf('   at REL_THR = %.2f the between-study rule keeps %d of %d components\n', ...
        cfg.thr, sum(between>=cfg.thr), K);
end
% ---- display order: same rule and separator as the other per-IC panels ----
switch lower(cfg.order)
    case 'contrast'
        if all(isnan(icAlign))
            warning('ica_reliability_bar:noAlign','no ic_align; keeping IC order');
            ord=(1:K)';
        else
            [~,ord]=sort(icAlign,'descend','MissingPlacement','last');
        end
    case 'value', [~,ord]=sort(between,'descend');
    otherwise,    ord=(1:K)';
end
ord=ord(:)'; nPos=sum(icAlign>0);
useSep = strcmpi(cfg.order,'contrast') && nPos>0 && nPos<K;

ALL = {'within','arm','study'};
NAME = {sprintf('within-study (stratified, %d studies)',nS), ...
        sprintf('between-arm (%d acquisitions)',nA), ...
        sprintf('between-study (%d papers)',nS)};
COL = {[.35 .5 .78], [.45 .70 .45], [.85 .55 .35]};
V   = {within, betweenArm, between};
E   = {sew, sea, seb};
sel = find(ismember(ALL, lower(cfg.splits)));
assert(~isempty(sel),'ica_reliability_bar: ''splits'' matched nothing');

if cfg.plot
figure('Position',[60 60 max(620, 84*K+220) 430],'Color','w');
ax=axes; hold(ax,'on');
hb=bar(ax,1:K,cell2mat(cellfun(@(v) v(ord), V(sel),'UniformOutput',false)),'grouped');
for i=1:numel(sel), hb(i).FaceColor=COL{sel(i)}; hb(i).EdgeColor='none'; end
for i=1:numel(sel)
    ei=E{sel(i)};
    errorbar(ax,hb(i).XEndPoints,V{sel(i)}(ord)',ei(ord)', ...
        'k','linestyle','none','LineWidth',0.7,'HandleVisibility','off');
end
if useSep
    xline(ax,nPos+0.5,'-','Color',[0.15 0.15 0.15],'LineWidth',1.6,'HandleVisibility','off');
end
if ~isempty(cfg.thr)
    yline(ax,cfg.thr,'--','Color',[0.25 0.25 0.25],'LineWidth',1.2, ...
        'Label',sprintf('REL\\_THR = %.2f',cfg.thr),'LabelHorizontalAlignment','left', ...
        'Interpreter','tex','HandleVisibility','off');
end
set(ax,'XTick',1:K,'XTickLabel',lbl(ord),'FontSize',9,'XTickLabelRotation',35, ...
    'TickLabelInterpreter','none');
ylabel(ax,'split-half reliability  (|spatial corr| between halves)','FontSize',9);
ylim(ax,[0 1.02]); xlim(ax,[0.4 K+0.6]);
grid(ax,'on'); ax.GridAlpha=0.12; ax.Layer='top';
legend(hb,NAME(sel),'Location','southwest','FontSize',8);
title(ax,{sprintf('IC map reliability: leakage-free split-half (%s, %d reps)',basis,cfg.nRep), ...
    'error bars = SD across splits, not a confidence interval'}, ...
    'FontSize',10,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);
end

row=nan(K,1); row(ord)=(1:K)';
save_stats(table((1:K)', string(lbl(:)), row, icAlign, ...
    within, sew, betweenArm, sea, between, seb, ...
    'VariableNames',{'IC','Label','displayCol','rContrast', ...
        'within','sd_within','betweenArm','sd_betweenArm','between','sd_between'}), ...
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
