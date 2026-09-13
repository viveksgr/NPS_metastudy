%% RUN_ALL  Master driver for the analgesia-geometry analyses.
% Reproduces every result and figure from a single entry point. Run from the
% repo root; `setup` puts common_functions/ and data/ on the path and creates
% outputs/. Figures/CSVs are written to outputs/.
%
% The heavy library functions live in common_functions/ (run_test0, run_test1,
% run_test2, run_readout, run_mixture_withinsubj, and the plot* helpers). This
% script orchestrates them, reuses expensive results, and inlines the smaller
% statistical analyses (predisposition, pain-modeling, the "dream" test, etc.).
%
% Runtime: ~15-30 min at full resolution. Set FAST=true for a ~2-3 min pass
% with reduced permutation/bootstrap counts (p-values coarser, effects same).

clearvars -except FAST; clc;
setup;
S = load('datamat.mat'); T = S.tbl2; cl_mat = S.cl_mat;
GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
% C3 = {'C31','C32','C33'};                       % primary neural coordinates
% C5 = {'C1','C2','C3','C4','C5','NPS','SIIPS'};         % + interpretable pain signatures
C5 = T.Properties.VariableNames(14:end-1); % acquires 9 ICs and removes IC10
% C5{end+1}= 'NPS';
% C5{end+1}= 'SIIPS';

if ~exist('FAST','var'), FAST = false; end   % <- set true for a quick pass
if FAST, NP=100; NB=100; NPmix=500; NPt1=200;
else,    NP=500; NB=1000; NPmix=5000; NPt1=2000; end

fprintf('\n############ RUN_ALL  (FAST=%d) ############\n', FAST);


%% ===================================================================
%% BASIC DECODING - plain (non-stratified) LDA decode of intervention group
%% from the neural coords. One decoder over the whole sample; grey bar = overall
%% accuracy, coloured bars = per-intervention recall, faded dots = per-subject
%% correct/incorrect. LOSO is the honest pass (single-study groups drop out ->
%% NaN bars, since study==intervention); random CV is the ceiling.
%% ===================================================================
Rdec_loso = run_decode_study('MODE','loso','COORDS',C5);
plotDecodeByGroup(Rdec_loso, cl_mat, 'Basic decode - leave-one-study-out');
exportgraphics(gcf,nps_path('outputs/fig_decode_bygroup_loso.png'),'Resolution',200);

Rdec_cv = run_decode_study('MODE','cv','COORDS',C5);
plotDecodeByGroup(Rdec_cv, cl_mat, 'Basic decode - random CV (ceiling)');
exportgraphics(gcf,nps_path('outputs/fig_decode_bygroup_cv.png'),'Resolution',200);

% Confusion matrices (rows=true, cols=predicted; diagonal = recall).
plotDecodeConfusion(Rdec_loso, 'Decode confusion - leave-one-study-out','Cmap','sky');
exportgraphics(gcf,nps_path('outputs/fig_decode_confusion_loso.png'),'Resolution',200);
plotDecodeConfusion(Rdec_cv,   'Decode confusion - random CV','Cmap','sky');
exportgraphics(gcf,nps_path('outputs/fig_decode_confusion_cv.png'),'Resolution',200);

decode_table = @(R) table(['Overall';R.GRP(:)], ...
    [R.OverallMean;R.AccMean], [R.OverallSE;R.AccSE], ...
    [numel(R.studyOverall);cellfun(@numel,R.studyByGroup(:))], ...
    [R.OverallAcc;R.Acc], [sum(R.scored);R.Nrec], ...
    'VariableNames',{'Group','StudyMean','StudySE','nStudies','PooledAcc','Nscored'});
writetable(decode_table(Rdec_loso), nps_path('outputs/decode_bygroup_loso.csv'));
writetable(decode_table(Rdec_cv),   nps_path('outputs/decode_bygroup_cv.csv'));

%% ===================================================================
%% BASELINE (OLD dataset) - predisposition reproduction, both intervention
%% sides. The current datamat's within-study row order is NOT subject-aligned
%% for the Remifentanil crossovers, so their index-paired predisposition flips
%% negative (an artifact). datamat_old2.mat still has valid pairing and gives
%% the all-positive result (pooled r~+0.36, p<.001). Kept as a known-good
%% reference until the subject-ID / row-alignment fix lands. Uses the old
%% coordinate set {C1,C2,C3,NPS,SIIPS} (old data has no C4).
%% ===================================================================
OLD_MAT = 'datamat.mat';
if exist(OLD_MAT,'file')
    Cold  = C5;
    So    = load(OLD_MAT); clOld = So.cl_mat;
    RcOld = run_mixture_withinsubj('MAT',OLD_MAT,'COORDS',Cold,'N_PERM',NPmix);
    plotPredispositionBoth(RcOld, clOld, GRP, ...
        'Predisposition (OLD data, 3 studies, both interventions)');
    exportgraphics(gcf,nps_path('outputs/fig_predisposition_old3_both.png'),'Resolution',200);
else
    fprintf('[skip] %s not found; old-dataset predisposition baseline not run.\n', OLD_MAT);
end
%% ===================================================================
%% TEST 0 - model-free degeneracy: is intervention decodable when subjects
%% are matched on ACTUAL relief? Ceiling (random CV) vs honest LOSO vs the
%% de-confounded within-study version (studies 5/7/9).
%% ===================================================================
% One decode per mode -> two figures each: bin-by-bin balanced accuracy and
% per-intervention recall. Study-level bars (mean over held-out studies) with
% SEM error bars, per-study dots, and a dashed chance line. Uniform priors.
modeTags = struct('loso','leave-one-study-out','cv','random CV (ceiling pass)');
for md = {'cv'}
    mode = md{1}; tag = modeTags.(mode);
    Rt0 = run_test0_decode('MODE',mode,'COORDS',C5,'N_PERM',NP);

    plotTest0Bars(Rt0, sprintf('Test 0 by band - %s',tag));
    exportgraphics(gcf,nps_path(sprintf('outputs/fig_test0_byband_%s.png',mode)),'Resolution',200);

    plotTest0ByGroup(Rt0.byGroup, cl_mat, sprintf('Test 0 by group - %s',tag));
    exportgraphics(gcf,nps_path(sprintf('outputs/fig_test0_bygroup_%s.png',mode)),'Resolution',200);

    writetable(removevars(Rt0.byGroup,'StudyVals'), nps_path(sprintf('outputs/test0_bygroup_%s.csv',mode)));
end

%% ===================================================================
%% RSA - model-free neural structure check BEFORE any readout/null split.
%% 8x8 split-half RDM (matched-N subsample so the diagonal is a real
%% within-group noise floor). Tests between-group > within-group distance,
%% i.e. do interventions sit in distinct neural locations at all.
%% ===================================================================
Rrsa = run_rsa('COORDS',C5,'N_SPLIT',max(200,NP),'N_PERM',NP);
plotRSA(Rrsa,'Neural RDM across interventions (C5)');
exportgraphics(gcf,nps_path('outputs/fig_rsa_rdm.png'),'Resolution',200);
writetable(array2table(Rrsa.RDM,'RowNames',Rrsa.GRP,'VariableNames',Rrsa.GRP), ...
    nps_path('outputs/rsa_rdm.csv'),'WriteRowNames',true);

%% ===================================================================
%% STEP A - the readout map w (within-study neural->relief slope, study
%% random intercept). Low-rank, universal across studies; a is ~NPS-like.
%% ===================================================================
% run_readout('COORDS',C3);
% run_readout('COORDS',{'NPS','SIIPS'});
run_readout('COORDS',C5);

% Readout weights per dimension with cluster-bootstrap (over studies) CIs.
% "Is the readout just NPS?" - the joint NPS weight is ~0 (collinearity), but
% the axis aligns ~0.8 with NPS and NPS-only recovers ~90%+ of the R2, so the
% figure annotates those functional numbers to prevent the naive misread.
Rw = run_readout_weights('COORDS',C5,'N_BOOT',NB);
plotReadoutWeights(Rw,'Readout weights: relief ~ coords (C5)');
exportgraphics(gcf,nps_path('outputs/fig_readout_weights.png'),'Resolution',200);

%% ===================================================================
%% TEST 1 - split between-intervention separation into on-readout-axis (a)
%% vs null-space (b). Soft claim (b real) holds; hard claim (b enriched per
%% dimension) fails. Figures: overall a-vs-b, and per intervention.
%% ===================================================================
Rt1 = run_test1('MODE','all','COORDS',C5,'N_PERM',NPt1,'N_BOOT',NB);
plotTest1AB(Rt1, cl_mat, 'Test 1 - on-axis vs null-space separation (all pairs)');
exportgraphics(gcf,nps_path('outputs/fig_test1_ab_overall.png'),'Resolution',200);
plotTest1AB(Rt1, cl_mat, 'Test 1 - separation split by intervention','byGroup',true);
exportgraphics(gcf,nps_path('outputs/fig_test1_ab_bygroup.png'),'Resolution',200);

%% ===================================================================
%% TEST 2 - decode intervention from full z, readout axis alone, null space
%% alone, with random-projection controls (null ~ random subspace of same
%% dim). Run for 3D and 5D coordinate sets.
%% ===================================================================
% Random CV is the main pass (readout axis carries intervention info, but
% that separation is between-study analgesia -> LOSO is the confound control).
t2modes = struct('loso','LOSO','cv','random CV');
for cs = {C5}
    COORDS = cs{1}; tag = sprintf('c%d',numel(COORDS));
    for md = {'cv','loso'}
        mode = md{1};
        R2 = run_test2('MODE',mode,'COORDS',COORDS,'N_PERM',NP,'N_BOOT',NB);
        save(nps_path(sprintf('outputs/test2_R_%s_%s.mat',mode,tag)),'R2');
        plotTest2Acc(R2, cl_mat, sprintf('Test 2 - decoding by subspace (%s) [%s]',t2modes.(mode),tag));
        exportgraphics(gcf,nps_path(sprintf('outputs/fig_test2_acc_overall_%s_%s.png',mode,tag)),'Resolution',200);
    end
end

%% ===================================================================
%% CROSSOVER within-subject validation (studies 5/7/9). Model trained on the
%% other studies; both arms of each subject projected (same person, same
%% scanner). Returns responsiveness, switch-vector split, and per-subject
%% loadings used by the predisposition/dream analyses below. 5D space.
%% ===================================================================
Rc = run_mixture_withinsubj('COORDS',C5,'N_PERM',NPmix);
nS = numel(Rc);
bcol = zeros(nS,3); for i=1:nS, bcol(i,:)=cl_mat(strcmp(GRP,Rc(i).B),:); end

% -- Figure: paired on-target shift (loading follows the current arm) --
figure('Position',[50 50 300*nS 300]);
for i=1:nS
    subplot(1,nS,i); hold on; d=Rc(i).diagv; o=Rc(i).offv;
    for k=1:Rc(i).n
        col=[.7 .7 .7]; if d(k)<o(k), col=[.93 .6 .6]; end
        plot([1 2],[d(k) o(k)],'-','Color',col,'LineWidth',.6);
    end
    plot([1 2],[mean(d) mean(o)],'-','Color',bcol(i,:),'LineWidth',3);
    plot(1,mean(d),'o','MarkerFaceColor',bcol(i,:),'MarkerEdgeColor','k','MarkerSize',9);
    plot(2,mean(o),'o','MarkerFaceColor','w','MarkerEdgeColor',bcol(i,:),'LineWidth',1.5,'MarkerSize',9);
    set(gca,'XTick',[1 2],'XTickLabel',{'current arm','other arm'},'XTickLabelRotation',20);
    xlim([.7 2.3]); ylabel('mixture loading');
    title(sprintf('study %s: %s/%s\nacc=%.2f p=%.1e',Rc(i).study,Rc(i).A,Rc(i).B,Rc(i).accR,Rc(i).pR),'Interpreter','none','FontSize',9);
    box off;
end
sgtitle('Paired on-target shift (5D): loading follows the current arm','FontWeight','bold');
exportgraphics(gcf,nps_path('outputs/fig_mix_paired.png'),'Resolution',200);

% -- Figure: trait stability (whole-profile within-subject correlation) --
figure('Position',[50 50 520 420]); hold on; yline(0,'k:','LineWidth',1);
for i=1:nS
    y=Rc(i).trr; y=y(~isnan(y)); x=i+(rand(numel(y),1)-.5)*.34;
    scatter(x,y,30,bcol(i,:),'filled','MarkerFaceAlpha',.65,'MarkerEdgeColor','k');
    plot([i-.3 i+.3],[mean(y) mean(y)],'-','Color',bcol(i,:),'LineWidth',4);
    text(i,1.20,sprintf('%s/%s\nr=%+.2f',Rc(i).A,Rc(i).B,Rc(i).traitr),'HorizontalAlignment','center','FontWeight','bold','Color',bcol(i,:)*.75,'FontSize',9);
end
set(gca,'XTick',1:nS,'XTickLabel',arrayfun(@(r)sprintf('study %s',r.study),Rc,'UniformOutput',false));
xlim([.4 nS+.6]); ylim([-1.05 1.42]); ylabel('within-subject profile correlation (arm A vs B)');
title('Trait stability (whole-profile; note: mostly shared study shape)','FontSize',9,'FontWeight','normal'); box off;
exportgraphics(gcf,nps_path('outputs/fig_mix_trait.png'),'Resolution',200);

% -- Figure: predisposition scatter (off-arm vs on-arm loading, class A) --
figure('Position',[50 50 330*nS 320]);
for i=1:nS
    x=Rc(i).pBA; y=Rc(i).pAA; [r,p]=corr(x,y); col=cl_mat(strcmp(GRP,Rc(i).A),:);
    subplot(1,nS,i); hold on;
    scatter(x,y,44,col,'filled','MarkerFaceAlpha',.7,'MarkerEdgeColor','k');
    b=polyfit(x,y,1); xx=linspace(min(x),max(x),50); plot(xx,polyval(b,xx),'-','Color',col*.7,'LineWidth',2.5);
    st=''; if p<.001,st='***';elseif p<.01,st='**';elseif p<.05,st='*';end
    xlabel(sprintf('off-arm P(%s|other)',Rc(i).A),'Interpreter','none');
    ylabel(sprintf('on-arm P(%s|%s)',Rc(i).A,Rc(i).A),'Interpreter','none');
    title(sprintf('study %s: %s\nr=%+.2f %s (p=%.3f)',Rc(i).study,Rc(i).A,r,st,p),'Interpreter','none','FontSize',9);
    axis square; box off; grid on;
end
sgtitle('Predisposition: off-arm loading vs real on-arm loading','FontWeight','bold');
exportgraphics(gcf,nps_path('outputs/fig_disposition.png'),'Resolution',200);

%% ===================================================================
%% PREDISPOSITION stats - does off-arm loading predict real on-arm loading?
%% Per study (Fisher CI) + fixed-effect pool. Only study 7 individually sig.
%% ===================================================================
fprintf('\n===== PREDISPOSITION (neural, class A) =====\n');
zz=[]; ww=[];
for i=1:nS
    x=Rc(i).pBA; y=Rc(i).pAA; n=Rc(i).n; [r,p]=corr(x,y);
    z=atanh(r); se=1/sqrt(n-3); ci=tanh([z-1.96*se z+1.96*se]);
    fprintf('  study %s (n=%d): r=%+.2f [%+.2f,%+.2f] p=%.4f\n',Rc(i).study,n,r,ci(1),ci(2),p);
    zz(end+1)=z; ww(end+1)=n-3;
end
zb=sum(zz.*ww)/sum(ww); se=1/sqrt(sum(ww));
fprintf('  pooled (fixed-effect): r=%+.2f [%+.2f,%+.2f] p=%.4f  (study 7 dominates)\n', ...
    tanh(zb),tanh(zb-1.96*se),tanh(zb+1.96*se),2*(1-normcdf(abs(zb/se))));

%% ===================================================================
%% POOLED predisposition + per-dimension trait (n=106). Naive pooling is
%% diluted; study-centered / mixed-model recover the effect.
%% ===================================================================
fprintf('\n===== POOLED predisposition & per-dimension trait =====\n');
x=[];y=[];xz=[];yz=[];st=[];subj=[];uid=0;
for i=1:nS
  n=Rc(i).n;
  for d=1:2
    if d==1, off=Rc(i).pBA; on=Rc(i).pAA; else, off=Rc(i).pAB; on=Rc(i).pBB; end
    x=[x;off]; y=[y;on]; xz=[xz;zscore(off)]; yz=[yz;zscore(on)];
    st=[st;i*ones(n,1)]; subj=[subj;(uid+(1:n))'];
  end
  uid=uid+n;
end
% A-direction rows only (first n of each study's 2n stacked rows)
iA=false(numel(st),1); c=0; for i=1:nS, iA(c+1:c+Rc(i).n)=true; c=c+2*Rc(i).n; end
[rN,pN]=corr(x(iA),y(iA));
xc=x(iA);yc=y(iA);sA=st(iA); for i=1:nS,m=sA==i;xc(m)=xc(m)-mean(xc(m));yc(m)=yc(m)-mean(yc(m));end
[rC,pC]=corr(xc,yc);
lme=fitlme(table(yz,xz,categorical(subj),'VariableNames',{'on','off','subj'}),'on ~ off + (1|subj)');
fprintf('  predisposition: naive r=%+.2f (p=%.3f) | study-centered r=%+.2f (p=%.3f) | mixed slope=%+.2f (p=%.1e)\n', ...
    rN,pN,rC,pC,lme.Coefficients.Estimate(2),lme.Coefficients.pValue(2));
% per-dimension trait (study-mean removed) within vs between
dWP=[];dPD=[];
for i=1:nS
  PA=Rc(i).PA;PB=Rc(i).PB;n=Rc(i).n;mA=mean(PA,1);mB=mean(PB,1);
  for k=1:n
    bt=zeros(n-1,1);btd=zeros(n-1,1);cc=0;
    for j=1:n, if j~=k, cc=cc+1; bt(cc)=corr(PA(k,:)',PB(j,:)'); btd(cc)=corr((PA(k,:)-mA)',(PB(j,:)-mB)'); end, end
    dWP(end+1,1)=corr(PA(k,:)',PB(k,:)')-mean(bt);
    dPD(end+1,1)=corr((PA(k,:)-mA)',(PB(k,:)-mB)')-mean(btd);
  end
end
[~,pw]=ttest(dWP);[~,pd]=ttest(dPD);
fprintf('  trait within-minus-between: whole-profile=%+.3f (p=%.3f) | per-dimension=%+.3f (p=%.1e)\n', ...
    mean(dWP,'omitnan'),pw,mean(dPD,'omitnan'),pd);



%% ===================================================================
%% PAIN MODELING - does the mixture (8 posteriors) predict relief better than
%% the real arm label or the 1-D readout? (LOSO). Answer: ~tied, all weak;
%% mixture does NOT beat the readout axis.
%% ===================================================================
fprintf('\n===== PAIN MODELING (LOSO predict relief, 5D) =====\n');
% This section and the NPS comparison below both model relief, so they run on
% Tb, the arms that have ratings. T itself keeps all arms for the neural
% sections above -- fitcdiscr and the LOSO folds here would not skip NaN rows.
[~, Tb] = has_behavior(T);
fprintf('  (relief models use %d of %d rows, %d studies)\n', ...
    height(Tb), height(T), numel(unique(Tb.StudyID)));
relief=analgesia_from_table(Tb); D=Tb{:,GRP};[~,gi]=max(D,[],2); g=categorical(gi,1:8,GRP);
sid=categorical(Tb.StudyID); X=Tb{:,C5}; N=height(Tb); us=categories(removecats(sid));
pA=nan(N,1);pB=nan(N,1);pC=nan(N,1);
for s=1:numel(us)
    te=sid==us{s}; tr=~te;
    mu=mean(X(tr,:));sg=std(X(tr,:));sg(sg==0)=1; Xtr=(X(tr,:)-mu)./sg;Xte=(X(te,:)-mu)./sg;
    Wm=inv_sqrtm(resid_cov(Xtr,g(tr),sid(tr))); Ztr=Xtr*Wm; Zte=Xte*Wm;
    what=fit_readout(Ztr,relief(tr),sid(tr),C5);
    mdl=fitcdiscr(Ztr,removecats(g(tr)),'DiscrimType','pseudoLinear','Prior','uniform');
    [~,PoTr]=predict(mdl,Ztr);[~,PoTe]=predict(mdl,Zte);
    for i=find(te)', pA(i)=mean(relief(tr & g==g(i))); end
    bB=[ones(sum(tr),1) PoTr]\relief(tr); pB(te)=[ones(sum(te),1) PoTe]*bB;
    aTr=Ztr*what;aTe=Zte*what; bC=[ones(sum(tr),1) aTr]\relief(tr); pC(te)=[ones(sum(te),1) aTe]*bC;
end
r2=@(p)1-sum((relief-p).^2,'omitnan')/sum((relief-mean(relief)).^2);
fprintf('  label  r=%+.3f R2=%.3f | mixture-8 r=%+.3f R2=%.3f | readout-a r=%+.3f R2=%.3f\n', ...
    corr(pA,relief),r2(pA),corr(pB,relief),r2(pB),corr(pC,relief),r2(pC));

%% ===================================================================
%% THE DREAM + one-shot - from a subject's state in one arm, predict RELIEF
%% under the OTHER arm. NULL (not underpowered). Relief-as-trait is study-7
%% only; neural adds nothing beyond observed behavior.
%% ===================================================================
fprintf('\n===== THE DREAM (cross-arm neural -> other-arm relief) =====\n');
pr=[];tg=[];st2=[];sj=[];u2=0;
for i=1:nS
    n=Rc(i).n;
    pr=[pr;Rc(i).pAB];tg=[tg;Rc(i).rB];st2=[st2;i*ones(n,1)];sj=[sj;(u2+(1:n))'];
    pr=[pr;Rc(i).pBA];tg=[tg;Rc(i).rA];st2=[st2;i*ones(n,1)];sj=[sj;(u2+(1:n))'];
    u2=u2+n;
end
prz=pr;tgz=tg; for i=1:nS,m=st2==i;prz(m)=zscore(pr(m));tgz(m)=zscore(tg(m));end
ld=fitlme(table(tgz,prz,categorical(sj),'VariableNames',{'relief','loading','subj'}),'relief ~ loading + (1|subj)');
ci=coefCI(ld);
fprintf('  mixed model slope=%+.2f [%+.2f,%+.2f] p=%.2f  -> NULL\n',ld.Coefficients.Estimate(2),ci(2,1),ci(2,2),ld.Coefficients.pValue(2));
rA=[];rB=[];sr=[]; for i=1:nS,rA=[rA;Rc(i).rA];rB=[rB;Rc(i).rB];sr=[sr;i*ones(Rc(i).n,1)];end
a=rA;b=rB;for i=1:nS,m=sr==i;a(m)=a(m)-mean(a(m));b(m)=b(m)-mean(b(m));end
[rtr,ptr]=corr(a,b);
fprintf('  relief-as-trait corr(rA,rB) study-centered r=%+.2f (p=%.3f; studies disagree -> distrust)\n',rtr,ptr);

%% ===================================================================
%% NPS COMPARISON - is the map just NPS? Point 1 (relief axis a) ~ NPS; the
%% multivariate map adds modest off-NPS content (see run_test0_loso / crossover
%% with COORDS={'NPS'} for the decoding comparison).
%% ===================================================================
fprintf('\n===== IS THE MAP JUST NPS? corr(a,NPS) & readout R2 =====\n');
NPSz=zscore(Tb.NPS);
for cs={{'NPS'},{'NPS','SIIPS'},C3,C5}
    Cc=cs{1}; [a2,R2v]=readout_a(Tb,Cc,relief,sid);
    fprintf('  %-22s corr(a,NPS)=%+.2f  R2=%.3f\n',strjoin(Cc,','),corr(a2,NPSz),R2v);
end

fprintf('\n############ DONE - figures & CSVs in outputs/ ############\n');

%% =================== local helpers ===================
function Sig = resid_cov(X,g,sid)
    g=removecats(categorical(g)); sid=removecats(categorical(sid)); Rz=X;
    cid=strcat(string(g),'_',string(sid)); u=unique(cid);
    for i=1:numel(u), m=cid==u(i); if sum(m)>1, Rz(m,:)=X(m,:)-mean(X(m,:)); else, Rz(m,:)=0; end, end
    Sig=cov(Rz)+1e-8*eye(size(X,2));
end
function Wm = inv_sqrtm(Sig)
    [V,Dg]=eig((Sig+Sig')/2); Wm=V*diag(1./sqrt(max(diag(Dg),1e-10)))*V';
end
function what = fit_readout(Z,y,sid,C)
    W=table(); W.relief=y; W.StudyID=removecats(categorical(sid));
    for j=1:size(Z,2), W.(C{j})=Z(:,j); end
    lme=fitlme(W,sprintf('relief ~ %s + (1|StudyID)',strjoin(C,' + ')));
    fe=lme.Coefficients; w=zeros(size(Z,2),1);
    for j=1:size(Z,2), w(j)=fe.Estimate(strcmp(fe.Name,C{j})); end
    what=w/norm(w);
end
function [a,r2] = readout_a(T,C,relief,sid)
    Z=zscore(T{:,C}); W=table(); W.relief=relief; W.StudyID=sid;
    for j=1:numel(C), W.(C{j})=Z(:,j); end
    lme=fitlme(W,sprintf('relief ~ %s + (1|StudyID)',strjoin(C,' + ')));
    fe=lme.Coefficients; w=zeros(numel(C),1);
    for j=1:numel(C), w(j)=fe.Estimate(strcmp(fe.Name,C{j})); end
    a=Z*(w/norm(w)); r2=lme.Rsquared.Ordinary;
end
