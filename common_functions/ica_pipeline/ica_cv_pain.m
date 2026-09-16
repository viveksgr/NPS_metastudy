function res = ica_cv_pain(datamat_path, varargin)
% ICA_CV_PAIN  Cross-validated test of whether IC / network features predict
% subjective pain BEYOND NPS & SIIPS. Compares four nested models by out-of-
% sample R^2 (within-study), with all feature-engineering done inside the
% training fold so there is no leakage.
%
%   res = ica_cv_pain('data/datamat_ica/datamat.mat');
%
% Models (predictors, all study-centered on train, fit through the origin):
%   M0  baseline   : NPS + SIIPS
%   M1  + all ICs  : NPS + SIIPS + IC1..IC9 loadings
%   M2  + centrality: NPS + SIIPS + centrality-weighted IC composite
%   M3  + coupling  : NPS + SIIPS + coupling energy  L' A L
%
% Per fold: standardize on train; build the IC-IC coupling graph on train
% (study-centered corr, |.|>thr); eigenvector-centrality -> composite; signed
% coupling -> energy. Study-center outcome+predictors by TRAIN per-study means,
% apply to test, OLS through origin, pool test SSE/SST -> R^2. Repeated nrep x.
%
% Name-value options:
%   'drop'   ICs to exclude (default {'IC10'})
%   'thr'    |corr| threshold for the coupling graph (default 0.10)
%   'nfold'  CV folds (default 10)
%   'nrep'   CV repeats with reshuffled folds (default 20)
%   'seed'   base RNG seed (default 1)
%   'scheme' 'random' k-fold (default). 'loso' handled by ica_cv_pain_loso.
%   'out'    bar-chart stem (default outputs/fig_ica_cv_pain); save_fig writes
%            .png/.fig/.pdf, and the per-repeat R^2 goes to outputs/ica_cv_pain.csv
%
% Returns res with fields: R2 (nrep x 4), models, mean/sd, and the config.

p = inputParser;
addParameter(p,'drop',{'IC10'}); addParameter(p,'thr',0.10);
addParameter(p,'nfold',10); addParameter(p,'nrep',20); addParameter(p,'seed',1);
addParameter(p,'scheme','random'); addParameter(p,'out',nps_path('outputs/fig_ica_cv_pain.png'));
parse(p,varargin{:}); cfg = p.Results;
assert(strcmpi(cfg.scheme,'random'), 'scheme ''loso'' not implemented yet (random k-fold only).');

[IC, NPS, SIIPS, pain, sid] = load_ica_pain(datamat_path, cfg.drop);
n = numel(pain); uid = unique(sid); models = {'NPS+SIIPS','+all ICs','+centrality','+coupling energy'};
R2 = zeros(cfg.nrep,4);

for rep = 1:cfg.nrep
    rng(cfg.seed+rep); cvp = cvpartition(n,'KFold',cfg.nfold);
    sse = zeros(1,4); sst = 0;
    for f = 1:cfg.nfold
        tr = training(cvp,f); te = test(cvp,f);
        [Xtr,ytr,Xte,yte] = fold_features(IC,NPS,SIIPS,pain,sid,uid,tr,te,cfg.thr);
        sst = sst + sum(yte.^2);
        for mdl = 1:4
            X = Xtr{mdl}; b = X \ ytr;               % OLS through origin (study-centered)
            sse(mdl) = sse(mdl) + sum((yte - Xte{mdl}*b).^2);
        end
    end
    R2(rep,:) = 1 - sse./sst;
end

res.models = models; res.R2 = R2; res.mean = mean(R2,1); res.sd = std(R2,0,1); res.cfg = cfg;
fprintf('\n=== %d-fold random CV, %d repeats: out-of-sample within-study R^2 ===\n', cfg.nfold, cfg.nrep);
for mdl=1:4, fprintf('  %-16s  R2 = %+.4f  +/- %.4f\n', models{mdl}, res.mean(mdl), res.sd(mdl)); end
fprintf('  incremental vs baseline:  +ICs %+.4f | +cen %+.4f | +cpl %+.4f\n', ...
    res.mean(2)-res.mean(1), res.mean(3)-res.mean(1), res.mean(4)-res.mean(1));

cv_barplot(res, cfg.out);

% Per-repeat R^2, not just the mean: the spread across repeats is what says
% whether an increment is real, and the figure only shows it as an error bar.
[rep,mdl] = ndgrid(1:cfg.nrep, 1:4);
save_stats(table(rep(:), string(models(mdl(:)))', R2(:), ...
    R2(:)-repmat(R2(:,1),4,1), ...
    'VariableNames',{'rep','model','R2','R2_vs_baseline'}), ...
    'outputs/ica_cv_pain.csv');
end

% ------------------------------------------------------------------------
function [Xtr,ytr,Xte,yte] = fold_features(IC,NPS,SIIPS,pain,sid,uid,tr,te,thr)
% Build the four models' design matrices for one fold, all fit on train only.
mu = mean(IC(tr,:),1); sd = std(IC(tr,:),0,1);           % standardize IC on train
Ztr = (IC(tr,:)-mu)./sd;  Zte = (IC(te,:)-mu)./sd;

% coupling graph from train (study-centered loadings)
ICc = studycenter(Ztr, sid(tr), uid);
A = corr(ICc); Aabs = abs(A); K = size(A,1);
Aabs(Aabs<thr)=0; Aabs(1:K+1:end)=0;
ecen = centrality(graph(Aabs),'eigenvector');            % hubness weights
As = A; As(1:K+1:end)=0;                                 % signed coupling

projE_tr = Ztr*ecen;              projE_te = Zte*ecen;
q_tr = sum((Ztr*As).*Ztr,2);      q_te = sum((Zte*As).*Zte,2);

% standardize NPS/SIIPS using train mean/sd
Ntr=(NPS(tr)-mean(NPS(tr)))/std(NPS(tr)); Nte=(NPS(te)-mean(NPS(tr)))/std(NPS(tr));
Str=(SIIPS(tr)-mean(SIIPS(tr)))/std(SIIPS(tr)); Ste=(SIIPS(te)-mean(SIIPS(tr)))/std(SIIPS(tr));

% assemble, then study-center everything by TRAIN per-study means, fit thru origin
base_tr=[Ntr Str]; base_te=[Nte Ste];
raw_tr = {base_tr, [base_tr Ztr], [base_tr projE_tr], [base_tr q_tr]};
raw_te = {base_te, [base_te Zte], [base_te projE_te], [base_te q_te]};
Xtr=cell(1,4); Xte=cell(1,4);
for mdl=1:4
    [Xtr{mdl},cmeans] = studycenter(raw_tr{mdl}, sid(tr), uid);       % centered train
    Xte{mdl} = studycenter_apply(raw_te{mdl}, sid(te), uid, cmeans);  % centered test (train means)
end
[ytr,ymeans] = studycenter(pain(tr), sid(tr), uid);
yte = studycenter_apply(pain(te), sid(te), uid, ymeans);
end

% ------------------------------------------------------------------------
function [Xc, means] = studycenter(X, s, uid)
% subtract per-study column means; also return the means (nStudy x p)
means = nan(numel(uid), size(X,2)); Xc = X;
for i=1:numel(uid), m=s==uid(i); if any(m), mu=mean(X(m,:),1); means(i,:)=mu; Xc(m,:)=X(m,:)-mu; end, end
end

function Xc = studycenter_apply(X, s, uid, means)
% center test rows by precomputed (train) per-study means; unknown study -> 0
Xc = X;
for i=1:numel(uid), m=s==uid(i); if any(m) && all(~isnan(means(i,:))), Xc(m,:)=X(m,:)-means(i,:); end, end
end

% ------------------------------------------------------------------------
function cv_barplot(res, out)
figure('Position',[60 60 640 460],'Color','w');
m=res.mean*100; e=res.sd*100; b=bar(m,'FaceColor',[.55 .62 .78],'EdgeColor','k'); hold on;
errorbar(1:4,m,e,'k','linestyle','none','LineWidth',1);
set(gca,'XTickLabel',res.models,'FontSize',10); ylabel('out-of-sample R^2 (%)');
title(sprintf('CV pain prediction (%d-fold x %d reps, within-study)',res.cfg.nfold,res.cfg.nrep),'FontSize',11);
yline(m(1),'--','baseline','Color',[.4 .4 .4]);
for i=1:4, text(i,m(i)+e(i)+0.05,sprintf('%.2f',m(i)),'HorizontalAlignment','center','FontSize',9); end
save_fig(out);
end

% ------------------------------------------------------------------------
function [IC, NPS, SIIPS, pain, sid] = load_ica_pain(datamat_path, drop)
D = load(datamat_path); T = D.tbl2;
v = T.Properties.VariableNames; ish = startsWith(v,'IC');
nums = cellfun(@(x)sscanf(x,'IC%d'),v(ish)); [~,o]=sort(nums); icv=v(ish); icv=icv(o); nums=nums(o);
if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv=icv(keep);
% This predicts pain, so it runs on the arms with ratings; the imaging-only
% arm(s) stay in the datamat for the neural analyses.
[~, T] = has_behavior(T);
IC = T{:,icv}; NPS=T.NPS; SIIPS=T.SIIPS; pain=-analgesia_from_table(T); sid=double(T.StudyID);
end
