function [Tps, lmeE, res] = ica_coupling_pseudo(datamat_path, varargin)
% ICA_COUPLING_PSEUDO  Subject-level values for PR_edge / PR_eig, so the class
% comparison can be run as an ordinary LMM instead of a permutation test.
%
%   [Tps, lme] = ica_coupling_pseudo('data/datamat_ica/datamat.mat')
%
% THE PROBLEM THIS SOLVES. PR_edge and PR_eig (see ica_coupling_style) are
% GROUP statistics: each needs a whole correlation matrix, so there is no
% "subject 412's PR" to put in a model. That forces permutation tests, which
% are correct but hard to reason about.
%
% THE TRICK: JACKKNIFE PSEUDO-VALUES. For class g with n subjects, let PR be
% the statistic on all n and PR_(-i) the same statistic recomputed with subject
% i left out. The pseudo-value for that subject is
%
%       ps_i = n*PR - (n-1)*PR_(-i)
%
% These average back to PR by construction, and standard jackknife theory says
% their variance/n approximates the sampling variance of PR. So they behave like
% subject-level observations of the group quantity, and can go into fitlme.
% Cbar is recomputed inside every leave-one-out too, so its dependence on the
% class being perturbed is carried properly.
%
% WHAT THE RANDOM EFFECT IS FOR. `PR ~ Class + (1|arm)` tests Class against
% ARM-to-arm variance, which is the right denominator: study is nearly
% confounded with intervention, so subjects are not independent replicates of a
% class. With the arm intercept in, the Class effect is evaluated at roughly the
% acquisition level (43 arms, 8 classes -> ~35 residual df), matching the
% arm-level ANOVA used elsewhere. Without it you get df ~ 1750 and the
% pseudo-replication that made a global-mean LME report p = 4e-7.
%
% ALWAYS SATTERTHWAITE. anova(lme) defaults to 'DFMethod','residual', which
% hands back df2 ~ n_subjects no matter how the random effects are written --
% the exact trap that faked that 4e-7. This function forces Satterthwaite and
% reports whether any variance component sat on the zero boundary.
%
% AND THE SUBJECT-LEVEL VERSION DOES NOT WORK -- THAT IS A RESULT, NOT A BUG.
%   Every subject in a class gets almost the same pseudo-value (they all equal
%   that class's PR, give or take the leave-one-out perturbation), because the
%   statistic was computed by POOLING the class's arms. So the pseudo-values
%   carry no arm-level structure, the (1|arm) variance component collapses to
%   zero, and the LMM silently reverts to OLS over 1758 "independent" subjects
%   with df2 ~ 1758. On this dataset that turns a permutation p of 0.094 into
%   an LMM p of 0.007. The arm SD is printed and flagged when it hits the
%   boundary; do not use that model.
%
%   THE ARM-LEVEL LMM IS THE ONE THAT WORKS, and it is also computed here.
%   Each arm gets its OWN coupling matrix and therefore its own PR, giving 43
%   genuine observations (34 with n >= 20), and `PR ~ Class + (1|StudyID)` is
%   then an ordinary LMM with honest df. That is the model to report if you
%   want an LMM rather than a permutation test. Its reference is the mean over
%   ARMS rather than the mean over classes, so it is self-consistent at the arm
%   level. Per-arm correlation matrices are noisy at n = 20-40, but that noise
%   lands in the residual variance where it belongs instead of being hidden.
%
% AND IT IS CROSS-CHECKED. A pseudo-value LMM is only trustworthy if it agrees
% with the permutation test it is replacing, so this runs the same arm-label
% permutation omnibus and prints both. If the LMM p is dramatically smaller,
% the pseudo-values are being treated as more independent than they are and the
% LMM should not be believed.
%
% Name-value options:
%   'drop'      ICs to exclude; match ica_coupling_style / ica_coupling_graph
%   'minArmN'   smallest arm that gets its own coupling matrix (default 20)
%   'nperm'     permutations for the cross-check omnibus (default 1000; 0 skips)
%   'seed'      RNG seed (default 7)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'out'       CSV path (default outputs/ica_coupling_pseudo.csv)
%
% Returns the per-subject table, the PR_edge LMM, and a struct with both LMMs,
% the class means and the cross-check p-values.
%
% See also ICA_COUPLING_STYLE, ICA_COUPLING_GRAPH, FITLME.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'nperm',1000);
addParameter(p,'minArmN',20);
addParameter(p,'seed',7);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'out',nps_path('outputs/ica_coupling_pseudo.csv'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- same preamble as ica_coupling_style -------------------------------
D = load(datamat_path,'ica_A','tbl2'); T = D.tbl2;
v = T.Properties.VariableNames; ish = startsWith(v,'IC');
nums = cellfun(@(x) sscanf(x,'IC%d'), v(ish)); [~,o] = sort(nums);
icv = v(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keep = ~ismember(nums,drop(:)'); else, keep = ~ismember(icv,drop); end
icv = icv(keep); K = numel(icv);

IC = T{:,icv}; sid = double(T.StudyID);
X = IC; for s = unique(sid)', m = sid==s; X(m,:) = IC(m,:) - mean(IC(m,:),1); end
[~,gi] = max(T{:,GRP},[],2);

rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), 'ica_coupling_pseudo: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
armClass = strrep(S.Group_labels(:), '+', '_'); [tf, armGi] = ismember(armClass, GRP);
assert(all(tf) && isequal(armGi(arm), gi), ...
    'ica_coupling_pseudo: ROI-cache arms and tbl2 classes disagree');
nArm = numel(ni); iu = find(triu(true(K),1));

% ---- class statistics, then leave-one-subject-out ----------------------
Cg = nan(K,K,nG);
for g = 1:nG, Cg(:,:,g) = corr(X(gi==g,:)); end
Csum = sum(Cg,3);
[prE, prL] = pr_of(Cg, Csum, nG, iu);

N = height(T);
psE = nan(N,1); psL = nan(N,1);
fprintf('[pseudo] leave-one-subject-out over %d subjects', N);
for g = 1:nG
    rows = find(gi==g); n = numel(rows); Xg = X(rows,:);
    for k = 1:n
        Xk = Xg([1:k-1 k+1:n], :);
        Cgk = Cg; Cgk(:,:,g) = corr(Xk);
        Csk = Csum - Cg(:,:,g) + Cgk(:,:,g);
        [eE, eL] = pr_of(Cgk, Csk, nG, iu);
        psE(rows(k)) = n*prE(g) - (n-1)*eE(g);
        psL(rows(k)) = n*prL(g) - (n-1)*eL(g);
    end
    fprintf('.');
end
fprintf(' done\n');

Tps = table(categorical(GRP(gi)'), categorical(arm), categorical(sid), ...
    psE, psL, 'VariableNames',{'Class','arm','StudyID','PR_edge','PR_eig'});
Tps.Class = reordercats(Tps.Class, GRP);

fprintf('\nsanity: mean pseudo-value should equal the class statistic\n');
fprintf('%-14s %10s %10s   %10s %10s\n','class','PR_edge','mean(ps)','PR_eig','mean(ps)');
for g = 1:nG
    m = gi==g;
    fprintf('%-14s %10.2f %10.2f   %10.2f %10.2f\n', GRP{g}, ...
        prE(g), mean(psE(m)), prL(g), mean(psL(m)));
end

% ---- the LMM the user actually wanted ----------------------------------
fprintf('\n=== LMM: PR ~ Class + (1|arm)   [Satterthwaite df] ===\n');
lmeE = fitlme(Tps, 'PR_edge ~ Class + (1|arm)');
lmeL = fitlme(Tps, 'PR_eig  ~ Class + (1|arm)');
aE = anova(lmeE,'DFMethod','satterthwaite');
aL = anova(lmeL,'DFMethod','satterthwaite');
iE = find(strcmp(aE.Term,'Class')); iL = find(strcmp(aL.Term,'Class'));
fprintf('  PR_edge  F(%g,%.1f) = %.2f,  p = %.4f\n', aE.DF1(iE), aE.DF2(iE), aE.FStat(iE), aE.pValue(iE));
fprintf('  PR_eig   F(%g,%.1f) = %.2f,  p = %.4f\n', aL.DF1(iL), aL.DF2(iL), aL.FStat(iL), aL.pValue(iL));

% variance components on the boundary make the model silently OLS
[~,~,reE] = covarianceParameters(lmeE); [~,~,reL] = covarianceParameters(lmeL);
sdE = reE{1}.Estimate(1); sdL = reL{1}.Estimate(1);
fprintf('  arm SD: PR_edge %.3g, PR_eig %.3g%s\n', sdE, sdL, ...
    tern(min(sdE,sdL) < 1e-6, '   <-- ON THE ZERO BOUNDARY: the model has collapsed to OLS', ''));

% ---- THE ARM-LEVEL LMM (the one to actually use) -----------------------
useArm = ni >= cfg.minArmN;
Ca = nan(K,K,nArm);
for a = 1:nArm
    if useArm(a), Ca(:,:,a) = corr(X(arm==a,:)); end
end
CbarArm = mean(Ca(:,:,useArm), 3, 'omitnan');
armE = nan(nArm,1); armL = nan(nArm,1);
for a = find(useArm)'
    Dj = Ca(:,:,a) - CbarArm; d = Dj(iu); s2 = sum(d.^2);
    armE(a) = s2^2 / sum(d.^4);
    lam = eig(Dj); armL(a) = sum(lam.^2)^2 / sum(lam.^4);
end
armStudy = nan(nArm,1);
for a = 1:nArm, armStudy(a) = sid(find(arm==a,1)); end
Tarm = table(categorical(GRP(armGi(useArm))'), categorical(armStudy(useArm)), ...
    ni(useArm), armE(useArm), armL(useArm), ...
    'VariableNames',{'Class','StudyID','nSubj','PR_edge','PR_eig'});
Tarm.Class = reordercats(Tarm.Class, GRP);

fprintf('\n=== ARM-LEVEL LMM: PR ~ Class + (1|StudyID)  over %d arms ===\n', height(Tarm));
lmeAE = fitlme(Tarm,'PR_edge ~ Class + (1|StudyID)');
lmeAL = fitlme(Tarm,'PR_eig  ~ Class + (1|StudyID)');
aAE = anova(lmeAE,'DFMethod','satterthwaite');
aAL = anova(lmeAL,'DFMethod','satterthwaite');
jE = find(strcmp(aAE.Term,'Class')); jL = find(strcmp(aAL.Term,'Class'));
fprintf('  PR_edge  F(%g,%.1f) = %.2f,  p = %.4f\n', aAE.DF1(jE), aAE.DF2(jE), aAE.FStat(jE), aAE.pValue(jE));
fprintf('  PR_eig   F(%g,%.1f) = %.2f,  p = %.4f\n', aAL.DF1(jL), aAL.DF2(jL), aAL.FStat(jL), aAL.pValue(jL));
[~,~,rAE] = covarianceParameters(lmeAE); [~,~,rAL] = covarianceParameters(lmeAL);
fprintf('  study SD: PR_edge %.3g, PR_eig %.3g\n', rAE{1}.Estimate(1), rAL{1}.Estimate(1));
save_stats(Tarm, strrep(cfg.out,'.csv','_arm.csv'));

% ---- cross-check against the permutation omnibus -----------------------
pPermE = NaN; pPermL = NaN;
if cfg.nperm > 0
    Ne = nan(cfg.nperm,nG); Nl = nan(cfg.nperm,nG);
    for t = 1:cfg.nperm
        gp = armGi(randperm(nArm)); gp = gp(arm);
        Cp = nan(K,K,nG);
        for g = 1:nG, Cp(:,:,g) = corr(X(gp==g,:)); end
        [Ne(t,:), Nl(t,:)] = pr_of(Cp, sum(Cp,3), nG, iu);
    end
    pPermE = (1 + sum(var(Ne,0,2) >= var(prE))) / (cfg.nperm+1);
    pPermL = (1 + sum(var(Nl,0,2) >= var(prL))) / (cfg.nperm+1);
    fprintf('\n=== cross-check: same question, three ways ===\n');
    fprintf('%-10s %14s %14s %14s\n','', 'subj pseudo','ARM LMM','permutation');
    fprintf('%-10s %14.4f %14.4f %14.4f\n','PR_edge', aE.pValue(iE), aAE.pValue(jE), pPermE);
    fprintf('%-10s %14.4f %14.4f %14.4f\n','PR_eig ', aL.pValue(iL), aAL.pValue(jL), pPermL);
    fprintf('  the ARM LMM and the permutation test should agree; the subject\n');
    fprintf('  pseudo-value column is shown only to demonstrate that it does not.\n');
    if aE.pValue(iE) < pPermE/5 || aL.pValue(iL) < pPermL/5
        warning('ica_coupling_pseudo:tooGood', ...
            ['the LMM p is far smaller than the permutation p, which means the ' ...
             'pseudo-values are being treated as more independent than they are. ' ...
             'Trust the permutation test.']);
    else
        fprintf('  -> they agree; the LMM is behaving.\n');
    end
end

res = struct('classes',{GRP},'PR_edge',prE,'PR_eig',prL, ...
    'lme_edge',lmeE,'lme_eig',lmeL,'anova_edge',aE,'anova_eig',aL, ...
    'p_lme_edge',aE.pValue(iE),'p_lme_eig',aL.pValue(iL), ...
    'arm_table',Tarm,'lme_arm_edge',lmeAE,'lme_arm_eig',lmeAL, ...
    'p_arm_edge',aAE.pValue(jE),'p_arm_eig',aAL.pValue(jL), ...
    'p_perm_edge',pPermE,'p_perm_eig',pPermL);

save_stats(Tps, cfg.out);
end

% =========================================================================
function [prE, prL] = pr_of(Cg, Csum, nG, iu)
% PR_edge and PR_eig for every class, given the class matrices and their sum.
% Cbar is Csum/nG, so leaving a subject out updates it consistently.
Cbar = Csum / nG;
prE = nan(nG,1); prL = nan(nG,1);
for g = 1:nG
    Dj = Cg(:,:,g) - Cbar;
    d = Dj(iu); s2 = sum(d.^2);
    prE(g) = s2^2 / sum(d.^4);
    lam = eig(Dj);
    prL(g) = sum(lam.^2)^2 / sum(lam.^4);
end
end

function y = tern(c,a,b)
if c, y = a; else, y = b; end
end
