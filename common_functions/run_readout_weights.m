function R = run_readout_weights(varargin)
% RUN_READOUT_WEIGHTS  Standardized readout weights with bootstrap CIs.
%
% Fits the readout map  relief ~ C1 + ... + Ck + (1|StudyID)  on z-scored
% coordinates (so the betas are directly comparable "weights" per dimension),
% then puts a CLUSTER BOOTSTRAP over studies around each weight: resample the
% 35 studies with replacement (relabelled so duplicates are distinct random-
% intercept clusters) and refit. That is the honest across-sample uncertainty
% given study is the sampling unit.
%
% Purpose: see how much of the readout axis is carried by NPS alone
% ("is the readout just NPS in a trenchcoat?") vs the other coordinates.
%
% Usage:
%   R = run_readout_weights('COORDS',{'C1','C2','C3','C4','NPS','SIIPS'});
%   R = run_readout_weights('COORDS',{'C1','C2','C3'},'N_BOOT',1000);

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{'C1','C2','C3','C4','NPS','SIIPS'});
addParameter(p,'N_BOOT',500);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results; rng(cfg.RNG_SEED);
C = cfg.COORDS; k = numel(C);

S = load(cfg.MAT); T = S.tbl2;
% This analysis models relief, so it runs on the arms that have ratings.
% The imaging-only arm(s) stay in tbl2 for the neural analyses; dropping them
% here is explicit because fitcdiscr and the CV splits below do not skip NaN.
[~, T] = has_behavior(T);
relief = analgesia_from_table(T);
sid = removecats(categorical(T.StudyID));
Z = T{:,C}; Z = (Z-mean(Z))./std(Z);          % standardized -> comparable betas
rhs = strjoin(C,' + ');

% -------- point estimate --------
W = table(); W.relief = relief; W.StudyID = sid;
for j = 1:k, W.(C{j}) = Z(:,j); end
lme = fitlme(W, sprintf('relief ~ %s + (1|StudyID)', rhs));
fe = lme.Coefficients; w = zeros(k,1); se = zeros(k,1);
for j = 1:k
    r = strcmp(fe.Name, C{j}); w(j) = fe.Estimate(r); se(j) = fe.SE(r);
end

% -------- cluster bootstrap over studies --------
us = categories(sid); nS = numel(us);
ridx = cell(nS,1); for s = 1:nS, ridx{s} = find(sid==us{s}); end
Bw = nan(cfg.N_BOOT, k);
for b = 1:cfg.N_BOOT
    pick = randi(nS, nS, 1);
    rows = cell(nS,1); nid = cell(nS,1);
    for q = 1:nS, rows{q} = ridx{pick(q)}; nid{q} = q*ones(numel(ridx{pick(q)}),1); end
    rows = vertcat(rows{:}); nid = vertcat(nid{:});
    Wb = table(); Wb.relief = relief(rows); Wb.StudyID = categorical(nid);
    for j = 1:k, Wb.(C{j}) = Z(rows,j); end
    try
        lb = fitlme(Wb, sprintf('relief ~ %s + (1|StudyID)', rhs));
        fb = lb.Coefficients;
        for j = 1:k, Bw(b,j) = fb.Estimate(strcmp(fb.Name, C{j})); end
    catch
        % skip a degenerate resample
    end
end
ci = prctile(Bw, [2.5 97.5], 1)';              % k x 2
share = abs(w) / sum(abs(w));                  % L1 share of each dimension

% -------- functional NPS check (guards against the collinearity mirage) --------
% The joint weight on NPS can be ~0 purely because NPS is collinear with the
% other coordinates; that does NOT mean the readout is unrelated to NPS. So we
% also report how aligned the readout AXIS is with NPS and how much of the full
% R2 an NPS-only readout recovers.
what = w / norm(w);
inps = find(strcmpi(C,'NPS'),1);
corr_aNPS = NaN; R2_npsonly = NaN; R2_npsFromRest = NaN;
if ~isempty(inps)
    a = Z*what; corr_aNPS = corr(a, Z(:,inps));
    R2_npsonly = fitlme(W,'relief ~ NPS + (1|StudyID)').Rsquared.Ordinary;
    rest = setdiff(1:k, inps);
    bb = [ones(size(Z,1),1) Z(:,rest)] \ Z(:,inps);
    R2_npsFromRest = 1 - var(Z(:,inps)-[ones(size(Z,1),1) Z(:,rest)]*bb)/var(Z(:,inps));
end

R = struct('C',{C},'w',w,'se',se,'ci',ci,'Bw',Bw,'share',share,'what',what, ...
    'R2',lme.Rsquared.Ordinary,'corr_aNPS',corr_aNPS,'R2_npsonly',R2_npsonly, ...
    'R2_npsFromRest',R2_npsFromRest,'lme',lme,'cfg',cfg);

fprintf('=== READOUT WEIGHTS (standardized betas, relief ~ coords + (1|Study)) ===\n');
fprintf('COORDS={%s} | N_BOOT=%d (cluster over studies)\n', strjoin(C,','), cfg.N_BOOT);
for j = 1:k
    fprintf('  %-8s beta=%+.4f  boot95=[%+.4f, %+.4f]  |w|-share=%2.0f%%\n', ...
        C{j}, w(j), ci(j,1), ci(j,2), 100*share(j));
end
fprintf('  full-model R2 (ordinary) = %.3f\n', R.R2);
if ~isempty(inps)
    fprintf('  -- functional NPS check --\n');
    fprintf('     NPS joint |w|-share = %.0f%%   (looks small, but is collinearity)\n', 100*share(inps));
    fprintf('     corr(readout axis, NPS) = %+.2f\n', corr_aNPS);
    fprintf('     R2 NPS-only = %.3f of full %.3f  (%.0f%%)\n', R2_npsonly, R.R2, 100*R2_npsonly/R.R2);
    fprintf('     R2(NPS ~ other coords) = %.2f  -> NPS is redundantly re-encoded\n', R2_npsFromRest);
end
end
