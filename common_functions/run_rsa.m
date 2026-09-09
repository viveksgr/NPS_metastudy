function R = run_rsa(varargin)
% RUN_RSA  Simple neural representational-similarity analysis across the 8
% intervention groups, BEFORE any readout-axis / null-space decomposition.
%
% Builds an 8x8 representational DISSIMILARITY matrix (RDM) whose entries are
% split-half squared distances between group-mean neural patterns:
%
%   RDM(i,j) = || meanA_i - meanB_j ||^2      (in whitened coordinate space)
%
% where A and B are two DISJOINT, equal-size subsamples of each group. Using
% independent halves is what makes the DIAGONAL meaningful: RDM(i,i) is the
% within-group across-half distance - a pure sampling-noise floor - while the
% off-diagonal entries carry that SAME floor plus the true between-group
% separation. So (off-diagonal - diagonal) estimates real squared separation.
% Averaged over many random splits; every group subsampled to the same
% per-half N so the noise floor is matched across the diagonal.
%
% Test: between-group (off-diagonal) > within-group (diagonal) distance
%   -> interventions occupy reliably distinct neural locations.
% (Equivalently, in similarity terms: on-diagonal similarity > off-diagonal.)
% Floor = shuffle group labels and rebuild; with no group structure the gap
% collapses to ~0.
%
% CONFOUND: study is confounded with intervention, so for single-arm studies
% "different group" also means "different scanner". This full-data RDM is a
% descriptive first pass; the batch-free version lives in the crossover
% studies (cf. run_test1 MODE='withinstudy').
%
% Usage:
%   R = run_rsa;                                 % C5 six-coordinate set
%   R = run_rsa('COORDS',{'NPS','SIIPS'});
%   R = run_rsa('WHITEN',false);                 % plain z-scored Euclidean

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{'C1','C2','C3','C4','NPS','SIIPS'});
addParameter(p,'N_SPLIT',500);        % random half-splits to average the RDM
addParameter(p,'N_PERM',500);         % label-shuffle draws for the gap null
addParameter(p,'MPG',[]);             % subjects/group/half; [] -> min floor(N/2)
addParameter(p,'WHITEN',true);        % Mahalanobis (true) vs z-scored Euclidean
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results; rng(cfg.RNG_SEED);

GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP); C = cfg.COORDS; k = numel(C);

S = load(cfg.MAT); T = S.tbl2;
D = T{:,GRP}; [~,g] = max(D,[],2);          % numeric group label 1..8
sid = categorical(T.StudyID);
X = T{:,C}; X = (X-mean(X))./std(X);         % global z-score

if cfg.WHITEN
    Sig = resid_cov(X,g,sid); Wm = inv_sqrtm(Sig); Z = X*Wm;
    metric = 'squared Mahalanobis';
else
    Z = X; metric = 'squared Euclidean (z-scored)';
end

% group index lists + matched subsample size
idxG = cell(nG,1); nPer = zeros(nG,1);
for i = 1:nG, idxG{i} = find(g==i); nPer(i) = numel(idxG{i}); end
m = cfg.MPG; if isempty(m), m = min(floor(nPer/2)); end
if any(2*m > nPer)
    error('run_rsa:MPG','MPG=%d needs 2*MPG<=%d (smallest group).',m,min(nPer));
end

fprintf('=== NEURAL RSA (8x8 RDM) ===\n');
fprintf('COORDS={%s} | k=%d | %d subj/group/half | %d splits | metric=%s\n', ...
    strjoin(C,','), k, m, cfg.N_SPLIT, metric);

% ---------------- observed RDM ----------------
[RDM, onDist, offDist] = rdm_over_splits(Z, idxG, m, nG, cfg.N_SPLIT);
onDiag  = mean(diag(RDM));
offMask = ~eye(nG); offDiag = mean(RDM(offMask));
obsGap  = offDiag - onDiag;

onG = diag(RDM); offG = zeros(nG,1);
for i = 1:nG, offG(i) = mean(RDM(i,setdiff(1:nG,i))); end

% ---------------- permutation null (shuffle group labels) ----------------
nSp = max(20, round(cfg.N_SPLIT/10));
nullGap = nan(cfg.N_PERM,1);
for r = 1:cfg.N_PERM
    gp = g(randperm(numel(g)));
    ig = cell(nG,1); ok = true;
    for i = 1:nG, ig{i} = find(gp==i); if numel(ig{i}) < 2*m, ok=false; end, end
    if ~ok, continue; end
    [~, onp, offp] = rdm_over_splits(Z, ig, m, nG, nSp);
    nullGap(r) = mean(offp) - mean(onp);
end
nValid = sum(~isnan(nullGap));
pPerm = (1 + sum(nullGap >= obsGap)) / (nValid + 1);

% descriptive paired test across the 8 groups
pSR = signrank(offG, onG, 'tail', 'right');

fprintf('within-group (diagonal)  mean dist^2 = %.4f\n', onDiag);
fprintf('between-group (off-diag)  mean dist^2 = %.4f\n', offDiag);
fprintf('between - within gap = %.4f  (perm p=%.4f | signrank across 8 groups p=%.4f)\n', ...
    obsGap, pPerm, pSR);
fprintf(['Read: gap >> 0 -> interventions sit in reliably distinct neural ' ...
         'locations\n      (NB batch-confounded for single-arm studies).\n']);

R = struct('RDM',RDM,'GRP',{GRP},'onDiag',onDiag,'offDiag',offDiag,'gap',obsGap, ...
    'pPerm',pPerm,'pSR',pSR,'onG',onG,'offG',offG,'onDist',onDist,'offDist',offDist, ...
    'nullGap',nullGap,'m',m,'metric',metric,'cfg',cfg);
end

% ==================== helpers ====================
function [RDM, onDist, offDist] = rdm_over_splits(Z, idxG, m, nG, nsplit)
% average the split-half squared-distance matrix over nsplit random splits
    RDM = zeros(nG); onDist = zeros(nsplit,1); offDist = zeros(nsplit,1);
    offMask = ~eye(nG);
    for s = 1:nsplit
        MA = zeros(nG,size(Z,2)); MB = zeros(nG,size(Z,2));
        for i = 1:nG
            ix = idxG{i}(randperm(numel(idxG{i})));
            MA(i,:) = mean(Z(ix(1:m),:),     1);
            MB(i,:) = mean(Z(ix(m+1:2*m),:), 1);
        end
        M = pdist2(MA, MB).^2;      % M(i,j) = ||MA_i - MB_j||^2
        M = (M + M')/2;             % A/B assignment is arbitrary -> symmetrize
        RDM = RDM + M;
        onDist(s)  = mean(diag(M));
        offDist(s) = mean(M(offMask));
    end
    RDM = RDM / nsplit;
end

function Sig = resid_cov(X, g, sid)
    g = removecats(categorical(g)); sid = removecats(categorical(sid));
    Rz = X; cellid = strcat(string(g),'_',string(sid)); u = unique(cellid);
    for i = 1:numel(u)
        m = (cellid==u(i));
        if sum(m) > 1, Rz(m,:) = X(m,:)-mean(X(m,:),1); else, Rz(m,:) = 0; end
    end
    Sig = cov(Rz) + 1e-8*eye(size(X,2));
end

function Wm = inv_sqrtm(Sig)
    [V,Dg] = eig((Sig+Sig')/2); d = max(diag(Dg),1e-10);
    Wm = V*diag(1./sqrt(d))*V';
end
