function R = run_ic_shapley(varargin)
% RUN_IC_SHAPLEY  Each component's FAIR SHARE of pairwise decoding, in the full
%                 space and in the null space (Shapley values over subsets).
%
% The middle ground between the two per-component measures in section 1.4:
%
%   d / forward pattern   credits a component with everything it CARRIES, even
%                         what other components duplicate (shared information
%                         is counted once per carrier -- double counting)
%   leave one out         credits it only with what NOBODY ELSE carries (shared
%                         information is credited to no one)
%   Shapley (this)        averages the component's marginal contribution over
%                         EVERY subset of the others: shared information is
%                         SPLIT among the components that carry it, unique
%                         information goes entirely to its owner
%
% Toy example: A and B carry the same signal (worth 4), C a different one
% (worth 2); the team scores 6. Carries: 4,4,2 (sums to 10). Leave one out:
% 0,0,2. Shapley: 2,2,2 (sums to 6).
%
% THE GAME. For every non-empty subset S of the k components, the section 1.1
% pipeline is run on S alone:
%   full space   decode pairwise from S                       -> v_full(S)
%   null space   whiten S, refit the relief axis IN S (LME, random intercept
%                for study), project it out, decode the (|S|-1)-D residual
%                                                               -> v_null(S)
% with v(S) = excess over that run's OWN permutation floor (the floor depends
% on dimensionality, so raw accuracy would credit components for lowering it).
% v(empty) = 0, and v_null(S) = 0 for |S| = 1: a one-component space is
% spanned by its own relief axis and has no null space (as raw pain in 1.1).
% The all-component null run is 1.1's IC row exactly.
%
%   phi_j = sum over S not containing j of |S|!(k-|S|-1)!/k! * [v(S+j) - v(S)]
%
% EFFICIENCY: sum_j phi_j = v(all components) exactly -- the shares partition
% the total, so "component j accounts for X% of the null-space decoding signal"
% is meaningful (checked below).
%
% INFERENCE COMES FROM THE SAME RUNS. Every subset is decoded on the same rows
% with the same seed, N_PERM and N_BOOT, so permutation replicate r is the SAME
% arm-level label shuffle in every subset (fingerprint-checked) and bootstrap
% draw b resamples the SAME studies. phi_j is a fixed weighted sum of subset
% values, so recomputing that sum within each replicate gives its paired null
% (two-tailed p) and within each bootstrap draw its SE. With small N_PERM (a
% point pass) the floors are rough and p is coarse; for publication use
% N_PERM=2000, N_BOOT=1000 (see run_ic_shapley_hpc).
%
% COST: 2^k - 1 subsets. k = 9 -> 511 full-space and 502 null-space decodes,
% each with N_PERM permutations, plus one LME per null-space subset. Runs the
% subsets in parallel (parfor) when the Parallel Computing Toolbox is present.
%
% Usage
%   R = run_ic_shapley('N_PERM',100,'N_BOOT',0);        % point pass
%   R = run_ic_shapley('N_PERM',2000,'N_BOOT',1000);    % full inference
%
% Options
%   'MAT','COORDS','LABELS','N_PERM'(100),'N_BOOT'(0),'RNG_SEED'(7),
%   'Parallel'(true)
%
% Returns
%   .phiNull .phiFull         k x 1 Shapley values (excess units)
%   .shareNull .shareFull     phi / v(all): the fraction of the total
%   .pNull .pFull             two-tailed paired permutation p (coarse if N_PERM small)
%   .seNull .seFull           paired bootstrap SE (NaN if N_BOOT = 0)
%   .vNull .vFull             2^k x 1 subset values, index = bitmask+1
%   .sub                      per-subset results (acc, floor, null/boot draws)
%   .coords .labels .Table
%
% See also RUN_IC_NULLSPACE_LOCO, RUN_IC_NULLSPACE, RUN_BASIS_NULLSPACE.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',100);
addParameter(p,'N_BOOT',0);
addParameter(p,'RNG_SEED',7);
addParameter(p,'Parallel',true,@islogical);
parse(p,varargin{:}); cfg = p.Results;

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; labels = cfg.LABELS;
if isempty(C), [C, defLab] = ica_kept_coords(T); if isempty(labels), labels = defLab; end, end
if isempty(labels), labels = repmat({''},1,numel(C)); end
k = numel(C); nS = 2^k;

D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(T.StudyID));
relief = analgesia_from_table(T);
hasB = ~isnan(relief);

fprintf('=== SHAPLEY DECOMPOSITION of pairwise decoding over %d components ===\n', k);
fprintf('%d subsets | N_PERM=%d N_BOOT=%d | parallel=%d\n', nS-1, cfg.N_PERM, cfg.N_BOOT, cfg.Parallel);

masks = 1:nS-1;
out = cell(nS-1,1);
t0 = tic;
if cfg.Parallel && ~isempty(ver('parallel'))
    if isempty(gcp('nocreate')), parpool('local'); end
    parfor q = 1:nS-1
        out{q} = subset_run(T, C(bitget(masks(q),1:k)==1), g, sid, relief, hasB, cfg);
    end
else
    for q = 1:nS-1
        out{q} = subset_run(T, C(bitget(masks(q),1:k)==1), g, sid, relief, hasB, cfg);
        if mod(q,50)==0, fprintf('  %d/%d (%.1f min)\n', q, nS-1, toc(t0)/60); end
    end
end
fprintf('  %d subsets decoded in %.1f min\n', nS-1, toc(t0)/60);

% ---- assemble values: point, per permutation replicate, per bootstrap draw
P = cfg.N_PERM; B = cfg.N_BOOT;
vF = zeros(nS,1); vN = zeros(nS,1);
vFp = zeros(nS,P); vNp = zeros(nS,P); vFb = zeros(nS,B); vNb = zeros(nS,B);
sig0 = [];
for q = 1:nS-1
    o = out{q}; m = masks(q)+1;
    [vF(m), vFp(m,:), vFb(m,:), sig0] = vals(o.full, sig0, P, B);
    if ~isempty(o.null)
        [vN(m), vNp(m,:), vNb(m,:), sig0] = vals(o.null, sig0, P, B);
    end
end

% ---- Shapley weights and values
[phiF, phiFp, phiFb] = shapley(vF, vFp, vFb, k);
[phiN, phiNp, phiNb] = shapley(vN, vNp, vNb, k);
allM = nS;
pF = twotail(phiFp, phiF); pN = twotail(phiNp, phiN);
seF = std(phiFb,0,2,'omitnan'); seN = std(phiNb,0,2,'omitnan');
% SE of the SHARE: within each bootstrap draw, phi over that draw's own total
% (= v(all) in that draw, by efficiency), so the ratio is resampled jointly.
seShF = std(phiFb ./ sum(phiFb,1), 0, 2, 'omitnan');
seShN = std(phiNb ./ sum(phiNb,1), 0, 2, 'omitnan');
if B == 0, seF(:) = NaN; seN(:) = NaN; seShF = nan(k,1); seShN = nan(k,1); end

R = struct('phiNull',phiN,'phiFull',phiF,'shareNull',phiN/vN(allM), ...
    'shareFull',phiF/vF(allM),'pNull',pN,'pFull',pF,'seNull',seN,'seFull',seF, ...
    'vNull',vN,'vFull',vF,'vNullPerm',vNp,'vFullPerm',vFp, ...
    'vNullBoot',vNb,'vFullBoot',vFb,'seShareNull',seShN,'seShareFull',seShF, ...
    'phiNullPerm',phiNp,'phiFullPerm',phiFp,'phiNullBoot',phiNb,'phiFullBoot',phiFb, ...
    'coords',{C},'labels',{labels},'cfg',cfg);
R.sub = out;
R.Table = table(C(:), labels(:), phiF, seF, R.shareFull, seShF, pF, ...
    phiN, seN, R.shareNull, seShN, pN, ...
    'VariableNames',{'Component','Label','phi_full','se_full','share_full', ...
    'se_share_full','p_full','phi_null','se_null','share_null','se_share_null','p_null'});

% ---- report
fprintf('\nall-component excess: full %+.4f | null %+.4f\n', vF(allM), vN(allM));
fprintf('efficiency check (sum of phi): full %+.4f | null %+.4f\n', sum(phiF), sum(phiN));
fprintf('\n%-6s %-10s | %9s %7s %7s | %9s %7s %7s\n','IC','label','phi full','share','p', ...
    'phi null','share','p');
[~,o] = sort(phiN,'descend');
for z = 1:k
    j = o(z);
    fprintf('%-6s %-10s | %+9.4f %6.0f%% %7.4f | %+9.4f %6.0f%% %7.4f\n', C{j}, labels{j}, ...
        phiF(j), 100*R.shareFull(j), pF(j), phiN(j), 100*R.shareNull(j), pN(j));
end
if P < 1000
    fprintf(['\nN_PERM=%d: floors are rough and p is coarse (min p = %.3f). Point pass ' ...
        'only --\nrun with N_PERM=2000, N_BOOT=1000 for inference.\n'], P, 2/(P+1));
end
end

% ==================== helpers ====================
function o = subset_run(T, V, g, sid, relief, hasB, cfg)
    args = {'N_PERM',cfg.N_PERM,'PERM','arm','N_BOOT',cfg.N_BOOT,'RNG_SEED',cfg.RNG_SEED};
    o.coords = V;
    o.full = slim(quiet(@() run_decode_pairwise('TBL',T,'COORDS',V,args{:})));
    o.null = [];
    if numel(V) >= 2
        Xb  = zscore(T{:,V});
        Sig = resid_cov(Xb, g, sid);
        Wm  = inv_sqrtm(Sig); Wi = Sig^0.5;
        Z   = Xb*Wm;
        w   = fit_readout(Z(hasB,:), relief(hasB), sid(hasB), V);
        Xn  = (Z - (Z*w)*w')*Wi;
        Tn  = T;
        for j = 1:numel(V), Tn.(V{j}) = Xn(:,j); end
        o.null = slim(quiet(@() run_decode_pairwise('TBL',Tn,'COORDS',V,args{:})));
    end
end

function r = quiet(f)
    r = []; %#ok<NASGU>
    evalc('r = f();');
end

function s = slim(R)
% keep only what the Shapley sums need (the full structs are large x 1000)
    s = struct('acc',R.OverallMean,'floor',R.PermFloor, ...
        'perm',R.PermNullOverall(:)','boot',R.BootOverall(:)','sig',R.PermSig(:)');
    if isempty(s.perm), s.perm = zeros(1,0); end
    if isempty(s.boot), s.boot = zeros(1,0); end
end

function [v, vp, vb, sig0] = vals(s, sig0, P, B)
    if isnan(s.floor), fl = 0.5; else, fl = s.floor; end   % N_PERM = 0: no floor
    v = s.acc - fl;
    vp = zeros(1,P); vb = zeros(1,B);
    if P > 0
        if isempty(sig0), sig0 = s.sig; end
        assert(isequal(sig0, s.sig), ['run_ic_shapley: subsets drew different label ' ...
            'shuffles -- paired inference is invalid. Check seed / N_BOOT / rows.']);
        vp = s.perm - fl;
    end
    if B > 0, vb = s.boot - fl; end
end

function [phi, phip, phib] = shapley(v, vp, vb, k)
    n = k; phi = zeros(k,1); phip = zeros(k,size(vp,2)); phib = zeros(k,size(vb,2));
    wt = arrayfun(@(s) factorial(s)*factorial(n-s-1)/factorial(n), 0:n-1);
    for j = 1:k
        bj = bitshift(1, j-1);
        for m = 0:2^k-1
            if bitand(m, bj), continue; end
            s = sum(bitget(m,1:k));
            a = m + bj + 1; b0 = m + 1;
            phi(j)    = phi(j)    + wt(s+1)*(v(a)    - v(b0));
            phip(j,:) = phip(j,:) + wt(s+1)*(vp(a,:) - vp(b0,:));
            phib(j,:) = phib(j,:) + wt(s+1)*(vb(a,:) - vb(b0,:));
        end
    end
end

function p2 = twotail(nullM, obs)
    p2 = nan(numel(obs),1);
    if isempty(nullM), return; end
    for j = 1:numel(obs)
        v = nullM(j,:); v = v(~isnan(v));
        p2(j) = min(1, 2*min((1+sum(v>=obs(j)))/(numel(v)+1), (1+sum(v<=obs(j)))/(numel(v)+1)));
    end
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
    [Vv,Dg] = eig((Sig+Sig')/2); d = max(diag(Dg),1e-10);
    Wm = Vv*diag(1./sqrt(d))*Vv';
end

function w = fit_readout(Z, y, sid, C)
    W = table(); W.relief = y; W.StudyID = removecats(categorical(sid));
    nm = matlab.lang.makeValidName(C);
    for j = 1:size(Z,2), W.(nm{j}) = Z(:,j); end
    lme = fitlme(W, sprintf('relief ~ %s + (1|StudyID)', strjoin(nm,' + ')));
    fe = lme.Coefficients; w = zeros(size(Z,2),1);
    for j = 1:size(Z,2), w(j) = fe.Estimate(strcmp(fe.Name,nm{j})); end
    w = w/norm(w);
end
