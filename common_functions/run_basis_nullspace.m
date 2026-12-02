function R = run_basis_nullspace(varargin)
% RUN_BASIS_NULLSPACE  Decode intervention from each basis BEFORE and AFTER
%                      removing that basis's own relief axis.
%
% The null-space question asked of every candidate feature space, not just the
% ICs. For each basis:
%   1. whiten (so "orthogonal to w_hat" means something in that space)
%   2. fit w_hat, the within-study neural->relief axis, IN THAT BASIS
%   3. remove it:  z_perp = z - (z'w_hat) w_hat
%   4. map back to the basis's own coordinates and decode intervention again
%
% A basis whose decoding SURVIVES step 3 carries intervention information not
% reducible to how much relief was produced. One that collapses was decoding
% relief magnitude wearing a neural label.
%
% EACH BASIS LOSES EXACTLY ONE DIMENSION, which is the point of running it
% across bases: the relief axis is 1-D no matter how big the space, so the
% cost of removing it is structurally tiny for a 45-D space and total for a
% 1-D one. The null-space dimensionalities are:
%
%   raw pain       1 -> 0    NO null space exists. The self-report IS the
%                            relief axis, by construction -- w_hat spans the
%                            whole space and z_perp is identically zero. This
%                            is reported rather than skipped silently, because
%                            it is the cleanest statement of what the whole
%                            null-space argument is about.
%   NPS+SIIPS      2 -> 1
%   CPos+CNeg      2 -> 1
%   ICs            k -> k-1
%   ICs+products   K -> K-1
%
% So the comparison across bases inherits the same dimensionality caveat as
% everywhere else: a 44-D residual is not a fair opponent for a 1-D one. The
% within-basis BEFORE/AFTER contrast is the clean comparison; the across-basis
% one is descriptive.
%
% w_hat IS FIT IN-SAMPLE, on the rows that have a relief rating, and the
% resulting projection is then applied to ALL rows (so the decoding keeps the
% full 1758 and the Controllability-only study is not lost -- see
% run_basis_compare for why that matters). This is a mild circularity: the
% projection has seen the held-out study's relief, though never its
% intervention label, which is the decoding target. The rigorous train-only
% version exists for the IC basis in run_test2_dimfair / fit_fold_geometry and
% reaches the same qualitative answer (the null space decodes above chance),
% so this is treated as the exploratory extension it is.
%
% BOTH PASSES ARE RUN, pairwise and 8-way, mirroring run_basis_compare.
%
%   pairwise    the primary analysis. One dimension is viable, so every basis
%               can answer and all five rows are interpretable.
%   8-way       runs for figure consistency with section 7, but ONLY the ICs
%               and ICs+products rows are evidence. Eight class means need
%               >=7 dimensions, so a 1-2 dimensional basis sits at its floor
%               whatever it contains -- and after projection its residual is
%               1-D, so BOTH its bars are pinned and its "drop" is not
%               interpretable in either direction. Those rows are flagged
%               (capped) in the printout and drawn grey by plotBasisNullspace.
%               R.cappedFull / R.cappedNull carry the flags.
%
%               The point of the 8-way pass is the ICs-vs-products contrast:
%               both clear the cap in their full AND projected versions, so
%               their before/after comparison means something. It also asks
%               whether the CAPABILITY claim ("IC space has room to tell all
%               eight apart at once") survives deleting the relief axis, which
%               the pairwise pass cannot address.
%
% Usage
%   R = run_basis_nullspace();
%   R = run_basis_nullspace('N_PERM',2000,'N_PERM_MC',1000);
%   R = run_basis_nullspace('DoMulti',false);        % skip the slow half
%   plotBasisNullspace(R,'Analysis','multiclass');
%
% Options
%   'MAT','COORDS','N_PERM'(2000),'N_PERM_MC'(1000),'N_BOOT'(1000),
%   'DoMulti'(true),'RNG_SEED'
%
% Returns
%   .full .null        cell arrays of run_decode_pairwise results per basis
%   .fullMC .nullMC    the same for the 8-way pass ([] when DoMulti is false)
%   .delta .pDelta     drop in above-floor accuracy + its paired perm test
%   .deltaMC .pDeltaMC the same for 8-way
%   .cappedFull .cappedNull   logical: below the nClass-1 dimension cap
%   .names .dims .dimsNull
%   .Table         tidy long table, both analyses, with an 'analysis' column
%
% See also RUN_BASIS_COMPARE, RUN_IC_NULLSPACE, RUN_TEST2_DIMFAIR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'N_PERM',2000);
addParameter(p,'N_PERM_MC',1000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'DoMulti',true,@islogical);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; if isempty(C), C = ica_kept_coords(T); end
k = numel(C);

X = zscore(T{:,C});
[pi_,pj_] = find(triu(ones(k),1));
prodNames = cell(1,numel(pi_));
Tp = T;
for q = 1:numel(pi_)
    nm = sprintf('P%d_%d', pi_(q), pj_(q));
    Tp.(nm) = zscore(X(:,pi_(q)).*X(:,pj_(q)));
    prodNames{q} = nm;
end

D = Tp{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(Tp.StudyID));
relief = analgesia_from_table(Tp);
hasB = ~isnan(relief);

names = {'raw pain (self-report)','NPS + SIIPS','CPos + CNeg','ICs','ICs + products'};
sets  = { {'analgesia'}, {'NPS','SIIPS'}, {'CPos','CNeg'}, C, [C prodNames] };
nB = numel(names);
dims = cellfun(@numel, sets);

fprintf('=== BASIS NULL-SPACE: decoding before vs after removing the relief axis ===\n');
fprintf('w_hat fit on %d rated rows, projection applied to all %d\n\n', sum(hasB), height(Tp));

full = cell(nB,1); null = cell(nB,1); whats = cell(nB,1);
fullMC = cell(nB,1); nullMC = cell(nB,1);
for b = 1:nB
    V = sets{b}; nv = numel(V);
    fprintf('\n################ %s (%d -> %d dims) ################\n', ...
        names{b}, nv, nv-1);

    % Each basis uses the rows COMPLETE IN ITS OWN COLUMNS -- nothing more.
    % Raw pain is missing on 22 rows and an LDA fed NaN degenerates silently
    % (it returned exactly 0.500, p=1.0, which is what caught this). Dropping
    % those rows globally instead would delete study 37 for every basis; see
    % run_basis_compare for why that is the worse trade.
    ok = all(~isnan(Tp{:,V}), 2);
    Tb = Tp(ok,:);
    if sum(~ok) > 0
        fprintf('  (%d of %d rows dropped: missing in this basis)\n', ...
            sum(~ok), height(Tp));
    end

    % ---- build the null-space table once; both analyses reuse it ----
    Tn = [];
    if nv >= 2
        Xb  = zscore(Tp{:,V});
        Sig = resid_cov(Xb, g, sid);
        Wm  = inv_sqrtm(Sig); Wi = Sig^0.5;
        Z   = Xb*Wm;
        w   = fit_readout(Z(hasB,:), relief(hasB), sid(hasB), V);
        whats{b} = w;
        Xn  = (Z - (Z*w)*w')*Wi;
        Tn = Tp;
        for j = 1:nv, Tn.(V{j}) = Xn(:,j); end
        Tn = Tn(ok,:);                  % same rows as the full version
    else
        whats{b} = 1;
        fprintf(['  NO NULL SPACE: a %d-dimensional basis is spanned by w_hat, ' ...
            'so z_perp is\n  identically zero. Reported as n/a, not as zero.\n'], nv);
    end

    fprintf('--- PAIRWISE, full ---\n');
    full{b} = run_decode_pairwise('TBL',Tb,'COORDS',V,'N_PERM',cfg.N_PERM, ...
        'PERM','arm','N_BOOT',cfg.N_BOOT,'RNG_SEED',cfg.RNG_SEED);
    if ~isempty(Tn)
        fprintf('--- PAIRWISE, null space (relief axis removed) ---\n');
        null{b} = run_decode_pairwise('TBL',Tn,'COORDS',V,'N_PERM',cfg.N_PERM, ...
            'PERM','arm','N_BOOT',cfg.N_BOOT,'RNG_SEED',cfg.RNG_SEED);
    end

    if cfg.DoMulti
        % GLMM off: it is a second inference route on the FULL model only, it
        % plays no part in the paired drop test, and it is the part of
        % run_decode_study most likely to fail to converge on a projected
        % basis. The permutation is the test here.
        fprintf('--- 8-WAY, full ---\n');
        fullMC{b} = run_decode_study('TBL',Tb,'MODE','loso','COORDS',V, ...
            'N_PERM',cfg.N_PERM_MC,'PERM','arm','GLMM',false, ...
            'RNG_SEED',cfg.RNG_SEED);
        if ~isempty(Tn)
            fprintf('--- 8-WAY, null space (relief axis removed) ---\n');
            nullMC{b} = run_decode_study('TBL',Tn,'MODE','loso','COORDS',V, ...
                'N_PERM',cfg.N_PERM_MC,'PERM','arm','GLMM',false, ...
                'RNG_SEED',cfg.RNG_SEED);
        end
    end
end

% ---- paired full-vs-nullspace difference test ----------------------------
% The quantity of interest is the DROP in above-floor accuracy. It needs its
% own test: "full was p=.001 and the null space was p=.37" does not establish
% that the two differ -- that is the difference-between-significances fallacy,
% and it is exactly the trap this project has already hit once with the
% common-factor labels. Because the two runs share RNG_SEED, rows, arm
% structure, N_BOOT and N_PERM, replicate r is the SAME arm-label shuffle in
% both, so the difference can be recomputed inside each replicate.
delta = nan(nB,1); pDelta = nan(nB,1); deltaNull = cell(nB,1);
deltaMC = nan(nB,1); pDeltaMC = nan(nB,1);
for b = 1:nB
    if ~isempty(null{b})
        [delta(b), pDelta(b), deltaNull{b}] = paired_delta(full{b}, null{b}, names{b});
    end
    if cfg.DoMulti && ~isempty(nullMC{b})
        [deltaMC(b), pDeltaMC(b)] = paired_delta(fullMC{b}, nullMC{b}, names{b});
    end
end

% A basis cannot separate nClass means in fewer than nClass-1 dimensions, so
% below that cap the 8-way result is pinned near its floor WHATEVER the basis
% contains. Those rows are kept so the figure matches section 7, but they are
% not evidence of anything and are flagged everywhere they are printed.
nG = numel(GRP);
capFull = dims      < nG-1;
capNull = max(dims-1,0) < nG-1;

R = struct('full',{full},'null',{null},'names',{names},'dims',dims, ...
    'dimsNull',max(dims-1,0),'what',{whats},'coords',{C}, ...
    'prodNames',{prodNames},'delta',delta,'pDelta',pDelta, ...
    'deltaNull',{deltaNull},'fullMC',{fullMC},'nullMC',{nullMC}, ...
    'deltaMC',deltaMC,'pDeltaMC',pDeltaMC, ...
    'cappedFull',capFull,'cappedNull',capNull,'cfg',cfg);
R.Table = build_table(full, null, names, dims, delta, pDelta, 'pairwise');
if cfg.DoMulti
    R.Table = [R.Table; build_table(fullMC, nullMC, names, dims, deltaMC, ...
        pDeltaMC, 'multiclass')];
end

% ---- report --------------------------------------------------------------
fprintf('\n\n===== PAIRWISE DECODING, FULL vs NULL SPACE (chance 0.500) =====\n');
fprintf('%-24s %9s %18s %18s %10s\n','feature set','dims', ...
    'FULL  acc (p)','NULL  acc (p)','retained');
for b = 1:nB
    if isempty(null{b})
        fprintf('%-24s %4d->%-4d %9.3f (%.4f) %18s %10s\n', names{b}, dims(b), ...
            dims(b)-1, full{b}.OverallMean, full{b}.pOverallUsed, ...
            'no null space','--');
        continue
    end
    ret = (null{b}.OverallMean - null{b}.PermFloor) / ...
          max(full{b}.OverallMean - full{b}.PermFloor, eps);
    fprintf('%-24s %4d->%-4d %9.3f (%.4f) %11.3f (%.4f) %9.0f%%\n', names{b}, ...
        dims(b), dims(b)-1, full{b}.OverallMean, full{b}.pOverallUsed, ...
        null{b}.OverallMean, null{b}.pOverallUsed, 100*ret);
end
fprintf(['\nretained = (null acc - its floor) / (full acc - its floor), i.e. the ' ...
    'share of the\nabove-chance signal that survives deleting the relief axis.\n']);
fprintf(['Compare WITHIN a basis. Across bases the residual dimensionalities ' ...
    'differ\n(1 vs 44), so the across-basis contrast is descriptive only.\n']);

fprintf(['\n\n===== THE SAME THING ON A COMMON SCALE: ACCURACY ABOVE OWN FLOOR =====\n' ...
    'Each basis loses a different amount of FLOOR when a dimension is removed, so\n' ...
    'raw accuracies are not comparable even within a basis. Excess over the floor\n' ...
    'is. The drop is tested against the SAME permutation shuffles in both runs.\n\n']);
fprintf('%-24s %11s %11s %9s %9s\n','feature set','excess full','excess null', ...
    'drop','p_drop');
for b = 1:nB
    if isempty(null{b})
        fprintf('%-24s %11.3f %11s %9s %9s\n', names{b}, ...
            full{b}.OverallMean - full{b}.PermFloor, 'n/a','--','--');
        continue
    end
    fprintf('%-24s %11.3f %11.3f %9.3f %9.4f\n', names{b}, ...
        full{b}.OverallMean - full{b}.PermFloor, ...
        null{b}.OverallMean - null{b}.PermFloor, delta(b), pDelta(b));
end
fprintf(['\np_drop is a TWO-TAILED paired permutation test on the drop itself. It is\n' ...
    'the test the two marginal p-values above do NOT give you: a basis can go\n' ...
    'from significant to non-significant without the change being significant.\n' ...
    'Raw pain has no null space, so it has no drop -- that cell is empty, not 0.\n']);

if cfg.DoMulti
    fprintf(['\n\n===== 8-WAY MULTICLASS, ABOVE OWN FLOOR (chance %.3f) =====\n' ...
        'ONLY THE UNCAPPED ROWS ARE EVIDENCE. Eight class means need >=%d ' ...
        'dimensions to\nseparate, so a basis below that cap sits at its floor ' ...
        'whatever it contains --\nits bar is a statement about its ' ...
        'dimensionality, not its content. Those rows\nare kept so this figure ' ...
        'matches section 7, and marked (capped).\n\n'], ...
        fullMC{1}.Chance, nG-1);
    fprintf('%-24s %11s %11s %9s %9s  %s\n','feature set','excess full', ...
        'excess null','drop','p_drop','status');
    for b = 1:nB
        if isempty(fullMC{b}), continue; end
        exF = fullMC{b}.OverallMean - fullMC{b}.PermFloor;
        if capFull(b), st = '(capped)'; else, st = ''; end
        if isempty(nullMC{b})
            fprintf('%-24s %11.3f %11s %9s %9s  %s\n', names{b}, exF, ...
                'n/a','--','--', 'no null space');
            continue
        end
        exN = nullMC{b}.OverallMean - nullMC{b}.PermFloor;
        if capNull(b) && ~capFull(b), st = '(null capped)'; end
        fprintf('%-24s %11.3f %11.3f %9.3f %9.4f  %s\n', names{b}, exF, exN, ...
            deltaMC(b), pDeltaMC(b), st);
    end
    fprintf(['\nThe informative comparison here is ICs vs ICs+products: both clear ' ...
        'the cap\nin BOTH the full and the projected version, so their ' ...
        'before/after contrast\nmeans something. Note the residuals are %d-D ' ...
        'and %d-D respectively, so the\n44-D one again has far more room to ' ...
        'retain -- read each pair internally.\n'], ...
        max(dims(4)-1,0), max(dims(5)-1,0));
end
end

% ==================== helpers ====================
function [d, pd, dn] = paired_delta(F, N, nm)
% Drop in ABOVE-OWN-FLOOR accuracy, tested against the distribution of that
% same drop under the shared permutation.
%
% Excess over the basis's own floor is the only scale on which "full" and
% "null space" are comparable: projecting out a dimension lowers the FLOOR as
% well as the accuracy (a lower-dimensional LDA fits shuffled arm structure
% less easily), so a raw accuracy difference confounds the two.
%
% Two-tailed. The expected direction is a drop, but a basis can land BELOW its
% own floor after projection (CPos+CNeg does), and that is a real outcome, not
% a sign error.
    exF = F.OverallMean - F.PermFloor;
    exN = N.OverallMean - N.PermFloor;
    d = exF - exN; dn = []; pd = NaN;
    % The two decoders name the stored null distribution differently
    % (run_decode_pairwise: PermNullOverall; run_decode_study: PermOverall),
    % so resolve it rather than assuming one of them.
    vF = perm_null_vec(F); vN = perm_null_vec(N);
    if isempty(vF) || isempty(vN), return; end
    if ~isequal(size(F.PermSig), size(N.PermSig)) || ~isequal(F.PermSig, N.PermSig)
        warning('run_basis_nullspace:unpaired', ...
            ['%s: the full and null-space runs drew DIFFERENT label shuffles, ' ...
             'so they are not paired and the difference test is skipped. ' ...
             'Check that both calls share RNG_SEED, N_PERM, N_BOOT and rows.'], nm);
        return
    end
    dn = (vF - F.PermFloor) - (vN - N.PermFloor);
    ok = ~isnan(dn);
    pd = (1 + sum(abs(dn(ok)) >= abs(d))) / (sum(ok) + 1);
end

function v = perm_null_vec(R)
    v = [];
    if isfield(R,'PermNullOverall') && ~isempty(R.PermNullOverall)
        v = R.PermNullOverall(:);          % run_decode_pairwise
    elseif isfield(R,'PermOverall') && ~isempty(R.PermOverall)
        v = R.PermOverall(:);              % run_decode_study
    end
end

function Tt = build_table(full, null, names, dims, delta, pDelta, tag)
    rows = {};
    for b = 1:numel(names)
        F = full{b};
        if isempty(F), continue; end
        if isempty(null{b})
            rows(end+1,:) = {names{b}, dims(b), 0, F.OverallMean, F.OverallSE, ...
                F.PermFloor, F.pOverallUsed, NaN, NaN, NaN, NaN, ...
                F.OverallMean-F.PermFloor, NaN, NaN, NaN}; %#ok<AGROW>
        else
            N = null{b};
            exF = F.OverallMean - F.PermFloor;
            exN = N.OverallMean - N.PermFloor;
            rows(end+1,:) = {names{b}, dims(b), dims(b)-1, F.OverallMean, ...
                F.OverallSE, F.PermFloor, F.pOverallUsed, N.OverallMean, ...
                N.OverallSE, N.PermFloor, N.pOverallUsed, exF, exN, ...
                delta(b), pDelta(b)}; %#ok<AGROW>
        end
    end
    Tt = cell2table(rows,'VariableNames',{'FeatureSet','dims','dimsNull', ...
        'acc_full','se_full','floor_full','p_full', ...
        'acc_null','se_null','floor_null','p_null', ...
        'excess_full','excess_null','drop','p_drop'});
    Tt.retained = Tt.excess_null ./ max(Tt.excess_full, eps);
    Tt.analysis = repmat({tag}, height(Tt), 1);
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
