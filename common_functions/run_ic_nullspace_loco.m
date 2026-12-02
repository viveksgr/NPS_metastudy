function R = run_ic_nullspace_loco(varargin)
% RUN_IC_NULLSPACE_LOCO  Which components does null-space DECODING actually
%                        need? Leave one component out, before the projection.
%
% The accuracy-based companion of run_ic_nullspace. That function asks what
% the null-space decoders RELY ON (their activation pattern). This asks what
% decoding accuracy DEPENDS ON: remove component j, rebuild the geometry
% without it, and see how much pairwise decoding is lost. The two can differ:
% a component the decoder leans on can be redundant with others, so that
% removing it costs nothing.
%
% WHY THE COMPONENT IS REMOVED *BEFORE* THE PROJECTION. The projected data
% X_null have rank k-1 in k columns, so any k-1 of its columns span the same
% (k-1)-dimensional space. Dropping a COLUMN of X_null therefore removes no
% information and every component would come out with zero importance -- a
% degenerate result that looks like a real one. Instead, for each j:
%
%   1. start from the k-1 components other than j
%   2. standardise, whiten by the within-cell residual covariance, refit the
%      relief axis w_hat IN THAT (k-1)-D SPACE, project it out
%   3. decode the resulting (k-2)-D null space pairwise, LOSO
%
% and compare with the same pipeline on all k components (whose null-space
% result is section 1.1's IC row exactly; checked below). The same is done
% for the full space, without projection, as a reference.
%
% STATISTIC. importance_j = excess(all k) - excess(without j), where excess =
% accuracy - that run's own permutation floor (removing a dimension lowers the
% floor too, exactly as in run_basis_nullspace). Positive = decoding needs j.
%
% INFERENCE. Every run shares RNG_SEED, rows, arm structure, N_PERM and N_BOOT,
% so permutation replicate r is the SAME arm-level label shuffle in every run
% (verified by fingerprint) and bootstrap draw b resamples the SAME studies.
% The drop is therefore tested PAIRED: two-tailed, against the distribution of
% the same drop recomputed within each permutation replicate; its error bar is
% the SD of the paired bootstrap difference. No component is tested against
% chance on its own -- only the change.
%
% Usage
%   R = run_ic_nullspace_loco();
%   R = run_ic_nullspace_loco('N_PERM',2000,'N_BOOT',1000);
%   plotICNullspaceLoco(R, 'What null-space decoding needs');
%
% Options
%   'MAT','COORDS','LABELS','N_PERM'(2000),'N_BOOT'(1000),'RNG_SEED'(7)
%
% Returns
%   .dropNull .pNull .seNull    per component, null space
%   .dropFull .pFull .seFull    per component, full space
%   .base                       struct: full / null decode on all k components
%   .loco                       cell: full / null decode without each component
%   .coords .labels .Table
%
% See also RUN_IC_NULLSPACE, RUN_BASIS_NULLSPACE, RUN_DECODE_PAIRWISE.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',2000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; labels = cfg.LABELS;
if isempty(C), [C, defLab] = ica_kept_coords(T); if isempty(labels), labels = defLab; end, end
if isempty(labels), labels = repmat({''},1,numel(C)); end
k = numel(C);

D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(T.StudyID));
relief = analgesia_from_table(T);
hasB = ~isnan(relief);

fprintf('=== LEAVE-ONE-COMPONENT-OUT: what null-space decoding needs ===\n');
fprintf('%d components | %d decodes (%d perms, %d boots each)\n\n', k, 2*(k+1), cfg.N_PERM, cfg.N_BOOT);

fprintf('--- all %d components ---\n', k);
base = decode_pair(T, C, g, sid, relief, hasB, cfg);
fprintf('    full %.4f (floor %.4f) | null %.4f (floor %.4f)\n', ...
    base.full.OverallMean, base.full.PermFloor, base.null.OverallMean, base.null.PermFloor);

loco = cell(k,1);
for j = 1:k
    V = C([1:j-1, j+1:k]);
    fprintf('--- without %s %s ---\n', C{j}, labels{j});
    loco{j} = decode_pair(T, V, g, sid, relief, hasB, cfg);
    fprintf('    full %.4f (floor %.4f) | null %.4f (floor %.4f)\n', ...
        loco{j}.full.OverallMean, loco{j}.full.PermFloor, ...
        loco{j}.null.OverallMean, loco{j}.null.PermFloor);
end

dropNull = nan(k,1); pNull = nan(k,1); seNull = nan(k,1);
dropFull = nan(k,1); pFull = nan(k,1); seFull = nan(k,1);
for j = 1:k
    [dropNull(j), pNull(j), seNull(j)] = paired_drop(base.null, loco{j}.null);
    [dropFull(j), pFull(j), seFull(j)] = paired_drop(base.full, loco{j}.full);
end

R = struct('dropNull',dropNull,'pNull',pNull,'seNull',seNull, ...
    'dropFull',dropFull,'pFull',pFull,'seFull',seFull, ...
    'base',base,'loco',{loco},'coords',{C},'labels',{labels},'cfg',cfg);
R.excessNullAll = base.null.OverallMean - base.null.PermFloor;
R.excessFullAll = base.full.OverallMean - base.full.PermFloor;
R.Table = table(C(:), labels(:), dropFull, seFull, pFull, dropNull, seNull, pNull, ...
    dropNull./R.excessNullAll, ...
    'VariableNames',{'Component','Label','drop_full','se_full','p_full', ...
    'drop_null','se_null','p_null','share_of_null_excess'});

fprintf('\n===== DROP IN ABOVE-FLOOR PAIRWISE ACCURACY WHEN A COMPONENT IS REMOVED =====\n');
fprintf('all-component excess: full %+.4f | null space %+.4f\n\n', R.excessFullAll, R.excessNullAll);
fprintf('%-6s %-10s | %9s %7s %7s | %9s %7s %7s %8s\n','IC','label', ...
    'drop full','SE','p','drop null','SE','p','% null');
[~,o] = sort(dropNull,'descend');
for z = 1:k
    j = o(z);
    fprintf('%-6s %-10s | %+9.4f %7.4f %7.4f | %+9.4f %7.4f %7.4f %7.0f%%\n', C{j}, labels{j}, ...
        dropFull(j), seFull(j), pFull(j), dropNull(j), seNull(j), pNull(j), ...
        100*dropNull(j)/R.excessNullAll);
end
fprintf(['\nPositive = decoding is WORSE without that component. A drop near zero means\n' ...
    'the remaining components carry the same information (redundancy), NOT that the\n' ...
    'component is uninformative -- compare with its activation pattern\n' ...
    '(run_ic_nullspace), which says how much the decoder leans on it.\n' ...
    'Drops need not sum to the total: shared information is lost by no single removal.\n']);
end

% ==================== helpers ====================
function out = decode_pair(T, V, g, sid, relief, hasB, cfg)
% Full and null-space pairwise decoding of one component set, with the same
% geometry as run_basis_nullspace and identical seeds/permutations.
    Xb  = zscore(T{:,V});
    Sig = resid_cov(Xb, g, sid);
    Wm  = inv_sqrtm(Sig); Wi = Sig^0.5;
    Z   = Xb*Wm;
    w   = fit_readout(Z(hasB,:), relief(hasB), sid(hasB), V);
    Xn  = (Z - (Z*w)*w')*Wi;
    Tn  = T;
    for j = 1:numel(V), Tn.(V{j}) = Xn(:,j); end
    args = {'N_PERM',cfg.N_PERM,'PERM','arm','N_BOOT',cfg.N_BOOT,'RNG_SEED',cfg.RNG_SEED};
    evalc('out.full = run_decode_pairwise(''TBL'',T, ''COORDS'',V,args{:});');
    evalc('out.null = run_decode_pairwise(''TBL'',Tn,''COORDS'',V,args{:});');
    out.what = w;
end

function [d, p, se] = paired_drop(A, B)
% Drop in excess-over-own-floor from A (all components) to B (one removed),
% tested on the shared permutation replicates, SE from the shared bootstrap.
    assert(isequal(A.PermSig, B.PermSig), ...
        ['run_ic_nullspace_loco: runs drew different label shuffles, so the ' ...
         'drop cannot be tested paired. Check RNG_SEED / N_BOOT / N_PERM / rows.']);
    d  = (A.OverallMean - A.PermFloor) - (B.OverallMean - B.PermFloor);
    dn = (A.PermNullOverall - A.PermFloor) - (B.PermNullOverall - B.PermFloor);
    ok = ~isnan(dn);
    p  = (1 + sum(abs(dn(ok)) >= abs(d))) / (sum(ok) + 1);
    se = std(A.BootOverall - B.BootOverall, 'omitnan');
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
