function R = ws_fingerprint(T, RS, varargin)
% WS_FINGERPRINT  Is a person's position in each subspace stable across the two
% arms of a crossover? (Trait vs state, per subspace.)
%
%   R = ws_fingerprint(T, RS, 'COORDS', C5)
%   R = ws_fingerprint(T, RS, 'COORDS', C5, 'ROI', contrastCells)
%
% Uses only RS(s).paired studies: row k of both arms must be the same person.
%
% For each study: geometry (standardize, whiten, relief axis) fit on every OTHER
% study, so the axis never sees this study's relief. Then CENTRE EACH ARM on its
% own mean -- mandatory: without it a shared study/arm shape makes every
% subject look like every other subject's twin (earlier whole-profile "trait"
% r=0.95 vs between-person 0.87 was exactly that).
%
% SUBSPACES compared (all in whitened space, where residual noise is isotropic,
% so a random direction is a fair comparison):
%   full     all k dimensions
%   null     the k-1 directions orthogonal to the relief axis
%   readout  the relief axis alone (1-D)
%   rnull    k-1 dims left after removing a RANDOM direction  (N_RAND draws)
%   r1       one RANDOM direction                             (N_RAND draws)
%   roi      raw ROI contrast maps, arm-centred (if 'ROI' given) -- a ceiling,
%            and the indicator of a SHARED TERM between the two arm contrasts
%
% STATISTICS (rotation-invariant inside each subspace, so the arbitrary choice of
% null-space axes cannot change them)
%   cong   trait congruence = sum(A.*B) / sqrt(sum(A.^2) sum(B.^2)) over all
%          subjects and dims of the subspace (A, B = arm-centred n x d). For 1-D
%          it is the Pearson r across people. It is a per-dimension average, so
%          1-D and 8-D values are on the same scale.
%   idAcc  fingerprint identification: for each subject, is their other-arm
%          vector the nearest (Euclidean) of all n? Averaged over both
%          directions. Chance 1/n. NOT dimension-fair (more dims, easier ID) --
%          compare null with rnull, readout with r1, never null with readout.
%   rank   mean percentile of the own match among the n candidates (chance 0.5)
%   null:  shuffle the pairing within study (N_PERM); pooled = n-weighted mean
%          over studies with the SAME shuffle index in each, so pooled p is exact.
%   vs random: null - mean(rnull), readout - mean(r1), with the percentile of
%          the observed value inside the random distribution.
%
% READING IT. cong(null) > cong(rnull) => the null space is MORE person-specific
% than an arbitrary subspace of the same size. cong(null) ~ cong(rnull) => people
% are stable in whitened IC space generally (anatomy, vasculature, scanner-in-
% person) and nothing is special about the null space. A high ROI cong with
% low IC cong usually means a shared baseline condition, not a trait.

p = inputParser;
addParameter(p,'COORDS',{});
addParameter(p,'ROI',[]);
addParameter(p,'N_PERM',5000);
addParameter(p,'N_RAND',500);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results; rng(cfg.RNG_SEED,'twister');

GRP = nps_group_names();
[~,gi] = max(T{:,GRP},[],2); cls = GRP(gi); cls = cls(:);
X = T{:,cfg.COORDS}; relief = analgesia_from_table(T); sid = T.StudyID;
k = numel(cfg.COORDS);

ks = find([RS.paired]);
SP = {'full','null','readout','roi'};
obs = nan(numel(ks), numel(SP), 3);            % study x space x {cong,idAcc,rank}
nulC = nan(numel(ks), numel(SP), cfg.N_PERM);  % pairing-shuffle null of cong
nulI = nan(numel(ks), numel(SP), cfg.N_PERM);  % ... of idAcc
rndC = nan(numel(ks), 2, cfg.N_RAND);          % rnull / r1 cong
rndI = nan(numel(ks), 2, cfg.N_RAND);
nVec = [RS(ks).n]';
perIC = nan(numel(ks), k);
PERM = cell(numel(ks),1);

for i = 1:numel(ks)
    s = ks(i); n = RS(s).n;
    G = ws_geometry(X, relief, cls, sid, sid ~= RS(s).study, cfg.COORDS);
    A = G.apply(X(RS(s).rowsFrom,:)); B = G.apply(X(RS(s).rowsTo,:));
    A = A - mean(A,1); B = B - mean(B,1);
    perIC(i,:) = diag(corr(X(RS(s).rowsFrom,:)-mean(X(RS(s).rowsFrom,:)), ...
                           X(RS(s).rowsTo,:)  -mean(X(RS(s).rowsTo,:))))';

    PERM{i} = zeros(n, cfg.N_PERM);
    for r = 1:cfg.N_PERM, PERM{i}(:,r) = randperm(n)'; end

    for q = 1:numel(SP)
        switch SP{q}
            case 'full',    a = A; b = B;
            case 'null',    a = A*G.Nb; b = B*G.Nb;
            case 'readout', a = A*G.what; b = B*G.what;
            case 'roi'
                if isempty(cfg.ROI), continue; end
                a = cfg.ROI{RS(s).ivFrom}; b = cfg.ROI{RS(s).ivTo};
                ok = all(isfinite(a),1) & all(isfinite(b),1);
                a = a(:,ok) - mean(a(:,ok),1); b = b(:,ok) - mean(b(:,ok),1);
        end
        [obs(i,q,1), obs(i,q,2), obs(i,q,3)] = fp_stats(a, b);
        for r = 1:cfg.N_PERM
            [nulC(i,q,r), nulI(i,q,r)] = fp_stats(a, b(PERM{i}(:,r),:));
        end
    end

    U = randn(k, cfg.N_RAND); U = U./vecnorm(U);
    for r = 1:cfg.N_RAND
        Nu = null(U(:,r)');
        [rndC(i,1,r), rndI(i,1,r)] = fp_stats(A*Nu, B*Nu);
        [rndC(i,2,r), rndI(i,2,r)] = fp_stats(A*U(:,r), B*U(:,r));
    end
end

% ---- per-study + pooled table ----
wts = nVec/sum(nVec);
rows = {};
labels = [arrayfun(@(s) string(RS(s).paper), ks(:)); "POOLED"];
for i = 1:numel(ks)+1
    if i <= numel(ks), sel = i; w = 1; nn = nVec(i); chance = 1/nVec(i);
    else,              sel = 1:numel(ks); w = wts; nn = sum(nVec); chance = sum(wts./nVec); end
    agg  = @(M) squeeze(sum(w(:).*M(sel,:,:),1));        % weighted over studies
    oC = agg(obs(:,:,1)); oI = agg(obs(:,:,2)); oR = agg(obs(:,:,3));
    nC = agg(nulC); nI = agg(nulI);
    rC = agg(rndC); rI = agg(rndI);
    nC = reshape(nC, numel(SP), []); nI = reshape(nI, numel(SP), []);
    rC = reshape(rC, 2, []); rI = reshape(rI, 2, []);
    for q = 1:numel(SP)
        if isnan(oC(q)), continue; end
        pC = (1+sum(abs(nC(q,:))>=abs(oC(q))))/(cfg.N_PERM+1);
        pI = (1+sum(nI(q,:)>=oI(q)))/(cfg.N_PERM+1);
        switch SP{q}
            case 'null',    rr = 1;
            case 'readout', rr = 2;
            otherwise,      rr = 0;
        end
        if rr
            dC = oC(q) - mean(rC(rr,:)); pctC = mean(rC(rr,:) < oC(q));
            dI = oI(q) - mean(rI(rr,:)); pctI = mean(rI(rr,:) < oI(q));
            rLo = prctile(rC(rr,:),2.5); rHi = prctile(rC(rr,:),97.5);
        else
            dC = NaN; pctC = NaN; dI = NaN; pctI = NaN; rLo = NaN; rHi = NaN;
        end
        rows(end+1,:) = {labels(i), nn, string(SP{q}), oC(q), pC, oI(q), chance, pI, oR(q), ...
                         dC, rLo, rHi, pctC, dI, pctI}; %#ok<AGROW>
    end
end
R.Table = cell2table(rows,'VariableNames',{'study','n','space','cong','p_cong', ...
    'idAcc','idChance','p_id','rank','cong_minus_rand','rand_lo','rand_hi','pct_in_rand', ...
    'id_minus_rand','id_pct_in_rand'});
R.perIC = array2table(perIC,'VariableNames',cfg.COORDS,'RowNames',cellstr(labels(1:end-1)));
R.obs = obs; R.rndC = rndC; R.rndI = rndI; R.nulC = nulC; R.SP = SP;
R.studies = labels(1:end-1); R.n = nVec; R.cfg = cfg;

fprintf('\n=== FINGERPRINTING (paired studies: %s) ===\n', strjoin(cellstr(labels(1:end-1)),', '));
disp(R.Table);
fprintf('cross-arm r per component (arm-centred, raw ICs):\n'); disp(R.perIC);
end

function [cong, idAcc, rnk] = fp_stats(a, b)
    cong = sum(a.*b,'all')/sqrt(sum(a.^2,'all')*sum(b.^2,'all'));
    if nargout < 2, return; end
    D = sqrt(max(sum(a.^2,2) + sum(b.^2,2)' - 2*(a*b'),0));   % D(i,j)=||a_i-b_j||
    n = size(D,1); own = diag(D);
    [~,j1] = min(D,[],2); [~,j2] = min(D,[],1);
    idAcc = 0.5*(mean(j1==(1:n)') + mean(j2(:)==(1:n)'));
    if nargout > 2
        rk = 0.5*(mean(D > own,2) + mean(D > own',1)');     % fraction farther than own
        rnk = mean(rk)*n/(n-1);                              % own excluded from candidates
    end
end
