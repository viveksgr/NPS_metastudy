function R = ws_transfer_decode(T, RS, varargin)
% WS_TRANSFER_DECODE  Does a decoder trained BETWEEN studies point the right way
% WITHIN a person? The control validation of the LOSO decoding approach.
%
%   R = ws_transfer_decode(T, RS, 'COORDS', C5)
%   R = ws_transfer_decode(T, RS, 'COORDS', C5, 'TRAIN', 'loso')
%
% WHY THIS IS A VALIDATION. Every between-study decoding result in the paper is
% confounded with study (scanner, lab, sample): LOSO removes optimism, not bias.
% In a crossover study both arms share scanner, session, lab and PERSON, so any
% study fingerprint the decoder learned adds equally to both arms and cancels in
% the within-subject difference. If the training direction still separates the
% two arms of the same people, in the predicted direction, it carries
% intervention information and not only study identity. Shared baselines cancel
% too: (B - C) - (A - C) = B - A.
%
% For each crossover study (RS from ws_roster), oriented from -> to:
%   1. TRAIN rows ('TRAIN'):
%        'singlearm' (default) every study with only one arm -- no crossover
%                    subject is ever seen in training;
%        'loso'      every study except the test one (adds the other crossovers'
%                    arms; more data for the thin classes).
%   2. Geometry on TRAIN rows only (ws_geometry): standardize, whiten, relief axis.
%   3. Two-class LDA (pooled within-class covariance, uniform priors), trained on
%      the from/to classes in TRAIN rows, in each SPACE:
%        'full'  all k whitened dimensions
%        'null'  the k-1 directions orthogonal to the relief axis
%      w is unit length; score = projection on w, signed so + = toward `to`.
%   4. TEST on both arms of the crossover study.
%
% STATISTICS (all two-tailed)
%   paired (only when RS.paired):
%     dScore_k = score(to-arm_k) - score(from-arm_k)
%     dz       = mean(dScore)/sd(dScore); CI by subject bootstrap
%     accPair  = fraction of subjects with dScore > 0 (chance 0.5)
%     pFlip    = sign-flip permutation of dScore (exact null for "the two arms
%                of a person are exchangeable along w")
%     pRand    = |dz| against |dz| of NRAND random unit directions in the same
%                space: does the TRAINED direction beat an arbitrary one? Arms
%                can differ along many directions, so pFlip alone does not show
%                the decoder learned anything; pRand does.
%   unpaired (every study, pairing not needed; the only test for Atlas):
%     g        Hedges g of arm means on the score; pArm by shuffling arm labels
%              within the study
%     BA       balanced accuracy of the trained classifier on the test study
%              (threshold = midpoint of the TRAINING class means), chance 0.5
%   pooled over paired studies: n-weighted mean dz, joint sign-flip p (each
%   subject flipped independently in every study), study-stratified bootstrap CI,
%   and a pooled pRand (random draw r of every study combined with the same
%   weights). Per-study pRand on |dz| throws away the decoder's SIGN prediction;
%   the pooled version keeps it, because a random direction's sign is arbitrary
%   per study and cancels in the pool while the trained one's accumulates.
%
% Output
%   R.Table   one row per study x space
%   R.Pooled  one row per space
%   R.Subj    {study, space} structs: dScore, dRelief, dReadout (on-axis shift,
%             full space), for the within-subject brain-behaviour analysis
%   R.cfg

p = inputParser;
addParameter(p,'COORDS',{});
addParameter(p,'TRAIN','singlearm');
addParameter(p,'SPACES',{'full','null'});
addParameter(p,'N_PERM',5000);
addParameter(p,'N_BOOT',2000);
addParameter(p,'N_RAND',1000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results;
assert(~isempty(cfg.COORDS),'ws_transfer_decode: COORDS required');
assert(any(strcmp(cfg.TRAIN,{'singlearm','loso'})),'TRAIN must be singlearm|loso');
rng(cfg.RNG_SEED,'twister');

GRP = nps_group_names();
[~,gi] = max(T{:,GRP},[],2); cls = GRP(gi); cls = cls(:);
X = T{:,cfg.COORDS}; relief = analgesia_from_table(T);
sid = T.StudyID;
multi = [RS.study];

nS = numel(RS); nSp = numel(cfg.SPACES);
rows = {}; Subj = cell(nS,nSp);
for s = 1:nS
    te = ismember((1:height(T))', [RS(s).rowsFrom; RS(s).rowsTo]);
    if strcmp(cfg.TRAIN,'singlearm'), tr = ~ismember(sid, multi);
    else,                             tr = sid ~= RS(s).study; end
    G = ws_geometry(X, relief, cls, sid, tr, cfg.COORDS);
    Z = G.apply(X);

    trF = tr & strcmp(cls,RS(s).from); trT = tr & strcmp(cls,RS(s).to);
    assert(sum(trF)>=2 && sum(trT)>=2, 'study %d: too few training rows', RS(s).study);

    for q = 1:nSp
        switch cfg.SPACES{q}
            case 'full', P = eye(size(Z,2));
            case 'null', P = G.Nb;
            otherwise, error('unknown space %s', cfg.SPACES{q});
        end
        Zp = Z*P;
        mF = mean(Zp(trF,:),1); mT = mean(Zp(trT,:),1);
        Sw = cov([Zp(trF,:)-mF; Zp(trT,:)-mT]) + 1e-6*eye(size(Zp,2));
        w  = Sw\(mT-mF)'; w = w/norm(w);
        thr = 0.5*(mF+mT)*w;

        sF = Zp(RS(s).rowsFrom,:)*w; sT = Zp(RS(s).rowsTo,:)*w;
        n  = RS(s).n;

        % ---- unpaired: arm means + classifier accuracy ----
        BA  = 0.5*(mean(sT>thr) + mean(sF<=thr));
        g   = hedges_g(sT, sF);
        lab = [true(n,1); false(n,1)]; sc = [sT; sF]; nul = zeros(cfg.N_PERM,1);
        for r = 1:cfg.N_PERM
            l = lab(randperm(2*n)); nul(r) = hedges_g(sc(l), sc(~l));
        end
        pArm = (1+sum(abs(nul)>=abs(g)))/(cfg.N_PERM+1);

        % ---- paired ----
        dz = NaN; dzCI = [NaN NaN]; accPair = NaN; pFlip = NaN; pRand = NaN; dzR = [];
        d = sT - sF;
        if RS(s).paired
            dz = mean(d)/std(d); accPair = mean(d>0);
            fl = zeros(cfg.N_PERM,1);
            for r = 1:cfg.N_PERM
                dd = d.*sign(rand(n,1)-0.5); fl(r) = mean(dd)/std(dd);
            end
            pFlip = (1+sum(abs(fl)>=abs(dz)))/(cfg.N_PERM+1);
            bs = zeros(cfg.N_BOOT,1);
            for b = 1:cfg.N_BOOT, ii = randi(n,n,1); bs(b) = mean(d(ii))/std(d(ii)); end
            dzCI = prctile(bs,[2.5 97.5]);
            D = Zp(RS(s).rowsTo,:) - Zp(RS(s).rowsFrom,:);
            U = randn(size(Zp,2), cfg.N_RAND); U = U./vecnorm(U);
            DU = D*U; dzR = mean(DU,1)./std(DU,0,1);
            pRand = (1+sum(abs(dzR)>=abs(dz)))/(cfg.N_RAND+1);
            if size(Zp,2) == 1, pRand = NaN; dzR = []; end   % 1-D: every direction is +-w
        end

        % on-axis shift (full space), for brain-behaviour
        dRead = (Z(RS(s).rowsTo,:) - Z(RS(s).rowsFrom,:))*G.what;
        Subj{s,q} = struct('dScore',d,'dRelief',relief(RS(s).rowsTo)-relief(RS(s).rowsFrom), ...
            'dReadout',dRead,'paired',RS(s).paired,'dzRand',dzR(:));

        rows(end+1,:) = {RS(s).study, string(RS(s).paper), string(RS(s).from), string(RS(s).to), ...
            n, RS(s).paired, string(cfg.SPACES{q}), size(Zp,2), ...
            numel(unique(sid(trF))), sum(trF), numel(unique(sid(trT))), sum(trT), ...
            BA, g, pArm, dz, dzCI(1), dzCI(2), accPair, pFlip, pRand}; %#ok<AGROW>
    end
end
R.Table = cell2table(rows, 'VariableNames', {'study','paper','from','to','n','paired', ...
    'space','dims','nStudyTrFrom','nTrFrom','nStudyTrTo','nTrTo', ...
    'BA','g','pArm','dz','dz_lo','dz_hi','accPair','pFlip','pRand'});

% ---- pooled over paired studies ----
pr = {};
for q = 1:nSp
    ks = find([RS.paired]);
    if isempty(ks), continue; end
    ds = cellfun(@(c) c.dScore, Subj(ks,q), 'uni', 0);
    nn = cellfun(@numel, ds); wts = nn/sum(nn);
    stat = @(dc) sum(wts.*cellfun(@(x) mean(x)/std(x), dc));
    obs = stat(ds);
    nul = zeros(cfg.N_PERM,1);
    for r = 1:cfg.N_PERM
        nul(r) = stat(cellfun(@(x) x.*sign(rand(numel(x),1)-0.5), ds, 'uni',0));
    end
    bs = zeros(cfg.N_BOOT,1);
    for b = 1:cfg.N_BOOT
        bs(b) = stat(cellfun(@(x) x(randi(numel(x),numel(x),1)), ds, 'uni',0));
    end
    ci = prctile(bs,[2.5 97.5]);
    accP = mean(cell2mat(cellfun(@(x) x>0, ds, 'uni',0)));
    % Pooled trained-vs-random: draw r of every study combined with the same
    % weights. A random direction's sign is arbitrary in each study, so its
    % pooled dz shrinks toward 0, while the trained direction's predicted sign
    % accumulates -- this is where the decoder's directional prediction is
    % tested against "arms just differ a lot along everything".
    DR = cellfun(@(c) c.dzRand, Subj(ks,q), 'uni', 0);
    if all(~cellfun(@isempty, DR))
        poolR = sum(wts(:)'.*cell2mat(DR'), 2);
        pRandP = (1+sum(abs(poolR)>=abs(obs)))/(numel(poolR)+1);
        rLo = prctile(poolR,2.5); rHi = prctile(poolR,97.5);
    else
        pRandP = NaN; rLo = NaN; rHi = NaN;
    end
    pr(end+1,:) = {string(cfg.SPACES{q}), numel(ks), sum(nn), obs, ci(1), ci(2), accP, ...
        (1+sum(abs(nul)>=abs(obs)))/(cfg.N_PERM+1), rLo, rHi, pRandP}; %#ok<AGROW>
end
R.Pooled = cell2table(pr,'VariableNames',{'space','nStudies','nSubj','dz','dz_lo','dz_hi', ...
    'accPair','pFlip','rand_lo','rand_hi','pRand'});
R.Subj = Subj; R.RS = RS; R.cfg = cfg;

fprintf('\n=== TRANSFER DECODING (train=%s, coords=%s) ===\n', cfg.TRAIN, strjoin(cfg.COORDS,','));
disp(R.Table(:,{'study','paper','from','to','n','paired','space','nTrFrom','nTrTo','BA','g','pArm','dz','dz_lo','dz_hi','accPair','pFlip','pRand'}));
disp(R.Pooled);
end

function g = hedges_g(a, b)
    na = numel(a); nb = numel(b);
    sp = sqrt(((na-1)*var(a) + (nb-1)*var(b))/(na+nb-2));
    J  = 1 - 3/(4*(na+nb)-9);
    g  = J*(mean(a)-mean(b))/sp;
end
