function R = ws_switch_geometry(T, RS, varargin)
% WS_SWITCH_GEOMETRY  Where does each crossover's within-person switch point, and
% do different studies' switches point the same way?
%
%   R = ws_switch_geometry(T, RS, 'COORDS', C5)
%
% ONE COMMON SPACE. Geometry is fit on the SINGLE-ARM studies only, so every
% crossover's switch is expressed in the same whitened coordinates and the same
% relief axis, and none of them helped define it. (Per-study LOSO geometry would
% give each study its own axes and make cross-study angles meaningless.)
%
% Switch vector for study s, from -> to (orientation fixed in ws_roster):
%   m_s = mean(to-arm) - mean(from-arm)   (whitened). This needs NO pairing;
%   pairing only changes the null (sign-flip if paired, arm-label shuffle if not).
%
% Per study
%   onShift   m'what: signed shift along the relief axis; pOn (two-tailed)
%   nullNorm  |m projected off the axis|;                  pNull (one-tailed: a norm)
%   fOn       share of |m|^2 on the axis, bootstrap CI, vs ISOTROPIC 1/k. This is
%             the dimension-counting reference -- a random direction puts 1/k of
%             its energy on any one axis, so fOn = 0.2 at k=9 is MORE than
%             chance, not "mostly off-axis".
% Across studies
%   cosFull / cosNull  cosine between switch vectors, full and null space;
%   pCos* two-tailed against independent within-study nulls.
%   Orientation matters for the sign: 2 and 4 are both X -> Remifentanil, 6 and 8
%   both X -> Control, so those two pairs have a predicted POSITIVE cosine.

p = inputParser;
addParameter(p,'COORDS',{});
addParameter(p,'N_PERM',5000);
addParameter(p,'N_BOOT',2000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results; rng(cfg.RNG_SEED,'twister');

GRP = nps_group_names();
[~,gi] = max(T{:,GRP},[],2); cls = GRP(gi); cls = cls(:);
X = T{:,cfg.COORDS}; relief = analgesia_from_table(T); sid = T.StudyID;
k = numel(cfg.COORDS); nS = numel(RS);

G = ws_geometry(X, relief, cls, sid, ~ismember(sid,[RS.study]), cfg.COORDS);
w = G.what; Pn = eye(k) - w*w';

M = zeros(k,nS); Mnull = zeros(k,nS,cfg.N_PERM); rows = {};
for s = 1:nS
    A = G.apply(X(RS(s).rowsFrom,:)); B = G.apply(X(RS(s).rowsTo,:)); n = RS(s).n;
    m = (mean(B,1)-mean(A,1))'; M(:,s) = m;
    % null switch vectors
    for r = 1:cfg.N_PERM
        if RS(s).paired
            f = sign(rand(n,1)-0.5); Mnull(:,s,r) = mean((B-A).*f,1)';
        else
            AB = [A;B]; ii = randperm(2*n);
            Mnull(:,s,r) = (mean(AB(ii(1:n),:),1) - mean(AB(ii(n+1:end),:),1))';
        end
    end
    on = w'*m; nn = norm(Pn*m); fOn = on^2/sum(m.^2);
    nOn = squeeze(w'*squeeze(Mnull(:,s,:)));
    nNn = vecnorm(Pn*squeeze(Mnull(:,s,:)));
    bs = zeros(cfg.N_BOOT,1);
    for b = 1:cfg.N_BOOT
        if RS(s).paired, ii = randi(n,n,1); mb = mean(B(ii,:)-A(ii,:),1)';
        else, mb = (mean(B(randi(n,n,1),:),1) - mean(A(randi(n,n,1),:),1))'; end
        bs(b) = (w'*mb)^2/sum(mb.^2);
    end
    ci = prctile(bs,[2.5 97.5]);
    rows(end+1,:) = {RS(s).study, string(RS(s).paper), string(RS(s).from), string(RS(s).to), n, ...
        RS(s).paired, norm(m), on, (1+sum(abs(nOn)>=abs(on)))/(cfg.N_PERM+1), ...
        nn, (1+sum(nNn>=nn))/(cfg.N_PERM+1), fOn, ci(1), ci(2), 1/k, ...
        mean(relief(RS(s).rowsTo)-relief(RS(s).rowsFrom),'omitnan')}; %#ok<AGROW>
end
R.Table = cell2table(rows,'VariableNames',{'study','paper','from','to','n','paired', ...
    'norm','onShift','pOn','nullNorm','pNull','fOn','fOn_lo','fOn_hi','fIso','dRelief'});

cosf = @(a,b) (a'*b)/(norm(a)*norm(b));
R.cosFull = nan(nS); R.cosNull = nan(nS); R.pCosFull = nan(nS); R.pCosNull = nan(nS);
for a = 1:nS
    for b = a+1:nS
        cF = cosf(M(:,a),M(:,b)); cN = cosf(Pn*M(:,a),Pn*M(:,b));
        nF = arrayfun(@(r) cosf(Mnull(:,a,r),Mnull(:,b,r)), 1:cfg.N_PERM);
        nN = arrayfun(@(r) cosf(Pn*Mnull(:,a,r),Pn*Mnull(:,b,r)), 1:cfg.N_PERM);
        R.cosFull(a,b) = cF; R.cosFull(b,a) = cF;
        R.cosNull(a,b) = cN; R.cosNull(b,a) = cN;
        R.pCosFull([a b],[b a]) = (1+sum(abs(nF)>=abs(cF)))/(cfg.N_PERM+1);
        R.pCosNull([a b],[b a]) = (1+sum(abs(nN)>=abs(cN)))/(cfg.N_PERM+1);
    end
end
lab = arrayfun(@(s) sprintf('%s (%s>%s)', RS(s).paper, RS(s).from, RS(s).to), 1:nS, 'uni', 0);
R.labels = lab; R.M = M; R.what = w; R.cfg = cfg;

% long-format pair table for the CSV (values never go on the heatmap)
pr = {};
for a = 1:nS, for b = a+1:nS
    pr(end+1,:) = {string(lab{a}), string(lab{b}), R.cosFull(a,b), R.pCosFull(a,b), ...
                   R.cosNull(a,b), R.pCosNull(a,b)}; %#ok<AGROW>
end, end
R.Pairs = cell2table(pr,'VariableNames',{'studyA','studyB','cosFull','pFull','cosNull','pNull'});

fprintf('\n=== SWITCH GEOMETRY (common single-arm geometry) ===\n');
disp(R.Table); disp(R.Pairs);
end
