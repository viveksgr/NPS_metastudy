function R = run_decode_per_ic(varargin)
% RUN_DECODE_PER_IC  Which single component separates which intervention?
%
% The pairwise decode (run_decode_pairwise) says WHICH interventions are
% distinguishable; this says IN WHICH COMPONENT. For every component j and
% every intervention pair (a,b) it runs a 1-D, 2-class LDA decode under the
% same leave-one-study-out folds, giving a component x pair map of balanced
% accuracy (chance 0.5), then aggregates each component's 7 pairs per class
% into a component x class map.
%
% WHY SINGLE-COMPONENT RATHER THAN READING THE MULTIVARIATE WEIGHTS
%   The obvious alternative -- take the joint LDA weight vector and call the
%   big entries "the drivers" -- is unsafe. LDA weights are a backward model
%   (filters): a component can carry a large weight while containing no class
%   signal at all, if its role is to cancel noise shared with an informative
%   component (a suppressor), and a genuinely discriminative component can get
%   a near-zero weight when a correlated one already captures it. With
%   correlated ICs that is not a hypothetical. Decoding each component ALONE
%   sidesteps the issue entirely: every cell is the same 1 dimension, and the
%   number means exactly what it says. (For the multivariate complement, use a
%   Haufe-transformed pattern A = Sigma_x * w, not the raw weights.)
%
% EVERY CELL GETS ITS OWN FLOOR. A component's chance level is not 0.5: under
% arm-level label permutation a decoder can still pick up arm structure, and
% how much differs by component and by pair. Floors are therefore estimated
% per cell, and significance is against the cell's own floor.
%
% RELIABILITY IS REPORTED ALONGSIDE. Components differ a lot in arm-level
% ICC (here ~0.02 to ~0.15). A cell in a low-ICC row should not carry an
% interpretive claim however large it looks, so the ICC travels with the row
% label rather than living in a separate table.
%
% Usage
%   R = run_decode_per_ic();                        % LOSO, kept ICs
%   R = run_decode_per_ic('COORDS',{'NPS','SIIPS'});
%   R = run_decode_per_ic('N_PERM',200);            % quicker
%
% Options
%   'MAT','MODE'('loso'|'cv'),'KFOLD','COORDS' (default: ica_kept_coords)
%   'LABELS'  row labels; default the anatomical labels from ica_kept_coords
%   'N_PERM'  arm-level label permutations per cell (default 500; 0 to skip)
%   'PERM'    'arm' (default) or 'subject' -- see run_decode_study for why
%             arm-level is the design-respecting null
%   'N_BOOT'  study bootstrap resamples for the class map (default 1000)
%   'Q'       FDR level across the component x class grid (default 0.05)
%   'RNG_SEED'
%
% Returns
%   .BApair    nC x nPair balanced accuracy, one cell per component x pair
%   .FLpair .Ppair            matching permutation floor and p
%   .BAclass   nC x nGroup, each component's mean over the 7 pairs of a class
%   .FLclass .Pclass .Qclass  floor, permutation p, BH-adjusted p
%   .sigClass  logical, Qclass <= Q
%   .ICC       nC x 1 arm-level ICC(1) per component
%   .coords .labels .pairNames .GRP .PairI .PairJ
%   .TableClass .TablePair     tidy tables for writetable
%
% See also RUN_DECODE_PAIRWISE, PLOTPERICMATRIX, ICA_KEPT_COORDS.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'MODE','loso');
addParameter(p,'KFOLD',5);
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',500);
addParameter(p,'PERM','arm');
addParameter(p,'N_BOOT',1000);
addParameter(p,'Q',0.05);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);
assert(any(strcmpi(cfg.PERM,{'arm','subject'})), ...
    'run_decode_per_ic: PERM must be ''arm'' or ''subject''.');
isLOSO = strcmpi(cfg.MODE,'loso');

GRP = nps_group_names(); nG = numel(GRP);
S = load(cfg.MAT); T = S.tbl2;
if isempty(cfg.COORDS)
    [cfg.COORDS, defLab] = ica_kept_coords(T);
    if isempty(cfg.LABELS), cfg.LABELS = defLab; end
end
C = cfg.COORDS; nC = numel(C);
labels = cfg.LABELS;
if isempty(labels), labels = repmat({''},1,nC); end

D = T{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:nG,GRP); ytrue = string(g);
sid = removecats(categorical(T.StudyID));
X = T{:,C};
N = height(T);

fprintf('=== PER-COMPONENT PAIRWISE DECODE | %s | %d components x %d pairs | chance 0.500 ===\n', ...
    upper(cfg.MODE), nC, nG*(nG-1)/2);

% ---------------- folds; standardization is label-free so cache it ----------
studies = categories(sid);
if isLOSO
    foldTe = arrayfun(@(s) (sid==studies{s}), 1:numel(studies), 'UniformOutput',false);
else
    cvp = cvpartition(removecats(g),'KFold',cfg.KFOLD);
    foldTe = arrayfun(@(f) test(cvp,f), 1:cvp.NumTestSets, 'UniformOutput',false);
end
F = struct('tr',{},'te',{},'Xtr',{},'Xte',{});
for f = 1:numel(foldTe)
    te = foldTe{f}(:); tr = ~te;
    mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0) = 1;
    F(end+1) = struct('tr',tr,'te',te, ...
        'Xtr',(X(tr,:)-mu)./sg,'Xte',(X(te,:)-mu)./sg);   %#ok<AGROW>
end

[ia,ib] = find(triu(ones(nG),1)); nP = numel(ia);
pairNames = arrayfun(@(a,b) sprintf('%s vs %s',GRP{a},GRP{b}), ia, ib, ...
    'UniformOutput',false);

% ---------------- observed ----------------
[BApair, OOF] = all_cells(F, g, GRP, ia, ib, nC);
BAclass = to_class(BApair, ia, ib, nG);

% ---------------- arm-level permutation floors, per cell ----------------
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for a = 1:max(armIdx), armLab(a) = ytrue(find(armIdx==a,1)); end

FLpair = nan(nC,nP); Ppair = nan(nC,nP);
FLclass = nan(nC,nG); Pclass = nan(nC,nG);
if cfg.N_PERM > 0
    fprintf('  permutation floors (%s-level labels, %d reps x %d cells)...\n', ...
        lower(cfg.PERM), cfg.N_PERM, nC*nP);
    nullP = nan(cfg.N_PERM, nC, nP); nullC = nan(cfg.N_PERM, nC, nG);
    for r = 1:cfg.N_PERM
        if strcmpi(cfg.PERM,'arm')
            lp = armLab(randperm(numel(armLab)));
            gp = categorical(lp(armIdx), GRP, GRP);
        else
            gp = g(randperm(N));
        end
        bp = all_cells(F, gp, GRP, ia, ib, nC);
        nullP(r,:,:) = bp;
        nullC(r,:,:) = to_class(bp, ia, ib, nG);
    end
    FLpair  = squeeze(mean(nullP,1,'omitnan'));
    FLclass = squeeze(mean(nullC,1,'omitnan'));
    for i = 1:nC
        for q = 1:nP
            v = nullP(:,i,q); v = v(~isnan(v));
            if ~isempty(v) && ~isnan(BApair(i,q))
                Ppair(i,q) = (1+sum(v >= BApair(i,q)))/(numel(v)+1);
            end
        end
        for q = 1:nG
            v = nullC(:,i,q); v = v(~isnan(v));
            if ~isempty(v) && ~isnan(BAclass(i,q))
                Pclass(i,q) = (1+sum(v >= BAclass(i,q)))/(numel(v)+1);
            end
        end
    end
end

% ---------------- multiplicity: BH and max-statistic FWER ----------------
% BH treats the cells as (positively) dependent but bounds the dependence
% rather than using it. They are in fact heavily dependent -- every pair feeds
% TWO class columns and every column shares all nC component rows -- so BH is
% conservative here. The permutation run already gives the JOINT null across
% the whole grid, so a max-statistic correction is available for free and
% controls FWER exactly under the real dependence. Both are reported; neither
% is chosen after seeing the answer.
Qclass = nan(nC,nG);
ok = ~isnan(Pclass);
if any(ok(:))
    [~, padj] = fdr_benjhoc(Pclass(ok), cfg.Q);
    Qclass(ok) = padj;
end
sigClass = Qclass <= cfg.Q;

Pfwer = nan(nC,nG); maxNull = [];
if cfg.N_PERM > 0
    marg = BAclass - FLclass;                        % observed margin per cell
    nullMarg = nullC - reshape(FLclass,1,nC,nG);     % each draw, same centring
    maxNull = squeeze(max(max(nullMarg,[],2),[],3)); % nPerm x 1 grid maximum
    maxNull = maxNull(~isnan(maxNull));
    for i = 1:nC
        for q = 1:nG
            if ~isnan(marg(i,q))
                Pfwer(i,q) = (1+sum(maxNull >= marg(i,q)))/(numel(maxNull)+1);
            end
        end
    end
end
sigFWER = Pfwer <= cfg.Q;

% ---------------- bootstrap over studies (class map) ----------------
SEclass = nan(nC,nG);
if cfg.N_BOOT > 0
    us = categories(sid);
    bootC = nan(cfg.N_BOOT,nC,nG);
    for b = 1:cfg.N_BOOT
        pick = us(randi(numel(us), numel(us), 1));
        keepRow = false(N,1);
        for i = 1:numel(pick), keepRow = keepRow | (sid==pick{i}); end
        bp = nan(nC,nP);
        for i = 1:nC
            for q = 1:nP
                o = OOF{i,q};
                bp(i,q) = ba_from_parts(o.yhat, o.scored & keepRow, o.pos, o.neg);
            end
        end
        bootC(b,:,:) = to_class(bp, ia, ib, nG);
    end
    SEclass = squeeze(std(bootC,0,1,'omitnan'));
end

% ---------------- arm-level ICC per component ----------------
arm = removecats(categorical(armKey));
ICC = nan(nC,1);
Xz = zscore(X);
for i = 1:nC, ICC(i) = icc1(Xz(:,i), arm); end

% ---------------- pack ----------------
R = struct();
R.BApair=BApair; R.FLpair=FLpair; R.Ppair=Ppair;
R.BAclass=BAclass; R.FLclass=FLclass; R.Pclass=Pclass; R.Qclass=Qclass;
R.sigClass=sigClass; R.SEclass=SEclass; R.ICC=ICC;
R.Pfwer=Pfwer; R.sigFWER=sigFWER; R.maxNull=maxNull;
% keep the joint nulls so the grid can be re-corrected without a re-run
if cfg.N_PERM > 0, R.nullClass=nullC; R.nullPair=nullP; end
R.coords=C; R.labels=labels; R.pairNames=pairNames; R.GRP=GRP;
R.PairI=ia; R.PairJ=ib; R.cfg=cfg; R.mode=cfg.MODE;

R.TableClass = build_table(BAclass, FLclass, Pclass, Qclass, C, labels, ICC, GRP);
R.TablePair  = build_table(BApair,  FLpair,  Ppair,  nan(size(Ppair)), C, labels, ICC, pairNames);

% ---------------- report ----------------
fprintf('\ncomponent x class mean balanced accuracy (7 pairs each), cells above own floor marked\n');
fprintf('%-6s %-11s %5s |', 'IC','label','ICC');
for k = 1:nG, fprintf(' %8s', GRP{k}(1:min(8,end))); end
fprintf('\n');
for i = 1:nC
    fprintf('%-6s %-11s %5.3f |', C{i}, labels{i}, ICC(i));
    for k = 1:nG
        mk = ' '; if sigClass(i,k), mk = '*'; end
        fprintf(' %7.3f%s', BAclass(i,k), mk);
    end
    fprintf('\n');
end
fprintf('\n* = FDR q<=%.2f over the %d component x class cells (own arm-level floor).\n', cfg.Q, nC*nG);
fprintf('mean floor across cells = %.3f (range %.3f-%.3f)\n', ...
    mean(FLclass(:),'omitnan'), min(FLclass(:)), max(FLclass(:)));
fprintf('cells surviving BH-FDR       : %d of %d  (best q=%.3f)\n', ...
    sum(sigClass(:)), nC*nG, min(Qclass(:)));
if cfg.N_PERM > 0
    fprintf('cells surviving max-stat FWER: %d of %d  (best p_fwer=%.3f)\n', ...
        sum(sigFWER(:)), nC*nG, min(Pfwer(:)));
    fprintf('max-stat null: grid-maximum margin exceeds %.3f in 5%% of permutations\n', ...
        prctile(maxNull,95));
end
end

% ==================== helpers ====================
function [BA, OOF] = all_cells(F, g, GRP, ia, ib, nC)
    nP = numel(ia); BA = nan(nC,nP);
    keep = nargout > 1;
    if keep, OOF = cell(nC,nP); end
    ys = string(g);
    for q = 1:nP
        pos = (ys==GRP{ia(q)}); neg = (ys==GRP{ib(q)});
        for i = 1:nC
            [BA(i,q), yh, sc] = decode_1d(F, pos, neg, i);
            if keep
                OOF{i,q} = struct('yhat',yh,'scored',sc,'pos',pos,'neg',neg);
            end
        end
    end
end

function [ba, yhat, scored] = decode_1d(F, pos, neg, j)
% One component, one pair: 1-D LDA with uniform priors (threshold at the
% midpoint of the two projected class means).
    n = numel(pos);
    yhat = false(n,1); scored = false(n,1);
    for f = 1:numel(F)
        tr = F(f).tr; te = F(f).te;
        trP = tr & pos; trN = tr & neg;
        if sum(trP) < 2 || sum(trN) < 2, continue; end
        teP = te & pos; teN = te & neg;
        if ~any(teP) && ~any(teN), continue; end
        iTr = cumsum(tr); iTe = cumsum(te);
        a = F(f).Xtr(iTr(trP), j); b = F(f).Xtr(iTr(trN), j);
        thr = 0.5*(mean(a)+mean(b));
        s = sign(mean(a)-mean(b)); if s==0, s = 1; end
        idx = find(teP | teN);
        v = F(f).Xte(iTe(teP | teN), j);
        yhat(idx) = (s*v) > (s*thr);
        scored(idx) = true;
    end
    ba = ba_from_parts(yhat, scored, pos, neg);
end

function M = to_class(BApair, ia, ib, nG)
% Each component's mean over the pairs a class takes part in.
    nC = size(BApair,1); M = nan(nC,nG);
    for k = 1:nG
        sel = (ia==k)|(ib==k);
        M(:,k) = mean(BApair(:,sel),2,'omitnan');
    end
end

function ba = ba_from_parts(yhat, scored, pos, neg)
    mp = scored & pos; mn = scored & neg;
    if ~any(mp) || ~any(mn), ba = NaN; return, end
    ba = 0.5*(mean(yhat(mp)) + mean(~yhat(mn)));
end

function v = icc1(x, grp)
% One-way random-effects ICC(1) with unequal group sizes, (F-1)/(F+n0-1).
    grp = removecats(categorical(grp));
    [~, tb] = anova1(x, cellstr(grp), 'off');
    Fv = tb{2,5};
    ni = splitapply(@numel, x, findgroups(grp));
    Nn = sum(ni); kk = numel(ni);
    n0 = (Nn - sum(ni.^2)/Nn)/(kk-1);
    v = (Fv-1)/(Fv+n0-1);
end

function Tt = build_table(BA, FL, P, Q, C, labels, ICC, colNames)
    [nC,nK] = size(BA);
    comp = repmat(C(:),nK,1);
    lab  = repmat(labels(:),nK,1);
    icc  = repmat(ICC(:),nK,1);
    tgt  = reshape(repmat(colNames(:)',nC,1),[],1);
    Tt = table(comp, lab, icc, tgt, BA(:), FL(:), P(:), Q(:), ...
        'VariableNames',{'Component','Label','ICC','Target','BalAcc','PermFloor','p_perm','q_FDR'});
end
