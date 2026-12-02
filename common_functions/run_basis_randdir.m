function R = run_basis_randdir(varargin)
% RUN_BASIS_RANDDIR  Is the relief axis SPECIAL, or is it just a direction?
%
% The dimension-fair control for run_basis_nullspace. That analysis removes
% each basis's own relief axis w_hat and finds the retained fraction tracks
% residual dimensionality almost perfectly:
%
%   NPS+SIIPS  2 -> 1 dims    7% retained
%   CPos+CNeg  2 -> 1 dims  -27% retained
%   ICs        9 -> 8 dims   71% retained
%   ICs+prod  45 -> 44 dims  95% retained
%
% Read across bases, that table is indistinguishable from "a 44-dimensional
% space does not notice losing one direction." This function removes a RANDOM
% unit direction instead, many times, and asks whether removing w_hat costs
% more than removing an arbitrary direction FROM THE SAME SPACE. That turns an
% unfair across-basis comparison into a fair within-basis one.
%
% THE FLOOR CANCELS, which is why this is cheap. The w_hat-removed and the
% random-removed decoders have the same residual dimensionality, the same rows,
% the same LOSO folds and the same arm structure, so they share a permutation
% floor to within sampling noise. The statistic is therefore a plain comparison
% of accuracies and needs NO permutation per draw -- each draw is one
% cross-validated pass. (This is exactly why run_basis_nullspace DID need the
% floor: there the two sides differ in dimensionality.)
%
% THE HEADLINE NUMBER is the DIMENSION-FAIR RETAINED FRACTION, which needs the
% null-space permutation floors from run_basis_nullspace passed in via
% 'NullFloor'. The analogue of run_basis_nullspace's retained fraction is
%
%   retained_vs_full   = (acc_whatRemoved - floor) / (acc_full - floor)
%
% with ONE floor -- the null-space floor -- on both terms, so that the only
% thing differing between this column and the next is the accuracy in the
% denominator. It is therefore NOT bit-identical to run_basis_nullspace's
% `retained`, which subtracts each run's OWN floor (full floor in the
% denominator); the two differ by <=0.7 points on this dataset (CPos+CNeg
% -28.0% here vs -27.3% there). Its denominator uses the FULL d-dimensional
% basis, so it is the column that carries the dimensionality confound.
% Replacing that denominator with a dimension-MATCHED one gives
%
%   retained_vs_random = (acc_whatRemoved - floor) / (mean acc_randRemoved - floor)
%
% -- both sides now (d-1)-dimensional. If the two columns agree, the retained
% fraction was never a dimensionality artifact. That comparison, not a p-value,
% is what this function exists to produce.
%
% A SECONDARY number is the cost ratio
%
%   costRatio = (acc_full - acc_whatRemoved) / (acc_full - mean acc_randRemoved)
%
% how many times more a basis loses to deleting its relief axis than to
% deleting an arbitrary direction of the same space.
%
% DO NOT LEAN ON THE RANK p. Deleting different directions from a 2-D space
% leaves wildly different 1-D residuals (sd of accuracy ~0.05 for NPS+SIIPS),
% so the random-direction distribution is wide and w_hat sits inside it even
% when it is the costliest direction by a factor of several. The p is reported
% for completeness; the retained-fraction comparison is the result.
%
% TWO NULLS ARE IMPLEMENTED.
%   'sphere'  (default) directions uniform on the unit sphere of the whitened
%             space. Answers the dimensionality question directly, which is
%             what this control is for.
%   'shuffle' w_hat refit against ARM-SHUFFLED relief. Stricter, and closes
%             the one loophole 'sphere' leaves open: w_hat is a FITTED
%             direction and a fitted direction may align with structured,
%             high-variance directions in a way an arbitrary one does not.
%             Slower (one LME per draw). Run it if a reviewer asks; the
%             loophole is second-order here because w_hat is fit to RELIEF,
%             not to the decoded quantity (intervention).
%
% RNG WARNING, the reason directions are pre-generated. run_decode_pairwise
% calls rng(RNG_SEED) at its top, so it RESETS the global stream on every call.
% Drawing a direction inside the loop would silently return the identical
% direction on every iteration after the first, and the null would collapse to
% a spike with no error message. All directions are drawn up front instead.
%
% Usage
%   R = run_basis_randdir();
%   R = run_basis_randdir('N_RAND',500);
%   R = run_basis_randdir('Mode','shuffle','N_RAND',100);
%   plotBasisRandDir(R,'Cost of removing the relief axis vs a random one');
%
% Options
%   'MAT','COORDS','N_RAND'(200),'Mode'('sphere'|'shuffle'),'RNG_SEED'(7)
%   'NullFloor'  nB x 1 null-space permutation floors, in the order of `names`,
%                from run_basis_nullspace (the floor_null column of its pairwise
%                rows). Without it the retained-fraction columns are NaN and
%                only the cost ratio is available -- so pass it.
%
% Returns
%   .accFull .accWhat         per basis: decoding before, and after removing w
%   .accRand                  cell, N_RAND x 1 accuracies per basis
%   .randMean .randSD .rand025 .rand975
%   .retainedVsFull .retainedVsRandom    the comparison this exists to make
%   .costRatio                how much dearer w_hat is than a random direction
%   .z .pRand                 z of acc_what in the random distribution, and a
%                             two-tailed rank p (see the warning above)
%   .names .dims .Table
%
% See also RUN_BASIS_NULLSPACE, RUN_BASIS_COMPARE, RUN_DECODE_PAIRWISE.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'N_RAND',200);
addParameter(p,'Mode','sphere',@(x) any(strcmpi(x,{'sphere','shuffle'})));
addParameter(p,'NullFloor',[],@(x) isempty(x)||isnumeric(x));
addParameter(p,'RNG_SEED',7);
addParameter(p,'N_BOOT',1000);
% 'NullPermDraws': nB x 1 cell of run_basis_nullspace's null-space permutation
% accuracies (Rbn.null{b}.PermNullOverall; [] where there is no null space).
% The mean random-removed accuracy is tested one-tailed against them -- same
% floor, rows, folds and dimensionality. Conservative: those draws are the null
% of ONE decoder, and a mean over 200 directions varies less under the null.
addParameter(p,'NullPermDraws',{},@iscell);
parse(p,varargin{:}); cfg = p.Results;
rng(cfg.RNG_SEED);

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; if isempty(C), C = ica_kept_coords(T); end

% Same product construction as run_basis_nullspace / run_basis_compare.
[Tp, prodNames] = ic_product_table(T, C);

D = Tp{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(Tp.StudyID));
relief = analgesia_from_table(Tp);
hasB   = ~isnan(relief);

names = {'raw pain (self-report)','NPS + SIIPS','CPos + CNeg','ICs','ICs + products'};
sets  = { {'analgesia'}, {'NPS','SIIPS'}, {'CPos','CNeg'}, C, [C prodNames] };
nB    = numel(names);
dims  = cellfun(@numel, sets);

fprintf('=== RANDOM-DIRECTION CONTROL FOR THE NULL-SPACE RESULT ===\n');
fprintf('mode=%s | %d random directions per basis | w_hat fit on %d rated rows\n', ...
    lower(cfg.Mode), cfg.N_RAND, sum(hasB));
fprintf(['Each draw removes ONE direction and re-decodes. No permutation per ' ...
    'draw is\nneeded: every residual here is (d-1)-dimensional on the same ' ...
    'rows and folds,\nso the permutation floor is common and cancels.\n\n']);

accFull = nan(nB,1); accWhat = nan(nB,1);
accRand = cell(nB,1); whats = cell(nB,1);
bootWhat = cell(nB,1); bootRand = cell(nB,1);

for b = 1:nB
    V = sets{b}; nv = numel(V);
    fprintf('\n################ %s (%d -> %d dims) ################\n', ...
        names{b}, nv, nv-1);

    % Rows complete in THIS basis's own columns -- never a global filter; see
    % run_basis_compare for why dropping the 22 unrated rows everywhere would
    % delete study 37 and with it a whole Controllability arm.
    ok = all(~isnan(Tp{:,V}), 2);
    Tb = Tp(ok,:);

    accFull(b) = quiet_decode(Tb, V, cfg.RNG_SEED);

    if nv < 2
        fprintf(['  NO NULL SPACE: a 1-D basis is spanned by its own relief ' ...
            'axis, so there is\n  no direction to remove and no random ' ...
            'comparison to draw. n/a, not zero.\n']);
        fprintf('  full accuracy %.4f\n', accFull(b));
        continue
    end

    % ---- geometry, identical to run_basis_nullspace ----
    Xb  = zscore(Tp{:,V});
    Sig = resid_cov(Xb, g, sid);
    Wm  = inv_sqrtm(Sig); Wi = Sig^0.5;
    Z   = Xb*Wm;
    w   = fit_readout(Z(hasB,:), relief(hasB), sid(hasB), V);
    whats{b} = w;

    accWhat(b) = quiet_decode(sub_rows(set_cols(Tp, V, (Z-(Z*w)*w')*Wi), ok), ...
                              V, cfg.RNG_SEED);

    % ---- the directions, ALL drawn before any decoding ----
    % run_decode_pairwise resets the global RNG stream, so a direction drawn
    % inside the loop below would be identical every iteration.
    U = draw_directions(cfg, nv, Z, relief, sid, V, hasB, g);

    fprintf('  %d %s directions...\n', size(U,2), lower(cfg.Mode));
    ar = nan(cfg.N_RAND,1); br = nan(cfg.N_BOOT, cfg.N_RAND);
    for r = 1:cfg.N_RAND
        u = U(:,r);
        [ar(r), br(:,r)] = quiet_decode(sub_rows(set_cols(Tp, V, (Z-(Z*u)*u')*Wi), ok), ...
                             V, cfg.RNG_SEED, cfg.N_BOOT);
        if mod(r,50)==0, fprintf('    %d/%d\n', r, cfg.N_RAND); end
    end
    accRand{b} = ar;
    % STUDY BOOTSTRAP OF THE RANDOM-DIRECTION MEAN. run_decode_pairwise reseeds
    % on every call and draws its bootstrap before anything else, so draw k
    % resamples the SAME studies for every direction and for w_hat. Averaging
    % across directions within a draw therefore gives the bootstrap
    % distribution of the mean random-removed accuracy, paired with w_hat's.
    % (rand025/rand975 are the spread ACROSS DIRECTIONS -- how much it matters
    % WHICH direction is removed -- not a confidence interval.)
    % w_hat's bootstrap is a separate call made AFTER the directions are
    % drawn, so the directions are identical to a run with N_BOOT = 0.
    bootRand{b} = mean(br, 2, 'omitnan');
    [~, bootWhat{b}] = quiet_decode(sub_rows(set_cols(Tp, V, (Z-(Z*w)*w')*Wi), ok), ...
                                    V, cfg.RNG_SEED, cfg.N_BOOT);

    fprintf('  full %.4f | w_hat removed %.4f | random removed %.4f (sd %.4f)\n', ...
        accFull(b), accWhat(b), mean(ar,'omitnan'), std(ar,'omitnan'));
end

% ---- summarise ----------------------------------------------------------
nullFloor = nan(nB,1);
if ~isempty(cfg.NullFloor)
    assert(numel(cfg.NullFloor) == nB, ...
        ['run_basis_randdir: NullFloor must have one entry per basis (%d), ' ...
         'in the order of `names`. Got %d.'], nB, numel(cfg.NullFloor));
    nullFloor = cfg.NullFloor(:);
end

randMean = nan(nB,1); randSD = nan(nB,1);
rand025 = nan(nB,1); rand975 = nan(nB,1);
zv = nan(nB,1); pRand = nan(nB,1); costRatio = nan(nB,1);
excWhat = nan(nB,1); excRand = nan(nB,1);
retVsFull = nan(nB,1); retVsRand = nan(nB,1);
seRand = nan(nB,1); seWhat = nan(nB,1); dWR = nan(nB,1); seDWR = nan(nB,1);
pRandFloor = nan(nB,1);
for b = 1:nB
    ar = accRand{b}; if isempty(ar), continue; end
    v = ar(~isnan(ar));
    randMean(b) = mean(v); randSD(b) = std(v);
    rand025(b) = prctile(v,2.5); rand975(b) = prctile(v,97.5);
    if randSD(b) > 0, zv(b) = (accWhat(b)-randMean(b))/randSD(b); end
    pH = (1+sum(v >= accWhat(b)))/(numel(v)+1);
    pL = (1+sum(v <= accWhat(b)))/(numel(v)+1);
    pRand(b) = min(1, 2*min(pH,pL));
    den = accFull(b) - randMean(b);
    % A NEGATIVE denominator means removing a typical direction IMPROVES
    % decoding, so "cost" has no sign-stable meaning and the ratio is left
    % NaN rather than printed as a confident negative number.
    if den > 1e-6, costRatio(b) = (accFull(b)-accWhat(b))/den; end

    % Study-bootstrap SEs. seRand is the uncertainty of the random-removed
    % MEAN (comparable to the SEs on the full and null bars); dWR is w_hat-
    % removed minus mean random-removed, with a PAIRED SE. The floor is shared
    % by both, so the difference needs none.
    if cfg.N_BOOT > 0
        seRand(b) = std(bootRand{b}, 'omitnan');
        seWhat(b) = std(bootWhat{b}, 'omitnan');
        dWR(b)    = accWhat(b) - randMean(b);
        seDWR(b)  = std(bootWhat{b} - bootRand{b}, 'omitnan');
    end
    if numel(cfg.NullPermDraws) >= b && ~isempty(cfg.NullPermDraws{b})
        v = cfg.NullPermDraws{b}; v = v(~isnan(v));
        pRandFloor(b) = (1 + sum(v >= randMean(b))) / (numel(v) + 1);
    end

    % The dimension-fair comparison. Both retained fractions share a numerator
    % (how far the w_hat-removed decoder sits above the floor); they differ
    % only in the denominator, and only one of those denominators is
    % dimension-matched.
    if ~isnan(nullFloor(b))
        excWhat(b) = accWhat(b)  - nullFloor(b);
        excRand(b) = randMean(b) - nullFloor(b);
        dF = accFull(b) - nullFloor(b);
        if dF      > 1e-6, retVsFull(b) = excWhat(b)/dF; end
        if excRand(b) > 1e-6, retVsRand(b) = excWhat(b)/excRand(b); end
    end
end

R = struct('accFull',accFull,'accWhat',accWhat,'accRand',{accRand}, ...
    'randMean',randMean,'randSD',randSD,'rand025',rand025,'rand975',rand975, ...
    'z',zv,'pRand',pRand,'costRatio',costRatio,'what',{whats}, ...
    'nullFloor',nullFloor,'excessWhat',excWhat,'excessRand',excRand, ...
    'retainedVsFull',retVsFull,'retainedVsRandom',retVsRand, ...
    'seRand',seRand,'seWhat',seWhat,'diffWhatRand',dWR,'seDiffWhatRand',seDWR, ...
    'pRandFloor',pRandFloor, ...
    'bootRand',{bootRand},'bootWhat',{bootWhat}, ...
    'names',{names},'dims',dims,'dimsNull',max(dims-1,0), ...
    'coords',{C},'prodNames',{prodNames},'cfg',cfg);

R.Table = table(names(:), dims(:), max(dims(:)-1,0), accFull, accWhat, ...
    randMean, randSD, rand025, rand975, accFull-accWhat, accFull-randMean, ...
    costRatio, zv, pRand, nullFloor, excWhat, excRand, retVsFull, retVsRand, ...
    seWhat, seRand, dWR, seDWR, pRandFloor, ...
    'VariableNames',{'FeatureSet','dims','dimsNull','acc_full','acc_whatRemoved', ...
    'acc_randRemoved_mean','acc_randRemoved_sd','rand025','rand975', ...
    'cost_what','cost_random','costRatio','z','p_2tail','null_floor', ...
    'excess_what','excess_random','retained_vs_full','retained_vs_random', ...
    'se_what_boot','se_random_mean_boot','diff_what_minus_random','se_diff_boot', ...
    'p_random_vs_floor'});

% ---- report --------------------------------------------------------------
fprintf('\n\n===== REMOVING w_hat vs REMOVING A RANDOM DIRECTION (pairwise) =====\n');
fprintf('%-24s %9s %8s %8s %18s %8s %8s %8s\n','feature set','dims','full', ...
    'w_hat','random (2.5-97.5)','ratio','z','p');
for b = 1:nB
    if isempty(accRand{b})
        fprintf('%-24s %4d->%-4d %8.4f %8s %18s %8s %8s %8s\n', names{b}, ...
            dims(b), max(dims(b)-1,0), accFull(b), 'n/a','no null space','--','--','--');
        continue
    end
    if isnan(costRatio(b)), rs = '   n/a'; else, rs = sprintf('%6.2f',costRatio(b)); end
    fprintf('%-24s %4d->%-4d %8.4f %8.4f %8.4f [%.3f,%.3f] %s %8.2f %8.4f\n', ...
        names{b}, dims(b), dims(b)-1, accFull(b), accWhat(b), ...
        randMean(b), rand025(b), rand975(b), rs, zv(b), pRand(b));
end

fprintf(['\nratio = (full - w_hat removed) / (full - random removed), i.e. how ' ...
    'many times\nmore a basis loses to deleting its relief axis than to ' ...
    'deleting an arbitrary\ndirection of the same space. n/a where removing a ' ...
    'typical direction HELPS, which\nmakes "cost" sign-unstable rather than ' ...
    'negative.\n']);
fprintf(['\np is the two-tailed rank of the observed w_hat-removed accuracy in ' ...
    'that basis''s\nOWN distribution of random-direction removals. DO NOT LEAN ' ...
    'ON IT: different\n1-D residuals of a 2-D space differ enormously (sd ~0.05 ' ...
    'in accuracy), so that\ndistribution is wide and w_hat sits inside it even ' ...
    'where it is several times the\ncostliest direction. The retained-fraction ' ...
    'table below is the result.\n']);

if any(~isnan(retVsRand))
    fprintf(['\n\n===== THE DIMENSION-FAIR CHECK: SAME NUMERATOR, MATCHED ' ...
        'DENOMINATOR =====\n' ...
        'run_basis_nullspace divides the surviving signal by the FULL ' ...
        'd-dimensional\nbasis, so its retained column is open to the objection ' ...
        'that a 44-D space simply\ndoes not notice losing a direction. Dividing ' ...
        'instead by a RANDOM direction-\nremoval of the same space matches the ' ...
        'dimensionality on both sides.\n\n' ...
        'IF THE TWO COLUMNS AGREE, the retained fraction was never a ' ...
        'dimensionality\nartifact and the objection is answered.\n\n']);
    fprintf('%-24s %9s %13s %13s %15s %17s\n','feature set','dims', ...
        'excess w_hat','excess rand','retained/full','retained/random');
    for b = 1:nB
        if isnan(retVsRand(b)) && isnan(retVsFull(b)), continue; end
        fprintf('%-24s %4d->%-4d %13.4f %13.4f %14.0f%% %16.0f%%\n', names{b}, ...
            dims(b), dims(b)-1, excWhat(b), excRand(b), ...
            100*retVsFull(b), 100*retVsRand(b));
    end
    fprintf(['\nexcess = accuracy minus that basis''s NULL-SPACE permutation ' ...
        'floor, which is\nshared by both removals because both leave a ' ...
        '(d-1)-dimensional residual.\n']);
elseif isempty(cfg.NullFloor)
    fprintf(['\nNOTE: pass ''NullFloor'' (run_basis_nullspace''s floor_null ' ...
        'column, pairwise rows)\nto get the dimension-fair retained fractions, ' ...
        'which are the point of this\ncontrol. Without floors only the cost ' ...
        'ratio above is available.\n']);
end
if strcmpi(cfg.Mode,'sphere')
    fprintf(['\nNOTE: w_hat is a FITTED direction and these are arbitrary ones. ' ...
        'For the stricter\ncontrol, refit w_hat on arm-shuffled relief: ' ...
        'run_basis_randdir(''Mode'',''shuffle'').\n']);
end
end

% ==================== helpers ====================
function U = draw_directions(cfg, nv, Z, relief, sid, V, hasB, g)
% ALL directions up front -- run_decode_pairwise resets the global RNG stream.
    U = nan(nv, cfg.N_RAND);
    if strcmpi(cfg.Mode,'sphere')
        A = randn(nv, cfg.N_RAND);
        U = A ./ vecnorm(A,2,1);
    else
        % w_hat refit against arm-shuffled relief: whole arms keep one shared
        % relief profile, matching the arm-level label permutation used
        % everywhere else in this project (study == intervention).
        ytrue = string(g);
        armKey = strcat(string(sid),'__',ytrue);
        [~,~,armIdx] = unique(armKey);
        nArm = max(armIdx);
        rowsByArm = accumarray(armIdx,(1:numel(armIdx))',[nArm 1],@(x){x});
        for r = 1:cfg.N_RAND
            ord = randperm(nArm);
            rs = relief;
            for q = 1:nArm
                src = rowsByArm{ord(q)}; dst = rowsByArm{q};
                rs(dst) = relief(src(mod(0:numel(dst)-1, numel(src))+1));
            end
            okr = hasB & ~isnan(rs);
            U(:,r) = fit_readout(Z(okr,:), rs(okr), sid(okr), V);
        end
    end
end

function [a, boot] = quiet_decode(Tb, V, seed, nboot)
% One LOSO pairwise pass, no permutation; optional study bootstrap from the
% cached out-of-fold predictions (no refitting). evalc because
% run_decode_pairwise prints a header per call and this is called 200x per
% basis.
    if nargin < 4, nboot = 0; end
    out = evalc(['Rq = run_decode_pairwise(''TBL'',Tb,''COORDS'',V,' ...
        '''MODE'',''loso'',''N_PERM'',0,''N_BOOT'',nboot,''RNG_SEED'',seed);']); %#ok<NASGU>
    a = Rq.OverallMean;
    boot = []; if nboot > 0, boot = Rq.BootOverall(:); end
end

function Tout = set_cols(T, V, Xnew)
    Tout = T;
    for j = 1:numel(V), Tout.(V{j}) = Xnew(:,j); end
end

function Tout = sub_rows(T, ok), Tout = T(ok,:); end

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
