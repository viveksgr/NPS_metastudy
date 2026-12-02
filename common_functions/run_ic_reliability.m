function R = run_ic_reliability(varargin)
% RUN_IC_RELIABILITY  Is each component measuring anything? (arm-level ICC)
%
% One number per component: the arm-level ICC(1), i.e. how much of that
% component's variance is shared by subjects within the same study-arm rather
% than being subject noise. Tested against a SUBJECT-RESHUFFLE null -- subjects
% are randomly reassigned to arms with arm sizes preserved, which destroys arm
% structure while leaving the component's marginal distribution untouched.
%
% THIS IS A MEASUREMENT-QUALITY SCREEN, NOT A FEATURE SELECTOR
%   It asks "does this component measure something reproducible at the arm
%   level?" It does NOT ask "does it differ between interventions", and it must
%   not be used to drop components for that reason. A component that is
%   CONSISTENT across intervention classes is still doing work -- PAG being
%   similar across analgesic manipulations is a substantive result about shared
%   machinery, not evidence the component is useless. The class-discriminating
%   version of this test (arm-level label shuffle) answers a different question
%   and is deliberately not what this function reports.
%
% ALL COMPONENTS ARE INCLUDED, including any the reliability selection dropped
% (IC10 here), because the question "is it measuring anything" is exactly the
% question you want answered for a component you are considering excluding.
% Dropped components are flagged in R.kept and drawn differently by
% plotICReliability, not omitted.
%
% THE BOOTSTRAP CI IS NOT THE SIGNIFICANCE TEST, and the two can look like
% they disagree. The permutation null (no arm structure) is much NARROWER than
% the sampling distribution (real arm structure present): measured here,
% bootSD / nullSD = 2.3 to 3.5. So a component can sit many null SDs above
% chance while its bootstrap interval still overlaps zero -- IC5 visual is
% exactly that case (ICC 0.020, 3.6 null SDs out, 28 of 20000 null draws
% reached it, p=0.0015, yet the bootstrap interval is [-0.006, 0.047]). That is
% the ordinary behaviour of a variance-component ratio, not a contradiction:
% significance comes from the PERMUTATION test, the error bar only conveys how
% precisely the ICC is estimated. Never read the error bar as a test vs 0.
%
% ERROR BARS are a SUBJECT bootstrap: subjects are resampled with replacement
% WITHIN each arm, preserving arm sizes, so the interval reflects subject
% sampling noise in the ICC. (A cluster bootstrap over arms would answer a
% different question -- how much the ICC depends on which arms we happened to
% collect -- and is not what is drawn here.)
%
% Usage
%   R = run_ic_reliability();
%   R = run_ic_reliability('N_PERM',5000,'N_BOOT',2000);
%   plotICReliability(R,'Component reliability');
%
% Options
%   'MAT'       datamat (default 'datamat.mat')
%   'COORDS'    features to test; default EVERY IC<n> column in the table
%   'LABELS'    row labels; default read from the ICA selection CSV
%   'Selection' selection CSV, for labels and the kept/dropped flag
%   'N_PERM'    subject-reshuffle permutations (default 5000)
%   'N_BOOT'    within-arm subject bootstraps (default 1000)
%   'RNG_SEED'
%
% Returns
%   .ICC      nV x 1 observed arm-level ICC(1)
%   .nullMean .nullP95 .p         subject-reshuffle null summary and p
%   .ciLo .ciHi .bootSD           subject-bootstrap 95% interval
%   .coords .labels .kept         feature names, labels, kept flag
%   .nArm .nRow
%   .Table    tidy table for writetable
%
% See also ICA_KEPT_COORDS, ICA_DROP_BELOW, PLOTICRELIABILITY.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'Selection','');
addParameter(p,'N_PERM',5000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;

% ---- every IC column, in numeric order (NOT just the retained ones) -------
V = cfg.COORDS;
if isempty(V)
    vars = T.Properties.VariableNames;
    V = vars(~cellfun(@isempty, regexp(vars,'^IC\d+$','once')));
    assert(~isempty(V), 'run_ic_reliability: no IC<n> columns in this table.');
    [~,ord] = sort(cellfun(@(c) sscanf(c,'IC%d'), V));
    V = V(ord);
end
nV = numel(V);

% ---- labels and kept/dropped flag from the selection record --------------
labels = cfg.LABELS; kept = true(nV,1);
csv = char(cfg.Selection);
if isempty(csv)
    for cand = {nps_path('outputs/ica/ica_component_selection.csv'), ...
                nps_path('outputs/ica_component_selection.csv')}
        if exist(cand{1},'file')==2, csv = cand{1}; break, end
    end
end
if ~isempty(csv) && exist(csv,'file')==2
    Sel = readtable(csv);
    icn = cellfun(@(c) sscanf(c,'IC%d'), V);
    for j = 1:nV
        r = find(Sel.IC == icn(j), 1);
        if ~isempty(r)
            if isempty(cfg.LABELS) && ismember('Label',Sel.Properties.VariableNames)
                labels{j} = char(string(Sel.Label(r)));
            end
            if ismember('kept',Sel.Properties.VariableNames)
                kept(j) = logical(Sel.kept(r));
            end
        end
    end
end
if numel(labels) < nV, labels = [labels(:)', repmat({''},1,nV-numel(labels))]; end

% ---- arms ----------------------------------------------------------------
D = T{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(T.StudyID));
[~,~,armIdx] = unique(strcat(string(sid),'__',string(g)));
nArm = max(armIdx); N = height(T);
Z = zscore(T{:,V});

fprintf('=== COMPONENT RELIABILITY (arm-level ICC vs subject-reshuffle null) ===\n');
fprintf('%d components (%d retained, %d dropped) | %d rows in %d arms | %d perms, %d boots\n\n', ...
    nV, sum(kept), sum(~kept), N, nArm, cfg.N_PERM, cfg.N_BOOT);

ICC = nan(nV,1);
for j = 1:nV, ICC(j) = icc1v(Z(:,j), armIdx); end

% ---- subject-reshuffle null: break arm membership, keep arm sizes --------
nullM = nan(cfg.N_PERM, nV);
for r = 1:cfg.N_PERM
    pa = armIdx(randperm(N));
    for j = 1:nV, nullM(r,j) = icc1v(Z(:,j), pa); end
end
nullMean = mean(nullM,1,'omitnan')';
nullSD   = std(nullM,0,1,'omitnan')';
nullP95  = prctile(nullM,95,1)';
nullP99  = prctile(nullM,99,1)';
nullMax  = max(nullM,[],1,'omitnan')';
nExceed  = nan(nV,1);
pv = nan(nV,1);
for j = 1:nV
    v = nullM(~isnan(nullM(:,j)),j);
    nExceed(j) = sum(v >= ICC(j));
    pv(j) = (1+nExceed(j))/(numel(v)+1);
end
% A p of 1/(N_PERM+1) means NO null draw reached the observed value -- it is an
% upper bound, not a point estimate. nExceed makes that legible.
pFloor = 1/(cfg.N_PERM+1);

% ---- subject bootstrap WITHIN arms (arm sizes preserved) -----------------
rowsByArm = accumarray(armIdx, (1:N)', [nArm 1], @(x){x});
% `pick` is built ARM BY ARM, so it is NOT in the original row order -- the
% group vector has to be built alongside it. Scoring the resampled rows against
% the original (interleaved) armIdx silently mismatches every subject with some
% other arm's label; the tell is bootstrap intervals that do not bracket the
% point estimate.
gb = zeros(N,1); c = 0;
for a = 1:nArm
    na = numel(rowsByArm{a});
    gb(c+1:c+na) = a; c = c + na;
end
bootM = nan(cfg.N_BOOT, nV);
for b = 1:cfg.N_BOOT
    pick = zeros(N,1); c = 0;
    for a = 1:nArm
        ra = rowsByArm{a}; na = numel(ra);
        pick(c+1:c+na) = ra(randi(na,na,1)); c = c + na;
    end
    for j = 1:nV, bootM(b,j) = icc1v(Z(pick,j), gb); end
end
% The within-arm bootstrap is UPWARD BIASED for ICC, because resampling with
% replacement inside an arm (a) adds noise to that arm's mean, inflating the
% between-arm term, and (b) shrinks the within-arm sample variance by (n-1)/n.
% Both push a variance-component RATIO up, and here the shift is large enough
% that the percentile interval can sit entirely above the point estimate. So
% the bootstrap is used for SPREAD ONLY, centred on the observed ICC; the raw
% percentile limits and the bias are kept in the table so this is visible
% rather than buried, and the classical F-based interval is reported next to
% them as an independent reference.
bootSD  = std(bootM,0,1,'omitnan')';
pctLo   = prctile(bootM,2.5,1)';
pctHi   = prctile(bootM,97.5,1)';
bootBias = mean(bootM,1,'omitnan')' - ICC;
ciLo = ICC - 1.96*bootSD;
ciHi = ICC + 1.96*bootSD;

% classical one-way ICC(1) interval from the F distribution (Searle), as a
% check that the bootstrap spread is the right order of magnitude
n0all = zeros(nV,1); fLo = nan(nV,1); fHi = nan(nV,1);
ni = accumarray(armIdx,1);
n0 = (N - sum(ni.^2)/N)/(nArm-1);
for j = 1:nV
    Fj = (ICC(j)*(n0-1)+1)/(1-ICC(j));          % invert ICC=(F-1)/(F+n0-1)
    FL = Fj/finv(0.975, nArm-1, N-nArm);
    FU = Fj/finv(0.025, nArm-1, N-nArm);
    fLo(j) = (FL-1)/(FL+n0-1); fHi(j) = (FU-1)/(FU+n0-1);
    n0all(j) = n0;
end

% ---- pack + report -------------------------------------------------------
R = struct('ICC',ICC,'nullMean',nullMean,'nullSD',nullSD,'nullP95',nullP95, ...
    'nullP99',nullP99,'nullMax',nullMax,'nExceed',nExceed,'pFloor',pFloor,'p',pv, ...
    'ciLo',ciLo,'ciHi',ciHi,'bootSD',bootSD,'pctLo',pctLo,'pctHi',pctHi, ...
    'bootBias',bootBias,'fLo',fLo,'fHi',fHi,'coords',{V},'labels',{labels}, ...
    'kept',kept,'nArm',nArm,'nRow',N,'n0',n0,'cfg',cfg);
R.Table = table(V(:), labels(:), kept, ICC, ciLo, ciHi, bootSD, bootBias, ...
    pctLo, pctHi, fLo, fHi, nullMean, nullSD, nullP95, nullP99, nullMax, ...
    nExceed, pv, ...
    'VariableNames',{'Component','Label','kept','ICC','ci_lo','ci_hi', ...
                     'boot_SD','boot_bias','pct_lo','pct_hi','F_lo','F_hi', ...
                     'null_mean','null_SD','null_p95','null_p99','null_max', ...
                     'n_null_ge_obs','p_perm'});

fprintf('%-7s %-11s %5s %8s %20s %8s %8s %8s %7s %10s\n', ...
    'IC','label','kept','ICC','+/-1.96 bootSD','nullSD','SDs out','nullP95','n>=obs','p_perm');
for j = 1:nV
    sdsOut = (ICC(j)-nullMean(j))/max(nullSD(j),eps);
    if nExceed(j) == 0
        pstr = sprintf('  <%.5f', pFloor);        % no null draw reached it
    else
        pstr = sprintf('%10.5f', pv(j));
    end
    fprintf('%-7s %-11s %5d %8.4f   [%.4f, %.4f] %8.5f %8.1f %8.4f %7d %s\n', ...
        V{j}, labels{j}, kept(j), ICC(j), ciLo(j), ciHi(j), ...
        nullSD(j), sdsOut, nullP95(j), nExceed(j), pstr);
end
fprintf('\nnull is centred at ~0 (mean of means %.4f); the detection threshold is the\n', mean(nullMean));
fprintf('null p95, ~%.4f -- any ICC above that is reproducible arm-level structure.\n', mean(nullP95));
fprintf('components above their own null at p<.05: %d of %d\n', sum(pv<0.05), nV);
end

% ==================== helpers ====================
function v = icc1v(x, grp)
% One-way random-effects ICC(1) with unequal group sizes, (F-1)/(F+n0-1).
    [u,~,ix] = unique(grp(:));
    ni = accumarray(ix,1); k = numel(u); Nn = numel(x);
    mi = accumarray(ix,x,[],@mean); gm = mean(x);
    MSB = sum(ni.*(mi-gm).^2)/(k-1);
    MSW = sum((x-mi(ix)).^2)/(Nn-k);
    if MSW <= 0 || k < 2, v = NaN; return, end
    Fv = MSB/MSW;
    n0 = (Nn - sum(ni.^2)/Nn)/(k-1);
    v = (Fv-1)/(Fv+n0-1);
end
