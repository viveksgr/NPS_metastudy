function R = run_ic_specificity(varargin)
% RUN_IC_SPECIFICITY  Which components are intervention-SPECIFIC and which are
%                     COMMON factors shared across interventions?
%
% Reframes the per-component decoding results: instead of asking "does this
% component discriminate", it characterises each component on two independent
% axes and reads the combination.
%
%   AXIS 1 -- RELIABILITY.  Arm-level ICC(1) against a SUBJECT-reshuffle null.
%             "Does this component measure anything reproducible at all?"
%             (run_ic_reliability does the work.)
%
%   AXIS 2 -- DIFFERENTIATION.  Size of the component's signed effect-size
%             profile across the 8 classes, RMS(d), against the ARM-LEVEL
%             label-shuffle null. "Do interventions differ along it?"
%             (run_ic_patterns supplies d and the joint null.)
%
% THE POINT IS THE COMBINATION, and specifically the quadrant that the old
% analyses had no way to name:
%
%   reliable + differentiating      -> INTERVENTION-RELATED component
%   reliable + NOT differentiating  -> COMMON FACTOR: measured well, and the
%                                      same across every intervention. PAG is
%                                      the example. This is a substantive
%                                      result about shared machinery, not a
%                                      component that failed a test.
%   not reliable                    -> uninformative either way; nothing to say
%
% A third number describes the SHAPE of the profile for components that do
% differentiate:
%
%   PR = (sum|d|)^2 / sum(d^2)   the participation ratio, i.e. the EFFECTIVE
%        NUMBER OF INTERVENTIONS a component separates. PR near 1 means the
%        component is specific to a single intervention; PR near nG means it
%        contributes to all of them about equally. PR is scale-free, so it is
%        not just a restatement of the magnitude.
%
% WHY THE PROFILE CANNOT BE SUMMARISED BY ITS MEAN. The signed d profile sums
% to ZERO across classes by construction (each pair contributes +d to one class
% and -d to the other), so "common" can never mean "same sign everywhere". It
% has to be read off the profile's SIZE (axis 2) and CONCENTRATION (PR), which
% is what this function reports.
%
% EVERY STATISTIC IS TESTED AGAINST ITS OWN NULL, because both the profile size
% and the PR inherit the component's noise level: a low-ICC component has a
% noisier profile, which inflates PR toward the uniform value on its own. Using
% each component's own arm-shuffle null removes that.
%
% NOTE ON THE ARM-LEVEL NULL. It is used here DESCRIPTIVELY, to place
% components on axis 2 -- not as a filter. Nothing is dropped for failing it;
% failing it IS the common-factor finding.
%
% Usage
%   R = run_ic_specificity();                    % all IC columns
%   R = run_ic_specificity('N_PERM',20000);
%   plotICSpecificity(R, 'Component specificity');
%
% Options
%   'MAT','COORDS'(default every IC<n> column),'LABELS','N_PERM'(5000),
%   'N_BOOT'(1000),'Q'(0.05),'RNG_SEED'
%
% Returns
%   .ICCarm .pArm            axis 1 and its subject-reshuffle p
%   .Diff .pDiff .DiffNull95 axis 2: RMS(d) across classes, its arm-shuffle p
%                            and the null 95th percentile (threshold)
%   .PR .pPRlow .pPRhigh .PRnullMean    concentration and its two one-tailed p
%   .topClass .topD          the strongest class and its signed d
%   .class                   'intervention-related' | 'common factor' |
%                            'uninformative', from the two axes
%   .Dclass                  nC x nG signed d (from run_ic_patterns)
%   .coords .labels .kept .GRP
%   .Table                   tidy table for writetable
%
% See also RUN_IC_RELIABILITY, RUN_IC_PATTERNS, PLOTICSPECIFICITY.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',5000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'Q',0.05,@isnumeric);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;

S = load(cfg.MAT); T = S.tbl2;
V = cfg.COORDS;
if isempty(V)
    vars = T.Properties.VariableNames;
    V = vars(~cellfun(@isempty, regexp(vars,'^IC\d+$','once')));
    [~,ord] = sort(cellfun(@(c) sscanf(c,'IC%d'), V));
    V = V(ord);
end

fprintf('=== COMPONENT SPECIFICITY: intervention-specific vs common factor ===\n\n');

% ---- axis 1: reliability (subject-reshuffle null) ------------------------
Rrel = run_ic_reliability('MAT',cfg.MAT,'COORDS',V,'LABELS',cfg.LABELS, ...
    'N_PERM',cfg.N_PERM,'N_BOOT',cfg.N_BOOT,'RNG_SEED',cfg.RNG_SEED);
labels = Rrel.labels; kept = Rrel.kept;

% ---- axis 2 + shape: the signed profile and its arm-level null -----------
Rpat = run_ic_patterns('MAT',cfg.MAT,'COORDS',V,'LABELS',labels, ...
    'N_PERM',cfg.N_PERM,'N_BOOT',cfg.N_BOOT,'PERM','arm','Q',cfg.Q, ...
    'RNG_SEED',cfg.RNG_SEED);
Dc = Rpat.Dclass; nullD = Rpat.nullClass;         % nPerm x nC x nG
[nC,nG] = size(Dc);
GRP = Rpat.GRP;

rms_ = @(A,dim) sqrt(mean(A.^2, dim));
pr_  = @(A,dim) (sum(abs(A),dim).^2) ./ max(sum(A.^2,dim), eps);

Diff = rms_(Dc,2);
PR   = pr_(Dc,2);

nullDiff = squeeze(rms_(nullD,3));                 % nPerm x nC
nullPR   = squeeze(pr_(nullD,3));

% TWO-TAILED, deliberately. The upper tail is "interventions differ along this
% component". The LOWER tail is the substantive one for this question: a
% component whose class means are TIGHTER than arm relabelling would produce is
% positive evidence that interventions converge along it -- a common factor as
% a claim, not merely a failure to reject. Thresholds are therefore the 2.5th
% and 97.5th percentiles of each component's own null.
pDiffHi = nan(nC,1); pDiffLo = nan(nC,1); pDiff2 = nan(nC,1);
pPRlow  = nan(nC,1); pPRhigh = nan(nC,1); pPR2 = nan(nC,1);
DiffNull025 = nan(nC,1); DiffNull975 = nan(nC,1);
PRnull025 = nan(nC,1); PRnull975 = nan(nC,1); PRnullMean = nan(nC,1);
for j = 1:nC
    vD = nullDiff(~isnan(nullDiff(:,j)),j);
    vP = nullPR(~isnan(nullPR(:,j)),j);
    pDiffHi(j) = (1+sum(vD >= Diff(j)))/(numel(vD)+1);
    pDiffLo(j) = (1+sum(vD <= Diff(j)))/(numel(vD)+1);
    pDiff2(j)  = min(1, 2*min(pDiffHi(j), pDiffLo(j)));
    pPRlow(j)  = (1+sum(vP <= PR(j)))/(numel(vP)+1);    % specific
    pPRhigh(j) = (1+sum(vP >= PR(j)))/(numel(vP)+1);    % unusually uniform
    pPR2(j)    = min(1, 2*min(pPRlow(j), pPRhigh(j)));
    DiffNull025(j) = prctile(vD,2.5);  DiffNull975(j) = prctile(vD,97.5);
    PRnull025(j)   = prctile(vP,2.5);  PRnull975(j)   = prctile(vP,97.5);
    PRnullMean(j)  = mean(vP);
end
DiffNull95 = DiffNull975;   % kept under the old name for existing callers

% ---- subject bootstrap: spread of Diff and PR (NOT the test) -------------
DiffSD = nan(nC,1); DiffLo = nan(nC,1); DiffHi = nan(nC,1); DiffBias = nan(nC,1);
PRsd = nan(nC,1);
if ~isempty(Rpat.bootClass)
    bD = squeeze(rms_(Rpat.bootClass,3));          % nBoot x nC
    bP = squeeze(pr_(Rpat.bootClass,3));
    DiffSD   = std(bD,0,1,'omitnan')';
    DiffBias = mean(bD,1,'omitnan')' - Diff;
    PRsd     = std(bP,0,1,'omitnan')';
    % RMS is a convex function of the profile, so the bootstrap mean sits above
    % the estimate (Jensen). Centre the interval on the observed value and
    % report the bias, rather than drawing a shifted percentile interval -- the
    % same decision, for the same reason, as in run_ic_reliability.
    DiffLo = Diff - 1.96*DiffSD;
    DiffHi = Diff + 1.96*DiffSD;
end

[~, topIdx] = max(abs(Dc),[],2);      % strongest class, then its SIGNED d
topD = Dc(sub2ind(size(Dc),(1:nC)',topIdx));
topClass = GRP(topIdx)';

% ---- the two-axis call ---------------------------------------------------
% THREE-WAY, now that the test has two tails. "Undetermined" is a real
% category: failing to reject in EITHER direction is not the same as showing
% the interventions converge, and collapsing it into "common factor" was the
% overclaim in the one-tailed version.
relOK = Rrel.p <= cfg.Q;
hiOK  = pDiffHi <= cfg.Q/2;       % upper tail of a two-tailed test at Q
loOK  = pDiffLo <= cfg.Q/2;       % lower tail
cls = repmat({'undetermined'}, nC, 1);
cls(~relOK)        = {'uninformative'};       % nothing reliable to interpret
cls(relOK & hiOK)  = {'intervention-related'};
cls(relOK & loOK)  = {'common factor'};

R = struct('ICCarm',Rrel.ICC,'pArm',Rrel.p,'ICCci',[Rrel.ciLo Rrel.ciHi], ...
    'Diff',Diff,'pDiff',pDiff2,'pDiffHi',pDiffHi,'pDiffLo',pDiffLo, ...
    'DiffNull95',DiffNull95,'DiffNull025',DiffNull025,'DiffNull975',DiffNull975, ...
    'DiffSD',DiffSD,'DiffLo',DiffLo,'DiffHi',DiffHi,'DiffBias',DiffBias, ...
    'PR',PR,'pPR',pPR2,'pPRlow',pPRlow,'pPRhigh',pPRhigh,'PRsd',PRsd, ...
    'PRnullMean',PRnullMean,'PRnull025',PRnull025,'PRnull975',PRnull975, ...
    'topClass',{topClass},'topD',topD,'class',{cls}, ...
    'Dclass',Dc,'coords',{V},'labels',{labels},'kept',kept,'GRP',{GRP}, ...
    'nG',nG,'cfg',cfg,'rel',Rrel,'pat',Rpat);

R.Table = table(V(:), labels(:), kept, Rrel.ICC, Rrel.p, Diff, DiffSD, ...
    DiffLo, DiffHi, DiffBias, DiffNull025, DiffNull975, pDiffLo, pDiffHi, pDiff2, ...
    PR, PRnull025, PRnull975, pPRlow, pPRhigh, pPR2, topClass, topD, cls, ...
    'VariableNames',{'Component','Label','kept','ICC_arm','p_arm','Diff_RMSd', ...
        'Diff_bootSD','Diff_lo','Diff_hi','Diff_bootBias','Diff_null025', ...
        'Diff_null975','p_diff_lower','p_diff_upper','p_diff_2tail', ...
        'PR','PR_null025','PR_null975','p_PR_specific','p_PR_uniform', ...
        'p_PR_2tail','top_class','top_d','verdict'});

% ---- report --------------------------------------------------------------
fprintf('\n%-7s %-11s | %7s | %7s %15s | %14s %8s %8s | %6s %8s | %-13s | %s\n', ...
    'IC','label','ICCarm','RMS(d)','+/-1.96 bootSD','null 2.5-97.5', ...
    'p_lower','p_upper','PR','p_PR_2t','top class','verdict');
for j = 1:nC
    fprintf('%-7s %-11s | %7.4f | %7.3f [%.3f, %.3f] | [%.3f, %.3f] %8.4f %8.4f | %6.2f %8.4f | %-13s | %s\n', ...
        V{j}, labels{j}, Rrel.ICC(j), Diff(j), DiffLo(j), DiffHi(j), ...
        DiffNull025(j), DiffNull975(j), pDiffLo(j), pDiffHi(j), ...
        PR(j), pPR2(j), topClass{j}, cls{j});
end
fprintf(['\nverdicts (two-tailed at %.2f, %.3f per tail): %d intervention-related, ' ...
    '%d common factor, %d undetermined, %d uninformative\n'], ...
    cfg.Q, cfg.Q/2, sum(strcmp(cls,'intervention-related')), ...
    sum(strcmp(cls,'common factor')), sum(strcmp(cls,'undetermined')), ...
    sum(strcmp(cls,'uninformative')));
fprintf(['"common factor" now means the class means are TIGHTER than the ' ...
    'arm-shuffle null\n(lower tail), i.e. positive evidence of convergence -- ' ...
    'not merely a failure to reject.\n']);
fprintf('PR runs 1 (one intervention) to %d (all equally); the null sits near %.1f\n', ...
    nG, mean(PRnullMean));
end
