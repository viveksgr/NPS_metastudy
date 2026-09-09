function R = run_globalmean_bygroup(gm, Group_labels, StudyID, varargin)
% RUN_GLOBALMEAN_BYGROUP  Does the global mean differ across intervention groups?
%
%   R = run_globalmean_bygroup(gm, Group_labels, StudyID)
%   R = run_globalmean_bygroup(gm, Group_labels, StudyID, 'Label','data_cell2')
%
% Inputs
%   gm            - nI x 1 cell; gm{i} is the per-subject readout for intervention i
%                   (e.g. res.data_cell2.gm from build_globalmean_cache)
%   Group_labels  - nI x 1 cellstr, one of the 8 intervention classes
%   StudyID       - nI x 1 numeric; interventions from the same study share an ID
%
% Intervention and study are nearly collinear here (36 studies / 42
% interventions), so several tests are reported side by side rather than one:
%
%   R.anova   one-way ANOVA on the nI INTERVENTION-level means. The unit of
%             inference is the intervention, so there is no pseudo-replication.
%             This is the primary test.
%   R.kw      Kruskal-Wallis on the same intervention-level means. Matters for the
%             raw pipeline, whose per-study scaling produces extreme outliers.
%   R.lme     subject-level mixed model
%                 gm ~ 1 + Group + (1|Study) + (1|Interv)
%             Subjects are nested in intervention, which is nested in study, so
%             BOTH levels need a random intercept. With them in, Group is tested
%             against intervention-level variance and lands near R.anova.
%   R.lmeNaive  the same model WITHOUT (1|Interv), i.e. gm ~ 1 + Group + (1|Study).
%             Kept only as a cautionary contrast: it tests Group against the
%             within-subject residual, so its df2 is ~1700 rather than ~34 and its
%             p-value is pseudo-replicated. It is not evidence. Watch
%             R.lmeNaive.boundary, which flags the study variance collapsing to 0 --
%             when that happens the model has degenerated to OLS over subjects.
%
%   R.withinStudy  the only group contrasts that are NOT study-confounded: the
%             multi-arm studies whose arms fall in DIFFERENT groups. Reported as
%             paired arm differences, for interpretation rather than power.
%
% R also carries R.byGroup (per-group table) and R.byInterv (per-intervention
% table) for plotting.
%
% See also BUILD_GLOBALMEAN_CACHE, PLOTGLOBALMEANBARS, RUN_GLOBALMEANS.

p = inputParser;
addParameter(p,'Verbose',true,@islogical);
addParameter(p,'Label','',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});
vb = p.Results.Verbose; lbl = char(p.Results.Label);

gm = gm(:); Group_labels = Group_labels(:); StudyID = StudyID(:);
nI = numel(gm);
assert(numel(Group_labels)==nI && numel(StudyID)==nI, ...
    'run_globalmean_bygroup: gm, Group_labels and StudyID must be the same length');

% ---- intervention level
ivMean = cellfun(@mean, gm);
ivSD   = cellfun(@std,  gm);
ivN    = cellfun(@numel,gm);
ivSEM  = ivSD ./ sqrt(ivN);
[gnames,~,gidx] = unique(Group_labels);
nG = numel(gnames);

R = struct();
R.byInterv = table((1:nI)', StudyID, string(Group_labels), ivN, ivMean, ivSD, ivSEM, ...
    'VariableNames',{'interv','StudyID','Group','nSubj','mean','sd','sem'});

% ---- group level: mean of intervention means, SEM across interventions
gMean = accumarray(gidx, ivMean, [nG 1], @mean);
gSD   = accumarray(gidx, ivMean, [nG 1], @(x) std(x,0,1));
gK    = accumarray(gidx, 1,      [nG 1]);
gNsub = accumarray(gidx, ivN,    [nG 1]);
R.byGroup = table(string(gnames), gK, gNsub, gMean, gSD, gSD./sqrt(gK), ...
    'VariableNames',{'Group','nInterv','nSubj','mean','sd','sem'});

% ---- 1) one-way ANOVA on intervention means (primary)
[pA, tblA] = anova1(ivMean, Group_labels, 'off');
ssB = tblA{2,2}; ssT = tblA{4,2};
R.anova = struct('p',pA,'F',tblA{2,5},'df1',tblA{2,3},'df2',tblA{3,3}, ...
                 'eta2',ssB/ssT,'tbl',{tblA});

% ---- 2) Kruskal-Wallis on the same values (outlier-robust)
[pK, tblK] = kruskalwallis(ivMean, Group_labels, 'off');
R.kw = struct('p',pK,'chi2',tblK{2,5},'df',tblK{2,3});

% ---- 3) subject-level LMEs
nS = sum(ivN);
sGrp = cell(nS,1); sStu = nan(nS,1); sInt = nan(nS,1); sY = nan(nS,1);
k = 0;
for ii = 1:nI
    v = gm{ii}(:); m = numel(v);
    sY(k+1:k+m)   = v;
    sStu(k+1:k+m) = StudyID(ii);
    sInt(k+1:k+m) = ii;
    sGrp(k+1:k+m) = Group_labels(ii);
    k = k + m;
end
T = table(sY, categorical(sGrp), categorical(sStu), categorical(sInt), ...
    'VariableNames',{'gm','Group','Study','Interv'});

R.lme      = fit_one(T, 'gm ~ 1 + Group + (1|Study) + (1|Interv)');  % correct nesting
R.lmeNaive = fit_one(T, 'gm ~ 1 + Group + (1|Study)');               % foil

% Study and Interv are nearly the same factor here (36 vs 42 levels), so one of
% the two variance components routinely collapses to the 0 boundary and the F-test
% denominator stops being trustworthy. Flag it on whichever model it happens to,
% and fall back on R.anova, which cannot degenerate this way.
if R.lme.boundary
    warning('run_globalmean_bygroup:boundary', ...
        ['%s: a variance component in the nested LME collapsed to ~0 (Study and ' ...
         'Interv are near-collinear at %d studies / %d interventions), so its ' ...
         'p = %.3g is optimistic. R.anova on intervention means is the test to read.'], ...
        lbl, numel(unique(StudyID)), nI, R.lme.p);
end
if R.lmeNaive.boundary
    warning('run_globalmean_bygroup:boundaryNaive', ...
        ['%s: study variance in the naive LME collapsed to ~0, so that model is ' ...
         'OLS over %d subjects and its p = %.3g is pseudo-replicated. ' ...
         'Read R.anova instead.'], lbl, nS, R.lmeNaive.p);
end

% ---- 4) within-study arm contrasts that cross group boundaries
uS = unique(StudyID); rows = {};
for s = uS'
    w = find(StudyID==s);
    if numel(w) < 2, continue; end
    for a = 1:numel(w)-1
        for b = a+1:numel(w)
            if strcmp(Group_labels{w(a)}, Group_labels{w(b)}), continue; end
            rows(end+1,:) = {s, Group_labels{w(a)}, Group_labels{w(b)}, ...
                ivMean(w(a)), ivMean(w(b)), ivMean(w(a))-ivMean(w(b))}; %#ok<AGROW>
        end
    end
end
if isempty(rows)
    R.withinStudy = table();
else
    R.withinStudy = table(cell2mat(rows(:,1)), string(rows(:,2)), string(rows(:,3)), ...
        cell2mat(rows(:,4)), cell2mat(rows(:,5)), cell2mat(rows(:,6)), ...
        'VariableNames',{'StudyID','GroupA','GroupB','meanA','meanB','diff'});
end

R.nInterv = nI; R.nStudy = numel(uS); R.nSubj = nS; R.label = lbl;

if vb
    fprintf('\n--- %s ---\n', lbl);
    fprintf('%d interventions / %d studies / %d subjects, %d groups\n', ...
        nI, R.nStudy, nS, nG);
    fprintf('ANOVA on intervention means : F(%d,%d) = %.2f, p = %.4f, eta2 = %.3f\n', ...
        R.anova.df1, R.anova.df2, R.anova.F, R.anova.p, R.anova.eta2);
    fprintf('Kruskal-Wallis (same values): chi2(%d) = %.2f, p = %.4f\n', ...
        R.kw.df, R.kw.chi2, R.kw.p);
    if ~isnan(R.lme.p)
        flag = '';
        if R.lme.boundary, flag = '   <- boundary fit, p optimistic'; end
        fprintf('LME (1|Study)+(1|Interv)    : F(%d,%.0f) = %.2f, p = %.4f  [sd: study %.3g, interv %.3g, resid %.3g]%s\n', ...
            R.lme.df1, R.lme.df2, R.lme.F, R.lme.p, ...
            R.lme.sdRE(1), R.lme.sdRE(2), R.lme.sdResid, flag);
    end
    if ~isnan(R.lmeNaive.p)
        flag = '';
        if R.lmeNaive.boundary, flag = '   <- boundary fit, pseudo-replicated'; end
        fprintf('  [foil] LME (1|Study) only : F(%d,%.0f) = %.2f, p = %.4g%s\n', ...
            R.lmeNaive.df1, R.lmeNaive.df2, R.lmeNaive.F, R.lmeNaive.p, flag);
    end
    fprintf('group-crossing within-study arm pairs: %d\n', height(R.withinStudy));
end
end

% -------------------------------------------------------------------------
function out = fit_one(T, formula)
% Fit one LME and pull out the Group omnibus plus the random-effect SDs.
% .boundary is true when a variance component sits at ~0, which means the model
% has degenerated and the F-test denominator is no longer trustworthy.
out = struct('p',NaN,'F',NaN,'df1',NaN,'df2',NaN,'sdRE',[NaN NaN], ...
             'sdResid',NaN,'boundary',false,'formula',formula,'model',[]);
try
    lme = fitlme(T, formula);
    % Satterthwaite, not the default 'residual': with residual df the Group F-test
    % is denominated by n_subjects - p (~1728 here) no matter how the random
    % effects are specified, which is exactly the pseudo-replication we are
    % trying to avoid. Satterthwaite df reflect the random-effect structure.
    aL  = anova(lme, 'DFMethod', 'satterthwaite');
    row = strcmp(aL.Term,'Group');
    vc  = covarianceParameters(lme);
    nRE = numel(strfind(formula,'(1|'));
    sd  = cellfun(@(x) sqrt(x(1)), vc(:)');
    sd  = sd(1:min(nRE,numel(sd)));
    out.p   = aL.pValue(row); out.F   = aL.FStat(row);
    out.df1 = aL.DF1(row);    out.df2 = aL.DF2(row);
    out.sdRE    = [sd nan(1, max(0,2-numel(sd)))];
    out.sdResid = sqrt(lme.MSE);
    out.boundary = any(sd < 1e-8 * max(sqrt(lme.MSE), eps));
    out.model = lme;
catch ME
    warning('run_globalmean_bygroup:lme','LME "%s" failed: %s', formula, ME.message);
end
end
