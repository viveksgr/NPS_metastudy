function [T, R] = run_qc_mean_stats(Q, cfg, varargin)
% RUN_QC_MEAN_STATS  Do study means differ? Do intervention-class means differ?
%
%   [T, R] = run_qc_mean_stats(Q, cfg)              % Q from qc_pipeline_metrics
%   [T, R] = run_qc_mean_stats(Q, cfg, 'Metric','gm')
%
% Answers the two questions the QC mean plot raises, for each preprocessing
% stage, and returns them as one comparison table T (plus the full per-pipeline
% results in R).
%
% THE TWO QUESTIONS ARE NOT THE SAME TEST
%
% 1. DO STUDY MEANS DIFFER? -- i.e. is there between-study structure in the
%    readout at all. One-way ANOVA over the arms, at subject level, since each
%    arm has many subjects and the question is whether arm explains variance
%    beyond within-arm noise. Reported as
%      .sdArm   SD of the arm means, in data units
%      .eta2Arm fraction of subject-level variance attributable to arm
%    With ~1758 subjects in 43 arms this is always significant -- the p-value is
%    not the interesting part. eta2Arm is: it is the batch-effect share, and
%    watching it fall across the pipelines is the point of the figure.
%
% 2. DO INTERVENTION-CLASS MEANS DIFFER? -- delegated to
%    run_globalmean_bygroup, because the unit of inference has to be the ARM,
%    not the subject. Study and intervention are nearly collinear here (37
%    studies / 43 arms), so a subject-level test of class would be
%    pseudo-replication: it would borrow 1758 df from what are really 43
%    independent units. That function runs the ANOVA on arm means (the honest
%    test), Kruskal-Wallis (which matters for the raw stage, whose per-study
%    scaling produces extreme outliers), and a nested LME that flags itself when
%    a variance component collapses to the boundary.
%
%    So: a large eta2Arm with a null class test means the studies differ but not
%    by intervention -- scanner/protocol/batch, not mechanism.
%
% Inputs
%   Q    1 x nPipe struct array from qc_pipeline_metrics (or a single one)
%   cfg  from nps_study_config (uses .Group_labels, .StudyID, .ColNames)
%
% Options
%   'Metric'    which qc field to test (default 'gm')
%   'Names'     pipeline names (default raw / L2-rescaled / WM/CSF-normalized)
%   'Verbose'   print the comparison (default true)
%
% Output
%   T  table, one row per pipeline: nArm, nSubj, sdArm, eta2Arm, F/p for arm,
%      then the class-level F/p/eta2, KW p, and the LME p with its boundary flag
%   R  1 x nPipe struct array of the full run_globalmean_bygroup results
%
% See also QC_PIPELINE_METRICS, RUN_GLOBALMEAN_BYGROUP, PLOT_PIPELINE_QC_GRID.

p = inputParser;
addParameter(p,'Metric','gm',@(x)ischar(x)||isstring(x));
addParameter(p,'Names',{'raw','L2-rescaled','WM/CSF-normalized'},@iscellstr);
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
met = char(p.Results.Metric);
vb  = p.Results.Verbose;

nP = numel(Q);
nm = p.Results.Names;
if numel(nm) < nP
    nm = arrayfun(@(i)sprintf('pipe%d',i), 1:nP, 'UniformOutput', false);
end

rows = cell(nP,1);
for r = 1:nP
    assert(isfield(Q(r), met), ...
        'run_qc_mean_stats: qc_pipeline_metrics has no field "%s"', met);
    gm = Q(r).(met);
    gm = gm(:)';
    assert(numel(gm)==cfg.nInterv, ...
        'run_qc_mean_stats: metric has %d arms, cfg expects %d', ...
        numel(gm), cfg.nInterv);

    % ---- 1. do the arm means differ? subject-level one-way ANOVA over arms ----
    y = []; armOf = [];
    for i = 1:numel(gm)
        v = gm{i}(:); v = v(~isnan(v));
        y = [y; v];  armOf = [armOf; repmat(i,numel(v),1)];   %#ok<AGROW>
    end
    [pArm, tblArm] = anova1(y, armOf, 'off');
    ssB = tblArm{2,2}; ssT = tblArm{4,2};
    armMeans = cellfun(@(v) mean(v,'omitnan'), gm);

    % ---- 2. do the class means differ? arm is the unit of inference ----
    Rr = run_globalmean_bygroup(gm, cfg.Group_labels, cfg.StudyID, ...
        'Label', nm{r}, 'Verbose', false);
    if r==1, R = Rr; else, R(r) = Rr; end

    rows{r} = table(string(nm{r}), numel(gm), numel(y), ...
        std(armMeans,'omitnan'), ssB/ssT, tblArm{2,5}, pArm, ...
        Rr.anova.F, Rr.anova.p, Rr.anova.eta2, Rr.kw.p, ...
        Rr.lme.p, Rr.lme.boundary, ...
        'VariableNames', {'pipeline','nArm','nSubj','sdArm','eta2Arm', ...
            'F_arm','p_arm','F_class','p_class','eta2_class','p_class_KW', ...
            'p_class_LME','LME_boundary'});
end
T = vertcat(rows{:});

if vb
    fprintf('\n===== QC mean stats (%s) =====\n', met);
    fprintf('Q1: do STUDY means differ? (subject-level ANOVA over %d arms)\n', T.nArm(1));
    fprintf('%-20s %10s %10s %12s %12s\n','pipeline','sd(arms)','eta2','F','p');
    for r = 1:nP
        fprintf('%-20s %10.4g %10.3f %12.1f %12.3g\n', T.pipeline(r), ...
            T.sdArm(r), T.eta2Arm(r), T.F_arm(r), T.p_arm(r));
    end
    fprintf('\nQ2: do INTERVENTION-CLASS means differ? (unit = arm, n=%d, 8 classes)\n', T.nArm(1));
    fprintf('%-20s %10s %10s %8s %10s %10s\n', ...
        'pipeline','F(7,df)','p','eta2','p (KW)','p (LME)');
    for r = 1:nP
        flag = ''; if T.LME_boundary(r), flag = ' [bnd]'; end
        fprintf('%-20s %10.2f %10.4f %8.3f %10.4f %10.4f%s\n', T.pipeline(r), ...
            T.F_class(r), T.p_class(r), T.eta2_class(r), ...
            T.p_class_KW(r), T.p_class_LME(r), flag);
    end
    fprintf(['\n[bnd] = a variance component hit the boundary, so that LME p is ' ...
             'optimistic;\n      read the arm-level ANOVA and KW columns.\n']);
end
end
