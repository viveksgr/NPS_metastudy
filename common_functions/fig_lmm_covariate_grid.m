function res = fig_lmm_covariate_grid(varargin)
% FIG_LMM_COVARIATE_GRID  3x2 panel: Pain / NPS / SIIPS, unadjusted vs adjusted
% for stimulation site and pain modality.
%
%   res = fig_lmm_covariate_grid()
%   res = fig_lmm_covariate_grid('out','outputs/fig_lmm_covariates.png')
%
% ROWS are the three outcomes, COLUMNS are the same model with and without the
% two study-level covariates, so each row shows directly what adjusting costs.
%
% ORIENTATION AND SORT ORDER ARE CHOSEN SO THE ANALGESIC END ALWAYS LEADS.
% The behavioural row is ANALGESIA (relief, positive = more relief) and sorts
% descending, so the strongest analgesia is leftmost. The two signature rows
% keep their own convention -- NPS and SIIPS are pain patterns, so analgesia is
% NEGATIVE there and they are not flipped -- but they sort ASCENDING, so the
% most negative, i.e. again the strongest analgesia, is leftmost. Every panel
% therefore reads left-to-right as most to least analgesic, without any row
% having its sign silently reversed.
%
% The covariates:
%
%   OnArm    1 = stimulus on arm/hand, 0 = anywhere else. The non-arm group
%            pools calf/leg with the two visceral (rectal distension) studies;
%            there are only 6 non-arm arms, far too few to separate sites, so
%            this is arm vs NOT-on-arm.
%   Thermal  1 = contact heat or laser, 0 = electrical, pressure or visceral.
%            34 of 43 arms are contact heat, so the binary is the only version
%            of modality that is estimable here.
%
% Both are nuisance covariates. They are in the model so the class betas are
% adjusted for them, not because their own betas are of interest.
%
% THE PAIN ROW USES A DIFFERENT SAMPLE, and that is not a bug. One arm
% (Brascher_2016_control, the imaging-only acquisition) has no behavioural
% ratings, so Pain is fit on 42 arms / 1736 subjects while NPS and SIIPS use
% all 43 / 1758. The subtitle of each panel says which.
%
% DO NOT index the fixed effects positionally here. fitlme orders fixed effects
% by TABLE COLUMN order, not formula order, and the covariates come before the
% class dummies -- so with covariates in, row 1 is OnArm, not Cognitive. The
% eight class rows are selected by name, which also preserves the alphabetical
% order cl_mat's colours assume.
%
% Options
%   'datamat'   datamat to read NPS/SIIPS/analgesia from (default the ICA one)
%   'covfile'   per-arm covariate csv (default worksheets/study_modality_site.csv)
%   'colors'    8x3 class colours (default lines(8))
%   'out'       figure stem; save_fig writes png/fig/pdf and save_stats writes
%               outputs/lmm_covariate_grid.csv
%
% Returns res with the six models and the per-outcome comparison tables.

p = inputParser;
addParameter(p,'datamat',nps_path('data/datamat_ica/datamat.mat'));
addParameter(p,'covfile',nps_path('worksheets/study_modality_site.csv'));
addParameter(p,'colors',[]);
addParameter(p,'out',nps_path('outputs/fig_lmm_covariate_grid.png'));
parse(p,varargin{:}); cfg = p.Results;

GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
CLS = strjoin(GRP,' + ');
COV = 'OnArm + Thermal';
clsRows = @(st) st(ismember(string(st.Name), string(GRP)), :);

cl_mat = cfg.colors; if isempty(cl_mat), cl_mat = lines(numel(GRP)); end

% ---- per-arm covariates, asserted into the canonical arm order ----------
C = readtable(cfg.covfile,'TextType','string');
S = load(ica_roi_cells(),'contrastCells','Group_labels','ColNames');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(height(C)==numel(ni), 'covariate file has %d rows, %d arms', height(C), numel(ni));
assert(all(C.study==string(S.ColNames(:))), ...
    'covariate file is not in ColNames order -- refusing to fit');
Group_labels = S.Group_labels;

% ---- paper-level study id, one per ARM, in ColNames order --------------
% createMixedDesignFullDummyTable numbers StudyID BY ARM (1..43), which makes
% the six crossover studies look like twelve independent ones -- including the
% MPA2 pair, which is the same 52 subjects scanned under two modalities.
% (1|StudyID) cannot absorb structure it is not told about, so that version
% understates the class SEs. Both designs below therefore overwrite StudyID
% with the hand-curated paper-level id (37 studies, 36 with ratings), which is
% what build_dataframes' own LMMs use.
cfgS = nps_study_config('Strict', false);
assert(isequal(cellstr(string(cfgS.ColNames(:))), cellstr(string(S.ColNames(:)))), ...
    'fig_lmm_covariate_grid: nps_study_config arm order differs from the ROI cache');
paperID = cfgS.StudyID(:);
assert(numel(paperID)==numel(ni), 'paper-level id has %d entries, %d arms', ...
    numel(paperID), numel(ni));

D = load(cfg.datamat,'tbl2'); T = D.tbl2;
assert(height(T)==sum(ni), 'datamat has %d rows, arms sum to %d', height(T), sum(ni));

% ---- the two designs ---------------------------------------------------
% full: every arm, for NPS and SIIPS.
[tblF] = createMixedDesignFullDummyTable(Group_labels, ni, ...
    [C.OnArm C.Thermal], {'OnArm','Thermal'});
assert(isequal(tblF{:,GRP}, T{:,GRP}), 'full design is not row-aligned to the datamat');
tblF.StudyID = categorical(repelem(paperID, ni));
tblF.NPS   = zscore(T.NPS);
tblF.SIIPS = zscore(T.SIIPS);

% reduced: drop the arms with no behavioural ratings, for Pain.
analg = analgesia_from_table(T);
armOf = repelem((1:numel(ni))', ni);
hasB  = ~isnan(analg);
keepArm = find(accumarray(armOf, hasB, [numel(ni) 1], @any));
drop = setdiff(1:numel(ni), keepArm);
assert(all(arrayfun(@(a) all(hasB(armOf==a)) || ~any(hasB(armOf==a)), 1:numel(ni))), ...
    'an arm is only partly rated -- the reduced design assumes whole arms drop');
[tblR] = createMixedDesignFullDummyTable(Group_labels(keepArm), ni(keepArm), ...
    [C.OnArm(keepArm) C.Thermal(keepArm)], {'OnArm','Thermal'});
% Analgesia-oriented, i.e. the NEGATIVE of the `pain` column Basic_code fits.
% Every beta below is therefore "more relief", and the row sorts descending.
tblR.StudyID = categorical(repelem(paperID(keepArm), ni(keepArm)));
tblR.analgesia = analg(hasB);
assert(height(tblR)==sum(hasB), 'reduced design %d rows vs %d rated subjects', ...
    height(tblR), sum(hasB));
fprintf(['full design %d subjects / %d arms / %d studies; ' ...
         'pain design %d / %d / %d (dropped %s)\n'], ...
    height(tblF), numel(ni), numel(unique(paperID)), ...
    height(tblR), numel(keepArm), numel(unique(paperID(keepArm))), ...
    strjoin(cellstr(string(S.ColNames(drop))), ', '));

% {response, table, label, sort direction}. 'ascend' on the signatures puts
% their most negative (= most analgesic) class first, matching the analgesia row.
OUT = {'analgesia', tblR, 'Analgesia (relief)',   'descend'; ...
       'NPS',       tblF, 'NPS',                  'ascend'; ...
       'SIIPS',     tblF, 'SIIPS',                'ascend'};
fig = figure('Position',[60 40 1020 1180],'Color','w');
tl = tiledlayout(fig, 3, 2, 'TileSpacing','compact','Padding','compact');
res = struct();
rowsOut = {};

for r = 1:size(OUT,1)
    yy = OUT{r,1}; tb = OUT{r,2}; lab = OUT{r,3}; sdir = OUT{r,4};
    m0 = fitlme(tb, [yy ' ~ -1+ ' CLS ' + (1|StudyID)']);
    m1 = fitlme(tb, [yy ' ~ -1+ ' CLS ' + ' COV ' + (1|StudyID)']);
    [~,~,s0] = fixedEffects(m0,'dfmethod','satterthwaite');
    [~,~,s1] = fixedEffects(m1,'dfmethod','satterthwaite');
    r0 = clsRows(s0); r1 = clsRows(s1);

    ax = nexttile(tl, (r-1)*2 + 1);
    plotFixedEffects(r0, cl_mat, 'specialIntercept', false, 'Model', m0, ...
        'PlotType','violin','ShowSubjects',true,'ViolinWidth',0.30, ...
        'SortDirection',sdir,'Parent',ax);
    title(ax, sprintf('%s  --  unadjusted  (n = %d, %d studies)', lab, height(tb), ...
        numel(categories(tb.StudyID))), 'FontSize',10,'FontWeight','bold');

    ax = nexttile(tl, (r-1)*2 + 2);
    plotFixedEffects(r1, cl_mat, 'specialIntercept', false, 'Model', m1, ...
        'PlotType','violin','ShowSubjects',true,'ViolinWidth',0.30, ...
        'SortDirection',sdir,'Parent',ax);
    title(ax, sprintf('%s  --  + site & modality', lab), ...
        'FontSize',10,'FontWeight','bold');

    res.(yy) = struct('base',m0,'cov',m1,'stats_base',r0,'stats_cov',r1);
    res.(yy).compare = compare_cov_adjustment(m0, m1, lab);

    j0 = find(ismember(string(s1.Name),"OnArm"),1);
    j1 = find(ismember(string(s1.Name),"Thermal"),1);
    for k = 1:height(r0)
        rowsOut(end+1,:) = {lab, r0.Name{k}, r0.Estimate(k), r0.SE(k), r0.pValue(k), ...
            r1.Estimate(k), r1.SE(k), r1.pValue(k), ...
            (r1.Estimate(k)-r0.Estimate(k))/r0.SE(k), ...
            s1.Estimate(j0), s1.pValue(j0), s1.Estimate(j1), s1.pValue(j1), ...
            height(tb), numel(categories(tb.StudyID)), ...
            string(ternary_local(strcmp(sdir,'descend'),'positive','negative'))}; %#ok<AGROW>
    end
end

title(tl, {['Intervention effects, unadjusted vs adjusted for stimulation site ' ...
    '(arm vs not) and modality (thermal vs not)'], ...
    'every panel is ordered most-analgesic first: analgesia descending, NPS/SIIPS ascending'}, ...
    'FontWeight','bold','FontSize',12);
save_fig(cfg.out);

save_stats(cell2table(rowsOut, 'VariableNames', ...
    {'Outcome','Class','beta_base','SE_base','p_base','beta_adj','SE_adj','p_adj', ...
     'delta_in_SE','OnArm_beta','OnArm_p','Thermal_beta','Thermal_p','nSubj','nArm', ...
     'analgesic_direction'}), ...
    'outputs/lmm_covariate_grid.csv');
end

function v = ternary_local(c,a,b)
if c, v = a; else, v = b; end
end
