% RUN_GLOBALMEANS  Do global means differ across the 8 intervention groups,
%                  and how much does that answer depend on preprocessing?
%
%   >> setup
%   >> run_globalmeans
%
% Readout: each subject's global mean over a common brain mask (voxels non-zero
% for every subject in the raw pipeline, per intervention). Compared across the
% three pipelines in data/contrast_cells.mat:
%   data_cell     raw, unprocessed
%   data_cell_sc  each subject rescaled by its L2 norm
%   data_cell2    WM/CSF regressed out
%
% Products
%   outputs/globalmeans_cache.mat   compact per-subject summaries (built once)
%   outputs/fig_globalmeans_bygroup.png   3-panel bar figure
%   outputs/globalmeans_bygroup.csv       per-group table, all pipelines
%   outputs/globalmeans_byinterv.csv      per-intervention table, all pipelines

CACHE = nps_path('outputs/globalmeans_cache.mat');
if ~exist(CACHE,'file')
    fprintf('cache not found; building from data/contrast_cells.mat (~2.5 min)...\n');
    build_globalmean_cache('Out',CACHE);
end
S = load(CACHE);
res = S.res; Group_labels = S.Group_labels; StudyID = S.StudyID;
pipeFields = {'data_cell','data_cell_sc','data_cell2'};

% palette shared with the Cohen's-d figures in Basic_code.m
cl_mat = [0 113 188; 216 82 24; 236 176 31; 125 46 141; ...
          118 171 47; 76 189 237; 161 19 46; 247 129 191]/255;

% fixed group order for all three panels, so bars line up across pipelines
gOrder = unique(Group_labels);

%% stats + figure
Rall = struct();
fig = figure('Color','w','Position',[60 60 1560 430]);
for pp = 1:numel(pipeFields)
    P = res.(pipeFields{pp});
    R = run_globalmean_bygroup(P.gm, Group_labels, StudyID, ...
        'Label', sprintf('%s (%s)', P.name, P.label));
    Rall.(pipeFields{pp}) = R;

    ax = subplot(1,3,pp);
    plotGlobalMeanBars(R, 'Axes',ax, 'Colors',cl_mat, 'Order',gOrder, ...
        'Title', sprintf('%s  -  %s', P.name, P.label), ...
        'YLabel','global mean over brain mask (a.u.)');
end
sgtitle('Global mean by intervention group, three preprocessing pipelines', ...
    'FontWeight','bold');
exportgraphics_safe(fig, nps_path('outputs/fig_globalmeans_bygroup.png'));

%% per-pipeline scale note (why the panels are not on a common y-axis)
fprintf('\n=== pipeline scale / nuisance diagnostics ===\n');
fprintf('%-14s %10s %10s %10s %10s\n','pipeline','sd(iv mean)','mean |gm|','mean L2','zero-frac');
for pp = 1:numel(pipeFields)
    P = res.(pipeFields{pp});
    ivm = cellfun(@mean, P.gm);
    fprintf('%-14s %10.4g %10.4g %10.4g %10.3f\n', P.name, std(ivm), ...
        mean(abs(ivm)), mean(cellfun(@mean,P.l2)), mean(cellfun(@mean,P.fzero)));
end

%% tables
Tg = table(); Ti = table();
for pp = 1:numel(pipeFields)
    R = Rall.(pipeFields{pp}); nm = pipeFields{pp};
    g = R.byGroup; iv = R.byInterv;
    if isempty(Tg)
        Tg = g(:,{'Group','nInterv','nSubj'});
        Ti = iv(:,{'interv','StudyID','Group','nSubj'});
    end
    Tg.(['mean_' nm]) = g.mean; Tg.(['sem_' nm]) = g.sem;
    Ti.(['mean_' nm]) = iv.mean; Ti.(['sem_' nm]) = iv.sem;
end
writetable(Tg,nps_path('outputs/globalmeans_bygroup.csv'));
writetable(Ti,nps_path('outputs/globalmeans_byinterv.csv'));
fprintf('\nwrote outputs/fig_globalmeans_bygroup.png and the two CSVs\n');

%% the only group contrasts that are not study-confounded
W = Rall.data_cell2.withinStudy;
if ~isempty(W)
    fprintf('\n=== within-study, group-crossing arm pairs (data_cell2) ===\n');
    disp(W);
end

function exportgraphics_safe(f, p)
    try exportgraphics(f, p, 'Resolution', 150);
    catch, print(f, p, '-dpng', '-r150'); end
end
