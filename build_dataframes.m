% BUILD_DATAFRAMES  Run-once builder: raw studies -> the dataframes in data/.
%
%   >> setup
%   >> build_dataframes
%
% The whole of the old Basic_code.m, in order: acquire the data, preprocess it,
% check it, freeze the dataframes into data/ so nothing downstream ever touches
% the Dropbox study folders again, and then run the mixed models on what it just
% built. Steps are individually toggleable, so once data/ is populated you can
% re-run just the models with DO_LMM and everything above it false.
%
% WRITES
%   data/contrast_cells.mat   data_cell2 (voxelwise fmri_data cells, WM/CSF
%                             pipeline), contrastCells (ROI averages),
%                             Group_labels, StudyID, ColNames  [~3 GB]
%   data/contrast_cells_roi_cov95_f50.mat  contrastCells alone (~6 MB), over the
%                             coverage-restricted ROI basis; the cache run_ica reads.
%                             Name carries the coverage rule (ica_roi_cells_path).
%   data/datamat_base.mat     tbl2 (subject-level base table, 13 cols; step 7
%                             appends CPos/CNeg), cl_mat
%   data/contrast_axes.mat    tmap_iv/ts from the voxelwise GLM plus the pos/neg
%                             ROI masks the CPos/CNeg models use
%   outputs/lmm_coefficients.csv   every LMM coefficient, tagged by model
%   outputs/qc_pipeline_metrics.mat  per-subject compartment metrics per stage
%   outputs/qc_mean_stats.csv        study-heterogeneity + class tests per stage
%   outputs/eta2_bootstrap.mat       bootstrap/permutation variance shares
%   outputs/fig_eta2_variance_share  study vs class variance share, 3 stages
%   outputs/coverage_fracsub.mat     per-voxel per-arm subject fractions (the
%                                    ONLY record of study coverage -- see below)
%   outputs/coverage_by_arm.csv      % of the grid each arm images
%   outputs/coverage_by_region.csv   mean % coverage per atlas region
%   outputs/fig_coverage_map         % of studies imaging each voxel (+ curve)
%   outputs/coverage_pct.nii         % coverage, analysis grid (not template)
%   outputs/coverage_mask_p100.nii   binary mask: imaged by ALL studies
%   outputs/coverage_mask_p90.nii    binary mask: imaged by >=90% of them
%   outputs/arm_mean_maps.mat        per-arm mean contrast maps (stage 1)
%   outputs/class_glm.mat            per-class contrasts + permutation nulls
%   outputs/class_glm_summary.csv    per class: arms, max |diff|, FWE count
%   outputs/class_glm_count_null.{mat,csv}  suprathreshold counts vs a
%                                    permutation null (p<.05/.01/.001)
%   outputs/fig_class_glm_*          one montage per class + omnibus F
%   outputs/fig_class_slice_grid*    2 x 8 slice grid (top 1% and p<.05)
%   outputs/fig_omnibus_F           composite: cluster slices + class gradient
%   outputs/omnibus_F_clusters.csv   cluster table for that figure
%   outputs/class_slice_grid.csv     slice drawn + threshold per class
%
% READ BY
%   run_ica.m       contrast_cells.mat + datamat_base.mat -> data/datamat_ica/
%                   datamat.mat (base table + IC1..ICK)
%   run_displays.m  data/datamat.mat (the IC-augmented table run_ica produces)
%
% NB datamat_base.mat is deliberately a NEW name: data/datamat.mat is the
% IC-augmented table and run_displays.m reads its IC columns positionally
% (VariableNames(14:end-1)), so overwriting it with the 13-column base would
% break that script.
%
% RUNTIME  ~15 min, mostly the imaging harvest/align and the WM/CSF pass.
% Needs the Dropbox study folders, CanlabCore, SPM12 and the curation
% spreadsheet -- see nps_study_config for every path and hard-coded spec.
%
% Set any step to false to skip it (later steps reload what they need).

clc; setup;
% Shared toolbox-path helper (CanlabCore + SPM12 + Neuroimaging_Pattern_Masks,
% which is where apply_all_signatures and the canlab2024 atlases live). The name
% is historical -- it predates this script but covers exactly the same set.
ica_add_toolboxes;

DO_BEHAV   = true;    % 1. behavioural ratings
DO_IMAGING = true;    % 2. voxelwise pipeline(s)              (slow)
DO_QC      = true;    % 3. preprocessing checks               (figures)
DO_SIGS    = true;    % 4. NPS/SIIPS per subject
DO_TABLE   = true;    % 5. assemble + save tbl2
DO_GLM     = true;    % 6. voxelwise GLM + montage            (slow)
DO_PARC    = true;    % 7. parcellation -> contrastCells, pos/neg ROI axes
DO_DESCR   = true;    % 8. descriptive study-level effect-size figures
DO_SAVE    = true;    % 9. write data/contrast_cells.mat      (~3 GB)
DO_LMM     = true;    % 10. linear mixed models               (figures + csv)
DO_CLASSGLM = false;  % 6b. per-class contrast maps       (OFF: see below)
% Coverage floor for the class GLM: a voxel is analysed only where at least
% this FRACTION OF ARMS imaged it. 1.0 = fully balanced, every arm present at
% every tested voxel (177073 of 232009 brain voxels, 76.3%). Lower it to trade
% balance for brain volume: 0.9 gives 220694 (95.1%). Without this the brain
% mask alone let voxels covered by as few as 16 of 43 arms into the test.
CLASSGLM_ARMFRAC = 1.0;

% Build raw and L2-rescaled alongside data_cell2 so step 3 can compare what each
% preprocessing stage did. Costs ~6 GB of extra peak memory and buys only the QC
% table -- neither is ever saved, and nothing downstream reads them.
% (%#ok<*UNRCH> below: whichever way this flag is set, Code Analyzer calls the
% other branch unreachable. Suppressed file-wide so toggling it stays lint-clean.)
COMPARE_PIPELINES = true;   %#ok<*UNRCH>

% Expected totals, asserted rather than assumed: 43 interventions (one of them
% imaging-only) over 37 studies. Bump these deliberately if the study set grows.
N_SUBJ_EXPECTED = 1758;

CC_MAT   = nps_path('data/contrast_cells.mat');
% Coverage restriction for the ROI basis (see nps_analysis_atlas). 95% means
% "at most one of the 37 studies missing" -- coverage can only take k/37 values,
% so any cut in (94.6, 97.3] picks the same voxels. 0 disables the restriction.
COVERAGE    = 95;
COV_MINFRAC = 0.5;    % drop an ROI keeping less than this fraction of its voxels
BASE_MAT = nps_path('data/datamat_base.mat');
AXES_MAT = nps_path('data/contrast_axes.mat');
COV_MAT  = nps_path('outputs/coverage_fracsub.mat');
ARM_MAT  = nps_path('outputs/arm_mean_maps.mat');
CLS_MAT  = nps_path('outputs/class_glm.mat');
ATLAS    = 'canlab2024_coarse_fmriprep20_2mm';

cfg = nps_study_config();
fprintf('\n===== BUILD_DATAFRAMES =====\n');
fprintf('%d interventions / %d studies / %d classes\n', ...
    cfg.nInterv, cfg.nStudy, cfg.nGroup);
fprintf('neural-only (no ratings): %s\n', cfg.noBehavReason);

%% 1. Behavioural -------------------------------------------------------
if DO_BEHAV
    BigDat_n = build_behavioral_matrix(cfg);
    plot_sorted_bar_with_errors(BigDat_n, cfg.ColNames);
    sgtitle('Behavioural ratings by intervention (analgesia-signed; larger = more relief)');
    save_fig(nps_path('outputs/fig_build_behavioral.png'));
end

%% 2. Imaging: the WM/CSF pipeline (+ the other two if comparing) --------
if DO_IMAGING
    if COMPARE_PIPELINES
        P = build_contrast_objects(cfg, 'Pipelines', {'raw','sc','csf'});
        data_cell = P.data_cell; data_cell_sc = P.data_cell_sc;
    else
        P = build_contrast_objects(cfg, 'Pipelines', {'csf'});
    end
    data_cell2 = P.data_cell2;
    nSub       = P.nSub;
    % Coverage fractions must be cached now: nothing downstream can rebuild them
    % (see build_contrast_objects / build_coverage_map). Small file, and it lets
    % step 6 redraw the map without re-harvesting.
    if isfield(P,'fracSub')
        fracSub = P.fracSub; covVolInfo = P.covVolInfo; nSubArm = P.nSub;
        if ~exist('outputs','dir'), mkdir('outputs'); end
        save(COV_MAT,'fracSub','covVolInfo','nSubArm','-v7.3');
        fprintf('wrote %s\n', COV_MAT);
        clear fracSub covVolInfo nSubArm
    end
    clear P
    assert(sum(nSub)==N_SUBJ_EXPECTED, ...
        ['build_dataframes: %d subjects total, expected %d. If the study set ' ...
         'really changed, update N_SUBJ_EXPECTED and rebuild tbl2 and every ' ...
         'cached datamat too.'], sum(nSub), N_SUBJ_EXPECTED);

    % Persist the voxelwise cell NOW rather than at the end. It is by far the
    % most expensive thing this script makes, and a failure anywhere in steps
    % 4-8 would otherwise throw the whole rebuild away. contrastCells is
    % appended after the parcellation in step 9.
    if DO_SAVE
        fprintf('--- persisting data_cell2 to %s ---\n', CC_MAT);
        ColNames = cfg.ColNames; Group_labels = cfg.Group_labels; StudyID = cfg.StudyID;
        save(CC_MAT,'data_cell2','Group_labels','StudyID','ColNames','-v7.3');
        fprintf('wrote %s\n', CC_MAT);
    end
end

%% 3. Preprocessing checks ----------------------------------------------
% What preprocessing did to the data. With COMPARE_PIPELINES the table covers
% all three stages: the raw cell has per-study scaling spanning orders of
% magnitude, so its group means are uninterpretable on their own -- that is the
% point of the other two. (See run_globalmeans.m for the full by-group
% comparison, which reads the pipelines from its own cache.)
if DO_QC
    fprintf('\n--- preprocessing checks ---\n');
    fprintf('%-14s %10s %10s %10s %10s\n','pipeline','mean L2','cv L2','zero-frac','nan-frac');
    if COMPARE_PIPELINES
        qcNames = {'data_cell','data_cell_sc','data_cell2'};
        qcCells = {data_cell, data_cell_sc, data_cell2};
    else
        qcNames = {'data_cell2'};
        qcCells = {data_cell2};
    end
    for qq = 1:numel(qcNames)
        dc = qcCells{qq};
        l2 = []; zf = []; nf = [];
        for ii = 1:numel(dc)
            D = double(dc{ii}.dat);
            l2 = [l2; sqrt(sum(D.^2,1))'];              %#ok<AGROW>
            zf = [zf; mean(D==0,1)'];                   %#ok<AGROW>
            nf = [nf; mean(~isfinite(D),1)'];           %#ok<AGROW>
        end
        fprintf('%-14s %10.4g %10.4f %10.3f %10.3g\n', qcNames{qq}, ...
            mean(l2), std(l2)/mean(l2), mean(zf), mean(nf));
    end
    clear qcCells

    % Extended-data QC: per-study GM means, one row per preprocessing stage.
    % Needs all three pipelines to be informative, so it is skipped unless
    % COMPARE_PIPELINES built them. The metrics are cached so the figure can be
    % restyled later without rebuilding the imaging:
    %   S = load('outputs/qc_pipeline_metrics.mat');
    %   plot_pipeline_qc_grid([], cfg, 'Q', S.qcQ);
    if COMPARE_PIPELINES
        Pq = struct('data_cell',{data_cell},'data_cell_sc',{data_cell_sc}, ...
                    'data_cell2',{data_cell2});
        [fq, qcQ] = plot_pipeline_qc_grid(Pq, cfg);
        save_fig(nps_path('outputs/fig_qc_pipeline_means.png'),'Figure',fq);
        save(nps_path('outputs/qc_pipeline_metrics.mat'),'qcQ');
        clear Pq

        % Do the study means differ, and do the intervention-class means differ?
        % Two different tests with two different units of inference -- see
        % run_qc_mean_stats.
        qcStats = run_qc_mean_stats(qcQ, cfg);
        writetable(qcStats,nps_path('outputs/qc_mean_stats.csv'));

        % eta2 = share of variance explained by group, per stage: study
        % (subject-level, 43 arms) and class (arm-level, 8 classes). Two bars
        % panels + a CSV. The dashed null in the figure is NOT zero -- see
        % run_eta2_bootstrap.
        Reta = run_eta2_bootstrap(qcQ, cfg, 'NBoot',5000, 'NPerm',5000);
        save(nps_path('outputs/eta2_bootstrap.mat'),'Reta');
        fe = plotEta2Bars(Reta);
        save_fig(nps_path('outputs/fig_eta2_variance_share.png'),'Figure',fe);
        fprintf('wrote outputs/qc_mean_stats.csv\n');
    else
        fprintf(['[skip] the 3x3 pipeline QC grid needs COMPARE_PIPELINES = true ' ...
                 '(raw and _sc are not built otherwise)\n']);
    end

    % per-subject global mean, one panel per intervention
    figure('Position',[50 50 1400 800]);
    for ii = 1:min(30, numel(data_cell2))
        subplot(5,6,ii); plotGlobalMeans(data_cell2{ii});
        ylim([-2 2]); title(cfg.ColNames{ii},'Interpreter','none','FontSize',7);
    end
    sgtitle('Global mean +/- SD per subject (data_cell2, WM/CSF-regressed)');
    save_fig(nps_path('outputs/fig_build_globalmeans_panels.png'));
end

%% 4. Signatures --------------------------------------------------------
if DO_SIGS
    fprintf('\n--- applying signatures ---\n');
    Sgn_dat = apply_all_signatures(data_cell2, 'conditionnames', cfg.ColNames);
end

%% 5. Subject-level base table -----------------------------------------
if DO_TABLE
    [tbl2, tinfo] = build_subject_table(cfg, BigDat_n, Sgn_dat, nSub);
    cl_mat = cfg.cl_mat;
    ColNames = cfg.ColNames; Group_labels = cfg.Group_labels; StudyID = cfg.StudyID;
    save(BASE_MAT,'tbl2','cl_mat','ColNames','Group_labels','StudyID');
    fprintf('wrote %s (%d x %d)\n', BASE_MAT, height(tbl2), width(tbl2));

    % fidelity check against the shipped table, when one is present
    if exist(nps_path('data/datamat.mat'),'file')==2
        O = load(nps_path('data/datamat.mat'),'tbl2');
        if height(O.tbl2)==height(tbl2)
            % The old snapshot stores a pain-oriented `pain` column where the
            % current schema stores analgesia, so compare against its negative.
            for v = {'NPS','SIIPS'}
                if ismember(v{1}, O.tbl2.Properties.VariableNames)
                    rr = corr(tbl2.(v{1}), O.tbl2.(v{1}), 'rows','complete');
                    fprintf('  vs data/datamat.mat: %-10s r = %+.4f\n', v{1}, rr);
                end
            end
            rr = corr(tbl2.analgesia, analgesia_from_table(O.tbl2), 'rows','complete');
            fprintf('  vs data/datamat.mat: %-10s r = %+.4f\n', 'analgesia', rr);
            fprintf('  StudyID identical: %d\n', isequal(tbl2.StudyID, O.tbl2.StudyID));
        else
            fprintf('  [skip] data/datamat.mat has %d rows vs %d here\n', ...
                height(O.tbl2), height(tbl2));
        end
    end
end

%% 6. Voxelwise GLM -----------------------------------------------------
% WHAT THIS ACTUALLY TESTS: the GRAND MEAN analgesia contrast, with one
% intercept per intervention. Not a group comparison.
%
% Read voxelwiseLM before changing the call. Its design is
%   X = [ones(N,1), Z, M]        (M = per-intervention intercepts)
% with the contrast regressor G commented out on the line above, and the
% st_vec-driven design M2 built but never used. So BOTH the `C` and `st_vec`
% arguments are inert: they are accepted, and they do not enter the model. With
% regnum = 1 the tested column is the grand-mean intercept, i.e. a one-sample
% test of "where is there a consistent low-minus-high-pain effect across all
% 1758 subjects".
%
% C and StudyID are still passed so the call documents intent and so it starts
% working the day G is restored -- but do not read the resulting map as a
% placebo contrast, and do not "fix" the arguments expecting the map to change.
% If you do want Placebo vs the rest, G has to go back into X in voxelwiseLM.
if DO_GLM
    fprintf('\n--- voxelwise GLM ---\n');
    isPlac = ismember(strrep(cfg.Group_labels,'+','_'), {'Placebo','Placebo_C'});
    C = double(isPlac) + 1;
    [tmap_iv, pmap_iv, df, ts] = voxelwiseLM(data_cell2, C, cfg.StudyID, 1);
    fprintf('df = %s | thresholds ts = [%.3f %.3f]\n', mat2str(df), ts(1), ts(2));

    tmap_thr = tmap_iv;
    tmap_thr.dat(tmap_thr.dat < ts(1) & tmap_thr.dat > -ts(2)) = 0;
    tmpl   = image_vector('image_names','fmriprep20_template.nii');
    tiv_rs = resample_space(tmap_thr, tmpl);
    % Display-only, and the montage backend can fail when running headless
    % (matlab -batch). tmap_iv/ts are what steps 7 and 10 actually consume, so a
    % rendering failure must not abandon a 45-minute build.
    try
        plot_contrast_montage(tiv_rs, 'ts', ts);
        save_fig(nps_path('outputs/fig_build_glm_montage.png'));
    catch ME
        warning('build_dataframes:montage', ...
            'GLM montage failed (%s); continuing -- tmap_iv and ts are unaffected.', ...
            ME.message);
    end

    % ---- coverage: what fraction of studies actually imaged each voxel ----
    % Companion to the GLM map: the t map above is a one-sample test over all
    % 1758 subjects, but not every voxel is informed by every study, and any
    % leave-one-study-out claim needs to know where that bites. Reads the cached
    % fractions rather than the pipeline cells, because data_cell2 cannot answer
    % this -- the WM/CSF shift overwrites the out-of-FOV zeros.
    if exist(COV_MAT,'file')
        Scov = load(COV_MAT);
        COV = build_coverage_map([], cfg, 'FracSub', Scov.fracSub, ...
            'VolInfo', Scov.covVolInfo, 'NSub', Scov.nSubArm);
        try
            plot_coverage_map(COV, 'Out',nps_path('outputs/fig_coverage_map.png'));
        catch ME
            warning('build_dataframes:coverage', ...
                'coverage montage failed (%s); the tables are unaffected.', ME.message);
        end
        writetable(COV.summary, nps_path('outputs/coverage_by_arm.csv'));
        if ~isempty(COV.byRegion)
            writetable(COV.byRegion, nps_path('outputs/coverage_by_region.csv'));
        end
        % NIfTI, in the ANALYSIS grid, for restricting later analyses (ICA,
        % voxelwise tests). Not the display template: a mask in template space
        % is a different grid and would silently misalign with data_cell2.
        % Verified: dim + affine identical to the analysis grid, and
        % apply_mask on an arm map gives exactly the expected voxel count.
        write_coverage_nii(COV);
        fprintf(['wrote outputs/coverage_by_arm.csv + coverage_by_region.csv ' ...
                 '+ coverage_pct.nii + coverage_mask_p*.nii\n']);
        clear Scov
    else
        fprintf(['[skip] no %s -- run step 2 once to cache the coverage ' ...
                 'fractions (they cannot be recovered from data_cell2)\n'], COV_MAT);
    end

    % ---- per-class contrast maps -- OFF BY DEFAULT ----
    % Run once and parked: at the honest unit of inference (43 arms, class
    % sizes 3-11) NO class survives FWE on the mean difference (best:
    % Remifentanil 2.09 vs threshold 2.24). The omnibus F survives in 36
    % voxels, all insula, peak MNI [-38 8 -4], with the expected ordering
    % (Remifentanil -0.93 ... Control +0.21). Results are already written to
    % outputs/class_glm*.{mat,csv} and fig_class_glm_*; set DO_CLASSGLM =
    % true to regenerate (~5 min given a cached arm_mean_maps.mat, plus ~30
    % min to rebuild that if data_cell2 is not in memory).
    %
    % The planned replacement is a SUBJECT-level voxelwise test with
    % pseudo-replication handled by permutation within exchangeability
    % blocks (PALM-style: permute class labels over arms/studies, never over
    % subjects). Note that is a STATISTICAL fix, not a compute one -- an HPC
    % makes voxelwise fitlme feasible but does not repair its df, which is
    % the actual problem (df2 = 1758 vs a permutation-calibrated ~42).
    if DO_CLASSGLM
        % ---- per-class contrast maps (arm-level, two-stage random effects) ----
        % Stage 1: the per-arm mean map. Free here -- data_cell2 is already in
        % memory; standalone it costs ~30 min just to reload the 3.6 GB cell, which
        % is why it is cached.
        if exist('data_cell2','var') && ~isempty(data_cell2)
            armMean = zeros(size(data_cell2{1}.dat,1), cfg.nInterv, 'single');
            armSE   = armMean;
            for ii = 1:cfg.nInterv
                dd = double(data_cell2{ii}.dat);
                armMean(:,ii) = single(mean(dd,2));
                armSE(:,ii)   = single(std(dd,0,2) ./ sqrt(size(dd,2)));
            end
            nSubArm = nSub(:)'; volInfo = data_cell2{1}.volInfo;
            save(ARM_MAT,'armMean','armSE','nSubArm','volInfo','-v7.3');
            fprintf('wrote %s\n', ARM_MAT);
        elseif exist(ARM_MAT,'file')
            Sa = load(ARM_MAT); armMean = Sa.armMean; volInfo = Sa.volInfo; clear Sa
        else
            armMean = [];
            fprintf('[skip] class GLM needs data_cell2 or a cached %s\n', ARM_MAT);
        end

        % Stage 2: class vs rest across the 43 arms, coverage-masked, with a
        % permutation FWE threshold. Uses COV from the coverage block above.
        if ~isempty(armMean) && exist('COV','var')
            % Brain AND coverage. COV.gmIdx alone is only the brain mask -- the
            % per-voxel ArmMask decides which arms contribute, but does not stop a
            % thinly-covered voxel from being tested at all (min was 16 of 43 arms).
            nArmCov = sum(COV.armMask, 2);
            clsMask = COV.gmIdx(:) & nArmCov >= ceil(CLASSGLM_ARMFRAC * cfg.nInterv);
            fprintf('class GLM mask: %d voxels (>=%d/%d arms, %.1f%% of brain)\n', ...
                sum(clsMask), ceil(CLASSGLM_ARMFRAC*cfg.nInterv), cfg.nInterv, ...
                100*sum(clsMask)/sum(COV.gmIdx));

            Rcls = run_class_glm(armMean, cfg, 'ArmMask', COV.armMask, ...
                'Mask', clsMask, 'NPerm', 1000);
            save(CLS_MAT,'Rcls','-v7.3');
            writetable(class_glm_summary(Rcls), nps_path('outputs/class_glm_summary.csv'));

            % Does anything survive an uncorrected threshold? Calibrate the
            % suprathreshold COUNT against a permutation null, not against
            % alpha*nVox: at 3 arms per class the Welch df is ~2 and p<0.001
            % admits ~9x too many voxels under the null, so the analytic
            % expectation makes noise look like overwhelming signal.
            Ccnt = class_glm_count_null(armMean, cfg, 'ArmMask', COV.armMask, ...
                'Mask', clsMask, 'NPerm', 500);
            save(nps_path('outputs/class_glm_count_null.mat'),'Ccnt','-v7.3');
            writetable(Ccnt.table, nps_path('outputs/class_glm_count_null.csv'));
            try
              
                % Compact 2 x 8 companion: one sagitta  plot_class_glm_maps(Rcls, volInfo);l + axial pair per class.
                % Both thresholds, because they say different things -- 'top' is a
                % robust per-class percentile, while p<.05 uncorrected puts 6-11% of
                % tested voxels above threshold against 5% expected by chance, and
                % ranks Social/Placebo+C highest despite their being the WEAKEST by
                % effect size (variance collapse inflating t; see run_class_glm).
                class_slice_grid(Rcls, volInfo, 'Threshold','top', 'TopPct', 1);
                class_slice_grid(Rcls, volInfo, 'Threshold','p', 'PThresh', 0.05, ...
                    'Out', nps_path('outputs/fig_class_slice_grid_p05.png'));

                % The omnibus-F result needs its own figure: 42 voxels cannot be read
                % off a whole-brain montage, and the finding is the ORDERING of the
                % class means at those voxels, not the blob. Composite = zoomed
                % per-cluster slices + the class gradient with every arm as a dot.
                plot_omnibus_f_figure(Rcls, volInfo, armMean, cfg);
            catch ME
                warning('build_dataframes:classglm', ...
                    'class GLM figures failed (%s); the tables are unaffected.', ME.message);
            end
            fprintf('wrote %s + class_glm_summary.csv\n', CLS_MAT);
        end
        clear armMean armSE
    end

    % % signed-threshold montage over the raw range
    % mapmin = min(tiv_rs.dat(:),[],'omitnan'); mapmax = max(tiv_rs.dat(:),[],'omitnan');
    % dat_disp = threshold(tiv_rs, [ts(2) ts(1)], 'raw-outside');
    % montage(dat_disp, 'trans', 'cmaprange', [mapmin ts(2) ts(1) mapmax]);
    % save_fig('outputs/fig_build_glm_montage_signed.png');
end

%% 7. Parcellation -> contrastCells + pos/neg ROI axes ------------------
if DO_PARC
    fprintf('\n--- parcellation (%s) ---\n', ATLAS);
    % Coverage-restricted ROI basis: voxels imaged by fewer than COVERAGE% of
    % the studies are excluded from every ROI mean, and ROIs that keep less
    % than COV_MINFRAC of their volume are dropped rather than being
    % represented by their well-covered fragment. Needs coverage_pct.nii, which
    % step 6 writes -- run this once with DO_GLM on, or set COVERAGE = 0.
    [atlas, atlas_info] = nps_analysis_atlas('Coverage',COVERAGE, ...
        'MinFrac',COV_MINFRAC,'AtlasName',ATLAS);
    nROI = atlas_info.nAfter;
    f_correct = cell(1, numel(data_cell2));
    contrastCells = apply_parc_contrasiobj(data_cell2, atlas, f_correct);

    % ROI-level GLM t. Splits ROIs by the SIGN of the grand-mean analgesia
    % effect (see step 6 -- this is a one-sample map, not a group contrast), so
    % CPos/CNeg below are "ROIs where the average low-minus-high-pain contrast
    % is positive / negative", nothing to do with placebo.
    c_map = extract_roi_averages(tmap_iv, atlas);
    roi_means = zeros(1, nROI);
    for nn = 1:nROI, roi_means(nn) = median(c_map(nn).dat); end
    idx_pos = roi_means >  ts(1);
    idx_neg = roi_means < -ts(2);
    fprintf('%d pos-coding / %d neg-coding ROIs of %d\n', ...
        sum(idx_pos), sum(idx_neg), nROI);

    % study-level ROI means/SEMs over the selected ROIs
    idx_n = 1:nROI;
    idx   = [idx_n(idx_pos) idx_n(idx_neg)];
    sm = cellfun(@(x) mean(x),                  contrastCells, 'UniformOutput', false);
    ss = cellfun(@(x) std(x)./sqrt(size(x,1)),  contrastCells, 'UniformOutput', false);
    studymean_reg_ = vertcat(sm{:});
    studysem_reg_  = vertcat(ss{:});
    studymean_corr = corrcoef(studymean_reg_(:,idx));

    % --- CPos/CNeg subject-level ROI axes, on the FULL table -------
    % Averages of each subject's contrast over the pos-coding and the
    % neg-coding ROIs. These used to be built ad hoc inside step 10 on the
    % behaviour-only subset and then thrown away; they are attached to tbl2
    % here instead, so datamat_base.mat carries them and ica_build_datamat
    % inherits them into data/datamat_ica/datamat.mat (and thence into
    % data/datamat.mat), where the decoding analyses can use them as features.
    % All rows, not the behaviour subset -- the imaging-only arm is still a
    % valid decoding row. CNeg is negated so that, like CPos, larger = more
    % analgesia.
    assert(exist(BASE_MAT,'file')==2, ...
        ['build_dataframes: %s does not exist, so CPos/CNeg have nowhere to ' ...
         'go. Run step 5 (DO_TABLE) at least once first.'], BASE_MAT);
    if ~exist('tbl2','var')
        Btmp = load(BASE_MAT,'tbl2'); tbl2 = Btmp.tbl2; clear Btmp
    end
    CMainAll = vertcat(contrastCells{:});
    assert(size(CMainAll,1)==height(tbl2), ...
        ['build_dataframes: contrastCells give %d subject rows but tbl2 has ' ...
         '%d -- the ROI cells and the table are out of sync.'], ...
        size(CMainAll,1), height(tbl2));
    tbl2.CPos = ( mean(CMainAll(:,idx_pos),2));
    tbl2.CNeg = (-mean(CMainAll(:,idx_neg),2));
    clear CMainAll
    save(BASE_MAT,'tbl2','-append');
    fprintf('attached CPos/CNeg to tbl2 and re-saved %s\n', BASE_MAT);

    save(AXES_MAT,'tmap_iv','pmap_iv','ts','df','roi_means','idx_pos','idx_neg', ...
        'idx','studymean_reg_','studysem_reg_','studymean_corr','ATLAS','atlas_info');
    fprintf('wrote %s\n', AXES_MAT);
end

%% 8. Descriptive study-level figures ----------------------------------
% Effect sizes per intervention for NPS, SIIPS, pain and the pos/neg ROI axes.
% Purely descriptive -- the inferential versions are the models in step 10.
% NB the ellipse overlay options the old script passed here ('GroupRegions',
% 'GroupRegionStyle', 'GroupRegionAlpha') do not exist on the current
% plotCohensD_bivariate_byGroup, so those Basic_code calls errored too. Dropped
% rather than reimplemented; the scatter itself is unchanged.
if DO_DESCR
    fprintf('\n--- descriptive figures ---\n');
    cohensD  = cohensD_table_wrapper(Sgn_dat.NPS,  'Center','mean');
    cohensD2 = cohensD_table_wrapper(Sgn_dat.SIIPS);
    % -BigDat_n is the analgesia-oriented behavioural score (larger = more
    % relief), the same quantity tbl2.analgesia holds. The old script called
    % this cohensD_rawpain, which had the sign backwards after the ratings were
    % re-signed.
    cohensD_analg = cohensD_table_wrapper(-BigDat_n);
    cohensD_analg.Name = cohensD.Name;

    [~, ord] = plotCohensD_byGroup(cohensD, cfg.Group_labels, 'Colors', cfg.cl_mat, ...
        'Sorting', true, 'ShowLegend', true, 'ShowXlabel', true, 'GroupGap', 1, ...
        'RawData', Sgn_dat.NPS, 'FigureTitle','NPS');
    save_fig(nps_path('outputs/fig_build_cohensd_nps.png'));

    plotCohensD_byGroup(cohensD2(ord,:), cfg.Group_labels(ord), 'Colors', cfg.cl_mat, ...
        'Sorting', false, 'ShowLegend', true, 'ShowXlabel', true, 'GroupGap', 1, ...
        'RawData', Sgn_dat.SIIPS, 'FigureTitle','SIIPS');
    save_fig(nps_path('outputs/fig_build_cohensd_siips.png'));

    plotCohensD_byGroup(cohensD_analg, cfg.Group_labels, 'Colors', cfg.cl_mat, ...
        'Sorting', true, 'ShowLegend', true, 'ShowXlabel', true, 'GroupGap', 1, ...
        'RawData', -BigDat_n, 'SortDirection','descend', 'FigureTitle','Analgesia');
    save_fig(nps_path('outputs/fig_build_cohensd_analgesia.png'));

    plotGroupSubjectPie(cohensD, cfg.Group_labels, cfg.cl_mat, ...
        'FigureTitle','NPS: subjects per group');
    save_fig(nps_path('outputs/fig_build_subject_pie.png'));

    plotCohensD_bivariate_byGroup(cohensD, cohensD2, cfg.Group_labels, ...
        'Colors', cfg.cl_mat, 'XLim',[-2.25 1], 'YLim',[-2.25 1], ...
        'XLabel','NPS','YLabel','SIIPS','ErrorBarAlpha',0.3);
    save_fig(nps_path('outputs/fig_build_nps_vs_siips.png'));

    % plotCohensD_bivariate_byGroup has no NaN handling of its own, and the
    % neural-only arm has no behavioural d, so pair only the rows defined on
    % both axes. (The univariate plotCohensD_byGroup drops them itself.)
    % [cA, cB, gAB] = drop_undefined(cohensD, cohensD_analg, cfg.Group_labels);
    % fprintf('bivariate signature-vs-analgesia panels use %d of %d arms\n', ...
    %     height(cA), cfg.nInterv);
    % plotCohensD_bivariate_byGroup(cA, cB, gAB, ...
    %     'Colors', cfg.cl_mat, 'XLim',[-2.75 1], 'YLim',[-3 0.5], ...
    %     'XLabel','NPS','YLabel','Analgesia');
    % save_fig(nps_path('outputs/fig_build_nps_vs_analgesia.png'));
    % 
    % [cA, cB, gAB] = drop_undefined(cohensD2, cohensD_analg, cfg.Group_labels);
    % plotCohensD_bivariate_byGroup(cA, cB, gAB, ...
    %     'Colors', cfg.cl_mat, 'XLim',[-2.75 1], 'YLim',[-3 0.5], ...
    %     'XLabel','SIIPS','YLabel','Analgesia');
    % save_fig(nps_path('outputs/fig_build_siips_vs_analgesia.png'));

    classify_activation_pattern_v2(cohensD.d, cohensD.SE, cohensD2.d, cohensD2.SE, ...
        cfg.Group_labels, 'Colors', cfg.cl_mat);
    save_fig(nps_path('outputs/fig_build_circstat_nps_siips.png'));

    % pos/neg ROI axes
    if DO_PARC
        cohensD_pos = cohensD;
        cohensD_pos.d  = median(studymean_reg_(:,idx_pos),2);
        cohensD_pos.SE = median(studysem_reg_(:,idx_pos),2);
        cohensD_neg = cohensD;
        cohensD_neg.d  = -median(studymean_reg_(:,idx_neg),2);
        cohensD_neg.SE =  median(studysem_reg_(:,idx_neg),2);

        plotCohensD_bivariate_byGroup(cohensD_pos, cohensD_neg, cfg.Group_labels, ...
            'Colors', cfg.cl_mat, 'XLabel','Pos Axis','YLabel','Neg Axis','Xlim',[-0.4 0.65],'Ylim',[-0.4 0.65],'ErrorBarAlpha',0.3);
        save_fig(nps_path('outputs/fig_build_pos_vs_neg.png'));

        classify_activation_pattern_v2(cohensD_pos.d, cohensD_pos.SE, ...
            cohensD_neg.d, cohensD_neg.SE, cfg.Group_labels, 'Colors', cfg.cl_mat);
        save_fig(nps_path('outputs/fig_build_circstat_pos_neg.png'));

        [~, pMan] = manova1([cohensD_pos.d, cohensD_neg.d], cfg.Group_labels);
        fprintf('MANOVA pos/neg axes by group: p = %s\n', mat2str(pMan(:)',3));
    end
end

%% 9. Freeze the voxelwise cells ---------------------------------------
% Only data_cell2 is persisted. raw and _sc exist purely as preprocessing
% stages: nothing downstream reads them, and keeping all three is what made the
% old file ~9 GB. Set COMPARE_PIPELINES = true if you want them for a QC pass;
% they are still not saved.
if DO_SAVE
    if DO_PARC
        % The ROI averages get their OWN small file as well as the append. The
        % append is a write into a 3.5 GB HDF5 file and fails outright if any
        % other MATLAB session still holds a handle on it, which is how
        % contrast_cells.mat ended up with data_cell2 and no contrastCells. The
        % ICA pipeline reads the small file (see ica_ensure_contrastcells), so
        % it survives that failure.
        % The cache path carries the coverage rule, because it decides both the
        % NUMBER of ROI columns and what each one means -- run_ica must not be
        % able to pick up a basis built under a different rule.
        ccroi = ica_roi_cells_path(COVERAGE, COV_MINFRAC);
        fprintf('\n--- writing contrastCells to %s ---\n', ccroi);
        Group_labels = cfg.Group_labels; StudyID = cfg.StudyID; ColNames = cfg.ColNames;
        atlas_name = ATLAS; source_mat = CC_MAT; roi_labels = string(atlas.labels(:));
        save(ccroi,'contrastCells','Group_labels','StudyID','ColNames', ...
            'atlas_name','source_mat','atlas_info','roi_labels');
        save_stats(atlas_info.table, 'outputs/coverage_roi_basis.csv');
        fprintf('wrote %s\n', ccroi);

        fprintf('\n--- appending contrastCells to %s ---\n', CC_MAT);
        save(CC_MAT,'contrastCells','-append');
        fprintf('wrote %s\n', CC_MAT);
    else
        fprintf('\n[skip] 9. contrastCells needs DO_PARC; %s holds data_cell2 only\n', CC_MAT);
    end
    w = whos('-file', CC_MAT);
    fprintf('%s contents: %s  (%.1f GB)\n', CC_MAT, ...
        strjoin({w.name}, ', '), sum([w.bytes])/1e9);
end

%% 10. Linear mixed models --------------------------------------------
% The old Basic_code.m LMM analyses, in their original order. Every model has
% the same shape
%
%   <response> ~ -1 + <8 class dummies> [+ covariate:class terms] + (1|StudyID)
%
% so each class beta IS that class's mean rather than a contrast against a
% reference level. Satterthwaite df. StudyID is the PAPER-level id, which merges
% the crossover arms (42 interventions -> 36 studies); the old script fitted this
% against the per-intervention index instead, which is a different random effect
% (Control 0.35 vs 0.65 on the NPS class means).
%
% Covariates are z-scored ONCE, below. The old script z-scored some responses and
% not others -- the behavioural column went in raw in one model and z-scored in
% another, which made those two sets of betas incomparable.
if DO_LMM
    fprintf('\n--- 10. linear mixed models ---\n');
    % Every model below has analgesia on one side or the other, so all of them
    % run on the complete-case subset. Taken once, here, and reported -- rather
    % than left to fitlme's own NaN dropping, which would silently vary the
    % sample between models and leave zscore_nan standardizing on a different
    % set than the fit used.
    [~, T] = has_behavior(tbl2);
    fprintf('LMMs run on %d of %d rows (%d studies) -- the arms with ratings\n', ...
        height(T), height(tbl2), numel(unique(T.StudyID)));
    T.NPS_z   = zscore_nan(T.NPS);
    T.SIIPS_z = zscore_nan(T.SIIPS);
    T.A_z     = zscore_nan(T.analgesia);        % larger = more relief
    lmmStats = {};

    % --- signature class means -------------------------------------
    R = fit_group_lmm(T,'NPS_z','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','NPS by intervention class');
    save_fig(nps_path('outputs/fig_lmm_nps_bygroup.png'));
    lmmStats{end+1} = lmm_row('NPS~class', R);

    R = fit_group_lmm(T,'SIIPS_z','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','SIIPS by intervention class');
    save_fig(nps_path('outputs/fig_lmm_siips_bygroup.png'));
    lmmStats{end+1} = lmm_row('SIIPS~class', R);

    % --- does the NPS-SIIPS coupling differ by class? --------------
    R = fit_group_lmm(T,'NPS_z','Interact','SIIPS_z','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'SIIPS_z', 'Title','NPS ~ SIIPS slope by class');
    save_fig(nps_path('outputs/fig_lmm_nps_siips_slopes.png'));
    plot_group_lmm(R, cfg.cl_mat, 'SIIPS_z', 'Slopes', true);
    save_fig(nps_path('outputs/fig_lmm_nps_siips_slopelines.png'));
    lmmStats{end+1} = lmm_row('NPS~SIIPSxclass', R);

    % --- analgesia from the signatures, and by class ---------------
    R = fit_group_lmm(T,'A_z','Groups',{},'Fixed',{'NPS_z','SIIPS_z'},'Display',true);
    plot_group_lmm(R, lines(3), 'fixed', 'Violin', false, ...
        'Title','analgesia ~ NPS + SIIPS');
    save_fig(nps_path('outputs/fig_lmm_analgesia_by_signatures.png'));
    lmmStats{end+1} = lmm_row('analgesia~NPS+SIIPS', R);

    R = fit_group_lmm(T,'analgesia','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','Analgesia by intervention class');
    save_fig(nps_path('outputs/fig_lmm_analgesia_bygroup.png'));
    lmmStats{end+1} = lmm_row('analgesia~class', R);

    R = fit_group_lmm(T,'A_z','Interact',{'NPS_z','SIIPS_z'},'Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'NPS_z',   'Title','analgesia ~ NPS slope by class');
    save_fig(nps_path('outputs/fig_lmm_analgesia_nps_slopes.png'));
    plot_group_lmm(R, cfg.cl_mat, 'SIIPS_z', 'Title','analgesia ~ SIIPS slope by class');
    save_fig(nps_path('outputs/fig_lmm_analgesia_siips_slopes.png'));
    lmmStats{end+1} = lmm_row('analgesia~(NPS+SIIPS)xclass', R);

    % --- polar recoding of the (NPS,SIIPS) plane -------------------
    % angle = the ratio in which a class recruits the two signatures;
    % magnitude = how far it moves in that plane at all.
    CP = T.NPS_z + 1i*T.SIIPS_z;
    T.CP_mag = abs(CP);
    T.CP_ang = angle(CP);

    R = fit_group_lmm(T,'CP_ang','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','Signature-plane angle by class');
    save_fig(nps_path('outputs/fig_lmm_cpang_bygroup.png'));
    lmmStats{end+1} = lmm_row('CP_ang~class', R);

    % --- pos/neg ROI axes -----------------------------------------
    if DO_PARC
        % CPos/CNeg are attached to tbl2 in step 7 (on all rows) and T is
        % has_behavior(tbl2), so T already carries them -- nothing to
        % recompute here, and no second chance to get the row alignment wrong.
        assert(all(ismember({'CPos','CNeg'}, T.Properties.VariableNames)), ...
            ['build_dataframes: T has no CPos/CNeg. Step 7 attaches them to ' ...
             'tbl2, so either DO_PARC is on without step 7 having run in this ' ...
             'session, or tbl2 came from a datamat_base.mat written before ' ...
             'this change. Re-run step 7.']);

        R = fit_group_lmm(T,'CNeg','Display',true);
        plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','Neg ROI axis by class');
        save_fig(nps_path('outputs/fig_lmm_cneg_bygroup.png'));
        lmmStats{end+1} = lmm_row('CNeg~class', R);

        R = fit_group_lmm(T,'CPos','Display',true);
        plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','Pos ROI axis by class');
        save_fig(nps_path('outputs/fig_lmm_cpos_bygroup.png'));
        lmmStats{end+1} = lmm_row('CPos~class', R);

        R = fit_group_lmm(T,'CPos','Interact','CNeg','Display',true);
        plot_group_lmm(R, cfg.cl_mat, 'CNeg', 'Title','CPos ~ CNeg slope by class');
        save_fig(nps_path('outputs/fig_lmm_cpos_cneg_slopes.png'));
        lmmStats{end+1} = lmm_row('CPos~CNegxclass', R);

        % Placebo is deliberately absent here, as in the original: with -1 and
        % only 7 dummies the Placebo rows carry all-zero dummies and get
        % absorbed, so this is a 7-class model rather than an 8-class one.
        G7 = setdiff(nps_group_names(), {'Placebo'}, 'stable');
        R = fit_group_lmm(T,'A_z','Groups',G7,'Interact',{'CPos','CNeg'},'Display',true);
        plot_group_lmm(R, cfg.cl_mat, 'CPos', 'Title','analgesia ~ CPos slope by class (7)');
        save_fig(nps_path('outputs/fig_lmm_analgesia_cpos_slopes.png'));
        plot_group_lmm(R, cfg.cl_mat, 'CNeg', 'Title','analgesia ~ CNeg slope by class (7)');
        save_fig(nps_path('outputs/fig_lmm_analgesia_cneg_slopes.png'));
        lmmStats{end+1} = lmm_row('analgesia~(CPos+CNeg)xclass7', R);

        R = fit_group_lmm(T,'A_z','Groups',{},'Fixed',{'CPos','CNeg'}, ...
            'Intercept',true,'Display',true);
        plot_group_lmm(R, lines(3), 'fixed', 'Violin', false, ...
            'Title','analgesia ~ 1 + CPos + CNeg');
        save_fig(nps_path('outputs/fig_lmm_analgesia_by_axes.png'));
        lmmStats{end+1} = lmm_row('analgesia~1+CPos+CNeg', R);

        R = fit_group_lmm(T,'SIIPS_z','Groups',{},'Fixed',{'CPos','CNeg'}, ...
            'Intercept',true,'Display',true);
        lmmStats{end+1} = lmm_row('SIIPS~1+CPos+CNeg', R);
    else
        fprintf('[skip] pos/neg ROI axis models need DO_PARC\n');
    end

    R = fit_group_lmm(T,'CP_mag','Display',true);
    plot_group_lmm(R, cfg.cl_mat, 'main', 'Title','Signature-plane magnitude by class');
    save_fig(nps_path('outputs/fig_lmm_cpmag_bygroup.png'));
    lmmStats{end+1} = lmm_row('CP_mag~class', R);

    lmmTable = vertcat(lmmStats{:});
    writetable(lmmTable,nps_path('outputs/lmm_coefficients.csv'));
    fprintf('\nwrote outputs/lmm_coefficients.csv (%d coefficients, %d models)\n', ...
        height(lmmTable), numel(lmmStats));
end

fprintf('\n############ BUILD_DATAFRAMES done ############\n');
fprintf('next: run_ica (builds data/datamat_ica/datamat.mat), then run_displays\n');


