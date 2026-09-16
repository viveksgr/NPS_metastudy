%% RUN_DISPLAYS  Driver for the analgesia-geometry decoding analyses.
%
% Six analyses, in the order the argument is built:
%
%   1. BASIC DECODING   can intervention be decoded from the neural coords at all?
%   2. TEST 0           ... still, when subjects are MATCHED ON ACTUAL RELIEF?
%   3. RSA              model-free check that interventions sit in distinct places
%   4. TEST 1           split that separation into on-readout-axis vs null-space
%   5. TEST 2           the decoding version of Test 1 (full / readout / null)
%   6. PREDISPOSITION   within-subject crossover check (studies 5/7/9)
%
% Sections that used to live here -- Step A readout weights, the crossover
% figure set, pooled predisposition, pain modelling, "the dream", and the NPS
% comparison -- are parked in scratch/purgatory_displays.m. They are not run and
% not maintained; move one back here if it re-enters the argument.
%
% Run from anywhere; `setup` puts common_functions/ and data/ on the path.
% Figures go to outputs/<section>/ as vector PDF + .fig + PNG via save_fig.
%
% Runtime: ~10-20 min at full resolution. Set FAST=true for a ~2 min pass
% (coarser p-values, same effects).

clearvars -except FAST; clc;
setup;

S = load('datamat.mat'); T = S.tbl2; cl_mat = S.cl_mat;
GRP = nps_group_names();

% Neural coordinates: the ICs the reliability selection RETAINED, looked up by
% name. This used to be the positional slice VariableNames(14:end-1), which
% quietly assumed 13 base columns and that the single dropped component was the
% last one -- true of the current solution, but not a rule (components are
% energy-sorted, so the weakest is only usually last). ica_kept_coords reads
% outputs/ica/ica_component_selection.csv instead and errors if the snapshot
% and the selection disagree.
[C5, IC_LABELS] = ica_kept_coords(T);
fprintf('coordinates (%d): %s\n', numel(C5), strjoin(C5,' '));
fprintf('               %s\n', strjoin(IC_LABELS,' '));

% One output folder per section. save_fig creates its own destination, but the
% raw save/writetable calls below do not, so make them all up front rather than
% depending on a figure having been written first.
SECTIONS = {'decode','test0','rsa','test1','test2','predisposition'};
for sec = SECTIONS
    d = nps_path('outputs', sec{1});
    if ~exist(d,'dir'), mkdir(d); end
end

if ~exist('FAST','var'), FAST = false; end   % <- set true for a quick pass
if FAST, NP=100; NB=100; NPmix=500; NPt1=200;
else,    NP=500; NB=1000; NPmix=5000; NPt1=2000; end

fprintf('\n############ RUN_DISPLAYS  (FAST=%d) ############\n', FAST);


%% ===================================================================
%% 1. BASIC DECODING - plain (non-stratified) LDA decode of intervention group
%% from the neural coords. One decoder over the whole sample; grey bar = overall
%% accuracy, coloured bars = per-intervention recall, faded dots = one study
%% each. LOSO is the honest pass (study is the unit of confounding); random CV
%% is the ceiling.
%%
%% Every group now spans >=3 studies, so all 8 classes are in training in all
%% 37 LOSO folds and no bar comes back NaN. (This comment used to warn that
%% single-study interventions drop out -- true of older snapshots, not of this
%% one. run_decode_study's `scored` mask is what would track it if a
%% single-study arm were re-added.)
%%
%% The dashed floor is a PERMUTATION floor, not analytic 1/8: labels are
%% shuffled BETWEEN ARMS, keeping each arm's subjects on one shared label, so
%% the null preserves the blocking of the real design. Shuffling subject-wise
%% instead manufactures studies with mixed labels, which the design cannot
%% produce, and yields a floor that is too low -- pass 'PERM','both' to see
%% the two side by side.
%% ===================================================================
Rdec_loso = run_decode_study('MODE','loso','COORDS',C5,'N_PERM',NP,'PERM','both');
plotDecodeByGroup(Rdec_loso, cl_mat, 'Basic decode - leave-one-study-out');
save_fig('outputs/decode/fig_decode_bygroup_loso');

% Rdec_cv = run_decode_study('MODE','cv','COORDS',C5);
% plotDecodeByGroup(Rdec_cv, cl_mat, 'Basic decode - random CV (ceiling)');
% save_fig('outputs/decode/fig_decode_bygroup_cv');

% Confusion matrices (rows=true, cols=predicted; diagonal = recall).
plotDecodeConfusion(Rdec_loso, 'Decode confusion - leave-one-study-out','Cmap','sky');
save_fig('outputs/decode/fig_decode_confusion_loso');
% plotDecodeConfusion(Rdec_cv,   'Decode confusion - random CV','Cmap','sky');
% save_fig('outputs/decode/fig_decode_confusion_cv');

% -- 1b. PAIRWISE version of the same question ---------------------------
% The 8-way decode above forces every intervention through one 8-class rule,
% so a group's recall depends on how the other seven are arranged, and a
% single number can only do so much against 8 classes. This asks it one PAIR
% at a time (chance 0.5): each bar is an intervention's mean balanced accuracy
% over the 7 pairs it takes part in, each dot is one of those pairs. No
% geometry -- raw coords, same folds, same arm-level permutation floor.
%
% Returns a plotDecodeByGroup-compatible struct on purpose, so the pairwise
% and multiclass figures are read the same way.
Rdec_pair = run_decode_pairwise('COORDS',C5,'N_PERM',NP,'PERM','both','N_BOOT',NB);
plotDecodeByGroup(Rdec_pair, cl_mat, 'Basic pairwise decode - LOSO', ...
    'yLabel','pairwise balanced accuracy');
save_fig('outputs/decode/fig_decode_pairwise_loso');

% Pairwise analogue of the confusion matrix: cell (i,j) = how separable i is
% from j, so LOW = confusable. Symmetric (separating i from j is the same
% problem as j from i), diagonal blank (no "Placebo vs Placebo" decoder --
% run_rsa has the within-group noise floor). Diverging colour centred on
% chance, no numbers on the image: they are in the CSV below.
plotDecodePairwiseMatrix(Rdec_pair, 'Pairwise discriminability - LOSO');
save_fig('outputs/decode/fig_decode_pairwise_matrix');
plotDecodePairwiseMatrix(Rdec_pair, 'Pairwise discriminability - LOSO (clustered)', ...
    'Order','cluster');
save_fig('outputs/decode/fig_decode_pairwise_matrix_clustered');

writetable(Rdec_pair.PairTable, nps_path('outputs/decode/decode_pairwise_pairs.csv'));

decode_table = @(R) table(['Overall';R.GRP(:)], ...
    [R.OverallMean;R.AccMean], [R.OverallSE;R.AccSE], ...
    [numel(R.studyOverall);cellfun(@numel,R.studyByGroup(:))], ...
    [R.OverallAcc;R.Acc], [sum(R.scored);R.Nrec], ...
    'VariableNames',{'Group','StudyMean','StudySE','nStudies','PooledAcc','Nscored'});
writetable(decode_table(Rdec_loso), nps_path('outputs/decode/decode_bygroup_loso.csv'));
% writetable(decode_table(Rdec_cv),   nps_path('outputs/decode/decode_bygroup_cv.csv'));

%% ===================================================================
%% 2. TEST 0 - model-free degeneracy: is intervention decodable when subjects
%% are matched on ACTUAL relief? Uses no readout map, so it cannot be argued
%% with on geometric grounds. Ceiling (random CV) vs honest LOSO.
%% ===================================================================
% One decode per mode -> two figures each: bin-by-bin balanced accuracy and
% per-intervention recall. Study-level bars (mean over held-out studies) with
% SEM error bars, per-study dots, and a dashed chance line. Uniform priors.
modeTags = struct('loso','leave-one-study-out','cv','random CV (ceiling pass)');
for md = {'loso'}
    mode = md{1}; tag = modeTags.(mode);
    Rt0 = run_test0_decode('MODE',mode,'COORDS',C5,'N_PERM',NP);

    plotTest0Bars(Rt0, sprintf('Test 0 by band - %s',tag));
    save_fig(sprintf('outputs/test0/fig_test0_byband_%s',mode));

    plotTest0ByGroup(Rt0.byGroup, cl_mat, sprintf('Test 0 by group - %s',tag));
    save_fig(sprintf('outputs/test0/fig_test0_bygroup_%s',mode));

    writetable(removevars(Rt0.byGroup,'StudyVals'), ...
        nps_path(sprintf('outputs/test0/test0_bygroup_%s.csv',mode)));
end

%% ===================================================================
%% 3. RSA - model-free neural structure check BEFORE any readout/null split.
%% 8x8 split-half RDM (matched-N subsample so the diagonal is a real
%% within-group noise floor). Tests between-group > within-group distance,
%% i.e. do interventions sit in distinct neural locations at all.
%% ===================================================================
Rrsa = run_rsa('COORDS',C5,'N_SPLIT',max(200,NP),'N_PERM',NP);
plotRSA(Rrsa,'Neural RDM across interventions');
save_fig('outputs/rsa/fig_rsa_rdm');
writetable(array2table(Rrsa.RDM,'RowNames',Rrsa.GRP,'VariableNames',Rrsa.GRP), ...
    nps_path('outputs/rsa/rsa_rdm.csv'),'WriteRowNames',true);

%% ===================================================================
%% 4. TEST 1 - split between-intervention separation into on-readout-axis (a)
%% vs null-space (b). Soft claim (b real, b >> a) holds; the hard claim (b
%% enriched PER DIMENSION) fails -- with k coords the null space already has
%% k-1 of them, so a random Delta lands mostly in it by construction. Report
%% the per-dimension comparison, not the raw fraction, or the geometry
%% confirms itself. Figures: overall a-vs-b, and per intervention.
%% ===================================================================
Rt1 = run_test1('MODE','all','COORDS',C5,'N_PERM',NPt1,'N_BOOT',NB);
plotTest1AB(Rt1, cl_mat, 'Test 1 - on-axis vs null-space separation (all pairs)');
save_fig('outputs/test1/fig_test1_ab_overall');
plotTest1AB(Rt1, cl_mat, 'Test 1 - separation split by intervention','byGroup',true);
save_fig('outputs/test1/fig_test1_ab_bygroup');

%% ===================================================================
%% 5. TEST 2 (8-way, the spec's original form) - decode intervention from full
%% z, readout axis alone, null space alone, against random-projection controls.
%%
%% DO NOT READ THE `readout` ROW OF THIS PASS. It reports p=0.51, which is a
%% dimensionality artifact, not a null result: 8-way decoding from ONE number
%% puts 8 class means on a line, so every 1-D feature sits at the floor
%% (readout 0.126, rand-1d 0.156, NPS alone 0.123, chance 0.125 -- and NPS
%% alone is at chance under random CV too, so it is not a LOSO effect). The
%% dimension-fair pass in 5b finds the SAME readout axis significant
%% (p=0.010 pairwise, p<0.005 one-vs-rest). 5b supersedes this row.
%%
%% Kept because the 8-way confusion structure and per-intervention recalls are
%% still worth having, and because the contrast with 5b is the evidence that
%% the 1-vs-(k-1) comparison cannot be interpreted at k=9.
%% ===================================================================
t2modes = struct('loso','LOSO','cv','random CV');
for md = {'loso'}
    mode = md{1};
    R2 = run_test2('MODE',mode,'COORDS',C5,'N_PERM',NP,'N_BOOT',NB);
    save(nps_path(sprintf('outputs/test2/test2_R_%s.mat',mode)),'R2');
    plotTest2Acc(R2, cl_mat, sprintf('Test 2 - decoding by subspace (%s)',t2modes.(mode)));
    save_fig(sprintf('outputs/test2/fig_test2_acc_overall_%s',mode));
end

% -- 5b. Test 2, DIMENSION-FAIR (the pass to read) ------------------------
% 2-class decoding, where one dimension is actually viable, so chance is 0.5
% and a 1-D feature can be compared with anything.
%
% THE QUESTION WE CARE ABOUT is the SOFT claim: after deleting the relief axis,
% is intervention still decodable AT ALL? Answer under LOSO: yes, and so is the
% relief axis itself -- both beat their permutation floor (0.501):
%
%            pairwise (28)        one-vs-rest (8)
%   readout  0.551  p=0.010       0.560  p<0.005
%   null     0.537  p=0.010       0.538  p<0.005
%   null1    0.531  p=0.020       0.541  p<0.005
%
% The HARD claim (null space ENRICHED relative to the readout / to a random
% subspace) fails -- null ~ rand-8d, and the readout alone matches the full
% 9-D space. That comparison is reported by run_test2_dimfair but is not what
% this program is arguing; see the memory note for why it was set aside.
%
% CAVEAT ON BOTH ROWS: LOSO forces generalization ACROSS studies, so a
% per-scanner fingerprint cannot produce these numbers. What it does not
% remove is whatever is shared by different studies OF THE SAME INTERVENTION
% but is not the intervention's neural mechanism -- lab, paradigm, stimulus
% modality, baseline pain, sample. Section 6 (crossover, same subject and
% scanner in both arms) is the confound-free version.
for tg = {'pairwise','onevsrest'}
    target = tg{1};
    Rdf = run_test2_dimfair('TARGET',target,'COORDS',C5, ...
        'N_PERM',NP,'N_BOOT',NB);
    save(nps_path(sprintf('outputs/test2/test2_dimfair_%s.mat',target)),'Rdf');
    writetable(Rdf.table, nps_path(sprintf('outputs/test2/test2_dimfair_%s_bytarget.csv',target)));
    writetable(Rdf.cmp,   nps_path(sprintf('outputs/test2/test2_dimfair_%s_contrasts.csv',target)));

    % Headline figure. one-vs-rest is the one to show: same conclusions as
    % pairwise, but its study-bootstrap CIs clear chance, where the pairwise
    % lower bounds sit on the floor (28 pair-targets share the same 37 studies,
    % so resampling studies hits them harder).
    plotTest2DimFair(Rdf, sprintf('Test 2 dimension-fair - %s (%s)', target, upper(Rdf.mode)));
    save_fig(sprintf('outputs/test2/fig_test2_dimfair_%s',target));
end

% -- 5c. TEST 0 + TEST 2 IN ONE FIGURE ------------------------------------
% The headline decoding figure. Four bars, all 2-class balanced accuracy
% (chance 0.5) averaged over the 28 intervention pairs, on identical folds and
% train-only geometry, so no bar can win on dimensionality:
%
%   full        all 9 coordinates, all subjects                    (Test 2)
%   full_strat  the same, but every comparison made WITHIN a band of
%               ACTUAL relief -- relief-matched decoding            (Test 0)
%   null        the 8 directions orthogonal to the readout axis     (Test 2)
%   readout     position along the readout axis alone               (Test 2)
%
% full_strat trains on ~1/N_BINS of the rows, so full_strat < full may be
% sample size rather than lost relief information. The N-matched control
% (full_nmatch) is the correct comparison for it and is computed here; the
% second figure shows all five bars. See run_test02_pairwise.
Rt02 = run_test02_pairwise('COORDS',C5,'N_PERM',NP,'PERM','both','N_BOOT',NB);
save(nps_path('outputs/test2/test02_pairwise.mat'),'Rt02');
writetable(Rt02.Table, nps_path('outputs/test2/test02_pairwise_bypair.csv'));
plotTest2DimFair(Rt02, 'Test 0 + Test 2 - pairwise (LOSO)', ...
    'Sets',{'full','full_strat','null','readout'});
save_fig('outputs/test2/fig_test02_pairwise');
plotTest2DimFair(Rt02, 'Test 0 + Test 2 - with N-matched control', ...
    'Sets',{'full','full_nmatch','full_strat','null','readout'});
save_fig('outputs/test2/fig_test02_pairwise_nmatch');

%% ===================================================================
%% 6. PREDISPOSITION (within-study, crossover) - studies 5/7/9 only, where the
%% same subject appears in two arms on the same scanner, so study, scanner and
%% person all cancel. The mixture model is trained with the crossover study
%% fully held out; both arms of each subject are then projected. Question: does
%% a subject's OFF-arm loading on an intervention predict their ON-arm loading
%% on that same intervention?
%%
%% CAVEAT (still open): the within-study row order in the current datamat is
%% not verified to be subject-aligned for the Remifentanil crossovers, so an
%% index-paired result there can flip sign as an artifact. Read this section as
%% provisional until the subject-ID alignment lands.
%% ===================================================================
Rc = run_mixture_withinsubj('COORDS',C5,'N_PERM',NPmix);
plotPredispositionBoth(Rc, cl_mat, GRP, ...
    'Predisposition (crossover studies, both interventions)');
save_fig('outputs/predisposition/fig_predisposition_both');

fprintf('\n===== PREDISPOSITION (neural, class A) =====\n');
nS = numel(Rc); zz = zeros(1,nS); ww = zeros(1,nS);
for i = 1:nS
    x = Rc(i).pBA; y = Rc(i).pAA; n = Rc(i).n; [r,p] = corr(x,y);
    z = atanh(r); se = 1/sqrt(n-3); ci = tanh([z-1.96*se z+1.96*se]);
    fprintf('  study %s (n=%d): r=%+.2f [%+.2f,%+.2f] p=%.4f\n', ...
        Rc(i).study, n, r, ci(1), ci(2), p);
    zz(i) = z; ww(i) = n-3;
end
zb = sum(zz.*ww)/sum(ww); se = 1/sqrt(sum(ww));
fprintf('  pooled (fixed-effect): r=%+.2f [%+.2f,%+.2f] p=%.4f\n', ...
    tanh(zb), tanh(zb-1.96*se), tanh(zb+1.96*se), 2*(1-normcdf(abs(zb/se))));

fprintf('\n############ DONE - figures & CSVs in outputs/ ############\n');
