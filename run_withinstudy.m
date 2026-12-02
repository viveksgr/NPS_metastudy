%% RUN_WITHINSTUDY  Driver for the within-study (crossover) analyses.
%
% The five multi-arm studies are the only part of the dataset where intervention
% is NOT confounded with study: the same people, scanner and session appear in
% both arms. Everything here uses that.
%
%   0. ROSTER + PAIRING QC  which studies, which arm is which, which are
%                           verified to be row-paired (ws_roster), and the
%                           whole-brain cross-arm similarity check
%   1. TRANSFER VALIDATION  train the decoder BETWEEN studies (single-arm
%                           studies only), test it WITHIN people: does each arm
%                           score as the intervention it is?
%   2. FINGERPRINTING       is a person's position in the null space (vs the
%                           relief axis, vs random subspaces) stable across
%                           their two arms? trait vs state
%   3. EXPLORATORY
%      3.1  switch geometry: where each crossover's within-person switch points
%           (on vs off the relief axis) and whether studies agree
%      3.2  within-person brain-behaviour: does moving further toward an
%           intervention go with more relief from it?
%
% THE STUDIES (current datamat; see ws_roster for how pairing was verified)
%   2   Atlas 2012       Placebo      -> Remifentanil  n=17  verified (image names; relief fixed)
%   4   Bingel 2011      Placebo_C    -> Remifentanil  n=22  verified (IDs)
%   6   Habermann 2025   Cognitive    -> Control       n=55  verified (one dataset)
%   8   Woo 2017         Conditioning -> Control       n=29  verified (one dataset)
%   15  Necka 2025       Placebo      -> Cognitive     n=37  verified (one dataset)
% Atlas's ratings were in the rating file's wh_subjs order while its images are
% alphabetical; fixed at source 2026-12-02 (data_fixes/fix_atlas2012_rating_order
% + refresh_analgesia), so Atlas now enters 3.2 and the readout fits too.
%
% Run from anywhere. Figures/CSVs go to outputs/withinstudy/.
% FAST=true gives coarse p-values for checking the script runs; never quote it.

clearvars -except FAST INCLUDE_UNVERIFIED; clc;
setup;

if ~exist('FAST','var'),               FAST = false; end
if ~exist('INCLUDE_UNVERIFIED','var'), INCLUDE_UNVERIFIED = false; end

DO_QC       = true;    % 0. pairing QC (needs the ROI cache)
DO_TRANSFER = true;    % 1. transfer validation
DO_FPRINT   = true;    % 2. fingerprinting
DO_SWITCH   = true;    % 3.1 switch geometry
DO_BEHAV    = true;    % 3.2 brain-behaviour (needs DO_TRANSFER)

if FAST, NPERM = 500;  NBOOT = 300;  NRAND = 100;
else,    NPERM = 5000; NBOOT = 2000; NRAND = 1000; end

OUT = nps_path('outputs','withinstudy');
if ~exist(OUT,'dir'), mkdir(OUT); end

S = load('datamat.mat'); T = S.tbl2;
[C5, IC_LABELS] = ica_kept_coords(T);
fprintf('coordinates (%d): %s\n', numel(C5), strjoin(C5,' '));
fprintf('\n############ RUN_WITHINSTUDY  (FAST=%d, INCLUDE_UNVERIFIED=%d) ############\n', ...
    FAST, INCLUDE_UNVERIFIED);

%% ###################################################################
%% 0. ROSTER + PAIRING QC
%% ###################################################################
%% The roster fixes, once, the arm orientation (from -> to) and whether row k of
%% both arms is the same person. Pairing was checked against the SOURCE objects
%% (image names / canlab Subj_Level ids), not inferred from the data.
%%
%% The QC is the whole-brain (518-ROI) similarity of each person with
%% themselves across arms, arm-centred. It cannot prove alignment -- two
%% different contrasts from one person need not look alike (Necka is aligned by
%% construction and gives ~0) -- but a LARGE own-r says the two arm contrasts
%% probably share a term (a common control condition), which inflates every
%% absolute cross-arm similarity in section 2. Read section 2 against its random
%% subspaces for that reason.
RS = ws_roster(T, 'IncludeUnverified', INCLUDE_UNVERIFIED);
writetable(struct2table(rmfield(RS,{'rowsFrom','rowsTo'})), fullfile(OUT,'ws_roster.csv'));

ROI = [];
if DO_QC || DO_FPRINT
    Rr = load(nps_path('data/contrast_cells_roi.mat'),'contrastCells');
    ROI = Rr.contrastCells; clear Rr
end
if DO_QC
    Rqc = ws_pairing_qc(RS, ROI, 'N_PERM', NPERM);
    writetable(Rqc.Table, fullfile(OUT,'ws_pairing_qc.csv'));
end

%% ###################################################################
%% 1. TRANSFER VALIDATION -- does the between-study decoder work within people?
%% ###################################################################
%% Every between-study decoding result is confounded with study; LOSO removes
%% optimism, not that bias. Within a crossover, any study fingerprint the
%% decoder learned adds equally to both arms and cancels in the within-person
%% difference. So: train the from-vs-to LDA on SINGLE-ARM studies only (no
%% crossover subject is ever seen), project both arms, and ask whether each
%% person's to-arm scores further toward `to` than their from-arm.
%%
%% Reported per study: paired dz (+ bootstrap CI), fraction of people ordered
%% correctly, sign-flip p, and pRand -- whether the TRAINED direction beats
%% random directions. Arms differ along many directions, so a significant
%% sign-flip alone does not show the decoder learned anything; pRand does.
%% Unpaired g and balanced accuracy are given for every study, Atlas included.
%%
%% THIN CLASSES: single-arm training has ONE Remifentanil study (n=26) and ONE
%% Control study (n=22, imaging-only). That costs power, not validity -- a
%% one-study direction that still orders the two arms of other labs' subjects
%% cannot be a scanner fingerprint. TRAIN='loso' (adds the other crossovers'
%% arms) is run alongside as the more-data version.
%%
%% Spaces: full (all k dims) and null (relief axis removed, fit on the training
%% rows). The null-space row is the within-person version of the paper's soft
%% claim. Bases: the ICs, and NPS+SIIPS for comparison.
if DO_TRANSFER
    Rtr = struct();
    for train = ["singlearm","loso"]
        for basis = ["ICs","NPS_SIIPS"]
            if basis=="ICs", C = C5; else, C = {'NPS','SIIPS'}; end
            key = sprintf('%s_%s', basis, train);
            Rtr.(key) = ws_transfer_decode(T, RS, 'COORDS', C, 'TRAIN', char(train), ...
                'N_PERM', NPERM, 'N_BOOT', NBOOT, 'N_RAND', NRAND);
            Rtr.(key).Table.basis = repmat(basis, height(Rtr.(key).Table), 1);
            writetable(Rtr.(key).Table,  fullfile(OUT, ['ws_transfer_' key '.csv']));
            writetable(Rtr.(key).Pooled, fullfile(OUT, ['ws_transfer_' key '_pooled.csv']));
            plotWSTransfer(Rtr.(key), sprintf('Between-study decoder tested within people: %s, train=%s', basis, train));
            save_fig(fullfile('outputs','withinstudy',['fig_ws_transfer_' key]));
        end
    end
    save(fullfile(OUT,'ws_transfer.mat'),'Rtr');
end

%% ###################################################################
%% 2. FINGERPRINTING -- trait vs state, per subspace
%% ###################################################################
%% For each paired study, geometry is fit on every OTHER study; each arm is
%% centred on its own mean; then, per subspace, cross-arm congruence (a
%% per-dimension similarity, so 1-D and 8-D are comparable) and nearest-
%% neighbour identification. The null shuffles the pairing within study.
%%
%% The comparison that carries meaning is NOT the absolute value (a shared
%% control condition inflates it -- see section 0) but each subspace against a
%% dimension-matched RANDOM one: null vs (k-1)-D after removing a random
%% direction; readout vs one random direction. null > random = the null space is
%% more person-specific than an arbitrary subspace. null ~ random = people are
%% stable in whitened IC space in general, nothing special about the null space.
%%
%% Per-component cross-arm r (raw ICs) is printed and saved as a descriptive
%% table -- anatomical, so basis-dependent, and not a test.
if DO_FPRINT
    Rfp = ws_fingerprint(T, RS, 'COORDS', C5, 'ROI', ROI, 'N_PERM', NPERM, 'N_RAND', NRAND);
    writetable(Rfp.Table, fullfile(OUT,'ws_fingerprint.csv'));
    writetable(Rfp.perIC, fullfile(OUT,'ws_fingerprint_perIC.csv'), 'WriteRowNames', true);
    save(fullfile(OUT,'ws_fingerprint.mat'),'Rfp');
    plotWSFingerprint(Rfp, 'Is a person''s position stable across their two arms?');
    save_fig('outputs/withinstudy/fig_ws_fingerprint');
end

%% ###################################################################
%% 3. EXPLORATORY
%% ###################################################################

%% 3.1 SWITCH GEOMETRY ------------------------------------------------
%% One common space (geometry from single-arm studies only), so the five
%% crossovers' switch vectors (to-arm mean minus from-arm mean) can be compared.
%% Per study: shift along the relief axis, size off it, and the share of switch
%% energy on the axis against the ISOTROPIC 1/k (dimension-counting reference).
%% Across studies: cosine between switches. Predicted positive pairs: Atlas &
%% Bingel (both -> Remifentanil), Habermann & Woo (both -> Control).
if DO_SWITCH
    Rsw = ws_switch_geometry(T, RS, 'COORDS', C5, 'N_PERM', NPERM, 'N_BOOT', NBOOT);
    writetable(Rsw.Table, fullfile(OUT,'ws_switch.csv'));
    writetable(Rsw.Pairs, fullfile(OUT,'ws_switch_cosines.csv'));
    save(fullfile(OUT,'ws_switch.mat'),'Rsw');
    plotWSSwitch(Rsw, 'Within-person switch directions: cosine between crossover studies');
    save_fig('outputs/withinstudy/fig_ws_switch_cosine');
end

%% 3.2 WITHIN-PERSON BRAIN-BEHAVIOUR ----------------------------------
%% Paired studies. Does the size of a person's neural move toward `to` (along
%% the trained direction, full and null space) go with how much more relief
%% they report under `to`? And does the out-of-sample relief axis track the
%% within-person relief difference? Uses the single-arm-trained IC decoder.
if DO_BEHAV && DO_TRANSFER
    Rbb = ws_brain_behaviour(Rtr.ICs_singlearm);
    writetable(Rbb.Table, fullfile(OUT,'ws_brain_behaviour.csv'));
    plotWSBrainBehaviour(Rtr.ICs_singlearm, 'Within-person: neural shift vs relief difference (ICs, full space)', 'full');
    save_fig('outputs/withinstudy/fig_ws_brain_behaviour');
end

fprintf('\n############ DONE - outputs/withinstudy/ ############\n');
