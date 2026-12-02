function R = run_basis_reliefmatched(varargin)
% RUN_BASIS_RELIEFMATCHED  Relief-matched pairwise decoding (Test 0) for each
%                          neural feature basis, against its N-matched control.
%
% The behavioural counterpart of section 1.1. There the NEURAL relief axis is
% projected out of each basis; here subjects are MATCHED ON THE RELIEF THEY
% REPORTED: every pairwise comparison is made within one equal-count band of
% actual relief, so above-floor decoding cannot be "these interventions simply
% worked better".
%
% Bases: NPS + SIIPS, CPos + CNeg, ICs, ICs + products. Raw pain is excluded on
% purpose -- matching on relief and then decoding from relief is circular.
%
% TWO CONDITIONS PER BASIS, from run_test02_pairwise:
%   full_nmatch  all subjects, but each training set THINNED to the per-band
%                size (1/N_BINS of each class), averaged over N_SUB draws
%   full_strat   every comparison made within a relief band
% Relief-matching trains on ~1/7 of the data, so the comparison that isolates
% the effect of MATCHING (rather than of having less data) is strat vs nmatch,
% not strat vs full. 'full' (all subjects, all data) is carried for reference.
%
% Each condition is read against its OWN arm-level permutation floor (excess =
% accuracy - floor). The difference strat - nmatch is tested PAIRED: within one
% basis both conditions see the same label shuffle on replicate r, so the
% difference is recomputed per replicate (two-tailed), and its SE comes from
% the shared study bootstrap.
%
% CAVEAT FOR HIGH-DIMENSIONAL BASES: thinned and banded training sets are small
% (tens of subjects per class per fold), so a 45-dimensional discriminant is
% poorly conditioned there. A low relief-matched value for ICs + products is
% partly a sample-size-per-dimension effect, which the N-matched control shares.
%
% Uses the 1736 rated observations (36 studies): relief is needed for the
% bands. Bases run in parallel when the Parallel Computing Toolbox is present.
%
% Usage
%   R = run_basis_reliefmatched();
%   R = run_basis_reliefmatched('N_PERM',1000,'N_BOOT',1000);
%   plotBasisReliefMatched(R, 'Relief-matched decoding by basis');
%
% Options
%   'MAT','COORDS','N_PERM'(1000),'N_BOOT'(1000),'N_BINS'(7),'RNG_SEED'(7),
%   'Parallel'(true)
%
% Returns
%   .names .dims
%   .acc .floor .excess .p .se      nBasis x 3, columns {'full','full_nmatch','full_strat'}
%   .diff .pDiff .seDiff            strat - nmatch excess, paired
%   .pSignrank                      the same difference, signed-rank over pairs
%   .runs                           the run_test02_pairwise results
%   .Table
%
% See also RUN_TEST02_PAIRWISE, RUN_BASIS_NULLSPACE, PLOTBASISRELIEFMATCHED.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'N_PERM',1000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'N_BINS',7);
addParameter(p,'RNG_SEED',7);
addParameter(p,'Parallel',true,@islogical);
parse(p,varargin{:}); cfg = p.Results;

S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; if isempty(C), C = ica_kept_coords(T); end
[Tp, prodNames] = ic_product_table(T, C);

names = {'NPS + SIIPS','CPos + CNeg','ICs','ICs + products'};
sets  = { {'NPS','SIIPS'}, {'CPos','CNeg'}, C, [C prodNames] };
nB = numel(names); dims = cellfun(@numel, sets);
CONDS = {'full','full_nmatch','full_strat'};

fprintf('=== RELIEF-MATCHED PAIRWISE DECODING BY BASIS ===\n');
fprintf('%d bases | N_PERM=%d N_BOOT=%d | %d relief bands\n', nB, cfg.N_PERM, cfg.N_BOOT, cfg.N_BINS);
args = {'N_PERM',cfg.N_PERM,'PERM','arm','N_BOOT',cfg.N_BOOT,'N_BINS',cfg.N_BINS, ...
        'RNG_SEED',cfg.RNG_SEED};
runs = cell(nB,1); t0 = tic;
if cfg.Parallel && ~isempty(ver('parallel'))
    if isempty(gcp('nocreate')), parpool('local'); end
    parfor b = 1:nB
        runs{b} = quiet_run(Tp, sets{b}, args);
    end
else
    for b = 1:nB
        runs{b} = quiet_run(Tp, sets{b}, args);
        fprintf('  %s done (%.1f min)\n', names{b}, toc(t0)/60);
    end
end
fprintf('  %d bases in %.1f min\n', nB, toc(t0)/60);

acc = nan(nB,3); flo = nan(nB,3); pp = nan(nB,3); se = nan(nB,3);
dif = nan(nB,1); pDif = nan(nB,1); seDif = nan(nB,1); pSR = nan(nB,1);
for b = 1:nB
    Rb = runs{b};
    ci = cellfun(@(c) find(strcmp(Rb.sets, c)), CONDS);
    acc(b,:) = Rb.agg(ci);  flo(b,:) = Rb.PermFloor(ci);  pp(b,:) = Rb.pPerm(ci);
    se(b,:)  = std(Rb.boot(:,ci), 0, 1, 'omitnan');
    iN = ci(2); iS = ci(3);
    exN = acc(b,2) - flo(b,2); exS = acc(b,3) - flo(b,3);
    dif(b) = exS - exN;
    dn = (Rb.perm(:,iS) - flo(b,3)) - (Rb.perm(:,iN) - flo(b,2));
    ok = ~isnan(dn);
    pDif(b) = (1 + sum(abs(dn(ok)) >= abs(dif(b)))) / (sum(ok) + 1);
    seDif(b) = std(Rb.boot(:,iS) - Rb.boot(:,iN), 'omitnan');
    u = Rb.usable & ~isnan(Rb.BA(:,iS)) & ~isnan(Rb.BA(:,iN));
    if sum(u) > 1, pSR(b) = signrank(Rb.BA(u,iS) - Rb.BA(u,iN)); end
end
ex = acc - flo;

R = struct('names',{names},'dims',dims,'conds',{CONDS},'acc',acc,'floor',flo, ...
    'excess',ex,'p',pp,'se',se,'diff',dif,'pDiff',pDif,'seDiff',seDif, ...
    'pSignrank',pSR,'runs',{runs},'cfg',cfg);
R.Table = table(names(:), dims(:), acc(:,1), ex(:,1), pp(:,1), ...
    acc(:,2), ex(:,2), se(:,2), pp(:,2), acc(:,3), ex(:,3), se(:,3), pp(:,3), ...
    dif, seDif, pDif, pSR, ...
    'VariableNames',{'FeatureSet','dims','acc_full','excess_full','p_full', ...
    'acc_nmatch','excess_nmatch','se_nmatch','p_nmatch', ...
    'acc_strat','excess_strat','se_strat','p_strat', ...
    'strat_minus_nmatch','se_diff','p_diff_perm','p_diff_signrank'});

fprintf('\n%-16s %5s | %-22s | %-22s | %-22s | %s\n','feature set','dims', ...
    'full: excess (p)','N-matched: excess (p)','relief-matched: excess (p)','matched - N-matched (p)');
for b = 1:nB
    fprintf('%-16s %5d | %.3f %+.3f (%.4f) | %.3f %+.3f (%.4f) | %.3f %+.3f (%.4f) | %+.3f (%.4f)\n', ...
        names{b}, dims(b), acc(b,1), ex(b,1), pp(b,1), acc(b,2), ex(b,2), pp(b,2), ...
        acc(b,3), ex(b,3), pp(b,3), dif(b), pDif(b));
end
fprintf(['\nexcess = accuracy - that condition''s own arm-level permutation floor.\n' ...
    'A difference near zero means matching on actual relief costs nothing beyond\n' ...
    'the loss of training data: intervention identity is not carried by relief.\n']);
end

function Rb = quiet_run(Tp, V, args)
    Rb = []; %#ok<NASGU>
    evalc('Rb = run_test02_pairwise(''TBL'',Tp,''COORDS'',V,args{:});');
end
