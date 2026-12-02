function R = run_basis_compare(varargin)
% RUN_BASIS_COMPARE  Decode intervention from each candidate feature basis,
%                    pairwise and 8-way, each against its OWN null.
%
% Five feature sets, built from whatever the datamat carries:
%
%   raw pain        the self-report analgesia rating alone      (1 dim)
%   NPS + SIIPS     the two established pain signatures         (2 dims)
%   CPos + CNeg     the positive / negative contrast axes       (2 dims)
%   ICs             the retained components                     (k dims)
%   ICs + products  those plus all k(k-1)/2 pairwise products   (k + k(k-1)/2)
%
% EACH BASIS RUNS ON EVERY ROW WHERE IT IS DEFINED -- there is deliberately NO
% common-row filter. The neural bases are defined on all 1758 rows / 37
% studies; raw pain only where a rating exists (1736 rows / 36 studies).
%
% That asymmetry is the lesser evil, and the comment is here because the
% alternative was tried and was worse. Forcing a common sample means applying
% has_behavior to the neural bases, and the 22 rows it drops are study 37 in
% its entirety -- an entire Controllability arm, one of only three studies of
% that class. Doing so moved 8-way IC decoding from p=.026 to p=.054. Equal n
% is not worth deleting a study. n is reported per basis instead; see
% R.Table.rows / .studies.
%
% WHY BOTH ANALYSES. They answer different questions and disagree by design:
%   pairwise   every intervention pair separately, chance 0.5. One dimension
%              is viable here, so bases of different dimensionality can be
%              compared.
%   8-way      all classes at once, chance 1/nClass. Eight class means need
%              >=7 dimensions to separate, so a 1-2 dimensional basis is
%              capped at its floor whatever it contains.
%
%              This is a capability question, and a space HAVING those
%              dimensions is a real property of it, not a cheat: "IC space has
%              room to tell all eight apart at once, the signature pairs do
%              not" is a legitimate claim and worth making. What the 8-way
%              pass does NOT license is "the ICs carry more intervention
%              information" -- pairwise says the opposite. Keep the two claims
%              separate rather than treating 8-way as a flawed ranking.
%
% EVERY BASIS GETS ITS OWN ARM-LEVEL PERMUTATION FLOOR, which is the whole
% point: the floors are not common (0.45-0.49 pairwise, since a
% higher-dimensional model fits arm structure under shuffled labels more
% easily). Compare each result with ITS OWN floor, never bar heights with
% each other.
%
% Usage
%   R = run_basis_compare();
%   R = run_basis_compare('N_PERM_PW',2000,'N_PERM_MC',1000);
%   plotBasisCompare(R.pairwise, R.names, 'Pairwise', 'Dims', R.dims);
%
% Options
%   'MAT'        datamat (default 'datamat.mat')
%   'COORDS'     IC columns (default: ica_kept_coords)
%   'N_PERM_PW'  permutations, pairwise   (default 2000)
%   'N_PERM_MC'  permutations, multiclass (default 1000; 8-way is much slower)
%   'N_BOOT'     study bootstrap (default 1000)
%   'DoMulti'    run the 8-way pass (default true; false to skip the slow half)
%   'RNG_SEED'
%
% Returns
%   .pairwise .multiclass   cell arrays of result structs, one per basis
%   .names .dims            display names and dimensionality
%   .Table                  tidy long table (both analyses) for writetable
%
% See also RUN_DECODE_PAIRWISE, RUN_DECODE_STUDY, PLOTBASISCOMPARE.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'N_PERM_PW',2000);
addParameter(p,'N_PERM_MC',1000);
addParameter(p,'N_BOOT',1000);
addParameter(p,'DoMulti',true,@islogical);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;

S = load(cfg.MAT); T = S.tbl2;
C = cfg.COORDS; if isempty(C), C = ica_kept_coords(T); end

% ---- augment with the pairwise IC products (in memory, no temp file) -----
[Tp, prodNames] = ic_product_table(T, C);

% ---- raw pain: only the rows that have a rating -------------------------
[~, Tb] = has_behavior(T);

names = {'raw pain (self-report)','NPS + SIIPS','CPos + CNeg','ICs','ICs + products'};
sets  = { {'analgesia'}, {'NPS','SIIPS'}, {'CPos','CNeg'}, C, [C prodNames] };
tbls  = { Tb,            Tp,              Tp,              Tp,  Tp };
nB    = numel(names);
dims  = cellfun(@numel, sets);

fprintf('=== BASIS COMPARISON ===\n');
fprintf('%d feature sets | neural on %d rows / %d studies | raw pain on %d / %d\n\n', ...
    nB, height(Tp), numel(unique(Tp.StudyID)), height(Tb), numel(unique(Tb.StudyID)));

% n comes from the TABLE each basis actually used. Do not try to read it back
% out of the result: run_decode_pairwise's `studyOverall` holds the 28 PAIR
% values, not studies, so counting it there silently reports "28 studies".
nrow  = cellfun(@height, tbls)';
nstud = cellfun(@(t) numel(unique(t.StudyID)), tbls)';

pw = cell(nB,1); mc = cell(nB,1);
for b = 1:nB
    fprintf('\n########## %s -- PAIRWISE ##########\n', names{b});
    pw{b} = run_decode_pairwise('TBL',tbls{b},'COORDS',sets{b}, ...
        'N_PERM',cfg.N_PERM_PW,'PERM','arm','N_BOOT',cfg.N_BOOT, ...
        'RNG_SEED',cfg.RNG_SEED);
end
if cfg.DoMulti
    for b = 1:nB
        fprintf('\n########## %s -- MULTICLASS ##########\n', names{b});
        mc{b} = run_decode_study('TBL',tbls{b},'MODE','loso','COORDS',sets{b}, ...
            'N_PERM',cfg.N_PERM_MC,'PERM','arm','GLMM',true, ...
            'RNG_SEED',cfg.RNG_SEED);
    end
end

R = struct('pairwise',{pw},'multiclass',{mc},'names',{names},'dims',dims, ...
           'coords',{C},'prodNames',{prodNames},'cfg',cfg);
R.Table = build_table(pw, mc, names, dims, nrow, nstud, cfg.DoMulti);

% ---- report --------------------------------------------------------------
report('PAIRWISE (chance 0.500)', pw, names, dims, nrow, nstud);
if cfg.DoMulti
    report(sprintf('8-WAY MULTICLASS (chance %.3f)', mc{1}.Chance), mc, names, dims, nrow, nstud);
    fprintf(['\nThe pairwise and 8-way orderings differ BY CONSTRUCTION: 8-way ' ...
        'caps any basis\nwith fewer than ~7 dimensions. Rank bases on the ' ...
        'pairwise pass only.\n']);
end
end

% ==================== helpers ====================
function report(ttl, Rc, names, dims, nrow, nstud)
    fprintf('\n===== %s =====\n', ttl);
    fprintf('%-24s %5s %6s %6s %8s %9s %10s %9s\n', ...
        'feature set','dims','rows','stud','acc','own floor','acc-floor','p_perm');
    for b = 1:numel(Rc)
        R = Rc{b};
        fprintf('%-24s %5d %6d %6d %8.3f %9.3f %10.3f %9.4f\n', names{b}, dims(b), ...
            nrow(b), nstud(b), R.OverallMean, R.PermFloor, ...
            R.OverallMean-R.PermFloor, R.pOverallUsed);
    end
end

function Tt = build_table(pw, mc, names, dims, nrow, nstud, doMulti)
    rows = {};
    blocks = {pw, 'pairwise'};
    if doMulti, blocks = [blocks; {mc, 'multiclass'}]; end
    for z = 1:size(blocks,1)
        Rc = blocks{z,1}; tag = blocks{z,2};
        for b = 1:numel(Rc)
            R = Rc{b};
            rows(end+1,:) = {names{b}, dims(b), nrow(b), nstud(b), ...
                R.OverallMean, R.PermFloor, R.OverallMean-R.PermFloor, ...
                R.pOverallUsed, tag}; %#ok<AGROW>
        end
    end
    Tt = cell2table(rows, 'VariableNames', {'FeatureSet','dims','rows','studies', ...
        'acc','permFloor','acc_minus_floor','p_perm','analysis'});
end
