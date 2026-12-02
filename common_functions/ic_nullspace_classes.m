function [cls, COL, NAME] = ic_nullspace_classes(R, idx, alpha, Rloco)
% IC_NULLSPACE_CLASSES  The 2x2 every null-space figure colours by.
%
%   [cls, COL, NAME] = ic_nullspace_classes(R, idx)        % alpha 0.05
%   [cls, COL, NAME] = ic_nullspace_classes(R, idx, 0.05)
%   [cls, COL, NAME] = ic_nullspace_classes(R, idx, 0.05, Rloco)
%
% With a 4th argument the NULL-SPACE test comes from a decoding result instead
% of R.pNull (d), matched to R's components BY NAME, and counts only a
% significant POSITIVE contribution:
%   run_ic_shapley result         phiNull / pNull  (section 1.4, primary)
%   run_ic_nullspace_loco result  dropNull / pNull
%
% R is a run_ic_nullspace result, idx the components being drawn. Returns a
% class index per component plus the shared palette and names:
%
%   1 both          loads on the relief axis AND differentiates in the null space
%   2 readout only  part of the relief axis; its intervention signal does not
%                   survive the axis being removed
%   3 null only     differentiates in the null space without loading on the axis
%   4 neither
%
% THE TWO TESTS. "Loads on the relief axis" is p_reliefCorr -- the two-tailed
% rank of the within-study corr(IC, relief) against relief shuffled WITHIN arm.
% It is NOT "which component classifies on the readout axis", which is a
% degenerate question: the readout projection is rank 1, so every component's
% on-axis part is one scalar signal rescaled -- one signal, not nine findings
% (with STAT='d' DiffRead is even numerically identical across components, as d
% is scale-invariant; with the default decoder pattern it is proportional to
% each component's loading). "Relied on in the null space" is p_null -- the
% null-space decoders' activation pattern (or d), against that component's own
% arm-level CLASS-label shuffle.
%
% FACTORED OUT so there is ONE definition. plotICReadoutAxis and
% plotICNullspaceMap colour the same components by the same rule; a second
% transcription is exactly where the two would silently diverge (the same
% reason ic_product_table exists).
%
% Cell 3 ("null space only") was EMPTY under the univariate-d statistic, which
% supported "nothing carries null-space signal without loading on relief". It
% is NOT empty under the decoder-pattern statistic (the default since
% 2026-10-10): IC5 visual lands there uncorrected (q=.058 within-family BH,
% .038 joint). Do not restate the empty-cell claim without naming the
% statistic. Callers list only the cells that occur in a legend rather than
% printing all four.
%
% See also RUN_IC_NULLSPACE, PLOTICREADOUTAXIS, PLOTICNULLSPACEMAP.

if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 2 || isempty(idx),   idx = (1:numel(R.DiffNull))'; end

isRead = R.pReadoutLoad(idx) < alpha;
if nargin >= 4 && ~isempty(Rloco)
    pN = loco_p(Rloco, R.coords(idx));
    % only a DROP counts: a component whose removal IMPROVES decoding (negative
    % drop, two-tailed significant) is not one the null space relies on.
    % works for a leave-one-out result (dropNull) or a Shapley result (phiNull)
    if isfield(Rloco,'phiNull'), vf = 'phiNull'; else, vf = 'dropNull'; end
    dN = loco_val(Rloco, R.coords(idx), vf);
    isNull = pN < alpha & dN > 0;
else
    isNull = R.pNull(idx) < alpha;
end

cls = 4*ones(numel(idx),1);
cls( isRead &  isNull) = 1;
cls( isRead & ~isNull) = 2;
cls(~isRead &  isNull) = 3;

COL = [0.13 0.44 0.40;      % both
       0.84 0.47 0.22;      % relief axis only
       0.25 0.45 0.72;      % null space only
       0.70 0.70 0.72];     % neither
NAME = {'relief axis + null space','relief axis only', ...
        'null space only','neither'};
end

function p = loco_p(Rl, names), p = loco_val(Rl, names, 'pNull'); end

function v = loco_val(Rl, names, field)
% BY NAME, never by position.
    v = nan(numel(names),1);
    for i = 1:numel(names)
        j = find(strcmp(Rl.coords, names{i}), 1);
        assert(~isempty(j), 'ic_nullspace_classes: %s missing from the LOCO result.', names{i});
        v(i) = Rl.(field)(j);
    end
end
