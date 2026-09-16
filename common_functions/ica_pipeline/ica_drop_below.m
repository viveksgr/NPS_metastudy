function [drop, keep, T] = ica_drop_below(R, thr, varargin)
% ICA_DROP_BELOW  Which ICs to keep, by between-study split-half reliability.
%
%   drop = ica_drop_below(RB, 0.75)        % RB from ica_reliability_bar
%   drop = ica_drop_below([], 0.75)        % re-read the cached decision
%   [drop, keep, T] = ica_drop_below(RB, 0.75)
%
% THE RULE, AND WHY IT IS THIS ONE. A component is kept when it reproduces at
% |spatial r| >= thr between DISJOINT HALVES OF THE STUDIES -- not halves of the
% subjects. Study is nearly confounded with intervention here, so a within-study
% split asks only "does this reproduce across people?", which a scanner or
% single-study signature passes easily. The between-study split asks the
% question the paper actually answers.
%
% STATE THE THRESHOLD, THEN REPORT WHAT IT GIVES. The count of surviving
% components is an OUTPUT of this rule, never an input. Choosing thr because it
% happens to yield a convenient number of components makes the number the
% assumption rather than the finding. 0.8 is this pipeline's standing cut (it is
% what ica_stability's nStable uses); 0.75 and 0.7 are defensible; picking per
% figure is not -- one threshold, applied everywhere.
%
% Writes outputs/ica_component_selection.csv, which is both the record of the
% decision and what the [] form reads back, so a run with the selection step
% switched off still uses the same component set rather than silently keeping
% all of them.
%
% Inputs
%   R     struct from ica_reliability_bar (needs .between; .within optional),
%         or [] to re-read the cached CSV, or a path to such a CSV
%   thr   between-study |r| to keep a component (default 0.75)
%
% Options
%   'Out'      selection CSV this writes (default
%              outputs/ica_component_selection.csv). Written in IC order.
%   'Src'      reliability CSV the [] form reads (default
%              outputs/ica_reliability_bar_roi.csv, which ica_reliability_bar
%              writes in IC order). Never the selection file: that one is
%              derived, and re-deriving it from itself makes any error permanent.
%   'Names'    per-IC labels indexed by IC number, for the printout
%   'Verbose'  default true
%
% Returns drop/keep as cellstr of 'ICk' names (drop is what DROP_IC wants) and
% T, the per-IC decision table.
%
% See also ICA_RELIABILITY_BAR, ICA_STABILITY.

if nargin < 2 || isempty(thr), thr = 0.75; end
p = inputParser;
addParameter(p,'Out',nps_path('outputs/ica_component_selection.csv'));
addParameter(p,'Src',nps_path('outputs/ica_reliability_bar_roi.csv'));
addParameter(p,'Names',{});
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:}); cfg = p.Results;

% ---- get per-IC reliability, from the run or from the cached decision ----
if isempty(R) || ischar(R) || isstring(R)
    % Read the file ica_reliability_bar WROTE, not the selection file this
    % function writes. The selection is derived -- re-deriving it from its own
    % output is how a threshold change or a bad read becomes permanent.
    src = cfg.Src; if ischar(R)||isstring(R), src = char(R); end
    assert(exist(src,'file')==2, ...
        ['ica_drop_below: no reliability to select on and none cached at %s. ' ...
         'Run the selection step (ica_reliability_bar) once.'], src);
    Tin = readtable(src);
    % The CSV is written sorted by reliability, so row order is NOT IC order.
    % Index by the IC column -- reading it positionally silently assigns every
    % component another one's reliability and quietly analyses the wrong set.
    vn = Tin.Properties.VariableNames;
    assert(all(ismember({'IC','between'}, vn)), ...
        'ica_drop_below: %s has no IC/between columns -- delete it and re-run the selection step.', src);
    nIC = max(Tin.IC);
    assert(height(Tin)==nIC && isequal(sort(Tin.IC(:))', 1:nIC), ...
        'ica_drop_below: %s does not hold exactly IC1..IC%d -- re-run the selection step.', src, nIC);
    between = nan(nIC,1); between(Tin.IC) = Tin.between;
    within  = nan(nIC,1);
    if ismember('within', vn), within(Tin.IC) = Tin.within; end
    if cfg.Verbose, fprintf('[select] re-using cached reliability from %s\n', src); end
else
    between = R.between(:);
    within  = nan(size(between));
    if isfield(R,'within'), within = R.within(:); end
end

K = numel(between);
keepMask = between >= thr;
assert(any(keepMask), ...
    ['ica_drop_below: threshold %.2f keeps no components (max between-study ' ...
     'reliability is %.2f). Lower it, or the solution does not replicate.'], ...
    thr, max(between));

ics  = arrayfun(@(k) sprintf('IC%d',k), (1:K)', 'UniformOutput',false);
keep = ics(keepMask);
drop = ics(~keepMask);

lbl = strings(K,1);
for k = 1:K
    if k <= numel(cfg.Names) && ~isempty(cfg.Names{k}), lbl(k) = string(cfg.Names{k});
    else, lbl(k) = string(ics{k}); end
end
T = table((1:K)', lbl, within, between, repmat(thr,K,1), keepMask, ...
    'VariableNames',{'IC','Label','within','between','threshold','kept'});
% Written in IC order on purpose: a file sorted by reliability invites being
% read positionally, which silently pairs each component with another one's
% numbers. The printout below is the sorted view.
Tprint = sortrows(T, 'between', 'descend');

if cfg.Verbose
    fprintf('\n[select] keeping components with between-study |r| >= %.2f\n', thr);
    fprintf('  %-6s %8s %8s\n','IC','within','between');
    for i = 1:height(Tprint)
        fprintf('  IC%-4d %8.2f %8.2f  %s\n', Tprint.IC(i), Tprint.within(i), ...
            Tprint.between(i), ternary(Tprint.kept(i),'keep','DROP'));
    end
    fprintf('  -> %d of %d kept, %d dropped (%s)\n', ...
        numel(keep), K, numel(drop), strjoin(drop, ' '));
end

save_stats(T, cfg.Out);
end

% -------------------------------------------------------------------------
function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
