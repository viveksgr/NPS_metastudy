function [mask, T] = has_behavior(T)
% HAS_BEHAVIOR  Rows with a behavioural rating, for the neural-only arms.
%
%   mask = has_behavior(T)          % logical, one per row of T
%   [mask, Tb] = has_behavior(T)    % Tb = T(mask,:), the complete-case subset
%
% Some interventions have imaging but no behavioural ratings -- currently only
% Brascher_2016_control (22 subjects, `Subj_Level.data` present but entirely
% NaN). Those arms are KEPT in tbl2 so that every neural analysis, and in
% particular anything leave-one-study-out, gets the extra study; their
% `analgesia` cells are NaN.
%
% USE IT AT THE TOP OF ANY ANALYSIS THAT TOUCHES BEHAVIOUR:
%
%   [~, T] = has_behavior(T);       % drop the no-rating arms, then proceed
%
% and do NOT use it for neural-only analyses -- those want all the rows.
%
% Why an explicit call rather than silent NaN handling: fitlme and
% corr(...,'rows','complete') drop NaN rows on their own, but fitcdiscr, the
% cross-validation splits, zscore and the readout fits do not, and they fail in
% different ways (an error, a NaN result, or a silently shifted fold). One
% visible line per consumer makes the sample each analysis actually ran on
% explicit instead of implicit.
%
% See also BUILD_SUBJECT_TABLE, ANALGESIA_FROM_TABLE, NPS_STUDY_CONFIG.

a = analgesia_from_table(T);
mask = ~isnan(a);
if nargout > 1
    T = T(mask, :);
end
end
