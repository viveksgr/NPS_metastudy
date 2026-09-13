function z = zscore_omitnan(x)
% ZSCORE_OMITNAN  Standardize a column, ignoring NaN instead of spreading it.
%
%   z = zscore_omitnan(x)
%
% Built-in zscore propagates: ONE NaN anywhere in x makes every element of
% zscore(x) NaN, because mean/std default to including NaN. With the
% imaging-only arm in tbl2 the behavioural column always has NaNs, so
%
%   pz = zscore(-analgesia_from_table(T));      % <- entirely NaN
%   r  = corr(ic, pz, 'rows','complete');       % <- NaN, no complete rows left
%
% and the 'rows','complete' looks like it is handling the problem while
% actually having nothing to work on. That produced a column of NaN rPain
% diagnostics that were easy to miss, since nothing errored.
%
% This standardizes on the finite values and leaves the NaNs as NaNs, so
% downstream 'rows','complete' / 'omitnan' options behave as intended.
%
% See also HAS_BEHAVIOR, ANALGESIA_FROM_TABLE.

z = (x - mean(x, 'omitnan')) ./ std(x, 'omitnan');
end
