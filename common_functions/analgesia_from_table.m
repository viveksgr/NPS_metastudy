function a = analgesia_from_table(T)
% ANALGESIA_FROM_TABLE  The analgesia-oriented behavioural column, either schema.
%
%   a = analgesia_from_table(T)     % larger = more relief
%
% Returns T.analgesia when present. Older tables (any datamat built before the
% behavioural ratings were re-signed) instead carry a pain-oriented `pain`
% column, and this returns -T.pain for those, with a one-time warning.
%
% WHY THIS EXISTS
%   The behavioural ratings were re-signed so the scale means analgesia, which
%   inverted the stored column. Before that, ~18 call sites wrote
%   `relief = -T.pain`, and every one of them silently returned pain rather than
%   relief the moment the source flipped. Funnelling them through one accessor
%   means the orientation is asserted in a single place instead of being
%   re-derived, by hand and by sign, at each site.
%
%   For a quantity that genuinely wants pain orientation (the ICA pain betas and
%   the IC-pain correlations), negate this: `pain = -analgesia_from_table(T)`.
%
% See also BUILD_SUBJECT_TABLE.

persistent warned

if ismember('analgesia', T.Properties.VariableNames)
    a = T.analgesia;
    return
end

assert(ismember('pain', T.Properties.VariableNames), ...
    ['analgesia_from_table: table has neither an `analgesia` nor a `pain` ' ...
     'column. Rebuild it with build_dataframes.']);
if isempty(warned)
    warning('analgesia_from_table:legacySchema', ...
        ['this table has a pain-oriented `pain` column rather than ' ...
         '`analgesia`; using -pain. Re-run build_dataframes (and run_ica) to ' ...
         'regenerate it on the current schema.']);
    warned = true;
end
a = -T.pain;
end
