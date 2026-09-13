function GRP = nps_group_names()
% NPS_GROUP_NAMES  The 8 intervention class names, MATLAB-safe.
%
%   GRP = nps_group_names()
%
% Sorted-unique order, matching the group dummy columns in tbl2, the row order
% of nps_study_config's cl_mat palette, and the GRP list in run_displays.m.
% 'Placebo_C' rather than 'Placebo+C' so the names work as table variables and
% in fitlme formulas.
%
% Kept separate from nps_study_config so formula-building code can get the names
% without reading the curation spreadsheet.
%
% See also NPS_STUDY_CONFIG, FIT_GROUP_LMM.

GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
end
