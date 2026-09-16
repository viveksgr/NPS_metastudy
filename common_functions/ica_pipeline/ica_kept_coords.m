function [coords, labels, info] = ica_kept_coords(T, varargin)
% ICA_KEPT_COORDS  The IC columns the reliability selection retained, BY NAME.
%
%   coords = ica_kept_coords(T)
%   [coords, labels] = ica_kept_coords(T)
%   [...] = ica_kept_coords(T, 'Selection', csvPath)
%
% Replaces run_displays' old positional slice
%
%     C5 = T.Properties.VariableNames(14:end-1);   % "the 9 kept ICs"
%
% which silently encoded two things that are true of the current solution but
% are not rules: that exactly 13 base columns come first, and that the ONE
% dropped component is the LAST one. Components are energy-sorted, so the
% weakest is only *usually* last -- if REL_THR ever drops IC3 instead, that
% slice keeps IC3, discards a retained IC10, and does not error. Every
% downstream decoding result would then be computed on the wrong component set.
%
% This reads the selection record written by ica_drop_below and asks for those
% components by name, so a changed K, a changed threshold, or extra base
% columns all either work or fail loudly.
%
% Options
%   'Selection'  selection CSV (default: the first of
%                outputs/ica/ica_component_selection.csv or the legacy
%                outputs/ica_component_selection.csv that exists)
%   'Require'    true (default) errors when no selection CSV is found;
%                false falls back to every IC column in T, with a warning
%
% Outputs
%   coords  cellstr of IC column names, in IC order (IC1, IC2, ... )
%   labels  matching anatomical labels from the CSV ('' when unavailable);
%           for figure text only -- never for indexing T
%   info    struct with fields .csv, .kept, .dropped, .fallback
%
% See also ICA_DROP_BELOW, ICA_PUBLISH_DATAMAT, RUN_DISPLAYS.

p = inputParser;
addParameter(p,'Selection','',@(x)ischar(x)||isstring(x));
addParameter(p,'Require',true,@islogical);
parse(p,varargin{:});

vars  = T.Properties.VariableNames;
isIC  = ~cellfun(@isempty, regexp(vars,'^IC\d+$','once'));
allIC = vars(isIC);
assert(~isempty(allIC), ...
    'ica_kept_coords: the table has no IC<n> columns -- is this an ICA datamat?');
% IC order, not column order: IC10 must not sort between IC1 and IC2.
[~, ord] = sort(cellfun(@(c) sscanf(c,'IC%d'), allIC));
allIC = allIC(ord);

csv = char(p.Results.Selection);
if isempty(csv)
    for cand = {nps_path('outputs/ica/ica_component_selection.csv'), ...
                nps_path('outputs/ica_component_selection.csv')}
        if exist(cand{1},'file')==2, csv = cand{1}; break, end
    end
end

info = struct('csv',csv,'kept',{{}},'dropped',{{}},'fallback',false);

if isempty(csv) || exist(csv,'file')~=2
    msg = ['no component-selection CSV found, so the retained components are ' ...
           'unknown. Run run_ica step 3 (ica_drop_below) to write one.'];
    if p.Results.Require
        error('ica_kept_coords:noSelection','%s', msg);
    end
    warning('ica_kept_coords:noSelection','%s Using all %d ICs.', msg, numel(allIC));
    coords = allIC; labels = repmat({''},1,numel(coords));
    info.kept = coords; info.fallback = true;
    return
end

Sel = readtable(csv);
assert(all(ismember({'IC','kept'}, Sel.Properties.VariableNames)), ...
    'ica_kept_coords: %s has no IC/kept columns.', csv);

keep   = logical(Sel.kept);
keptIC = Sel.IC(keep);
[keptIC, si] = sort(reshape(keptIC,1,[]));
coords = arrayfun(@(k) sprintf('IC%d',k), keptIC, 'UniformOutput', false);

if ismember('Label', Sel.Properties.VariableNames)
    lab = string(Sel.Label(keep)); labels = cellstr(lab(si)');
else
    labels = repmat({''},1,numel(coords));
end

% The CSV and the published datamat must describe the same solution. A kept
% component with no column means the snapshot is older (or newer) than the
% selection -- exactly the mismatch the positional slice used to hide.
missing = setdiff(coords, allIC, 'stable');
assert(isempty(missing), ...
    ['ica_kept_coords: %s retains %s, which the table does not have (it has ' ...
     '%s). The datamat snapshot and the selection are out of sync -- re-run ' ...
     'ica_publish_datamat.'], csv, strjoin(missing,' '), strjoin(allIC,' '));

info.kept    = coords;
info.dropped = setdiff(allIC, coords, 'stable');
end
