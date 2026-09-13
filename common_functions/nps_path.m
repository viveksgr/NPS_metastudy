function p = nps_path(varargin)
% NPS_PATH  Resolve a repo-relative path against the project root.
%
%   nps_path('outputs/fig_thing.png')     -> C:\...\NPS_metastudy\outputs\fig_thing.png
%   nps_path('data','contrast_cells.mat') -> C:\...\NPS_metastudy\data\contrast_cells.mat
%   nps_path('C:\elsewhere\x.mat')        -> unchanged (absolute paths pass through)
%   nps_path()                            -> the project root itself
%
% Everything in this repo used to write to 'outputs/...' and 'data/...' relative
% to the CURRENT DIRECTORY, so running any script from anywhere but the repo root
% either errored or, worse, silently scattered figures and .mat caches into
% whatever folder you happened to be in. Routing the path through here makes the
% destination depend on where the CODE lives, not where you are standing.
%
% The root is derived from this file's own location (it lives in
% common_functions/), so it keeps working if the repo is moved or cloned
% elsewhere, and it does not depend on setup.m having been run.
%
% Wrapping is idempotent: nps_path(nps_path(x)) == nps_path(x), because an
% already-absolute path is returned untouched.
%
% DO NOT WRAP A SPRINTF FORMAT STRING. sprintf interprets backslash escapes, and
% an absolute Windows path is full of them -- sprintf(nps_path('outputs/f_%s.png'))
% turns the \f of a folder name into a formfeed. Always wrap the RESULT:
%   nps_path(sprintf('outputs/fig_%s.png', tag))       % correct
%   sprintf(nps_path('outputs/fig_%s.png'), tag)       % silently corrupt
%
% See also SETUP, SAVE_FIG.

root = fileparts(fileparts(mfilename('fullpath')));   % common_functions/ -> repo root

if isempty(varargin)
    p = root;
    return
end

p = fullfile(varargin{:});
if is_absolute(p)
    return
end
p = fullfile(root, p);
end

% -------------------------------------------------------------------------
function tf = is_absolute(p)
% Windows drive letter (C:\ or C:/), UNC (\\server), or a leading separator.
p = char(p);
tf = ~isempty(regexp(p, '^([A-Za-z]:[\\/]|[\\/][\\/]|[\\/])', 'once'));
end
