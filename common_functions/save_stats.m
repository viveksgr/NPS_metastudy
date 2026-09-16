function out = save_stats(T, pth, varargin)
% SAVE_STATS  Write one stats table to outputs/ as CSV. Companion to save_fig.
%
%   save_stats(T, 'outputs/ica_cv_pain.csv')
%   save_stats(T, 'outputs/ica_cv_pain')          % extension optional
%   out = save_stats(T, pth, 'Quiet', false)      % path actually written
%
% Every number a figure in this pipeline draws should also leave a CSV, so the
% figure can be re-made or checked without re-running the analysis. This is the
% one place that does it: resolve the path against the repo root (via nps_path,
% so a relative path lands in <repo>/outputs whatever the current directory is),
% make the directory, write, and print what it wrote.
%
% T may be a table, or anything TABLE accepts (struct array, numeric matrix with
% 'VariableNames'). Matrices go through ARRAY2TABLE, so pass 'VariableNames'
% for them or you get Var1..VarN.
%
% Options
%   'VariableNames'  names when T is a plain matrix
%   'Quiet'          suppress the printout (default false -- unlike save_fig,
%                    because a written CSV is a result, not a side effect)
%
% See also SAVE_FIG, WRITETABLE.

p = inputParser;
addParameter(p,'VariableNames',{},@(x)iscellstr(x)||isstring(x));
addParameter(p,'Quiet',false,@islogical);
parse(p,varargin{:});

if ~istable(T)
    if isnumeric(T) || islogical(T)
        vn = cellstr(p.Results.VariableNames);
        if isempty(vn), T = array2table(T); else, T = array2table(T,'VariableNames',vn); end
    else
        T = struct2table(T);
    end
end

[d, base] = fileparts(nps_path(char(pth)));
if ~isempty(d) && ~exist(d,'dir'), mkdir(d); end
out = fullfile(d, [base '.csv']);
writetable(T, out);
if ~p.Results.Quiet, fprintf('  wrote %s  (%d rows)\n', out, height(T)); end
end
