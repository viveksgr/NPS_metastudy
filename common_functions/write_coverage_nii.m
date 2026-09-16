function files = write_coverage_nii(COV, varargin)
% WRITE_COVERAGE_NII  Write the coverage map + binary masks as NIfTI.
%
%   files = write_coverage_nii(COV)
%   write_coverage_nii(COV, 'Thresholds', [100 90], 'InBrain', true)
%
% Writes, into 'OutDir':
%   <Prefix>_pct.nii          continuous, 0-100 = % of studies imaging the voxel
%   <Prefix>_mask_pNNN.nii    binary (uint8) mask per threshold in 'Thresholds'
%
% WRITTEN IN THE ANALYSIS GRID, NOT THE DISPLAY TEMPLATE. COV.pct lives on the
% reference grid the pipeline aligned everything to (329694 voxels, the
% 79x95x69 grid of arm 2) -- the same grid as data_cell2, contrastCells and the
% ICA inputs. plot_coverage_map resamples to fmriprep20_template for RENDERING
% only; a mask written in template space would be a different grid and would
% silently misalign with the data it is supposed to restrict. Nothing here
% resamples.
%
% CHOOSING A THRESHOLD for restricting ICA or any voxelwise analysis: on this
% dataset, of the in-brain voxels, 76.3% are imaged by ALL 37 studies and 95.7%
% by at least 90% of them. p100 is the conservative, fully-balanced choice --
% every voxel informed by every study, which is what leave-one-study-out wants.
% p90 buys back ~19% more brain at the cost of a handful of studies missing in
% places. The printed table gives the exact counts so the trade is explicit.
%
% Options
%   'OutDir'      default 'outputs' (resolved via nps_path)
%   'Prefix'      default 'coverage'
%   'Thresholds'  % -of-studies cut-offs for the binary masks (default [100 90])
%   'InBrain'     intersect the binary masks with COV.gmIdx (default true). The
%                 continuous map is always written over the whole grid.
%   'Verbose'     default true
%
% See also BUILD_COVERAGE_MAP, PLOT_COVERAGE_MAP.

p = inputParser;
addParameter(p,'OutDir','outputs',@(x)ischar(x)||isstring(x));
addParameter(p,'Prefix','coverage',@(x)ischar(x)||isstring(x));
addParameter(p,'Thresholds',[100 90],@(x)isnumeric(x)&&isvector(x)&&all(x>0&x<=100));
addParameter(p,'InBrain',true,@islogical);
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;

ica_add_toolboxes();
od = nps_path(char(p.Results.OutDir));
if ~exist(od,'dir'), mkdir(od); end
pre = char(p.Results.Prefix);

pct = double(COV.pct.dat(:));
inB = true(size(pct));
if p.Results.InBrain
    assert(isfield(COV,'gmIdx') && ~isempty(COV.gmIdx), ...
        'write_coverage_nii: ''InBrain'' needs COV.gmIdx from build_coverage_map');
    inB = logical(COV.gmIdx(:));
end

files = {};

% ---- continuous map, whole grid ----
out = fullfile(od, sprintf('%s_pct.nii', pre));
o = COV.pct;
o.dat = single(pct);
o.fullpath = out;
write(o, 'overwrite');
files{end+1} = out;

% ---- binary masks ----
% uint8 0/1 so the file reads as a mask in any tool, not as a probability map.
rows = {};
for th = p.Results.Thresholds(:)'
    m = (pct >= th - eps) & inB;
    out = fullfile(od, sprintf('%s_mask_p%g.nii', pre, th));
    ob = COV.pct;
    ob.dat = uint8(m);
    ob.fullpath = out;
    write(ob, 'overwrite');
    files{end+1} = out;   %#ok<AGROW>
    rows{end+1} = {th, sum(m), 100*sum(m)/numel(m), ...
                   100*sum(m)/max(sum(inB),1), out};  %#ok<AGROW>
end

if vb
    fprintf('[coverage nii] grid %s, %d voxels, %s\n', ...
        mat2str(COV.volInfo.dim), numel(pct), ...
        ternary(p.Results.InBrain,'masks intersected with brain','whole grid'));
    fprintf('%8s %10s %10s %10s  %s\n', ...
        'thresh','voxels','% of grid','% of brain','file');
    for k = 1:numel(rows)
        r = rows{k};
        fprintf('%7g%% %10d %9.1f%% %9.1f%%  %s\n', r{1}, r{2}, r{3}, r{4}, ...
            strrep(r{5}, nps_path(), ''));
    end
end
end

% -------------------------------------------------------------------------
function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
