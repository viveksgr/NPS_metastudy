function [files, S] = plot_blob_slices(vals, volInfo, thr, varargin)
% PLOT_BLOB_SLICES  Montage of only the slices that actually contain the blobs.
%
%   plot_blob_slices(R.F, volInfo, R.fCrit, 'Out','outputs/fig_F_slices.png')
%   plot_blob_slices(vals, volInfo, thr, 'Plane','coronal', 'MaxSlices',8)
%
% CANlab's 'compact2' draws a fixed anatomical spread, which is right for a map
% with blobs all over the brain and wrong for a small, spatially concentrated
% result: the slices it picks mostly miss the voxels, and the ones that hit show
% them as specks. This instead finds the slices that CONTAIN suprathreshold
% voxels and draws those, so the figure is guaranteed to show the result.
%
% On the omnibus-F result (42 voxels) the 7 axial slices from z = -6 to +6 hold
% 100% of them, which is why a one-row axial montage works here. The title
% reports the coverage actually achieved, so a capped 'MaxSlices' that drops
% voxels cannot pass unnoticed.
%
% Inputs
%   vals     nVox x 1 statistic on the analysis grid (NaN/Inf treated as 0)
%   volInfo  that grid's volInfo
%   thr      display threshold; |vals| <= thr is not drawn
%
% Options
%   'Plane'      'axial' (default), 'coronal' or 'sagittal'
%   'MaxSlices'  cap on panels (default 12). If the blobs span more slices than
%                this, the fullest ones are kept and the title says what
%                fraction of voxels is shown.
%   'MinVox'     a slice needs at least this many voxels to earn a panel
%                (default 1)
%   'PerRow'     panels per row (default 7)
%   'OneSided'   true for F / positive-only maps (default: inferred from vals)
%   'CmapRange'  override the colour range
%   'Alpha'      blob opacity (default 0.9; small blobs need to be seen)
%   'Title'      figure title (coverage line is appended)
%   'Out'        stem (default 'outputs/fig_blob_slices.png')
%   'Res'        raster resolution (default 220)
%
% Output
%   files  what save_fig wrote
%   S      table: plane, slice coordinate, voxels on that slice
%
% See also PLOT_OMNIBUS_F_FIGURE, PLOT_CLASS_GLM_MAPS, SAVE_FIG.

p = inputParser;
addParameter(p,'Plane','axial',@(x)any(strcmpi(x,{'axial','coronal','sagittal'})));
addParameter(p,'MaxSlices',12,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'MinVox',1,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'PerRow',7,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'OneSided',[],@(x)isempty(x)||islogical(x));
addParameter(p,'CmapRange',[],@(x)isempty(x)||isnumeric(x));
addParameter(p,'Alpha',0.9,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
addParameter(p,'Out',nps_path('outputs/fig_blob_slices.png'),@(x)ischar(x)||isstring(x));
addParameter(p,'Res',220,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});
opt = p.Results;
plane = lower(char(opt.Plane));

ica_add_toolboxes();

d = double(vals(:)); d(~isfinite(d)) = 0;
d(abs(d) <= thr) = 0;
iv = find(d ~= 0);
assert(~isempty(iv), 'plot_blob_slices: nothing above threshold %.4g', thr);

obj = fmri_data(image_vector('volInfo', volInfo, 'dat', d));

% ---- which slices hold the voxels ----
xyz = double(volInfo.xyzlist(iv,:));
mmAll = (double(volInfo.mat) * [xyz, ones(numel(iv),1)]')';
dim = struct('axial',3,'coronal',2,'sagittal',1);
k = dim.(plane);
coord = round(mmAll(:,k));

u = unique(coord);
cnt = arrayfun(@(a) sum(coord == a), u);
u = u(cnt >= opt.MinVox); cnt = cnt(cnt >= opt.MinVox);
[cnt, o] = sort(cnt, 'descend'); u = u(o);
if numel(u) > opt.MaxSlices
    u = u(1:opt.MaxSlices); cnt = cnt(1:opt.MaxSlices);
end
[u, o2] = sort(u);  cnt = cnt(o2);          % back to anatomical order
nS = numel(u);
shown = sum(cnt);

oneSided = opt.OneSided;
if isempty(oneSided), oneSided = all(d(iv) > 0); end
cr = opt.CmapRange;
if isempty(cr)
    lo = min(d(iv)); hi = max(d(iv));
    if oneSided || lo >= 0,  cr = [max(thr, lo), hi];
    elseif hi <= 0,          cr = [lo, -thr];
    else,                    cr = [lo, -thr, thr, hi];
    end
end
if oneSided
    ccol = {'mincolor',[0.85 0.25 0.10],'maxcolor',[1 0.95 0.30]};
else
    ccol = {'splitcolor',{[0 0 1] [0 1 1] [1 .5 0] [1 1 0]}};
end

% ---- draw ----
perRow = min(opt.PerRow, nS);
nRow = ceil(nS / perRow);
fig = figure('Color','w','Position',[30 30 175*perRow, 230*nRow + 90]);
rg = region(obj);
lm = 0.01; topPad = 70/(230*nRow + 90);
for j = 1:nS
    r0 = floor((j-1)/perRow); c0 = mod(j-1, perRow);
    w = (1 - 2*lm)/perRow;
    h = (1 - topPad - 0.02)/nRow;
    ax = axes('Parent',fig, 'Position', ...
        [lm + c0*w, 1 - topPad - (r0+1)*h, w*0.97, h*0.92]);
    mm = [0 0 0]; mm(k) = u(j);
    o = fmridisplay;
    o = montage(o, plane, 'wh_slice', mm, 'onerow', ...
        'existing_axes', ax, 'nofigure', 'noverbose');
    if ~isempty(rg)
        addblobs(o, rg, 'cmaprange', cr, ccol{:}, 'trans', ...
            'transvalue', opt.Alpha, 'noverbose');
    end
    title(ax, sprintf('%s = %+d   (%d)', plane_letter(plane), u(j), cnt(j)), ...
        'FontSize', 9, 'FontWeight', 'bold');
end

ttl = char(opt.Title);
cov = sprintf('%d %s slices holding %d of %d voxels (%.0f%%)', ...
    nS, plane, shown, numel(iv), 100*shown/numel(iv));
if isempty(ttl), ttl = cov; else, ttl = sprintf('%s\n%s', ttl, cov); end
sgtitle(ttl, 'FontSize', 11, 'FontWeight', 'bold');

files = save_fig(char(opt.Out), 'Vector', false, 'Resolution', opt.Res);
S = table(repmat(string(plane), nS, 1), u(:), cnt(:), ...
    'VariableNames', {'plane','coord_mm','nVox'});
end

% -------------------------------------------------------------------------
function L = plane_letter(plane)
switch plane
    case 'axial',    L = 'z';
    case 'coronal',  L = 'y';
    case 'sagittal', L = 'x';
end
end
