function ica_montages(datamat_path, basis, varargin)
% ICA_MONTAGES  Brain montages of ICA components, in sheets of N.
%
%   ica_montages('data/datamat_ica_voxel/datamat_ica_voxel.mat','voxel')
%   ica_montages('data/datamat_ica/datamat.mat','roi')
%
% Each component is rendered as a CANlab 'compact2' montage (midline sagittal +
% one row of axial slices), colorbar stripped, titled with the loading
% correlations to NPS/SIIPS/pain, and the requested components are stacked into
% contact sheets of 'perImage' rows each (default 5).
%
%   basis 'voxel' - maps are voxelwise; each is resampled to fmriprep20_template
%                   (fixes the data grid -> underlay misalignment). A 1-image
%                   fmri_data template is built from data_cell2{1} and cached.
%   basis 'roi'   - maps are per-ROI; painted into voxel space via the atlas
%                   (roi_vector_to_image_vector). The atlas is cached.
%
% Name-value options:
%   'comps'          component indices (default 1:K)
%   'perImage'       components per sheet (default 5)
%   'zthr'           display threshold on |z| of the map (default 3 voxel / 2 roi)
%   'contrast_cells' path (voxel template source; default 'data/contrast_cells.mat')
%   'atlas'          atlas name (roi; default 'canlab2024_coarse_fmriprep20_2mm')
%   'Coverage'       voxel coverage cut-off for the ROI basis (default 95; 0 =
%                    unrestricted). Must match what the maps were built with.
%   'MinFrac'        ROI survival floor (default 0.5)
%   'cachedir'       template/atlas cache dir (default 'outputs/ica_cache')
%   'outprefix'      output path prefix (default outputs/fig_ica_<vox|roi>_montages)
%
% Each sheet is written as .png (the composite, pixel-exact via imwrite) plus
% .fig and .pdf via save_fig. The PDF embeds the composite as an image -- these
% are rendered brain slices, so there is no vector content to preserve.

p = inputParser;
addParameter(p,'comps',[]); addParameter(p,'perImage',5); addParameter(p,'zthr',[]);
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'atlas','canlab2024_coarse_fmriprep20_2mm');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'cachedir',nps_path('outputs/ica_cache')); addParameter(p,'outprefix','');
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); isvox = strcmpi(basis,'voxel');
if isempty(cfg.zthr), if isvox, cfg.zthr=3; else, cfg.zthr=2; end, end
if ~exist(cfg.cachedir,'dir'), mkdir(cfg.cachedir); end

M = load(datamat_path,'ica_maps','tbl2'); maps=M.ica_maps; T=M.tbl2;
K = size(maps,1); comps = cfg.comps; if isempty(comps), comps=1:K; end
NPSz=zscore(T.NPS); SIz=zscore(T.SIIPS); pz=zscore_omitnan(-analgesia_from_table(T));   % pain-oriented; NaN-safe (see zscore_omitnan)

if isvox
    tf = fullfile(cfg.cachedir,'template_voxel.mat');
    if exist(tf,'file'), L=load(tf,'template'); template=L.template;
    else, Sd=load(cfg.contrast_cells,'data_cell2'); template=get_wh_image(Sd.data_cell2{1},1); clear Sd; save(tf,'template'); end
    tmpl = image_vector('image_names','fmriprep20_template.nii');
else
    atlas = nps_analysis_atlas('Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac, ...
        'AtlasName',cfg.atlas,'CacheDir',cfg.cachedir);
    assert(size(maps,2)==atlas.num_regions, ...
        ['ROI count %d != atlas %d -- the maps and this atlas were built under ' ...
         'different coverage rules (see nps_analysis_atlas).'], ...
        size(maps,2), atlas.num_regions);
end
if isempty(cfg.outprefix)
    if isvox, cfg.outprefix=nps_path('outputs/fig_ica_vox_montages'); else, cfg.outprefix=nps_path('outputs/fig_ica_roi_montages'); end
end

sets = arrayfun(@(a) comps(a:min(a+cfg.perImage-1,numel(comps))), 1:cfg.perImage:numel(comps),'UniformOutput',false);
for s = 1:numel(sets)
    cs = sets{s}; pngs = cell(numel(cs),1);
    for ii = 1:numel(cs)
        k = cs(ii); lk = T.(sprintf('IC%d',k));
        rN=corr(lk,NPSz); rS=corr(lk,SIz); rP=corr(lk,pz,'rows','complete');
        if isvox
            z=zscore(maps(k,:)'); zt=z; zt(abs(z)<cfg.zthr)=0; obj=template; obj.dat=zt; obj=resample_space(obj,tmpl);
        else
            rv=maps(k,:)'; z=zscore(rv); rv(abs(z)<cfg.zthr)=0; obj=roi_vector_to_image_vector(atlas,rv);
        end
        o2 = montage(obj,'compact2','noverbose'); delete(findobj(gcf,'Type','colorbar'));
        try, for i=1:numel(o2.activation_maps), delete(o2.activation_maps{i}.legendhandle); end, catch, end
        sgtitle(sprintf('IC%d      r(NPS) = %+.2f       r(SIIPS) = %+.2f       r(pain) = %+.2f',k,rN,rS,rP), ...
            'FontSize',15,'FontWeight','bold');
        pngs{ii} = fullfile(cfg.cachedir,sprintf('_tmp_%s_IC%02d.png',basis,k));
        exportgraphics(gcf, pngs{ii}, 'Resolution',130); close all;
    end
    imgs = cellfun(@(pp) autocrop(imread(pp)), pngs, 'UniformOutput',false);
    W = max(cellfun(@(x) size(x,2),imgs)); sep = uint8(255*ones(14,W,3)); rows = {};
    for ii=1:numel(imgs)
        im = imgs{ii}; w = size(im,2);
        if w<W, pl=floor((W-w)/2); im=[uint8(255*ones(size(im,1),pl,3)) im uint8(255*ones(size(im,1),W-w-pl,3))]; end
        rows{end+1}=im; rows{end+1}=sep; %#ok<AGROW>
    end
    sheet = vertcat(rows{:});
    stem = sprintf('%s_IC%d-%d', cfg.outprefix, cs(1), cs(end));
    imwrite(sheet, [stem '.png']); fprintf('wrote %s.png\n', stem);
    % .fig and .pdf alongside it. The PNG above is the pixel-exact composite, so
    % it is NOT re-exported here -- going through a figure would resample it.
    fs = figure('Visible','off','Color','w','Units','pixels', ...
        'Position',[10 10 min(1600,size(sheet,2)) min(1600,size(sheet,1))]);
    axes('Position',[0 0 1 1]); image(sheet); axis image off;
    save_fig(stem, 'Formats',{'fig','pdf'}, 'Vector',false, 'Resolution',150, 'Figure',fs);
    close(fs);
    cellfun(@delete, pngs);
end
end

function C = autocrop(img)
    g=min(img,[],3); mask=g<245; r=find(any(mask,2)); c=find(any(mask,1));
    if isempty(r), C=img; return; end
    p=6; C=img(max(1,r(1)-p):min(size(img,1),r(end)+p), max(1,c(1)-p):min(size(img,2),c(end)+p), :);
end
