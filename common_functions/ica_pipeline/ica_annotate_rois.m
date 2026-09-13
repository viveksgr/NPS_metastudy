function Tann = ica_annotate_rois(datamat_path, varargin)
% ICA_ANNOTATE_ROIS  Describe each ROI-ICA component by its top atlas regions.
%
%   T = ica_annotate_rois('data/datamat_ica/datamat.mat')
%
% For each component lists the strongest positive- and negative-weighted atlas
% regions (the ROIs that define it), plus energy%, split-half reliability, and
% the loading correlations to NPS/SIIPS/pain. Reliability is read from
% outputs/ica_reliability_<...>.csv when present & matching K, else recomputed.
% Writes outputs/ica_roi_annotations.csv and prints a readable summary.
%
% Options: 'atlas'('canlab2024_coarse_fmriprep20_2mm'), 'cachedir'('outputs/ica_cache'),
%          'nTop'(6), 'contrast_cells'('data/contrast_cells.mat'), 'relcsv'('outputs/ica_reliability_roi.csv').

p = inputParser;
addParameter(p,'atlas','canlab2024_coarse_fmriprep20_2mm'); addParameter(p,'cachedir',nps_path('outputs/ica_cache'));
addParameter(p,'nTop',6); addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'relcsv',nps_path('outputs/ica_reliability_roi.csv'));
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes();

af = fullfile(cfg.cachedir,'atlas_coarse.mat');
if exist(af,'file'), L=load(af,'atlas'); atlas=L.atlas; else, atlas=load_atlas(cfg.atlas); if ~exist(cfg.cachedir,'dir'),mkdir(cfg.cachedir);end; save(af,'atlas','-v7.3'); end
labels = atlas.labels(:);                                 % nRegions x 1 cellstr

M = load(datamat_path,'ica_maps','ica_A','tbl2'); maps=M.ica_maps; A=M.ica_A; T=M.tbl2;
K = size(maps,1);
assert(size(maps,2)==numel(labels),'map ROIs %d != atlas labels %d',size(maps,2),numel(labels));
energyPct = 100*((vecnorm(A,2,1)').*vecnorm(maps,2,2)); energyPct = energyPct/sum(energyPct)*100;
NPSz=zscore(T.NPS); SIz=zscore(T.SIIPS); pz=zscore_omitnan(-analgesia_from_table(T));   % pain-oriented; NaN-safe (see zscore_omitnan)
rN=zeros(K,1); rS=rN; rP=rN;
% 'rows','complete' on the pain correlation: the imaging-only arm has NaN
% pain, and a plain corr would return NaN for every IC.
for k=1:K, lk=T.(sprintf('IC%d',k)); rN(k)=corr(lk,NPSz); rS(k)=corr(lk,SIz); rP(k)=corr(lk,pz,'rows','complete'); end

% reliability: reuse csv if it matches K, else recompute
rel = nan(K,1);
if exist(cfg.relcsv,'file')
    R = readtable(cfg.relcsv); if height(R)==K && any(strcmp('reliability',R.Properties.VariableNames)), rel=R.reliability; end
end
if any(isnan(rel))
    fprintf('(recomputing reliability for K=%d ...)\n',K);
    Rt = ica_reliability(datamat_path,'roi','contrast_cells',cfg.contrast_cells); rel=Rt.reliability;
end

% top ROIs per component
posStr=cell(K,1); negStr=cell(K,1);
for k=1:K
    w=maps(k,:); [~,ord]=sort(w,'descend');
    pos=ord(w(ord)>0); neg=flip(ord(w(ord)<0));
    posStr{k}=strjoin(labels(pos(1:min(cfg.nTop,numel(pos)))),' | ');
    negStr{k}=strjoin(labels(neg(1:min(cfg.nTop,numel(neg)))),' | ');
end

Tann = table((1:K)',energyPct,rel,rN,rS,rP,posStr,negStr, ...
    'VariableNames',{'IC','energyPct','reliability','rNPS','rSIIPS','rPain','top_pos_ROIs','top_neg_ROIs'});
outc=nps_path('outputs/ica_roi_annotations.csv'); writetable(Tann,outc);

fprintf('\n=================== ROI-ICA component annotations (K=%d) ===================\n',K);
for k=1:K
    fprintf('\nIC%-2d  energy=%.1f%%  reliability=%.2f  |  rNPS=%+.2f rSIIPS=%+.2f rPain=%+.2f\n', ...
        k, energyPct(k), rel(k), rN(k), rS(k), rP(k));
    fprintf('   (+) %s\n', posStr{k});
    fprintf('   (-) %s\n', negStr{k});
end
fprintf('\nwrote %s\n', outc);
end
