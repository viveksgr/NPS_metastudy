function Trel = ica_reliability(datamat_path, basis, varargin)
% ICA_RELIABILITY  Per-IC energy and split-half reliability table.
%
%   T = ica_reliability('data/datamat_ica/datamat.mat','roi')
%
% For each DELIVERED component (the maps stored in the datamat) reports:
%   energy%      - reconstruction energy share ||loadings||*||map|| (the sort key)
%   reliability  - leakage-free split-half reproducibility. Each rep splits
%                  subjects into two DISJOINT halves (stratified by study), runs
%                  ICA on each, uses the delivered maps only to LABEL which
%                  component in each half is "IC k", then records the |spatial
%                  corr| between the two independent halves' IC-k. Mean over reps.
%                  Greedy one-to-one matching; |corr| handles ICA sign.
% ~1.0 = the component reappears almost identically in independent subsamples;
% low = it doesn't replicate (a candidate to drop from downstream analyses).
%
% Writes outputs/ica_reliability_<basis>.csv (via save_stats) and returns the table.
%
% Options: 'contrast_cells'(default 'data/contrast_cells.mat'), 'nRep'(20),
% 'seed'(7), 'Coverage'(95; 0 = unrestricted), 'MinFrac'(0.5).

p = inputParser;
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat')); addParameter(p,'nRep',20); addParameter(p,'seed',7);
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed); isvox = strcmpi(basis,'voxel');

M = load(datamat_path,'ica_maps','ica_A'); ref = M.ica_maps; A = M.ica_A; K = size(ref,1);
energyPct = 100*((vecnorm(A,2,1)').*vecnorm(ref,2,2)); energyPct = energyPct/sum(energyPct)*100;

% ---- features X + per-row study ----
if isvox
    S=load(cfg.contrast_cells,'data_cell2','StudyID'); SID=S.StudyID; d2=S.data_cell2; clear S
    ni=cellfun(@(o) size(o.dat,2),d2(:)); nvox=size(d2{1}.dat,1); N=sum(ni); vi=d2{1}.volInfo;
    X=zeros(N,nvox); c=0; for i=1:numel(d2), k=ni(i); X(c+1:c+k,:)=d2{i}.dat'; c=c+k; end; clear d2
    if cfg.Coverage>0, X = X(:, nps_coverage_mask(vi,'Coverage',cfg.Coverage)); end
else
    S=load(ica_roi_cells(cfg.contrast_cells,'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac),'contrastCells','StudyID'); SID=S.StudyID; CC=S.contrastCells;
    ni=cellfun(@(x) size(x,1),CC(:)); N=sum(ni); X=cat(1,CC{:});
end
sid=repelem(SID(:),ni); studies=unique(sid);

% ---- leakage-free labeled half-vs-half ----
V = nan(cfg.nRep, K);
for r = 1:cfg.nRep
    h1 = false(N,1);
    for s = studies', idx=find(sid==s); pp=randperm(numel(idx)); h1(idx(pp(1:round(numel(idx)/2))))=true; end
    mA = ica_maps_f(X(h1,:), K); mB = ica_maps_f(X(~h1,:), K);
    if isempty(mA)||isempty(mB), continue; end
    ai = assign_ref(ref, mA); bi = assign_ref(ref, mB);     % label each half's comps by delivered IC
    for k = 1:K
        if ai(k)>0 && bi(k)>0, V(r,k) = abs(corr(mA(ai(k),:)', mB(bi(k),:)')); end
    end
end
reliability = mean(V,1,'omitnan')';

Trel = table((1:K)', energyPct, reliability, 'VariableNames',{'IC','energyPct','reliability'});
fprintf('\n== ICA per-IC energy & reliability (%s) ==\n', basis);
fprintf('%3s %9s %12s\n','IC','energy%','reliability');
for k=1:K, fprintf('IC%-2d %8.1f %12.2f\n', k, energyPct(k), reliability(k)); end
save_stats(Trel, sprintf('outputs/ica_reliability_%s.csv',basis));
end

% ================= helpers =================
function m = ica_maps_f(Xh, K)
    m = [];
    try
        ic = fastica(Xh,'numOfIC',K,'firstEig',1,'lastEig',K,'approach','symm', ...
            'g','tanh','verbose','off','maxNumIterations',400,'stabilization','on');
        if size(ic,1)==K, m = ic; end
    catch
    end
end
function idx = assign_ref(ref, m)   % greedy: idx(k) = row of m matched to delivered map k
    K=size(ref,1); C=abs(corr(ref', m')); idx=zeros(K,1);
    for t=1:K
        [mx,ij]=max(C(:)); if ~isfinite(mx), break; end
        [i,j]=ind2sub(size(C),ij); idx(i)=j; C(i,:)=-inf; C(:,j)=-inf;
    end
end
