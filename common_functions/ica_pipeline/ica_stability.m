function R = ica_stability(basis, varargin)
% ICA_STABILITY  Split-half reproducibility of ICA components vs K.
%
%   R = ica_stability('roi')      % or 'voxel'
%
% For each K, repeatedly split subjects in half (stratified by study), run ICA
% on each half, and match the two sets of spatial maps one-to-one by absolute
% spatial correlation (greedy; |corr| handles ICA's sign ambiguity). The sorted
% matched |r| per K = the stability spectrum. A component reproducing at |r|~0.9
% is real; the tail that cliffs to ~0 is noise. Writes a spectrum figure.
%
% Name-value options:
%   'Ks'             component counts to sweep (default [10 15 20 25])
%   'nRep'           split-half repeats per K (default 10)
%   'contrast_cells' path (default 'data/contrast_cells.mat')
%   'seed'           RNG seed (default 7)
%   'out'            figure path (default outputs/fig_ica_stability_<basis>.png)
%
% Returns R.Ks, R.spectra (cell of sorted mean |r| per K), R.nStable (>=0.8).

p = inputParser;
addParameter(p,'Ks',[10 15 20 25]); addParameter(p,'nRep',10);
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat')); addParameter(p,'seed',7);
addParameter(p,'out','');
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed); isvox = strcmpi(basis,'voxel');

% ---- X (subjects x features) + per-row study ----
if isvox
    S = load(cfg.contrast_cells,'data_cell2','StudyID'); SID=S.StudyID; d2=S.data_cell2; clear S
    ni = cellfun(@(o) size(o.dat,2), d2(:)); nvox=size(d2{1}.dat,1); N=sum(ni);
    X = zeros(N,nvox); c=0; for i=1:numel(d2), k=ni(i); X(c+1:c+k,:)=d2{i}.dat'; c=c+k; end; clear d2
else
    S = load(cfg.contrast_cells,'contrastCells','StudyID'); SID=S.StudyID; CC=S.contrastCells;
    ni = cellfun(@(x) size(x,1), CC(:)); N=sum(ni); X=cat(1,CC{:});
end
sid = repelem(SID(:), ni); studies = unique(sid);

Ks = cfg.Ks; spectra = cell(numel(Ks),1); nStable = zeros(numel(Ks),1);
fprintf('[%s] split-half ICA stability, nRep=%d\n', basis, cfg.nRep);
for ki = 1:numel(Ks)
    K = Ks(ki); MC = nan(cfg.nRep, K);
    for r = 1:cfg.nRep
        h1 = false(N,1);
        for s = studies', idx=find(sid==s); pp=randperm(numel(idx)); h1(idx(pp(1:round(numel(idx)/2))))=true; end
        m1 = ica_maps_f(X(h1,:),K); m2 = ica_maps_f(X(~h1,:),K);
        if isempty(m1)||isempty(m2), continue; end
        MC(r,:) = matched_corr(m1,m2)';
    end
    spectra{ki} = mean(MC,1,'omitnan'); nStable(ki) = sum(spectra{ki}>=0.8);
    fprintf('  K=%2d | n(|r|>=.8)=%d  n(>=.7)=%d | spectrum %s\n', ...
        K, nStable(ki), sum(spectra{ki}>=0.7), strjoin(compose('%.2f',spectra{ki}),' '));
end

% ---- figure ----
figure('Position',[50 50 640 430]); hold on; cmap=lines(numel(Ks));
for ki=1:numel(Ks), plot(1:Ks(ki), spectra{ki},'-o','Color',cmap(ki,:),'LineWidth',1.5,'DisplayName',sprintf('K=%d',Ks(ki))); end
yline(0.8,'k--','stable (0.8)'); ylim([0 1]);
xlabel('component rank (sorted by stability)'); ylabel('mean split-half |correlation|');
title(sprintf('ICA component stability vs K (%s)',basis)); legend('Location','northeast'); box off;
out = cfg.out; if isempty(out), out = nps_path(sprintf('outputs/fig_ica_stability_%s.png',basis)); end
exportgraphics(gcf, out, 'Resolution',150); fprintf('[%s] wrote %s\n', basis, out);

R = struct('basis',basis,'Ks',Ks,'spectra',{spectra},'nStable',nStable);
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
function mc = matched_corr(M1, M2)   % greedy one-to-one match of maps by |corr|
    K=size(M1,1); C=abs(corr(M1',M2')); mc=zeros(K,1);
    for t=1:K
        [v,ij]=max(C(:)); if ~isfinite(v), break; end
        [i,j]=ind2sub(size(C),ij); mc(t)=v; C(i,:)=-inf; C(:,j)=-inf;
    end
    mc = sort(mc,'descend');
end
