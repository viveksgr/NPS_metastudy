function res = ica_valence_biplot(varargin)
% ICA_VALENCE_BIPLOT  2D biplot in the pain-coding valence space that ICA throws
% away. The mean contrast map (contrast_map.mat, thresholds ts) labels each ROI
% as positive-coding (activates with pain) or negative-coding (deactivates).
% Axes:  x = mean contrast in positive-coding ROIs
%        y = mean contrast in negative-coding ROIs
% Each intervention class is drawn as a faded 95%-CI-of-the-mean ellipse (colors
% from cl_mat); each IC is placed by its own per-SD footprint (std of its scores
% times its map's mean over pos / neg ROIs) and labelled with its abbreviation.
%
%   ica_valence_biplot()
%
% Name-value options:
%   'datamat'  ICA datamat (ica_maps, ica_A, tbl2, cl_mat)  default data/datamat_ica/datamat.mat
%   'contrast_map'  default 'data/contrast_map.mat'   (tiv_rs image + ts)
%   'contrast_cells' default 'data/contrast_cells.mat' (contrastCells, per-ROI per-subject)
%   'Coverage'      voxel coverage cut-off for the ROI basis (default 95; 0 =
%                   unrestricted). Must match what the ICs were built with --
%                   the POS/NEG indices below are columns of that basis.
%   'MinFrac'       ROI survival floor (default 0.5)
%   'drop'    ICs to exclude (default {'IC10'})
%   'names'   per-IC abbreviations indexed by IC number
%   'icscale' scale factor for IC footprint points (default 'auto')
%   'flipics' flip each IC to analgesia polarity via corr with pain (default true);
%             false = keep the delivered IC sign so this figure is consistent with
%             the rest of the pipeline. The AXES stay analgesia-oriented either way.
%             NB the delivered ICs are NO LONGER analgesia-oriented: since
%             ica_build_datamat's anchor became 'positive', an IC's sign says
%             only that its own map is positive-going, so the IC arrows here
%             can point either way and the direction they point in is a
%             FINDING (which components are analgesic and which are
%             pain-coding) rather than a convention. run_ica passes false for
%             that reason -- prefer false, so this figure agrees with every
%             other IC figure. flipics=true forces all arrows into the
%             analgesia half by construction, which makes the ROI-valence
%             geometry readable but throws away that direction; use it only
%             when that is what you want.
%   'out'     figure stem (default outputs/fig_ica_valence_biplot); save_fig
%             writes .png/.fig/.pdf, and the plotted coordinates go to
%             outputs/ica_valence_biplot.csv (class centroids + IC footprints)

p=inputParser;
addParameter(p,'datamat',nps_path('data/datamat_ica/datamat.mat'));
addParameter(p,'contrast_map',nps_path('data/contrast_map.mat'));
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'icscale','auto');
addParameter(p,'flipics',true);   % flip each IC to analgesia polarity (corr with pain<0);
                                  % false = keep delivered sign (consistent w/ other figs). Axes unaffected.
addParameter(p,'out',nps_path('outputs/fig_ica_valence_biplot.png'));
parse(p,varargin{:}); cfg=p.Results;
GRP={'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
ica_add_toolboxes();

% ---- ROI valence from the mean contrast map ----
CM=load(cfg.contrast_map); tiv=CM.tiv_rs; ts=double(CM.ts);
atlas = nps_analysis_atlas('Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac);
sgn=zeros(size(tiv.dat)); sgn(tiv.dat>=ts(1))=1; sgn(tiv.dat<=-ts(2))=-1;
tsgn=tiv; tsgn.dat=sgn; rf=apply_parcellation(tsgn,atlas); v=sign(rf(:));
POS=find(v>0); NEG=find(v<0);

% ---- data ----
D=load(cfg.datamat,'ica_maps','ica_A','tbl2','cl_mat'); Sall=D.ica_maps; A=D.ica_A; T=D.tbl2; cl=D.cl_mat;
K0=size(Sall,1); drop=cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keepIC=setdiff(1:K0,drop(:)'); else, keepIC=setdiff(1:K0,cellfun(@(s)sscanf(s,'IC%d'),drop)); end
S=Sall(keepIC,:); Ak=A(:,keepIC); nIC=numel(keepIC);
CCd=load(ica_roi_cells(cfg.contrast_cells,'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac), ...
    'contrastCells'); X=cat(1,CCd.contrastCells{:});   % nSubj x nROI
assert(size(X,2)==size(Sall,2) && numel(v)==size(Sall,2), ...
    ['ica_valence_biplot: ROI basis mismatch -- maps %d, contrastCells %d, ' ...
     'atlas %d. All three must come from the same coverage rule.'], ...
    size(Sall,2), size(X,2), numel(v));
[~,gi]=max(T{:,GRP},[],2);

% ---- projections, with the AXES oriented so POSITIVE = ANALGESIA ----
% This is an ANALGESIA contrast: positive-coding ROIs already point to analgesia
% (x not flipped). Negative-coding ROIs code analgesia by suppression, so the y
% axis IS flipped (+y = suppression = analgesia). That orientation is of the
% AXES and is unconditional.
%
% The ICs are a separate question. Under 'flipics' each IC is additionally
% sign-flipped so a higher score means more analgesia (corr with pain < 0);
% with flipics=false (what run_ica uses) they keep the polarity
% ica_build_datamat delivered, which under the 'positive' anchor is about the
% map's own sign and says nothing about relief -- so an IC arrow pointing into
% the negative quadrant is a pain-coding component, not a plotting error.
pain=-analgesia_from_table(T); sA=std(Ak,0,1)';
if cfg.flipics                                            % per-IC analgesia polarity
    % 'rows','complete': the imaging-only arm has NaN pain. Note this keeps the
    % ROI projections below on ALL arms -- only this optional polarity flip is
    % behaviour-derived, so only it needs the complete-case rows.
    aflip=-sign(corr(Ak,pain,'rows','complete')); aflip(aflip==0)=1;
else
    aflip=ones(size(Ak,2),1);                            % keep delivered sign
end
Xp=mean(X(:,POS),2); Xn=-mean(X(:,NEG),2);              % subjects (x as-is, y flipped)
ICx=sA.*aflip.*mean(S(:,POS),2); ICy=-sA.*aflip.*mean(S(:,NEG),2);   % per-SD footprint

% class centroids + 95% CI-of-mean ellipse
nG=8; mu=zeros(nG,2); cov_n=cell(nG,1);
for g=1:nG, m=gi==g; P=[Xp(m) Xn(m)]; mu(g,:)=mean(P,1); cov_n{g}=cov(P)/sum(m); end

% IC display scaling (footprints are small vs subject means)
if ischar(cfg.icscale) || isstring(cfg.icscale)
    sprC=max(range(mu(:,1)),range(mu(:,2))); sprIC=max(range(ICx),range(ICy));
    f=0.9*sprC/max(sprIC,eps);
else, f=cfg.icscale; end
ICX=ICx*f; ICY=ICy*f;
res=struct('mu',mu,'IC',[ICx ICy],'IC_scaled',[ICX ICY],'scale',f,'nPos',numel(POS),'nNeg',numel(NEG));

% ---- plot ----
figure('Position',[80 80 720 660],'Color','w'); ax=axes; hold(ax,'on');
th=linspace(0,2*pi,80); E=[cos(th);sin(th)]; k2=5.991;   % chi2inv(0.95,2)
hG=gobjects(nG,1);
for g=1:nG
    M=chol(cov_n{g}*k2,'lower'); ell=mu(g,:)'+M*E;
    patch(ax,ell(1,:),ell(2,:),cl(g,:),'FaceAlpha',0.20,'EdgeColor',cl(g,:),'LineWidth',1.2);
    hG(g)=plot(ax,mu(g,1),mu(g,2),'o','MarkerSize',7,'MarkerFaceColor',cl(g,:),'MarkerEdgeColor','k');
end
plot(ax,ICX,ICY,'k^','MarkerSize',6,'MarkerFaceColor',[.25 .25 .25]);
for k=1:nIC
    id=keepIC(k); nm=sprintf('IC%d',id); if id<=numel(cfg.names)&&~isempty(cfg.names{id}), nm=cfg.names{id}; end
    text(ax,ICX(k),ICY(k),['  ' nm],'FontSize',9,'FontWeight','bold','Interpreter','none');
end
xline(ax,0,':','Color',[.6 .6 .6]); yline(ax,0,':','Color',[.6 .6 .6]);
xlabel(ax,'positive-coding ROIs: activation  \rightarrow analgesia');
ylabel(ax,'negative-coding ROIs: suppression  \rightarrow analgesia');
title(ax,sprintf('Valence biplot (positive = analgesia): interventions (95%% CI) & ICs   [%d pos / %d neg ROIs]',numel(POS),numel(NEG)),'FontSize',10,'FontWeight','bold');
legend(hG,GRP,'Location','eastoutside','Interpreter','none','FontSize',9); axis(ax,'equal');
try, ax.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);
fprintf('IC scale=%.1f (%d pos / %d neg ROIs)\n', f, numel(POS), numel(NEG));

% Every point in the figure, in one table: the 8 class centroids with their
% SEs (the ellipse is the 95%% CI of the mean, so SE is what reproduces it) and
% the per-SD IC footprints, unscaled and as drawn.
nSub = arrayfun(@(g) sum(gi==g), (1:nG)');
seXY = cell2mat(cellfun(@(C) sqrt(diag(C))', cov_n, 'UniformOutput',false));
icid = keepIC(:);
icl  = arrayfun(@(id) tern(id<=numel(cfg.names)&&~isempty(cfg.names{id}), ...
    @()cfg.names{id}, @()sprintf('IC%d',id)), icid, 'UniformOutput',false);
save_stats(table( ...
    [repmat("class",nG,1); repmat("IC",nIC,1)], ...
    [string(GRP(:)); string(icl(:))], ...
    [nSub; nan(nIC,1)], ...
    [mu(:,1); ICx], [mu(:,2); ICy], ...
    [seXY(:,1); nan(nIC,1)], [seXY(:,2); nan(nIC,1)], ...
    [mu(:,1); ICX], [mu(:,2); ICY], ...
    'VariableNames',{'Kind','Label','nSubj','x_pos','y_neg','se_x','se_y','x_plotted','y_plotted'}), ...
    'outputs/ica_valence_biplot.csv');
end

function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
