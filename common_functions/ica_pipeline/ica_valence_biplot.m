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
%   'atlas_cache'   default 'outputs/ica_cache/atlas_coarse.mat'
%   'drop'    ICs to exclude (default {'IC10'})
%   'names'   per-IC abbreviations indexed by IC number
%   'icscale' scale factor for IC footprint points (default 'auto')
%   'flipics' flip each IC to analgesia polarity via corr with pain (default true);
%             false = keep the delivered IC sign so this figure is consistent with
%             the rest of the pipeline. The AXES stay analgesia-oriented either way.
%             NB since ica_build_datamat gained 'SignBy','contrast' the delivered
%             ICs are ALREADY analgesia-oriented, anchored on the grand-mean
%             contrast map. flipics=true then re-anchors them on behaviour
%             instead, which can disagree per IC and leave this figure's
%             polarities out of step with every other IC figure. run_ica passes
%             false for that reason; prefer false unless you specifically want
%             the behaviour-anchored version.
%   'out'     figure path (default outputs/fig_ica_valence_biplot.png)

p=inputParser;
addParameter(p,'datamat',nps_path('data/datamat_ica/datamat.mat'));
addParameter(p,'contrast_map',nps_path('data/contrast_map.mat'));
addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'atlas_cache',nps_path('outputs/ica_cache/atlas_coarse.mat'));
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
L=load(cfg.atlas_cache,'atlas'); atlas=L.atlas;
sgn=zeros(size(tiv.dat)); sgn(tiv.dat>=ts(1))=1; sgn(tiv.dat<=-ts(2))=-1;
tsgn=tiv; tsgn.dat=sgn; rf=apply_parcellation(tsgn,atlas); v=sign(rf(:));
POS=find(v>0); NEG=find(v<0);

% ---- data ----
D=load(cfg.datamat,'ica_maps','ica_A','tbl2','cl_mat'); Sall=D.ica_maps; A=D.ica_A; T=D.tbl2; cl=D.cl_mat;
K0=size(Sall,1); drop=cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keepIC=setdiff(1:K0,drop(:)'); else, keepIC=setdiff(1:K0,cellfun(@(s)sscanf(s,'IC%d'),drop)); end
S=Sall(keepIC,:); Ak=A(:,keepIC); nIC=numel(keepIC);
CCd=load(cfg.contrast_cells,'contrastCells'); X=cat(1,CCd.contrastCells{:});   % nSubj x 518
[~,gi]=max(T{:,GRP},[],2);

% ---- projections, oriented so POSITIVE = ANALGESIA ----
% This is an ANALGESIA contrast: positive-coding ROIs already point to analgesia
% (x not flipped). Negative-coding ROIs code analgesia by suppression, so the y
% axis IS flipped (+y = suppression = analgesia). Each IC is sign-flipped so a
% higher score means more analgesia (corr with pain < 0).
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
od=fileparts(cfg.out); if ~isempty(od)&&~exist(od,'dir'), mkdir(od); end
exportgraphics(gcf,cfg.out,'Resolution',150); fprintf('IC scale=%.1f; wrote %s\n', f, cfg.out);
end
