function res = ica_class_profiles(datamat_path, varargin)
% ICA_CLASS_PROFILES  Small bar plot per IC showing its mean score across the 8
% intervention classes (whether that IC runs high or low in each class). Bars are
% colored by cl_mat (one color per class), error bars = SEM over that class's
% subjects. By default the metric is an uncentered effect size (mean/SD vs the
% IC's zero), so each class bar stands on its own rather than relative to the
% average class (which is what z-scoring would give). See 'metric'.
%
%   ica_class_profiles('data/datamat_ica/datamat.mat')
%
% Uses ica_A (subject x IC scores) and the one-hot class columns in tbl2; cl_mat
% (8 x 3) supplies the class colors, assumed in the class order below.
%
% Options: 'comps'(1:9, ignores IC10), 'names', 'metric'('d'|'z'|'raw'), 'out'.
% metric 'd' (default) = mean/SD effect size vs zero (bars independent of each
% other); 'z' = z-score (centered, bars relative to the average class).

p = inputParser;
addParameter(p,'comps',1:9);
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
% metric: 'd' = mean/SD, uncentered effect size vs the IC's zero (default; class
% bars are independent of each other); 'z' = z-score (subtracts grand mean, so
% bars are relative to the average class); 'raw' = raw score units
addParameter(p,'metric','d');
addParameter(p,'out',nps_path('outputs/fig_ica_class_profiles.png'));
parse(p,varargin{:}); cfg = p.Results;
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};

D = load(datamat_path,'ica_A','tbl2','cl_mat'); A = D.ica_A; T = D.tbl2; cl = D.cl_mat;
[~,gi] = max(T{:,GRP},[],2);                      % class index per subject
comps = cfg.comps; nc = numel(comps); nG = 8;
Sc = A(:,comps);                                  % scores to profile
switch lower(cfg.metric)
    case 'z',   S = zscore(Sc);                   % centered (subtract grand mean)
    case 'raw', S = Sc;                           % raw units
    otherwise,  S = Sc ./ std(Sc,0,1);            % 'd': effect size vs zero, no centering
end
switch lower(cfg.metric)
    case 'z',   ylab='score (z, centered)'; ttl='mean z-score \pm SEM (centered)';
    case 'raw', ylab='score (a.u.)';        ttl='mean score \pm SEM';
    otherwise,  ylab='effect size (mean/SD)'; ttl='mean/SD \pm SEM (uncentered, vs zero)';
end

mu = zeros(nG,nc); se = zeros(nG,nc);
for j=1:nc, for g=1:nG, x=S(gi==g,j); mu(g,j)=mean(x); se(g,j)=std(x)/sqrt(numel(x)); end, end
res = struct('classes',{GRP},'comps',comps,'mean',mu,'sem',se);

nr = ceil(nc/3); nCol = min(3,nc);
figure('Position',[30 30 1150 260*nr+120],'Color','w');
yl = [min(mu(:)-se(:)) max(mu(:)+se(:))]*1.15;
for j=1:nc
    r=ceil(j/3); c=mod(j-1,3);
    ax=axes('Position',[0.06+c*0.315, 1-(0.09+r*0.285), 0.26, 0.21]); hold(ax,'on');
    b=bar(ax,1:nG,mu(:,j),'FaceColor','flat','EdgeColor','none'); b.CData=cl(1:nG,:);
    errorbar(ax,1:nG,mu(:,j),se(:,j),'k','linestyle','none','LineWidth',0.6,'CapSize',3);
    yline(ax,0,'k-');
    k=comps(j); nm=''; if k<=numel(cfg.names)&&~isempty(cfg.names{k}), nm=cfg.names{k}; end
    title(ax,sprintf('IC%d  %s',k,nm),'Interpreter','none','FontSize',10);
    set(ax,'XTick',1:nG,'XTickLabel',[],'FontSize',8); xlim(ax,[0.4 nG+0.6]); ylim(ax,yl);
    if c==0, ylabel(ax,ylab,'FontSize',8); end
    try, ax.Toolbar.Visible='off'; catch, end
end

% class color legend strip along the bottom
axL=axes('Position',[0.06 0.03 0.9 0.05]); hold(axL,'on'); axis(axL,[0 nG 0 1]); axis(axL,'off');
for g=1:nG
    patch(axL,[g-0.97 g-0.72 g-0.72 g-0.97],[0.25 0.25 0.75 0.75],cl(g,:),'EdgeColor','k','LineWidth',0.4);
    text(axL,g-0.68,0.5,GRP{g},'FontSize',8,'Interpreter','none');
end
sgtitle(['IC profiles across intervention classes (' ttl ')'],'FontWeight','bold','FontSize',13);
od=fileparts(cfg.out); if ~isempty(od)&&~exist(od,'dir'), mkdir(od); end
exportgraphics(gcf,cfg.out,'Resolution',150); fprintf('wrote %s\n', cfg.out);
end
