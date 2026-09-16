function res = ica_ic_pain_vs_signature(datamat_path, varargin)
% ICA_IC_PAIN_VS_SIGNATURE  Dual-axis bar figure juxtaposing, per IC:
%   LEFT axis  : standardized beta for predicting pain (ICs-only model,
%                within-study), with OLS standard-error bars
%   RIGHT axis : that IC's correlation with NPS and with SIIPS
% Lets you see at a glance whether the ICs that predict pain are simply the ones
% that resemble the signatures.
%
%   ica_ic_pain_vs_signature('data/datamat_ica/datamat.mat')
%
% Pain betas are z-scored + study-centered (within-study). Signature correlations
% are the overall IC<->NPS / IC<->SIIPS loading correlations (IC "identity").
%
% Name-value options:
%   'drop'   ICs to exclude (default {'IC10'})
%   'names'  per-IC labels indexed by IC number (default pathway names)
%   'out'    figure stem (default outputs/fig_ica_ic_pain_vs_signature); save_fig
%            writes .png/.fig/.pdf, plus outputs/ica_ic_pain_vs_signature.csv
%
% Returns res with beta/se and the two correlation vectors.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'out',nps_path('outputs/fig_ica_ic_pain_vs_signature.png'));
parse(p,varargin{:}); cfg = p.Results;

D=load(datamat_path); T=D.tbl2;
v=T.Properties.VariableNames; ish=startsWith(v,'IC');
nums=cellfun(@(x)sscanf(x,'IC%d'),v(ish)); [~,o]=sort(nums); icv=v(ish); icv=icv(o); nums=nums(o);
drop=cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv=icv(keep); nums=nums(keep); K=numel(icv);
lbl=arrayfun(@(k) tern(nums(k)<=numel(cfg.names)&&~isempty(cfg.names{nums(k)}), ...
    @()cfg.names{nums(k)}, @()sprintf('IC%d',nums(k))), 1:K, 'UniformOutput',false);

% Pain betas, so restrict to the arms with ratings -- including for the
% ancillary signature correlations, so the whole struct reports one sample.
[~, T] = has_behavior(T);
sid=double(T.StudyID); ICr=T{:,icv};
sc=@(X) studycenter(zscore(X),sid);
IC=sc(ICr); y=sc(-analgesia_from_table(T));
[beta,se]=ols(IC,y);                       % within-study pain betas (ICs only)
rN=corr(ICr,T.NPS); rS=corr(ICr,T.SIIPS);  % overall signature correlations

res=struct('names',{lbl},'beta',beta,'se',se,'rNPS',rN,'rSIIPS',rS);

x=1:K; w=0.26;
figure('Position',[50 50 1000 500],'Color','w');
yyaxis left
bL=bar(x-w, beta, w,'FaceColor',[.35 .5 .78],'EdgeColor','none'); hold on;
errorbar(x-w, beta, se,'k','linestyle','none','LineWidth',0.8);
ylabel('pain \beta  (within-study, ICs-only)'); ax=gca; ax.YColor=[.25 .35 .6];
yl=max(abs(beta)+se)*1.15; ylim([-yl yl]);
yyaxis right
bN=bar(x,      rN, w,'FaceColor',[.85 .30 .30],'EdgeColor','none');
bS=bar(x+w,    rS, w,'FaceColor',[.95 .70 .25],'EdgeColor','none');
ylabel('correlation with signature'); ax.YColor=[.4 .4 .4];
yr=max(abs([rN;rS]))*1.15; ylim([-yr yr]);
yline(0,'k-');
set(gca,'XTick',x,'XTickLabel',lbl,'FontSize',10,'XTickLabelRotation',30,'TickLabelInterpreter','none');
xlim([0.3 K+0.8]);
legend([bL bN bS],{'\beta pain (ICs-only)','r(NPS)','r(SIIPS)'},'Location','northeast','FontSize',10);
title('IC pain prediction vs signature resemblance','FontSize',12,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end     % keep the interaction toolbar out of the export
save_fig(cfg.out);

save_stats(table(string(icv(:)), string(lbl(:)), beta, se, rN, rS, ...
    'VariableNames',{'Term','Label','PainBeta','PainSE','rNPS','rSIIPS'}), ...
    'outputs/ica_ic_pain_vs_signature.csv');
end

function [b,se]=ols(X,y)
    b=X\y; n=size(X,1); pn=size(X,2); r=y-X*b; s2=(r'*r)/(n-pn);
    se=sqrt(diag(s2*inv(X'*X))); %#ok<MINV>
end
function Xc=studycenter(X,sid)
    Xc=X; for s=unique(sid)', m=sid==s; Xc(m,:)=X(m,:)-mean(X(m,:),1); end
end
function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
