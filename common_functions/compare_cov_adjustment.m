function T = compare_cov_adjustment(lmeBase, lmeCov, yName)
% COMPARE_COV_ADJUSTMENT  Did the study-level covariates move the class betas?
%
%   T = compare_cov_adjustment(lmeBase, lmeCov, 'NPS')
%
% The point of a covariate control analysis is not the covariate's own beta --
% it is whether adjusting for it changes the effects you care about. This
% prints the eight class betas side by side, before and after, with the shift
% expressed in SEs of the unadjusted estimate, and reports the covariates'
% own terms and a likelihood-ratio test of whether they belong in the model
% at all.
%
% A shift of much less than 1 SE means the class effects do not depend on the
% covariate; a large shift means the class contrast was partly carried by it.
% Terms present in lmeCov but not lmeBase are treated as the covariates.
%
% Inputs
%   lmeBase  fitlme without the covariates
%   lmeCov   fitlme with them, same response and same random effects
%   yName    label for the printout (default: the response name)
%
% Returns the comparison table, which is also displayed.

if nargin < 3 || isempty(yName), yName = lmeCov.ResponseName; end

[~,~,sB] = fixedEffects(lmeBase,'dfmethod','satterthwaite');
[~,~,sC] = fixedEffects(lmeCov ,'dfmethod','satterthwaite');
nameB = string(sB.Name); nameC = string(sC.Name);

shared = nameB(ismember(nameB, nameC));
covOnly = nameC(~ismember(nameC, nameB));

iB = arrayfun(@(x) find(nameB==x,1), shared);
iC = arrayfun(@(x) find(nameC==x,1), shared);

b0 = sB.Estimate(iB); se0 = sB.SE(iB); p0 = sB.pValue(iB);
b1 = sC.Estimate(iC); se1 = sC.SE(iC); p1 = sC.pValue(iC);
shiftSE = (b1 - b0) ./ se0;

T = table(shared, b0, se0, p0, b1, se1, p1, b1-b0, shiftSE, ...
    'VariableNames',{'Term','beta_base','SE_base','p_base', ...
                     'beta_adj','SE_adj','p_adj','delta','delta_in_SE'});

fprintf('\n=== %s: class betas before vs after adjusting for %s ===\n', ...
    yName, strjoin(cellstr(covOnly), ' + '));
disp(T);
fprintf('  largest shift: %.2f SE (%s)\n', max(abs(shiftSE)), ...
    shared(find(abs(shiftSE)==max(abs(shiftSE)),1)));
flip = find((p0 < 0.05) ~= (p1 < 0.05));
if isempty(flip)
    fprintf('  no class changes significance at p < .05 -- the covariates do not carry the effects\n');
else
    for i = flip(:)'
        fprintf('  *** %s crosses p = .05: %.4f -> %.4f ***\n', shared(i), p0(i), p1(i));
    end
end

fprintf('\n  the covariates themselves:\n');
for k = 1:numel(covOnly)
    j = find(nameC==covOnly(k),1);
    fprintf('    %-10s beta = %+.4f (SE %.4f), t = %+.2f, p = %.4f\n', ...
        covOnly(k), sC.Estimate(j), sC.SE(j), sC.tStat(j), sC.pValue(j));
end

% Same data, nested fixed effects -> an LRT is the honest "do these belong".
% Needs ML, not REML, which is why it is refit rather than compared directly.
try
    cmp = compare(lmeBase, lmeCov, 'CheckNesting', true);
    fprintf('\n  likelihood ratio test (do the covariates belong at all):\n');
    fprintf('    LRStat = %.2f, df = %d, p = %.4f\n', ...
        cmp.LRStat(2), cmp.deltaDF(2), cmp.pValue(2));
catch ME
    fprintf('\n  (LRT skipped: %s)\n', ME.message);
end
end
