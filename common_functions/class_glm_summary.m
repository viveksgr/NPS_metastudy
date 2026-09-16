function T = class_glm_summary(R)
% CLASS_GLM_SUMMARY  One-row-per-class table of run_class_glm results.
%
%   T = class_glm_summary(R);  writetable(T,'outputs/class_glm_summary.csv')
%
% Columns
%   class, nArms, voxTested, maxAbsDiff, nFWE  (survivors on the DIFFERENCE),
%   maxAbsT, dCrit, fCrit
%
% maxAbsT is reported for completeness only. With 3-arm classes the within-class
% SD can collapse and |t| explodes, so its FWE threshold (>20 here, null median
% 14.7) is not a usable criterion -- see run_class_glm.
%
% See also RUN_CLASS_GLM, PLOT_CLASS_GLM_MAPS.

nC = numel(R.classNames);
[voxTested, maxAbsDiff, nFWE, maxAbsT] = deal(nan(nC,1));
for c = 1:nC
    dc = abs(R.diff(:,c)); ok = isfinite(dc);
    tc = abs(R.t(:,c));
    voxTested(c)  = sum(ok);
    maxAbsDiff(c) = max([dc(ok); 0]);
    maxAbsT(c)    = max([tc(isfinite(tc)); 0]);
    if ~isnan(R.dCrit), nFWE(c) = sum(dc > R.dCrit); else, nFWE(c) = NaN; end
end
T = table(string(R.classNames(:)), R.nArmPerClass(:), voxTested, maxAbsDiff, ...
    nFWE, maxAbsT, repmat(R.dCrit,nC,1), repmat(R.fCrit,nC,1), ...
    'VariableNames', {'class','nArms','voxTested','maxAbsDiff','nFWE', ...
                      'maxAbsT','dCrit','fCrit'});
T = sortrows(T, 'maxAbsDiff', 'descend');
end
