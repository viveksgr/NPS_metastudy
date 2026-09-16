function F = fit_fold_geometry(X, relief, g, sid, foldTe, C)
% FIT_FOLD_GEOMETRY  Per-fold whitening + readout axis, fit on TRAINING rows only.
%
%   F = fit_fold_geometry(X, relief, g, sid, foldTe, C)
%
% One struct element per usable fold, each carrying everything the spec's
% geometry needs for that fold:
%
%   .tr .te     logical row masks
%   .Ztr .Zte   whitened coordinates,  z = Sigma_resid^(-1/2) * standardized x
%   .what       unit readout axis (within-study relief slope, whitened space)
%   .Nb         k x (k-1) orthonormal basis for the null space of what
%
% Everything is fit on training rows: standardization (spec §2.2), the
% within-group-within-study residual covariance used for whitening (§2.3), and
% the readout map (§3/§8). That last one is not fussiness -- sampling noise in
% `what` leaks on-axis signal into the null projection, so an in-sample readout
% would manufacture exactly the result the null-space tests are trying to check.
%
% Folds whose training rows carry fewer than 2 classes are dropped (nothing can
% be decoded from them), so numel(F) <= numel(foldTe).
%
% Inputs
%   X        n x k raw coordinates
%   relief   n x 1 analgesia (larger = more relief; use analgesia_from_table)
%   g        n x 1 group labels (categorical or cellstr)
%   sid      n x 1 study ids (categorical or cellstr)
%   foldTe   cell array of logical test-row masks, one per fold
%   C        1 x k coordinate names (needed to build the LME formula)
%
% Factored out of run_test2 so the pairwise/one-vs-rest variant shares the exact
% same geometry rather than a second transcription of it.
%
% See also RUN_TEST2, RUN_TEST2_DIMFAIR.

k = size(X,2);
F = struct('tr',{},'te',{},'Ztr',{},'Zte',{},'what',{},'Nb',{});

for f = 1:numel(foldTe)
    te = foldTe{f}(:); tr = ~te;
    if numel(categories(removecats(categorical(g(tr))))) < 2, continue; end

    mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0) = 1;
    Xtr = (X(tr,:)-mu)./sg;  Xte = (X(te,:)-mu)./sg;

    Wm  = inv_sqrtm(resid_cov(Xtr, g(tr), sid(tr)));
    Ztr = Xtr*Wm;  Zte = Xte*Wm;

    what = fit_readout(Ztr, relief(tr), sid(tr), C);
    F(end+1) = struct('tr',tr,'te',te,'Ztr',Ztr,'Zte',Zte, ...
                      'what',what,'Nb',null(what'));   %#ok<AGROW>
end
assert(~isempty(F), 'fit_fold_geometry: no fold had two or more training classes.');
assert(size(F(1).what,1)==k, 'fit_fold_geometry: readout axis has wrong length.');
end

% ==================== helpers ====================
function Sig = resid_cov(X, g, sid)
% Covariance after removing group x study cell means (spec §2.3): the metric in
% which "orthogonal to the readout" is a meaningful statement.
    g = removecats(categorical(g)); sid = removecats(categorical(sid));
    Rz = X;
    cellid = strcat(string(g),'_',string(sid));
    u = unique(cellid);
    for i = 1:numel(u)
        m = (cellid==u(i));
        if sum(m) > 1, Rz(m,:) = X(m,:) - mean(X(m,:),1); else, Rz(m,:) = 0; end
    end
    Sig = cov(Rz) + 1e-8*eye(size(X,2));
end

function Wm = inv_sqrtm(Sig)
    [V,Dg] = eig((Sig+Sig')/2);
    Wm = V*diag(1./sqrt(max(diag(Dg),1e-10)))*V';
end

function what = fit_readout(Z, y, sid, C)
% Within-study neural->relief slope (study random intercept), whitened space.
    W = table(); W.relief = y; W.StudyID = removecats(categorical(sid));
    for j = 1:size(Z,2), W.(C{j}) = Z(:,j); end
    lme = fitlme(W, sprintf('relief ~ %s + (1|StudyID)', strjoin(C,' + ')));
    fe = lme.Coefficients; w = zeros(size(Z,2),1);
    for j = 1:size(Z,2), w(j) = fe.Estimate(strcmp(fe.Name,C{j})); end
    what = w/norm(w);
end
