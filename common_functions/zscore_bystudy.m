function [z, info] = zscore_bystudy(x, study, mode)
% ZSCORE_BYSTUDY  Standardize a column, optionally removing per-study scale/offset.
%
%   z = zscore_bystudy(x, study)             % 'none'   -- identical to zscore_nan(x)
%   z = zscore_bystudy(x, study, 'scale')    % divide each study by its own SD
%   z = zscore_bystudy(x, study, 'center')   % subtract each study's mean
%   z = zscore_bystudy(x, study, 'full')     % full within-study z-score
%
% Drop-in for ZSCORE_NAN with a per-study step in front, so the LMM section can
% be toggled between normalisations without touching anything else:
%
%   T.NPS_z = zscore_bystudy(T.NPS, T.StudyID, NORM_BY_STUDY);
%
% Every mode ends with ONE global z-score, so betas stay on a comparable scale
% across modes and the numbers remain readable next to the existing output.
% With mode 'none' the result is exactly zscore_nan(x).
%
% WHY THIS EXISTS
%   NPS/SIIPS enter the LMMs raw and are z-scored once, globally. The random
%   effect is (1|StudyID) -- a random INTERCEPT, which absorbs each study's mean
%   offset but not its SCALE. Because study is confounded with intervention in
%   this dataset, a study whose raw signature scores happen to be more dispersed
%   inflates its class's beta, and nothing in the model can tell that apart from
%   a real class difference.
%
%   'scale' divides each study by its own SD WITHOUT centering. Between-study
%   mean differences survive (rescaled), so the class effect is preserved, and
%   every value is expressed in its own study's SD units. That makes the class
%   beta an average standardized effect -- i.e. it puts the LMM on the same
%   footing as the Cohen's d figures, which are already per-arm standardized
%   (cohensD_table_wrapper computes d = mean/std within each arm's own column).
%
% WARNING -- 'center' and 'full' are DIAGNOSTICS, NOT ANALYSES
%   Class is nested in study for 32 of the 37 studies, so subtracting study
%   means subtracts the class effect along with the batch effect. On the readout
%   axis the group ANOVA goes from p = 4e-36 raw to p = 0.15 study-centered.
%   Use these two modes to measure how much of an effect is between-study, never
%   to report a "corrected" one.
%
% Inputs
%   x      numeric vector (NaNs allowed)
%   study  grouping key, same length as x -- numeric, categorical, string or
%          cellstr. Use the PAPER-level T.StudyID, not a per-arm index.
%   mode   'none' (default) | 'scale' | 'center' | 'full'
%
% Outputs
%   z      standardized column, same size/orientation as x, NaNs preserved
%   info   struct: .mode, .nStudy, .nSkipped, .sd (per-study SD, pre-scaling),
%          .mu (per-study mean), .studies (the unique keys, matching .sd/.mu)
%
% A study with fewer than 2 finite values, or with zero variance, is left
% unscaled rather than turned into NaN or Inf, and is counted in info.nSkipped
% (reported in a one-line warning).
%
% See also ZSCORE_NAN, ZSCORE_OMITNAN, FIT_GROUP_LMM, COHENSD_TABLE_WRAPPER.

if nargin < 3 || isempty(mode), mode = 'none'; end
mode = validatestring(mode, {'none','scale','center','full'});

sz = size(x);
x  = double(x(:));
assert(numel(study) == numel(x), ...
    'zscore_bystudy: study has %d elements but x has %d', numel(study), numel(x));

z = x;
[u, ~, ic] = unique(study(:));
nStudy = numel(u);
sd = nan(nStudy,1); mu = nan(nStudy,1);
nSkipped = 0;

if ~strcmp(mode,'none')
    for k = 1:nStudy
        m = (ic == k);
        v = x(m);
        f = isfinite(v);
        if nnz(f) < 2
            nSkipped = nSkipped + 1; continue        % leave as-is
        end
        mu(k) = mean(v(f));
        sd(k) = std(v(f));
        if ~strcmp(mode,'scale')                     % 'center' and 'full'
            v = v - mu(k);
        end
        if ~strcmp(mode,'center')                    % 'scale' and 'full'
            if sd(k) > 0
                v = v / sd(k);
            else
                nSkipped = nSkipped + 1; continue    % zero variance: leave as-is
            end
        end
        z(m) = v;
    end
    if nSkipped > 0
        warning('zscore_bystudy:skipped', ...
            ['%d of %d studies left unscaled under mode ''%s'' ' ...
             '(fewer than 2 finite values, or zero variance).'], ...
            nSkipped, nStudy, mode);
    end
else
    for k = 1:nStudy                                 % report only
        v = x(ic == k); f = isfinite(v);
        if nnz(f) >= 2, mu(k) = mean(v(f)); sd(k) = std(v(f)); end
    end
end

% one global z-score, so every mode lands on the same readable scale
z = (z - mean(z,'omitnan')) ./ std(z,'omitnan');
z = reshape(z, sz);

info = struct('mode',mode,'nStudy',nStudy,'nSkipped',nSkipped, ...
              'sd',sd,'mu',mu,'studies',{u});
end
