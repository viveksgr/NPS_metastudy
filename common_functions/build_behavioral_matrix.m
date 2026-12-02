function [BigDat_n, BigDat_raw] = build_behavioral_matrix(cfg, varargin)
% BUILD_BEHAVIORAL_MATRIX  Harvest the per-subject pain ratings for all 42 arms.
%
%   BigDat_n = build_behavioral_matrix(cfg)
%   [BigDat_n, BigDat_raw] = build_behavioral_matrix(cfg, 'Normalize','InvStd')
%
% cfg from nps_study_config. Returns [nSubjMax x 43] NaN-padded matrices in the
% canonical intervention order. The neural-only arms (cfg.noBehavIdx) are RETAINED
% as all-NaN columns so the behavioural and imaging paths stay index-aligned;
% build_subject_table turns it into NaN analgesia rows.
%
%   BigDat_raw  harvested and column-normalized, original contrast polarity
%   BigDat_n    sign-harmonized: every column is multiplied by -sign(its own
%               mean), so all columns share one polarity and each has a
%               non-positive mean. This is data-driven, NOT cfg.idx_vec (which
%               signs the IMAGING contrasts), and it is invariant to a global
%               sign flip of the source ratings.
%               The subject table stores analgesia = -BigDat_n, i.e. larger =
%               MORE RELIEF (mean about +0.8, anti-correlated with NPS at about
%               -0.21). See build_subject_table.
%
% Options
%   'Normalize'  column normalization passed to l2normalize_columns
%                ('InvStd', default -- matches the original Basic_code; 'L2' also
%                appears there, commented out)
%   'Verbose'    default true
%
% See also NPS_STUDY_CONFIG, BUILD_SUBJECT_TABLE, L2NORMALIZE_COLUMNS.

p = inputParser;
addParameter(p,'Normalize','InvStd',@(x)ischar(x)||isstring(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;

% ---- harvest: non-placebo studies, then the Zunhammer placebo block ----
if vb, fprintf('[behavioural] harvesting %d non-placebo study folders...\n', numel(cfg.ccode)); end
[BigDat, cn1] = NPSMS_harvest_canlab_cols(cfg.studydir, cfg.ccode, 55);

if vb, fprintf('[behavioural] harvesting %d placebo study folders...\n', cfg.nplac); end
ccode2 = num2cell(ones(1,cfg.nplac));
[BigDat2, cn2] = NPSMS_harvest_canlab_cols(cfg.studydir2, ccode2, 461);

BigDat = cat(2, BigDat, BigDat2);
harvNames = [cn1(:); cn2(:)];
nRaw = numel(cfg.idx_vec) + cfg.nplac;
assert(size(BigDat,2)==nRaw, ...
    'build_behavioral_matrix: harvested %d columns, config describes %d', ...
    size(BigDat,2), nRaw);

% ---- which arms have ratings: exactly one is expected not to ----
% The neural-only arms are kept as all-NaN columns so this stays index-aligned
% with the imaging path. Asserting the empty set EQUALS the declared one catches
% both directions of drift: a study that lost its ratings, and one that gained
% them and should no longer be listed as neural-only.
assert(size(BigDat,2)==cfg.nInterv, ...
    'build_behavioral_matrix: harvested %d columns, config expects %d interventions', ...
    size(BigDat,2), cfg.nInterv);
nOK = sum(~isnan(BigDat),1);
emptyCols = find(nOK==0);
assert(isequal(emptyCols(:)', cfg.noBehavIdx(:)'), ...
    ['build_behavioral_matrix: columns with no ratings are %s but the config ' ...
     'declares only %s (%s). Reconcile nps_study_config before building.'], ...
    mat2str(emptyCols), mat2str(cfg.noBehavIdx), strjoin(harvNames(cfg.noBehavIdx), ', '));
if vb
    fprintf('[behavioural] retained column(s) %s with no ratings: %s\n', ...
        mat2str(cfg.noBehavIdx), cfg.noBehavReason);
end

% ---- trim all-NaN tail rows, normalize columns ----
lastRow = find(any(~isnan(BigDat),2), 1, 'last');
if ~isempty(lastRow), BigDat = BigDat(1:lastRow,:); end
BigDat_raw = l2normalize_columns(BigDat, char(p.Results.Normalize));

% ---- harmonize polarity across arms ----
% An all-NaN column has no mean, so its sign is NaN; leave it +1 and it stays
% all-NaN through the multiply rather than becoming a column of NaN*0.
s = sign(mean(BigDat_raw, 'omitmissing'));
s(~isfinite(s) | s==0) = 1;
BigDat_n = -BigDat_raw .* repmat(s, [size(BigDat_raw,1) 1]);

if vb
    fprintf('[behavioural] %d x %d, %d subjects with ratings across %d of %d arms, %d flipped\n', ...
        size(BigDat_n,1), size(BigDat_n,2), sum(~isnan(BigDat_n(:))), ...
        sum(nOK>0), numel(nOK), sum(s>0));
end
end
