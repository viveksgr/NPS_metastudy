function [Tp, prodNames] = ic_product_table(T, C)
% IC_PRODUCT_TABLE  Add the pairwise IC products as columns.
%
%   [Tp, prodNames] = ic_product_table(T)        % uses ica_kept_coords(T)
%   [Tp, prodNames] = ic_product_table(T, C)
%
% Returns a copy of T with k(k-1)/2 extra columns named P<i>_<j>, each the
% product of two standardized components, itself standardized. For the 9
% retained ICs that is 36 extra columns.
%
% Products ONLY, no squares: this is the off-diagonal of a quadratic expansion,
% i.e. the "LDA vs QDA" comparison, which is the form the coupling work uses.
%
% Both inputs to each product are z-scored FIRST, so a product is not dominated
% by whichever component happens to have the larger scale, and the product is
% then z-scored itself so it enters a classifier on the same footing as the
% linear terms.
%
% Factored out so there is ONE definition of "the products". It is used by
% run_basis_compare and by run_displays' IC+products decode; a second
% transcription would be a place for the two to silently diverge.
%
% See also ICA_KEPT_COORDS, RUN_BASIS_COMPARE, RUN_DECODE_STUDY.

if nargin < 2 || isempty(C), C = ica_kept_coords(T); end
k = numel(C);
assert(k >= 2, 'ic_product_table: need at least 2 components, got %d', k);

X = zscore(T{:,C});
[pi_, pj_] = find(triu(ones(k),1));
prodNames = cell(1, numel(pi_));
Tp = T;
for q = 1:numel(pi_)
    nm = sprintf('P%d_%d', pi_(q), pj_(q));
    assert(~ismember(nm, Tp.Properties.VariableNames), ...
        'ic_product_table: column %s already exists in the table.', nm);
    Tp.(nm) = zscore(X(:,pi_(q)) .* X(:,pj_(q)));
    prodNames{q} = nm;
end
end
