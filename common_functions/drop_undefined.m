function [A, B, G] = drop_undefined(A, B, G)
% Keep only rows whose Cohen's d is defined on BOTH axes. Needed because the
% neural-only arm has imaging (so a signature d) but no ratings (so no
% behavioural d), and the bivariate plotter does not screen NaNs.
k = ~isnan(A.d) & ~isnan(B.d);
A = A(k,:); B = B(k,:); G = G(k);
end