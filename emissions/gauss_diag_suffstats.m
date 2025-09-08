function SS = gauss_diag_suffstats(Y, ~)
% GAUSS_DIAG_SUFFSTATS Computes sufficient statistics for diagonal Gaussian.
%   SS = gauss_diag_suffstats(Y, z) calculates the sufficient statistics
%   needed to estimate the parameters of a diagonal Gaussian distribution.
%   The second argument 'z' is ignored as this function assumes all data in Y
%   belongs to the same component.
%
%   Inputs:
%     Y : T x D matrix of observations assigned to a single state.
%
%   Output:
%     SS : Structure of sufficient statistics:
%          - N (scalar): Number of observations.
%          - sum_x (1xD): Sum of observations, sum(Y).
%          - sum_x_sq (1xD): Sum of squared observations, sum(Y.^2).

    if isempty(Y)
        D = 0; % Or get from prior if available
        SS.N = 0;
        SS.sum_x = [];
        SS.sum_x_sq = [];
    else
        SS.N = size(Y, 1);
        SS.sum_x = sum(Y, 1);
        SS.sum_x_sq = sum(Y.^2, 1);
    end
end