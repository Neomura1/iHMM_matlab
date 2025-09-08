function SS = poisson_suffstats(Y, ~)
% POISSON_SUFFSTATS Computes sufficient statistics for Poisson.
%   SS = poisson_suffstats(Y, z) calculates the sufficient statistics for
%   a Poisson distribution.
%
%   Input:
%     Y : T x 1 vector of observations assigned to a single state.
%
%   Output:
%     SS: Structure with 'N' (count) and 'sum_x' (sum of observations).

    if isempty(Y)
        SS.N = 0;
        SS.sum_x = 0;
    else
        SS.N = size(Y, 1);
        SS.sum_x = sum(Y);
    end
end