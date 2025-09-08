function [log_p, log_Z] = normalize_log(log_p, dim)
% NORMALIZE_LOG Normalizes a vector of log-probabilities.
%   [log_p_norm, log_Z] = normalize_log(log_p, dim) normalizes the input
%   log-probability vector 'log_p' such that sum(exp(log_p_norm)) = 1.
%
%   Inputs:
%     log_p : A vector or matrix of log-probabilities.
%     dim   : The dimension along which to normalize.
%
%   Outputs:
%     log_p_norm : The normalized log-probabilities.
%     log_Z      : The log of the normalization constant, log(sum(exp(log_p))).

    if nargin < 2
        dim = find(size(log_p) ~= 1, 1);
        if isempty(dim)
            dim = 1;
        end
    end
    
    log_Z = logsumexp(log_p, dim);
    log_p = log_p - log_Z;
end