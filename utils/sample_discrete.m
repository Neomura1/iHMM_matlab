function s = sample_discrete(p, n)
% SAMPLE_DISCRETE Samples from a discrete probability distribution.
%   s = sample_discrete(p, n) draws 'n' samples from a discrete
%   distribution defined by the probability vector 'p'.
%
%   Inputs:
%     p : A 1 x K probability vector. It will be internally normalized.
%     n : (Optional) The number of samples to draw. Defaults to 1.
%
%   Output:
%     s : A 1 x n vector of samples (indices from 1 to K).

    if nargin < 2
        n = 1;
    end
    
    K = numel(p);
    
    % *** FIX #2 (DEFENSIVE): Add robustness check for invalid probability vectors ***
    if any(isnan(p)) || any(isinf(p)) || sum(p) <= 0
        warning('sample_discrete:InvalidInput', 'Input probability vector is invalid (contains NaN, Inf, or sums to zero). Sampling uniformly.');
        s = randi(K, 1, n);
        return;
    end
    
    % Ensure p is a probability distribution
    p = p / sum(p);
    
    % Use the inversion method by computing the cumulative distribution
    edges = [0, cumsum(p)];
    
    % Generate uniform random numbers
    r = rand(1, n);
    
    % Find which bin each random number falls into
    [~, s] = histc(r, edges);
    
    % histc might return K+1 for the last bin edge; handle this
    s(s > K) = K;
    s(s == 0) = 1; % Handle edge case where r=0
end