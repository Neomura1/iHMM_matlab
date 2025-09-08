function y = logsumexp(x, dim)
% LOGSUMEXP Computes log(sum(exp(x))) in a numerically stable way.
%   y = logsumexp(x, dim) computes the log-sum-exp of x along the specified
%   dimension 'dim'. If 'dim' is not provided, it operates along the first
%   non-singleton dimension.
%
%   This is essential for avoiding underflow/overflow when summing
%   probabilities in log-space. The trick is to subtract the maximum value
%   before exponentiating: log(sum(exp(x-m))) + m, where m = max(x).

    if nargin < 2
        dim = find(size(x) ~= 1, 1);
        if isempty(dim)
            dim = 1;
        end
    end
    
    % Find the maximum value along the specified dimension
    m = max(x, [], dim);
    
    % Subtract the max, exponentiate, sum, and take the log
    y = log(sum(exp(x - m), dim));
    
    % Add the max back in
    y = y + m;
    
    % Handle cases where the result is -inf because all elements were -inf
    y(isinf(m)) = -inf;
end