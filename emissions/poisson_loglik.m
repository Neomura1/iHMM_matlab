function LL = poisson_loglik(Y, theta)
% POISSON_LOGLIK Computes log-likelihood for Poisson emission.
%   LL = poisson_loglik(Y, theta) calculates the log-likelihood of observations
%   in Y under a Poisson distribution with rate 'lambda'.
%
%   Inputs:
%     Y     : T x 1 vector of count observations.
%     theta : Structure with 'lambda' field.
%
%   Output:
%     LL    : T x 1 vector of log-likelihoods.
%   Note: This assumes Y is 1-dimensional. For D-dim Poisson, loop/repmat needed.
    
    lambda = theta.lambda;
    % log p(y | lambda) = y * log(lambda) - lambda - log(y!)
    LL = Y .* log(lambda) - lambda - gammaln(Y + 1);
end