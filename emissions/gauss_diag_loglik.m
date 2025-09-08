function LL = gauss_diag_loglik(Y, theta)
% GAUSS_DIAG_LOGLIK Computes log-likelihood for diagonal Gaussian emission.
%   LL = gauss_diag_loglik(Y, theta) calculates the log-likelihood of each
%   observation in Y under a diagonal Gaussian distribution with parameters
%   (mu, Sigma) stored in theta.
%
%   Inputs:
%     Y     : T x D matrix of observations.
%     theta : A structure with fields 'mu' (1xD) and 'Sigma' (1xD, diagonal variances).
%
%   Output:
%     LL    : A T x 1 vector of log-likelihoods.

    [T, D] = size(Y);
    mu = theta.mu;
    sigma_sq = theta.Sigma;
    
    % Ensure mu and sigma_sq are row vectors for broadcasting
    if size(mu, 1) > 1, mu = mu'; end
    if size(sigma_sq, 1) > 1, sigma_sq = sigma_sq'; end

    % Log-likelihood of a multivariate Gaussian with diagonal covariance
    % log p(y) = -D/2*log(2*pi) - 1/2*sum(log(sigma_k^2)) - 1/2*sum((y_k-mu_k)^2 / sigma_k^2)
    
    % Component-wise calculation
    const = -0.5 * D * log(2*pi);
    log_det_term = -0.5 * sum(log(sigma_sq));
    
    % Mahalanobis distance squared, simplified for diagonal covariance
    diff = Y - repmat(mu, T, 1);
    mahal_dist_sq = sum((diff.^2) ./ repmat(sigma_sq, T, 1), 2);
    
    LL = const + log_det_term - 0.5 * mahal_dist_sq;
end