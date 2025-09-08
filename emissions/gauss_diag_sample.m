function theta = gauss_diag_sample(post)
% GAUSS_DIAG_SAMPLE Samples parameters from the NIX posterior.
%   theta = gauss_diag_sample(post) draws a sample (mu, Sigma) from the
%   Normal-Inverse-Gamma posterior distribution defined by 'post' hyperparameters.
%
%   Input:
%     post : Posterior hyperparameters (mu_n, k_n, a_n, b_n).
%
%   Output:
%     theta : A structure with a sample of 'mu' and 'Sigma'.

    % Unpack posterior parameters
    mu_n = post.mu_n;
    k_n = post.k_n;
    a_n = post.a_n;
    b_n = post.b_n;
    
    D = numel(mu_n);
    
    % 1. Sample variance sigma^2 from Inverse-Gamma(a_n, b_n) for each dimension
    sigma_sq = 1 ./ gamrnd(a_n, 1 ./ b_n, [1, D]);
    
    % 2. Sample mean mu from N(mu_n, sigma^2 / k_n)
    mu = normrnd(mu_n, sqrt(sigma_sq / k_n));
    
    theta.mu = mu;
    theta.Sigma = sigma_sq;
end