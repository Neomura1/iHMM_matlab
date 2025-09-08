function theta = gauss_diag_init(Y, prior)
% GAUSS_DIAG_INIT Initializes parameters for a diagonal Gaussian emission.
%   theta = gauss_diag_init(Y, prior) samples initial parameters (mu, Sigma)
%   from the specified prior distribution. If data Y is provided, it can be
%   used to inform a more reasonable starting point (e.g., sample from a
%   posterior conditioned on a small data subset).
%
%   Inputs:
%     Y      : (Optional) A small subset of data, M x D, to inform initialization.
%     prior  : Structure specifying the Normal-Inverse-Gamma prior:
%              - mu0 (1xD): Prior mean for mu.
%              - k0 (scalar): Prior pseudo-count for mu.
%              - a0 (scalar): Prior shape for Inverse-Gamma on sigma^2.
%              - b0 (1xD): Prior rate/scale for Inverse-Gamma on sigma^2.
%
%   Output:
%     theta : A structure with fields 'mu' (1xD mean) and 'Sigma' (1xD diagonal variances).

    if ~isempty(Y)
        % If data is provided, use it to form a posterior and sample from it.
        % This provides a better starting point than just sampling from the prior.
        ss = gauss_diag_suffstats(Y, ones(size(Y,1),1));
        post = gauss_diag_posterior(ss, prior);
        theta = gauss_diag_sample(post);
    else
        % If no data, sample directly from the prior.
        D = numel(prior.mu0);
        
        % Sample variance sigma^2 for each dimension from Inverse-Gamma(a0, b0)
        % InvGamma(a,b) is equivalent to 1 / Gamma(a, 1/b)
        sigma_sq = 1 ./ gamrnd(prior.a0, 1 ./ prior.b0, [1, D]);
        
        % Sample mean mu from N(mu0, sigma^2/k0)
        mu = normrnd(prior.mu0, sqrt(sigma_sq / prior.k0));
        
        theta.mu = mu;
        theta.Sigma = sigma_sq; % Store variances, not std dev
    end
end