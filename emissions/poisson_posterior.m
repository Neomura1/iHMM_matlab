function post = poisson_posterior(SS, prior)
% POISSON_POSTERIOR Updates Gamma posterior hyperparameters for Poisson.
%   post = poisson_posterior(SS, prior) computes the posterior Gamma
%   parameters for the rate 'lambda' of a Poisson distribution.
%
%   Inputs:
%     SS    : Sufficient statistics (N, sum_x).
%     prior : Prior Gamma hyperparameters (a0 shape, b0 rate).
%
%   Output:
%     post  : Posterior Gamma hyperparameters (a_n, b_n).

    if SS.N == 0
        % If no data, posterior equals prior but with posterior field names
        post.a_n = prior.a0;
        post.b_n = prior.b0;
        return;
    end
    
    post.a_n = prior.a0 + SS.sum_x;
    post.b_n = prior.b0 + SS.N;
end