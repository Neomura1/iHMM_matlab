function post = gauss_diag_posterior(SS, prior)
% GAUSS_DIAG_POSTERIOR Updates Normal-Inverse-Gamma posterior hyperparameters.
%   post = gauss_diag_posterior(SS, prior) computes the parameters of the
%   posterior NIX distribution given the sufficient statistics 'SS' and
%   the prior NIX parameters.
%
%   Inputs:
%     SS    : Sufficient statistics (N, sum_x, sum_x_sq).
%     prior : Prior hyperparameters (mu0, k0, a0, b0).
%
%   Output:
%     post  : Posterior hyperparameters (mu_n, k_n, a_n, b_n).

    if SS.N == 0
        % If no data, posterior equals prior but using posterior field names
        post.mu_n = prior.mu0;
        post.k_n = prior.k0;
        post.a_n = prior.a0;
        post.b_n = prior.b0;
        return;
    end

    
    % Unpack prior
    mu0 = prior.mu0;
    k0 = prior.k0;
    a0 = prior.a0;
    b0 = prior.b0;
    
    % Unpack sufficient statistics
    N = SS.N;
    sum_x = SS.sum_x;
    sum_x_sq = SS.sum_x_sq;
    
    x_bar = sum_x / N; % Sample mean
    
    % Update parameters of the NIX posterior
    post.k_n = k0 + N;
    post.mu_n = (k0 * mu0 + sum_x) / (k0 + N);
    post.a_n = a0 + N / 2;
    post.b_n = b0 + 0.5 * (sum_x_sq - N * (x_bar.^2)) ... % Sum of squared deviations from sample mea
               + (k0 * N * (x_bar - mu0).^2) / (2 * (k0 + N));
end