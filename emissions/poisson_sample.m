function theta = poisson_sample(post)
% POISSON_SAMPLE Samples parameter from the Gamma posterior.
%   theta = poisson_sample(post) draws a sample 'lambda' from the
%   Gamma posterior distribution.
%
%   Input:
%     post : Posterior Gamma hyperparameters (a_n, b_n).
%
%   Output:
%     theta: Structure with a sample of 'lambda'.

    % Sample from Gamma(a_n, 1/b_n) since b_n is a rate parameter
    lambda = gamrnd(post.a_n, 1/post.b_n);
    theta.lambda = lambda;
end