function theta = poisson_init(Y, prior)
% POISSON_INIT Initializes parameters for a Poisson emission.
%   theta = poisson_init(Y, prior) samples an initial rate parameter 'lambda'
%   from the specified Gamma prior.
%
%   Inputs:
%     Y     : (Optional) A small subset of data to inform initialization.
%     prior : Structure for Gamma prior: a0 (shape), b0 (rate).
%
%   Output:
%     theta : Structure with field 'lambda' (rate parameter).

    if ~isempty(Y)
        ss = poisson_suffstats(Y, []);
        post = poisson_posterior(ss, prior);
        theta = poisson_sample(post);
    else
        % Sample directly from prior Gamma(a0, 1/b0) since b0 is a rate param
        lambda = gamrnd(prior.a0, 1/prior.b0);
        theta.lambda = lambda;
    end
end