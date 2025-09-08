function perplexity = ihmm_perplexity(Y_test, samples, opt)
% IHMM_PERPLEXITY Computes the perplexity on a test set (placeholder).
%   perplexity = ihmm_perplexity(Y_test, samples, opt)
%
%   Perplexity = exp(-1/N * sum(log p(y_i | model)))
%   where log p(y_i | model) is the log-likelihood of a test sequence,
%   averaged over the posterior samples.

    warning('ihmm_perplexity:Placeholder', 'This function is a placeholder and not fully implemented.');
    
    % 1. For each posterior sample, calculate the log-likelihood of the test set Y_test.
    %    This can be done using a modified `calc_loglik_current`.
    logliks_on_test = zeros(1, numel(samples.loglik));
    % for s = 1:num_samples
    %     model_s = get_model_from_sample(samples, s);
    %     logliks_on_test(s) = calc_loglik_current(Y_test, model_s);
    % end
    
    % 2. Average the log-likelihoods over the posterior.
    % avg_loglik = logsumexp(logliks_on_test) - log(numel(samples.loglik));
    
    % 3. Calculate perplexity.
    % N_total_obs = sum(cellfun(@(y) size(y,1), Y_test));
    % perplexity = exp(-1/N_total_obs * avg_loglik);

    perplexity = NaN;
end