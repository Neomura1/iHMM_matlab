function ll = calc_loglik_current(Y, model, opt)
% CALC_LOGLIK_CURRENT Calculates the log-likelihood of the data given current params.
%   ll = calc_loglik_current(Y, model, opt) computes the marginal log-likelihood
%   log p(Y | model) using the forward algorithm.
%
%   Inputs:
%     Y     : Cell array of sequences, Y{j} is T_j x D.
%     model : The current model state, containing Pi, theta, beta, etc.
%     opt   : The options structure, needed for emission family info.
%
%   Output:
%     ll    : The total marginal log-likelihood of all sequences.
%
%   This function uses the standard Forward algorithm for HMMs.

    ll = 0; % Initialize total log-likelihood
    
    if model.K_active == 0
        ll = -inf;
        return; % If there are no states, likelihood is zero (loglik -inf)
    end
    
    % *** FIX: Added 'opt' to function signature to get emission family ***
    emission_loglik_func = str2func([opt.emission.family '_loglik']);
    K = model.K_active;

    % Get initial state probabilities. In the HDP-HMM, this is often
    % taken as the base measure beta.
    log_init_probs = log(model.beta);
    % Ensure it's normalized and correct size
    if numel(log_init_probs) > K
        log_init_probs = log_init_probs(1:K);
    elseif numel(log_init_probs) < K
        log_init_probs = [log_init_probs, -inf(1, K - numel(log_init_probs))];
    end
    log_init_probs = log_init_probs - logsumexp(log_init_probs);

    log_trans_mat = log(model.Pi);
    
    % Iterate over each sequence
    for j = 1:numel(Y)
        T = size(Y{j}, 1);
        if T == 0
            continue;
        end
        
        % 1. Compute emission log-likelihoods for the entire sequence
        log_emiss = zeros(T, K);
        for k = 1:K
            log_emiss(:, k) = emission_loglik_func(Y{j}, model.theta{k});
        end
        
        % 2. Run the Forward algorithm in log-space
        log_alpha = zeros(T, K);
        
        % Initialization (t=1)
        log_alpha(1, :) = log_init_probs + log_emiss(1, :);
        
        % Recursion (t=2 to T)
        for t = 2:T
            for k = 1:K
                log_alpha(t, k) = logsumexp(log_alpha(t-1, :) + log_trans_mat(:, k)') + log_emiss(t, k);
            end
        end
        
        % 3. Termination
        % The log-likelihood of the sequence is the sum of probabilities
        % of all possible final states.
        ll_j = logsumexp(log_alpha(T, :));
        
        % Add to total log-likelihood
        ll = ll + ll_j;
    end
end