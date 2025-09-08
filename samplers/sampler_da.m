function model = sampler_da(Y, model, opt)
% SAMPLER_DA Direct-Assignment Gibbs sampler for iHMM states.
%   model = sampler_da(Y, model, opt) performs one sweep of Gibbs sampling
%   for the state sequences 'z' using the Direct-Assignment method. This
%   sampler integrates out the transition probabilities 'Pi' and directly
%   samples each z_t based on its conditional posterior.
%
%   In this sampler, we iterate through each time step of each sequence,
%   resampling the state assignment z_t given the rest of the model state.
%
%   Inputs:
%     Y     : Cell array of sequences, Y{j} is T_j x D.
%     model : Current iHMM model structure. Must contain fields:
%             - z: Current state sequences.
%             - counts: CRF customer counts (n_jk).
%             - alpha, kappa, beta: Current hyper-parameters.
%             - theta: Emission parameters for each state.
%             - K_active: Number of active states.
%     opt   : Options structure.
%
%   Outputs:
%     model : Updated model structure with new state sequences 'z' and
%             updated CRF counts 'counts'.
%
%   The posterior for z_t=k depends on two parts:
%   1. Transition dynamics (from CRF counts): p(z_t=k | z_{t-1}, z_{t+1}, other z's)
%   2. Emission likelihood: p(y_t | theta_k)
%
%   This implementation also handles the creation of new states when an
%   observation is assigned to a previously unused (auxiliary) state.
%
%   See also: ihmm_mainloop, ffbs_slice_sample_z (for comparison).

    emission_loglik_func = str2func([opt.emission.family '_loglik']);
    emission_init_func = str2func([opt.emission.family '_init']);

    num_sequences = numel(Y);
    
    % Iterate over each sequence
    for j = 1:num_sequences
        T = size(Y{j}, 1);
        z_current_seq = model.z{j};

        % Iterate over each time step t
        for t = 1:T
            % --- 1. Decrement counts for z_t ---
            % Before resampling z_t, we remove its contribution from the CRF counts.
            
            old_k = z_current_seq(t); % The state being removed
            
            % Define k_minus_1 and k_plus_1 based on the current time step t
            if t > 1; k_minus_1 = z_current_seq(t-1); end
            if t < T; k_plus_1 = z_current_seq(t+1); end
            
            if t == 1
                if T > 1
                    model.counts(old_k, k_plus_1) = model.counts(old_k, k_plus_1) - 1;
                end
            elseif t == T
                model.counts(k_minus_1, old_k) = model.counts(k_minus_1, old_k) - 1;
            else % t is in the middle
                model.counts(k_minus_1, old_k) = model.counts(k_minus_1, old_k) - 1;
                model.counts(old_k, k_plus_1) = model.counts(old_k, k_plus_1) - 1;
            end

            % --- 2. Calculate posterior probabilities for resampling z_t ---
            K = model.K_active; % Current number of active states
            
            % Pre-calculate emission likelihoods for the current observation y_t
            log_emission_probs = zeros(1, K);
            for k = 1:K
                log_emission_probs(k) = emission_loglik_func(Y{j}(t,:), model.theta{k});
            end
            
            % Calculate log transition probabilities (log p(z_t=k | z_{-t}))
            log_trans_probs = zeros(1, K);
            
            for k = 1:K
                % Probability of transitioning TO state k from the previous state
                log_prob_from_prev = -inf;
                if t > 1
                    sticky_term = model.kappa * (k == k_minus_1);
                    term = model.counts(k_minus_1, k) + model.alpha * model.beta(k) + sticky_term;
                    if term > 0; log_prob_from_prev = log(term); end
                else
                    % For t=1, the probability is just the base measure beta_k
                    if model.beta(k) > 0; log_prob_from_prev = log(model.beta(k)); end
                end

                % Probability of transitioning FROM state k to the next state
                log_prob_to_next = -inf;
                if t < T
                    sticky_term = model.kappa * (k == k_plus_1);
                    n_from_k = sum(model.counts(k, :));
                    
                    % This special case adjustment must only be applied when k_minus_1 exists (i.e., t > 1)
                    if t > 1 
                        if k == k_minus_1
                            n_from_k = n_from_k - 1; 
                        end
                    end
                    
                    term1 = model.counts(k, k_plus_1) + model.alpha * model.beta(k_plus_1) + sticky_term;
                    term2 = n_from_k + model.alpha;

                    if term1 > 0 && term2 > 0
                        log_prob_to_next = log(term1) - log(term2);
                    end
                else
                    log_prob_to_next = 0; % No transition out from the last state
                end

                log_trans_probs(k) = log_prob_from_prev + log_prob_to_next;
            end
            
            % --- 3. Handle possibility of creating a NEW state ---
            theta_new = emission_init_func([], model.emission_prior);
            log_emission_prob_new = emission_loglik_func(Y{j}(t,:), theta_new);
            
            log_trans_prob_new = log(model.alpha); % Simplified
            
            % Combine all log probabilities
            log_posterior = [log_trans_probs + log_emission_probs, log_trans_prob_new + log_emission_prob_new];

            % *** FIX #1 (ROOT CAUSE): Add a robustness check for all -Inf cases ***
            if all(isinf(log_posterior) & log_posterior < 0)
                warning('sampler_da:AllStatesImpossible', 'All states have -Inf posterior probability at t=%d for seq %d. Assigning state uniformly.', t, j);
                num_choices = K + 1;
                log_posterior = -log(num_choices) * ones(1, num_choices);
            end

            % Normalize log-probabilities and then convert to real probabilities with exp()
            posterior_probs = exp(normalize_log(log_posterior));
            new_k = sample_discrete(posterior_probs);

            % --- 4. Update counts and model for the newly sampled state ---
            if new_k > K
                % A new state was created
                K = K + 1;
                model.K_active = K;
                
                % Expand model structures
                model.theta{K} = theta_new;
                model.counts(K, K) = 0;
                model.beta(K) = 0; % Will be resampled later
                model.active(K) = true;
            end
            
            % Update z_t
            z_current_seq(t) = new_k;
            
            % Increment counts with the new state
            if t == 1
                if T > 1
                    k_plus_1_new = z_current_seq(t+1);
                    model.counts(new_k, k_plus_1_new) = model.counts(new_k, k_plus_1_new) + 1;
                end
            elseif t == T
                k_minus_1_new = z_current_seq(t-1);
                model.counts(k_minus_1_new, new_k) = model.counts(k_minus_1_new, new_k) + 1;
            else
                k_minus_1_new = z_current_seq(t-1);
                k_plus_1_new = z_current_seq(t+1);
                model.counts(k_minus_1_new, new_k) = model.counts(k_minus_1_new, new_k) + 1;
                model.counts(new_k, k_plus_1_new) = model.counts(new_k, k_plus_1_new) + 1;
            end
        end % end loop over time t
        
        model.z{j} = z_current_seq;
        
    end % end loop over sequences j
end