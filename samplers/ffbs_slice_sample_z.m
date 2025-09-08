function z = ffbs_slice_sample_z(loglik, trans, init, slice_u)
% FFBS_SLICE_SAMPLE_Z Forward-Filtering Backward-Sampling for z under slice constraints.
%   z = ffbs_slice_sample_z(loglik, trans, init, slice_u) samples a state
%   sequence 'z' from the posterior p(z | y, model) using the FFBS
%   algorithm, with the additional constraint that transitions must be
%   above the slice thresholds given in 'slice_u'.
%
%   Inputs:
%     loglik   : T x K matrix of log-likelihoods, log p(y_t | z_t = k).
%     trans    : K x K transition matrix (active set only).
%     init     : 1 x K vector of initial state probabilities (active set).
%     slice_u  : T x 1 vector of slice variables for the current sequence.
%
%   Output:
%     z        : T x 1 vector of sampled state sequence (indices are relative
%                to the active set, from 1 to K).
%
%   The algorithm works in log-space to maintain numerical stability.
%   The slice constraint is applied by setting the log-probability of any
%   "forbidden" transition to -inf.

    [T, K] = size(loglik);
    z = zeros(T, 1);

    if T == 0
        return; % Handle empty sequences
    end
    
    log_trans = log(trans);
    log_init = log(init);

    % --- Forward Filtering Pass ---
    % alpha(t, k) = log p(z_t = k, y_{1:t})
    alpha = zeros(T, K);

    % Initialization (t=1)
    % A state k is possible at t=1 only if init(k) > slice_u(1)
    valid_initial_states = (init > slice_u(1));
    if ~any(valid_initial_states)
        % This case is rare but can happen if slice_u is unexpectedly high
        % or beta values are tiny. We might need to sample from a uniform
        % over allowed states or default to a single state.
        % For now, let's pick one valid state uniformly if any, or error.
        warning('ffbs_slice_sample_z:NoValidInitialState', 'No initial state satisfies the slice constraint. Sampling may be ill-posed.');
        % As a fallback, let's use the max initial prob state.
        [~, fallback_state] = max(init);
        valid_initial_states(fallback_state) = true;
    end
    
    alpha(1, ~valid_initial_states) = -inf;
    alpha(1, valid_initial_states) = log_init(valid_initial_states) + loglik(1, valid_initial_states);

    % Forward recursion (t=2 to T)
    for t = 2:T
        % For each target state k at time t, we sum over source states j at t-1.
        % A transition j->k is possible only if trans(j,k) > slice_u(t).
        slice_threshold = slice_u(t);
        
        for k = 1:K
            % Get log probabilities from previous states
            log_probs_from_prev = alpha(t-1, :) + log_trans(:, k)';
            
            % Apply slice constraint: transitions below the threshold are forbidden
            invalid_transitions = (trans(:, k)' < slice_threshold);
            log_probs_from_prev(invalid_transitions) = -inf;
            
            % If all incoming transitions are invalid, this path is impossible.
            if all(isinf(log_probs_from_prev))
                alpha(t, k) = -inf;
            else
                % Sum probabilities in log-space and add emission likelihood
                alpha(t, k) = logsumexp(log_probs_from_prev) + loglik(t, k);
            end
        end
    end

    % --- Backward Sampling Pass ---
    % Sample z_T from the final alpha distribution
    log_prob_zT = alpha(T, :);
    if all(isinf(log_prob_zT))
        % If the entire sequence is impossible under the slice, something is wrong.
        % This could happen if a sequence is very long and probabilities underflow
        % even in log-space, or if slice constraints are too tight.
        % We sample uniformly from all states as a robust fallback.
        warning('ffbs_slice_sample_z:PathImpossible', 'Log-likelihood of the entire sequence is -inf. Sampling uniformly at T.');
        log_prob_zT = zeros(1, K); % Uniform probability
    end
    
    post_zT = normalize_log(log_prob_zT);
    z(T) = sample_discrete(exp(post_zT));

    % Backward recursion (t=T-1 down to 1)
    for t = T-1:-1:1
        k_next = z(t+1); % The state we are transitioning TO
        slice_threshold = slice_u(t+1);
        
        % Calculate log posterior for z_t, given z_{t+1}
        % log p(z_t = j | z_{t+1}=k_next, y_{1:t}) 
        %   \propto log p(z_t=j, y_{1:t}) + log p(z_{t+1}=k_next | z_t=j)
        %   \propto alpha(t, j) + log_trans(j, k_next)
        
        log_prob_zt = alpha(t, :) + log_trans(:, k_next)';
        
        % Apply slice constraint: transition must be valid
        invalid_transitions = (trans(:, k_next)' < slice_threshold);
        log_prob_zt(invalid_transitions) = -inf;
        
        if all(isinf(log_prob_zt))
           warning('ffbs_slice_sample_z:NoValidBackwardPath', 'No valid backward path at t=%d. Sampling uniformly.', t);
           log_prob_zt = zeros(1,K);
        end

        post_zt = normalize_log(log_prob_zt);
        z(t) = sample_discrete(exp(post_zt));
    end
end