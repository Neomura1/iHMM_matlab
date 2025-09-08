function pred = ihmm_predict_sequence(Ynew, samples, opt)
% IHMM_PREDICT_SEQUENCE Predicts future observations or state sequences for new data.
%   pred = ihmm_predict_sequence(Ynew, samples, opt) uses the collected
%   posterior samples from an iHMM to make predictions for new, unseen
%   sequences or to perform one-step/multi-step ahead prediction.
%
%   Inputs:
%     Ynew    : Cell array of new sequences, Ynew{j} is T_j x D.
%               Can be partially observed (e.g., last few time points missing for prediction).
%               If empty, it implies multi-step-ahead prediction from a learned state.
%     samples : Structure containing collected MCMC samples (from ihmm_mainloop).
%               Fields: z, beta, alpha, gamma, kappa, Pi, theta, loglik, K_active.
%     opt     : Options structure, including:
%               - emission.family: The emission distribution family.
%               - n_pred_steps: Number of steps to predict into the future (if Ynew is partial/empty).
%               - prediction_method: 'posterior_mean_model' (Viterbi/FFBS on avg params)
%                                    'average_individual_predictions' (avg over samples)
%               - num_decode_samples: How many samples to use for averaging/decoding.
%
%   Output:
%     pred : Structure containing prediction results:
%            - z_decoded: The most likely state sequence for Ynew.
%            - Y_predicted: Predicted observations (e.g., mean/median) for future steps.
%            - loglik_new: Log-likelihood of new data under the learned model.
%            - full_posterior_preds: (Optional) If 'average_individual_predictions',
%                                    the full set of predictions from each sample.
%
%   Prediction can be done by averaging predictions from individual samples,
%   or by first averaging the model parameters (Pi, theta) and then using
%   Viterbi/FFBS on this 'posterior mean model'. The latter is often simpler
%   but might lose uncertainty.
%
%   See also: ihmm_posterior_summary, ffbs_slice_sample_z, emissions/<fam>_loglik.m

    if opt.verbose
        fprintf('Starting iHMM sequence prediction...\n');
    end

    num_samples = numel(samples.alpha);
    if num_samples == 0
        error('ihmm_predict_sequence:NoSamples', 'No samples provided for prediction.');
    end

    % Get emission family functions
    emission_loglik_func = str2func([opt.emission.family '_loglik']);
    emission_sample_func = str2func([opt.emission.family '_sample']); % For generating future observations

    % Pre-allocate prediction results
    pred = struct();
    pred.z_decoded = cell(1, numel(Ynew)); % Decoded state sequence for each Ynew
    pred.Y_predicted = cell(1, numel(Ynew)); % Predicted future observations
    pred.loglik_new = zeros(1, numel(Ynew)); % Log-likelihood of Ynew

    % Determine which samples to use for prediction (e.g., last N, or thinned)
    num_decode_samples = min(opt.num_decode_samples, num_samples);
    sample_indices = randperm(num_samples, num_decode_samples); % Randomly select a subset

    % --- Prediction Strategy: Posterior Mean Model vs. Averaging Individual Predictions ---
    if strcmp(opt.prediction_method, 'posterior_mean_model')
        if opt.verbose
            fprintf('Prediction using a posterior mean model (averaging parameters first).\n');
        end
        % 1. Create a "posterior mean" model from samples
        % This involves averaging Pi and theta. This needs careful relabeling.
        % For simplicity, we'll re-use logic from ihmm_posterior_summary for averaging.
        % (Warning: this might not be robust without proper relabeling in summary)
        temp_summary = ihmm_posterior_summary(samples, opt); % Use the summary function
        
        if isempty(temp_summary.Pi_mean) || isempty(temp_summary.theta_mean)
            error('ihmm_predict_sequence:NoMeanModel', ...
                  'Could not create a meaningful posterior mean model. Check samples or relabeling.');
        end
        
        % Extract relevant components for the mean model
        mean_model.Pi = temp_summary.Pi_mean;
        mean_model.theta = temp_summary.theta_mean; % This will be a cell array of structs
        mean_model.K_active = numel(mean_model.theta); % Max K from samples
        
        % For each new sequence Ynew{j}
        for j = 1:numel(Ynew)
            current_Y_seq = Ynew{j};
            T_j = size(current_Y_seq, 1);
            
            % Compute log-likelihoods for emission
            LL = zeros(T_j, mean_model.K_active);
            active_theta_list = cell(1,mean_model.K_active);
            for k = 1:mean_model.K_active
                if ~isempty(mean_model.theta{k}) % Check if state k has mean parameters
                    active_theta_list{k} = mean_model.theta{k};
                    LL(:, k) = emission_loglik_func(current_Y_seq, mean_model.theta{k});
                else
                    LL(:, k) = -inf; % State is inactive/unobserved
                end
            end
            
            % FFBS (Forward-Backward-Forward Sampling) or Viterbi to decode z
            % For prediction, we usually want MAP (Viterbi) or samples from posterior p(z|Y_new, model)
            % Let's use FFBS to get a sample of z, or Viterbi to get the most likely path.
            % Here we'll use FFBS for a sampled path (if opt.sampler is DA, this is more consistent)
            % or Viterbi for the most likely path if prediction_method implies deterministic.
            
            % To use Viterbi, we need a separate function. For simplicity here,
            % let's outline the FFBS logic (which could be ffbs_slice_sample_z without slice constraint).
            % A dedicated Viterbi implementation would be in utils/.
            
            % Placeholder for Viterbi decoding for the 'mean model'
            % [decoded_z, loglik_seq] = viterbi_decode(LL, mean_model.Pi, initial_state_probs);
            % Need initial state probabilities. For iHMM, often assumed uniform or derived from Pi.
            % Let's use the first row of Pi as a proxy or average from samples.
            initial_state_probs = mean_model.Pi(1,:); % Simple assumption. More robust: avg pi_0 over samples.
            
            [pred.z_decoded{j}, pred.loglik_new(j)] = viterbi_decode_log(LL, log(mean_model.Pi), log(initial_state_probs));
            
            % Multi-step-ahead prediction for Y_predicted (if requested)
            if T_j < size(Ynew{j},1) + opt.n_pred_steps % If some future steps are to be predicted
                last_decoded_state = pred.z_decoded{j}(T_j);
                predicted_Y_steps = zeros(opt.n_pred_steps, size(Ynew{j}, 2));
                
                for s = 1:opt.n_pred_steps
                    % Predict next state based on transition from last_decoded_state
                    next_state_probs = mean_model.Pi(last_decoded_state, :);
                    next_state = sample_discrete(next_state_probs);
                    
                    % Sample observation from next_state's emission distribution
                    predicted_Y_steps(s, :) = emission_sample_func(active_theta_list{next_state}, opt);
                    
                    last_decoded_state = next_state; % Update for next step
                end
                pred.Y_predicted{j} = predicted_Y_steps;
            end
        end

    elseif strcmp(opt.prediction_method, 'average_individual_predictions')
        if opt.verbose
            fprintf('Prediction by averaging individual predictions from %d samples.\n', num_decode_samples);
        end
        % 2. Average predictions from individual samples
        % This is more computationally intensive but captures more uncertainty.
        
        all_Y_predictions = cell(num_decode_samples, numel(Ynew));
        all_z_predictions = cell(num_decode_samples, numel(Ynew));
        all_logliks = zeros(num_decode_samples, numel(Ynew));

        for s_idx = 1:num_decode_samples
            sample_iter = sample_indices(s_idx); % Get the index of the chosen sample
            current_model = struct();
            current_model.z = samples.z{sample_iter};
            current_model.beta = samples.beta{sample_iter};
            current_model.alpha = samples.alpha(sample_iter);
            current_model.gamma = samples.gamma(sample_iter);
            current_model.kappa = samples.kappa(sample_iter);
            current_model.Pi = samples.Pi{sample_iter};
            current_model.theta = samples.theta{sample_iter};
            current_model.K_active = samples.K_active(sample_iter);

            for j = 1:numel(Ynew)
                current_Y_seq = Ynew{j};
                T_j = size(current_Y_seq, 1);

                % Compute log-likelihoods for emission
                LL = zeros(T_j, current_model.K_active);
                for k = 1:current_model.K_active
                    LL(:, k) = emission_loglik_func(current_Y_seq, current_model.theta{k});
                end
                
                % Assume uniform initial state probabilities for each sample's K
                initial_state_probs = ones(1, current_model.K_active) / current_model.K_active; 
                
                % Decode z for current sample and sequence (Viterbi or FFBS)
                % [decoded_z_s_j, loglik_s_j] = viterbi_decode(LL, current_model.Pi, initial_state_probs);
                [decoded_z_s_j, loglik_s_j] = viterbi_decode_log(LL, log(current_model.Pi), log(initial_state_probs));

                all_z_predictions{s_idx, j} = decoded_z_s_j;
                all_logliks(s_idx, j) = loglik_s_j;

                % Multi-step-ahead prediction for Y_predicted
                if opt.n_pred_steps > 0
                    last_decoded_state = decoded_z_s_j(T_j);
                    predicted_Y_steps = zeros(opt.n_pred_steps, size(Ynew{j}, 2));

                    for s = 1:opt.n_pred_steps
                        % Predict next state based on transition from last_decoded_state
                        next_state_probs = current_model.Pi(last_decoded_state, :);
                        next_state = sample_discrete(next_state_probs);

                        % Sample observation from next_state's emission distribution
                        predicted_Y_steps(s, :) = emission_sample_func(current_model.theta{next_state}, opt);
                        
                        last_decoded_state = next_state;
                    end
                    all_Y_predictions{s_idx, j} = predicted_Y_steps;
                end
            end
        end

        % Average/Aggregate results from individual predictions
        for j = 1:numel(Ynew)
            % For z_decoded: take mode across samples (if relabeled) or just use one.
            % Without relabeling, mode will be messy. A simpler way is to just take one sample's z.
            % If relabeling was done on Y_train, it's hard to port to Y_new.
            % So for now, simply average the log-likelihood and take one z sample.
            
            % To truly average z, one would need to relabel each `all_z_predictions{s_idx, j}`
            % to a common reference for each sequence j, then take mode.
            % This is beyond the scope of a direct `ihmm_predict_sequence` without a robust
            % `relabel_states` that works for new sequences.
            
            % Simplistic z_decoded: just take the one from the first sample, or highest log-lik.
            [~, best_sample_for_z] = max(all_logliks(:,j));
            pred.z_decoded{j} = all_z_predictions{best_sample_for_z, j};

            pred.loglik_new(j) = logsumexp(all_logliks(:,j)) - log(num_decode_samples); % Log-average of likelihoods
            
            if opt.n_pred_steps > 0
                % For Y_predicted: average the observations. This assumes continuous data.
                % For discrete data, might take mode.
                % Aggregate all predicted observations for current sequence j
                aggregated_Y_pred = zeros(opt.n_pred_steps, size(Ynew{j}, 2));
                for s_idx = 1:num_decode_samples
                    aggregated_Y_pred = aggregated_Y_pred + all_Y_predictions{s_idx, j};
                end
                pred.Y_predicted{j} = aggregated_Y_pred / num_decode_samples;
            end
        end
        pred.full_posterior_preds.Y = all_Y_predictions; % Optionally store full set
        pred.full_posterior_preds.z = all_z_predictions;
        pred.full_posterior_preds.loglik = all_logliks;

    else
        error('ihmm_predict_sequence:InvalidPredictionMethod', 'Unknown prediction method: %s', opt.prediction_method);
    end

    if opt.verbose
        fprintf('iHMM sequence prediction complete.\n');
    end

end

% --- Helper function: Viterbi decoding (Log-space stable) ---
% This function would typically be in `utils/`
function [path, max_loglik] = viterbi_decode_log(log_emission_likelihoods, log_transition_matrix, log_initial_state_probs)
% VITERBI_DECODE_LOG Performs Viterbi algorithm in log-space for numerical stability.
%   [path, max_loglik] = viterbi_decode_log(log_emission_likelihoods, log_transition_matrix, log_initial_state_probs)
%
%   Inputs:
%     log_emission_likelihoods (T x K): log(p(y_t | z_t = k))
%     log_transition_matrix (K x K): log(p(z_t | z_{t-1}))
%     log_initial_state_probs (1 x K): log(p(z_1))
%
%   Outputs:
%     path (T x 1): The most likely state sequence.
%     max_loglik (scalar): Log-likelihood of the most likely path.

    [T, K] = size(log_emission_likelihoods);

    delta = zeros(T, K);     % max log-likelihood path up to time t for state k
    psi = zeros(T, K);       % back-pointer to reconstruct path

    % Initialization (t=1)
    delta(1, :) = log_initial_state_probs + log_emission_likelihoods(1, :);

    % Forward Pass (t=2 to T)
    for t = 2:T
        for k = 1:K
            [max_val, max_idx] = max(delta(t-1, :) + log_transition_matrix(:, k)');
            delta(t, k) = max_val + log_emission_likelihoods(t, k);
            psi(t, k) = max_idx;
        end
    end

    % Termination (T)
    [max_loglik, last_state] = max(delta(T, :));
    path = zeros(T, 1);
    path(T) = last_state;

    % Backtrack (t=T-1 down to 1)
    for t = T-1:-1:1
        path(t) = psi(t+1, path(t+1));
    end
end