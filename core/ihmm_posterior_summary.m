function summary = ihmm_posterior_summary(samples, opt)
% IHMM_POSTERIOR_SUMMARY Summarizes the posterior samples from iHMM MCMC.
%   summary = ihmm_posterior_summary(samples, opt) computes various
%   posterior statistics from the collected MCMC samples, providing a
%   concise representation of the learned iHMM model.
%
%   Inputs:
%     samples : Structure containing collected MCMC samples (from ihmm_mainloop).
%               Fields: z, beta, alpha, gamma, kappa, Pi, theta, loglik, K_active.
%     opt     : Options structure (e.g., for emission family, confidence intervals).
%
%   Output:
%     summary : Structure containing summarized posterior statistics:
%               - K_active_dist: Distribution/statistics of active state counts.
%               - alpha_mean, gamma_mean, kappa_mean: Mean of hyper-parameters.
%               - Pi_mean: Posterior mean of the transition matrix (aligned/relabelled).
%               - Pi_self_loop_rates: Posterior mean of self-loop probabilities.
%               - theta_mean: Posterior mean of emission parameters for each state.
%               - z_decoded: MAP or expected state sequence for each input sequence.
%               - state_duration_stats: Statistics of state durations.
%               - loglik_mean: Mean log-likelihood.
%               - relabeling_info: Details if state relabeling was applied.
%
%   Note: State relabeling (using relabel_states) is often crucial for iHMMs
%   due to label switching, to make posterior summaries meaningful.
%
%   See also: relabel_states, compute_state_durations, map_decode_from_samples.

    if opt.verbose
        fprintf('Summarizing iHMM posterior samples...\n');
    end

    num_samples = numel(samples.alpha);
    if num_samples == 0
        warning('ihmm_posterior_summary:NoSamples', 'No samples provided for summarization.');
        summary = struct(); % Return empty struct
        return;
    end

    % 1. Hyper-parameter summary
    summary.alpha_mean = mean(samples.alpha);
    summary.gamma_mean = mean(samples.gamma);
    if opt.sticky
        summary.kappa_mean = mean(samples.kappa);
    else
        summary.kappa_mean = 0;
    end
    summary.loglik_mean = mean(samples.loglik);

    % 2. Active state count distribution
    summary.K_active_dist.values = samples.K_active;
    summary.K_active_dist.mean = mean(samples.K_active);
    summary.K_active_dist.std = std(samples.K_active);
    summary.K_active_dist.min = min(samples.K_active);
    summary.K_active_dist.max = max(samples.K_active);
    % You might want to add a histogram or more detailed distribution here

    % 3. State relabeling (Crucial for HMMs/iHMMs to make sense of posterior Pi/theta)
    % This is a complex step as K can vary. A common approach is to pick a reference
    % sample (e.g., the one with highest K_active or log-likelihood) and align others.
    % For iHMMs, relabeling across varying K is even more challenging.
    % A simpler approach for iHMM is often to look at pair-wise co-occurrence
    % or to use a fixed reference (if you have one) and then align.
    % The `relabel_states` function needs to handle variable K.
    
    % For now, let's assume `relabel_states` provides a way to align states.
    % This will involve aligning z, Pi, and theta.
    % The `relabel_states` utility will need to be robust to varying K.
    
    % Placeholder for relabeling. The actual implementation in `relabel_states`
    % will be non-trivial for variable K. For a first pass, we might skip
    % global relabeling for Pi/theta if K varies too much, and instead
    % focus on sequence-level summaries or co-occurrence.
    
    % Let's pick a reference sample - e.g., the sample with the median number of active states.
    % Find median K and then find the sample closest to that K.
    unique_K = unique(samples.K_active);
    if isempty(unique_K)
        median_K = 0; % No states found
    else
        median_K = median(unique_K);
    end
    
    [~, ref_sample_idx] = min(abs(samples.K_active - median_K));
    
    relabeling_applied = false;
    aligned_z_samples = samples.z; % Default to no relabeling
    aligned_Pi_samples = samples.Pi;
    aligned_theta_samples = samples.theta;
    
    % If K is constant across samples, relabeling is more straightforward.
    % If K varies, relabeling is hard; often summaries are done conditional on K,
    % or by focusing on properties that are invariant to label switching.
    % For simplicity in this placeholder, we will assume `relabel_states`
    % can align.
    
    % if `relabel_states` is implemented to handle variable K and return aligned samples:
    % [aligned_z_samples, aligned_Pi_samples, aligned_theta_samples, relabeling_map] = ...
    %    relabel_states(samples.z, samples.Pi, samples.theta, ref_sample_idx, opt);
    % relabeling_applied = true;
    % summary.relabeling_info.reference_sample = ref_sample_idx;
    % summary.relabeling_info.map = relabeling_map; % Store the permutation maps

    if ~relabeling_applied && numel(unique_K) > 1 && opt.verbose
         warning('ihmm_posterior_summary:NoRelabeling', ...
             'State relabeling for Pi/theta not applied due to varying K. Posterior means might be meaningless without it.');
    end


    % 4. Posterior mean of Transition Matrix (Pi)
    % This is tricky if K varies between samples. We can only average Pi
    % if we have a consistent way to align or map states.
    % For a simple summary, we might need to fix K or use a 'max K' approach
    % and pad smaller Pi matrices with zeros.
    
    % A more robust approach for varying K: calculate aggregated transition counts
    % and then form a 'posterior mean' transition matrix on a fixed, large enough
    % state space, or simply average Pi for samples where K is similar.
    
    max_K_overall = max(samples.K_active);
    sum_Pi = zeros(max_K_overall, max_K_overall);
    num_averaged_Pi = 0;

    for i = 1:num_samples
        current_K = samples.K_active(i);
        current_Pi = samples.Pi{i};
        
        % Pad current_Pi to max_K_overall if K is smaller
        padded_Pi = zeros(max_K_overall, max_K_overall);
        padded_Pi(1:current_K, 1:current_K) = current_Pi;
        
        sum_Pi = sum_Pi + padded_Pi;
        num_averaged_Pi = num_averaged_Pi + 1;
    end
    
    if num_averaged_Pi > 0
        summary.Pi_mean = sum_Pi / num_averaged_Pi;
        % Calculate self-loop rates from Pi_mean
        summary.Pi_self_loop_rates = diag(summary.Pi_mean);
    else
        summary.Pi_mean = [];
        summary.Pi_self_loop_rates = [];
    end


    % 5. Posterior mean of Emission Parameters (theta)
    % Similar to Pi, this requires careful handling of varying K and relabeling.
    % Let's create a cell array of structs for theta, one for each potential state
    % up to max_K_overall. Then average each parameter.
    
    % This is highly dependent on the emission family. We need a way to
    % "add" or "average" theta parameters. This might be challenging if
    % theta contains complex structures or non-scalar parameters.
    
    emission_fam_info = get_emission_family_info(opt.emission.family); % Helper function needed
    
    % A placeholder for theta mean:
    summary.theta_mean = cell(1, max_K_overall);
    counts_for_theta = zeros(1, max_K_overall); % How many samples contributed to this state's theta
    
    for i = 1:num_samples
        current_K = samples.K_active(i);
        current_theta = samples.theta{i}; % This is already pruned and aligned with current active states
        
        % For each state in current_theta, add it to the corresponding slot
        % (assuming alignment or that indices 1..K_active are meaningful).
        for k = 1:current_K
            % This is a very simplistic average assuming parameters are directly summable.
            % A proper implementation would need `emission_average_params` utility.
            if isempty(summary.theta_mean{k})
                summary.theta_mean{k} = current_theta{k};
            else
                % Accumulate parameters for averaging. This needs a family-specific method.
                % e.g., for Gauss_diag, mu sums, Sigma sums (or sum of 1/Sigma for precision average)
                % For now, a very naive accumulation - needs specific implementation.
                % Example: summary.theta_mean{k}.mu = summary.theta_mean{k}.mu + current_theta{k}.mu;
                % This requires careful design of emission parameter structs.
                if isfield(current_theta{k}, 'mu') && isfield(summary.theta_mean{k}, 'mu')
                    summary.theta_mean{k}.mu = summary.theta_mean{k}.mu + current_theta{k}.mu;
                end
                % ... repeat for other parameters like Sigma, lambda, etc.
            end
            counts_for_theta(k) = counts_for_theta(k) + 1;
        end
    end
    
    % Final division for average
    for k = 1:max_K_overall
        if counts_for_theta(k) > 0
            if isfield(summary.theta_mean{k}, 'mu')
                summary.theta_mean{k}.mu = summary.theta_mean{k}.mu / counts_for_theta(k);
            end
            % ... repeat for other parameters
        else
            summary.theta_mean{k} = []; % No samples for this state
        end
    end


    % 6. Decoded state sequences (MAP or Viterbi on posterior mean)
    % We need to use `map_decode_from_samples` or `ihmm_predict_sequence` with aggregated parameters.
    % For MAP decoding, we need the actual sequence of z samples.
    % This is often done by finding the most frequent state for each time point
    % across all samples. This might yield "fractional" states or states that
    % aren't part of a valid HMM path.
    % A more robust way is to run Viterbi on the `summary.Pi_mean` and `summary.theta_mean`.
    
    % Let's provide a "posterior mode" z for each sequence (most common state at each time point).
    % This requires the `relabel_states` function to be effective if label switching is present.
    summary.z_decoded = cell(1, numel(samples.z{1})); % Assuming all samples have same number of sequences
    
    % The `relabel_states` utility will be crucial here for multi-sample MAP decoding.
    % Without relabeling, just taking mode can be problematic.
    % For simplicity, let's just use the z from the reference sample for now if not relabeled.
    if ~relabeling_applied
        % This is a very weak "decoding" but better than nothing without relabeling.
        summary.z_decoded = samples.z{ref_sample_idx}; 
        if opt.verbose
            fprintf('Warning: z_decoded is from a single reference sample due to lack of relabeling.\n');
        end
    else
        % If `relabel_states` output `aligned_z_samples`:
        % For each sequence j, for each time point t, find the mode of aligned_z_samples{i}{j}(t)
        for j = 1:numel(aligned_z_samples{1}) % For each sequence
            T_j = numel(aligned_z_samples{1}{j});
            z_j_all_samples = zeros(T_j, num_samples);
            for i = 1:num_samples
                z_j_all_samples(:, i) = aligned_z_samples{i}{j};
            end
            % Compute mode for each time point
            summary.z_decoded{j} = mode(z_j_all_samples, 2);
        end
    end


    % 7. State duration statistics
    % Based on the decoded z_sequences (or individual samples, then averaged).
    summary.state_duration_stats = compute_state_durations(summary.z_decoded, max_K_overall);

    if opt.verbose
        fprintf('Posterior summarization complete. Mean active states: %.2f\n', summary.K_active_dist.mean);
    end

end


% Helper function to get emission family info (stub)
% In a real project, this might be a struct returned by `emissions/emissions_info.m`
function info = get_emission_family_info(family_name)
    info = struct();
    if strcmp(family_name, 'gauss_diag')
        info.parameters = {'mu', 'Sigma'}; % Example parameters
        info.type = 'continuous';
    elseif strcmp(family_name, 'poisson')
        info.parameters = {'lambda'};
        info.type = 'count';
    end
    % Add more families as needed
end