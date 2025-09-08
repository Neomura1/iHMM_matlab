function model = sampler_beam(Y, model, opt)
% SAMPLER_BEAM Beam/Slice sampler for iHMM state sequences and parameters.
%   model = sampler_beam(Y, model, opt) performs one sweep of sampling
%   for the iHMM using a Beam or Slice sampling approach. This sampler does
%   not integrate out Pi, but instead samples it directly. It uses slice
%   variables to efficiently truncate the infinite state space.
%
%   This function orchestrates the following steps within one sweep:
%   1. Sample slice variables u_jt for transitions.
%   2. Determine the active set of states K* based on the slice.
%   3. Sample the full state sequences z using FFBS on the active set.
%   4. Resample the transition matrix Pi and global weights beta.
%   5. Resample emission parameters theta (handled in main loop).
%
%   Inputs:
%     Y     : Cell array of sequences, Y{j} is T_j x D.
%     model : Current iHMM model structure, must contain Pi, beta, etc.
%     opt   : Options structure.
%
%   Outputs:
%     model : Updated model structure.
%
%   See also: ffbs_slice_sample_z, sample_beta_sticks, resample_row_transitions.

    emission_loglik_func = str2func([opt.emission.family '_loglik']);
    num_sequences = numel(Y);

    % --- Step 1: Sample slice variables u_jt ---
    % For each transition z_{j,t-1} -> z_{j,t}, we sample a slice variable
    % u_jt ~ Uniform(0, Pi(z_{j,t-1}, z_{j,t})).
    % This defines the minimum "height" a transition probability needs to have
    % to be included in the active set for FFBS.
    
    slice_u = cell(1, num_sequences);
    for j = 1:num_sequences
        T = size(Y{j}, 1);
        slice_u{j} = zeros(T, 1);
        z_seq = model.z{j};
        
        % For t=1, slice is on the initial state probability Pi_0(z_1)
        % Assuming Pi_0 is drawn from beta
        if ~isempty(z_seq)
            slice_u{j}(1) = rand() * model.beta(z_seq(1));

            % For t > 1, slice is on the transition probability
            for t = 2:T
                from_k = z_seq(t-1);
                to_k = z_seq(t);
                slice_u{j}(t) = rand() * model.Pi(from_k, to_k);
            end
        end
    end

    % --- Step 2: Determine the active set of states K* ---
    % The active set consists of all states k such that for some row j,
    % Pi(j, k) > u_jt (for some t). This also requires considering beta_k for new states.
    % We need to find all k where beta_k > min(all u_j1) and for each row `from_k`,
    % all `to_k` where Pi(from_k, to_k) > min(u_jt for transitions from `from_k`).
    
    % `active_set_from_slice` utility computes this.
    % It checks which states' beta and Pi values "survive" the slice thresholds.
    % This can dynamically introduce new states if the stick-breaking process
    % generates a beta_k that is above the slice threshold.
    [active_set, model.beta] = active_set_from_slice(slice_u, model.beta, model.Pi, model.gamma, opt);
    
    % The model's active states and size might change here.
    K_active = numel(active_set);
    model.K_active = K_active;

    % Create a map from original state indices to new, dense active indices (1 to K_active)
    % This is important for FFBS which expects a dense transition matrix.
    state_map = zeros(1, max(active_set));
    state_map(active_set) = 1:K_active;

    % Build the truncated (active) transition matrix for FFBS
    active_Pi = model.Pi(active_set, active_set);
    active_beta = model.beta(active_set); % Active part of beta for initial state probs
    active_beta = active_beta / sum(active_beta); % Normalize for FFBS initial prob

    % --- Step 3: Sample state sequences z using FFBS ---
    % For each sequence, run Forward-Filtering Backward-Sampling on the active set.
    
    new_z = cell(1, num_sequences);
    for j = 1:num_sequences
        % Compute emission log-likelihoods for the active set of states
        T = size(Y{j}, 1);
        LL = zeros(T, K_active);
        for k_idx = 1:K_active
            original_k = active_set(k_idx);
            LL(:, k_idx) = emission_loglik_func(Y{j}, model.theta{original_k});
        end
        
        % Run FFBS constrained by the slice variables for that sequence
        % The `ffbs_slice_sample_z` needs the log-likelihoods, the active transition
        % matrix, the initial state probabilities (active_beta), and the slice `u`.
        % Note: FFBS needs to be adapted to handle the slice `u` constraint,
        % which means certain transitions are forbidden.
        
        % `ffbs_slice_sample_z` will return indices relative to the active set (1 to K_active).
        z_active_indices = ffbs_slice_sample_z(LL, active_Pi, active_beta, slice_u{j});
        
        % Map back to original state indices
        new_z{j} = active_set(z_active_indices)';
    end
    
    model.z = new_z;
    
    % --- Step 4: Update CRF counts from the new z ---
    % After resampling all z, update the customer counts needed for resampling Pi and beta.
    model.counts = crf_customer_counts(model.z);

    % --- Step 5: Resample Pi and beta (and hyperparams) ---
    % These steps are identical to the ones in the main loop and follow after
    % the DA sampler. The main loop will call them. Here, we've only updated z
    % and the counts. The Beam sampler's primary role is to propose a new `z`
    % under the slice-constrained infinite state space.
    
    % The main loop will then call:
    % - crf_table_counts
    % - sample_beta_sticks
    % - resample_row_transitions
    % - resample_hyperparams
    
    % So, the job of `sampler_beam` is done here. It has provided a new `z` and `counts`.

end