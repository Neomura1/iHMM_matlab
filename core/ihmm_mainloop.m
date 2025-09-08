function [samples, model, info] = ihmm_mainloop(Y, model, opt)
% IHMM_MAINLOOP Main MCMC sampling loop for iHMM/Sticky-HDP-HMM.
%   [samples, model, info] = ihmm_mainloop(Y, model, opt) runs the iterative
%   MCMC sampling process, managing the state parameters and collecting samples.
%
%   Inputs:
%     Y     : Cell array of sequences, Y{j} is T_j x D.
%     model : Initialized iHMM model structure (from ihmm_init_model).
%     opt   : Structure with options (n_iter, burnin, thin, sampler, etc.).
%
%   Outputs:
%     samples : Structure containing collected MCMC samples.
%               Fields: z (cell array), beta, alpha, gamma, kappa, Pi (optional),
%                       theta (cell array of structs), loglik, K_active.
%     model   : The final state of the iHMM model after all iterations.
%     info    : Structure with diagnostic information, e.g., log-likelihood trace.
%
%   This function orchestrates calls to various samplers (Direct-Assignment or
%   Beam/Slice) and handles the dynamic creation/pruning of states.
%
%   See also: sampler_da, sampler_beam, birth_death_prune, emissions/<fam>_sample.m

    if opt.verbose
        fprintf('Entering MCMC main loop for %d iterations...\n', opt.n_iter);
        if isfield(opt, 'save_every') && opt.save_every > 0
            fprintf('Samples will be saved every %d iterations after burn-in of %d.\n', ...
                opt.save_every, opt.burnin);
        end
    end

    % Pre-allocate samples structure for efficiency
    num_saved_samples = floor((opt.n_iter - opt.burnin) / opt.thin);
    if num_saved_samples < 0
        num_saved_samples = 0; % Handle case where burnin >= n_iter
    end

    samples = struct(...
        'z', cell(1, num_saved_samples), ...
        'beta', cell(1, num_saved_samples), ...
        'alpha', zeros(1, num_saved_samples), ...
        'gamma', zeros(1, num_saved_samples), ...
        'kappa', zeros(1, num_saved_samples), ... % Will be zero if not sticky
        'Pi', cell(1, num_saved_samples), ...     % Store Pi directly for beam, or its suff stats for DA
        'theta', cell(1, num_saved_samples), ...  % Store all emission params
        'loglik', zeros(1, num_saved_samples), ...
        'K_active', zeros(1, num_saved_samples) ...
    );
    sample_idx = 0; % Counter for saved samples

    % Store log-likelihood trace for diagnostics
    info.loglik_trace = zeros(1, opt.n_iter);

    emission_loglik_func = str2func([opt.emission.family '_loglik']);
    emission_suffstats_func = str2func([opt.emission.family '_suffstats']);
    emission_posterior_func = str2func([opt.emission.family '_posterior']);
    emission_sample_func = str2func([opt.emission.family '_sample']);

    % Main MCMC loop
    for iter = 1:opt.n_iter
        if opt.verbose && mod(iter, 10) == 0 % Update progress less frequently
            progress_textbar(iter, opt.n_iter, sprintf('Iter %d/%d (K=%d)', iter, opt.n_iter, model.K_active));
        end

        % --- Step 1: Resample state sequences (z) for each observation sequence ---
        % This is the core step for inference on latent states.
        % It also implicitly updates `model.counts` for DA sampler.
        current_K = model.K_active; % Number of active states before this step
        current_active_idx = find(model.active);

        % If using Beam sampler, we need to handle creation/pruning of states here
        % based on slice variables, and then sample z.
        % If using DA, z is sampled directly, then counts updated.
        if strcmp(opt.sampler, 'beam')
            % For Beam/Slice sampler:
            % It might implicitly manage active states or at least use the current set.
            % The sampler_beam function is expected to update z, Pi, beta, theta, etc.
            model = sampler_beam(Y, model, opt);

        elseif strcmp(opt.sampler, 'da')
            % For Direct-Assignment (DA) sampler:
            % Resample z, then update counts based on new z.
            % The sampler_da function is expected to update z and return updated counts.
            model = sampler_da(Y, model, opt); % sampler_da updates z and model.counts
            
            % After DA, recalculate active states based on counts.
            % This is important for managing the state space dynamically.
            model.active = any(model.counts > 0, 2)' | any(model.counts > 0, 1)';
            % Ensure at least one state if all become inactive (shouldn't happen with proper priors)
            if ~any(model.active, 'all') && all(current_K == 0, 'all')
                % Re-initialize a minimal set if all states vanish, which should be rare
                % For now, we will simply not let K_active drop to 0.
                % If all counts are zero, it means all states are effectively dead.
                % The birth_death_prune step handles adding new states.
                % For DA, it's more about "pruning unused" and "creating if needed during z sample"
                % The DA sampler itself should be able to create new states.
                % Let's rely on birth_death_prune for this.
            end
            
            % Update K_active based on what's truly active after z sampling.
            model.K_active = sum(model.active);

        else
            error('ihmm_mainloop:InvalidSampler', 'Unknown sampler specified: %s', opt.sampler);
        end


        % --- Step 2: Resample HDP parameters (beta, Pi, alpha, gamma, kappa) ---
        % These steps depend on the updated state assignments (z) and counts.

        % Resample global GEM weights (beta)
        % This requires table counts (m_jk) derived from customer counts (n_jk).
        % We use crf_table_counts to get m_jk, then sample beta.
        table_counts = crf_table_counts(model.counts, model.alpha, model.kappa);
        model.beta = sample_beta_sticks(table_counts, model.gamma, opt);

        % Resample transition matrix rows (Pi_k) for each active state k
        % This depends on customer counts n_jk and hyper-parameters.
        % The resample_row_transitions needs to be able to handle changes in K.
        model.Pi = resample_row_transitions(model.counts, model.alpha, model.kappa, model.beta, opt);

        % Resample hyper-parameters (alpha, gamma, kappa)
        [model.alpha, model.gamma, model.kappa] = resample_hyperparams(model, opt);


        % --- Step 3: Resample emission parameters (theta) for each active state ---
        % For each active state, update its emission parameters based on assigned data points.
        % This involves computing sufficient statistics and sampling from posterior.
        
        % Ensure model.theta can accommodate new states if K_active changed
        if model.K_active > numel(model.theta)
            % Pad with empty structures or default initialized ones
            num_new_states = model.K_active - numel(model.theta);
            emission_init_func = str2func([opt.emission.family '_init']);
            for k_new = 1:num_new_states
                 % Initialize new states with prior or random data snippet
                 if ~isempty(Y)
                    rand_seq_idx = randi(numel(Y));
                    rand_obs_idx = randi(size(Y{rand_seq_idx}, 1), min(size(Y{rand_seq_idx}, 1), 5), 1); % Take 5 random observations
                    model.theta{numel(model.theta) + 1} = emission_init_func(Y{rand_seq_idx}(rand_obs_idx, :), opt.emission.prior);
                 else
                    model.theta{numel(model.theta) + 1} = emission_init_func([], opt.emission.prior);
                 end
            end
        end

        % Filter z by active states and resample theta for active ones
        active_states_idx = find(model.active);
        for k_idx = 1:numel(active_states_idx)
            k = active_states_idx(k_idx);
            % Collect data assigned to state k across all sequences
            Y_k = [];
            for j = 1:numel(Y)
                assigned_to_k_idx = (model.z{j} == k);
                if any(assigned_to_k_idx)
                    Y_k = [Y_k; Y{j}(assigned_to_k_idx, :)]; %#ok<AGROW>
                end
            end

            % Compute sufficient statistics for state k
            suff_stats_k = emission_suffstats_func(Y_k, ones(size(Y_k,1),1)); % z for Y_k is all 1s as it's already filtered

            % Update posterior hyperparameters for state k
            post_params_k = emission_posterior_func(suff_stats_k, model.emission_prior);

            % Sample new emission parameters for state k
            model.theta{k} = emission_sample_func(post_params_k, opt);
        end
        % Prune theta entries for inactive states to keep size manageable.
        % This is important if K_active can shrink significantly.
        model.theta = model.theta(model.active);


        % --- Step 4: Manage state birth/death/pruning ---
        % This step dynamically adjusts the set of active states.
        model = birth_death_prune(model, opt);
        
        % After birth_death_prune, ensure counts, Pi, theta align with new active set.
        % This is crucial to keep all model components consistent.
        if numel(model.active) ~= numel(model.theta) || size(model.Pi, 1) ~= numel(model.active)
            % This implies birth_death_prune should align all components.
            % If not, manual alignment is needed.
            % For now, assume birth_death_prune handles theta/Pi resizing.
            % Example: model.theta = model.theta(model.active_old_indices_map_to_new_indices)
            % This is tricky, so birth_death_prune should return fully consistent model.
            warning('ihmm_mainloop:StateAlignment', 'Model components (active, theta, Pi) might be misaligned after birth_death_prune. This needs to be handled carefully within birth_death_prune.');
            % A robust birth_death_prune will return a new 'model' where
            % all fields (Pi, theta, counts) are correctly sized for the new K_active.
            % The current stub of birth_death_prune might just update 'active' flag.
        end
        
        % Ensure K_active reflects current active states after pruning
        model.K_active = sum(model.active);
        
        
        % --- Step 5: Calculate log-likelihood for diagnostics ---
        current_loglik = calc_loglik_current(Y, model, opt);
        info.loglik_trace(iter) = current_loglik;


        % --- Step 6: Save samples (after burn-in and thinning) ---
        if iter > opt.burnin && mod(iter - opt.burnin, opt.thin) == 0
            sample_idx = sample_idx + 1;
            
            % Deep copy active components only
            samples.z{sample_idx} = model.z;
            samples.beta{sample_idx} = model.beta(model.active); % Save only active beta
            samples.alpha(sample_idx) = model.alpha;
            samples.gamma(sample_idx) = model.gamma;
            samples.kappa(sample_idx) = model.kappa;
            samples.Pi{sample_idx} = model.Pi(model.active, model.active); % Save only active Pi submatrix
            samples.theta{sample_idx} = model.theta; % Already pruned by birth_death_prune
            samples.loglik(sample_idx) = current_loglik;
            samples.K_active(sample_idx) = model.K_active;
        end
    end

    if opt.verbose
        fprintf('\nMCMC main loop finished.\n');
    end

    % Trim pre-allocated but unused sample entries if burnin/thinning resulted in fewer samples
    if sample_idx < num_saved_samples
        samples.z = samples.z(1:sample_idx);
        samples.beta = samples.beta(1:sample_idx);
        samples.alpha = samples.alpha(1:sample_idx);
        samples.gamma = samples.gamma(1:sample_idx);
        samples.kappa = samples.kappa(1:sample_idx);
        samples.Pi = samples.Pi(1:sample_idx);
        samples.theta = samples.theta(1:sample_idx);
        samples.loglik = samples.loglik(1:sample_idx);
        samples.K_active = samples.K_active(1:sample_idx);
    end

    % Return the final state of the model
    % The 'model' output here is the state after the last iteration,
    % which can be useful for debugging or as a single point estimate.
    % However, for robust inference, 'samples' should be used.
end