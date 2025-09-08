function [samples, model, info] = ihmm_fit(Y, opt)
% IHMM_FIT  Infinite Hidden Markov Model (iHMM) training function.
%   [samples, model, info] = ihmm_fit(Y, opt) initiates and runs the MCMC
%   sampling for an iHMM, collects samples, and provides a summarized model.
%
%   Inputs:
%     Y   : Cell array of sequences. Each cell Y{j} is a T_j x D matrix
%           representing the j-th time series.
%     opt : Structure containing training options and hyperparameters.
%           Fields include:
%           - sampler: 'da' (Direct-Assignment) or 'beam' (Beam/Slice)
%           - n_iter: Total number of MCMC iterations.
%           - burnin: Number of burn-in iterations to discard.
%           - thin: Thinning factor for saving samples.
%           - sticky: Boolean, true for Sticky HDP-HMM, false for HDP-HMM.
%           - kappa_init: Initial value for sticky parameter kappa (if sticky is true).
%           - alpha_init: Initial value for concentration parameter alpha.
%           - gamma_init: Initial value for concentration parameter gamma.
%           - emission: Structure defining emission distribution and its prior.
%                       e.g., emission.family = 'gauss_diag', emission.prior = ...
%           - seed: Random seed for reproducibility.
%           - verbose: Boolean, true to display progress.
%           - save_every: Interval at which to save samples.
%           - Optional: state_birth_thresh, prune_min_count, etc. for state management.
%
%   Outputs:
%     samples : Structure containing collected MCMC samples (thinned after burn-in).
%               Fields typically include: z, beta, alpha, gamma, kappa, Pi, theta, loglik, K_active.
%     model   : A structure representing the learned iHMM model, often a
%               posterior mean or median summary of parameters.
%     info    : Structure containing training diagnostics, e.g., final log-likelihood,
%               computation time, acceptance rates (if applicable).
%
%   See also: ihmm_init_model, ihmm_mainloop, ihmm_posterior_summary.

    % 0. Initialize RNG for reproducibility
    if isfield(opt, 'seed') && ~isempty(opt.seed)
        rng(opt.seed);
        if opt.verbose
            fprintf('Initializing RNG with seed: %d\n', opt.seed);
        end
    else
        % If no seed is provided, ensure a fresh state or log the current one.
        rng('shuffle');
        if opt.verbose
            fprintf('RNG shuffled. Current state: %s\n', rng().State);
        end
    end

    if opt.verbose
        fprintf('Starting iHMM fitting with %d iterations, burn-in %d, thinning %d...\n', ...
            opt.n_iter, opt.burnin, opt.thin);
        fprintf('Sampler: %s, Emission family: %s\n', opt.sampler, opt.emission.family);
        if opt.sticky
            fprintf('Sticky HDP-HMM enabled with initial kappa: %.2f\n', opt.kappa_init);
        else
            fprintf('HDP-HMM (non-sticky) enabled.\n');
        end
    end

    % 1. Initialize iHMM model parameters and initial state assignments.
    % This function will set up initial beta, alpha, gamma, kappa,
    % emission parameters (theta), and initial state sequences (z).
    try
        model = ihmm_init_model(Y, opt);
        if opt.verbose
            fprintf('Model initialized with %d initial states.\n', size(model.Pi, 1));
        end
    catch ME
        error('ihmm_fit:InitError', 'Error during model initialization: %s', ME.message);
    end

    % 2. Run the MCMC main loop.
    % This function orchestrates the sampling process, calling the appropriate
    % samplers from the 'samplers/' directory and managing state creation/pruning.
    tic; % Start timer for main loop
    try
        [samples, model, info_mainloop] = ihmm_mainloop(Y, model, opt);
        info.computation_time_sec = toc; % Store computation time
        if opt.verbose
            fprintf('MCMC main loop completed in %.2f seconds.\n', info.computation_time_sec);
        end
    catch ME
        error('ihmm_fit:MainLoopError', 'Error during MCMC main loop: %s', ME.message);
    end

    % Merge info from main loop
    info = merge_structs(info, info_mainloop);

    % 3. Summarize posterior samples to get the final model and diagnostics.
    % This function will compute posterior means, HPD intervals,
    % active state distribution, transition matrix summaries, etc.
    try
        summary = ihmm_posterior_summary(samples, opt);
        % Optionally, embed summary into 'model' or return separately
        model.summary = summary;
        if opt.verbose
            fprintf('Posterior samples summarized. Average active states: %.2f\n', ...
                mean([samples.K_active]));
        end
    catch ME
        warning('ihmm_fit:SummaryError', 'Error during posterior summarization: %s', ME.message);
    end

    if opt.verbose
        fprintf('iHMM fitting finished successfully.\n');
    end

end

% Helper function to merge structures (simple for this context)
function S1 = merge_structs(S1, S2)
    fields = fieldnames(S2);
    for i = 1:numel(fields)
        S1.(fields{i}) = S2.(fields{i});
    end
end