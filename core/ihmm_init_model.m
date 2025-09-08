function model = ihmm_init_model(Y, opt)
% IHMM_INIT_MODEL Initializes parameters for an iHMM/Sticky-HDP-HMM.
%   model = ihmm_init_model(Y, opt) sets up initial values for the iHMM
%   parameters: beta, alpha, gamma, kappa, transition matrix Pi, emission
%   parameters theta, and an initial assignment of states z.
%
%   Inputs:
%     Y   : Cell array of sequences, Y{j} is T_j x D.
%     opt : Structure with options, including initial hyperparams and
%           emission family details (e.g., opt.alpha_init, opt.emission).
%
%   Output:
%     model : A structure containing the initialized iHMM state:
%             - beta (1xK): Initial global GEM weights.
%             - Pi (KxK): Initial transition matrix (or sufficient stats).
%             - alpha, gamma, kappa: Initial hyper-parameters.
%             - theta (1xK struct): Cell array/structure of emission parameters
%                                   for K initial states.
%             - z (1xN_seq cell): Initial state sequence assignments for each series.
%             - counts: Initial CRF customer counts (n_jk).
%             - active: Logical array or indices of initially active states.
%             - emission_prior: Stored for later use by samplers.
%
%   The initialization can be random or heuristic. For iHMM, we usually start
%   with a small, fixed number of initial states and let the sampler expand.
%
%   See also: ihmm_fit, emissions/<fam>_init.m

    if opt.verbose
        fprintf('Initializing iHMM model parameters...\n');
    end

    % 1. Initialize hyper-parameters (alpha, gamma, kappa)
    model.alpha = opt.alpha_init;
    model.gamma = opt.gamma_init;
    if opt.sticky
        model.kappa = opt.kappa_init;
    else
        model.kappa = 0; % No sticky bias if not a Sticky HDP-HMM
    end
    model.emission_prior = opt.emission.prior; % Store emission prior

    % 2. Determine initial number of states (K_init)
    % A common strategy is to start with a small, fixed number of states,
    % or a fraction of unique observations if dealing with very short sequences.
    % Let's start with a fixed K_init for simplicity, e.g., 5 or 10.
    K_init = 5; % You can make this configurable in opt if desired
    model.active = true(1, K_init); % Initially, all K_init states are active

    if opt.verbose
        fprintf('Initializing with %d active states.\n', K_init);
    end

    % 3. Initialize global GEM weights (beta)
    % Draw from a symmetric Dirichlet or use a simple uniform distribution initially.
    % Using stick-breaking function directly is better.
    % We might need to truncate beta for initial setup, but sampler_beam/da
    % will manage the actual infinite sum.
    model.beta = stick_breaking(model.gamma, K_init);
    % Ensure beta sums to something close to 1
    model.beta = model.beta / sum(model.beta); % Re-normalize if stick_breaking isn't perfectly normalized for truncation

    % 4. Initialize transition matrix Pi
    % For initial Pi, we can draw from a symmetric Dirichlet or uniform,
    % or even biased towards self-loops to encourage more "HMM-like" behavior initially.
    % We will store this as sufficient statistics (counts) if using DA,
    % or as the actual matrix if using Beam. For now, let's make it a
    % nearly uniform matrix, with a slight self-loop bias if sticky.
    Pi_init = dirichlet_draw(ones(1, K_init) + (model.kappa * eye(K_init))); % Apply sticky bias for self-loops
    % If K_init is small, and there are many states, this might not be
    % K_init x K_init. Need to ensure Pi_init is K_init x K_init.
    % For simplicity, let's make it more uniform initially or just store Dirichlet params.
    % Actual Pi_k will be resampled per row later.
    % For now, let's just initialize the counts that will lead to Pi.
    % The samplers will deal with resampling Pi from these counts.
    % For DA, we often just need initial z and then calculate counts.
    % For Beam, we need Pi. Let's create an initial Pi for Beam, and
    % for DA, we'll let it derive from initial z.
    model.Pi = zeros(K_init, K_init);
    for k = 1:K_init
        % Draw from Dirichlet(alpha_0/K + kappa if self-loop, alpha_0/K otherwise)
        % For initial Pi, let's simplify and make it slightly biased towards self-loops
        % and transition to beta for others.
        dir_params = (model.alpha / K_init) * ones(1, K_init);
        dir_params(k) = dir_params(k) + model.kappa; % Sticky bias for self-loop
        model.Pi(k, :) = dirichlet_draw(dir_params);
    end


    % 5. Initialize emission parameters (theta) for each state
    % Call emission family specific initialization function.
    % Each theta{k} will be a structure containing parameters for state k.
    model.theta = cell(1, K_init);
    emission_init_func = str2func([opt.emission.family '_init']);
    for k = 1:K_init
        % Pass a small random chunk of data or just the prior
        % For simplicity, we can pass a random sequence or just the prior.
        % A better way is to pass a random subset of observations from Y.
        if ~isempty(Y)
            rand_seq_idx = randi(numel(Y));
            rand_obs_idx = randi(size(Y{rand_seq_idx}, 1), min(size(Y{rand_seq_idx}, 1), 5), 1); % Take 5 random observations
            model.theta{k} = emission_init_func(Y{rand_seq_idx}(rand_obs_idx, :), opt.emission.prior);
        else
            % If no data, initialize purely from prior
            model.theta{k} = emission_init_func([], opt.emission.prior);
        end
    end

    % 6. Initialize state sequences (z) for each time series
    % Randomly assign initial states, or use a simple heuristic like K-means
    % clustering to initialize z. For now, let's do random assignment.
    model.z = cell(1, numel(Y));
    model.counts = zeros(K_init, K_init); % Initialize transition counts

    for j = 1:numel(Y)
        T_j = size(Y{j}, 1);
        model.z{j} = randi(K_init, T_j, 1); % Random state assignment from 1 to K_init

        % Update initial counts based on random z
        % This will be fully updated by crf_customer_counts later in mainloop,
        % but we need *some* counts for initial state.
        % For now, we manually accumulate for simplicity.
        % (crf_customer_counts is better for actual count management)
        for t = 1:T_j-1
            from_state = model.z{j}(t);
            to_state = model.z{j}(t+1);
            model.counts(from_state, to_state) = model.counts(from_state, to_state) + 1;
        end
        % Also count initial states for each sequence (implicit in crf_customer_counts)
        % For now, the main loop will call crf_customer_counts based on this z.
    end

    % Re-calculate initial counts more robustly using the dedicated function
    model.counts = crf_customer_counts(model.z);

    % Update model.K_active based on what's actually observed in counts (though all K_init are active initially)
    model.K_active = K_init;

    if opt.verbose
        fprintf('Model initialization complete. Initial active states: %d\n', model.K_active);
    end

end