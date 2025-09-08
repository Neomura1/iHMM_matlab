% ex_gauss1d_da.m
% A minimal runnable example for fitting an iHMM with a 1D Gaussian emission
% model using the Direct-Assignment (DA) sampler.

clear; clc; close all;

fprintf('--- iHMM 1D Gaussian Example (Direct Assignment) ---\n');

% Add project paths (assuming you are running from the 'ihmm/' root directory)
addpath(genpath('core'));
addpath(genpath('samplers'));
addpath(genpath('hdp'));
addpath(genpath('emissions'));
addpath(genpath('utils'));
addpath(genpath('diagnostics'));
addpath(genpath('io'));

%% 1. Generate Synthetic Data
% Let's create 3 sequences from a known 3-state HMM.
fprintf('Generating synthetic data...\n');

rng(42); % for reproducibility

true_pi = [0.8, 0.1, 0.1;   % Transition matrix
           0.1, 0.8, 0.1;
           0.1, 0.1, 0.8];
true_mu = [-3, 0, 3];      % Mean for each state
true_sigma = [0.5, 0.8, 0.5]; % Std dev for each state

Y_cell = cell(1, 1);
Z_true_cell = cell(1, 1);
lengths = [500, 500, 150];

for i = 1:1
    T = lengths(i);
    z = zeros(T, 1);
    y = zeros(T, 1);
    
    z(1) = randi(3); % Start in a random state
    y(1) = normrnd(true_mu(z(1)), true_sigma(z(1)));
    
    for t = 2:T
        z(t) = sample_discrete(true_pi(z(t-1), :));
        y(t) = normrnd(true_mu(z(t)), true_sigma(z(t)));
    end
    Y_cell{i} = y;
    Z_true_cell{i} = z;
end

fprintf('Data generation complete. Plotting true states and data...\n');
plot_state_sequence(Y_cell, Z_true_cell);
sgtitle('True Synthetic Data and States');

%% 2. Set iHMM Options
fprintf('\nSetting up iHMM options...\n');

opt.sampler = 'da'; % Use Direct Assignment sampler

% MCMC settings
opt.n_iter = 100;
opt.burnin = 500;
opt.thin = 5;

% iHMM hyperparameters
opt.alpha_init = 1;     % Concentration parameter for transitions
opt.gamma_init = 1;     % Concentration parameter for global weights (beta)
opt.sticky = true;      % Use a sticky HDP-HMM
opt.kappa_init = 10;    % Stickiness parameter (encourages self-transitions)

% Emission model settings
opt.emission.family = 'gauss_diag';
% Prior for Normal-Inverse-Gamma (NIX)
D = 1; % Data dimension
opt.emission.prior.mu0 = zeros(1, D);
opt.emission.prior.k0 = 0.1;
opt.emission.prior.a0 = 1;
opt.emission.prior.b0 = ones(1, D) * 0.5;

% Other options
opt.seed = 123;
opt.verbose = true;
opt.save_every = 100; % Interval to save samples after burn-in

% opt.prune_min_count = 5;
%% 3. Run the iHMM Sampler
fprintf('\nStarting iHMM fitting process...\n');

[samples, model, info] = ihmm_fit(Y_cell, opt);

fprintf('iHMM fitting complete.\n');

%% 4. Analyze and Visualize Results
fprintf('\nAnalyzing and plotting results...\n');

% Get a posterior summary
summary = ihmm_posterior_summary(samples, opt);

% Plot scalar traces to diagnose convergence
traceplot_scalar(samples, 'loglik');
traceplot_scalar(samples, 'K_active');
traceplot_scalar(samples, 'alpha');

% Plot the decoded state sequence against the data
fprintf('Decoded states (from posterior summary):\n');
disp(summary.z_decoded);
plot_state_sequence(Y_cell, summary.z_decoded);
sgtitle('Observations with Decoded States (Posterior Mode)');

% Plot the posterior mean transition matrix
plot_transition_heatmap(summary.Pi_mean);

fprintf('\nExample run finished.\n');