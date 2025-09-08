% t_minichain_sanity.m
% A sanity check that runs a minimal MCMC chain without crashing and checks
% the output structure.

fprintf('--- Running Mini-Chain Sanity Test ---\n');
addpath(genpath('..')); % Add all project paths

% 1. Generate trivial data
Y_cell = {randn(20, 1)};

% 2. Set minimal options
opt.sampler = 'da';
opt.n_iter = 5;
opt.burnin = 1;
opt.thin = 1;
opt.alpha_init = 1;
opt.gamma_init = 1;
opt.sticky = false;
opt.kappa_init = 0;
opt.emission.family = 'gauss_diag';
opt.emission.prior.mu0 = 0;
opt.emission.prior.k0 = 0.1;
opt.emission.prior.a0 = 1;
opt.emission.prior.b0 = 1;
opt.verbose = false; % Keep output clean

% 3. Run the fit function
try
    [samples, model, info] = ihmm_fit(Y_cell, opt);
    fprintf('ihmm_fit ran successfully without crashing. PASSED.\n');
catch ME
    error('Mini-chain sanity test FAILED during ihmm_fit: %s', ME.message);
end

% 4. Check output structures
assert(isstruct(samples) && isfield(samples, 'loglik'), '`samples` struct is malformed. FAILED.');
assert(numel(samples.loglik) == floor((opt.n_iter - opt.burnin) / opt.thin), 'Number of saved samples is incorrect. FAILED.');
assert(isstruct(model) && isfield(model, 'K_active'), '`model` struct is malformed. FAILED.');
assert(isstruct(info) && isfield(info, 'loglik_trace'), '`info` struct is malformed. FAILED.');
fprintf('Output structures have the correct basic fields. PASSED.\n');

fprintf('Mini-chain sanity test completed successfully!\n');