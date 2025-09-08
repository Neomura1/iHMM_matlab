function Pi = resample_row_transitions(counts, alpha, kappa, beta, opt)
% RESAMPLE_ROW_TRANSITIONS Resamples the transition probabilities for each row.
%   Pi = resample_row_transitions(counts, alpha, kappa, beta, opt) samples
%   a new transition matrix Pi from its posterior, which is a Dirichlet
%   distribution for each row, conditioned on the customer counts and HDP priors.
%
%   Inputs:
%     counts : K x K matrix of customer counts, n_jk.
%     alpha  : Concentration parameter for the base measure.
%     kappa  : Stickiness parameter (biases self-transitions).
%     beta   : 1 x K_trunc vector of global GEM weights (base measure).
%     opt    : Options structure.
%
%   Output:
%     Pi     : K x K updated transition matrix.
%
%   For each row j, the transition vector Pi(j, :) is sampled from:
%   Dirichlet( alpha*beta_1 + n_{j,1},
%              ...,
%              alpha*beta_j + n_{j,j} + kappa,  <-- sticky bias
%              ...,
%              alpha*beta_K + n_{j,K} )
%
%   See also: dirichlet_draw.

    [K, ~] = size(counts);
    K_beta = numel(beta);
    
    % Ensure beta is long enough. If not, pad with small values or zeros.
    % This can happen if K grows beyond the current truncation of beta.
    if K > K_beta
        beta_padded = [beta, zeros(1, K - K_beta)];
    else
        beta_padded = beta(1:K);
    end
    
    Pi = zeros(K, K);

    % The base measure for the Dirichlet process for each row
    base_measure = alpha * beta_padded;

    % Iterate over each row (each 'from' state)
    for j = 1:K
        % The parameters for the posterior Dirichlet distribution are the
        % sum of the base measure and the observed customer counts.
        dirichlet_params = base_measure + counts(j, :);
        
        % Add the sticky parameter kappa to the diagonal element.
        % This increases the pseudo-count for self-transitions, making
        % them more likely.
        dirichlet_params(j) = dirichlet_params(j) + kappa;
        
        % Ensure all parameters are non-negative.
        dirichlet_params(dirichlet_params < 0) = 0;
        
        % Draw a new transition probability vector for row j from the Dirichlet posterior.
        % The `dirichlet_draw` utility should handle the sampling robustly.
        Pi(j, :) = dirichlet_draw(dirichlet_params);
    end
    
    % It's a good practice to check for and handle rows that sum to zero,
    % which can happen if a state becomes a sink or is unused.
    % If a row sums to 0, it means all dirichlet_params were 0, which is problematic.
    % In that case, we might default to a uniform distribution or beta.
    zero_rows = sum(Pi, 2) == 0;
    if any(zero_rows)
        % For any state that has no outgoing transitions and no base measure weight,
        % its transition probabilities are undefined. Let's set them to beta.
        Pi(zero_rows, :) = repmat(beta_padded, sum(zero_rows), 1);
    end
end