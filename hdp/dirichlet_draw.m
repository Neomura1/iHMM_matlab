function x = dirichlet_draw(alpha_vec)
% DIRICHLET_DRAW Samples a vector from a Dirichlet distribution.
%   x = dirichlet_draw(alpha_vec) draws a sample 'x' from a Dirichlet
%   distribution with parameter vector 'alpha_vec'.
%
%   Input:
%     alpha_vec : A 1 x D vector of positive Dirichlet parameters.
%
%   Output:
%     x         : A 1 x D vector sample, where sum(x) = 1.
%
%   The method uses the property that if y_i ~ Gamma(alpha_i, 1), then
%   the vector (y_1/sum(y), ..., y_D/sum(y)) follows a Dirichlet(alpha_vec).

    % Ensure parameters are positive. A small epsilon can prevent issues with zero params.
    alpha_vec(alpha_vec <= 0) = 1e-9;
    
    D = numel(alpha_vec);
    
    % Sample D independent random variables from Gamma distributions
    % gamrnd(a, b) samples from Gamma with shape a and scale b. We use scale=1.
    y = gamrnd(alpha_vec, 1);
    
    % Normalize to get the Dirichlet sample
    sum_y = sum(y);
    if sum_y == 0
        % This can happen if all alpha_vec are zero or near-zero.
        % Default to a uniform distribution.
        x = ones(1, D) / D;
    else
        x = y / sum_y;
    end
end