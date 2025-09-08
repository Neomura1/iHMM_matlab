function beta = stick_breaking(gamma, K_trunc)
% STICK_BREAKING Generates weights from a stick-breaking process (GEM).
%   beta = stick_breaking(gamma, K_trunc) generates a vector of weights
%   'beta' of length 'K_trunc' from a Griffiths-Engen-McCloskey (GEM)
%   distribution with concentration parameter 'gamma'.
%
%   Inputs:
%     gamma   : The concentration parameter.
%     K_trunc : The truncation level (length of the output beta vector).
%
%   Output:
%     beta    : A 1 x K_trunc vector of weights.

    if nargin < 2
        error('stick_breaking:NotEnoughInputs', 'Both gamma and K_trunc must be provided.');
    end
    
    v = zeros(1, K_trunc); % Stick portions
    beta = zeros(1, K_trunc);

    % Sample each stick portion v_k from a Beta(1, gamma) distribution.
    v = betarnd(1, gamma, [1, K_trunc]);

    % The last stick portion is often set to 1 to ensure weights sum to 1
    % if the process is truncated.
    v(end) = 1;

    remaining_stick = 1.0;
    for k = 1:K_trunc
        beta(k) = v(k) * remaining_stick;
        remaining_stick = remaining_stick * (1 - v(k));
    end
    
    % Re-normalize to ensure sum is exactly 1 due to truncation
    if sum(beta) > 0
        beta = beta / sum(beta);
    end
end