function beta = sample_beta_sticks(counts, gamma, opt)
% SAMPLE_BETA_STICKS Resamples the global GEM stick-breaking weights beta.
%   beta = sample_beta_sticks(counts, gamma, opt) samples a new beta vector
%   from its posterior distribution, which is conditioned on the table
%   counts from the Chinese Restaurant Franchise (CRF) analogy.
%
%   Inputs:
%     counts : K x K matrix of table counts, m_jk, where m_jk is the number
%              of tables in restaurant j serving dish k. For beta sampling,
%              we only need the sum over j for each k.
%     gamma  : The concentration parameter for the top-level GEM process.
%     opt    : Options structure (might contain truncation level K_trunc).
%
%   Output:
%     beta   : A 1 x K_trunc vector of new stick-breaking weights.
%
%   The posterior for beta is derived from the stick-breaking construction.
%   Given table counts m_k = sum_j m_jk, the posterior for each stick
%   portion v_k is Beta(1 + m_k, gamma + sum_{i=k+1 to K_trunc} m_i).
%
%   See also: crf_table_counts, stick_breaking.

    % We need the sum of table counts for each "dish" (state) k.
    m_k = sum(counts, 1);
    
    % Determine the truncation level for beta. It should be at least as
    % large as the number of current states. We might want to sample a few
    % extra "potential" states.
    K = numel(m_k);
    if isfield(opt, 'K_trunc')
        K_trunc = max(K, opt.K_trunc);
    else
        K_trunc = K + 5; % Default: sample a few extra sticks
    end

    % Pad m_k if K_trunc is larger than current K
    if K_trunc > K
        m_k_padded = [m_k, zeros(1, K_trunc - K)];
    else
        m_k_padded = m_k(1:K_trunc);
    end
    
    v = zeros(1, K_trunc); % Stick portions
    
    % Pre-calculate cumulative sums of m_k from right to left for efficiency
    m_k_cumsum_right = fliplr(cumsum(fliplr(m_k_padded)));
    
    % Sample each stick portion v_k from its Beta posterior
    for k = 1:K_trunc
        a = 1 + m_k_padded(k);
        
        % The second Beta parameter includes counts from all future sticks
        if k < K_trunc
            b = gamma + m_k_cumsum_right(k+1);
        else
            b = gamma; % For the last stick
        end
        
        % Sample from Beta distribution
        v(k) = betarnd(a, b);
    end
    
    % Convert stick portions 'v' to weights 'beta'
    beta = zeros(1, K_trunc);
    remaining_stick = 1.0;
    for k = 1:K_trunc
        beta(k) = v(k) * remaining_stick;
        remaining_stick = remaining_stick * (1 - v(k));
    end
    
    % It's good practice to re-normalize in case of floating point inaccuracies,
    % especially if the stick is truncated.
    beta = beta / sum(beta);
end