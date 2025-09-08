function counts = crf_customer_counts(z_cell)
% CRF_CUSTOMER_COUNTS Computes the customer counts (transition counts n_jk).
%   counts = crf_customer_counts(z_cell) iterates through the cell array of
%   state sequences 'z_cell' and computes the K x K matrix of transition
%   counts, where counts(j, k) is the number of times a transition from
%   state j to state k was observed.
%
%   Inputs:
%     z_cell : Cell array of state sequences, where each cell z_cell{i} is
%              a T_i x 1 vector of state indices.
%
%   Output:
%     counts : A K x K matrix of customer counts (n_jk). K is inferred as
%              the maximum state index found in z_cell.

    if isempty(z_cell)
        counts = [];
        return;
    end
    
    % Determine the number of states K from the data
    max_k = 0;
    for i = 1:numel(z_cell)
        if ~isempty(z_cell{i})
            max_k = max(max_k, max(z_cell{i}));
        end
    end
    
    if max_k == 0
        counts = zeros(0,0);
        return;
    end
    
    K = max_k;
    counts = zeros(K, K);
    
    % Iterate over each sequence to accumulate counts
    for i = 1:numel(z_cell)
        z = z_cell{i};
        T = numel(z);
        
        if T > 1
            % Vectorized way to get indices for transitions
            from_states = z(1:T-1);
            to_states = z(2:T);
            
            % Use accumarray for efficient counting
            c = accumarray([from_states, to_states], 1, [K, K]);
            counts = counts + c;
        end
    end
end