function [active_set, beta] = active_set_from_slice(slice_u, beta, Pi, gamma, opt)
% ACTIVE_SET_FROM_SLICE Determines the active state set based on slice variables.
%   [active_set, beta] = active_set_from_slice(...) finds all states 'k'
%   whose global weight beta(k) or transition prob Pi(j,k) are above the
%   corresponding slice thresholds. It may expand beta by generating new sticks.
%
%   Inputs:
%     slice_u : Cell array of slice variables for each sequence.
%     beta    : Current vector of global weights.
%     Pi      : Current transition matrix.
%     gamma   : Concentration parameter for generating new sticks.
%
%   Output:
%     active_set : Vector of indices of active states.
%     beta       : Potentially expanded beta vector.

    K = numel(beta);
    
    % Find the minimum slice threshold for initial states (t=1)
    min_u_init = inf;
    for i = 1:numel(slice_u)
        if ~isempty(slice_u{i})
            min_u_init = min(min_u_init, slice_u{i}(1));
        end
    end
    
    % Find existing states whose beta is above the initial slice threshold
    active_set = find(beta > min_u_init);
    
    % --- Grow beta until the remaining mass is smaller than the threshold ---
    % This is how new states are "born" in the beam sampler.
    remaining_stick = 1.0 - sum(beta);
    while remaining_stick > min_u_init
        K = K + 1;
        v_new = betarnd(1, gamma); % Sample new stick portion
        beta_new = v_new * remaining_stick;
        
        beta(K) = beta_new;
        if beta(K) > min_u_init
            active_set(end+1) = K;
        end
        remaining_stick = remaining_stick * (1 - v_new);
    end

    % --- Add states that are active due to transitions ---
    for j = 1:numel(slice_u)
        z_len = numel(slice_u{j});
        if z_len > 1
            % A simple way is to check all possible transitions.
            % For each row `from_k` in Pi, which columns `to_k` are above a slice threshold?
            % This is complex as `u` is specific to the actual path.
            % A more correct but complex way is needed.
            % Simplified approach: find all states that could be transitioned TO.
            min_u_trans = min(slice_u{j}(2:end));
            if ~isempty(Pi)
                [~, to_states] = find(Pi > min_u_trans);
                active_set = [active_set, to_states'];
            end
        end
    end
    
    active_set = unique(active_set);
end