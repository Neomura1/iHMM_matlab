function durations = compute_state_durations(z_cell, K)
% COMPUTE_STATE_DURATIONS Calculates statistics of state durations.
%   durations = compute_state_durations(z_cell, K) computes the duration
%   (number of consecutive time steps) for each state.
%
%   Inputs:
%     z_cell : Cell array of decoded state sequences.
%     K      : Total number of states to compute stats for.
%
%   Output:
%     durations : A K x 1 cell array, where durations{k} is a vector
%                 containing all observed durations for state k.

    durations = cell(K, 1);

    for j = 1:numel(z_cell)
        z = z_cell{j};
        if isempty(z)
            continue;
        end
        
        % Find change points
        change_points = [find(diff(z) ~= 0); numel(z)];
        
        current_pos = 1;
        for i = 1:numel(change_points)
            cp = change_points(i);
            state = z(cp);
            duration = cp - current_pos + 1;
            
            if state > 0 && state <= K
                durations{state}(end+1) = duration;
            end
            
            current_pos = cp + 1;
        end
    end
end