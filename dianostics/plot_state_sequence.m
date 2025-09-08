function plot_state_sequence(Y_cell, z_cell, num_sequences_to_plot)
% PLOT_STATE_SEQUENCE Plots observed data with state sequence background.
%   plot_state_sequence(Y_cell, z_cell, num_sequences_to_plot) creates a
%   plot where the time series data is overlaid on a background colored
%   according to the decoded state sequence.
%
%   Inputs:
%     Y_cell : Cell array of observed sequences.
%     z_cell : Cell array of corresponding decoded state sequences.
%     num_sequences_to_plot : (Optional) Max number of sequences to plot. Default is 5.

    if nargin < 3
        num_sequences_to_plot = 5;
    end
    
    num_sequences = min(numel(Y_cell), num_sequences_to_plot);
    
    if num_sequences == 0
        disp('No sequences to plot.');
        return;
    end
    
    % Determine the total number of unique states across all plotted sequences
    max_k = 0;
    for i = 1:num_sequences
        if ~isempty(z_cell{i})
            max_k = max(max_k, max(z_cell{i}));
        end
    end
    
    % Generate a colormap for the states
    colors = lines(max_k);
    
    figure;
    for i = 1:num_sequences
        subplot(num_sequences, 1, i);
        hold on;
        
        y = Y_cell{i};
        z = z_cell{i};
        T = size(y, 1);
        
        if isempty(y) || isempty(z)
            title(['Sequence ' num2str(i) ' (empty)']);
            continue;
        end
        
        % Plot the background colors for states
        for k = 1:max_k
            state_indices = find(z == k);
            for j = 1:numel(state_indices)
                t = state_indices(j);
                % Use patch for colored background
                patch([t-0.5, t+0.5, t+0.5, t-0.5], [min(y(:)), min(y(:)), max(y(:)), max(y(:))], ...
                      colors(k,:), 'FaceAlpha', 0.3, 'EdgeColor', 'none');
            end
        end
        
        % Plot the time series data on top
        plot(1:T, y, 'k-', 'LineWidth', 1);
        
        hold off;
        
        xlim([0.5, T + 0.5]);
        xlabel('Time Step');
        ylabel('Observation');
        title(['Sequence ' num2str(i) ' with Decoded States']);
        grid on;
    end
end