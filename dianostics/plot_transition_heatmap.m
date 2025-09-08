function plot_transition_heatmap(Pi_mean)
% PLOT_TRANSITION_HEATMAP Displays the transition matrix as a heatmap.
%   plot_transition_heatmap(Pi_mean) creates a heatmap visualization of the
%   posterior mean transition matrix.
%
%   Input:
%     Pi_mean : The K x K posterior mean transition matrix.

    if isempty(Pi_mean)
        disp('Transition matrix is empty, cannot plot heatmap.');
        return;
    end

    figure;
    imagesc(Pi_mean);
    
    K = size(Pi_mean, 1);
    
    % Add text annotations for the probabilities
    for r = 1:K
        for c = 1:K
            text(c, r, sprintf('%.2f', Pi_mean(r, c)), ...
                 'HorizontalAlignment', 'center', ...
                 'Color', 'w');
        end
    end
    
    colorbar;
    caxis([0, 1]); % Probabilities range from 0 to 1
    
    title('Posterior Mean Transition Matrix Heatmap');
    xlabel('To State');
    ylabel('From State');
    
    xticks(1:K);
    yticks(1:K);
    
    axis square;
end