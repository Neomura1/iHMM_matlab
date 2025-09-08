function z_map = map_decode_from_samples(aligned_z_samples)
% MAP_DECODE_FROM_SAMPLES Computes the MAP state sequence from samples.
%   z_map = map_decode_from_samples(aligned_z_samples) finds the posterior
%   mode (most frequent) state for each time point across all MCMC samples.
%
%   Input:
%     aligned_z_samples : A cell array (1 x num_samples) where each cell
%                         contains the z_cell for one sample. States MUST be
%                         re-labeled/aligned beforehand for this to be meaningful.
%
%   Output:
%     z_map : A cell array containing the MAP decoded state sequence for each
%             original time series.

    if isempty(aligned_z_samples)
        z_map = {};
        return;
    end
    
    num_samples = numel(aligned_z_samples);
    num_sequences = numel(aligned_z_samples{1});
    z_map = cell(1, num_sequences);

    for j = 1:num_sequences
        T = numel(aligned_z_samples{1}{j});
        
        % Collect all samples for sequence j into a matrix
        z_matrix = zeros(T, num_samples);
        for i = 1:num_samples
            z_matrix(:, i) = aligned_z_samples{i}{j};
        end
        
        % Find the mode for each row (each time point)
        z_map{j} = mode(z_matrix, 2);
    end
end