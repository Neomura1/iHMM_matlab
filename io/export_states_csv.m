function export_states_csv(filepath, z_cell)
% EXPORT_STATES_CSV Exports the decoded state sequences to a CSV file.
%   export_states_csv(filepath, z_cell) writes the state sequences to a CSV.
%   Each column in the CSV will represent one time series. Sequences of
%   different lengths will be padded with NaN.
%
%   Inputs:
%     filepath : Path to the output CSV file.
%     z_cell   : Cell array of decoded state sequences.

    if isempty(z_cell)
        warning('export_states_csv:EmptyInput', 'State sequence cell array is empty. No file written.');
        return;
    end
    
    % Find the maximum length to create a rectangular matrix
    max_len = 0;
    for i = 1:numel(z_cell)
        max_len = max(max_len, numel(z_cell{i}));
    end
    
    % Create a matrix, padding shorter sequences with NaN
    num_sequences = numel(z_cell);
    output_matrix = NaN(max_len, num_sequences);
    
    for i = 1:num_sequences
        len = numel(z_cell{i});
        if len > 0
            output_matrix(1:len, i) = z_cell{i};
        end
    end
    
    % Write to CSV
    try
        writematrix(output_matrix, filepath);
        fprintf('Successfully exported state sequences to: %s\n', filepath);
    catch ME
        error('export_states_csv:WriteError', 'Failed to write to CSV file: %s', ME.message);
    end
end