function Y_cell = load_timeseries_cell(input_data, varargin)
% LOAD_TIMESERIES_CELL Loads and standardizes time series data into a cell array.
%   Y_cell = load_timeseries_cell(input_data) converts various input formats
%   into the standard cell array format {Y1, Y2, ...}, where each Yn is a T_n x D matrix.
%
%   Inputs:
%     input_data: Can be one of the following:
%                 - A cell array (already in the correct format, returned as is).
%                 - A single T x D matrix (will be wrapped in a single cell).
%                 - A string/char array representing a path to a file (e.g., .csv, .mat).
%
%     varargin: Optional arguments for file loading, e.g., delimiter for csv.
%
%   Output:
%     Y_cell : The standardized cell array of time series.

    if iscell(input_data)
        % Input is already in the correct format
        Y_cell = input_data;
        fprintf('Input is already a cell array. No conversion needed.\n');
        return;
    end
    
    if isnumeric(input_data)
        % Input is a single matrix, wrap it in a cell
        Y_cell = {input_data};
        fprintf('Input numeric matrix has been wrapped into a single-element cell array.\n');
        return;
    end
    
    if ischar(input_data) || isstring(input_data)
        % Input is a file path
        [~, ~, ext] = fileparts(input_data);
        fprintf('Loading data from file: %s\n', input_data);
        
        switch lower(ext)
            case '.csv'
                % For CSV, assume each row is a time step and columns are dimensions.
                % This simple loader assumes the CSV contains a single time series.
                % More complex CSV formats would require more parsing logic.
                try
                    M = readmatrix(input_data, varargin{:});
                    Y_cell = {M};
                    fprintf('Successfully loaded %d x %d matrix from CSV file.\n', size(M,1), size(M,2));
                catch ME
                    error('load_timeseries_cell:CSVLoadError', 'Failed to load CSV file: %s', ME.message);
                end
                
            case '.mat'
                % For MAT files, we need to know the variable name.
                % A common convention is to have a variable named 'Y' or 'data'.
                try
                    data_struct = load(input_data);
                    if isfield(data_struct, 'Y_cell')
                        Y_cell = data_struct.Y_cell;
                        fprintf('Loaded "Y_cell" variable from MAT file.\n');
                    elseif isfield(data_struct, 'Y')
                        Y_cell = {data_struct.Y};
                        fprintf('Loaded "Y" variable and wrapped in a cell.\n');
                    elseif isfield(data_struct, 'data')
                         Y_cell = {data_struct.data};
                         fprintf('Loaded "data" variable and wrapped in a cell.\n');
                    else
                        % If no standard name found, load the first variable.
                        vars = fieldnames(data_struct);
                        loaded_var = data_struct.(vars{1});
                        if iscell(loaded_var)
                            Y_cell = loaded_var;
                        else
                            Y_cell = {loaded_var};
                        end
                         fprintf('Loaded first variable "%s" from MAT file.\n', vars{1});
                    end
                catch ME
                    error('load_timeseries_cell:MATLoadError', 'Failed to load MAT file: %s', ME.message);
                end
                
            otherwise
                error('load_timeseries_cell:UnsupportedFormat', 'Unsupported file format: %s', ext);
        end
    else
        error('load_timeseries_cell:InvalidInput', 'Input data type is not supported.');
    end
end