function [samples, model, opt] = load_chain(filepath)
% LOAD_CHAIN Loads an MCMC chain from a .mat file.
%   [samples, model, opt] = load_chain(filepath) loads the results of a
%   previous iHMM training run.
%
%   Input:
%     filepath : The path to the .mat file.
%
%   Outputs:
%     samples, model, opt : The loaded structures.

    fprintf('Loading MCMC chain from: %s\n', filepath);
    if ~exist(filepath, 'file')
        error('load_chain:FileNotExist', 'File not found: %s', filepath);
    end
    
    try
        load(filepath, 'samples', 'model', 'opt');
        fprintf('Load successful.\n');
    catch ME
        error('load_chain:LoadError', 'Failed to load chain: %s', ME.message);
    end
end