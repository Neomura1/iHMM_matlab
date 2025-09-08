function save_chain(filepath, samples, model, opt)
% SAVE_CHAIN Saves the MCMC samples and final model state to a .mat file.
%   save_chain(filepath, samples, model, opt) saves the essential outputs
%   of the iHMM training process.
%
%   Inputs:
%     filepath : The path to the output .mat file.
%     samples  : The structure of MCMC samples from ihmm_mainloop.
%     model    : The final state of the model.
%     opt      : The options structure used for the run, for reproducibility.

    fprintf('Saving MCMC chain to: %s\n', filepath);
    try
        save(filepath, 'samples', 'model', 'opt', '-v7.3');
        fprintf('Save successful.\n');
    catch ME
        warning('save_chain:SaveError', 'Failed to save chain: %s', ME.message);
    end
end