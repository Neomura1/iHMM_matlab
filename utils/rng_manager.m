function state = rng_manager(seed_or_state)
% RNG_MANAGER Manages the random number generator for reproducibility.
%   state = rng_manager(seed_or_state) initializes the RNG.
%   If input is a scalar, it's used as a seed for 'rng(seed)'.
%   If input is a struct, it's used to restore the state with 'rng(state)'.
%   If input is 'shuffle', it re-seeds the RNG from the clock.
%   If no input, it returns the current RNG state.
%
%   Output:
%     state : The current RNG settings structure.

    if nargin == 0
        state = rng;
        return;
    end
    
    if ischar(seed_or_state) && strcmp(seed_or_state, 'shuffle')
        rng('shuffle');
    elseif isstruct(seed_or_state)
        rng(seed_or_state);
    elseif isnumeric(seed_or_state) && isscalar(seed_or_state)
        rng(seed_or_state);
    else
        error('rng_manager:InvalidInput', 'Input must be a seed, a state struct, or ''shuffle''.');
    end
    
    if nargout > 0
        state = rng;
    end
end