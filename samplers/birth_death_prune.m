function model = birth_death_prune(model, opt)
% BIRTH_DEATH_PRUNE Prunes unused states from the model.
%   model = birth_death_prune(model, opt) identifies and removes states
%   that are no longer in use, ensuring the model remains compact. It then
%   re-indexes all related model components to be consistent.
%
%   Inputs:
%     model : The current model state.
%     opt   : Options structure, might contain pruning thresholds, e.g.,
%             opt.prune_min_count.
%
%   Outputs:
%     model : The pruned model with a potentially smaller state space and
%             re-indexed components (z, counts, Pi, theta, beta, active).
%
%   A state is considered unused if it has no incoming or outgoing
%   transitions in the `counts` matrix. This function handles the re-indexing
%   of all affected data structures.

    % --- 1. Identify states to keep ---
    % A state is kept if it has at least one incoming or outgoing transition.
    % This is determined from the customer counts matrix `n_jk`.
    
    counts = model.counts;
    
    % Check for rows and columns that are all zero.
    is_used = (sum(counts, 1) > 0) | (sum(counts, 2)' > 0);
    
    % An alternative, more stringent threshold could be used from `opt`,
    % e.g., prune if total counts for a state are below `opt.prune_min_count`.
    if isfield(opt, 'prune_min_count')
        total_counts_per_state = sum(counts, 1) + sum(counts, 2)';
        is_used = is_used & (total_counts_per_state >= opt.prune_min_count);
    end

    % Use the actual size of the counts matrix as the "before" state count.
    % `model.K_active` may underestimate the true number of columns/rows
    % in `counts` if the bookkeeping of active states has not yet been
    % reconciled. Relying on `K_active` would cause this function to think
    % no pruning is necessary and leave `counts`, `Pi`, and `theta` with
    % stale extra entries, leading to dimension mismatches downstream.
    num_states_before = size(counts, 1);
    states_to_keep_indices = find(is_used);
    num_states_after = numel(states_to_keep_indices);

    % If no states are pruned, we can return early.
    if num_states_before == num_states_after
        return;
    end
    
    if opt.verbose && num_states_before > num_states_after
        fprintf('\nPruning states: %d -> %d\n', num_states_before, num_states_after);
    end

    % --- 2. Create a mapping from old state indices to new ones ---
    % This map is crucial for re-indexing everything consistently.
    % old_idx_map(old_index) = new_index
    old_idx_map = zeros(1, num_states_before);
    old_idx_map(states_to_keep_indices) = 1:num_states_after;

    % --- 3. Re-index and resize model components ---
    
    % a) Prune `counts` matrix
    model.counts = model.counts(states_to_keep_indices, states_to_keep_indices);
    
    % b) Prune `Pi` matrix (if it exists and is consistent)
    if isfield(model, 'Pi') && size(model.Pi, 1) == num_states_before
        model.Pi = model.Pi(states_to_keep_indices, states_to_keep_indices);
    end
    
    % c) Prune `theta` cell array
    model.theta = model.theta(states_to_keep_indices);
    
    % d) Prune `beta` vector
    % This is tricky. If beta comes from a truncated stick-breaking, we should
    % prune it. If it's dynamically grown by the beam sampler, it should
    % also be pruned to match the active set.
    if numel(model.beta) >= num_states_before
       model.beta = model.beta(states_to_keep_indices);
       % It's good practice to re-normalize beta after pruning
       model.beta = model.beta / sum(model.beta);
    end
    
    % e) Update `active` flag vector
    model.active = true(1, num_states_after);
    
    % f) Update `K_active`
    model.K_active = num_states_after;
    
    % g) Re-label state sequences `z` (this can be the most expensive step)
    for j = 1:numel(model.z)
        if ~isempty(model.z{j})
            % Apply the map. Any state that was pruned will map to 0.
            % We must ensure no states map to 0, which shouldn't happen if
            % `is_used` is calculated correctly from counts derived from z.
            new_z_j = old_idx_map(model.z{j});
            if any(new_z_j == 0)
                % This indicates a bug or inconsistency. A state in `z`
                % was not reflected in the `counts` matrix.
                error('birth_death_prune:Inconsistency', ...
                    'A state present in z was pruned. Check consistency between z and counts.');
            end
            model.z{j} = new_z_j'; % Ensure it's a column vector
        end
    end
end