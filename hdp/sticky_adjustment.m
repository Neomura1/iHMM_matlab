function adj = sticky_adjustment(kappa, K)
% STICKY_ADJUSTMENT Converts the sticky kappa parameter to a bias matrix.
%   adj = sticky_adjustment(kappa, K) creates a K x K matrix with the
%   stickiness parameter 'kappa' on the diagonal and zeros elsewhere. This
%   matrix can be directly added to the Dirichlet parameters for sampling
%   transition probabilities.
%
%   Inputs:
%     kappa : The scalar stickiness parameter.
%     K     : The number of states (dimension of the matrix).
%
%   Output:
%     adj   : A K x K matrix representing the self-transition bias.

    if kappa == 0
        adj = zeros(K, K);
    else
        adj = diag(repmat(kappa, 1, K));
    end
end