function [alpha, gamma, kappa] = resample_hyperparams(model, opt)
% RESAMPLE_HYPERPARAMS Resamples the hyper-parameters alpha, gamma, and kappa.
% (The rest of the docstring is unchanged)

    % Keep current values
    alpha = model.alpha;
    gamma = model.gamma;
    kappa = model.kappa;

    % Exit if resampling is not enabled
    if ~isfield(opt, 'resample_hyperparams') || ~opt.resample_hyperparams
        return;
    end
    
    % --- 1. Resample alpha ---
    if isfield(opt, 'hyperpriors') && isfield(opt.hyperpriors, 'alpha')
        [a_alpha, b_alpha] = opt.hyperpriors.alpha;
        
        n_jk = model.counts;
        m_jk = crf_table_counts(n_jk, model.alpha, model.kappa);
        
        N_j = sum(n_jk, 2);
        M_j = sum(m_jk, 2);
        
        x = zeros(size(M_j));
        for j = 1:numel(M_j)
            if N_j(j) > 0; x(j) = betarnd(model.alpha + 1, N_j(j)); end
        end
        
        num_restaurants = sum(N_j > 0);
        posterior_shape = a_alpha + sum(M_j);
        posterior_rate = b_alpha - sum(log(x(x>0)));
        
        if num_restaurants > 0 && posterior_rate > 0
            pi_x_num = posterior_shape - 1;
            pi_x_den = num_restaurants * posterior_rate;
            if pi_x_num > 0 && pi_x_den > 0
                 pi_x = pi_x_num / (pi_x_den + pi_x_num);
                 if rand() < pi_x; posterior_shape = posterior_shape - 1; end
            end
        end
        
        if posterior_shape > 0 && posterior_rate > 0
           alpha = gamrnd(posterior_shape, 1 / posterior_rate);
        end
    end

    % --- 2. Resample gamma ---
    if isfield(opt, 'hyperpriors') && isfield(opt.hyperpriors, 'gamma')
        [a_gamma, b_gamma] = opt.hyperpriors.gamma;
        
        if ~exist('m_jk', 'var'); m_jk = crf_table_counts(model.counts, model.alpha, model.kappa); end
        
        M_dot_k = sum(m_jk, 1);
        M_dot_dot = sum(M_dot_k);
        K = model.K_active;
        
        if M_dot_dot > 0
            eta = betarnd(gamma + 1, M_dot_dot);
            
            pi_eta_num = a_gamma + K - 1;
            pi_eta_den_term = b_gamma - log(eta);

            if pi_eta_den_term > 0
                pi_eta_den = M_dot_dot * pi_eta_den_term;
                pi_eta = pi_eta_num / (pi_eta_num + pi_eta_den);
                
                if rand() < pi_eta
                    posterior_shape = a_gamma + K;
                else
                    posterior_shape = a_gamma + K - 1;
                end
                posterior_rate = pi_eta_den_term;

                if posterior_shape > 0 && posterior_rate > 0
                    gamma = gamrnd(posterior_shape, 1 / posterior_rate);
                end
            end
        end
    end

    % --- 3. Resample kappa ---
    if model.kappa > 0 && isfield(opt, 'hyperpriors') && isfield(opt.hyperpriors, 'kappa')
        [a_kappa, b_kappa] = opt.hyperpriors.kappa;
        
        if ~exist('N_j', 'var'); N_j = sum(model.counts, 2); end

        rho_j = zeros(size(N_j));
        for j=1:numel(N_j)
            if N_j(j)>0; rho_j(j) = betarnd(model.kappa+1, N_j(j)); end
        end
        
        if ~exist('m_jk', 'var'); m_jk = crf_table_counts(model.counts, model.alpha, model.kappa); end
        m_jj = diag(m_jk);

        posterior_shape = a_kappa + sum(m_jj);
        posterior_rate = b_kappa - sum(log(rho_j(rho_j>0)));

        if posterior_shape > 0 && posterior_rate > 0
           kappa = gamrnd(posterior_shape, 1 / posterior_rate);
        end
    end
end