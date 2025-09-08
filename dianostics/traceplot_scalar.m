function traceplot_scalar(samples, param_name, burnin)
% TRACEPLOT_SCALAR Plots the trace of a scalar MCMC sample.
%   traceplot_scalar(samples, param_name, burnin) creates a trace plot for
%   the specified scalar parameter contained in the 'samples' structure.
%
%   Inputs:
%     samples    : The main samples structure from ihmm_mainloop.
%     param_name : A string with the name of the parameter to plot, e.g.,
%                  'loglik', 'K_active', 'alpha', 'gamma', 'kappa'.
%     burnin     : (Optional) The number of burn-in samples. If provided,
%                  a vertical line will be drawn to indicate the end of burn-in.

    if ~isfield(samples, param_name)
        error('traceplot_scalar:InvalidParam', 'Parameter "%s" not found in samples structure.', param_name);
    end
    
    data = samples.(param_name);
    
    figure;
    plot(data);
    
    grid on;
    xlabel('Sample Number');
    ylabel(param_name, 'Interpreter', 'none'); % 'none' interpreter avoids issues with underscores
    title(['Trace Plot for ' param_name], 'Interpreter', 'none');
    
    if nargin > 2 && burnin > 0
        hold on;
        yl = ylim;
        plot([burnin burnin], yl, 'r--', 'LineWidth', 1.5);
        legend('Trace', 'End of Burn-in');
        hold off;
    end
    
    % Also show a histogram of the posterior distribution after burn-in
    figure;
    if nargin > 2 && burnin > 0
        post_burnin_data = data(burnin+1:end);
    else
        post_burnin_data = data;
    end
    
    histogram(post_burnin_data, 'Normalization', 'pdf');
    hold on;
    % Overlay a kernel density estimate
    [f, xi] = ksdensity(post_burnin_data);
    plot(xi, f, 'r-', 'LineWidth', 2);
    hold off;
    
    grid on;
    xlabel(param_name, 'Interpreter', 'none');
    ylabel('Density');
    title(['Posterior Distribution of ' param_name ' (post-burnin)'], 'Interpreter', 'none');
    legend('Histogram', 'Kernel Density Estimate');
    
end