function progress_textbar(current_iter, total_iter, msg)
% PROGRESS_TEXTBAR Displays a simple updating text progress bar.
%   progress_textbar(current_iter, total_iter, msg)
%
%   Inputs:
%     current_iter: The current iteration number.
%     total_iter  : The total number of iterations.
%     msg         : (Optional) A message to display.

    if nargin < 3
        msg = '';
    end

    percent = 100 * (current_iter / total_iter);
    bar_length = 30;
    filled_length = round(bar_length * (current_iter / total_iter));
    
    bar = ['[' repmat('=', 1, filled_length) repmat(' ', 1, bar_length - filled_length) ']'];
    
    % Use '\r' to return to the beginning of the line
    fprintf('\r%s %6.2f%% %s', bar, percent, msg);
    
    % Print a newline when finished
    if current_iter == total_iter
        fprintf('\n');
    end
end