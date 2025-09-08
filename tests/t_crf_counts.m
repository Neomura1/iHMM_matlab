% t_crf_counts.m
% Tests the crf_customer_counts function for correctness.

fprintf('--- Testing crf_customer_counts ---\n');
addpath('../hdp'); % Add path to the function being tested

% Test Case 1: Simple transitions
z_cell_1 = {[1; 2; 3; 2; 1]};
expected_counts_1 = [0, 1, 0;
                     1, 0, 1;
                     0, 1, 0];
counts_1 = crf_customer_counts(z_cell_1);

assert(isequal(counts_1, expected_counts_1), 'Test Case 1 Failed!');
fprintf('Test Case 1 Passed.\n');

% Test Case 2: Multiple sequences and self-loops
z_cell_2 = {[1; 1; 2], [2; 3; 3]};
expected_counts_2 = [1, 1, 0;
                     0, 0, 1;
                     0, 0, 1];
counts_2 = crf_customer_counts(z_cell_2);

assert(isequal(counts_2, expected_counts_2), 'Test Case 2 Failed!');
fprintf('Test Case 2 Passed.\n');

% Test Case 3: Empty input
z_cell_3 = {};
counts_3 = crf_customer_counts(z_cell_3);
assert(isempty(counts_3), 'Test Case 3 Failed!');
fprintf('Test Case 3 Passed.\n');

fprintf('All tests for crf_customer_counts passed successfully!\n');