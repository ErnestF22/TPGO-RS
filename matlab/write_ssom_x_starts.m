function write_ssom_x_starts(folder_name, d, n, e, num_starts)
% WRITE_SSOM_X_STARTS Write num_starts random starting points for one instance.
%
% Output: <folder_name>/ssom_x_starts.csv, a (d*d*n + d*n + e) x num_starts matrix.
% Column j is the starting point of repetition j, in the vectorized layout
% [vec(R); vec(T); lambdas], with R random in SO(d)^n, T uniform in [0,10]^(d x n)
% and lambdas = 1. Both the C++ runners (readStartingPtFromFile 1) and the MATLAB
% runner (read_from_file = true) use column j for repetition j, so the two
% implementations start from the same points.
%
% For backward compatibility, column 1 is also written to ssom_x_start.csv.

x_starts = zeros(d*d*n + d*n + e, num_starts);
for jj = 1:num_starts
    R_initguess = randrot_som(d, n);
    transl_initguess = 10 * rand(d, n);
    lambdas_initguess = ones(e, 1);
    x_starts(:, jj) = [R_initguess(:); transl_initguess(:); lambdas_initguess(:)];
end

writematrix(x_starts, convertStringsToChars(strcat(folder_name, "/ssom_x_starts.csv")), 'Delimiter', ',')
writematrix(x_starts(:, 1), convertStringsToChars(strcat(folder_name, "/ssom_x_start.csv")))
end
