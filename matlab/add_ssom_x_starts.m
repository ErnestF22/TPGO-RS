% ADD_SSOM_X_STARTS Add ssom_x_starts.csv (num_starts starting points) to every
% instance of an EXISTING dataset, without regenerating graphs, poses or noise.
% Run from the matlab/ folder.

clc; clear; close all;

dataset_dir = "data/ssom_testdata_noisy/harder";
num_starts = 50;    % >= the largest numTestsPerInstance / num_tests_per_sigma used
d = 3;
rng(2026);          % reproducible starting points
overwrite = false;  % true: replace existing ssom_x_starts.csv files

folders = dir(fullfile(dataset_dir, "tdata_*"));
folders = folders([folders.isdir]);
for k = 1:numel(folders)
    folder_name = string(fullfile(folders(k).folder, folders(k).name));
    if ~overwrite && isfile(fullfile(folder_name, "ssom_x_starts.csv"))
        fprintf("skip %s (already has ssom_x_starts.csv)\n", folders(k).name);
        continue
    end
    n = readmatrix(fullfile(folder_name, "n.csv"));
    e = readmatrix(fullfile(folder_name, "e.csv"));
    write_ssom_x_starts(folder_name, d, n, e, num_starts);
    fprintf("%s: %d starting points (n = %d, e = %d)\n", folders(k).name, num_starts, n, e);
end
