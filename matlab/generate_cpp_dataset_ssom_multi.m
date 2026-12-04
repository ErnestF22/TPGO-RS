clc;
clear;
close all;

% GENERATE_CPP_DATASET_SSOM_MULTI  Synthetic instances for the C++ (and MATLAB) tests.
%
% For every sigma in data/sigmas.txt, every N in Ns and every mindeg in mindegs,
% num_instances independent instances are generated (new graph, ground truth and
% noise each time). Each instance is written to
%   <output_dir>/tdata_n<N>_mindeg<D>_sigma<100*sigma, 3 digits>_i<instance, 2 digits>/
% with edges.csv, tijs.csv, tijs_truth.csv, Xgt.csv, Xgt_truth.csv, n.csv, e.csv,
% ssom_x_starts.csv (num_starts starting points, one per column) and
% ssom_x_start.csv (= column 1).
% The C++ runners append the "_iXX" suffix to their result folder names, and the
% plot script averages over the instances of each (N, mindeg, sigma).

%% Parameters
d = 3;
Ns = 5:12;
mindegs = [2, 3];
num_instances = 50;   % instances per (N, mindeg, sigma)
num_starts = 50;      % starting points per instance (column j is used by repetition j, in C++ and MATLAB)
output_dir = "data/ssom_testdata_noisy/multi" + num_instances;
seed = 2026;          % fixed seed: the dataset can be regenerated exactly

sigmas = readmatrix("data/sigmas.txt");
rng(seed);

if isfolder(output_dir)
    error("%s already exists: remove it or change output_dir", output_dir);
end
mkdir(output_dir);

%% Generation
for ii = 1:numel(sigmas)
    sigma = sigmas(ii);
    for N = Ns
        for mindeg = mindegs
            for kk = 1:num_instances
                tdata = testNetwork_params(d, N, 'banded', mindeg, 0.0, sigma);
                tdata.mindeg = mindeg;
                tdata.sigma = sigma;
                folder_name = strcat(output_dir, "/", ...
                    "tdata_n", string(N), ...
                    "_mindeg", string(mindeg), ...
                    "_sigma", sprintf('%03d', round(sigma*100)), ...
                    "_i", sprintf('%02d', kk - 1));
                write_instance(tdata, folder_name, d, num_starts);
            end
            fprintf("sigma %.2f, N %d, mindeg %d: %d instances\n", sigma, N, mindeg, num_instances);
        end
    end
end

%% Local functions
function write_instance(tdata, folder_name, d, num_starts)
    mkdir(folder_name);
    num_edges = size(tdata.E, 1);
    sigma = tdata.sigma;

    % edges
    writematrix(tdata.E, convertStringsToChars(strcat(folder_name, "/edges.csv")), 'Delimiter', ',')

    % tijs (unit directions): noiseless and noisy
    Tijs = G2T(tdata.gijtruth);
    for ee = 1:num_edges
        Tijs(:,ee) = Tijs(:,ee) / tdata.lambdaijtruth(1,ee);
    end
    Tijs_nois = G2T(tdata.gij);
    Tijs_nois = Tijs_nois + sigma*randn(size(Tijs_nois)); % zero-mean Gaussian noise, std sigma
    for ee = 1:num_edges
        Tijs_nois(:,ee) = Tijs_nois(:,ee) / tdata.lambdaij(1,ee);
    end
    writematrix(Tijs_nois, convertStringsToChars(strcat(folder_name, "/tijs.csv")), 'Delimiter', ',')
    writematrix(Tijs, convertStringsToChars(strcat(folder_name, "/tijs_truth.csv")), 'Delimiter', ',')

    % ground truth
    gt_truth_vec = [vec(G2R(tdata.gitruth)); vec(G2T(tdata.gitruth)); vec(tdata.lambdaijtruth)];
    writematrix(gt_truth_vec, convertStringsToChars(strcat(folder_name, "/Xgt_truth.csv")))
    gt_vec = [vec(G2R(tdata.gi)); vec(G2T(tdata.gi)); vec(tdata.lambdaij)];
    writematrix(gt_vec, convertStringsToChars(strcat(folder_name, "/Xgt.csv")))

    % sizes
    writematrix(tdata.NNodes, convertStringsToChars(strcat(folder_name, "/n.csv")))
    e = tdata.NEdges;
    writematrix(e, convertStringsToChars(strcat(folder_name, "/e.csv")))

    % starting points: ssom_x_starts.csv (one per column) + ssom_x_start.csv (= column 1)
    write_ssom_x_starts(folder_name, d, tdata.NNodes, e, num_starts);
end
