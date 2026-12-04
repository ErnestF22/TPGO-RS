clc;
clear;
close all;

% 1a) PW TRANSLATION DATA INPUT: R, T are the gt, Tijs_nois are the input data
testdatas = [];

d = 3;
mu = 0.0;
num_starts = 50; % starting points per instance (column j is used by repetition j, in C++ and MATLAB)

sigmas = readmatrix("data/sigmas.txt");

for ii = 1:size(sigmas,1)

    s = sigmas(ii);

    N = 5;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 5;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 6;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 6;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 7;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 7;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 8;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 8;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 9;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 9;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 10;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    N = 10;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];

    N = 11;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];

    N = 11;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];

    N = 12;
    mindeg = 2;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];

    N = 12;
    mindeg = 3;
    testdata = [];
    testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    testdata.mindeg = mindeg;
    testdata.sigma = s;
    testdatas = [testdatas, testdata];
    
    % N = 25;
    % mindeg = 3;
    % testdata = [];
    % testdata = testNetwork_params(3, N, 'banded', mindeg, 0.0, s);
    % testdata.mindeg = mindeg;
    % testdata.sigma = s;
    % testdatas = [testdatas, testdata];
end



for t = 1:size(testdatas,2)
    tdata = testdatas(t);
    num_edges = size(tdata.E, 1);
    sigma = tdata.sigma;
    folder_name = strcat("data/ssom_testdata_noisy/harder/", ...
         "tdata_n", string(tdata.NNodes), ...
         "_mindeg", string(tdata.mindeg), ...
         "_sigma", sprintf( '%03d', sigma*100 ));
    [status, msg, msgID] = mkdir(folder_name);
    %edges
    % save('poc2degree_data/R_gt.mat', "R_globalframe")
    varEdges = tdata.E;
    writematrix(varEdges, ...
        convertStringsToChars(strcat(folder_name, "/edges.csv")), 'Delimiter', ',')
    %tijs
    Tijs = G2T(tdata.gijtruth);
    for ee = 1:num_edges
        Tijs(:,ee) = Tijs(:,ee) / tdata.lambdaijtruth(1,ee);
    end

    Tijs_nois = G2T(tdata.gij);
    Tijs_nois = Tijs_nois + sigma*randn(size(Tijs_nois)); % zero-mean Gaussian noise, std sigma
    for ee = 1:num_edges
        Tijs_nois(:,ee) = Tijs_nois(:,ee) / tdata.lambdaij(1,ee);
    end
    
    writematrix(Tijs_nois, ...
        convertStringsToChars(strcat(folder_name, "/tijs.csv")), 'Delimiter', ',')
    writematrix(Tijs, ...
        convertStringsToChars(strcat(folder_name, "/tijs_truth.csv")), 'Delimiter', ',')
    %gt
    gt_truth_vec = [vec(G2R(tdata.gitruth)); vec(G2T(tdata.gitruth)); vec(tdata.lambdaijtruth)];
    writematrix(gt_truth_vec, convertStringsToChars(strcat(folder_name, "/Xgt_truth.csv")))
    gt_vec = [vec(G2R(tdata.gi)); vec(G2T(tdata.gi)); vec(tdata.lambdaij)];
    writematrix(gt_vec, convertStringsToChars(strcat(folder_name, "/Xgt.csv")))
    %n
    n = tdata.NNodes;
    writematrix(n, convertStringsToChars(strcat(folder_name, "/n.csv")))
    %num edges
    e = tdata.NEdges;
    writematrix(e, convertStringsToChars(strcat(folder_name, "/e.csv")))
    % starting points: ssom_x_starts.csv (one per column) + ssom_x_start.csv (= column 1)
    write_ssom_x_starts(folder_name, d, tdata.NNodes, e, num_starts);
end

