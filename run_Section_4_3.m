function run_Section_4_3
set(0,'DefaultAxesFontSize',14);
set(0,'DefaultLineLineWidth',2);

load('Trefethen_2000.mat');
A = Problem.A;
n = size(A,1);
numRHS = 40;
rng(34)
B = randn(n,numRHS);
tol = 1e-9;
X = A \ B;

k = 8; l = 50;
[~,errHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
figure;
    for j = 1:numel(errHarm)
        semilogy(errHarm{1,j});
        hold on
    end
hold off

k = 8; l = 25;
[~,errHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
figure;
    for j = 1:numel(errHarm)
        semilogy(errHarm{1,j});
        hold on
    end
hold off

k = 20; l = 50;
[~,errHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
figure;
    for j = 1:numel(errHarm)
        semilogy(errHarm{1,j});
        hold on
    end
hold off