%% Section 4.3: Influence of Parameters k and l
% Script for the numerical experiments section of Master thesis
% Numerical Solution of a Sequence of Systems of Linear Equations
% Bc. Adam Piskalla (Faculty of Mathematics and Physics, Charles University) 
% Supervisor RNDr. Jan Papež, PhD. (Institute of Mathematics of the Czech
% Academy of Sciences)
% Prague, July 2026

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