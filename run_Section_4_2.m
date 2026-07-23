%% Section 4.2: Harmonic Ritz vs. Ritz Approximation
% Script for the numerical experiments section of Master thesis
% Numerical Solution of a Sequence of Systems of Linear Equations
% Bc. Adam Piskalla (Faculty of Mathematics and Physics, Charles University) 
% Supervisor RNDr. Jan Papež, PhD. (Institute of Mathematics of the Czech
% Academy of Sciences)
% Prague, July 2026

%% Matrix 1138 bus
load('1138bus.mat');
A = Problem.A;
n = size(A,1);
rng(57);
numRHS = 10; % default 10
B = randn(n,numRHS);
L = ichol(A);
X_1138 = A \ B;

k = 5;
l = 20;
tol = 1e-7;

%% Harmonic Ritz approximation
% Compute (approximate) solutions using harmonic Ritz approximation of eigenvectors (7th input argument = 0)
[resDef1138Harm,errDef1138Harm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,0,[],[],X_1138);
figure;
semilogy(resDef1138Harm{1,1},':'); hold on;
for s = 2:numRHS
    semilogy(resDef1138Harm{1,s},'--')
end
hold off
xlabel('Iterations');
ylabel('Relative Residual Norm');
title('Convergence of Deflated CG for Multiple Right-Hand Sides, 1138bus');

%% Ritz appoximation
% Compute (approximate) solutions using Ritz approximation of eigenvectors (7th input argument = 1)
[resDef1138Ritz,errDef1138Ritz] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,1,[],[],X_1138);

% Compare directly harmonic Ritz and Ritz
figure;
for s = [2 5 8 10]
    semilogy(errDef1138Harm{1,s},':'); hold on
end
ax = gca;
ax.ColorOrderIndex = 1;
for s = [2 5 8 10]
    semilogy(errDef1138Ritz{1,s},'--'); 
end
hold off;
xlabel('Iterations');
ylabel('A-Norm of Error');
title('Convergence Comparison: Harmonic Ritz (dotted) vs Ritz (dashed), 1138 bus');

%% Trefethen 2000
load('Trefethen_2000.mat');
A = Problem.A;
n = size(A,1);
numRHS = 30;
rng(34)
B = randn(n,numRHS);
k = 8;
tol = 1e-9;
X = A \ B;

for l = [25 50]
    [~,errHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X); % harmonic Ritz
    [~, errRitz] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],1,[],[],X); % Ritz
    figure;
    for s = [4 11 18 25]
        semilogy(errHarm{1,s},':'); hold on;
    end
    ax = gca;
    ax.ColorOrderIndex = 1;
    for s = [4 11 18 25]
        semilogy(errRitz{1,s},'--'); hold on;
    end 
    hold off
    xlabel('Iterations');
    ylabel('A-Norm of Error');
    title(['Convergence Comparison: Harmonic Ritz (dotted) vs Ritz (dashed), Trefethen 2000, l = ',num2str(l)]);
end