%function run_defCG_sequence_paper
approx = 1; % Ritz
% approx = 0; % or anything else for Harmonic Ritz
use_prev = 0; % use previous solution as initial guess, yes = 1, no = anything else
set(0,'DefaultAxesFontSize',14);
set(0,'DefaultLineLineWidth',2);
%% Problem 1
%{
load("Testovací matice\bcsstk15.mat");
A = Problem.A;
n = size(A,1);
numRHS = 10; % default 10
rng(57);
B = randn(n,numRHS);
X_bcs = A\B;

opts.type = 'ict'; 
opts.droptol = 1e-3; 
L = ichol(A,opts); % trying to imitate ic(1)

k = 5;
l = 20; % default: 20
m = 30; % default: 30
tol = 1e-7;

fprintf("Solving bcsstk15. \n");
[resDefbcsHarm,errDefbcsHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,[],[],[],X_bcs); % harmonic opt
[resDefbcsRitz,errDefbcsRitz] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,approx,[],[],X_bcs); % Ritz opt
%pcg_def_multiRHS_neopt_test_gap_err(A,B,tol,k,l,L); % harmonic test neopt
%pcg_def_multiRHS_neopt_test_gap_err(A,B,tol,k,l,L,approx); % Ritz test neopt
%pcg_def_multiRHSopt_gap_err_stop(A,B,tol,k,l,L);

[~,~,~,~,P,~,~,diagForAug] = pcg_classic_err_coef(A,B(:,1),tol,m,L);
WforAug = P(:,1:m);
[resAug] = pcg_aug_err_coef(A,B(:,2),WforAug,diagForAug,tol,[],L);

% Aprec = (L \ A) / L';
% [exact_eigvec,exact_evals] = eigs(Aprec,k+10,'smallestabs');
% defspace = exact_eigvec(:,1:k);
% [resDefexact] = pcg_def_err_coef(Aprec,B(:,2),defspace,tol); % compare with deflation of exact eigenvectors
% to asi neni uplne dobre

figure;
semilogy(resDefbcsHarm{1,1},'.'); hold on;
semilogy(resAug,'-');
%semilogy(resDefexact,'.-')
for s = 2:numRHS
    semilogy(resDefbcsHarm{1,s},'--')
end
hold off
% xlabel('Iterations');
% ylabel('Relative Residual Norm');
% title('Convergence of Deflated CG for multiple right-hand sides, bcsstk15');

deflegend = arrayfun(@(j) sprintf('s = %d', j), 2:numRHS, 'UniformOutput', false);
labels = [{'s = 1 (standard PCG)', 's = 2 (AugPCG)',... %'s = 2 (DefPCG exact)'
    },deflegend];
legend(labels, 'Location', 'best');

% Compare directly harmonic Ritz and Ritz
figure;
% Plot convergence results for harmonic Ritz and Ritz methods
for s = [2 5 8]
    semilogy(errDefbcsHarm{1,s},'.'); hold on
end
ax = gca;
ax.ColorOrderIndex = 1;
for s = [2 5 8]
    semilogy(errDefbcsRitz{1,s},'--'); 
end
hold off;
% xlabel('Iterations');
% ylabel('A-Norm of Error');
% title('Convergence Comparison: Harmonic Ritz vs Ritz');
%legend({'Harmonic Ritz', 'Ritz'}, 'Location', 'best');
%}

%% Problem 2
load('Testovací matice\1138bus.mat');
A = Problem.A;
n = size(A,1);
rng(57);
numRHS = 10; % default 10
B = randn(n,numRHS);
L = ichol(A);
X_1138 = A \ B;

k = 5;
l = 20;
m = 30;
tol = 1e-7;

fprintf("Solving 1138bus. \n")
[resDef1138Harm,errDef1138Harm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,[],[],[],X_1138); % harmomic opt
[resDef1138Ritz,errDef1138Ritz] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,approx,[],[],X_1138); % Ritz opt
%pcg_def_multiRHS_neopt_test_gap_err(A,B,tol,k,l,L); % harmonic test neopt
%pcg_def_multiRHS_neopt_test_gap_err(A,B,tol,k,l,L,approx); % Ritz test neopt

[~,~,~,~,P,~,~,diagForAug] = pcg_classic_err_coef(A,B(:,1),tol,m,L);
WforAug = P(:,1:m);
[resAug] = pcg_aug_err_coef(A,B(:,2),WforAug,diagForAug,tol,[],L);

figure;
semilogy(resDef1138Harm{1,1},'.'); hold on;
%semilogy(resAug,'-');
for s = 2:numRHS
    semilogy(resDef1138Harm{1,s},'--')
end
hold off
saveas(gcf, 'Figures/bus1138_replication', 'epsc');
% xlabel('Iterations');
% ylabel('Relative Residual Norm');
% title('Convergence of Deflated CG for multiple right-hand sides, 1138bus');

% deflegend = arrayfun(@(j) sprintf('s = %d', j), 2:numRHS, 'UniformOutput', false);
% labels = [{'s = 1 (standard PCG)', 's = 2 (AugPCG)'}, deflegend];
% legend(labels, 'Location', 'best');

% Compare directly harmonic Ritz and Ritz
figure;
% Plot convergence results for harmonic Ritz and Ritz methods
for s = [2 5 8 10]
    semilogy(errDef1138Harm{1,s},':'); hold on
end
ax = gca;
ax.ColorOrderIndex = 1;
for s = [2 5 8 10]
    semilogy(errDef1138Ritz{1,s},'--'); 
end
hold off;
saveas(gcf, 'Figures/bus1138_direct_compare', 'epsc');
% xlabel('Iterations');
% ylabel('A-Norm of Error');
% title('Convergence Comparison: Harmonic Ritz vs Ritz');
%legend({'Harmonic Ritz', 'Ritz'}, 'Location', 'best');
%}
%saveas(gcf, 'Figures/small_cluster_convergence', 'epsc');