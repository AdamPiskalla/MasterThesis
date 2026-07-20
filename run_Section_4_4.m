function run_Section_4_4
set(0,'DefaultAxesFontSize',14);
set(0,'DefaultLineLineWidth',2);

load('Trefethen_2000.mat');
A = Problem.A;
n = size(A,1);

numRHS = 40;
rng(34)
B = randn(n,numRHS);
X = A \ B; 
tol = 1e-9;

%% Reference setting to fit the criteria
k = 8;
l = 50;

[~,~,iterHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
figure;plot(iterHarm,'kx','MarkerSize',10);
title(['Reference, k = ',num2str(k),', l = ',num2str(l)])
% Gives criteria eps1 = 0.05; eps2 = 0.2; see script pcg_def_multiRHSopt_gap_err_stop


%% Other values of parameters
k = 8; l = 15;
% k = 8; l = 25;
% k = 8; l = 80;
% k = 20; l = 50;
% k = 30; l = 50;
% k = 30; l = 80;

[~,~,iterHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
[~,~,~,~,stop_Ritz,stop_gap]=pcg_def_multiRHSopt_gap_err_stop(A,B,tol,k,l,[],0,[],[],X);

figure;
plot(iterHarm,'kx','MarkerSize',10);hold on;
plot(stop_Ritz,iterHarm(stop_Ritz),'b>','MarkerSize',20);
plot(stop_gap,iterHarm(stop_gap),'r<','MarkerSize',20);hold off
title(['k = ',num2str(k),', l = ',num2str(l)])