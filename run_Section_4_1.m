%% Section 4.1: Deflation of eigenvectors corresponding to smallest eigenvalues
% Script for the numerical experiments section of Master thesis
% Numerical Solution of a Sequence of Systems of Linear Equations
% Bc. Adam Piskalla (Faculty of Mathematics and Physics, Charles University) 
% Supervisor RNDr. Jan Papež, PhD. (Institute of Mathematics of the Czech
% Academy of Sciences)
% Prague, July 2026

%% Initialize
size_matrix = 300;
b = randn(size_matrix,1);
[Q,~] = qr(rand(size_matrix,size_matrix));


%% First case: small cluster of eigenvalues
k = 10; % number of clustered eigenvalues
smallest_eigs = logspace(0,0.07,k);

% Other eigenvalues random in interval [10,100]
a1 = 10;
a2 = 100;
num_other = size_matrix - k;
other_eigs = a1 + (a2-a1).*rand(num_other,1);

spectrum_clust = [smallest_eigs';sort(other_eigs)];

figure; semilogy(spectrum_clust,'k.')
xlabel('Index');
ylabel('Eigenvalue Magnitude');
title('Eigenvalues of the Matrix');
grid on;


% Construct matrix and compute reference solution
A_clust = Q*diag(spectrum_clust)*Q';
x_exact_clust = A_clust\b; 

% Compute
[resvec_clas,errvec_clas,~,iter] = pcg_classic_err_coef(A_clust,b,1e-9,[],[],[],[],x_exact_clust);
[resvec_def5,errvec_def5,~,iter_def5] = pcg_def_err_coef(A_clust,b,Q(:,1:5),1e-9,[],[],[],[],x_exact_clust);
[resvec_def,errvec_def,~,iter_def] = pcg_def_err_coef(A_clust,b,Q(:,1:k),1e-9,[],[],[],[],x_exact_clust);
[resvec_defplus,errvec_defplus,~,iter_defplus] = pcg_def_err_coef(A_clust,b,Q(:,1:k+5),1e-9,[],[],[],[],x_exact_clust);

% Plot
%{
figure; 
semilogy(resvec_clas,':');
hold on
semilogy(resvec_def5,'-.')
semilogy(resvec_def,'--'); 
semilogy(resvec_defplus,'-')
hold off
xlabel('Iteration');
ylabel('Relative Residual Norm');
title('Convergence of Deflated CG');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors');
%}

figure;
semilogy(errvec_clas,':');
hold on
semilogy(errvec_def5,'-.');
semilogy(errvec_def, '--');
semilogy(errvec_defplus,'-');
hold off
xlabel('Iteration')
ylabel('A-norm of Error');
title('Error Convergence of Deflated CG');

lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')


%% Second case: uniform spectrum

spectrum_uniform = linspace(1, 100, size_matrix);
A_uniform = Q * diag(spectrum_uniform) * Q';
x_exact_uniform = A_uniform \ b;

figure; 
plot(sort(spectrum_uniform), 'k.');
% xlabel('Index');
% ylabel('Eigenvalue Magnitude');
% title('Eigenvalues of Uniform Matrix A');
grid on;

% saveas(gcf, 'Figures/uni_spectrum', 'epsc');

% Compute
[resvec_clas_uniform, errvec_clas_uniform, ~, iter_uniform] = pcg_classic_err_coef(A_uniform, b, 1e-9, [], [], [], [], x_exact_uniform);
[resvec_def_uniform5, errvec_def_uniform5, ~, iter_def_uniform5] = pcg_def_err_coef(A_uniform, b, Q(:,1:5), 1e-9, [], [], [], [], x_exact_uniform);
[resvec_def_uniform, errvec_def_uniform, ~, iter_def_uniform] = pcg_def_err_coef(A_uniform, b, Q(:,1:k), 1e-9, [], [], [], [], x_exact_uniform);
[resvec_def_uniformplus, errvec_def_uniformplus, ~, iter_def_uniformplus] = pcg_def_err_coef(A_uniform, b, Q(:,1:k+5), 1e-9, [], [], [], [], x_exact_uniform);

% Plot results for the uniform spectrum
%{
figure; 
semilogy(resvec_clas_uniform,':');
hold on
semilogy(resvec_def_uniform5,'-.')
semilogy(resvec_def_uniform,'--'); 
semilogy(resvec_def_uniformplus,'-')
hold off
xlabel('Iteration');
ylabel('Relative Residual Norm');
title('Convergence of Deflated CG');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')
%}

% Plot error convergence for the uniform spectrum
figure; 
semilogy(errvec_clas_uniform, ':');
hold on;
semilogy(errvec_def_uniform5,'-.');
semilogy(errvec_def_uniform, '--');
semilogy(errvec_def_uniformplus,'-');
hold off;
xlabel('Iteration');
ylabel('A-norm of Error');
title('Error Convergence of Deflated CG');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')

% saveas(gcf, 'Figures/uni_convergence', 'epsc');

%% Third case: many eigenvalues acummulated on the left side of spectrum 
left = logspace(0,1,0.9*size_matrix);
rest = logspace(1,2,0.1*size_matrix);

spectrum_left = [left sort(rest)];

figure; 
plot(sort(spectrum_left), 'k.');
% xlabel('Index');
% ylabel('Eigenvalue Magnitude');
% title('Eigenvalues of Left Cluster Matrix A');
grid on;

% saveas(gcf, 'Figures/left_cluster_spectrum', 'epsc');

A_left = Q * diag(spectrum_left) * Q';
x_exact_left = A_left \ b;

% Compute
[resvec_clas_left, errvec_clas_left, ~, iter_left] = pcg_classic_err_coef(A_left, b, 1e-9, [], [], [], [], x_exact_left);
[resvec_def_left5, errvec_def_left5, ~, iter_def_left5] = pcg_def_err_coef(A_left, b, Q(:,1:5), 1e-9, [], [], [], [], x_exact_left);
[resvec_def_left, errvec_def_left, ~, iter_def_left] = pcg_def_err_coef(A_left, b, Q(:,1:k), 1e-9, [], [], [], [], x_exact_left);
[resvec_def_leftplus, errvec_def_leftplus, ~, iter_def_leftplus] = pcg_def_err_coef(A_left, b, Q(:,1:k+5), 1e-9, [], [], [], [], x_exact_left);

% Plot results for the left cluster spectrum
%{
figure; 
semilogy(resvec_clas_uniform,':');
hold on
semilogy(resvec_def_uniform5,'-.')
semilogy(resvec_def_uniform,'--'); 
semilogy(resvec_def_uniformplus,'-')
hold off;
xlabel('Iteration');
ylabel('Relative Residual Norm');
title('Convergence of Deflated CG ');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')
%}

% Plot error convergence for the left cluster spectrum
figure; 
semilogy(errvec_clas_left, ':');
hold on;
semilogy(errvec_def_left5,'-.');
semilogy(errvec_def_left, '--');
semilogy(errvec_def_leftplus,'-');
hold off;
xlabel('Iteration');
ylabel('A-norm of Error');
title('Error Convergence of Deflated CG');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')

% saveas(gcf, 'Figures/left_cluster_defl_error_convergence', 'epsc');