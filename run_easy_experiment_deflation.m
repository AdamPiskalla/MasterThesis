% Easy experiment to show potential improvement in CG convergence by using
% deflation
% Construct matrix with given spectrum with a few eigenvalues clustered
% near 0 and deflate corresponding eigenvectors

set(0,'DefaultAxesFontSize',14);
set(0,'DefaultLineLineWidth',2);

size_matrix = 300;
[Q,~] = qr(rand(size_matrix,size_matrix));

k = 10; % number of prescribed eigenvalues
smallest_eigs = logspace(-0.05,0.05,k);

% Other eigenvalues random in interval [10,1000]
a1 = 10;
a2 = 100;
num_other = size_matrix - k;
other_eigs = a1 + (a2-a1).*rand(num_other,1);

spectrum_total = [smallest_eigs';sort(other_eigs)];
%spectrum_total = 1./spectrum_total;

% Construct A
A = Q*diag(spectrum_total)*Q';
%x_exact = ones(size_matrix,1);
b = randn(size_matrix,1);
x_exact = A\b; 

% Perform the classic and deflated conjugate gradient methods
[resvec_clas,errvec_clas,~,iter] = pcg_classic_err_coef(A,b,1e-8,[],[],[],[],x_exact);
[resvec_def5,errvec_def5,~,iter_def5] = pcg_def_err_coef(A,b,Q(:,1:5),1e-8,[],[],[],[],x_exact);
[resvec_def,errvec_def,~,iter_def] = pcg_def_err_coef(A,b,Q(:,1:k),1e-8,[],[],[],[],x_exact);
[resvec_defplus,errvec_defplus,~,iter_defplus] = pcg_def_err_coef(A,b,Q(:,1:k+5),1e-8,[],[],[],[],x_exact);

% Plot
% figure; 
% semilogy(resvec_clas,'b.');
% hold on
% semilogy(resvec_def5,'r-.')
% semilogy(resvec_def,'g--'); 
% semilogy(resvec_defplus,'k-')
% hold off
% xlabel('Iteration');
% ylabel('Relative Residual Norm');
% title('Convergence of Deflated CG');
% legend('Classic CG', 'Deflated CG (5)','Deflated CG (k)', 'Deflated CG (k+2)');

figure;
semilogy(errvec_clas,'.');
hold on
semilogy(errvec_def5,'-.');
semilogy(errvec_def, '--');
semilogy(errvec_defplus,'-');
hold off
% xlabel('Iteration')
% ylabel('A-norm of Error');
% title('Error Convergence of Deflated CG');

lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')
saveas(gcf, 'Figures/small_cluster_convergence', 'epsc');

%exportgraphics(gcf, 'easy_defl_anorm.eps', 'ContentType', 'vector')

figure; semilogy(spectrum_total,'k.')
% xlabel('Index');
% ylabel('Eigenvalue Magnitude');
% title('Eigenvalues of Matrix A');
grid on;

saveas(gcf, 'Figures/small_cluster_spectrum', 'epsc');
%exportgraphics(gcf, 'easy_defl_spectrum.eps', 'ContentType', 'vector')

%% rovnomerne spektrum
% Generate a uniform spectrum for comparison
uniform_eigs = linspace(1, 1000, size_matrix);
A_uniform = Q * diag(uniform_eigs) * Q';
x_exact_uniform = A_uniform \ b;

% Perform the classic and deflated conjugate gradient methods on the uniform spectrum
[resvec_clas_uniform, errvec_clas_uniform, ~, iter_uniform] = pcg_classic_err_coef(A_uniform, b, 1e-8, [], [], [], [], x_exact_uniform);
[resvec_def_uniform5, errvec_def_uniform5, ~, iter_def_uniform5] = pcg_def_err_coef(A_uniform, b, Q(:,1:5), 1e-8, [], [], [], [], x_exact_uniform);
[resvec_def_uniform, errvec_def_uniform, ~, iter_def_uniform] = pcg_def_err_coef(A_uniform, b, Q(:,1:k), 1e-8, [], [], [], [], x_exact_uniform);
[resvec_def_uniformplus, errvec_def_uniformplus, ~, iter_def_uniformplus] = pcg_def_err_coef(A_uniform, b, Q(:,1:k+5), 1e-8, [], [], [], [], x_exact_uniform);
% Plot results for the uniform spectrum
% figure; 
% semilogy(resvec_clas_uniform, 'b.');
% hold on;
% semilogy(resvec_def_uniform, 'g--');
% hold off;
% xlabel('Iteration');
% ylabel('Relative Residual Norm');
% title('Convergence of Deflated CG (Uniform Spectrum)');
% legend('Classic CG (Uniform)', 'Deflated CG (Uniform)');

%exportgraphics(gcf, 'uniform_defl_convergence.eps', 'ContentType', 'vector');

% Plot error convergence for the uniform spectrum
figure; 
semilogy(errvec_clas_uniform, '.');
hold on;
semilogy(errvec_def_uniform5,'-.');
semilogy(errvec_def_uniform, '--');
semilogy(errvec_def_uniformplus,'-');
hold off;
% xlabel('Iteration');
% ylabel('A-norm of Error');
% title('Error Convergence of Deflated CG (Uniform Spectrum)');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')
saveas(gcf, 'Figures/uni_convergence', 'epsc');
%exportgraphics(gcf, 'uniform_defl_error_convergence.eps', 'ContentType', 'vector');

% Plot eigenvalues for the uniform spectrum
figure; 
plot(sort(uniform_eigs), 'k.');
% xlabel('Index');
% ylabel('Eigenvalue Magnitude');
% title('Eigenvalues of Uniform Matrix A');
grid on;
saveas(gcf, 'Figures/uni_spectrum', 'epsc');
%exportgraphics(gcf, 'uniform_spectrum.eps', 'ContentType', 'vector');

%% left cluster
left = logspace(0,1,0.9*size_matrix);
rest = logspace(1,2,0.1*size_matrix);
% Construct the left cluster of eigenvalues
spectrum_left = [left sort(rest)];
A_left = Q * diag(spectrum_left) * Q';
x_exact_left = A_left \ b;

% Perform the classic and deflated conjugate gradient methods on the left cluster spectrum
[resvec_clas_left, errvec_clas_left, ~, iter_left] = pcg_classic_err_coef(A_left, b, 1e-8, [], [], [], [], x_exact_left);
[resvec_def_left5, errvec_def_left5, ~, iter_def_left5] = pcg_def_err_coef(A_left, b, Q(:,1:5), 1e-8, [], [], [], [], x_exact_left);
[resvec_def_left, errvec_def_left, ~, iter_def_left] = pcg_def_err_coef(A_left, b, Q(:,1:k), 1e-8, [], [], [], [], x_exact_left);
[resvec_def_leftplus, errvec_def_leftplus, ~, iter_def_leftplus] = pcg_def_err_coef(A_left, b, Q(:,1:k+5), 1e-8, [], [], [], [], x_exact_left);

% Plot results for the left cluster spectrum
% figure; 
% semilogy(resvec_clas_left, 'b.');
% hold on;
% semilogy(resvec_def_left, 'g--');
% hold off;
% xlabel('Iteration');
% ylabel('Relative Residual Norm');
% title('Convergence of Deflated CG (Left Cluster Spectrum)');
% legend('Classic CG (Left)', 'Deflated CG (Left)');
% set(gca, 'FontSize', 12);
% exportgraphics(gcf, 'left_cluster_defl_convergence.eps', 'ContentType', 'vector');

% Plot error convergence for the left cluster spectrum
figure; 
semilogy(errvec_clas_left, '.');
hold on;
semilogy(errvec_def_left5,'-.');
semilogy(errvec_def_left, '--');
semilogy(errvec_def_leftplus,'-');
hold off;
% xlabel('Iteration');
% ylabel('A-norm of Error');
% title('Error Convergence of Deflated CG (Left Cluster Spectrum)');
lgd = legend('0', '5', num2str(k), num2str(k+5));
title(lgd,'Number of Deflated Vectors')
saveas(gcf, 'Figures/left_cluster_defl_error_convergence', 'epsc');
%exportgraphics(gcf, 'Figures/left_cluster_defl_error_convergence.eps', 'ContentType', 'vector');

% Plot eigenvalues for the left cluster spectrum
figure; 
plot(sort(spectrum_left), 'k.');
% xlabel('Index');
% ylabel('Eigenvalue Magnitude');
% title('Eigenvalues of Left Cluster Matrix A');
grid on;
saveas(gcf, 'Figures/left_cluster_spectrum', 'epsc');

%exportgraphics(gcf, 'left_cluster_spectrum.eps', 'ContentType', 'vector');

