function run_sequence_Trefethen
load('Trefethen_2000.mat');
A = Problem.A;
%A = gallery('poisson',35);
n = size(A,1);

numRHS = 40;
rng(34)
B = randn(n,numRHS);

k = 20;
l = 50;
tol = 1e-9;
[V,D] = eigs(A,k,'smallestabs');

X = A \ B; % Solve the linear system A*X = B

[resHarm,errHarm,iterHarm] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],0,[],[],X);
% [resRitz, errRitz,iterRitz] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,[],1,[],[],X);

figure;
    for j = 1:numel(errHarm)
        semilogy(errHarm{1,j});
        hold on
    end
hold off
saveas(gcf, 'Figures/Tref_k20_l50', 'epsc');
%hold on;plot(iterRitz,'rx');hold off

% fprintf('Harmonic Stop, k = %i, l = %i \n',k,l)
%[~,~,~,~,stop_Ritz,stop_gap]=pcg_def_multiRHSopt_gap_err_stop(A,B,tol,k,l,[],0,[],[],X);
% % 
%figure;plot(iterHarm,'kx','MarkerSize',10);hold on; plot(stop_Ritz,iterHarm(stop_Ritz),'b>','MarkerSize',20); plot(stop_gap,iterHarm(stop_gap),'r<','MarkerSize',20);hold off
% title(['k = ',num2str(k),', l = ',num2str(l)])
%saveas(gcf, 'Figures/Tref_stop_k30_l80', 'epsc');


% fprintf('Ritz \n')
% pcg_def_multiRHSopt_gap_err_stop(A,B,tol,k,l,[],1,[],[],X);

%[rdefex,errdefex] = pcg_def_err_coef(A,B(:,numRHS),V,tol,0,[],[],[],X(:,numRHS));
%figure; semilogy(errdefex,'--')

%pcg_def_multiRHSopt_gap_err_stop(A,B,tol,k,l,[],0);

% figure;
% for s = [4 11 18 25]
%     semilogy(errHarm{1,s},':'); hold on;
% end
% ax = gca;
% ax.ColorOrderIndex = 1;
% for s = [4 11 18 25]
%     semilogy(errRitz{1,s},'--'); hold on;
% end 
% hold off
% saveas(gcf, 'Figures/Trefethen_direct_compare_k8_l25', 'epsc');

