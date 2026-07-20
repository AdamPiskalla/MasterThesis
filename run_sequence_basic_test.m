function IterAll = run_sequence_basic_test(matrices,RHS)

total = numel(matrices); % Determine the number of matrices to process
eigvecs = cell(1, total); % Preallocate cell array for eigenvectors
eigvals = cell(1, total);

exact_sols = zeros(size(matrices{1,1},1),total);

x0 = zeros(size(matrices{1,1},1),1);
x0def = x0;
tol = 1e-9;
k = 12;
l = 20;

IterAll = zeros(4,total);
[~,eig_first_all] = eig(full(matrices{1,1}));
eig_first_all = sort(diag(eig_first_all));
figure;
semilogy(eig_first_all,'kx');title('Spectrum of the first matrix');
%% Compute eigenvectors
tic
figure;
for i =1:total
    % Compute all eigenpairs
    % [V,D] = eig(full(matrices{1,i}));

    % Compute subset of eigenpairs
    [V,D] = eigs(matrices{1,i},k+10,'smallestabs','Tolerance',1e-16); 

    [sorted_vals,idx] = sort(diag(D));
    eigvals{1,i} = sorted_vals;
    eigvecs{1,i} = V(:,idx);
    plot(sorted_vals(1:k+10));hold on;
end
hold off
title("Eigenvalues")
legend(arrayfun(@(i) sprintf('Matrix %d', i), 1:total, 'UniformOutput', false));
teigs = toc;
%fprintf("Time to calculate eigenvectors: %.1f s \n",teigs)

%% Compute exact solutions
tic
for i = 1:total
    exact_sols(:, i) = matrices{1,i} \ RHS{1,i}; % Compute exact solutions using backslash operator
end
texact = toc;
%fprintf("Time to compute exact solutions: %.1f s \n",texact)
 
%% Solution with recycling (deflating aproximate eigenvectors)
tic
[ResAllApr,ErrAllApr] = cg_def_multiRHS_nonconstMatrix_gap_err(matrices,RHS,tol,k,l,0,[],exact_sols);
trec = toc; %fprintf("Solution with recycling: %.1f s \n ",trec)
for i = 1:total
    IterAll(4,i) = size(ErrAllApr{1,i},1);
end

%%
for i = 1:total  
    % Standard CG
    [rclaszero,errclaszero,~,iterzero] = pcg_classic_err_coef(matrices{1,i},RHS{1,i},tol,0,[],[],[],exact_sols(:,i));
    IterAll(1,i) = iterzero;
    % Standard CG with previous solution as initial guess
    [rclasprev,errclasprev,xn,iterprev] = pcg_classic_err_coef(matrices{1,i},RHS{1,i},tol,0,[],[],x0,exact_sols(:,i));
    IterAll(2,i) = iterprev; 
    x0 = xn;
    
    % Deflated CG, exact eigenvectors
    WforDef = eigvecs{1,i}(:,1:k);
    [rdef,errdef,xndef,iterdef] = pcg_def_err_coef(matrices{1,i},RHS{1,i},WforDef,tol,0,[],[],x0def,exact_sols(:,i));
    IterAll(3,i) = iterdef;
    %x0def = xndef;
    
    %% Plot
    % figure;semilogy(rclaszero,'b.');hold on;semilogy(rclasprev,'g.');semilogy(rdef,'r--');semilogy(ResAllApr{1,i},'k-'); semilogy(ResAllApr_old{1,i},'m-');hold off;
    % xlabel('Iteration');
    % ylabel('Residual Norm');
    % title(['Convergence for Matrix ' num2str(i)]);
    % legend('CG Classic (Zero Initial)', 'CG Classic (Previous Solution as Initial)', 'Deflated CG Exact Eigenvectors', 'Deflated CG Approximate Eigenvectors','Deflated CG Approximate Eigenvectors (old)');

    figure;semilogy(errclaszero,':');hold on;semilogy(errclasprev,'-.');semilogy(errdef,'--');semilogy(ErrAllApr{1,i},'-');%semilogy(ErrAllApr_old{1,i},'m-'); 
    hold off;
    % xlabel('Iteration');
    % ylabel('A-norm of Error');
    %title(['Convergence for Matrix ' num2str(i) ', l = ' num2str(l)]);
    legend('CG Zero', 'CG Prev', 'DefCG Exact', 'DefCG Approx');%,'Deflated CG Approximate Eigenvectors (old)');
    % if i == 7
    %     saveas(gcf, 'Figures/nerovnom_7', 'epsc');
    % end
end