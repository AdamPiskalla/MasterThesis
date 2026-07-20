function [ResAll,ErrAll,thetas,W,Ritz_vals] = cg_def_multiRHS_nonconstMatrix_gap_err(matrices,RHS,tol,k,l,approx_type,eVecs,exact_sols)
% [ResAll,ErrAll,thetas] = cg_def_multiRHSopt_nonconstant_eigvecs_err(matrices,RHS,tol,k,l,approx_type (0 for harmonic, 1 for Ritz),eVecs,exact_sols)

%% Info
% Deflated CG for multiple systems with different matrices
% Based on Saad et al 2000, Algorithm 5.3
% Harmonic Ritz aproximation of eigenvectors

% Input:
% matrices set of SPD matrix;
% RHS has in columns consecutive right-hand sides; 
% tol stopping criterion for CG (relative residuum);
% k dimension of deflation subspace W; 
% l number of stored direction vectors p used for eigenspace approximation;
% eVecs (optional) exact eigenvectors to check the quality of approximate
% eigenvectors in W
% exact_sols exact solutions for computation of error

% Output:
% ResAll relative residuum vectors for each system
% ErrAll vectors of A-norm of error for each system
% thetas principle angles between W and eVecs for each system

%% Process input and initialise
n = size(matrices{1,1},1);
B = cell2mat(RHS);
nu = size(B,2); % Number of right hand sides
x0 = zeros(n,1); % Initial guess

Ritz_approx = (nargin >= 6) && isequal(approx_type, 1);
computeAngles = (nargin >= 7) && ~isempty(eVecs);
if computeAngles
    thetas = zeros(k,nu); % Angles between exact and approximate eigenvectors
else
    thetas = [];
end 
computeError = (nargin >=8) && ~isempty(exact_sols);
if computeError
    ErrAll = cell(1,nu);
    x_exact = exact_sols(:,1);
else
    x_exact = [];
end

ResAll = cell(1, nu); % Residuals for each system

%% First system: standard PCG
A = matrices{1,1};
b = B(:,1);
[resvec,errvec,~,~,P] = pcg_classic_err_coef(A,b,tol,l,[],[],x0,x_exact);
ResAll{1,1} = resvec;
if computeError
    ErrAll{1,1} = errvec;
end

%% Prepare for second system
% Initialize
A = matrices{1,2};

W = []; % approximate eigenvectors
Pl = P(:,1:l); % cut, since P has l+1 columns
Z = [W Pl]; % (5.2)  
AZ = A*Z;

% Matrix F and G (5.4)
if Ritz_approx
    G = Z'*AZ;
    F = Z'*Z;
else
    F = Z'*AZ; 
    G = AZ'*AZ;
end

%% Subsequent systems
for s = 2:nu
    % (Harmonic) Ritz approximation
    %[Y,~] = eigs(G,F,k,'smallestabs');
    [Yfull, D] = eig(G,F,"qz");      
    Ritz_temp = diag(D);             % column vector of eigenvalues

    % Sort by ascending eigenvalue and reorder eigenvectors
    [Ritz_vals, ind] = sort(Ritz_temp);
    Ysorted = Yfull(:, ind);      % columns correspond to increasing eigenvalues
    Y = Ysorted(:,1:k);

    % Update W (5.5) and compute angle
    W = Z*Y;
    if computeAngles
        for j = 1:k
            thetas(j,s) = subspace(eVecs{1,s}(:,j),W(:,j));
        end
    end
        
    % Solve s-th system with deflation
    b = B(:,s);
    if computeError
        x_exact = exact_sols(:,s);
    end
      
    [resvec, errvec, ~, ~, P] = pcg_def_err_coef(A, b, W,tol,l,[],[],[],x_exact);
    ResAll{1,s} = resvec;
    if computeError; ErrAll{1,s} = errvec; end
    Pl = P(:,1:l);
    
    % Prepare for next system
    if s < nu % (do not compute after the last system is solved)
        A = matrices{1,s+1};
        Z = [W Pl]; % (5.2)
        AZ = A*Z;
        if Ritz_approx
            G = Z'*AZ;
            F = Z'*Z;
        else
            F = Z'*AZ; 
            G = AZ'*AZ;
        end
    end
end

%% Plot
%{ 
figure;
for j = 1:numel(ResAll)
    semilogy(ResAll{1,j}); 
    hold on;
end
xlabel('Iteration'); ylabel('Residual norm');
title("Deflated CG for multiple RHS, harmonic Ritz")
legend(arrayfun(@(j) sprintf('s = %d', j), 1:nu, 'UniformOutput', false));
hold off;

if computeError
    figure;
    for j = 1:numel(ErrAll)
        semilogy(ErrAll{1,j});
        hold on
    end
    xlabel('Iteration'); ylabel('A-norm of error');
    title("Deflated CG for multiple RHS, harmonic Ritz")
    legend(arrayfun(@(j) sprintf('s = %d', j), 1:nu, 'UniformOutput', false));
    hold off;        
end

if computeAngles
    figure;
    semilogy(thetas)
    xlabel('Number of system'); ylabel('Angle between subspaces');
    title("Accuracy of approximate eigenspace, harmonic Ritz")
end
%}
end