function [ResAll,ErrAll,IterAll,thetas] = pcg_def_multiRHSopt_gap_err(A,B,tol,k,l,L,approx_type,use_prev_sol,eVecs,exact_sols)
% [ResAll,ErrAll,thetas] = cg_def_multiRHSopt_eVecsDiff(A,B,tol,k,l,L,approx_type (0 for harmonic, 1 for Ritz),use_prev_sol (1 for yes),eVecs,exact_sols)

%% Info
% Deflated CG for multiple right-hand sides
% Based on Saad et al 2000, Algorithm 5.3
% Harmonic Ritz aproximation of eigenvectors

% Input:
% A SPD matrix; 
% B has in columns consecutive right-hand sides; 
% tol stopping criterion for CG (relative residuum);
% k dimension of deflation subspace W; 
% l number of stored direction vectors p used for Ritz approximation;
% L incomplete Cholesky decomposition as preconditioner;
% eVecs (optional) exact eigenvectors to check the quality of approximate
% eigenvectors in W;
% exact_sols exact solutions for computation of error

% Output:
% ResAll relative residuum vectors for each RHS
% ErrAll vectors of A-norm of error for each system
% thetas principle angles between W and eVecs for each system

%% Process input and initialise
n = size(A,1);
nu = size(B,2); % Number of right hand sides
x0 = zeros(n,1); % Initial guess
ResAll = cell(1, nu); % Residuals for each system
IterAll = zeros(nu,1);

if nargin < 6 || isempty(L);  L = speye(n); end
Ritz_approx = (nargin >= 7) && isequal(approx_type,1);
use_prev = (nargin >= 8) && isequal(use_prev_sol,1);
computeAngles = (nargin >= 9) && ~isempty(eVecs);
if computeAngles
    thetas = zeros(nu-1,1); % Angles between exact and approximate eigenvectors
else
    thetas = [];
end 
computeError = (nargin >=10) && ~isempty(exact_sols);
if computeError
    ErrAll = cell(1,nu);
    x_exact = exact_sols(:,1);
else
    x_exact = [];
end

%% First system: standard PCG
b = B(:,1);
[resvec,errvec,xn,iter,P,alpha_vec,beta_vec,d_vec] = pcg_classic_err_coef(A,b,tol,l,L,[],x0,x_exact);
ResAll{1,1} = resvec;
if computeError
    ErrAll{1,1} = errvec;
end
if use_prev
    x0 = xn;
end
IterAll(1) = iter;
% Initialize
W = [];
AW = [];
MinvAW = [];

Pl = P(:,1:l);
MinvAPl = L' \ (L \ (A*Pl));

if Ritz_approx
    G = diag(d_vec);
    LTZ = L'*Pl;
    F = LTZ'*LTZ;
else
    F = diag(d_vec); % (5.8)

    % Matrix G^tilde (Thm 5.2)
    len = length(alpha_vec);

    main_diag  = (d_vec ./ alpha_vec) .* (1 + beta_vec);
    other_diag = - d_vec(2:len) ./ alpha_vec(1:len-1);

    G = diag(main_diag) + ...
        diag(other_diag, 1) + ...
        diag(other_diag, -1);
end
% Subsequent systems
for s = 2:nu
    % (Harmonic) Ritz approximation
    % [Y,~] = eigs(G,F,k,"smallestabs");
    [Yfull, D] = eig(G,F,"qz");      
    Ritz_temp = diag(D);             % column vector of eigenvalues

    %Sort by ascending eigenvalue and reorder eigenvectors
    [Ritz_vals, ind] = sort(Ritz_temp);
    Ysorted = Yfull(:, ind);      % columns correspond to increasing eigenvalues
    Y = Ysorted(:,1:k);
    
    % Update W (5.5) and compute angle
    W = [W Pl]*Y;
    if computeAngles
        thetas(s-1) = subspace(eVecs,W); % Largest principal angle between subspaces
    end
    
    % Update AW (5.9)
    MinvAW = [MinvAW MinvAPl]*Y;
    AW = [AW A*Pl]*Y;
    WTAW = W'*AW;
        
    % Solve s-th system with deflation
    b = B(:,s);
    if computeError; x_exact = exact_sols(:,s); end

    [resvec,errvec,xn,iter,P,alpha_vec,beta_vec,d_vec,Delta] = pcg_def_err_coef(A,b,W,tol,l,L,[],x0,x_exact);
    if use_prev
        x0 = xn;
    end 
    ResAll{1,s} = resvec;
    if computeError; ErrAll{1,s} = errvec; end
    IterAll(s) = iter;
    Pl = P(:,1:l);
    Z = [W Pl];
    
    % Computation of APl (5.6)
    Ll = spdiags([-1./alpha_vec 1./alpha_vec],-1:0,l+1,l);
    Ul = diag(ones(l+1,1)) - diag(beta_vec,1);
    MinvAPl = (W*Delta + P*Ul)*Ll;
    
    if Ritz_approx
        G = [WTAW zeros(k,l); zeros(l,k) diag(d_vec)];
        LTZ = L'*Z;
        F = LTZ'*LTZ;
    else
    % Update F (5.8)
        F = [WTAW zeros(k,l); zeros(l,k) diag(d_vec)];

    % Update G (5.7)
        len = length(alpha_vec);
        main_diag  = (d_vec ./ alpha_vec) .* (1 + beta_vec);
        other_diag = - d_vec(2:len) ./ alpha_vec(1:len-1);
        Gtilde = diag(main_diag) + diag(other_diag, 1) + diag(other_diag, -1);
        
        WTAWDeltaL = WTAW*Delta*Ll;
        G11 = AW'*MinvAW;
        G = [G11 WTAWDeltaL; WTAWDeltaL' Gtilde];
    end
    % Checks
    % Z = [W Pl];
    % AZ = A*Z;
    % Fbrute = Z'*AZ;
    % checkF = norm(Fbrute-F,'fro')/norm(F,'fro');
    % Ghelp = L' \( L \ AZ);
    % Gbrute = AZ'*Ghelp;
    % checkG = norm(Gbrute-G,'fro')/norm(G,'fro');
    % if  checkF > 1e-13 || checkG> 1e-13
    %     fprintf('System %d, problem detected, check F = %.2e, check G = %.2e.\n'...
    %         ,s,checkF, checkG)
    % else 
    %     fprintf('System %d, checks OK.\n', s)
    % end
end

%%
%{
if computeError
    figure;
    for j = 1:numel(ErrAll)
        semilogy(ErrAll{1,j});
        hold on
    end
    xlabel('Iteration'); ylabel('A-norm of error');
    if Ritz_approx
        title(['Deflated CG for multiple RHS, Ritz, k = ' num2str(k) ', l = ' num2str(l)])
    else
        title(['Deflated CG for multiple RHS, harmonic Ritz, k = ' num2str(k) ', l = ' num2str(l)])
    end
    legend(arrayfun(@(j) sprintf('s = %d', j), 1:nu, 'UniformOutput', false));
    hold off;        
end
%}
%{
figure;
for j = 1:numel(ResAll)
    semilogy(ResAll{1,j}); 
    hold on;
end
xlabel('Iteration'); ylabel('Residual norm');
if Ritz_approx
    title(['Deflated CG for multiple RHS, Ritz, k = ' num2str(k) ', l = ' num2str(l)])
else
    title(['Deflated CG for multiple RHS, harmonic Ritz, k = ' num2str(k) ', l = ' num2str(l)])
end
legend(arrayfun(@(j) sprintf('s = %d', j), 1:nu, 'UniformOutput', false));
hold off;

if computeAngles
    figure;
    semilogy(thetas)
    xlabel('Number of system'); ylabel('Angle between subspaces');
    if Ritz_approx
        title("Accuracy of approximate eigenspace, Ritz")
    else
        title("Accuracy of approximate eigenspace, harmonic Ritz")
    end
end
%}
end