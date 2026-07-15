function [resvec,errvec,x,iter,P,alpha_vec,beta_vec,d_vec] = pcg_aug_err_coef(A,b,W,D_diag,tol,l,L,maxit,x00,x_exact,full_orth)
% [resvec,errvec,x,iter,P,alpha_vec,beta_vec,d_vec] = pcg_aug_err_coef(A,b,W,D_diag,tol,l,L,maxit,x00,x_exact,full_orth)

%% Info
% Augmented Conjugate Gradient method preconditioned by (incomplete) Cholesky decoposition

% Input:
% A symmetric positive definite matrix, 
% b right-hand side,
% W has in columns direction vectors from previous system,
% D_diag vector of coefficients w_i'*A*w_i (d_vec from previous system)
% tol stopping criterion in the sense of relative residuum,
% l number of stored direction vectors
% M = L*L^T incomplete Cholesky decoposition of A,
% maxit maximum nuber of iterations,
% x0 initial guess (if empty -> zero initial guess),
% x_exact exact solution for computation of error

% Output:
% resvec vector of relative residuals,
% errvec vector of A-norm of errors,
% x approximate solution,
% iter number of iterations,
% quantities needed for constructing matrices in paper Saad et al 2000
% (A Deflated Version of the CG Algorithm, Section 5)

%% Process input
n = size(A,1);
m = size(W,2);
normb = norm(b);

if nargin < 5 || isempty(tol);    tol = 1e-8; end
if nargin < 6 || isempty(l);      l = 0; end
if nargin < 7 || isempty(L);      L = eye(n); end
if nargin < 8 || isempty(maxit);  maxit = n; end
if nargin < 9 || isempty(x00);    x00 = zeros(n,1); end
computeError = (nargin >= 10) && ~isempty(x_exact);
full_ort = (nargin >=11) && isequal(full_orth,1);
%% Initialise variables
P = zeros(n,l+1); % matrix with first l+1 direction vectors (5.6)
alpha_vec = zeros(l,1); % l coefficients from CG 
beta_vec = zeros(l,1); 
d_vec = zeros(l,1); % l coefficients p^TAp
iter = maxit;

resvec = zeros(n,1); % relative residuals norms 
errvec = zeros(n,1); % A-norms of error

%% Initialise algorithm
AW = A*W;
AWm = AW(:,m);

x0 = x00;
r0 = b-A*x0; 

for j = 1:m
    w_j = W(:,j);
    sigma_j = (r0'*w_j)/D_diag(j);
    x0 = x0 + sigma_j*w_j;
    r0 = r0 - sigma_j*AW(:,j);
end

x = x0;
r = r0;
z_help = L\r;
z = L'\z_help; % preconditioning z = M^(-1)*r

for j = 1:m
    zAW = (z'*AW(:,j))/D_diag(j);
    z = z - zAW*W(:,j);
end

p = z;


P(:,1) = p;

resvec(1)=norm(r);
if computeError
    errvec(1) = sqrt((x-x_exact)'*A*(x-x_exact));
end

rz_old = r'*z;
%% Iterations
for i=1:maxit
    Ap=A*p;
    pAp = p'*Ap;
  
    alpha = rz_old/pAp;
    
    x = x+alpha*p;
    r = r-alpha*Ap;
    %r = r-W*(inv(W'*W))*W'*r; %reortogonalizace

    resvec(i+1)=norm(r);
    if computeError
        errvec(i+1) = sqrt((x - x_exact)' * A * (x - x_exact));
    end
    if resvec(i+1)/normb<tol % convergence criterion
           resvec = resvec(1:i+1);
           if computeError
               errvec = errvec(1:i+1);
           end
           iter = i+1;
           break
    end
    
    z_help = L\r;
    z = L'\z_help;

    mu = (z'*AWm)/D_diag(m);
    z = z - mu*W(:,m);
    % Full A-orthogonalisation
    if full_ort
        for ii = 1:m
            mu = (z'*AW(:,ii))/D_diag(ii);
            z = z - mu*W(:,ii);
        end
    end
    rz_new = r'*z;
    beta = rz_new/rz_old;
    rz_old = rz_new; % Update the old residual for the next iteration
      
    p = z + beta*p;

    if i<=l % save coefficients
       d_vec(i)=pAp;
       alpha_vec(i) = alpha;
       beta_vec(i)=beta;
       P(:,i+1) = p;
    end
    
end

resvec = resvec/normb; % rescale to relative residual

end