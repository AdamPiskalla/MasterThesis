function [resvec,errvec,x,iter,P,alpha_vec,beta_vec,d_vec] = pcg_classic_err_coef(A,b,tol,l,L,maxit,x0,x_exact)
% [resvec,errvec,x,iter,P,alpha_vec,beta_vec,d_vec] = pcg_classic_err_Saad(A,b,tol,l,L,maxit,x0,x_exact)

%% Info
% Conjugate Gradient method preconditioned by (incomplete) Cholesky decoposition

% Input:
% A symmetric positive definite matrix, 
% b right-hand side,
% tol stopping criterion in the sense of relative residuum,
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

if nargin < 3 || isempty(tol);    tol = 1e-8; end
if nargin < 4 || isempty(l);      l = 0; end
if nargin < 5 || isempty(L);      precond = false; else; precond = true; end
if nargin < 6 || isempty(maxit);  maxit = n; end
if nargin < 7 || isempty(x0);     x0 = zeros(n,1); end
computeError = (nargin >= 8) && ~isempty(x_exact);

%% Initialise variables
P = zeros(n,l+1); % matrix with first l+1 direction vectors (5.6)
alpha_vec = zeros(l,1); % l coefficients from CG 
beta_vec = zeros(l,1); 
d_vec = zeros(l,1); % l coefficients p^TAp
iter = maxit;

resvec = zeros(n,1); % relative residuals norms 
errvec = zeros(n,1); % A-norms of error
%% Initialise algorithm
x = x0; % approximate solution
r = b-A*x; % residuum
normb=norm(b);

if precond % preconditioning
        z_help = L \ r;
        z = L' \ z_help;
    else
        z = r;
end

p = z; % direction vector
P(:,1) = p; 

resvec(1)=norm(r); 
if computeError
    errvec(1) = sqrt((x-x_exact)'*A*(x-x_exact));
end

%% Iterations
for i=1:maxit
    Ap = A*p;
    pAp = p'*Ap;
    
    rz = r'*z;
    alpha = rz/pAp;
   
    x = x+alpha*p;
    r = r-alpha*Ap;

    resvec(i+1)=norm(r);
    if computeError
        errvec(i+1) = sqrt((x-x_exact)'*A*(x-x_exact));
    end
    if resvec(i+1)/normb < tol % convergence criterion
        resvec = resvec(1:i+1);
        if computeError
            errvec = errvec(1:i+1);
        end
        iter = i+1;
        break
    end
    
    if precond % preconditioning
        z_help = L \ r;
        z = L' \ z_help;
    else
        z = r;
    end

    beta = (r'*z)/rz;
      
    p = beta*p+z;
    
    if i<=l % save coefficients
        d_vec(i)=pAp;
        alpha_vec(i) = alpha;
        beta_vec(i)=beta;
        P(:,i+1) = p;
    end
end

resvec = resvec/normb; % rescale to relative residual
if l >= iter-1
    d_vec = d_vec(1:iter-2);
    alpha_vec = alpha_vec(1:iter-2);
    beta_vec = beta_vec(1:iter-2);
    P = P(:,1:iter-1);
end