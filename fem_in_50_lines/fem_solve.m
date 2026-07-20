function [A_output,b_output,u_output,FreeNodes] = fem_solve()
% FEM2D two-dimensional finite element method for Laplacian.
% Initialisation
load coordinates.dat; coordinates(:,1)=[];
eval('load elements3.dat; elements3(:,1)=[];','elements3=[];');
eval('load elements4.dat; elements4(:,1)=[];','elements4=[];');
eval('load neumann.dat; neumann(:,1) = [];','neumann=[];');
load dirichlet.dat; dirichlet(:,1) = [];
FreeNodes=setdiff(1:size(coordinates,1),unique(dirichlet));
A = sparse(size(coordinates,1),size(coordinates,1));
b = sparse(size(coordinates,1),1);

% Assembly
for j = 1:size(elements3,1)
    A(elements3(j,:),elements3(j,:)) = A(elements3(j,:), ...
        elements3(j,:)) + stima3(coordinates(elements3(j,:),:));
end
for j = 1:size(elements4,1)
    A(elements4(j,:),elements4(j,:)) = A(elements4(j,:), ...
        elements4(j,:)) + stima4(coordinates(elements4(j,:),:));
end

% Volume Forces
for j = 1:size(elements3,1)
    b(elements3(j,:)) = b(elements3(j,:)) + ...
        det([1,1,1; coordinates(elements3(j,:),:)']) * ...
    f(sum(coordinates(elements3(j,:),:))/3)/6;
end
for j = 1:size(elements4,1)
    b(elements4(j,:)) = b(elements4(j,:)) + ...
        det([1,1,1; coordinates(elements4(j,1:3),:)']) * ...
        f(sum(coordinates(elements4(j,:),:))/4)/4;
end

% Neumann conditions
for j = 1 : size(neumann,1)
    b(neumann(j,:))=b(neumann(j,:)) + ...
        norm(coordinates(neumann(j,1),:)-coordinates(neumann(j,2),:))*...
        g(sum(coordinates(neumann(j,:),:))/2)/2;
end

% Dirichlet conditions
u = sparse(size(coordinates,1),1);
u(unique(dirichlet)) = u_d(coordinates(unique(dirichlet),:));
b = b - A * u;

% Output for our experiment
A_output = A(FreeNodes,FreeNodes);
b_output = b(FreeNodes);
u_output = u;

% Computation of the solution
    u(FreeNodes) = A(FreeNodes,FreeNodes) \ b(FreeNodes);

% Graphic representation
figure;
show(elements3,elements4,coordinates,full(u));

end