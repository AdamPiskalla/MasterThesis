% This script does not generate new mesh for each step, 
% only edits the existing one by modifying coordinates variable

% Stretched rectangle
a = 6; % length of rectagle
b = 8; % height of rectangle
m = 40; % number of nodes
n = m;

% Store matrices and right-hand sides for each rectangle
matrices_A = {};
RHS_b = {};
sol = {};
free_nodes = {};

% Generate initial mesh
generate_mesh(a,b,m,n); % this script creates .dat files

% Initialisation (load .dat files)
load coordinates.dat; coordinates(:,1)=[];
eval('load elements3.dat; elements3(:,1)=[];','elements3=[];');
eval('load elements4.dat; elements4(:,1)=[];','elements4=[];');
eval('load neumann.dat; neumann(:,1) = [];','neumann=[];');
load dirichlet.dat; dirichlet(:,1) = [];

%figure;
%triplot(elements3, coordinates(:,1), coordinates(:,2), 'k-', 'LineWidth', 1);
[matrices_A{1,1},RHS_b{1,1},sol{1,1},free_nodes{1,1}] = fem_solve_with_input(coordinates,elements3,elements4,dirichlet,neumann);
fprintf("Size of the system: %d\n",size(matrices_A{1,1},1))

% Change coordinates
%
for i = 2:10
    coordinates(:,1) = 1.2*coordinates(:,1);
    %figure; triplot(elements3, coordinates(:,1), coordinates(:,2), 'k-', 'LineWidth', 1);
    [matrices_A{1,i},RHS_b{1,i},sol{1,i},free_nodes{1,i}] = fem_solve_with_input(coordinates,elements3,elements4,dirichlet,neumann);
end
%}
%{
for i = 2:5
    coordinates(:,1) = 1.2*coordinates(:,1);
    %figure; triplot(elements3, coordinates(:,1), coordinates(:,2), 'k-', 'LineWidth', 1);
    [matrices_A{1,i},RHS_b{1,i},sol{1,i},free_nodes{1,i}] = fem_solve_with_input(coordinates,elements3,elements4,dirichlet,neumann);
end
for i = 6:7
    coordinates(:,1) = 3*coordinates(:,1);
    %figure; triplot(elements3, coordinates(:,1), coordinates(:,2), 'k-', 'LineWidth', 1);
    [matrices_A{1,i},RHS_b{1,i},sol{1,i},free_nodes{1,i}] = fem_solve_with_input(coordinates,elements3,elements4,dirichlet,neumann);
end

for i = 8:10
    coordinates(:,1) = 1.1*coordinates(:,1);
    %figure; triplot(elements3, coordinates(:,1), coordinates(:,2), 'k-', 'LineWidth', 1);
    [matrices_A{1,i},RHS_b{1,i},sol{1,i},free_nodes{1,i}] = fem_solve_with_input(coordinates,elements3,elements4,dirichlet,neumann);
end
%}