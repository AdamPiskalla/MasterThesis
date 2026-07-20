% Stretched rectangle
rectangle_lengths = [5; 5.2]; % length of rectagle (a)
b = 5; % height of rectangle
m = 50; % number of nodes
n = m;

% Store matrices and right-hand sides for each rectangle
matrices_A = cell(1,length(rectangle_lengths));
RHS_b = cell(1,length(rectangle_lengths));

% Create the mesh and run the FEM code on each rectangle
for i = 1:length(rectangle_lengths)
    a = rectangle_lengths(i);
    generate_mesh(a,b,m,n);
    [matrices_A{i},RHS_b{i},uBC,free_nodes] = fem_solve;
end