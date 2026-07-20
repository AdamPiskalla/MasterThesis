function generate_mesh(a,b,m,n)
% Generates uniform triangular mesh on a rectangle
% Output in format suitable for FEM in 50 lines code

%% 1. Input Parameters
% a Total length along the X-axis
% b Total height along the Y-axis
% n Number of nodes along the X-axis (horizontal)
% m Number of nodes along the Y-axis (vertical)

% Grid step sizes
dx = a / (n - 1);
dy = b / (m - 1);

%% 2. Generate Node Coordinates (Column-Major Order)
% X varies down rows, Y varies across columns in meshgrid, but we want 
% precise control over sequential index grouping.
x_coords = zeros(n * m, 1);
y_coords = zeros(n * m, 1);

idx = 1;
for i = 1:n        % Step along X
    for j = 1:m    % Step along Y
        x_coords(idx) = (i - 1) * dx;
        y_coords(idx) = (j - 1) * dy;
        idx = idx + 1;
    end
end

total_nodes = n * m;
node_ids = (1:total_nodes)';
coordinates = [node_ids, x_coords, y_coords];

%% 3. Generate Triangular Element Connectivity
total_cells = (n - 1) * (m - 1);
elements3 = zeros(2 * total_cells, 4); 

elem_idx = 1;
for i = 1:(n - 1)
    for j = 1:(m - 1)
        % Identify tracking indices of the 4 corner nodes
        node_bl = (i - 1) * m + j;       % Bottom-Left
        node_tl = node_bl + 1;           % Top-Left
        node_br = i * m + j;             % Bottom-Right
        node_tr = node_br + 1;           % Top-Right
        
        % Triangle 1: Bottom-Left -> Bottom-Right -> Top-Left
        elements3(elem_idx, :) = [elem_idx, node_bl, node_br, node_tl];
        elem_idx = elem_idx + 1;
        
        % Triangle 2: Bottom-Right -> Top-Right -> Top-Left
        elements3(elem_idx, :) = [elem_idx, node_br, node_tr, node_tl];
        elem_idx = elem_idx + 1;
    end
end

%% 4. Define and Extract Boundary Edges
% Collect segments for each of the 4 perimeter walls
bottom_edges = zeros(n - 1, 2);
top_edges    = zeros(n - 1, 2);
left_edges   = zeros(m - 1, 2);
right_edges  = zeros(m - 1, 2);

% Bottom boundary (y = 0): connect consecutive nodes at the base of columns
for i = 1:(n - 1)
    bottom_edges(i, :) = [(i - 1) * m + 1, i * m + 1];
end

% Top boundary (y = b): connect consecutive nodes at the top of columns
for i = 1:(n - 1)
    top_edges(i, :) = [(i - 1) * m + m, i * m + m];
end

% Left boundary (x = 0): connect nodes tracking up the first column
for j = 1:(m - 1)
    left_edges(j, :) = [j, j + 1];
end

% Right boundary (x = a): connect nodes tracking up the last column
for j = 1:(m - 1)
    right_edges(j, :) = [(n - 1) * m + j, (n - 1) * m + j + 1];
end

%% 5. Assign Boundary Conditions
% CHANGE ASSIGNMENTS HERE AS NEEDED FOR YOUR POISSON PROBLEM:
% Grouping arrays determines which edges belong to Dirichlet vs Neumann
dirichlet_raw = [bottom_edges; left_edges; right_edges]; % Fixed walls
neumann_raw   = [top_edges];                            % Free/flux wall


% Add continuous sequential ID track index (Column 1)
if ~isempty(dirichlet_raw)
    dirichlet = [(1:size(dirichlet_raw, 1))', dirichlet_raw];
else
    dirichlet = [];
end

if ~isempty(neumann_raw)
    neumann = [(1:size(neumann_raw, 1))', neumann_raw];
else
    neumann = [];
end

%% 6. Save Datasets to ASCII Text Files (.dat)
dlmwrite('coordinates.dat', coordinates, 'delimiter', '\t', 'precision', '%.6f');
dlmwrite('elements3.dat', elements3, 'delimiter', '\t', 'precision', '%d');

% Create empty file placeholder for quadrilateral track element array
fid = fopen('elements4.dat', 'w'); fclose(fid);

% Save boundary files safely handling conditional emptiness
if ~isempty(dirichlet)
    dlmwrite('dirichlet.dat', dirichlet, 'delimiter', '\t', 'precision', '%d');
else
    fid = fopen('dirichlet.dat', 'w'); fclose(fid);
end

if ~isempty(neumann)
    dlmwrite('neumann.dat', neumann, 'delimiter', '\t', 'precision', '%d');
else
    fid = fopen('neumann.dat', 'w'); fclose(fid);
end

fprintf('Boundary arrays structured safely!\nSaved %d segments to dirichlet.dat\nSaved %d segments to neumann.dat\n', size(dirichlet, 1), size(neumann, 1));

%% 7. Visualize Boundary Groups
figure('Color', 'w');
hold on;

% 1. Draw primary grid layout template lines in grey
h_mesh = triplot(elements3(:, 2:4), x_coords, y_coords, 'Color', [0.7, 0.7, 0.7]);

% 2. Overlay Dirichlet boundaries in Bold Blue
h_dir = [];
for e = 1:size(dirichlet_raw, 1)
    n1 = dirichlet_raw(e, 1); n2 = dirichlet_raw(e, 2);
    h = plot([x_coords(n1), x_coords(n2)], [y_coords(n1), y_coords(n2)], 'b-', 'LineWidth', 3);
    if e == 1, h_dir = h; end % Save the handle of the very first Dirichlet segment
end

% 3. Overlay Neumann boundaries in Bold Red
h_neu = [];
for e = 1:size(neumann_raw, 1)
    n1 = neumann_raw(e, 1); n2 = neumann_raw(e, 2);
    h = plot([x_coords(n1), x_coords(n2)], [y_coords(n1), y_coords(n2)], 'r-', 'LineWidth', 3);
    if e == 1, h_neu = h; end % Save the handle of the very first Neumann segment
end

%% Formatting, Styling, and Corrected Legend
axis equal; grid on; box on;
xlabel('X Coordinate'); ylabel('Y Coordinate');
title('Mesh with Boundary Conditions (Blue: Dirichlet, Red: Neumann)');

% Explicitly pass the saved handles to the legend to guarantee correct colors
legend([h_mesh, h_dir, h_neu], {'Interior Mesh', 'Dirichlet Wall', 'Neumann Wall'}, 'Location', 'best');

hold off;
end