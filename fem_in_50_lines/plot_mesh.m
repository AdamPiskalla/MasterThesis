% Clear workspace and close figures
clear; clc; close all;

%% 1. Load Data Files
% coordinates.dat format: [node_id, x_coordinate, y_coordinate]
% elements3.dat/elements4.dat format: [element_id, node1, node2, ...]
nodes_data = load('coordinates.dat');
x = nodes_data(:, 2);
y = nodes_data(:, 3);

%% 2. Initialize Plot
figure('Color', 'w');
hold on;

%% 3. Plot Triangular Elements (elements3)
if exist('elements3.dat', 'file')
    elem3_data = load('elements3.dat');
    % Extract just the connectivity columns (columns 2, 3, 4)
    elem3 = elem3_data(:, 2:4);
    
    % Draw the triangular mesh lines
    triplot(elem3, x, y, 'b-', 'LineWidth', 1);
else
    warning('elements3.dat not found or empty.');
end

%% 4. Plot Quadrilateral Elements (elements4)
if exist('elements4.dat', 'file')
    elem4_data = load('elements4.dat');
    % Extract just the connectivity columns (columns 2, 3, 4, 5)
    elem4 = elem4_data(:, 2:5);
    
    % Draw quadrilateral edges manually using a patch object
    patch('Faces', elem4, 'Vertices', [x, y], ...
          'FaceColor', 'none', 'EdgeColor', 'r', 'LineWidth', 1);
else
    warning('elements4.dat not found or empty.');
end

%% 5. Formatting and Styling
hold off;
axis equal;       % Maintain true aspect ratio
grid on;          % Show background grid
box on;           % Outline the axes bounding box
xlabel('X Coordinate');
ylabel('Y Coordinate');
title('Finite Element Mesh (Blue: Triangles, Red: Quads)');
