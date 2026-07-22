%% Section 4.5: Sequence of linear systems with nonconstant matrices
% Script for the numerical experiments section of Master thesis
% Numerical Solution of a Sequence of Systems of Linear Equations
% Bc. Adam Piskalla (Faculty of Mathematics and Physics, Charles University) 
% Supervisor RNDr. Jan Papež, PhD. (Institute of Mathematics of the Czech
% Academy of Sciences)
% Prague, July 2026


%% Construct the sequence of matrices (cell matrices_A) and right-hand sides (cell RHS_b)
%  For nonuniform streching comment lines 33 - 37 
%  and uncomment lines 40 - 55
run_str_rectangle_mesh_once;


%% Solve the sequence
run_sequence_deflation_recycling(matrices_A, RHS_b);