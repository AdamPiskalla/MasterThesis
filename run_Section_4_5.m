function run_Section_4_5
set(0,'DefaultAxesFontSize',14);
set(0,'DefaultLineLineWidth',2);

%% Construct the sequence of matrices (cell matrices_A) and right-hand sides (cell RHS_b)
%  For nonuniform streching uncomment lines XYZ
run_str_rectangle_mesh_once;


%% Solve the sequence
run_sequence_basic_test(matrices_A, RHS_b);