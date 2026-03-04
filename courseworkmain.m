clear; clc;

%% 1. Define the Map (Nodes Matrix)

% Setting_matrix = [node_i_x, node_i_y, node_i_Fx, node_i_Fy, node_i_Moment, constraint status]
    % Column 1 - node_i_x = x-coordinate of the node
    % Column 2 - node_i_y = y-coordinate of the node
    % Column 3 - node_i_Fx = Force in the x-direction Fx
    % Column 4 - node_i_Fy = Force in the y-direction Fy
    % Column 5 - node_i_Moment = Applied moment M
    % Column 6 - Contraint Flag: 0 = Free Node (mobile), 1 = Constrained Node (support)

% Matrix consists of 4 rows, representing a structure with 4 connection
% points where beams meet or loads/supports exist
Setting_matrix = [
    0,       0,        0,       0,       0,      1;         
    10e-6,   0,        0,       0,       0,      0;   
    10e-6,   10e-6,    0,   14e-4,       0,      0;
    0,       10e-6,    0,       0,       0,      1
];

% Boundary conditions and force vector
constrained_dofs = [];  % Stores indices of DOFs that are fixed (supports)
mobile_dofs = [];       % Stores indices of DOFs that are free to move
F_full = [];            % Global Force Vector: F = [Fx1, Fy1, M1, Fx2, Fy2, M2, ...]^T

% Loops through every node in the Settings Matrix, adding a new column to
% the Global Force Vector consisting of Fxi, Fyi, Mi
for i = 1:size(Setting_matrix(:,1))
    F_full = [F_full, Setting_matrix(i,3:5)];
    % Assigns new column to either the constrained or mobile dofs vector
    if Setting_matrix(i,6) == 1
        constrained_dofs = [constrained_dofs, i*3-2, i*3-1, i*3];
    else
        mobile_dofs = [mobile_dofs, i*3-2, i*3-1, i*3];
    end
end
F_full = F_full';

% Node extraction = Number of rows in the settings matrix
Nodes = Setting_matrix(:, 1:2);
num_nodes = size(Nodes, 1);
total_dofs = 3 * num_nodes;    

%% 2. The Factory: Create Beam Objects using our Function

w = 2e-7;          
t = 4e-6;          
E_Si = 169e9;      

% Create an array of structs (objects) to hold our beams
beams(1) = createBeam(1, 2, Nodes, w, t, E_Si);     % Beam 1 connects node 1 to node 2
beams(2) = createBeam(2, 3, Nodes, 10*w, t, E_Si);  % Beam 2 connects node 2 to node 3
beams(3) = createBeam(3, 4, Nodes, w, t, E_Si);     % Beam 3 connects node 3 to node 4

%% 3. The Assembly Line: Build the Global Stiffness Matrix
K_global = zeros(total_dofs, total_dofs);

for i = 1:length(beams)
    n1 = beams(i).n1;   
    n2 = beams(i).n2;
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    
    K_global(dofs, dofs) = K_global(dofs, dofs) + beams(i).K;
end

disp('--- Global Assembly Complete! ---');

%% 4. Matrix Reduction and Solving!
% Extract the sub-matrices for the unknown mobile DOFs
K_red = K_global(mobile_dofs, mobile_dofs);
F_red = F_full(mobile_dofs);

% Solve for the unknown displacements: U = K^-1 * F
U_mobile = K_red \ F_red;

% Reconstruct the full displacement vector (including the zeros at Node 1)
U_full = zeros(total_dofs, 1);
U_full(mobile_dofs) = U_mobile;

%% 5. Display Numerical Results
disp('Displacement of each node');

for i = 1:length(U_full)/3
    fprintf('  X Displacement (u_x): %g m\n', U_full(3*i-2));
    fprintf('  Y Displacement (u_y): %g m\n', U_full(3*i-1));
    fprintf('  Rotation (theta_z):   %g rad\n', U_full(3*i));
end

%% 6. Visualize the Deformed Structure
scale_factor = 1;     
num_pts = 100;        % Interpolation points per beam for smooth curves

figure('Name', 'Solid L-Shaped Structure Deflection', 'Color', 'w', 'Position', [100, 100, 800, 700]);
hold on; grid on; axis equal;

% Loop through each beam to plot them one by one
for i = 1:length(beams)
    % --- 1. Get nodal coordinates and properties ---
    n1 = beams(i).n1;
    n2 = beams(i).n2;
    x1 = beams(i).node_a(1); 
    y1 = beams(i).node_a(2);
    x2 = beams(i).node_b(1);
    y2 = beams(i).node_b(2);
    
    L = beams(i).L;
    theta = beams(i).theta;
    w_beam = beams(i).w; 
    
    % --- 2. Extract and Scale Global DOFs for this element ---
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    U_global_elem = U_full(dofs) * scale_factor; 
    
    % --- 3. Transform Global DOFs to Local DOFs ---
    c = cos(theta); s = sin(theta);
    U_local_elem = beams(i).R * U_global_elem;
    
    ux1 = U_local_elem(1); uy1 = U_local_elem(2); th1 = U_local_elem(3);
    ux2 = U_local_elem(4); uy2 = U_local_elem(5); th2 = U_local_elem(6);
    
    % --- 4. Hermite Interpolation in LOCAL coordinates ---
    x_local = linspace(0, L, num_pts);
    xi = x_local / L;
    
    N1 = 1 - 3*xi.^2 + 2*xi.^3;
    N2 = L * (xi - 2*xi.^2 + xi.^3);
    N3 = 3*xi.^2 - 2*xi.^3;
    N4 = L * (-xi.^2 + xi.^3);
    N_ax1 = 1 - xi; N_ax2 = xi;
    
    % Deflection in local coordinates
    def_x_local = x_local + (N_ax1*ux1 + N_ax2*ux2);
    def_y_local = 0 + (N1*uy1 + N2*th1 + N3*uy2 + N4*th2);
    
    % --- 5. Transform the curved points back to GLOBAL coordinates ---
    X_def_global = x1 + def_x_local * c - def_y_local * s;
    Y_def_global = y1 + def_x_local * s + def_y_local * c;

    % 1D Line to 2D Solid Polygon
    
    dx = gradient(X_def_global);
    dy = gradient(Y_def_global);
    len = sqrt(dx.^2 + dy.^2);
    nx = -dy ./ len; 
    ny = dx ./ len;  
    
    X_top_def = X_def_global + nx * (w_beam/2);
    Y_top_def = Y_def_global + ny * (w_beam/2);
    X_bot_def = X_def_global - nx * (w_beam/2);
    Y_bot_def = Y_def_global - ny * (w_beam/2);
    
    X_poly_def = [X_top_def, fliplr(X_bot_def)];
    Y_poly_def = [Y_top_def, fliplr(Y_bot_def)];
    
    fill(X_poly_def, Y_poly_def, 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'b', 'LineWidth', 1);
    
    nx_orig = -sin(theta);
    ny_orig = cos(theta);
    X_orig = linspace(x1, x2, num_pts);
    Y_orig = linspace(y1, y2, num_pts);
    
    X_top_orig = X_orig + nx_orig * (w_beam/2);
    Y_top_orig = Y_orig + ny_orig * (w_beam/2);
    X_bot_orig = X_orig - nx_orig * (w_beam/2);
    Y_bot_orig = Y_orig - ny_orig * (w_beam/2);
    
    X_poly_orig = [X_top_orig, fliplr(X_bot_orig)];
    Y_poly_orig = [Y_top_orig, fliplr(Y_bot_orig)];
    
    fill(X_poly_orig, Y_poly_orig, [0.8 0.8 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'k', 'LineStyle', '--');
end

% Plot the Nodes
plot(Nodes(:,1), Nodes(:,2), 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'k');

U_transl = reshape(U_full, 3, [])'; 
Nodes_deflected = Nodes + U_transl(:, 1:2) * scale_factor;
plot(Nodes_deflected(:,1), Nodes_deflected(:,2), 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r');

xlabel('X Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Solid MEMS Structure Deflection (Magnified %dx)', scale_factor), 'FontSize', 14);
legend('Original Shape', 'Deflected Shape', 'Location', 'best');