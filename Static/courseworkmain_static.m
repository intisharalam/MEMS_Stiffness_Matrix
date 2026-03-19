clear; clc; close all;

%% PART 1: MODEL INITIALISATION & GEOMETRY DEFINITION
disp('--- Starting MEMS Finite Element Solver ---');



%% --- USER INPUT SECTION ---
% Material & Geometry
L13 = 500e-6;  % Length of elements 1 & 3 (m)
L24 = 100e-6;  % Length of elements 2 & 4 (m) 

% Applied Displacement at Port (Element 4 free end)
U_port = 50e-6; % Change this value to adjust the push 

% Define Nodes Dynamically based on lengths
% Format: [X, Y, Fx, Fy, Mz, Ux_pre, Uy_pre, Th_pre, Status]
Setting_matrix = [
    0,   0,       0, 0, 0, 0,      0, 0, 1; % Node 1: Anchor
    0,  -L13,     0, 0, 0, 0,      0, 0, 0; % Node 2
    L24, -L13,    0, 0, 0, 0,      0, 0, 0; % Node 3
    L24,  0,      0, 0, 0, 0,      0, 0, 0; % Node 4
    L24+L24, 0,   0, 0, 0, U_port, 0, 0, 1; % Node 5: Port 
];



% Extract nodal coordinates and calculate global DOFs
Nodes = Setting_matrix(:, 1:2);
num_nodes = size(Nodes, 1);
total_dofs = 3 * num_nodes;    

% 1.2 Define Material and Cross-Section Properties
w = 10e-6;          % Beam width (m)
t = 50e-6;          % Beam thickness (m)
E_Si = 130e9;       % Silicon Young's Modulus (Pa) - Default fallback
rho_Si = 2330;      % Silicon Density (kg/m^3)
wafer_type = '100'; % Wafer orientation for anisotropic evaluation

% 1.3 Create Beam Elements
% (Note: ensure the 'createBeam' function is appended at the end of the script)
beams(1) = createBeam(1, 2, Nodes, w, t, rho_Si, wafer_type);
beams(2) = createBeam(2, 3, Nodes, w, t, rho_Si, wafer_type);
beams(3) = createBeam(3, 4, Nodes, w, t, rho_Si, wafer_type);
beams(4) = createBeam(4, 5, Nodes, w, t, rho_Si, wafer_type);

% Display beam properties for verification
disp('--- Beam Properties ---');
for i = 1:length(beams)
    deg = beams(i).theta * 180 / pi; 
    e_gpa = beams(i).E_local / 1e9;  
    fprintf('  Beam %d: angle = %5.1f deg, local E = %6.2f GPa\n', i, deg, e_gpa);
end
fprintf('\n');

% 1.4 Define Rigid Proof Mass (Optional / Mode Switch)
% Uncomment the line below for Dynamic Free Vibration Analysis.
% Keep it commented for Static Stiffness Analysis.
% my_masses(1) = createMass(1, 750e-6, -550e-6, 1.1e-3, 1.1e-3, 50e-6, 2330, [5,10,15,20]);

%% PART 2: BOUNDARY CONDITIONS & GLOBAL VECTORS
disp('--- Extracting Boundary Conditions ---');

constrained_dofs = [];
mobile_dofs = [];
F_full   = zeros(total_dofs, 1); % Global force vector
U_p_full = zeros(total_dofs, 1); % Global prescribed displacement vector

for i = 1:num_nodes
    dofs = [3*i-2, 3*i-1, 3*i];
    
    % Read applied forces (Cols 3-5)
    F_full(dofs) = Setting_matrix(i, 3:5)';
    
    % Read prescribed displacements (Cols 6-8)
    U_p_full(dofs) = Setting_matrix(i, 6:8)'; 
    
    % Check constraint status (Col 9: 1 = Fixed/Prescribed, 0 = Free)
    if Setting_matrix(i, 9) == 1 
        constrained_dofs = [constrained_dofs, dofs];
    else
        mobile_dofs = [mobile_dofs, dofs];
    end
end


%% PART 3: KINEMATIC TRANSFORMATION (T-MATRIX)
disp('--- Building T-Matrix for Rigid Body Kinematics ---');

% 3.1 Safety Check for Proof Masses
if ~exist('my_masses', 'var')
    my_masses = []; % Fallback to purely flexible system if undefined
end
num_masses = numel(my_masses);

% 3.2 Categorize Nodes (Master vs. Slave)
slave_nodes = [];
for m = 1:num_masses
    slave_nodes = [slave_nodes, my_masses(m).nodes];
end
slave_nodes = unique(slave_nodes);
all_nodes = 1:num_nodes;
master_nodes = setdiff(all_nodes, slave_nodes);

% 3.3 Initialize T-Matrix dimensions
% New DOFs = (3 * Master Nodes) + (3 * Rigid Masses' COMs)
num_new_dofs = 3 * length(master_nodes) + 3 * num_masses;
T_matrix = zeros(total_dofs, num_new_dofs);

% 3.4 Populate T-Matrix for Master Nodes (Identity Mapping)
col_idx = 1;
for i = 1:length(master_nodes)
    n = master_nodes(i);       
    row_idx = 3 * n - 2;       
    T_matrix(row_idx : row_idx+2, col_idx : col_idx+2) = eye(3);
    col_idx = col_idx + 3;
end

% 3.5 Populate T-Matrix for Slave Nodes (Rigid Body Coupling)
com_col = col_idx; % Starting column for the first mass COM
for m = 1:num_masses
    current_mass = my_masses(m);
    current_slaves = current_mass.nodes;
    
    for i = 1:length(current_slaves)
        n = current_slaves(i);
        row_idx = 3 * n - 2;
        
        % Lever arm from COM to the slave node
        dx = Nodes(n, 1) - current_mass.x_com;
        dy = Nodes(n, 2) - current_mass.y_com;
        
        % Rigid body kinematic coupling matrix
        T_matrix(row_idx : row_idx+2, com_col : com_col+2) = [
            1, 0, -dy;   
            0, 1,  dx;   
            0, 0,   1  
        ];
    end
    com_col = com_col + 3; % Advance to the next mass COM
end
disp('--- T-Matrix Assembly Complete! ---');

%% PART 4: GLOBAL MATRIX ASSEMBLY & KINEMATIC REDUCTION
disp('--- Assembling Global Matrices ---');

include_beam_mass = true; % Toggle for mass-less suspension requirement
K_global_old = zeros(total_dofs, total_dofs);
M_global_old = zeros(total_dofs, total_dofs); 

% 4.1 Assemble Original Unconstrained Global Matrices
for i = 1:length(beams)
    n1 = beams(i).n1;
    n2 = beams(i).n2;
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    
    % Assemble beam stiffness
    K_global_old(dofs, dofs) = K_global_old(dofs, dofs) + beams(i).K;
    
    % Assemble beam mass
    if include_beam_mass
        M_global_old(dofs, dofs) = M_global_old(dofs, dofs) + beams(i).M;
    end
end

% 4.2 Matrix Reduction (Kinematic Condensation)
disp('--- Applying T-Matrix Reduction ---');
K_new = T_matrix' * K_global_old * T_matrix;

% disp(K_global_old);

if include_beam_mass
    M_new = T_matrix' * M_global_old * T_matrix;
else
    M_new = zeros(num_new_dofs, num_new_dofs); % Pure rigid mass system
end

% 4.3 Inject Rigid Proof Masses into the Reduced System
com_col = 3 * length(master_nodes) + 1; 
for m = 1:num_masses
    % Inject translational mass (M) and rotational inertia (Iz)
    M_new(com_col,     com_col)     = M_new(com_col,     com_col)     + my_masses(m).M;
    M_new(com_col + 1, com_col + 1) = M_new(com_col + 1, com_col + 1) + my_masses(m).M;
    M_new(com_col + 2, com_col + 2) = M_new(com_col + 2, com_col + 2) + my_masses(m).Iz;
    com_col = com_col + 3; 
end


%% PART 5: MATRIX PARTITIONING & STATIC SOLVE
disp('--- Partitioning Matrices for Prescribed Displacements ---');

% 5.1 Map Boundary Conditions to the Reduced System
constrained_dofs_new = [];
mobile_dofs_new = [];
U_p_new = zeros(num_new_dofs, 1); 
col_idx = 1;

for i = 1:length(master_nodes)
    n = master_nodes(i);
    dofs_new = [col_idx, col_idx+1, col_idx+2];
    dofs_old = [3*n-2, 3*n-1, 3*n];
    
    % Transfer prescribed displacements
    U_p_new(dofs_new) = U_p_full(dofs_old);
    
    % Check constraint flag
    if Setting_matrix(n, 9) == 1 
        constrained_dofs_new = [constrained_dofs_new, dofs_new];
    else
        mobile_dofs_new = [mobile_dofs_new, dofs_new];
    end
    col_idx = col_idx + 3;
end

% Mass COMs are always treated as free DOFs statically
mass_dofs = col_idx : num_new_dofs;
mobile_dofs_new = [mobile_dofs_new, mass_dofs];

% 5.2 Extract Partitioned Sub-Matrices
F_new = T_matrix' * F_full; 
f = mobile_dofs_new;      
p = constrained_dofs_new; 

K_ff = K_new(f, f);
K_fp = K_new(f, p);
F_f  = F_new(f);
U_p  = U_p_new(p); 

% Pass correct matrices forward for dynamic modal analysis
K_red = K_ff;
M_red = M_new(f, f); 

% 5.3 Static Solve Execution
disp('--- Solving Static Deflection ---');
% Calculate effective force from prescribed movement
F_eff = F_f - K_fp * U_p; 
U_f = K_ff \ F_eff;       

% 5.4 Unpack Displacements
U_full_new = zeros(num_new_dofs, 1);
U_full_new(f) = U_f; 
U_full_new(p) = U_p; 
U_full = T_matrix * U_full_new; % Reverse kinematic mapping to full DOFs

% 5.5 Print Nodal Displacements & Reaction Forces Table
fprintf('\n');
disp('=================================================================================');
disp('                  NODAL DISPLACEMENTS AND REACTION FORCES                        ');
disp('=================================================================================');
fprintf('%-6s | %-12s | %-12s | %-12s | %-12s | %-12s\n', ...
        'Node', 'Ux (um)', 'Uy (um)', 'Theta (rad)', 'Fx (uN)', 'Fy (uN)');
disp('---------------------------------------------------------------------------------');

% Calculate all nodal forces natively F = K * U
F_full_calc = K_global_old * U_full; 

for i = 1:num_nodes
    dofs = [3*i-2, 3*i-1, 3*i];
    ux_um = U_full(dofs(1)) * 1e6;
    uy_um = U_full(dofs(2)) * 1e6;
    th_rad = U_full(dofs(3)); 
    fx_uN = F_full_calc(dofs(1)) * 1e6;
    fy_uN = F_full_calc(dofs(2)) * 1e6;
    fprintf('  %-4d | %12.6f | %12.6f | %12.6e | %12.4f | %12.4f\n', ...
            i, ux_um, uy_um, th_rad, fx_uN, fy_uN);
end
disp('=================================================================================');
fprintf('\n');

%% PART 6: DYNAMIC MODAL ANALYSIS
disp('--- Solving Eigenvalues for Resonance Modes ---');

% 6.1 Solve Generalized Eigenvalue Problem: (K - w^2 M) * V = 0
[V_red, D] = eig(full(K_red), full(M_red)); 
omega = sqrt(max(0, diag(D)));              
[freq_Hz_sorted, sort_idx] = sort(omega / (2*pi)); 

% 6.2 Sort Mode Shapes according to Ascending Frequencies
V_sorted_new = V_red(:, sort_idx);

% 6.3 Print Top Resonance Frequencies
fprintf('\n--- Top Resonance Frequencies ---\n');
for i = 1:min(length(freq_Hz_sorted), 4)
    fprintf('  Mode %d: %10.2f Hz\n', i, freq_Hz_sorted(i));
end
fprintf('---------------------------------\n\n');

% 6.4 Unpack Mode Shapes back to the Global Full System (3N DOFs)
num_modes = size(V_sorted_new, 2);
V_full = zeros(total_dofs, num_modes); 

for mode = 1:num_modes
    % Extract the reduced mode shape for the current mode
    V_full_new_mode = zeros(num_new_dofs, 1);
    V_full_new_mode(mobile_dofs_new) = V_sorted_new(:, mode);
    
    % Reverse mapping via T-matrix to reconstruct full nodal displacements
    V_full(:, mode) = T_matrix * V_full_new_mode; 
end
disp('Modal analysis complete and mode shapes unpacked!');

%% PART 7: VISUALIZATION & ANIMATION
disp('--- Rendering Visualizations ---');

% -------------------------------------------------------------------------
% 7.1 Static Deflection Plot
% -------------------------------------------------------------------------
scale_factor = 1;     
num_pts = 100; % Interpolation points per beam for smooth curves
figure('Name', 'Solid L-Shaped Structure Deflection', 'Color', 'w', 'Position', [100, 100, 800, 700]);
hold on; grid on; axis equal;

% Plot Beams
for i = 1:length(beams)
    n1 = beams(i).n1; n2 = beams(i).n2;
    x1 = beams(i).node_a(1); y1 = beams(i).node_a(2);
    x2 = beams(i).node_b(1); y2 = beams(i).node_b(2);
    L = beams(i).L; theta = beams(i).theta; w_beam = beams(i).w; 
    
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    U_global_elem = U_full(dofs) * scale_factor; 
    
    c = cos(theta); s = sin(theta);
    U_local_elem = beams(i).R * U_global_elem;
    
    ux1 = U_local_elem(1); uy1 = U_local_elem(2); th1 = U_local_elem(3);
    ux2 = U_local_elem(4); uy2 = U_local_elem(5); th2 = U_local_elem(6);
    
    x_local = linspace(0, L, num_pts); xi = x_local / L;
    N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = L * (xi - 2*xi.^2 + xi.^3);
    N3 = 3*xi.^2 - 2*xi.^3;     N4 = L * (-xi.^2 + xi.^3);
    N_ax1 = 1 - xi;             N_ax2 = xi;
    
    def_x_local = x_local + (N_ax1*ux1 + N_ax2*ux2);
    def_y_local = 0 + (N1*uy1 + N2*th1 + N3*uy2 + N4*th2);
    
    X_def_global = x1 + def_x_local * c - def_y_local * s;
    Y_def_global = y1 + def_x_local * s + def_y_local * c;
    
    dx = gradient(X_def_global); dy = gradient(Y_def_global);
    len = sqrt(dx.^2 + dy.^2);
    nx = -dy ./ len; ny = dx ./ len;  
    
    X_top_def = X_def_global + nx * (w_beam/2); Y_top_def = Y_def_global + ny * (w_beam/2);
    X_bot_def = X_def_global - nx * (w_beam/2); Y_bot_def = Y_def_global - ny * (w_beam/2);
    X_poly_def = [X_top_def, fliplr(X_bot_def)]; Y_poly_def = [Y_top_def, fliplr(Y_bot_def)];
    fill(X_poly_def, Y_poly_def, 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'b', 'LineWidth', 1);
    
    nx_orig = -sin(theta); ny_orig = cos(theta);
    X_orig = linspace(x1, x2, num_pts); Y_orig = linspace(y1, y2, num_pts);
    X_top_orig = X_orig + nx_orig * (w_beam/2); Y_top_orig = Y_orig + ny_orig * (w_beam/2);
    X_bot_orig = X_orig - nx_orig * (w_beam/2); Y_bot_orig = Y_orig - ny_orig * (w_beam/2);
    X_poly_orig = [X_top_orig, fliplr(X_bot_orig)]; Y_poly_orig = [Y_top_orig, fliplr(Y_bot_orig)];
    fill(X_poly_orig, Y_poly_orig, [0.8 0.8 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'k', 'LineStyle', '--');
end

% Plot Static Proof Masses (Robust Check)
if exist('my_masses', 'var') && ~isempty(my_masses)
    for m = 1:numel(my_masses)
        Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
        L_x = my_masses(m).L_x;  L_y = my_masses(m).L_y;
        slaves = my_masses(m).nodes;
        
        corners_x = [-L_x/2, L_x/2, L_x/2, -L_x/2];
        corners_y = [-L_y/2, -L_y/2, L_y/2, L_y/2];
        fill(Xc + corners_x, Yc + corners_y, [0.9 0.9 0.9], 'FaceAlpha', 0.1, 'EdgeColor', 'k', 'LineStyle', '--');
        
        s_node = slaves(1);
        u_slave  = U_full(3*s_node - 2) * scale_factor;
        v_slave  = U_full(3*s_node - 1) * scale_factor;
        th_slave = U_full(3*s_node) * scale_factor; 
        
        dx_arm = Nodes(s_node, 1) - Xc; dy_arm = Nodes(s_node, 2) - Yc;
        U_com_x = u_slave + dy_arm * th_slave;
        U_com_y = v_slave - dx_arm * th_slave;
        U_com_th = th_slave;
        
        m_x_def = Xc + U_com_x + corners_x.*cos(U_com_th) - corners_y.*sin(U_com_th);
        m_y_def = Yc + U_com_y + corners_x.*sin(U_com_th) + corners_y.*cos(U_com_th);
        fill(m_x_def, m_y_def, [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
    end
end

plot(Nodes(:,1), Nodes(:,2), 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'k');
U_transl = reshape(U_full, 3, [])'; 
Nodes_deflected = Nodes + U_transl(:, 1:2) * scale_factor;
plot(Nodes_deflected(:,1), Nodes_deflected(:,2), 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
xlabel('X Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Deflection (Scale: %dx) | Applied Port Disp: %.1f \\mum', scale_factor, U_port*1e6), 'FontSize', 14);
legend('Deflected Shape', 'Original Shape', 'Location', 'best');


% -------------------------------------------------------------------------
% 7.2 Resonance Animation Plot
% -------------------------------------------------------------------------
disp('--- Preparing Resonance Animation ---');
mode_num = 1; 
amplification_factor = 20;
Phi_full = V_full(:, mode_num);
max_deflection = max(abs(Phi_full)); 
max_span = max(max(Nodes) - min(Nodes)); 
anim_scale = (max_span * amplification_factor) / max_deflection; 

figure('Name', sprintf('Mode %d Solid Animation', mode_num), 'Color', 'w', 'Position', [150, 150, 800, 700]);
hold on; grid on; axis equal;
title(sprintf('Mode %d Solid Vibration (%.2f Hz)', mode_num, freq_Hz_sorted(mode_num)), 'FontSize', 14);
xlabel('X Position (m)'); ylabel('Y Position (m)');
xlim([min(Nodes(:,1)) - max_span*0.2, max(Nodes(:,1)) + max_span*0.2]); 
ylim([min(Nodes(:,2)) - max_span*0.2, max(Nodes(:,2)) + max_span*0.2]);

h_anim_polys = gobjects(length(beams), 1);
poly_color = 'b'; poly_alpha = 0.5;

for i = 1:length(beams)
    x1 = beams(i).node_a(1); y1 = beams(i).node_a(2);
    x2 = beams(i).node_b(1); y2 = beams(i).node_b(2);
    theta_orig = beams(i).theta; w_beam = beams(i).w;
    
    nx_orig = -sin(theta_orig); ny_orig = cos(theta_orig);
    X_orig = [x1, x2]; Y_orig = [y1, y2];
    X_top_orig = X_orig + nx_orig * (w_beam/2); Y_top_orig = Y_orig + ny_orig * (w_beam/2);
    X_bot_orig = X_orig - nx_orig * (w_beam/2); Y_bot_orig = Y_orig - ny_orig * (w_beam/2);
    
    fill([X_top_orig, fliplr(X_bot_orig)], [Y_top_orig, fliplr(Y_bot_orig)], ...
         [0.8 0.8 0.8], 'FaceAlpha', 0.2, 'EdgeColor', 'k', 'LineStyle', '--');
    h_anim_polys(i) = fill([0 0 0], [0 0 0], poly_color, ...
                           'FaceAlpha', poly_alpha, 'EdgeColor', poly_color, 'LineWidth', 1);
end

if exist('my_masses', 'var') && ~isempty(my_masses)
    active_masses = numel(my_masses);
    h_mass_anim = gobjects(active_masses, 1);
    for m = 1:active_masses
        h_mass_anim(m) = fill([0 0 0], [0 0 0], [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
    end
else
    active_masses = 0;
end

for i = 1:num_nodes
    if Setting_matrix(i,9) == 1
        plot(Nodes(i,1), Nodes(i,2), 'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
    end
end

num_frames = 60; 
t_anim = linspace(0, 2*pi, num_frames);
num_pts = 40; 
disp('Start playing animation (close the window to stop)');

while ishandle(h_anim_polys(1))
    for f = 1:num_frames
        if ~ishandle(h_anim_polys(1)), break; end
        
        U_current = Phi_full * sin(t_anim(f)) * anim_scale;
        
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
            U_global_elem = U_current(dofs);
            U_local_elem = beams(i).R * U_global_elem; 
            
            ux1 = U_local_elem(1); uy1 = U_local_elem(2); th1 = U_local_elem(3);
            ux2 = U_local_elem(4); uy2 = U_local_elem(5); th2 = U_local_elem(6);
            
            L_i = beams(i).L; 
            x_local = linspace(0, L_i, num_pts); xi = x_local / L_i;
            
            N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = L_i * (xi - 2*xi.^2 + xi.^3);
            N3 = 3*xi.^2 - 2*xi.^3;     N4 = L_i * (-xi.^2 + xi.^3);
            N_ax1 = 1 - xi;             N_ax2 = xi;
            
            def_x_local = x_local + (N_ax1*ux1 + N_ax2*ux2);
            def_y_local = 0 + (N1*uy1 + N2*th1 + N3*uy2 + N4*th2);
            
            c = cos(beams(i).theta); s = sin(beams(i).theta);
            X_def_center = beams(i).node_a(1) + def_x_local * c - def_y_local * s;
            Y_def_center = beams(i).node_a(2) + def_x_local * s + def_y_local * c;
            
            w_beam = beams(i).w; 
            dx_gradient = gradient(X_def_center); dy_gradient = gradient(Y_def_center);
            len = sqrt(dx_gradient.^2 + dy_gradient.^2);
            len(len < 1e-12) = 1e-12; 
            nx = -dy_gradient ./ len; ny = dx_gradient ./ len;  
            
            X_top_def = X_def_center + nx * (w_beam/2); Y_top_def = Y_def_center + ny * (w_beam/2);
            X_bot_def = X_def_center - nx * (w_beam/2); Y_bot_def = Y_def_center - ny * (w_beam/2);
            X_poly_def = [X_top_def, fliplr(X_bot_def)]; Y_poly_def = [Y_top_def, fliplr(Y_bot_def)];
            
            set(h_anim_polys(i), 'XData', X_poly_def, 'YData', Y_poly_def);
        end
        
        if active_masses > 0
            for m = 1:active_masses
                Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
                L_x = my_masses(m).L_x;  L_y = my_masses(m).L_y;
                slaves = my_masses(m).nodes; 
                
                s_node = slaves(1);
                u_slave  = U_current(3*s_node - 2);
                v_slave  = U_current(3*s_node - 1);
                th_slave = U_current(3*s_node);
                
                dx_arm = Nodes(s_node, 1) - Xc; dy_arm = Nodes(s_node, 2) - Yc;
                U_com_x = u_slave + dy_arm * th_slave;
                U_com_y = v_slave - dx_arm * th_slave;
                U_com_th = th_slave; 
                
                corners_x = [-L_x/2, L_x/2, L_x/2, -L_x/2];
                corners_y = [-L_y/2, -L_y/2, L_y/2, L_y/2];
                
                m_x_def = Xc + U_com_x + corners_x.*cos(U_com_th) - corners_y.*sin(U_com_th);
                m_y_def = Yc + U_com_y + corners_x.*sin(U_com_th) + corners_y.*cos(U_com_th);
                
                set(h_mass_anim(m), 'XData', m_x_def, 'YData', m_y_def);
            end
        end
        
        drawnow; 
    end
end