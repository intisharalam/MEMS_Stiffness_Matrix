clear; clc;

%% 1. Define the Map (Nodes Matrix)

%% --- GEOMETRY PARAMETERS ---
L_long  = 500e-6;   % Length of elements 1 & 3
L_short = 100e-6;   % Length of elements 2 & 4
X_gap   = 1100e-6;  % Distance between left and right anchor pairs
Y_gap   = 600e-6;   % Vertical distance between top and bottom anchor pairs

%% --- USER FRIENDLY SETTING MATRIX ---
% Columns: [ X, Y, | Fx, Fy, Mz, | Ux_pre, Uy_pre, Th_pre, | Status ]
% Status: 1 = Fixed/Prescribed, 0 = Free
Setting_matrix = [
    % --- TOP LEFT SUSPENSION ---
    0,            0,         0, 0, 0,  0, 0, 0,  1; % Node 1: Anchor
    0,           -L_long,    0, 0, 0,  0, 0, 0,  0; % Node 2
    L_short,     -L_long,    0, 0, 0,  0, 0, 0,  0; % Node 3
    L_short,      0,         0, 0, 0,  0, 0, 0,  0; % Node 4
    L_short*2,    0,         0, 0, 0,  0, 0, 0,  0; % Node 5: Connects to Mass
    
    % --- TOP RIGHT SUSPENSION ---
    X_gap+L_short*4, 0,      0, 0, 0,  0, 0, 0,  1; % Node 6: Anchor
    X_gap+L_short*4, -L_long, 0, 0, 0,  0, 0, 0,  0; % Node 7
    X_gap+L_short*3, -L_long, 0, 0, 0,  0, 0, 0,  0; % Node 8
    X_gap+L_short*3, 0,      0, 0, 0,  0, 0, 0,  0; % Node 9
    X_gap+L_short*2, 0,      0, 0, 0,  0, 0, 0,  0; % Node 10: Connects to Mass
    
    % --- BOTTOM LEFT SUSPENSION ---
    0,           -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 1; % Node 11: Anchor
    0,           -Y_gap,        0, 0, 0, 0, 0, 0, 0; % Node 12
    L_short,     -Y_gap,        0, 0, 0, 0, 0, 0, 0; % Node 13
    L_short,     -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 0; % Node 14
    L_short*2,   -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 0; % Node 15: Connects to Mass
    
    % --- BOTTOM RIGHT SUSPENSION ---
    X_gap+L_short*4, -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 1; % Node 16: Anchor
    X_gap+L_short*4, -Y_gap,        0, 0, 0, 0, 0, 0, 0; % Node 17
    X_gap+L_short*3, -Y_gap,        0, 0, 0, 0, 0, 0, 0; % Node 18
    X_gap+L_short*3, -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 0; % Node 19
    X_gap+L_short*2, -Y_gap-L_long, 0, 0, 0, 0, 0, 0, 0; % Node 20: Connects to Mass
];

% define proof mass = [center_x, center_y, mass_length, mass_width]
my_masses(1) = createMass(1, 750e-6, -550e-6, 1.1e-3, 1.1e-3, 50e-6, 2330, [5,10,15,20]);

% Boundary conditions and force vector
% --- NODE EXTRACTION MUST BE DONE FIRST ---
Nodes = Setting_matrix(:, 1:2);
num_nodes = size(Nodes, 1);
total_dofs = 3 * num_nodes;    

% --- BOUNDARY CONDITIONS & VECTORS ---
constrained_dofs = [];
mobile_dofs = [];
F_full   = zeros(total_dofs, 1);
U_p_full = zeros(total_dofs, 1); % Store prescribed displacements

for i = 1:size(Setting_matrix, 1)
    dofs = [i*3-2, i*3-1, i*3];
    
    % Read forces from cols 3, 4, 5
    F_full(dofs) = Setting_matrix(i, 3:5)';
    
    % Read prescribed displacements from cols 6, 7, 8
    U_p_full(dofs) = Setting_matrix(i, 6:8)'; 
    
    % Check constraint status from col 9
    if Setting_matrix(i, 9) == 1 
        constrained_dofs = [constrained_dofs, dofs];
    else
        mobile_dofs = [mobile_dofs, dofs];
    end
end
% Note: Removed the buggy F_full = F_full' line. It's already a perfect column vector!

%% Mass constraint causing number of DOF drop
% All nodes linked by the RIGID MASS can be represented by the centroid of
% the mass along, resulting in drop of number of DOF

%% --- T matrix construction (multiple mass permitted) ---
% 1. Safety check for purely flexible systems (no rigid mass defined)
if ~exist('my_masses', 'var')
    my_masses = []; 
end
num_masses = numel(my_masses);

% 2. Identify slave and master nodes
slave_nodes = [];
for m = 1:num_masses
    slave_nodes = [slave_nodes, my_masses(m).nodes];
end
slave_nodes = unique(slave_nodes);
all_nodes = 1:num_nodes;
master_nodes = setdiff(all_nodes, slave_nodes);

% 3. Build T-Matrix
num_new_dofs = 3 * length(master_nodes) + 3 * num_masses;
T_matrix = zeros(total_dofs, num_new_dofs);
col_idx = 1;

for i = 1:length(master_nodes)
    n = master_nodes(i);       
    row_idx = 3 * n - 2;       
    T_matrix(row_idx : row_idx+2, col_idx : col_idx+2) = eye(3);
    col_idx = col_idx + 3;
end

com_col = col_idx;
for m = 1:num_masses
    current_mass = my_masses(m);
    current_slaves = current_mass.nodes;
    
    for i = 1:length(current_slaves)
        n = current_slaves(i);
        row_idx = 3 * n - 2;
        
        dx = Nodes(n, 1) - current_mass.x_com;
        dy = Nodes(n, 2) - current_mass.y_com;
        
        T_matrix(row_idx : row_idx+2, com_col : com_col+2) = [
            1, 0, -dy;   
            0, 1,  dx;   
            0, 0,   1  
        ];
    end
    com_col = com_col + 3; 
end
disp('--- T Matrix Assembly Complete! ---');
%% 2. Create Beam Objects using our Function

w = 10e-6;
t = 50e-6;
E_Si = 130e9; % not in use for anisotropic analysis
rho_Si = 2330;

% wafer definition
wafer_type = '100';

% Create an array of structs (objects) to hold our beams
beams(1) = createBeam(1, 2, Nodes, w, t, rho_Si, wafer_type);
beams(2) = createBeam(2, 3, Nodes, w, t, rho_Si, wafer_type);
beams(3) = createBeam(3, 4, Nodes, w, t, rho_Si, wafer_type);
beams(4) = createBeam(4, 5, Nodes, w, t, rho_Si, wafer_type);
beams(5) = createBeam(6, 7, Nodes, w, t, rho_Si, wafer_type);
beams(6) = createBeam(7, 8, Nodes, w, t, rho_Si, wafer_type);
beams(7) = createBeam(8, 9, Nodes, w, t, rho_Si, wafer_type);
beams(8) = createBeam(9,10, Nodes, w, t, rho_Si, wafer_type);
beams(9) = createBeam(11, 12, Nodes, w, t, rho_Si, wafer_type);
beams(10) = createBeam(12, 13, Nodes, w, t, rho_Si, wafer_type);
beams(11) = createBeam(13, 14, Nodes, w, t, rho_Si, wafer_type);
beams(12) = createBeam(14, 15, Nodes, w, t, rho_Si, wafer_type);
beams(13) = createBeam(16, 17, Nodes, w, t, rho_Si, wafer_type);
beams(14) = createBeam(17, 18, Nodes, w, t, rho_Si, wafer_type);
beams(15) = createBeam(18, 19, Nodes, w, t, rho_Si, wafer_type);
beams(16) = createBeam(19, 20, Nodes, w, t, rho_Si, wafer_type);

% disp('--- calculation test for anisotropic young's modulus ---');
for i = 1:length(beams)
    deg = beams(i).theta * 180 / pi; 
    e_gpa = beams(i).E_local / 1e9;  
    fprintf('Beam %d: angle = %5.1f degree, local E = %6.2f GPa\n', i, deg, e_gpa);
end

%% 3. BUILD ORIGINAL GLOBAL MATRICES (K_old & M_old)
disp('--- Building Original Global Matrices ---');

include_beam_mass = true; % Toggle: false for mass-less suspension (Coursework mode)

K_global_old = zeros(total_dofs, total_dofs);
M_global_old = zeros(total_dofs, total_dofs); 

for i = 1:length(beams)
    n1 = beams(i).n1;
    n2 = beams(i).n2;
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    
    % Assemble beam stiffness (always active)
    K_global_old(dofs, dofs) = K_global_old(dofs, dofs) + beams(i).K;
    
    % Assemble beam mass (only if toggle is true)
    if include_beam_mass
        M_global_old(dofs, dofs) = M_global_old(dofs, dofs) + beams(i).M;
    end
end
disp('Original Global K (and M) Assembly Complete!');

%% 4. MATRIX REDUCTION & MULTIPLE MASS INJECTION
disp('--- Applying T-Matrix Reduction & Injecting Masses ---');

% A. Reduce the Stiffness Matrix (Kinematic condensation)
K_new = T_matrix' * K_global_old * T_matrix;

% B. Reduce the Mass Matrix
if include_beam_mass
    M_new = T_matrix' * M_global_old * T_matrix;
else
    M_new = zeros(num_new_dofs, num_new_dofs); % Pure rigid mass system
end

% C. Inject Rigid Proof Masses into the Reduced System
% The COM DOFs for the masses start immediately after all master nodes
com_col = 3 * length(master_nodes) + 1; 

for m = 1:numel(my_masses)
    % Inject translational mass (M) and rotational inertia (Iz) for current mass
    M_new(com_col,     com_col)     = M_new(com_col,     com_col)     + my_masses(m).M;
    M_new(com_col + 1, com_col + 1) = M_new(com_col + 1, com_col + 1) + my_masses(m).M;
    M_new(com_col + 2, com_col + 2) = M_new(com_col + 2, com_col + 2) + my_masses(m).Iz;
    
    % Move the pointer by 3 to point to the next proof mass's COM
    com_col = com_col + 3; 
end

disp('T-Matrix Reduction and Multiple Mass Injection Complete!');

%% =========================================================================
%% 5. MATRIX PARTITIONING & BOUNDARY CONDITIONS
%% =========================================================================
disp('--- 5. Setting up Boundary Conditions & Matrix Partitioning ---');

constrained_dofs_new = [];
mobile_dofs_new = [];
U_p_new = zeros(num_new_dofs, 1); % Prescribed displacements in reduced system
col_idx = 1;

% 1. Map constraints and prescribed displacements for Master Nodes
for i = 1:length(master_nodes)
    n = master_nodes(i);
    dofs_new = [col_idx, col_idx+1, col_idx+2];
    dofs_old = [3*n-2, 3*n-1, 3*n];
    
    % Transfer prescribed displacement values from old to new system
    U_p_new(dofs_new) = U_p_full(dofs_old);
    
    % Col 9 is the constraint flag
    if Setting_matrix(n, 9) == 1 
        constrained_dofs_new = [constrained_dofs_new, dofs_new];
    else
        mobile_dofs_new = [mobile_dofs_new, dofs_new];
    end
    col_idx = col_idx + 3;
end

% 2. Mass DOFs (COM) are always free to move
mass_dofs = col_idx : num_new_dofs;
mobile_dofs_new = [mobile_dofs_new, mass_dofs];

% 3. Transform Global Force Vector to Reduced System
F_new = T_matrix' * F_full; 

% 4. Partition the Matrices! (The core of prescribed displacement solving)
f = mobile_dofs_new;      % Free DOFs
p = constrained_dofs_new; % Prescribed DOFs (Walls and forced displacements)

K_ff = K_new(f, f);
K_fp = K_new(f, p);
F_f  = F_new(f);
U_p  = U_p_new(p); % The actual values of forced displacements


% 4. Partition the Matrices! (The core of prescribed displacement solving)
f = mobile_dofs_new;      % Free DOFs
p = constrained_dofs_new; % Prescribed DOFs (Walls and forced displacements)
K_ff = K_new(f, f);
K_fp = K_new(f, p);
F_f  = F_new(f);
U_p  = U_p_new(p); % The actual values of forced displacements

% ---> NEW: Pass the correct matrices to the Modal Analyzer (Section 5.5) <---
K_red = K_ff;
M_red = M_new(f, f); 

disp('--- Matrices Partitioned! Ready for Solving. ---');

%% =========================================================================
%% 5.4 STATIC SOLVE WITH PRESCRIBED DISPLACEMENTS
%% =========================================================================
disp('--- Solving Static Deflection ---');

% The Magic Equation: K_ff * U_f + K_fp * U_p = F_f 
% Therefore: U_f = K_ff \ (F_f - K_fp * U_p)

F_eff = F_f - K_fp * U_p; % Calculate effective force from prescribed movement
U_f = K_ff \ F_eff;       % Solve for unknown displacements

% Reconstruct the full displacement vector for the reduced system
U_full_new = zeros(num_new_dofs, 1);
U_full_new(f) = U_f; % Insert solved free displacements
U_full_new(p) = U_p; % Insert the forced prescribed displacements back!

% Reverse kinematic mapping: Unpack COM displacements to all slave nodes
U_full = T_matrix * U_full_new; 
disp('Static solve complete and displacements unpacked!');

%% 5.5 MODAL ANALYSIS (Frequencies & Mode Shapes)
disp('--- Solving Eigenvalues for Resonance Modes ---');

% Solve the generalized eigenvalue problem: (K - w^2 M) = 0
[V_red, D] = eig(full(K_red), full(M_red)); 
omega = sqrt(max(0, diag(D)));              
[freq_Hz_sorted, sort_idx] = sort(omega / (2*pi)); 

% Sort mode shapes according to ascending frequencies
V_sorted_new = V_red(:, sort_idx);

% Print top 4 resonance frequencies
fprintf('\n--- Top Resonance Frequencies ---\n');
for i = 1:length(freq_Hz_sorted)
    fprintf('  Mode %d: %10.2f Hz\n', i, freq_Hz_sorted(i));
end
fprintf('---------------------------------\n\n');

% Unpack all mode shapes back to the original full global system (3N DOFs)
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


%% 6. Visualize the Deformed Structure
scale_factor = 1;     
num_pts = 100;        % Interpolation points per beam for smooth curves

figure('Name', 'Solid L-Shaped Structure Deflection', 'Color', 'w', 'Position', [100, 100, 800, 700]);
hold on; grid on; axis equal;

% Loop through each beam to plot them one by one
for i = 1:length(beams)
    % --- 1. Get nodal coordinates and properties ---
    n1 = beams(i).n1; n2 = beams(i).n2;
    x1 = beams(i).node_a(1); y1 = beams(i).node_a(2);
    x2 = beams(i).node_b(1); y2 = beams(i).node_b(2);
    
    L = beams(i).L; theta = beams(i).theta; w_beam = beams(i).w; 
    
    % --- 2. Extract and Scale Global DOFs for this element ---
    dofs = [3*n1-2 : 3*n1,  3*n2-2 : 3*n2];
    U_global_elem = U_full(dofs) * scale_factor; 
    
    % --- 3. Transform Global DOFs to Local DOFs ---
    c = cos(theta); s = sin(theta);
    U_local_elem = beams(i).R * U_global_elem;
    
    ux1 = U_local_elem(1); uy1 = U_local_elem(2); th1 = U_local_elem(3);
    ux2 = U_local_elem(4); uy2 = U_local_elem(5); th2 = U_local_elem(6);
    
    % --- 4. Hermite Interpolation in LOCAL coordinates ---
    x_local = linspace(0, L, num_pts); xi = x_local / L;
    N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = L * (xi - 2*xi.^2 + xi.^3);
    N3 = 3*xi.^2 - 2*xi.^3;     N4 = L * (-xi.^2 + xi.^3);
    N_ax1 = 1 - xi;             N_ax2 = xi;
    
    % Deflection in local coordinates
    def_x_local = x_local + (N_ax1*ux1 + N_ax2*ux2);
    def_y_local = 0 + (N1*uy1 + N2*th1 + N3*uy2 + N4*th2);
    
    % --- 5. Transform the curved points back to GLOBAL coordinates ---
    X_def_global = x1 + def_x_local * c - def_y_local * s;
    Y_def_global = y1 + def_x_local * s + def_y_local * c;
    
    % 1D Line to 2D Solid Polygon
    dx = gradient(X_def_global); dy = gradient(Y_def_global);
    len = sqrt(dx.^2 + dy.^2);
    nx = -dy ./ len; ny = dx ./ len;  
    
    X_top_def = X_def_global + nx * (w_beam/2); Y_top_def = Y_def_global + ny * (w_beam/2);
    X_bot_def = X_def_global - nx * (w_beam/2); Y_bot_def = Y_def_global - ny * (w_beam/2);
    X_poly_def = [X_top_def, fliplr(X_bot_def)]; Y_poly_def = [Y_top_def, fliplr(Y_bot_def)];
    fill(X_poly_def, Y_poly_def, 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'b', 'LineWidth', 1);
    
    % Original undeformed shape
    nx_orig = -sin(theta); ny_orig = cos(theta);
    X_orig = linspace(x1, x2, num_pts); Y_orig = linspace(y1, y2, num_pts);
    X_top_orig = X_orig + nx_orig * (w_beam/2); Y_top_orig = Y_orig + ny_orig * (w_beam/2);
    X_bot_orig = X_orig - nx_orig * (w_beam/2); Y_bot_orig = Y_orig - ny_orig * (w_beam/2);
    X_poly_orig = [X_top_orig, fliplr(X_bot_orig)]; Y_poly_orig = [Y_top_orig, fliplr(Y_bot_orig)];
    fill(X_poly_orig, Y_poly_orig, [0.8 0.8 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'k', 'LineStyle', '--');
end

% --- Plot Static Proof Masses (Robust Check) ---
if exist('my_masses', 'var') && ~isempty(my_masses)
    for m = 1:numel(my_masses)
        Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
        L_x = my_masses(m).L_x;  L_y = my_masses(m).L_y;
        slaves = my_masses(m).nodes;
        
        % 1. Draw original undeformed mass (dashed)
        corners_x = [-L_x/2, L_x/2, L_x/2, -L_x/2];
        corners_y = [-L_y/2, -L_y/2, L_y/2, L_y/2];
        fill(Xc + corners_x, Yc + corners_y, [0.9 0.9 0.9], 'FaceAlpha', 0.1, 'EdgeColor', 'k', 'LineStyle', '--');
        
        % 2. Derive deformed COM position using reverse kinematics
        s_node = slaves(1);
        u_slave  = U_full(3*s_node - 2) * scale_factor;
        v_slave  = U_full(3*s_node - 1) * scale_factor;
        th_slave = U_full(3*s_node) * scale_factor; 
        
        dx_arm = Nodes(s_node, 1) - Xc;
        dy_arm = Nodes(s_node, 2) - Yc;
        
        U_com_x = u_slave + dy_arm * th_slave;
        U_com_y = v_slave - dx_arm * th_slave;
        U_com_th = th_slave;
        
        % Calculate deformed polygon coordinates
        m_x_def = Xc + U_com_x + corners_x.*cos(U_com_th) - corners_y.*sin(U_com_th);
        m_y_def = Yc + U_com_y + corners_x.*sin(U_com_th) + corners_y.*cos(U_com_th);
        
        fill(m_x_def, m_y_def, [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
    end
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


%% Animation 
disp('--- Preparing Resonance Animation ---');
% Set mode number and animation amplification factor
mode_num = 1; % Changed to 1 as 4 might not exist for simpler systems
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

% Initialize beam graphics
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

% Initialize proof mass graphics (Robust Check)
if exist('my_masses', 'var') && ~isempty(my_masses)
    active_masses = numel(my_masses);
    h_mass_anim = gobjects(active_masses, 1);
    for m = 1:active_masses
        h_mass_anim(m) = fill([0 0 0], [0 0 0], [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
    end
else
    active_masses = 0;
end

% Draw fixed anchors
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
        
        % 1. Update Beams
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
        
        % 2. Update Proof Masses
        if active_masses > 0
            for m = 1:active_masses
                Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
                L_x = my_masses(m).L_x;  L_y = my_masses(m).L_y;
                slaves = my_masses(m).nodes; 
                
                s_node = slaves(1);
                u_slave  = U_current(3*s_node - 2);
                v_slave  = U_current(3*s_node - 1);
                th_slave = U_current(3*s_node);
                
                dx_arm = Nodes(s_node, 1) - Xc;
                dy_arm = Nodes(s_node, 2) - Yc;
                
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