function MEMS_MultiMass_GUI
    clc; close all;
    
    %% ================= 1. UI SETUP & LAYOUT =================
    fig = uifigure('Name','MEMS Multi-Body Dynamics Simulator','Position',[100 50 1200 800]);
    fig.UserData.stopAnimation = false; 
    
    layoutGrid = uigridlayout(fig,[2 2]);
    layoutGrid.RowHeight = {130, '1x'}; 
    layoutGrid.ColumnWidth = {'1x', '1x'};
    
    ctrlPanel = uipanel(layoutGrid,'Title','Initial Conditions (Check box to clamp & set value)');
    ctrlPanel.Layout.Row = 1;
    ctrlPanel.Layout.Column = [1 2];
    
    ctrlGrid = uigridlayout(ctrlPanel,[2 7]);
    ctrlGrid.RowHeight = {'1x', '1x'}; 
    ctrlGrid.ColumnWidth = {'fit','1x', 'fit','1x', 'fit','1x', '1x'};
    
    %% ================= BASE GEOMETRY & DEFINITIONS =================
    % --- Primary geometric parameters ---
    L_long  = 500e-6;    % Vertical beam length
    L_short = 100e-6;    % Horizontal beam segment
    X_gap   = 1100e-6;   % Horizontal spacing between left/right anchors
    Y_gap   = 600e-6;    % Vertical spacing between top/bottom anchors
    
    % Derived positions (keeps logic clean)
    X_right = X_gap + 4*L_short;
    
    %% --- SETTING MATRIX FORMAT ---
    % [ X, Y | Fx Fy Mz | Ux Uy Th | Status ]
    % Status: 1 = Fixed (anchor), 0 = free
    
    Base_Setting_matrix = [
    
        %% -------- TOP LEFT --------
        0,              0,           0,0,0,   0,0,0,   1;  % Node 1 (Anchor)
        0,             -L_long,      0,0,0,   0,0,0,   0;  % Node 2
        L_short,       -L_long,      0,0,0,   0,0,0,   0;  % Node 3
        L_short,        0,           0,0,0,   0,0,0,   0;  % Node 4
        2*L_short,      0,           0,0,0,   0,0,0,   0;  % Node 5 (to mass)
    
        %% -------- TOP RIGHT --------
        X_right,        0,           0,0,0,   0,0,0,   1;  % Node 6 (Anchor)
        X_right,       -L_long,      0,0,0,   0,0,0,   0;  % Node 7
        X_right-L_short, -L_long,    0,0,0,   0,0,0,   0;  % Node 8
        X_right-L_short,  0,         0,0,0,   0,0,0,   0;  % Node 9
        X_right-2*L_short,0,         0,0,0,   0,0,0,   0;  % Node 10 (to mass)
    
        %% -------- BOTTOM LEFT --------
        0,             -Y_gap-L_long, 0,0,0,  0,0,0,   1;  % Node 11 (Anchor)
        0,             -Y_gap,        0,0,0,  0,0,0,   0;  % Node 12
        L_short,       -Y_gap,        0,0,0,  0,0,0,   0;  % Node 13
        L_short,       -Y_gap-L_long, 0,0,0,  0,0,0,   0;  % Node 14
        2*L_short,     -Y_gap-L_long, 0,0,0,  0,0,0,   0;  % Node 15 (to mass)
    
        %% -------- BOTTOM RIGHT --------
        X_right,       -Y_gap-L_long, 0,0,0,  0,0,0,   1;  % Node 16 (Anchor)
        X_right,       -Y_gap,        0,0,0,  0,0,0,   0;  % Node 17
        X_right-L_short,-Y_gap,       0,0,0,  0,0,0,   0;  % Node 18
        X_right-L_short,-Y_gap-L_long,0,0,0,  0,0,0,   0;  % Node 19
        X_right-2*L_short,-Y_gap-L_long,0,0,0,0,0,0,   0;  % Node 20 (to mass)
    ];
    
    % Define MULTIPLE Masses here!
    my_masses(1) = createMass(1, 750e-6, -550e-6, 1.1e-3, 1.1e-3, 50e-6, 2330, [5, 10, 15, 20]);
    
    num_nodes = size(Base_Setting_matrix, 1);
    anchor_nodes = find(Base_Setting_matrix(:,9) == 1)';
    slave_nodes = [];
    for m = 1:numel(my_masses)
        slave_nodes = [slave_nodes, my_masses(m).nodes];
    end
    valid_master_nodes = setdiff(1:num_nodes, union(anchor_nodes, slave_nodes));
    nodeList = strtrim(cellstr(num2str(valid_master_nodes')));
    for m = 1:numel(my_masses)
        nodeList{end+1} = sprintf('Mass %d COM', m);
    end
    
    % Row 1 Controls
    lblTarget = uilabel(ctrlGrid,'Text','Pull Target:');
    lblTarget.Layout.Row = 1; lblTarget.Layout.Column = 1;
    
    nodeDropdown = uidropdown(ctrlGrid,'Items',nodeList,'Value','Mass 1 COM');
    nodeDropdown.Layout.Row = 1; nodeDropdown.Layout.Column = 2;
    
    cbUx = uicheckbox(ctrlGrid,'Text','Set Ux (um):','Value',1);
    cbUx.Layout.Row = 1; cbUx.Layout.Column = 3;
    editUx = uieditfield(ctrlGrid,'numeric','Value',50);
    editUx.Layout.Row = 1; editUx.Layout.Column = 4;
    
    cbUy = uicheckbox(ctrlGrid,'Text','Set Uy (um):','Value',0);
    cbUy.Layout.Row = 1; cbUy.Layout.Column = 5;
    editUy = uieditfield(ctrlGrid,'numeric','Value',0);
    editUy.Layout.Row = 1; editUy.Layout.Column = 6;
    
    startBtn = uibutton(ctrlGrid,'Text','▶ Simulate & Animate',...
        'ButtonPushedFcn',@(btn,event) runTransient(), ...
        'BackgroundColor', [0.2 0.6 0.3], 'FontColor', 'w', 'FontWeight', 'bold');
    startBtn.Layout.Row = 1; startBtn.Layout.Column = 7;
    
    % Row 2 Controls
    cbTh = uicheckbox(ctrlGrid,'Text','Set Th (rad):','Value',0);
    cbTh.Layout.Row = 2; cbTh.Layout.Column = 3;
    editTh = uieditfield(ctrlGrid,'numeric','Value',0);
    editTh.Layout.Row = 2; editTh.Layout.Column = 4;
    
    stopBtn = uibutton(ctrlGrid,'Text','■ Stop',...
        'ButtonPushedFcn',@(btn,event) stopTransient(), ...
        'BackgroundColor', [0.8 0.2 0.2], 'FontColor', 'w', 'FontWeight', 'bold');
    stopBtn.Layout.Row = 2; stopBtn.Layout.Column = 7;
    
    % ---- Animation Axes ----
    axAnim = uiaxes(layoutGrid);
    axAnim.Layout.Row = 2; axAnim.Layout.Column = [1 2];
    title(axAnim,'Real-Time Transient Free Vibration');
    axis(axAnim,'equal'); grid(axAnim,'on');

    %% ================= 2. CALLBACK FUNCTIONS =================
    function stopTransient()
        fig.UserData.stopAnimation = true;
    end

    function runTransient()
        fig.UserData.stopAnimation = false; 
        
        Nodes = Base_Setting_matrix(:,1:2);
        total_dofs = 3 * num_nodes;
        
        w = 10e-6; t = 50e-6; rho = 2330; wafer_type = '100';
        beams(1) = createBeam(1, 2, Nodes, w, t, rho, wafer_type);
        beams(2) = createBeam(2, 3, Nodes, w, t, rho, wafer_type);
        beams(3) = createBeam(3, 4, Nodes, w, t, rho, wafer_type);
        beams(4) = createBeam(4, 5, Nodes, w, t, rho, wafer_type);
        beams(5) = createBeam(6, 7, Nodes, w, t, rho, wafer_type);
        beams(6) = createBeam(7, 8, Nodes, w, t, rho, wafer_type);
        beams(7) = createBeam(8, 9, Nodes, w, t, rho, wafer_type);
        beams(8) = createBeam(9, 10, Nodes, w, t, rho, wafer_type);
        beams(9) = createBeam(11, 12, Nodes, w, t, rho, wafer_type);
        beams(10)= createBeam(12, 13, Nodes, w, t, rho, wafer_type);
        beams(11)= createBeam(13, 14, Nodes, w, t, rho, wafer_type);
        beams(12)= createBeam(14, 15, Nodes, w, t, rho, wafer_type);
        beams(13)= createBeam(16, 17, Nodes, w, t, rho, wafer_type);
        beams(14)= createBeam(17, 18, Nodes, w, t, rho, wafer_type);
        beams(15)= createBeam(18, 19, Nodes, w, t, rho, wafer_type);
        beams(16)= createBeam(19, 20, Nodes, w, t, rho, wafer_type);
        
        %% ASSEMBLE GLOBAL MATRICES
        K_global = zeros(total_dofs);
        M_global = zeros(total_dofs);
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dof = [3*n1-2:3*n1, 3*n2-2:3*n2];
            K_global(dof,dof) = K_global(dof,dof) + beams(i).K;
            M_global(dof,dof) = M_global(dof,dof) + beams(i).M;
        end
        
        %% REDUCTION (T-MATRIX)
        num_masses = numel(my_masses);
        master_nodes = setdiff(1:num_nodes, slave_nodes);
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
                    1, 0, -dy;   0, 1,  dx;   0, 0,   1  
                ];
            end
            com_col = com_col + 3; 
        end
        
        K_new = T_matrix' * K_global * T_matrix;
        M_new = T_matrix' * M_global * T_matrix;
        
        com_col = 3 * length(master_nodes) + 1; 
        for m = 1:num_masses
            M_new(com_col,     com_col)     = M_new(com_col,     com_col)     + my_masses(m).M;
            M_new(com_col + 1, com_col + 1) = M_new(com_col + 1, com_col + 1) + my_masses(m).M;
            M_new(com_col + 2, com_col + 2) = M_new(com_col + 2, com_col + 2) + my_masses(m).Iz;
            com_col = com_col + 3;
        end
        
        %% IDENTIFY DOFS
        constrained_dofs_new = [];
        mobile_dofs_new = [];
        col_idx = 1;
        for i = 1:length(master_nodes)
            n = master_nodes(i);
            dofs_new = [col_idx, col_idx+1, col_idx+2];
            if Base_Setting_matrix(n, 9) == 1 
                constrained_dofs_new = [constrained_dofs_new, dofs_new];
            else
                mobile_dofs_new = [mobile_dofs_new, dofs_new];
            end
            col_idx = col_idx + 3;
        end
        
        com_dofs = col_idx : num_new_dofs;
        mobile_dofs_new = [mobile_dofs_new, com_dofs];
        
        K_red = K_new(mobile_dofs_new, mobile_dofs_new);
        M_red = M_new(mobile_dofs_new, mobile_dofs_new);
        
        %% CALCULATE EXACT INITIAL DEFORMATION (U0)
        sel_node_str = nodeDropdown.Value;
        is_mass_pull = startsWith(sel_node_str, 'Mass');
        
        if is_mass_pull
            % Extract which mass was selected (e.g., 'Mass 2 COM' -> 2)
            parsed = sscanf(sel_node_str, 'Mass %d COM');
            if isempty(parsed), parsed = 1; end
            mass_id = parsed(1);
            
            % Locate the exact 3 DOFs for this specific mass in the reduced system
            com_start_idx = 3 * length(master_nodes) + 3 * (mass_id - 1) + 1;
            target_dofs_new = [com_start_idx, com_start_idx+1, com_start_idx+2];
        else
            node_id = str2double(sel_node_str);
            master_idx = find(master_nodes == node_id);
            if isempty(master_idx), master_idx = 1; end 
            base = 3*(master_idx-1) + 1;
            target_dofs_new = [base, base+1, base+2];
        end
        
        [~, loc] = ismember(target_dofs_new, mobile_dofs_new);
        
        p_idx = []; U_p = [];
        if cbUx.Value && loc(1) > 0, p_idx(end+1) = loc(1); U_p(end+1) = editUx.Value * 1e-6; end
        if cbUy.Value && loc(2) > 0, p_idx(end+1) = loc(2); U_p(end+1) = editUy.Value * 1e-6; end
        if cbTh.Value && loc(3) > 0, p_idx(end+1) = loc(3); U_p(end+1) = editTh.Value; end
        
        f_idx = setdiff(1:length(mobile_dofs_new), p_idx);
        
        if isempty(p_idx)
            U0_red = zeros(length(mobile_dofs_new), 1);
        else
            K_ff = K_red(f_idx, f_idx);
            K_fp = K_red(f_idx, p_idx);
            U0_f = -K_ff \ (K_fp * U_p(:)); 
            
            U0_red = zeros(length(mobile_dofs_new), 1);
            U0_red(p_idx) = U_p(:);
            U0_red(f_idx) = U0_f;
        end
        
        %% MODAL SUPERPOSITION FOR FREE VIBRATION
        [V_red, D] = eig(full(K_red), full(M_red)); 
        omega = sqrt(max(0, diag(D)));              
        [freq_Hz_sorted, sort_idx] = sort(omega / (2*pi)); 
        V_sorted = V_red(:, sort_idx);
        
        M_modal = V_sorted' * M_red * V_sorted;
        V_norm = V_sorted * diag(1 ./ sqrt(diag(M_modal)));
        q0 = V_norm' * M_red * U0_red;
        omega_sorted = freq_Hz_sorted * 2 * pi;
        
        %% ANIMATION LOOP PREP
        f1 = freq_Hz_sorted(1); T1 = 1/f1;
        t_total = 10 * T1; 
        num_frames = 250;
        t_vec = linspace(0, t_total, num_frames);
        
        cla(axAnim); hold(axAnim,'on');
        max_span = max(Nodes(:,1)) - min(Nodes(:,1)); 
        xlim(axAnim, [min(Nodes(:,1)) - max_span*0.2, max(Nodes(:,1)) + max_span*0.2]); 
        ylim(axAnim, [min(Nodes(:,2)) - max_span*0.2, max(Nodes(:,2)) + max_span*0.2]);
        
        max_u_phys = max(abs(U0_red));
        vis_scale = (max_span * 0.1) / max_u_phys;
        if vis_scale < 1 || isinf(vis_scale) || isnan(vis_scale), vis_scale = 1; end
        title(axAnim, sprintf('Coupled Multi-Mass Vibration | Fundamental Freq: %.1f Hz | Vis Scale: %dx', f1, round(vis_scale)));
        
        scatter(axAnim, Nodes(Base_Setting_matrix(:,9)==1,1), Nodes(Base_Setting_matrix(:,9)==1,2), 50, 'ks', 'filled');
        
        h_polys = gobjects(length(beams), 1);
        for i = 1:length(beams)
            h_polys(i) = fill(axAnim, [0 0], [0 0], 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'b');
        end
        
        % Initialize multiple graphic objects for multiple masses
        h_mass = gobjects(num_masses, 1);
        for m = 1:num_masses
            h_mass(m) = fill(axAnim, [0 0], [0 0], [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
        end
        
        num_pts = 30;
        
        %% HIGH FPS RENDER LOOP
        while ~fig.UserData.stopAnimation
            for i = 1:num_frames
                if fig.UserData.stopAnimation, break; end
                
                t = t_vec(i);
                
                U_t_red = zeros(length(mobile_dofs_new), 1);
                for mode = 1:min(10, length(omega_sorted))
                    q_i_t = q0(mode) * cos(omega_sorted(mode) * t);
                    U_t_red = U_t_red + V_norm(:, mode) * q_i_t;
                end
                
                U_new = zeros(num_new_dofs, 1);
                U_new(mobile_dofs_new) = U_t_red;
                U_full = T_matrix * U_new * vis_scale; 
                
                for b = 1:length(beams)
                    n1 = beams(b).n1; n2 = beams(b).n2;
                    dof = [3*n1-2:3*n1, 3*n2-2:3*n2];
                    U_local = beams(b).R * U_full(dof);
                    
                    x_loc = linspace(0, beams(b).L, num_pts); xi = x_loc / beams(b).L;
                    N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = beams(b).L*(xi - 2*xi.^2 + xi.^3);
                    N3 = 3*xi.^2 - 2*xi.^3; N4 = beams(b).L*(-xi.^2 + xi.^3);
                    
                    def_x = x_loc + ((1-xi)*U_local(1) + xi*U_local(4));  
                    def_y = N1*U_local(2) + N2*U_local(3) + N3*U_local(5) + N4*U_local(6); 
                    
                    c = cos(beams(b).theta); s = sin(beams(b).theta);
                    X_def = beams(b).node_a(1) + def_x*c - def_y*s;
                    Y_def = beams(b).node_a(2) + def_x*s + def_y*c;
                    
                    dx = gradient(X_def); dy = gradient(Y_def); len = sqrt(dx.^2 + dy.^2); len(len<1e-12)=1e-12;
                    nx = -dy./len; ny = dx./len; w_b = beams(b).w;
                    
                    set(h_polys(b), 'XData', [X_def+nx*w_b/2, fliplr(X_def-nx*w_b/2)], ...
                                    'YData', [Y_def+ny*w_b/2, fliplr(Y_def-ny*w_b/2)]);
                end
                
                % Update each mass dynamically
                for m = 1:num_masses
                    Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
                    slaves = my_masses(m).nodes; s_node = slaves(1);
                    U_com_x = U_full(3*s_node - 2) + (Nodes(s_node, 2) - Yc) * U_full(3*s_node);
                    U_com_y = U_full(3*s_node - 1) - (Nodes(s_node, 1) - Xc) * U_full(3*s_node);
                    U_com_th = U_full(3*s_node);
                    
                    Lx = my_masses(m).L_x; Ly = my_masses(m).L_y;
                    cx = [-Lx/2, Lx/2, Lx/2, -Lx/2]; cy = [-Ly/2, -Ly/2, Ly/2, Ly/2];
                    mx = Xc + U_com_x + cx.*cos(U_com_th) - cy.*sin(U_com_th);
                    my = Yc + U_com_y + cx.*sin(U_com_th) + cy.*cos(U_com_th);
                    
                    set(h_mass(m), 'XData', mx, 'YData', my);
                end
                
                drawnow limitrate;
                pause(0.025);
            end
        end
    end
end