function MEMS_Static_MultiMass_GUI
    clc; close all;
    
    %% ================= 1. BASE GEOMETRY & DEFINITIONS =================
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


    Nodes = Base_Setting_matrix(:,1:2);
    num_nodes = size(Nodes,1);
    
    % --- DEFINE MULTIPLE MASSES HERE ---
    my_masses(1) = createMass(1, 750e-6, -550e-6, 1.1e-3, 1.1e-3, 50e-6, 2330, [5, 10,15,20]);
    
    if ~exist('my_masses', 'var'), my_masses = []; end
    num_masses = numel(my_masses);
    
    % Identify active nodes to populate the dropdown intelligently
    anchor_nodes = find(Base_Setting_matrix(:,9) == 1)';
    slave_nodes = [];
    for m = 1:num_masses
        slave_nodes = [slave_nodes, my_masses(m).nodes];
    end
    all_nodes = 1:num_nodes;
    
    valid_master_nodes = setdiff(all_nodes, union(anchor_nodes, slave_nodes));
    
    nodeList = strtrim(cellstr(num2str(valid_master_nodes')));
    for m = 1:num_masses
        nodeList{end+1} = sprintf('Mass %d COM', m);
    end
    
    %% ================= 2. UI SETUP =================
    fig = uifigure('Name','MEMS Static Multi-Body Solver','Position',[100 100 1200 850]);
    layoutGrid = uigridlayout(fig,[3 2]);
    layoutGrid.RowHeight = {100,'1x','1.5x'};
    layoutGrid.ColumnWidth = {'1x','1x'};
    
    % ---- Control Panel ----
    inputPanel = uipanel(layoutGrid,'Title','Static Boundary Conditions (Check box to clamp & set value)');
    inputPanel.Layout.Row = 1;
    inputPanel.Layout.Column = [1 2];
    
    inputGrid = uigridlayout(inputPanel,[2 7]);
    inputGrid.RowHeight = {'1x', '1x'};
    inputGrid.ColumnWidth = {'fit','1x', 'fit','1x', 'fit','1x', '1x'};
    
    % Row 1
    lblTarget = uilabel(inputGrid,'Text','Target:');
    lblTarget.Layout.Row = 1; lblTarget.Layout.Column = 1;
    
    nodeDropdown = uidropdown(inputGrid,'Items',nodeList,'Value','Mass 1 COM');
    nodeDropdown.Layout.Row = 1; nodeDropdown.Layout.Column = 2;
    
    cbUx = uicheckbox(inputGrid,'Text','Set Ux (um):','Value',1);
    cbUx.Layout.Row = 1; cbUx.Layout.Column = 3;
    editUx = uieditfield(inputGrid,'numeric','Value',10);
    editUx.Layout.Row = 1; editUx.Layout.Column = 4;
    
    cbUy = uicheckbox(inputGrid,'Text','Set Uy (um):','Value',0);
    cbUy.Layout.Row = 1; cbUy.Layout.Column = 5;
    editUy = uieditfield(inputGrid,'numeric','Value',0);
    editUy.Layout.Row = 1; editUy.Layout.Column = 6;
    
    solveBtn = uibutton(inputGrid,'Text','▶ Solve Static Matrix',...
        'ButtonPushedFcn',@(btn,event) runSolver(), ...
        'BackgroundColor', [0 0.45 0.74], 'FontColor', 'w', 'FontWeight', 'bold');
    solveBtn.Layout.Row = 1; solveBtn.Layout.Column = 7;
    
    % Row 2
    cbTh = uicheckbox(inputGrid,'Text','Set Th (rad):','Value',0);
    cbTh.Layout.Row = 2; cbTh.Layout.Column = 3;
    editTh = uieditfield(inputGrid,'numeric','Value',0);
    editTh.Layout.Row = 2; editTh.Layout.Column = 4;
    
    statusLabel = uilabel(inputGrid,'Text','Ready');
    statusLabel.Layout.Row = 2; statusLabel.Layout.Column = 7;
    
    % ---- Tables & Plot ----
    tableK = uitable(layoutGrid);
    tableK.Layout.Row = 2;
    tableK.Layout.Column = 1;
    
    tableRes = uitable(layoutGrid);
    tableRes.Layout.Row = 2;
    tableRes.Layout.Column = 2;
    
    ax = uiaxes(layoutGrid);
    ax.Layout.Row = 3;
    ax.Layout.Column = [1 2];
    title(ax,'Static Deflection Plot');
    axis(ax,'equal'); grid(ax,'on');

    %% ================= 3. SOLVER CALLBACK =================
    function runSolver()
        statusLabel.Text = 'Solving Matrix...'; drawnow;
        
        sel_node_str = nodeDropdown.Value;
        is_mass_pull = startsWith(sel_node_str, 'Mass');
        
        total_dofs = 3 * num_nodes;
        
        %% BEAM CREATION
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
        
        %% GLOBAL STIFFNESS ASSEMBLY
        K_global = zeros(total_dofs);
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dof = [3*n1-2:3*n1, 3*n2-2:3*n2];
            K_global(dof,dof) = K_global(dof,dof) + beams(i).K;
        end
        
        F_full = zeros(total_dofs,1);
        U_p_full = zeros(total_dofs,1);
        for i = 1:num_nodes
            dof = 3*i-2:3*i;
            F_full(dof) = Base_Setting_matrix(i,3:5)';
            U_p_full(dof) = Base_Setting_matrix(i,6:8)';
        end
        
        %% KINEMATIC REDUCTION (T-MATRIX)
        master_nodes = setdiff(all_nodes, slave_nodes);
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
        
        K_new = T_matrix' * K_global * T_matrix;
        F_new = T_matrix' * F_full;
        U_p_new = T_matrix' * U_p_full;
        
        %% DYNAMIC MATRIX PARTITIONING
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
        
        % By default, treat all Mass COMs as entirely free
        com_dofs = col_idx : num_new_dofs;
        mobile_dofs_new = [mobile_dofs_new, com_dofs];
        
        f = mobile_dofs_new; 
        p = constrained_dofs_new;
        
        % --- INTERCEPT: Apply partial DOFs based on Checkboxes ---
        if is_mass_pull
            parsed = sscanf(sel_node_str, 'Mass %d COM');
            if isempty(parsed), parsed = 1; end
            mass_id = parsed(1);
            com_start_idx = 3 * length(master_nodes) + 3 * (mass_id - 1) + 1;
            target_dofs_new = [com_start_idx, com_start_idx+1, com_start_idx+2];
        else
            target_node = str2double(sel_node_str);
            master_idx = find(master_nodes == target_node);
            base = 3*(master_idx-1) + 1;
            target_dofs_new = [base, base+1, base+2];
        end
        
        if cbUx.Value
            f(f == target_dofs_new(1)) = []; 
            p = [p, target_dofs_new(1)];     
            U_p_new(target_dofs_new(1)) = editUx.Value * 1e-6;
        end
        if cbUy.Value
            f(f == target_dofs_new(2)) = []; 
            p = [p, target_dofs_new(2)];     
            U_p_new(target_dofs_new(2)) = editUy.Value * 1e-6;
        end
        if cbTh.Value
            f(f == target_dofs_new(3)) = []; 
            p = [p, target_dofs_new(3)];     
            U_p_new(target_dofs_new(3)) = editTh.Value;
        end
        
        %% STATIC SOLVE EXECUTION
        K_ff = K_new(f,f); K_fp = K_new(f,p);
        F_f = F_new(f); U_p_c = U_p_new(p);
        
        U_f = K_ff \ (F_f - K_fp * U_p_c);
        
        U_new = zeros(num_new_dofs,1);
        U_new(f) = U_f; U_new(p) = U_p_c;
        U_full = T_matrix * U_new;
        F_calc = K_global * U_full;
        
        %% UPDATE GUI TABLES
        colNames = cell(1, total_dofs);
        for i = 1:num_nodes
            colNames{3*i-2} = sprintf('N%d_Ux', i);
            colNames{3*i-1} = sprintf('N%d_Uy', i);
            colNames{3*i}   = sprintf('N%d_Th', i);
        end
        tableK.Data = num2cell(K_global);
        tableK.ColumnName = colNames;
        tableK.RowName = [];   
        
        res = zeros(num_nodes,6);
        for i = 1:num_nodes
            d = 3*i-2:3*i;
            res(i,:) = [i, U_full(d(1))*1e6, U_full(d(2))*1e6, U_full(d(3)), F_calc(d(1))*1e6, F_calc(d(2))*1e6];
        end
        tableRes.Data = res;
        tableRes.ColumnName = {'Node','Ux (um)','Uy (um)','Theta (rad)','Fx (uN)','Fy (uN)'};
        
        %% PLOT DEFLECTION RENDERER
        cla(ax); hold(ax,'on'); axis(ax,'equal'); grid(ax,'on');                   
        
        max_u = max(abs(U_full));
        if max_u < 1e-12
            scale_factor = 1;
        else
            span = max(Nodes(:,1)) - min(Nodes(:,1)); 
            scale_factor = (span * 0.1) / max_u;
        end
        if scale_factor < 1, scale_factor = 1; end
        
        num_pts = 50;                   
        
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dof = [3*n1-2:3*n1, 3*n2-2:3*n2];       
            U_global_elem = U_full(dof) * scale_factor;
            U_local = beams(i).R * U_global_elem;   
        
            x_orig = linspace(beams(i).node_a(1), beams(i).node_b(1), num_pts);
            y_orig = linspace(beams(i).node_a(2), beams(i).node_b(2), num_pts);
            dx_orig = gradient(x_orig); dy_orig = gradient(y_orig); len_orig = sqrt(dx_orig.^2 + dy_orig.^2);
            nx_orig = -dy_orig ./ len_orig; ny_orig = dx_orig ./ len_orig;
            w_beam = beams(i).w;
            fill(ax, [x_orig+nx_orig*w_beam/2, fliplr(x_orig-nx_orig*w_beam/2)], ...
                     [y_orig+ny_orig*w_beam/2, fliplr(y_orig-ny_orig*w_beam/2)], ...
                     [0.8 0.8 0.8], 'FaceAlpha',0.3, 'EdgeColor','k'); 
        
            x_local = linspace(0, beams(i).L, num_pts); xi = x_local / beams(i).L;
            N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = beams(i).L*(xi - 2*xi.^2 + xi.^3);
            N3 = 3*xi.^2 - 2*xi.^3; N4 = beams(i).L*(-xi.^2 + xi.^3);
            N_ax1 = 1 - xi; N_ax2 = xi;
        
            def_x = x_local + (N_ax1*U_local(1) + N_ax2*U_local(4));  
            def_y = N1*U_local(2) + N2*U_local(3) + N3*U_local(5) + N4*U_local(6); 
        
            c = cos(beams(i).theta); s = sin(beams(i).theta);
            X_def = beams(i).node_a(1) + def_x*c - def_y*s;
            Y_def = beams(i).node_a(2) + def_x*s + def_y*c;
        
            dx = gradient(X_def); dy = gradient(Y_def); len = sqrt(dx.^2 + dy.^2);
            nx = -dy ./ len; ny = dx ./ len;
        
            fill(ax, [X_def+nx*w_beam/2, fliplr(X_def-nx*w_beam/2)], ...
                     [Y_def+ny*w_beam/2, fliplr(Y_def-ny*w_beam/2)], ...
                     'b', 'FaceAlpha',0.5, 'EdgeColor','b');
        end
        
        if num_masses > 0
            for m = 1:num_masses
                Xc = my_masses(m).x_com; Yc = my_masses(m).y_com;
                L_x = my_masses(m).L_x;  L_y = my_masses(m).L_y;
                slaves = my_masses(m).nodes; s_node = slaves(1);
                
                corners_x = [-L_x/2, L_x/2, L_x/2, -L_x/2]; corners_y = [-L_y/2, -L_y/2, L_y/2, L_y/2];
                fill(ax, Xc + corners_x, Yc + corners_y, [0.9 0.9 0.9], 'FaceAlpha', 0.1, 'EdgeColor', 'k', 'LineStyle', '--');
                
                u_slave  = U_full(3*s_node - 2) * scale_factor;
                v_slave  = U_full(3*s_node - 1) * scale_factor;
                th_slave = U_full(3*s_node) * scale_factor; 
                
                dx_arm = Nodes(s_node, 1) - Xc; dy_arm = Nodes(s_node, 2) - Yc;
                U_com_x = u_slave + dy_arm * th_slave;
                U_com_y = v_slave - dx_arm * th_slave;
                U_com_th = th_slave;
                
                m_x_def = Xc + U_com_x + corners_x.*cos(U_com_th) - corners_y.*sin(U_com_th);
                m_y_def = Yc + U_com_y + corners_x.*sin(U_com_th) + corners_y.*cos(U_com_th);
                fill(ax, m_x_def, m_y_def, [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
            end
        end
        
        scatter(ax, Nodes(:,1), Nodes(:,2), 40, 'k', 'filled'); 
        U_transl = reshape(U_full,3,[])';                          
        Nodes_def = Nodes + U_transl(:,1:2)*scale_factor;          
        scatter(ax, Nodes_def(:,1), Nodes_def(:,2), 40, 'r', 'filled'); 
        
        active_dirs = '';
        if cbUx.Value, active_dirs = [active_dirs, sprintf('Ux=%.1f ', editUx.Value)]; end
        if cbUy.Value, active_dirs = [active_dirs, sprintf('Uy=%.1f ', editUy.Value)]; end
        if cbTh.Value, active_dirs = [active_dirs, sprintf('Th=%.2f ', editTh.Value)]; end
        if isempty(active_dirs), active_dirs = 'None (Fully Free)'; end
        
        xlabel(ax,'X (m)'); ylabel(ax,'Y (m)');
        title(ax,sprintf('Target: %s | Clamped DOFs: %s | Auto-Scale: %dx', ...
            sel_node_str, active_dirs, round(scale_factor)));
        
        statusLabel.Text = 'Done';
    end
end