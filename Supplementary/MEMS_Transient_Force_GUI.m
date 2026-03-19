function MEMS_Transient_Force_GUI
    clc; close all;
    
    %% ================= 1. UI SETUP =================
    fig = uifigure('Name','MEMS Transient Simulator (Force Release)','Position',[100 50 1200 800]);
    fig.UserData.stopAnimation = false; 
    
    layoutGrid = uigridlayout(fig,[2 2]);
    layoutGrid.RowHeight = {130, '1x'}; 
    layoutGrid.ColumnWidth = {'1x', '1x'};
    
    ctrlPanel = uipanel(layoutGrid,'Title','Initial Applied Forces (Pull and Release)');
    ctrlPanel.Layout.Row = 1; ctrlPanel.Layout.Column = [1 2];
    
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


    Nodes = Base_Setting_matrix(:,1:2);
    num_nodes = size(Nodes,1);
    my_masses(1) = createMass(1, 750e-6, -550e-6, 1.1e-3, 1.1e-3, 50e-6, 2330, [5, 10, 15, 20]);
    anchor_nodes = find(Base_Setting_matrix(:,9) == 1)';
    valid_nodes = setdiff(1:num_nodes, union(anchor_nodes, my_masses(1).nodes));
    nodeList = [strtrim(cellstr(num2str(valid_nodes')))', {'Mass COM'}];
    
    lblTarget = uilabel(ctrlGrid,'Text','Pull Target:');
    lblTarget.Layout.Row = 1; lblTarget.Layout.Column = 1;
    
    nodeDropdown = uidropdown(ctrlGrid,'Items',nodeList,'Value','Mass COM');
    nodeDropdown.Layout.Row = 1; nodeDropdown.Layout.Column = 2;
    
    lblFx = uilabel(ctrlGrid,'Text','Fx (uN):');
    lblFx.Layout.Row = 1; lblFx.Layout.Column = 3;
    
    editFx = uieditfield(ctrlGrid,'numeric','Value',200); 
    editFx.Layout.Row = 1; editFx.Layout.Column = 4;
    
    lblFy = uilabel(ctrlGrid,'Text','Fy (uN):');
    lblFy.Layout.Row = 1; lblFy.Layout.Column = 5;
    
    editFy = uieditfield(ctrlGrid,'numeric','Value',0); 
    editFy.Layout.Row = 1; editFy.Layout.Column = 6;
    
    startBtn = uibutton(ctrlGrid,'Text','▶ Apply Force & Release',...
        'ButtonPushedFcn',@(btn,event) runTransient(), ...
        'BackgroundColor', [0.2 0.6 0.3], 'FontColor', 'w', 'FontWeight', 'bold');
    startBtn.Layout.Row = 1; startBtn.Layout.Column = 7;
    
    lblMz = uilabel(ctrlGrid,'Text','Moment (nN·m):');
    lblMz.Layout.Row = 2; lblMz.Layout.Column = 3;
    
    editMz = uieditfield(ctrlGrid,'numeric','Value',0); 
    editMz.Layout.Row = 2; editMz.Layout.Column = 4;
    
    stopBtn = uibutton(ctrlGrid,'Text','■ Stop',...
        'ButtonPushedFcn',@(btn,event) stopTransient(), ...
        'BackgroundColor', [0.8 0.2 0.2], 'FontColor', 'w', 'FontWeight', 'bold');
    stopBtn.Layout.Row = 2; stopBtn.Layout.Column = 7;
    
    axAnim = uiaxes(layoutGrid); axAnim.Layout.Row = 2; axAnim.Layout.Column = [1 2];
    title(axAnim,'Transient Free Vibration (Force Release)'); axis(axAnim,'equal'); grid(axAnim,'on');

    %% ================= 2. CALLBACK FUNCTIONS =================
    function stopTransient(), fig.UserData.stopAnimation = true; end

    function runTransient()
        fig.UserData.stopAnimation = false; 
        
        Fx_val = editFx.Value * 1e-6; Fy_val = editFy.Value * 1e-6; Mz_val = editMz.Value * 1e-9; 
        total_dofs = 3 * num_nodes;
        
        %% MATRICES
        w = 10e-6; t = 50e-6; rho = 2330; wafer_type = '100';
        for i=1:16, n1 = max(1, i); beams(i) = createBeam(i, i+1, Nodes, w, t, rho, wafer_type); end 
        beams(1)=createBeam(1,2,Nodes,w,t,rho,wafer_type); beams(2)=createBeam(2,3,Nodes,w,t,rho,wafer_type); beams(3)=createBeam(3,4,Nodes,w,t,rho,wafer_type); beams(4)=createBeam(4,5,Nodes,w,t,rho,wafer_type);
        beams(5)=createBeam(6,7,Nodes,w,t,rho,wafer_type); beams(6)=createBeam(7,8,Nodes,w,t,rho,wafer_type); beams(7)=createBeam(8,9,Nodes,w,t,rho,wafer_type); beams(8)=createBeam(9,10,Nodes,w,t,rho,wafer_type);
        beams(9)=createBeam(11,12,Nodes,w,t,rho,wafer_type); beams(10)=createBeam(12,13,Nodes,w,t,rho,wafer_type); beams(11)=createBeam(13,14,Nodes,w,t,rho,wafer_type); beams(12)=createBeam(14,15,Nodes,w,t,rho,wafer_type);
        beams(13)=createBeam(16,17,Nodes,w,t,rho,wafer_type); beams(14)=createBeam(17,18,Nodes,w,t,rho,wafer_type); beams(15)=createBeam(18,19,Nodes,w,t,rho,wafer_type); beams(16)=createBeam(19,20,Nodes,w,t,rho,wafer_type);
        
        K_global = zeros(total_dofs); M_global = zeros(total_dofs);
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2; dof = [3*n1-2:3*n1, 3*n2-2:3*n2];
            K_global(dof,dof) = K_global(dof,dof) + beams(i).K; M_global(dof,dof) = M_global(dof,dof) + beams(i).M;
        end
        
        %% T-MATRIX
        % 【Bug 修复点】：直接用 1:num_nodes 替代未定义的 all_nodes
        master_nodes = setdiff(1:num_nodes, my_masses(1).nodes);
        num_new_dofs = 3 * length(master_nodes) + 3;
        T_matrix = zeros(total_dofs, num_new_dofs);
        
        col_idx = 1;
        for i = 1:length(master_nodes)
            n = master_nodes(i); row_idx = 3 * n - 2;       
            T_matrix(row_idx : row_idx+2, col_idx : col_idx+2) = eye(3); col_idx = col_idx + 3;
        end
        com_col = col_idx; 
        for i = 1:length(my_masses(1).nodes)
            n = my_masses(1).nodes(i); row_idx = 3 * n - 2;
            dx = Nodes(n, 1) - my_masses(1).x_com; dy = Nodes(n, 2) - my_masses(1).y_com;
            T_matrix(row_idx : row_idx+2, com_col : com_col+2) = [1, 0, -dy; 0, 1, dx; 0, 0, 1];
        end
        
        K_new = T_matrix' * K_global * T_matrix; M_new = T_matrix' * M_global * T_matrix;
        M_new(com_col, com_col) = M_new(com_col, com_col) + my_masses(1).M; M_new(com_col+1, com_col+1) = M_new(com_col+1, com_col+1) + my_masses(1).M; M_new(com_col+2, com_col+2) = M_new(com_col+2, com_col+2) + my_masses(1).Iz;
        
        %% INJECT UI FORCE -> STATIC DEFLECTION U0
        F_new = zeros(num_new_dofs, 1);
        if strcmp(nodeDropdown.Value, 'Mass COM')
            target_idx = com_col; 
        else
            node_id = str2double(nodeDropdown.Value); master_idx = find(master_nodes == node_id); target_idx = 3*(master_idx-1) + 1;
        end
        F_new(target_idx) = Fx_val; F_new(target_idx+1) = Fy_val; F_new(target_idx+2) = Mz_val;
        
        mobile_dofs_new = []; col_idx = 1;
        for i = 1:length(master_nodes)
            if Base_Setting_matrix(master_nodes(i), 9) == 0, mobile_dofs_new = [mobile_dofs_new, col_idx:col_idx+2]; end
            col_idx = col_idx + 3;
        end
        mobile_dofs_new = [mobile_dofs_new, com_col:com_col+2]; 
        
        K_red = K_new(mobile_dofs_new, mobile_dofs_new); M_red = M_new(mobile_dofs_new, mobile_dofs_new); F_f = F_new(mobile_dofs_new);
        
        % Force initial condition solve
        U0_f = K_red \ F_f;
        U0_red = U0_f;
        
        %% DYNAMIC SOLVE
        [V_red, D] = eig(full(K_red), full(M_red)); omega = sqrt(max(0, diag(D))); [freq_Hz_sorted, sort_idx] = sort(omega / (2*pi)); 
        V_sorted = V_red(:, sort_idx);
        M_modal = V_sorted' * M_red * V_sorted; V_norm = V_sorted * diag(1 ./ sqrt(diag(M_modal)));
        q0 = V_norm' * M_red * U0_red; omega_sorted = freq_Hz_sorted * 2 * pi;
        
        %% ANIMATION LOOP
        f1 = freq_Hz_sorted(1); T1 = 1/f1; num_frames = 300; t_vec = linspace(0, 10*T1, num_frames);
        
        cla(axAnim); hold(axAnim,'on'); max_span = max(Nodes(:,1)) - min(Nodes(:,1)); 
        xlim(axAnim, [min(Nodes(:,1)) - max_span*0.2, max(Nodes(:,1)) + max_span*0.2]); ylim(axAnim, [min(Nodes(:,2)) - max_span*0.2, max(Nodes(:,2)) + max_span*0.2]);
        max_u_phys = max(abs(U0_red)); vis_scale = (max_span * 0.1) / max_u_phys; if vis_scale < 1 || isinf(vis_scale) || isnan(vis_scale), vis_scale = 1; end
        title(axAnim, sprintf('Force Pulled & Released | Fundamental Freq: %.1f Hz | Vis Scale: %dx', f1, round(vis_scale)));
        scatter(axAnim, Nodes(Base_Setting_matrix(:,9)==1,1), Nodes(Base_Setting_matrix(:,9)==1,2), 50, 'ks', 'filled');
        
        h_polys = gobjects(length(beams), 1); for i = 1:length(beams), h_polys(i) = fill(axAnim, [0 0], [0 0], 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'b'); end
        h_mass = fill(axAnim, [0 0], [0 0], [0.7 0.7 0.7], 'FaceAlpha', 0.8, 'EdgeColor', 'k', 'LineWidth', 1.5);
        num_pts = 30;
        
        while ~fig.UserData.stopAnimation
            for i = 1:num_frames
                if fig.UserData.stopAnimation, break; end
                t = t_vec(i);
                U_t_red = zeros(length(mobile_dofs_new), 1);
                for mode = 1:min(10, length(omega_sorted)), U_t_red = U_t_red + V_norm(:, mode) * (q0(mode) * cos(omega_sorted(mode) * t)); end
                
                U_new = zeros(num_new_dofs, 1); U_new(mobile_dofs_new) = U_t_red; U_full = T_matrix * U_new * vis_scale; 
                
                for b = 1:length(beams)
                    n1 = beams(b).n1; n2 = beams(b).n2; dof = [3*n1-2:3*n1, 3*n2-2:3*n2]; U_local = beams(b).R * U_full(dof);
                    x_loc = linspace(0, beams(b).L, num_pts); xi = x_loc / beams(b).L;
                    N1 = 1 - 3*xi.^2 + 2*xi.^3; N2 = beams(b).L*(xi - 2*xi.^2 + xi.^3); N3 = 3*xi.^2 - 2*xi.^3; N4 = beams(b).L*(-xi.^2 + xi.^3);
                    def_x = x_loc + ((1-xi)*U_local(1) + xi*U_local(4));  def_y = N1*U_local(2) + N2*U_local(3) + N3*U_local(5) + N4*U_local(6); 
                    c = cos(beams(b).theta); s = sin(beams(b).theta); X_def = beams(b).node_a(1) + def_x*c - def_y*s; Y_def = beams(b).node_a(2) + def_x*s + def_y*c;
                    dx = gradient(X_def); dy = gradient(Y_def); len = sqrt(dx.^2 + dy.^2); len(len<1e-12)=1e-12; nx = -dy./len; ny = dx./len; w_b = beams(b).w;
                    set(h_polys(b), 'XData', [X_def+nx*w_b/2, fliplr(X_def-nx*w_b/2)], 'YData', [Y_def+ny*w_b/2, fliplr(Y_def-ny*w_b/2)]);
                end
                
                Xc = my_masses(1).x_com; Yc = my_masses(1).y_com; s_node = my_masses(1).nodes(1);
                U_com_x = U_full(3*s_node - 2) + (Nodes(s_node, 2) - Yc) * U_full(3*s_node); U_com_y = U_full(3*s_node - 1) - (Nodes(s_node, 1) - Xc) * U_full(3*s_node); U_com_th = U_full(3*s_node);
                Lx = my_masses(1).L_x; Ly = my_masses(1).L_y; cx = [-Lx/2, Lx/2, Lx/2, -Lx/2]; cy = [-Ly/2, -Ly/2, Ly/2, Ly/2];
                mx = Xc + U_com_x + cx.*cos(U_com_th) - cy.*sin(U_com_th); my = Yc + U_com_y + cx.*sin(U_com_th) + cy.*cos(U_com_th);
                set(h_mass, 'XData', mx, 'YData', my);
                
                drawnow; 
            end
        end
    end
end