function MEMS_GUI_Solver
clc; close all;

%% ================= UI SETUP =================
fig = uifigure('Name','MEMS Solver','Position',[100 100 1000 700]);

layoutGrid = uigridlayout(fig,[3 2]);
layoutGrid.RowHeight = {60,'1x','1x'};
layoutGrid.ColumnWidth = {'1x','1x'};

% ---- Input Panel ----
inputPanel = uipanel(layoutGrid,'Title','Input');
inputPanel.Layout.Row = 1;
inputPanel.Layout.Column = [1 2];

inputGrid = uigridlayout(inputPanel,[1 4]);

uilabel(inputGrid,'Text','Port Ux (um):');
inputField = uieditfield(inputGrid,'numeric','Value',20);

solveBtn = uibutton(inputGrid,'Text','Solve',...
    'ButtonPushedFcn',@(btn,event) runSolver());

statusLabel = uilabel(inputGrid,'Text','Ready');

% ---- Table: Stiffness ----
tableK = uitable(layoutGrid);
tableK.Layout.Row = 2;
tableK.Layout.Column = 1;

% ---- Table: Results ----
tableRes = uitable(layoutGrid);
tableRes.Layout.Row = 2;
tableRes.Layout.Column = 2;

% ---- Axes for Plot ----
ax = uiaxes(layoutGrid);
ax.Layout.Row = 3;
ax.Layout.Column = [1 2];
title(ax,'Deflection Plot');
axis(ax,'equal');
grid(ax,'on');

%% ================= SOLVER CALLBACK =================
    function runSolver()
        statusLabel.Text = 'Solving...'; drawnow;

        %% INPUT
        U_port_val = inputField.Value * 1e-6;

        %% GEOMETRY AND NODES
        L13 = 500e-6; L24 = 100e-6; w = 10e-6; t = 50e-6;
        Setting_matrix = [
            0,   0,       0, 0, 0, 0, 0, 0, 1;
            0,  -L13,     0, 0, 0, 0, 0, 0, 0;
            L24, -L13,    0, 0, 0, 0, 0, 0, 0;
            L24,  0,      0, 0, 0, 0, 0, 0, 0;
            L24+L24, 0,   0, 0, 0, U_port_val, 0, 0, 1;
            ];

        Nodes = Setting_matrix(:,1:2);
        num_nodes = size(Nodes,1);
        total_dofs = 3*num_nodes;

        %% MATERIAL & BEAM ELEMENTS
        rho = 2330; wafer_type = '100';
        beams(1) = createBeam(1,2,Nodes,w,t,rho,wafer_type);
        beams(2) = createBeam(2,3,Nodes,w,t,rho,wafer_type);
        beams(3) = createBeam(3,4,Nodes,w,t,rho,wafer_type);
        beams(4) = createBeam(4,5,Nodes,w,t,rho,wafer_type);

        %% BUILD GLOBAL MATRICES
        K_global = zeros(total_dofs);
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dof = [3*n1-2:3*n1, 3*n2-2:3*n2];
            K_global(dof,dof) = K_global(dof,dof) + beams(i).K;
        end

        %% BOUNDARY CONDITIONS & T-MATRIX (identity if no masses)
        F_full = zeros(total_dofs,1);
        U_p_full = zeros(total_dofs,1);
        constrained = []; free = [];
        for i=1:num_nodes
            dof = 3*i-2:3*i;
            F_full(dof) = Setting_matrix(i,3:5)';
            U_p_full(dof) = Setting_matrix(i,6:8)';
            if Setting_matrix(i,9)==1
                constrained = [constrained dof];
            else
                free = [free dof];
            end
        end
        T_matrix = eye(total_dofs);

        %% REDUCED MATRICES
        K_new = T_matrix' * K_global * T_matrix;
        F_new = T_matrix' * F_full;
        U_p_new = T_matrix' * U_p_full;

        % Partition DOFs
        f = free; p = constrained;
        K_ff = K_new(f,f); K_fp = K_new(f,p);
        F_f = F_new(f); U_p_c = U_p_new(p);

        %% STATIC SOLVE
        U_f = K_ff \ (F_f - K_fp * U_p_c);
        U_new = zeros(total_dofs,1);
        U_new(f) = U_f; U_new(p) = U_p_c;
        U_full = T_matrix * U_new;

        %% CALCULATE FORCES
        F_calc = K_global * U_full;

        %% UPDATE TABLES
        
        % --- Stiffness table ---
        total_dofs = size(K_global, 1);
        
        % Create DOF labels for columns only
        colNames = cell(1, total_dofs);
        for i = 1:num_nodes
            colNames{3*i-2} = sprintf('N%d_Ux', i);
            colNames{3*i-1} = sprintf('N%d_Uy', i);
            colNames{3*i}   = sprintf('N%d_Theta', i);
        end
        
        % Convert numeric matrix to cell array for display
        tableK.Data = num2cell(K_global);
        tableK.ColumnName = colNames;
        tableK.RowName = [];   % no vertical labels
        
        % --- Results table ---
        res = zeros(num_nodes,6);
        for i = 1:num_nodes
            d = 3*i-2:3*i;
            res(i,:) = [i, U_full(d(1))*1e6, U_full(d(2))*1e6, U_full(d(3)), F_calc(d(1))*1e6, F_calc(d(2))*1e6];
        end
        
        tableRes.Data = res;
        tableRes.ColumnName = {'Node','Ux (um)','Uy (um)','Theta','Fx (uN)','Fy (uN)'};

        
        %% --- PRINT TO CONSOLE ---
        disp('Global Stiffness Matrix K_global:');
        disp(K_global);
        
        disp('Node Displacements [Ux (m), Uy (m), Theta (rad)]:');
        disp(U_full);
        
        disp('Nodal Forces [Fx (N), Fy (N)]:');
        disp(F_calc);


        %% Clear and set axes for plotting
        cla(ax);                        % Clear axes
        hold(ax,'on');                   % Keep plots on same axes
        axis(ax,'equal');                % Equal scaling for X and Y
        grid(ax,'on');                   % Show grid
        
        scale_factor = 1; 
        num_pts = 100;                   % Points per beam for smooth curves
        
        for i = 1:length(beams)
            n1 = beams(i).n1; n2 = beams(i).n2;
            dof = [3*n1-2:3*n1, 3*n2-2:3*n2];       % DOFs for current beam
            U_global_elem = U_full(dof) * scale_factor;
            U_local = beams(i).R * U_global_elem;   % Transform to local coordinates
        
            % ---------------------------------------------------------------
            % Original beam shape (shaded gray)
            % ---------------------------------------------------------------
            x_orig = linspace(beams(i).node_a(1), beams(i).node_b(1), num_pts);
            y_orig = linspace(beams(i).node_a(2), beams(i).node_b(2), num_pts);
            % Compute normals for beam width
            dx_orig = gradient(x_orig); dy_orig = gradient(y_orig); len_orig = sqrt(dx_orig.^2 + dy_orig.^2);
            nx_orig = -dy_orig ./ len_orig; ny_orig = dx_orig ./ len_orig;
            w_beam = beams(i).w;
            fill(ax, [x_orig+nx_orig*w_beam/2, fliplr(x_orig-nx_orig*w_beam/2)], ...
                     [y_orig+ny_orig*w_beam/2, fliplr(y_orig-ny_orig*w_beam/2)], ...
                     [0.8 0.8 0.8], 'FaceAlpha',0.3, 'EdgeColor','k'); % Light gray
        
            % ---------------------------------------------------------------
            % Deflected beam using shape functions
            % ---------------------------------------------------------------
            x_local = linspace(0, beams(i).L, num_pts);
            xi = x_local / beams(i).L;
        
            % Hermite cubic shape functions
            N1 = 1 - 3*xi.^2 + 2*xi.^3; 
            N2 = beams(i).L*(xi - 2*xi.^2 + xi.^3);
            N3 = 3*xi.^2 - 2*xi.^3; 
            N4 = beams(i).L*(-xi.^2 + xi.^3);
            N_ax1 = 1 - xi; 
            N_ax2 = xi;
        
            % Local deflection
            def_x = x_local + (N_ax1*U_local(1) + N_ax2*U_local(4));  % axial
            def_y = N1*U_local(2) + N2*U_local(3) + N3*U_local(5) + N4*U_local(6); % transverse
        
            % Transform to global coordinates
            c = cos(beams(i).theta); s = sin(beams(i).theta);
            X_def = beams(i).node_a(1) + def_x*c - def_y*s;
            Y_def = beams(i).node_a(2) + def_x*s + def_y*c;
        
            % Compute normals for beam width
            dx = gradient(X_def); dy = gradient(Y_def); len = sqrt(dx.^2 + dy.^2);
            nx = -dy ./ len; ny = dx ./ len;
        
            % Fill deflected beam shape in blue
            fill(ax, [X_def+nx*w_beam/2, fliplr(X_def-nx*w_beam/2)], ...
                     [Y_def+ny*w_beam/2, fliplr(Y_def-ny*w_beam/2)], ...
                     'b', 'FaceAlpha',0.5, 'EdgeColor','b');
        end
        
        % ---------------------------------------------------------------
        % Plot nodes
        % ---------------------------------------------------------------
        scatter(ax, Nodes(:,1), Nodes(:,2), 30, 'k', 'filled'); % Original nodes
        U_transl = reshape(U_full,3,[])';                          % Reshape displacement vector
        Nodes_def = Nodes + U_transl(:,1:2)*scale_factor;          % Deflected node positions
        scatter(ax, Nodes_def(:,1), Nodes_def(:,2), 30, 'r', 'filled'); % Deflected nodes
        
        % ---------------------------------------------------------------
        % Axes labels, title, legend
        % ---------------------------------------------------------------
        xlabel(ax,'X (m)'); 
        ylabel(ax,'Y (m)');
        title(ax,sprintf('Deflection | Applied U = %.1f \\mum', U_port_val*1e6));
        legend(ax, {'Original Beam','Deflected Beam'}, 'Location','best');

        statusLabel.Text = 'Done';
    end
end