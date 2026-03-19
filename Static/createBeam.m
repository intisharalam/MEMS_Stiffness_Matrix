function elem = createBeam(node1, node2, node_list, width, thickness, rho, wafer_type)
    % This function acts as a constructor for a beam element object
    elem.n1 = node1;                % ID of the starting node
    elem.n2 = node2;                % ID of the ending node
    elem.w = width;                 % In-plane width (m)
    elem.t = thickness;             % Out-of-plane thickness (m)
    node_a = node_list(node1,1:2);    % node extraction 1
    node_b = node_list(node2,1:2);    % node extraction 2

    elem.node_a = node_a;
    elem.node_b = node_b;

    % This defines length, cross-sectional area and second moment of area
    A = width * thickness;           
    I = (thickness * width^3) / 12;
    L = sqrt((node_b(2)-node_a(2))^2+(node_b(1)-node_a(1))^2);

    elem.L = L;

    % orientation
    relative_orientation = node_b - node_a;
    theta = atan2(relative_orientation(2),relative_orientation(1));

    elem.theta = theta;
%% calculate local silicon youngs modulus

    E_local = get_silicon_E(wafer_type, theta);
    elem.E_local = E_local;

        % stiffness element
    k_ax = E_local*A/L;  
    k_sh = 12*E_local*I/(L^3);
    k_b1 = 6*E_local*I/(L^2); 
    k_b2 = 4*E_local*I/L; 
    k_b3 = 2*E_local*I/L;

    % stiffness matrix
    K = [ k_ax,   0,      0,     -k_ax,   0,      0;
          0,      k_sh,   k_b1,   0,     -k_sh,   k_b1;
          0,      k_b1,   k_b2,   0,     -k_b1,   k_b3;
         -k_ax,   0,      0,      k_ax,   0,      0;
          0,     -k_sh,  -k_b1,   0,      k_sh,  -k_b1;
          0,      k_b1,   k_b3,   0,     -k_b1,   k_b2 ];

%%
    R = [ cos(theta), sin(theta),          0,          0,          0,          0;
         -sin(theta), cos(theta),          0,          0,          0,          0;
                   0,          0,          1,          0,          0,          0;
                   0,          0,          0, cos(theta), sin(theta),          0;
                   0,          0,          0,-sin(theta), cos(theta),          0;         
                   0,          0,          0,          0,          0,          1 ];

    
    % stiffness matrix with respect to force in the global coordinate
    K_r = R'*K*R;
    elem.R = R;
    elem.K = K_r;

    % *** mass M matrix***]
    m_const = (rho * A * L) / 420;
    M_local = m_const * [
        140,   0,        0,        70,    0,        0;
        0,     156,      22*L,     0,     54,      -13*L;
        0,     22*L,     4*L^2,    0,     13*L,    -3*L^2;
        70,    0,        0,        140,   0,        0;
        0,     54,       13*L,     0,     156,     -22*L;
        0,    -13*L,    -3*L^2,    0,    -22*L,     4*L^2
    ];

    elem.M = R'*M_local*R;
end

function E_local = get_silicon_E(wafer_type, theta)
    s11 = 7.68e-12;
    s12 = -2.14e-12;
    s44 = 12.60e-12;
    switch wafer_type
        case '100'
            theta_crystal = theta + pi/4; 
            E_local = 1 / (s11 - (2*s11 - 2*s12 - s44) * (sin(theta_crystal)^2) * (cos(theta_crystal)^2));
            
        case '111'
            E_local = 1 / (s11 - 0.5*(s11 - s12 - 0.5*s44));
        case '110'
            geom_factor = 0.25 * cos(theta)^4 + (cos(theta)^2) * (sin(theta)^2);
            E_local = 1 / (s11 - (2*s11 - 2*s12 - s44) * geom_factor);
        otherwise
            error('Unknown cut, please enter ''100'', ''110'' or ''111''.');
    end
end

