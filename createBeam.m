function elem = createBeam(node1, node2, node_list, width, thickness, E)
    % This function acts as a constructor for a beam element object
    elem.n1 = node1;                % ID of the starting node
    elem.n2 = node2;                % ID of the ending node
    elem.w = width;                 % In-plane width (m)
    elem.t = thickness;             % Out-of-plane thickness (m)
    elem.E = E;                     % Young's Modulus (Pa)
    node_a = node_list(node1,1:2);    % node extraction 1
    node_b = node_list(node2,1:2);    % node extraction 2

    elem.node_a = node_a;
    elem.node_b = node_b;

    % This defines length, cross-sectional area and second moment of area
    A = width * thickness;           
    I = (width * thickness^3) / 12;
    L = sqrt((node_b(2)-node_a(2))^2+(node_b(1)-node_a(1))^2);

    elem.L = L;
    % stiffness element
    k_ax = E*A/L;  
    k_sh = 12*E*I/(L^3);
    k_b1 = 6*E*I/(L^2); 
    k_b2 = 4*E*I/L; 
    k_b3 = 2*E*I/L;

    % stiffness matrix
    K = [ k_ax,   0,      0,     -k_ax,   0,      0;
          0,      k_sh,   k_b1,   0,     -k_sh,   k_b1;
          0,      k_b1,   k_b2,   0,     -k_b1,   k_b3;
         -k_ax,   0,      0,      k_ax,   0,      0;
          0,     -k_sh,  -k_b1,   0,      k_sh,  -k_b1;
          0,      k_b1,   k_b3,   0,     -k_b1,   k_b2 ];

    % orientation
    relative_orientation = node_b - node_a;
    theta = atan2(relative_orientation(2),relative_orientation(1));

    elem.theta = theta;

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
end