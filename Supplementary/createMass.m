function mass_obj = createMass(mass_id, x_com, y_com, L_x, L_y, thickness, rho, attached_nodes)
    mass_obj.id = mass_id;
    mass_obj.x_com = x_com;
    mass_obj.y_com = y_com;
    mass_obj.L_x = L_x;
    mass_obj.L_y = L_y;
    mass_obj.t = thickness;
    mass_obj.rho = rho;
    
    mass_obj.nodes = attached_nodes;

    volume = L_x * L_y * thickness;
    M = rho * volume;
    Iz = M * (L_x^2 + L_y^2) / 12;
    
    mass_obj.M = M;
    mass_obj.Iz = Iz;
end