function sqcenvsave_rho(n, C_D, C_E, r, y, t, alphar, zr)
    % saving decoding
    filepath = sprintf('../Save_Folder/sqcat_r%d_a%d_z%d_D%d_i%d.mat', r, alphar, zr, t, y);
    rhoCD = (C_D(1:n, 1:n) + C_D(n+1:2*n, n+1:2*n))/2;
    save(filepath, 'rhoCD');

    % saving encoding
    filepath = sprintf('../Save_Folder/sqcat_r%d_a%d_z%d_E%d_i%d.mat', r, alphar, zr, t, y);
    rhoCE = (C_E(1:n, 1:n) + C_E(n+1:2*n, n+1:2*n))/2;
    save(filepath, 'rhoCE');
end