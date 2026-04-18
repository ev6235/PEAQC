function fenvsave_rho(n, C_D, C_E, f_no, r, t, a) % e = environment fock number, r = run, t = eta label, a = iteration

    % saving decoding
    filepathdec = sprintf('../Save_Folder/fock%d_r%d_D%d_i%d.mat', f_no, r, t, a);
    rhoCD = (C_D(1:n, 1:n) + C_D(n+1:2*n, n+1:2*n))/2;
    save(filepathdec, 'rhoCD');

    % saving encoding
    filepathenc = sprintf('../Save_Folder/fock%d_r%d_E%d_i%d.mat', f_no, r, t, a);
    rhoCE = (C_E(1:n, 1:n) + C_E(n+1:2*n, n+1:2*n))/2; % encoding density matrix
    save(filepathenc, 'rhoCE');


end