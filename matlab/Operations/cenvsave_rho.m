function cenvsave_rho(n, C_D, C_E, r, alphar, t, i, n_avg)
    folder = sprintf('../Save_Folder/Cat_navg%d', n_avg);
    if ~exist(folder, 'dir')
        mkdir(folder);
    end

    % saving decoding
    filepath = sprintf('%s/cat_r%d_a%d_D%d_i%d.mat', folder, r, alphar, t, i);
    rhoCD = (C_D(1:n, 1:n) + C_D(n+1:2*n, n+1:2*n))/2;
    save(filepath, 'rhoCD');

    % saving encoding
    filepath = sprintf('%s/cat_r%d_a%d_E%d_i%d.mat', folder, r, alphar, t, i);
    rhoCE = (C_E(1:n, 1:n) + C_E(n+1:2*n, n+1:2*n))/2;
    save(filepath, 'rhoCE');
end