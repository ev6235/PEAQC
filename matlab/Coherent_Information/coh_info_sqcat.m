function coh_info_sqcat(eta, r, alpha, n, z, n_avg)
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

    % Get optimized encoding rho
    t = round(eta * 1000);
    alphar = round(alpha * 10);
    zr = round(z * 10);
    filepathCE = sprintf('../Save_Folder/SqCat_navg%d/sqcat_r%d_a%d_z%d_E%d_i150.mat', n_avg, r, alphar, zr, t);
    dataCE = load(filepathCE);      
    rho_CE = dataCE.rhoCE;

    % Get squeezed cat state
    z = 0.7;
    Nmax = n - 1;    % Cutoff for Fock space
    sqrho_plus = cat_fock_squeezed(alpha, Nmax, 1, z);   % Even cat state density matrix
    rho_e = sqrho_plus;
    

    % Get unitary
    U = U_op(n, eta);
    
    % Calculate coherent info
    N = rptr2((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);
    N_c = rptr1((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);

    HN = -trace(N * logm(N) / log(2));
    HN_c = -trace(N_c * logm(N_c) / log(2));
    I_C = real(HN - HN_c);
    

    % save values
    csv_filepath = sprintf('../Save_Folder/SqCat_navg%d/sqcat_cohinf_r%d_z%d_a%d.csv', n_avg, r, zr, alphar);
    eta_rounded = round(eta * 1000) / 1000;
    disp(['Rounded eta: ', num2str(eta_rounded)]);

    eta_str = sprintf('%.3f', eta_rounded);

    row = {eta_str, I_C};

    if ~isfile(csv_filepath)
        writecell({"Eta", "Coherent Info"}, csv_filepath);
    end
    
    writecell(row, csv_filepath, 'WriteMode', 'append');
    
    % Optional display
    disp('I_C = ');
    disp(I_C);
end