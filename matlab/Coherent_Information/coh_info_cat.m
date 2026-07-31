function coh_info_cat(eta, r, alpha, n, n_avg)
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

    % Get optimized encoding rho
    t = round(eta * 1000);
    alphar = round(alpha * 10);
    filepathCE = sprintf('../Save_Folder/Cat_navg%d/cat_r%d_a%d_E%d_i150.mat', n_avg, r, alphar, t);
    dataCE = load(filepathCE);      
    rho_CE = dataCE.rhoCE;

    % Get Cat environment state
    Nmax = n - 1;    % Cutoff for Fock space
    rho_minus = cat_fock_density(alpha, Nmax, -1); % Odd cat state density matrix
    rho_e = rho_minus;
    

    % Get unitary
    U = U_op(n, eta);
    
    % Calculate coherent info
    N = rptr2((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);
    N_c = rptr1((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);

    HN = -trace(N * logm(N) / log(2));
    HN_c = -trace(N_c * logm(N_c) / log(2));
    I_C = real(HN - HN_c);


    % save values
    csv_filepath = sprintf('../Save_Folder/Cat_navg%d/cat_cohinf_r%d_a%d.csv', n_avg, r, alphar);
    eta_rounded = round(eta * 1000) / 1000;
    disp(['Rounded eta: ', num2str(eta_rounded)]);

    eta_str = sprintf('%.3f', eta_rounded);

    row = {eta_str, I_C};

    if ~isfile(csv_filepath)
        writecell({"Eta", "Coherent Info"}, csv_filepath);
    end

    writecell(row, csv_filepath, 'WriteMode', 'append');
    
    disp('I_C = ');
    disp(I_C);
end