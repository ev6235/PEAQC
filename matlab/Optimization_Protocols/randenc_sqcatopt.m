function randenc_sqcatopt(n, d, n_avg, alpha, z, eta, r) % n = channel dim, d =  input dim, n_avg = avg photon number, alpha = amplitude, z = squeeze, eta = efficiency, r = number of runs
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));
    addpath(fullfile(thisDir, '..', 'Operations'));

    % Beamsplitter Unitary:
    U = U_op(n, eta);

    % Noise Channel
    U1 = U_1(U, n);
    U2 = U_2(U, n);

    t = round(eta * 1000);
    alphar = round(alpha * 10);
    zr = round(z * 10);

    % Squeezed cat environment state
    Nmax = n - 1;    % Cutoff for Fock space
    sqrho_plus = cat_fock_squeezed(alpha, Nmax, 1, z);   % Even cat state density matrix
    sqrho_minus = cat_fock_squeezed(alpha, Nmax, -1, z); % Odd cat state density matrix

    filepath = sprintf('../InitializeOpt/states/sqcat_plus_%d_n%d.mat', alphar, n);
        save(filepath, 'sqrho_plus');

    filepath = sprintf('../InitializeOpt/states/sqcat_minus_%d_n%d.mat', alphar, n);
        save(filepath, 'sqrho_minus');

    rho_e = sqrho_plus;

    cvx_clear 


    % Use constant random encoding
    filepathCE = sprintf('../Save_Folder/sqcrandenc_r%d_CE0.mat', r);
    dataCE = load(filepathCE);      
    C_E = dataCE.CE0;
    T_E = choi_to_sup(C_E, d, n);

    % Transducer Operator
    C_N = env_choi(U1, U2, rho_e, n);
    T_N = choi_to_sup(C_N, n, n);

    

    
    % First iteration
    a = 1;
    C_D = enc_optC_Dprot(n, d, T_E, T_N);
    T_D = choi_to_sup(C_D, n, d);

    C_E = sqcenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar, zr);
    T_E = choi_to_sup(C_E, d, n);
   
    disp(a);
    sqcenvsave_rho(n, C_D, C_E, r, 1, t, alphar, zr, n_avg);

    % Following iterations denoted by a

    for y = 1:4
        a = y + 1;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = sqcenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar, zr);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    sqcenvsave_rho(n, C_D, C_E, r, 5, t, alphar, zr, n_avg);

    for y = 1:45
        a = y + 5;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = sqcenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar, zr);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
   sqcenvsave_rho(n, C_D, C_E, r, 50, t, alphar, zr, n_avg);

    for y = 1:100
        a = y + 50;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = sqcenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar, zr);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    sqcenvsave_rho(n, C_D, C_E, r, 150, t, alphar, zr, n_avg);


end