function catoptprot = randenc_catopt(n, d, n_avg, alpha, eta, r) % n = channel dim, d =  input dim, n_avg = avg photon number, alpha = amplitude, eta = efficiency, r = number of runs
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

    % Cat environment state
    Nmax = n - 1;    % Cutoff for Fock space
    rho_plus = cat_fock_density(alpha, Nmax, 1);   % Even cat state density matrix
    rho_minus = cat_fock_density(alpha, Nmax, -1); % Odd cat state density matrix

    filepath = sprintf('../InitializeOpt/states/cat_plus_%d.mat', alphar);
        save(filepath, 'rho_plus');

    filepath = sprintf('../InitializeOpt/states/cat_minus_%d.mat', alphar);
        save(filepath, 'rho_minus');

    rho_e = rho_minus;
    


    cvx_clear 

    % Use constant random encoding
    filepathCE = sprintf('../Save_Folder/randenc_r%d_CE0.mat', r);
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

    C_E = cenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar);
    T_E = choi_to_sup(C_E, d, n);
   
    disp(a);
  
    cenvsave_rho(n, C_D, C_E, r, alphar, t, 1, n_avg);

    % Following iterations denoted by a

    for y = 1:4
        a = y + 1;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = cenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    cenvsave_rho(n, C_D, C_E, r, alphar, t, 5, n_avg);


    for y = 1:45
        a = y + 5;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = cenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
   cenvsave_rho(n, C_D, C_E, r, alphar, t, 50, n_avg);

    for y = 1:100
        a = y + 50;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = cenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    cenvsave_rho(n, C_D, C_E, r, alphar, t, 150, n_avg);



end