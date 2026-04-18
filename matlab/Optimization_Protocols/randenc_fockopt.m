function fockoptprot = randenc_fockopt(n, d, n_avg, eta, r, f_no) %n = channel dim, d = input dim, n_avg = avg photon number, eta = efficiency, r = number of runs, f_no = environment fock state number
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));
    addpath(fullfile(thisDir, '..', 'Operations'));

    % Beamsplitter Unitary:
    U = U_op(n, eta);

    % Noise Channel
    U1 = U_1(U, n);
    U2 = U_2(U, n);

    t = round(eta * 1000);

    cvx_clear

    % Fock environment state 
    e = 1;
    rho_e = zeros(n,n);
    elm = f_no + 1;
    rho_e(elm,elm) = 1;

    % Use constant random encoding (per run)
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

    C_E = fenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, f_no);
    T_E = choi_to_sup(C_E, d, n);

    disp(a);

    fenvsave_rho(n, C_D, C_E, e, r, t, a)

    % Following iterations denoted by a

    for y = 1:5
        a = y + 1;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = fenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, f_no);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    fenvsave_rho(n, C_D, C_E, e, r, t, a)

    for y = 1:45
        a = y + 5;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = fenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, f_no);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    fenvsave_rho(n, C_D, C_E, e, r, t, a)

    for y = 1:100
        a = y + 50;
        C_D = enc_optC_Dprot(n, d, T_E, T_N);
        T_D = choi_to_sup(C_D, n, d);

        C_E = fenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, f_no);
        T_E = choi_to_sup(C_E, d, n);

        disp(a)
    end
    fenvsave_rho(n, C_D, C_E, e, r, t, a)

end