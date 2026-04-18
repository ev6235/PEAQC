function optC_D = enc_optC_Dprot(n, d, T_E, T_N)
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operations'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

    cvx_begin quiet sdp
        cvx_precision high

        variable C_D(n*d, n*d) complex semidefinite
        T_D = choi_to_sup(C_D, n, d);

        maximize((1/d^2)*real(trace(T_D * T_N * T_E)) )
        subject to

        % CPTP constraint
            rptr2(C_D, n, d) == eye(n);
    cvx_end
    optC_D = C_D;
end