function optC_E = sqcenc_optC_Eprot(n, d, n_avg, T_D, T_N, a, r, t, alphar, z)
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operations'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

    cvx_begin quiet sdp
            cvx_precision high
            
    
            variable C_E(n*d, n*d) complex semidefinite
            T_E = choi_to_sup(C_E, d, n);
    
            maximize((1/d^2)*real(trace(T_D * T_N * T_E)) )
            subject to
                % avg photon constraint
                trace(num_op(n,n)* 1/d * rptr1(C_E, d, n)) <= n_avg;
    
                %CPTP constraint
                
                rptr2(C_E, d, n) == eye(d);

        cvx_end
     
    folder = sprintf('../Save_Folder/SqCat_navg%d', n_avg);
    if ~exist(folder, 'dir')
        mkdir(folder);
    end
    csv_filepath = sprintf('%s/sqcat_%d_z%d_%doptval_r%d.csv', folder, alphar, z, t, r);
    optC_E = C_E;
    optimal_values(1:150,1) = reshape(1:150,150,1);
    optimal_values(a, 2) = cvx_optval;
    
    if a == 1  % Add header only once
        writematrix(["Iteration", "OptVal"], csv_filepath);
    end

    writematrix([a, cvx_optval], csv_filepath, 'WriteMode', 'append');
    disp('Fid = ');
    disp(cvx_optval);
end