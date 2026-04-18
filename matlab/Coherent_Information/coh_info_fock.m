function coh_info_fock(eta, r, f_no)
    thisDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

    n = 20;
    % Get optimized encoding rho
    t = round(eta * 1000);
    filepathCE = sprintf('../Save_Folder/fock%d_r%d_E%d_i1.mat', f_no, r, t);
    dataCE = load(filepathCE);      
    rho_CE = dataCE.rhoCE;
    % Get Fock environment state
    rho_e = zeros(n,n);
    rho_e(f_no,f_no) = 1;

    % Get unitary
    U = U_op(n, eta);
    
    % Calculate coherent info
    N = rptr2((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);
    N_c = rptr1((U * kron(rho_CE, rho_e) * ctranspose(U)), n, n);

    HN = -trace(N * logm(N) / log(2));
    HN_c = -trace(N_c * logm(N_c) / log(2));
    I_C = real(HN - HN_c);


    % save values
    csv_filepath = sprintf('../Save_Folder/fock%d_cohinf_r%d.csv', f_no, r);
    eta_rounded = round(eta * 1000) / 1000;
    disp(['Rounded eta: ', num2str(eta_rounded)]);

    eta_str = sprintf('%.3f', eta_rounded);

    row = {eta_str, I_C};

    if t == 1
        writecell({"Eta", "Coherent Info"}, csv_filepath);
    end

    writecell(row, csv_filepath, 'WriteMode', 'append');

    disp('I_C = ');
    disp(I_C);
end