
thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Coherent_Information'));

f_no = 1; % fock environment state
n = 20; % photon cutoff

for r = 1:1
     for i = 1:9
        for p = 1:3
            eta = 0.1 * i + 0.025 * p;

            coh_info_fock(eta, r, f_no)

            alpha = 2;
            coh_info_cat(eta, r, alpha, n)

            n = 25;
            alpha = 1.5;
            z = 0.7;
            coh_info_sqcat(eta, r, alpha, n, z)
        end
     end
end