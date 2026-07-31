
thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Coherent_Information'));

f_no = 1; % fock environment state
n = 20; % photon cutoff

for r = 1:1
     for i = 1:9
        for p = 1:3
            eta = 0.1 * i + 0.025 * p;
            coh_info_fock(eta, r, f_no)
        end
     end
end

% cat: matches catrun.m's sweep (n_avg 1-4, alphas 1.5/2.0/2.5)
for r = 1:1
    for n_avg = 1:4
        for alpha = [1.5, 2.0, 2.5]
            for i = 0:4
                for p = 1:3
                    eta = 0.1 * i + 0.025 * p;
                    coh_info_cat(eta, r, alpha, 20, n_avg)
                end
            end
        end
    end
end

% squeezed cat: matches sqcatrun.m's sweep (n_avg 1-4, alpha 1.5, z 0.7)
for r = 1:1
    for n_avg = 1:4
        for eta = [0.1, 0.2, 0.3, 0.4]
            coh_info_sqcat(eta, r, 1.5, 25, 0.7, n_avg)
        end
    end
end