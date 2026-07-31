
thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Optimization_Protocols'));
addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

n = 25; % photon cutoff
d = 2; % qubit dimension
z = 0.7; % squeeze parameter
alpha = 1.5; % cat state amplitude

eta_list = [0.1, 0.2, 0.3, 0.4];

for r = 1:1
    sqcrandrhoCE(n, d, r); % Generate random encoding, saves to Save_Folder
    % (when commented out, automatically uses previously generated CE if run number matches)
    % note that photon cut off numbers (n) must match

    for n_avg = 1:4
        for eta = eta_list
            randenc_sqcatopt(n, d, n_avg, alpha, z, eta, r)
        end
    end
end
