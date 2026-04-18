thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Optimization_Protocols'));
addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

n = 20; % photon cut-off
d = 2; % qubit dimension
n_avg = 3; % average photon number

for r = 1:1
    % randrhoCE(n, d, r); % Generate random encoding, saves to Save_Folder
    % (when commented out, automatically uses previously generated CE if run number matches)

    alpha = 2.0; % cat state amplitude
    for i = 0:4
        for p = 1:3
            eta = 0.1 * i + 0.025 * p; % efficiency range
            randenc_catopt(n, d, n_avg, alpha, eta, r)
        end
    end
end