
thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Optimization_Protocols'));
addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

n = 25; % photon cutoff
z = 0.7; % squeeze parameter
n_avg = 3; % average photon number constraint

for r = 1:1
    sqcrandrhoCE(n, d, r); % Generate random encoding, saves to Save_Folder
    % (when commented out, automatically uses previously generated CE if run number matches)
    % note that photon cut off numbers (n) must match

    for k = 1:3
        alpha = 1.5; % cat state amplitude
        for i = 0:4
            for p = 1:3
                eta = 0.1 * i + 0.025 * p; % efficiency range
                randenc_sqcatopt(n, d, n_avg, alpha, z, eta, r)
            end
        end
    end
end
