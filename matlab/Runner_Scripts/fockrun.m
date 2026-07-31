thisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisDir, '..', 'Optimization_Protocols'));
addpath(fullfile(thisDir, '..', 'Operators_States_Matrices'));

n = 20; % photon cut-off
d = 2; % qubit dimension
n_avg = 4; % average photon number
f_no = 1; % environment state fock number

for r = 1:1
    % randrhoCE(n, d, r); % Generate random encoding, saves to Save_Folder
    % (when commented out, automatically uses previously generated CE if run number matches)
    for i = 0:4
        % for p = 1:3
            for f_no = 1
                eta = 0.1 * i;  % + 0.025 * p; efficiency range
                randenc_fockopt(n, d, n_avg, eta, r, f_no) % Optimization Protocol (150 iterations, data saves to Save_Folder)
            end 
        % end
    end
end
