
function T = choi_to_sup(C, a, b) %matrix, input dim, output dim
    C = reshape(C, [b, a, b, a]); %4D ji,j'i'
    C = permute(C, [2 1 4 3]); %ij, i'j'
    C = permute(C, [2 4 1 3]); %jj', ii'
    C = permute(C, [2 1 4 3]); %j'j, i'i
    T = reshape(C, [b^2, a^2]);
end

