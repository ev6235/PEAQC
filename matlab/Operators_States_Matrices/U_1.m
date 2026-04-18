function U1 = U_1(U, n)
    Un = reshape(U, [n,n,n,n]);
    Un = permute(Un, [2 1 4 3]);
    Un = permute(Un, [3 1 2 4]);
    Un = permute(Un, [2 1 4 3]);
    U1 = reshape(Un, [n^2, n^2]);
end