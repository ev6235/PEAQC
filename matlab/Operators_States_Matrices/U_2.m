function U2 = U_2(U, n)
    Un = reshape(U, [n,n,n,n]);
    Un = permute(Un, [2 1 4 3]);
    Un = permute(Un, [3 1 2 4]);
    Un = permute(Un, [2 1 4 3]);
    U2 = reshape(Un, [n^2, n^2]);
end