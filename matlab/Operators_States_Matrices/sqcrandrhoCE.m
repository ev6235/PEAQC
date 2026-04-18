function sqcrandrhoCE(n, d, r)
    CE0 = rand_choi_en(d, n);
    rhoCE0 = (CE0(1:n, 1:n) + CE0(n+1:2*n, n+1:2*n))/2;
    
    filepath = sprintf('../Save_Folder/sqcrandenc_r%d_rhoCE0.mat', r);
    save(filepath, 'rhoCE0');
    
    filepath = sprintf('../Save_Folder/sqcrandenc_r%d_CE0.mat', r);
    save(filepath, 'CE0');
end