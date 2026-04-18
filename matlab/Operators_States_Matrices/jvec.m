function jvector = jvec(a,i) %dimension, index (fock no + 1)
    jvector = zeros(a,1);
    jvector(i,1) = 1;
end