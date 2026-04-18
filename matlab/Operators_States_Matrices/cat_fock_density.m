function rho_cat = cat_fock_density(alpha, Nmax, parity)
    % Generate cat state vector
    cat_state = cat_fock(alpha, Nmax, parity);  

    % Compute outer product to form the density matrix
    rho_cat = cat_state * ctranspose(cat_state);  
end