function C_Erand = rand_choi_en(d, n)
    % M = randn(n, n);
    % [E, R] = qr(M);
    % E = E * diag(sign(diag(R)));
    % basis_vectors = E;
    % for i = 1:d
    %     for j = 1:d
    %     C_Erand((i-1)*n + 1 : i*n, (j-1)*n + 1 : j*n) = E(:,i) * E(:,j)';
    %     end
    % end

    psi0 = randn(n,1)+1j*randn(n,1);
    psi1 = randn(n,1)+1j*randn(n,1);
    r = (psi0'*psi1)/(psi0'*psi0);
    psi1 = psi1 - r * psi0;
    psi0 = psi0 / sqrt(psi0'*psi0);
    psi1 = psi1 / sqrt(psi1'*psi1);
    rho_00 = psi0*psi0';
    rho_11 = psi1*psi1';
    rho_01 = psi0*psi1';
    rho_10 = psi1*psi0';
    C_Erand = kron([1 0;0 0],rho_00)+kron([0 0;0 1],rho_11)+kron([0 1;0 0],rho_01)+kron([0 0;1 0],rho_10);
end