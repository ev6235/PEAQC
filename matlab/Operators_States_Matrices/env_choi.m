function C_Nenv = env_choi(U1, U2, rho_e, n)
    C_Nenv = U1 * kron(eye(n), rho_e) * U2;
end