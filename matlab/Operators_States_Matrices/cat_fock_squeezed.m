function cat_rho = cat_fock_squeezed(alpha, Nmax, parity, z)
    % alpha: Coherent state amplitude
    % Nmax: Maximum Fock state cutoff
    % parity: '+' (1) for even cat, '-' (-1) for odd cat
    % z: Squeezing parameter (can be complex)

    % Create identity and ladder operators
    a = a_op(Nmax + 1, Nmax + 1);
    adag = a';

    % Define number operator
    n = num_op(Nmax + 1, Nmax + 1);

    % Build squeezing operator: S(z) = exp(1/2 * (z* a^2 - conj(z)* adag^2))
    % Use matrix exponential
    squeeze_op = expm(0.5 * (z * a^2 - conj(z) * adag^2));

    % Build coherent state |alpha> in Fock basis
    n_vec = (0: Nmax)';
    fac = sqrt(factorial(n_vec));
    alpha_vec = (alpha .^ n_vec) ./ fac;
    ket_alpha = alpha_vec / norm(alpha_vec);

    % Build |-alpha>
    neg_alpha_vec = ((-alpha) .^ n_vec) ./ fac;
    ket_minus_alpha = neg_alpha_vec / norm(neg_alpha_vec);

    % Apply squeezing operator
    ket_squeezed_alpha = squeeze_op * ket_alpha;
    ket_squeezed_minus_alpha = squeeze_op * ket_minus_alpha;

    % Build the cat state
    cat_state = ket_squeezed_alpha + parity * ket_squeezed_minus_alpha;

    % Normalize
    cat_state = cat_state / norm(cat_state);

    % Output density matrix
    cat_rho = cat_state * cat_state';
end
