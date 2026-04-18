function cat_rho = cat_fock(alpha, Nmax, parity)
    % alpha: Coherent state amplitude
    % Nmax: Maximum Fock state cutoff
    % parity: '+' (1) for even cat, '-' (-1) for odd cat

    % Precompute factorials
    fac = sqrt(factorial(0:Nmax));
    
    % Construct coherent state |alpha> in Fock basis
    coeffs = (alpha .^ (0:Nmax)) ./ fac;
    
    % Construct |-alpha> by flipping signs for odd n
    coeffs_neg = ((-alpha) .^ (0:Nmax)) ./ fac;
    
    % Construct the cat state
    cat_state = coeffs + parity * coeffs_neg;
    
    % Compute actual norm before normalization
    norm_factor = sqrt(sum(abs(cat_state).^2));  % Compute norm

    % Normalize state
    cat_state = cat_state / norm_factor;

    % Ensure column vector format
    cat_state = cat_state(:);

    cat_rho = kron(cat_state, ctranspose(cat_state));
end


