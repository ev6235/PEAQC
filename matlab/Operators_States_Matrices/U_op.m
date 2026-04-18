function beamU = U_op(n, eta)
    beamU = expm(acos(sqrt(eta)) * (kron(ctranspose(a_op(n,n)), a_op(n,n)) - kron(a_op(n,n), ctranspose(a_op(n,n)))));
end
