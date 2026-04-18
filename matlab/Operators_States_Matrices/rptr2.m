function rptrace2 = rptr2(X, a, b) %matrix, input dim/dim 1, output dim/dim 2
    rptrace2 = zeros(a,a);
    for i = 1:b
        rptrace2 = rptrace2 + (kron(eye(a), transpose(jvec(b,i)))*X*(kron(eye(a),jvec(b,i))));
    end
end