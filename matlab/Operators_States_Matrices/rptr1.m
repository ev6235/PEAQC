function rptrace1 = rptr1(X, a, b) %matrix, input dim/dim 1, output dim/dim 2
    rptrace1 = zeros(b, b);
    for i = 1:a
        rptrace1 = rptrace1 + (kron(transpose(jvec(a,i)), eye(b))*X*(kron(jvec(a,i), eye(b))));
    end
end