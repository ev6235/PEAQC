function N_op = num_op(a,b) %dimension 1, dimension 2
    N_op = zeros(a,b);
    for i = 1:a
        for j = 1:b
            if i ==j
                N_op(i,j) = i-1;
            end
        end
    end
end