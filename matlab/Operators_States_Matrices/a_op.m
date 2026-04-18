function ann = a_op(a,b) %dim 1, dim 2
    ann = zeros(a,b);
    for i = 1 : a
        for j = 1 : b
            if j == i + 1
                ann(i,j) = sqrt(i);
            end
        end
    end
end