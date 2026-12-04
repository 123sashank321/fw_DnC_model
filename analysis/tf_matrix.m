function G = tf_matrix(A, B, C, D)
%TF_MATRIX Transfer matrix G(s) = C(sI-A)^{-1}B + D as polynomial coefficients.
%   G.den is det(sI-A), shared by every entry; G.num{i,j} is the numerator of
%   output i / input j. The adjugate comes from the Leverrier-Faddeev
%   recursion adj(sI-A) = sum_k s^(n-1-k) M_k, M_0 = I, M_k = A M_{k-1} + a_k I.

n = size(A,1);
den = charpoly(A);

M = cell(1,n);
M{1} = eye(n);
for k = 1:n-1
    M{k+1} = A*M{k} + den(k+1)*eye(n);
end

[p, m] = size(D);
num = cell(p, m);
for i = 1:p
    for j = 1:m
        cf = zeros(1,n);
        for k = 1:n
            cf(k) = C(i,:)*M{k}*B(:,j);
        end
        if D(i,j) ~= 0
            cf = [D(i,j), cf + D(i,j)*den(2:end)];
        end
        num{i,j} = cf;
    end
end

G.num = num;
G.den = den;
G.outputs = {'q', 'theta', 'Va', 'h'};
G.inputs  = {'de', 'dt'};
end
