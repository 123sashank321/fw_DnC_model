function S = stm(A, B, x0, u0, t)
%STM State transition matrix and the zero-input / zero-state responses.
%   Phi(t) = V exp(Lambda t) V^{-1}  (modal form, report eq. (25))
%   Gamma(t) = int_0^t exp(A s) ds B, read off expm([A B; 0 0] t) because A
%   is singular and A^{-1}(exp(At) - I)B does not exist (eq. (27)).
%   x0 and the constant input u0 give the sampled responses on t.

[n, m] = size(B);
[V, Lam] = eig(A);
lam = diag(Lam);
W = inv(V);

S.Phi   = @(t) real(V*diag(exp(lam*t))*W);
S.Gamma = @(t) gamma_block(expm([A, B; zeros(m, n+m)]*t), n);

S.t    = t(:);
S.x_zi = zeros(numel(t), n);
S.x_zs = zeros(numel(t), n);
for k = 1:numel(t)
    S.x_zi(k,:) = (S.Phi(t(k))*x0).';
    S.x_zs(k,:) = (S.Gamma(t(k))*u0).';
end
S.x = S.x_zi + S.x_zs;
end

function G = gamma_block(E, n)
G = E(1:n, n+1:end);
end
