function E = eig_analysis(A)
%EIG_ANALYSIS Eigenvalues, eigenvectors and stability of A.
%   Modes are sorted slowest first. Each eigenvector is scaled to unit norm
%   with its largest entry real and positive, so the printout is reproducible.

[V, Lam] = eig(A);
lambda = diag(Lam);
[~, idx] = sort(real(lambda), 'descend');
lambda = lambda(idx);
V = V(:, idx);

for k = 1:numel(lambda)
    v = V(:,k)/norm(V(:,k));
    [~, big] = max(abs(v));
    V(:,k) = v*conj(v(big))/abs(v(big));
end

E.lambda = lambda;
E.V      = V;
E.wn     = abs(lambda);
E.zeta   = -real(lambda)./E.wn;
E.zeta(E.wn == 0) = NaN;               % the integrator has no damping ratio

tol = 1e-9*max(1, max(abs(lambda)));
E.stable   = all(real(lambda) < -tol);
E.marginal = any(abs(real(lambda)) <= tol);

E.mode = cell(numel(lambda), 1);
for k = 1:numel(lambda)
    if abs(lambda(k)) <= tol
        E.mode{k} = 'altitude integrator';
    elseif abs(lambda(k)) < 1
        E.mode{k} = 'phugoid';
    else
        E.mode{k} = 'short period';
    end
end
end
