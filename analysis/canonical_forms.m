function K = canonical_forms(A, b, c)
%CANONICAL_FORMS Controllable, observable and Jordan realisations of (A, b, c).
%   b is a single input column, c a single output row (canonical forms are
%   SISO). Each form returns its A, b, c and the similarity T with
%   A_form = T^{-1} A T. The Jordan form is diagonal here (distinct
%   eigenvalues) and complex, so the real modal form Jr is also returned.

n = size(A,1);
b = b(:);  c = c(:).';
a = charpoly(A);

% Controllable canonical form: companion matrix, T from the two ctrb matrices
Ac = [zeros(n-1,1), eye(n-1); -a(end:-1:2)];
bc = [zeros(n-1,1); 1];
Tc = ctrb(A, b)/ctrb(Ac, bc);
K.ccf = struct('A', Tc\A*Tc, 'b', Tc\b, 'c', c*Tc, 'T', Tc);

% Observable canonical form, the dual of the CCF
Ao = Ac.';
co = bc.';
To = inv((ctrb(A.', c.')/ctrb(Ao.', co.')).');
K.ocf = struct('A', To\A*To, 'b', To\b, 'c', c*To, 'T', To);

% Jordan and real modal forms
[V, J] = eig(A);
[Vr, Jr] = cdf2rdf(V, J);
K.jcf = struct('J', J, 'V', V, 'Jr', Jr, 'Vr', Vr, 'br', Vr\b, 'cr', c*Vr);

K.charpoly = a;
K.resid.ccf = norm(K.ccf.A - Ac)/max(1, norm(Ac));
K.resid.ocf = norm(K.ocf.A - Ao)/max(1, norm(Ao));
K.resid.jcf = norm(A*V - V*J)/max(1, norm(A));
end
