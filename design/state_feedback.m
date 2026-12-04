function F = state_feedback(A, b, pd)
%STATE_FEEDBACK Gain K placing eig(A - bK) at pd, by three methods.
%   K_place  via the controllable canonical form
%   K_acker  Ackermann's formula
%   K_lyap   Sylvester/Lyapunov: A T - T F = b G, K = G T^{-1}
%   For a controllable single-input pair K is unique, so the three must agree.
%   Also returns P solving (A-bK)'P + P(A-bK) = -I as a stability certificate.

n = size(A,1);
b = b(:);  pd = pd(:);
Co = ctrb(A, b);
ad = real(poly(pd));                 % desired characteristic polynomial

% Pole placement: in CCF the gain is the difference of the bottom rows
a  = charpoly(A);
Ac = [zeros(n-1,1), eye(n-1); -a(end:-1:2)];
bc = [zeros(n-1,1); 1];
T  = Co/ctrb(Ac, bc);
K_place = (ad(end:-1:2) - a(end:-1:2))/T;

% Ackermann: K = [0 ... 0 1] Co^{-1} phi_d(A), phi_d(A) = sum ad(k) A^(n-k+1)
phi = zeros(n);
for k = 1:n+1
    phi = phi + ad(k)*A^(n - k + 1);
end
K_acker = [zeros(1,n-1), 1]*(Co\phi);

% Sylvester/Lyapunov: any F with the desired spectrum and G with (F, G) observable
Fd = real_modal(pd);
G  = ones(1, n);
T2 = sylvester(A, -Fd, b*G);
K_lyap = G/T2;

F.K_place = K_place;
F.K_acker = K_acker;
F.K_lyap  = K_lyap;
F.agree = max([norm(K_place - K_acker, inf), norm(K_place - K_lyap, inf), ...
               norm(K_acker - K_lyap, inf)]);
F.err_place = norm(sort_eig(eig(A - b*K_place)) - sort_eig(pd), inf);

Acl = A - b*K_place;
F.P = lyap(Acl.', eye(n));
F.P_posdef   = all(eig((F.P + F.P.')/2) > 0);
F.lyap_resid = norm(Acl.'*F.P + F.P*Acl + eye(n));
F.Acl = Acl;
end
