function R = compare_lin_nl(xt, ut, P, A, B, amp, T)
%COMPARE_LIN_NL Open-loop nonlinear vs linearised response to an elevator doublet.
%   +amp for 0.5 s then -amp for 0.5 s, starting at t = 2 s. The nonlinear
%   model is integrated by RK4; the linear one is discretised exactly with a
%   zero-order hold and works in perturbation coordinates (x - xt).

if nargin < 6, amp = deg2rad(2); end
if nargin < 7, T = 60; end

Ts = P.Ts;
N  = round(T/Ts);
t  = (0:N-1)'*Ts;
[n, m] = size(B);

du = zeros(N, m);
du(t >= 2.0 & t < 2.5, 1) =  amp;
du(t >= 2.5 & t < 3.0, 1) = -amp;

Xnl = zeros(N, n);
x = xt;
for k = 1:N
    Xnl(k,:) = x.';
    x = rk4(x, ut + du(k,:).', P, Ts);
end

Md = expm([A, B; zeros(m, n+m)]*Ts);
Ad = Md(1:n, 1:n);
Bd = Md(1:n, n+1:end);
Xli = zeros(N, n);
dx = zeros(n, 1);
for k = 1:N
    Xli(k,:) = dx.';
    dx = Ad*dx + Bd*du(k,:).';
end
Xli = Xli + xt.';

err = Xnl - Xli;
scale = max(abs(Xnl - xt.'), [], 1);    % peak excursion from trim
scale(scale < eps) = 1;

R.t = t;
R.Xnl = Xnl;
R.Xli = Xli;
R.max_abs_err = max(abs(err), [], 1);
R.rel_err = R.max_abs_err./scale;
end
