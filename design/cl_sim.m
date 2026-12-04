function R = cl_sim(A, B, C, K, O, varargin)
%CL_SIM Observer-based closed loop u = -K xhat, in perturbation coordinates.
%   Options (name/value):
%     'obs'    'full' (altimeter only), 'mimo' (all four sensors), 'reduced'
%     'sigma'  measurement noise std per output (0 = noise free)
%     'x0'     initial perturbation (observer starts at zero)
%     'T'      duration, s
%     'plant'  'linear' or 'nonlinear' (then pass 'P', 'xt', 'ut')
%     'demax'  elevator saturation, rad, absolute deflection (nonlinear only)
%   For the full-order cases it also checks the separation principle: the
%   spectrum of [A-BK, BK; 0, A-LC] must be eig(A-BK) U eig(A-LC).

p = inputParser;
p.addParameter('obs', 'full');
p.addParameter('sigma', 0);
p.addParameter('x0', [1; 0; 0; deg2rad(2); 5]);
p.addParameter('T', 20);
p.addParameter('plant', 'linear');
p.addParameter('P', []);
p.addParameter('xt', []);
p.addParameter('ut', []);
p.addParameter('demax', Inf);
p.parse(varargin{:});
o = p.Results;

[n, m] = size(B);
ny = size(C,1);
Ts = 0.01;
N  = round(o.T/Ts);
t  = (0:N-1)'*Ts;
sigma = o.sigma(:).*ones(ny, 1);
rng(0);                                 % reproducible noise

Md = expm([A, B; zeros(m, n+m)]*Ts);
Ad = Md(1:n, 1:n);
Bd = Md(1:n, n+1:end);
b  = B(:,1);
iy = O.iy;

% Separation principle
switch o.obs
    case 'mimo',    L = O.L_mimo; Cs = C;         obs_eig = O.eig_mimo;
    case 'full',    L = O.L_siso; Cs = O.c_exact; obs_eig = O.eig_full;
    case 'reduced', L = O.red.L;                  obs_eig = O.eig_red;
end
R.eig_reg = sort_eig(eig(A - b*K));
R.eig_obs = sort_eig(obs_eig);
R.separation_err = NaN;
if ~strcmp(o.obs, 'reduced')
    Aaug = [A - b*K, b*K; zeros(n), A - L*Cs];
    R.separation_err = norm(sort_eig(eig(Aaug)) ...
                          - sort_eig([R.eig_reg; R.eig_obs]), inf);
end

nonlin = strcmp(o.plant, 'nonlinear');
x  = o.x0(:);
xh = zeros(n, 1);
w  = zeros(n-1, 1);
if nonlin
    xa = o.xt(:) + x;
    y0 = lon_output(o.xt, o.ut, o.P);
end

[X, Xh] = deal(zeros(N, n));
U = zeros(N, m);
for k = 1:N
    v = sigma.*randn(ny, 1);
    if nonlin
        y = lon_output(xa, o.ut, o.P) - y0 + v;
    else
        y = C*x + v;
    end
    if strcmp(o.obs, 'reduced')
        xh = [w + L*y(iy); y(iy)];
    end

    u = zeros(m, 1);
    u(1) = -K*xh;
    if nonlin && isfinite(o.demax)      % saturate the absolute deflection
        u(1) = min(max(o.ut(1) + u(1), -o.demax), o.demax) - o.ut(1);
    end

    X(k,:) = x.';  Xh(k,:) = xh.';  U(k,:) = u.';

    switch o.obs                        % observer, forward Euler
        case 'reduced'
            w = w + Ts*(O.red.Aw*w + O.red.By*y(iy) + O.red.Bu*u);
        case 'mimo'
            xh = xh + Ts*(A*xh + B*u + L*(y - Cs*xh));
        case 'full'
            xh = xh + Ts*(A*xh + B*u + L*(y(iy) - Cs*xh));
    end
    if nonlin
        xa = rk4(xa, o.ut + u, o.P, Ts);
        x  = xa - o.xt(:);
    else
        x = Ad*x + Bd*u;
    end
end

E = X - Xh;
R.t = t;  R.X = X;  R.Xhat = Xh;  R.U = U;  R.E = E;
tail = round(0.75*N):N;                 % statistics after the transient
R.rms_err_ss = sqrt(mean(E(tail,:).^2, 1));
R.rms_u_ss   = sqrt(mean(U(tail,1).^2));
R.peak_u     = max(abs(U(:,1)));
end
