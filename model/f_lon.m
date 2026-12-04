function [xdot, aux] = f_lon(x, u, P)
%F_LON Nonlinear longitudinal dynamics, xdot = f(x,u).
%   x = [u; w; q; theta; h], u = [de; dt] (elevator rad, throttle 0..1).
%   aux returns Va, alpha and thrust T, used by the transfer-function code.
%   Report eqs. (2)-(6), with v = p = r = phi = psi = 0.

ub = x(1);  w = x(2);  q = x(3);  theta = x(4);
de = u(1);  dt = u(2);

Va    = sqrt(ub^2 + w^2);
alpha = atan2(w, ub);
qbarS = 0.5*P.rho*Va^2*P.S;
cbar  = P.c/(2*max(Va, 1e-3));          % c/(2Va), floored so Va = 0 is finite

% Lift: linear model blended into a flat plate past stall
em = exp(-P.M*(alpha - P.alpha0));
ep = exp( P.M*(alpha + P.alpha0));
sigma = (1 + em + ep) / ((1 + em)*(1 + ep));
CL_lin  = P.C_L_0 + P.C_L_alpha*alpha;
CL_flat = 2*sign(alpha)*sin(alpha)^2*cos(alpha);
CL = (1 - sigma)*CL_lin + sigma*CL_flat + P.C_L_q*cbar*q + P.C_L_delta_e*de;

CD = P.C_D_0 + P.C_D_alpha*alpha + P.C_D_q*cbar*q + P.C_D_delta_e*de;
Cm = P.C_m_0 + P.C_m_alpha*alpha + P.C_m_q*cbar*q + P.C_m_delta_e*de;

L  = qbarS*CL;
D  = qbarS*CD;
My = qbarS*P.c*Cm;
T  = thrust(Va, dt, P);

% Wind-frame lift and drag rotated into body axes, eqs. (9)-(10)
ca = cos(alpha);  sa = sin(alpha);
fx = -P.mass*P.g*sin(theta) + (-D*ca + L*sa) + T;
fz =  P.mass*P.g*cos(theta) + (-D*sa - L*ca);

xdot = [-q*w + fx/P.mass
         q*ub + fz/P.mass
         My/P.Jy
         q
         ub*sin(theta) - w*cos(theta)];

aux = struct('Va', Va, 'alpha', alpha, 'T', T);
end

function T = thrust(Va, dt, P)
% Propeller speed from the motor/propeller torque balance, eq. (12), then
% thrust from the thrust coefficient at that advance ratio.
v_in = P.V_max*dt;
a = P.rho*P.D_prop^5*P.C_Q0/(4*pi^2);
b = P.rho*P.D_prop^4*P.C_Q1*Va/(2*pi) + P.KQ^2/P.R_motor;
c = P.rho*P.D_prop^3*P.C_Q2*Va^2 - P.KQ*v_in/P.R_motor + P.KQ*P.i0;

disc = b^2 - 4*a*c;
if disc < 0
    T = 0;
    return
end
Omega = -2*c/(b + sqrt(disc));          % same root, no cancellation at cruise
if Omega <= 0
    T = 0;
    return
end
J  = 2*pi*Va/(Omega*P.D_prop);
CT = P.C_T2*J^2 + P.C_T1*J + P.C_T0;
n  = Omega/(2*pi);
T  = P.rho*n^2*P.D_prop^4*CT;
end
