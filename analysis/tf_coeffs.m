function c = tf_coeffs(x, u, P)
%TF_COEFFS Classical longitudinal transfer-function coefficients at trim.
%   theta/de = a_theta3/(s^2 + a_theta1 s + a_theta2)
%   Va/dt    = a_V2/(s + a_V1),   Va/theta = -a_V3/(s + a_V1)
%   Book Sec. 5.4; a_V1 written with dT/dVa so it holds for any thrust model.

[~, aux] = f_lon(x, u, P);
Va = aux.Va;  alpha = aux.alpha;
de = u(1);
gamma = x(4) - alpha;

km = P.rho*Va^2*P.c*P.S/(2*P.Jy);
c.a_theta1 = -km*P.C_m_q*P.c/(2*Va);
c.a_theta2 = -km*P.C_m_alpha;
c.a_theta3 =  km*P.C_m_delta_e;

% Thrust sensitivities by central differences on f_lon's thrust. dT/dVa
% rescales (u, w) so alpha is held fixed.
V0 = hypot(x(1), x(2));
h = 1e-6*max(1, V0);
c.dT_dVa = (thrust_at(x, V0 + h, u, P) - thrust_at(x, V0 - h, u, P))/(2*h);
h = 1e-6*max(1, abs(u(2)));
c.dT_ddt = (thrust_at(x, V0, u + [0; h], P) ...
          - thrust_at(x, V0, u - [0; h], P))/(2*h);

CD = P.C_D_0 + P.C_D_alpha*alpha + P.C_D_delta_e*de;
c.a_V1 = P.rho*Va*P.S/P.mass*CD - c.dT_dVa/P.mass;
c.a_V2 = c.dT_ddt/P.mass;
c.a_V3 = P.g*cos(gamma);
end

function T = thrust_at(x, Va, u, P)
V0 = hypot(x(1), x(2));
if Va ~= V0
    x(1:2) = x(1:2)*Va/V0;
end
[~, aux] = f_lon(x, u, P);
T = aux.T;
end
