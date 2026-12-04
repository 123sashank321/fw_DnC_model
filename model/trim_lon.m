function [xt, ut, info] = trim_lon(Va, gamma, P)
%TRIM_LON Wings-level trim at airspeed Va and flight-path angle gamma.
%   Returns xt = [u; w; q; theta; h], ut = [de; dt] and info (alpha, theta,
%   residual, hdot). The problem is triangular (report Sec. 3.1):
%     alpha fixes the kinematics, de follows in closed form from qdot = 0,
%     alpha is a root of wdot = 0 (thrust-free), then dt is a root of udot = 0.

if nargin < 2 || isempty(gamma), gamma = 0; end

% alpha from wdot = 0; the bracket is roughly -11 to +17 deg
ab = [-0.2, 0.3];
wres = @(a) wdot_at(a, Va, gamma, P);
if sign(wres(ab(1))) == sign(wres(ab(2)))
    error('trim_lon:noTrim', ['No trim at Va = %.4g m/s: no pre-stall ' ...
          'angle of attack balances lift.'], Va);
end
alpha = fzero(wres, ab);
[xt, de] = state_from_alpha(alpha, Va, gamma, P);

% dt from udot = 0
ures = @(dt) first(f_lon(xt, [de; dt], P));
if sign(ures(0)) == sign(ures(1))
    error('trim_lon:noThrottle', ['No trim at Va = %.4g m/s: no throttle ' ...
          'in [0,1] balances drag.'], Va);
end
dt = fzero(ures, [0, 1]);

ut = [de; dt];
xdot = f_lon(xt, ut, P);
info = struct('alpha', alpha, 'theta', xt(4), 'Va', Va, 'gamma', gamma, ...
              'residual', norm(xdot(1:4)), 'hdot', xdot(5));
end

function [x, de] = state_from_alpha(alpha, Va, gamma, P)
x  = [Va*cos(alpha); Va*sin(alpha); 0; alpha + gamma; P.h0];
de = -(P.C_m_0 + P.C_m_alpha*alpha)/P.C_m_delta_e;     % eq. (14)
end

function r = wdot_at(alpha, Va, gamma, P)
[x, de] = state_from_alpha(alpha, Va, gamma, P);
xdot = f_lon(x, [de; 0], P);
r = xdot(2);
end

function v = first(x)
v = x(1);
end
