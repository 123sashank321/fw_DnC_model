function P = aerosonde_params()
%AEROSONDE_PARAMS Aerosonde UAV parameters, SI units, angles in rad.
%   Source: Beard & McLain, Small Unmanned Aircraft, Appendix E, and the
%   mavsim Python parameter file. The Python drag values (C_D_0 = 0.0424,
%   C_D_alpha = 0.132) are used because they reproduce the book's published
%   reference coefficients; the MATLAB copy (0.043, 0.030) does not.

% Airframe
P.mass = 11.0;
P.Jy   = 1.135;
P.g    = 9.81;
P.rho  = 1.2682;            % constant density assumed
P.S    = 0.55;
P.c    = 0.18994;
P.b    = 2.8956;

% Lift
P.C_L_0       = 0.23;
P.C_L_alpha   = 5.61;
P.C_L_q       = 7.95;
P.C_L_delta_e = 0.13;

% Drag, linear in alpha
P.C_D_0       = 0.0424;
P.C_D_alpha   = 0.132;
P.C_D_q       = 0.0;
P.C_D_delta_e = 0.0135;

% Pitching moment
P.C_m_0       = 0.0135;
P.C_m_alpha   = -2.74;
P.C_m_q       = -38.21;
P.C_m_delta_e = -0.99;

% Stall blending (book eq. 4.9-4.10)
P.M      = 50.0;
P.alpha0 = 0.47;

% Propeller and motor (McLain addendum model)
P.D_prop  = 20*0.0254;              % 20 in propeller
P.KV      = (1/145)*60/(2*pi);      % back-emf constant, V-s/rad
P.KQ      = P.KV;                   % torque constant, N-m/A
P.R_motor = 0.042;                  % ohm
P.i0      = 1.5;                    % no-load current, A
P.V_max   = 3.7*12;                 % 12-cell battery, V
P.C_Q2 = -0.01664;  P.C_Q1 = 0.004970;  P.C_Q0 = 0.005230;
P.C_T2 = -0.1079;   P.C_T1 = -0.06044;  P.C_T0 = 0.09357;

% Design point and simulation step
P.Va0 = 25;
P.h0  = 100;
P.Ts  = 0.01;
end
