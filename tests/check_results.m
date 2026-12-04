function check_results(R, S)
%CHECK_RESULTS Verification suite, called at the end of main.m.
%   R is the results struct from main, S the struct from stm (for Phi).
%   Groups: [1] trim is an equilibrium, [2] the Jacobian agrees with the
%   analytic coefficients, [3] agreement with the book's published values,
%   [4] identities that must hold in parts (b)-(p). Errors if any check fails.

P = R.P;
n = size(R.A, 1);
chk = {};
add = @(name, val, tol) {name, val, tol};

% [1] trim, level and climbing (a climb catches gravity sign errors)
for gam = [0, 0.1]
    [~, ~, info] = trim_lon(P.Va0, gam, P);
    chk(end+1,:) = add(sprintf('trim residual, gamma = %.1f', gam), info.residual, 1e-9);
    chk(end+1,:) = add(sprintf('climb rate, gamma = %.1f', gam), ...
                       abs(info.hdot - P.Va0*sin(gam)), 1e-9);
end

% [2] numerical Jacobian vs closed-form coefficients
c = R.tf;
chk(end+1,:) = add('A(3,3) = -a_theta1', abs(R.A(3,3)/(-c.a_theta1) - 1), 1e-6);
chk(end+1,:) = add('B(3,1) = a_theta3',  abs(R.B(3,1)/c.a_theta3 - 1), 1e-6);
chk(end+1,:) = add('A(4,3) = 1', abs(R.A(4,3) - 1), 1e-9);
chk(end+1,:) = add('A(:,5) = 0', norm(R.A(:,5)), 1e-9);

% [3] published values (mavsim chap5_check.py); trim-dependent quantities are
% compared at the reference's own operating point, which is not an equilibrium
chk(end+1,:) = add('a_theta1 vs published', abs(c.a_theta1/5.294738359662443 - 1), 1e-5);
chk(end+1,:) = add('a_theta2 vs published', abs(c.a_theta2/99.94742395724161 - 1), 1e-4);
chk(end+1,:) = add('a_theta3 vs published', abs(c.a_theta3/-36.11239040790846 - 1), 1e-5);
chk(end+1,:) = add('a_V3 vs published', abs(c.a_V3/9.809999999999892 - 1), 1e-6);
x_ref = [24.968743; 1.249755; 0; 0.05001119284259148; 100];
u_ref = [-0.124778; 0.676752];
cR = tf_coeffs(x_ref, u_ref, P);
chk(end+1,:) = add('a_V1 at reference point', abs(cR.a_V1/0.2888454121899283 - 1), 1e-3);
chk(end+1,:) = add('dT/dVa at reference point', ...
                   abs(cR.dT_dVa/-2.3521982958853327 - 1), 1e-3);
chk(end+1,:) = add('a_V2 at reference point', abs(cR.a_V2/8.20722086381344 - 1), 2e-2);
A_ref = [-0.27486079,  0.49868179, -1.21983882, -9.79511927, 0
         -0.56234374, -4.49810469, 24.37105023, -0.53938541, 0
          0.19993539, -3.99297865, -5.29473836,  0,          0
          0,           0,           0.99997406,  0,          0
          0.04999035, -0.99874970,  0,          24.99958361, 0];
B_ref = [-0.13840016, 8.20722086; -2.58618345, 0; -36.11239041, 0; 0, 0; 0, 0];
[Af, Bf] = linearize_lon(x_ref, u_ref, P, 'forward', 0.01);
chk(end+1,:) = add('A vs published', max(abs(Af(:) - A_ref(:)))/max(abs(A_ref(:))), 1e-3);
chk(end+1,:) = add('B vs published', max(abs(Bf(:) - B_ref(:)))/max(abs(B_ref(:))), 1e-3);

% [4] project parts
eq = R.equil;
chk(end+1,:) = add('(b) family points are equilibria', max(eq.residual), 1e-9);
chk(end+1,:) = add('(b) family contains the design point', ...
                   double(P.Va0 < eq.Va_min || P.Va0 > eq.Va_max), 0.5);
Va = hypot(R.xt(1), R.xt(2));
chk(end+1,:) = add('(c) C airspeed row', norm(R.C(3,1:2) - R.xt(1:2).'/Va, inf), 1e-6);
chk(end+1,:) = add('(c) D = 0', norm(R.D, inf), 1e-9);
chk(end+1,:) = add('(e) A V = V Lambda', ...
                   norm(R.A*R.eig.V - R.eig.V*diag(R.eig.lambda)), 1e-10);
chk(end+1,:) = add('(e) marginally stable', double(~R.eig.marginal), 0.5);
s0 = 3.1 + 0.7i;
gp = polyval(R.tfm.num{2,1}, s0)/polyval(R.tfm.den, s0);
gs = R.C(2,:)*((s0*eye(n) - R.A)\R.B(:,1));
chk(end+1,:) = add('(f) G(s) vs C(sI-A)^-1 B', abs(gp - gs), 1e-10);
chk(end+1,:) = add('(g) Phi(0) = I', norm(S.Phi(0) - eye(n)), 1e-10);
chk(end+1,:) = add('(g) Phi(a+b) = Phi(a) Phi(b)', ...
                   norm(S.Phi(1.7) - S.Phi(0.5)*S.Phi(1.2)), 1e-10);
chk(end+1,:) = add('(g) Phi vs expm', norm(S.Phi(2.3) - expm(2.3*R.A)), 1e-10);
chk(end+1,:) = add('(g) Gamma(0) = 0', norm(S.Gamma(0)), 1e-12);
chk(end+1,:) = add('(i) CCF residual', R.canon.resid.ccf, 1e-8);
chk(end+1,:) = add('(i) OCF residual', R.canon.resid.ocf, 1e-8);
chk(end+1,:) = add('(i) Jordan residual', R.canon.resid.jcf, 1e-10);
St = R.struct;
chk(end+1,:) = add('(j) controllable', double(St.rank_ctrb ~= n), 0.5);
chk(end+1,:) = add('(j) observable', double(St.rank_obsv ~= n), 0.5);
full_out = [St.partial_out.full];
chk(end+1,:) = add('(k) altimeter alone observable', double(~full_out(4)), 0.5);
chk(end+1,:) = add('(k) other single sensors are not', double(any(full_out(1:3))), 0.5);
F = R.fb;
chk(end+1,:) = add('(l) gains finite', ...
                   double(~all(isfinite([F.K_place, F.K_acker, F.K_lyap]))), 0.5);
chk(end+1,:) = add('(l) place = acker = lyap', F.agree, 1e-8);
chk(end+1,:) = add('(l) poles placed', F.err_place, 1e-8);
b  = R.B(:,1);
pd = R.design.pd_ctrl;
chk(end+1,:) = add('(l) vs MATLAB place', norm(F.K_place - place(R.A, b, pd), inf), 1e-8);
chk(end+1,:) = add('(l) vs MATLAB acker', norm(F.K_acker - acker(R.A, b, pd), inf), 1e-8);
chk(end+1,:) = add('(l) Lyapunov P > 0', double(~F.P_posdef), 0.5);
O = R.obs;
chk(end+1,:) = add('(m) three methods agree', O.agree_siso, 1e-8);
chk(end+1,:) = add('(m) poles placed', O.err_full, 1e-8);
chk(end+1,:) = add('(m) duality L = K_dual''', O.dual_resid, 1e-10);
chk(end+1,:) = add('(n) poles placed', O.err_red, 1e-8);
chk(end+1,:) = add('(n) order n-1', abs(size(O.Ared, 1) - (n-1)), 0.5);
cl = R.cl;
chk(end+1,:) = add('(p) separation principle', cl.separation_err, 1e-6);
chk(end+1,:) = add('(p) full order converges', norm(cl.comb.full.X(end,:)), 1e-2);
chk(end+1,:) = add('(p) reduced order converges', norm(cl.comb.reduced.X(end,:)), 1e-2);
chk(end+1,:) = add('(p) nonlinear plant converges', norm(cl.nonlinear.X(end,:)), 1e-2);

fprintf('\nVERIFICATION\n');
ok = cellfun(@(v, t) isfinite(v) && v <= t, chk(:,2), chk(:,3));
for k = 1:size(chk, 1)
    fprintf('    %-40s %10.2e  %s\n', chk{k,1}, chk{k,2}, pass_fail(ok(k)));
end
fprintf('    %d of %d checks passed\n', sum(ok), numel(ok));
assert(all(ok), '%d check(s) failed.', sum(~ok));
end

function s = pass_fail(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
