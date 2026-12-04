%% AE695 course project, Group 1
% Longitudinal dynamics and control of a fixed-wing UAV (Aerosonde).
%
% Runs parts (a)-(p) of the project brief in order. Results are printed to the
% command window and logged to results/main_log.txt, figures are saved to
% figures/ as 300 dpi PNG, and every result is saved to results/results.mat.
% A verification suite runs at the end.
%
% Requires MATLAB R2023b or later with the Control System Toolbox.

clear; close all; clc;
root = fileparts(mfilename('fullpath'));
for d = {'params', 'model', 'analysis', 'design', 'utils', 'tests'}
    addpath(fullfile(root, d{1}));
end
for d = {'figures', 'results'}
    if ~exist(fullfile(root, d{1}), 'dir'), mkdir(fullfile(root, d{1})); end
end
logfile = fullfile(root, 'results', 'main_log.txt');
if exist(logfile, 'file'), delete(logfile); end
diary(logfile);

P  = aerosonde_params();
NS = {'u', 'w', 'q', 'theta', 'h'};
UN = {'m/s', 'm/s', 'deg/s', 'deg', 'm'};
NT = {'u', 'w', 'q', '\theta', 'h'};                % TeX labels for plots

%% (a) State-space formulation
fprintf('(a) STATE-SPACE FORMULATION\n');
fprintf('    x = [u w q theta h]''   body velocities, pitch rate, pitch angle,\n');
fprintf('                           altitude\n');
fprintf('    u = [de dt]''           elevator, throttle\n');
fprintf('    y = [q theta Va h]''    rate gyro, AHRS, pitot, barometer\n');
fprintf('    Lateral states held at zero: v = p = r = phi = psi = 0.\n');

%% (b) Equilibrium points
[xt, ut, info] = trim_lon(P.Va0, 0, P);
fprintf('\n(b) EQUILIBRIUM at Va = %g m/s, gamma = 0\n', P.Va0);
fprintf('    alpha* = %9.4f deg   theta* = %9.4f deg\n', ...
        rad2deg(info.alpha), rad2deg(info.theta));
fprintf('    u*     = %9.4f m/s   w*     = %9.4f m/s\n', xt(1), xt(2));
fprintf('    de*    = %9.4f deg   dt*    = %9.4f\n', rad2deg(ut(1)), ut(2));
fprintf('    residual ||f(x*,u*)|| = %.2e\n', info.residual);

% All equilibria: q* = 0 and gamma* = 0 are forced, h* is free, so the set is
% a one-parameter family in Va. Sweep it to find the trimmable range.
eq = struct('Va', [], 'alpha', [], 'theta', [], 'de', [], 'dt', [], 'residual', []);
for Va = 13:0.25:34
    try
        [~, u_eq, i_eq] = trim_lon(Va, 0, P);
    catch
        continue                        % outside the envelope
    end
    eq.Va(end+1) = Va;             eq.alpha(end+1) = i_eq.alpha;
    eq.theta(end+1) = i_eq.theta;  eq.de(end+1) = u_eq(1);
    eq.dt(end+1) = u_eq(2);        eq.residual(end+1) = i_eq.residual;
end
eq.Va_min = min(eq.Va);
eq.Va_max = max(eq.Va);
fprintf('    equilibrium family: Va in [%.2f, %.2f] m/s, h* arbitrary\n', ...
        eq.Va_min, eq.Va_max);
fprintf('    %6s %9s %9s %9s\n', 'Va', 'alpha', 'de', 'dt');
for Va = [15 20 25 30]
    k = find(eq.Va == Va);
    fprintf('    %6.1f %9.3f %9.3f %9.4f\n', Va, rad2deg(eq.alpha(k)), ...
            rad2deg(eq.de(k)), eq.dt(k));
end

f = new_fig(660, 460);
yl = {'\alpha^* [deg]', '\delta_e^* [deg]', '\delta_t^* [-]'};
yv = {rad2deg(eq.alpha), rad2deg(eq.de), eq.dt};
for i = 1:3
    subplot(3, 1, i);
    plot(eq.Va, yv{i}, 'LineWidth', 1.3); hold on;
    plot(P.Va0, yv{i}(eq.Va == P.Va0), 'o', 'LineWidth', 1.3);
    grid on; ylabel(yl{i}); xlim([eq.Va_min eq.Va_max]);
end
subplot(3, 1, 1); title('Level-flight equilibria');
legend('equilibrium family', 'design point', 'Location', 'northeast');
subplot(3, 1, 3); xlabel('V_a^* [m/s]');
save_fig(f, 'b_equilibria');

%% (c) Linearisation
[A, B, C, D] = linearize_lon(xt, ut, P);
fprintf('\n(c) JACOBIAN LINEARISATION about (x*, u*)\n');
print_mat('A', A);  print_mat('B', B);  print_mat('C', C);  print_mat('D', D);
fprintf('    rank(A) = %d: A is singular (altitude column is zero)\n', rank(A));

%% (d) Open-loop response: nonlinear vs linearised
cmp = compare_lin_nl(xt, ut, P, A, B);
fprintf('\n(d) OPEN LOOP, 2 deg elevator doublet, %g s\n', cmp.t(end) + P.Ts);
fprintf('    %-6s %14s %10s\n', 'state', 'max |error|', 'relative');
for i = 1:5
    fprintf('    %-6s %10.4e %-3s %9.2f%%\n', NS{i}, disp_unit(cmp.max_abs_err(i), i), ...
            UN{i}, 100*cmp.rel_err(i));
end

f = new_fig(660, 600);
k = 1:5:numel(cmp.t);
for i = 1:5
    subplot(5, 1, i);
    plot(cmp.t(k), disp_unit(cmp.Xnl(k,i), i), '-', 'LineWidth', 1.2); hold on;
    plot(cmp.t(k), disp_unit(cmp.Xli(k,i), i), '--', 'LineWidth', 1.0);
    grid on; ylabel(sprintf('%s [%s]', NT{i}, UN{i}));
end
subplot(5, 1, 1); title('Open-loop response to a 2 deg elevator doublet');
legend('nonlinear', 'linearised', 'Location', 'northeast');
subplot(5, 1, 5); xlabel('t [s]');
save_fig(f, 'd_nonlinear_vs_linear');

%% (e) Eigenvalues, eigenvectors and stability
E = eig_analysis(A);
fprintf('\n(e) EIGENVALUES\n');
fprintf('    %-3s %10s %10s %9s %8s %8s  %s\n', ...
        'k', 'Re', 'Im', 'wn', 'zeta', 'T [s]', 'mode');
for k = 1:5
    Tk = 2*pi/abs(imag(E.lambda(k)));
    fprintf('    %-3d %10.5f %+10.5f %9.4f %8.4f %8.3f  %s\n', k, real(E.lambda(k)), ...
            imag(E.lambda(k)), E.wn(k), E.zeta(k), Tk, E.mode{k});
end
fprintf('    asymptotically stable = %d, marginally stable = %d\n', E.stable, E.marginal);
fprintf('    EIGENVECTORS, magnitude (phase in deg), unit norm\n');
fprintf('    %-6s', 'state');  fprintf('%20s', E.mode{:});  fprintf('\n');
for i = 1:5
    fprintf('    %-6s', NS{i});
    fprintf('%11.4f (%6.1f)', [abs(E.V(i,:)); rad2deg(angle(E.V(i,:)))]);
    fprintf('\n');
end

f = new_fig(660, 300);
subplot(1, 2, 1);
plot(real(E.lambda), imag(E.lambda), 'x', 'MarkerSize', 10, 'LineWidth', 1.5);
grid on; xline(0); yline(0);
xlabel('Re(\lambda) [1/s]'); ylabel('Im(\lambda) [rad/s]'); title('Open-loop poles');
subplot(1, 2, 2);
sel = abs(E.lambda) < 1;
plot(real(E.lambda(sel)), imag(E.lambda(sel)), 'x', 'MarkerSize', 10, 'LineWidth', 1.5);
grid on; xline(0); yline(0);
xlabel('Re(\lambda) [1/s]'); ylabel('Im(\lambda) [rad/s]');
title('Zoom: integrator and phugoid');
save_fig(f, 'e_poles');

%% (f) Transfer functions
tfc = tf_coeffs(xt, ut, P);
G   = tf_matrix(A, B, C, D);
fprintf('\n(f) TRANSFER FUNCTIONS\n');
fprintf('    theta/de = %.4f / (s^2 + %.4f s + %.4f)\n', ...
        tfc.a_theta3, tfc.a_theta1, tfc.a_theta2);
fprintf('    Va/dt    = %.4f / (s + %.4f)\n', tfc.a_V2, tfc.a_V1);
fprintf('    Va/theta = %.4f / (s + %.4f)\n', -tfc.a_V3, tfc.a_V1);
fprintf('    G(s) = C(sI-A)^-1 B, common denominator\n      %s\n', poly2str(G.den, 's'));
for i = 1:4
    for j = 1:2
        z = tzero(ss(A, B(:,j), C(i,:), 0));
        z(abs(z) < 1e-6) = 0;
        rhp = '';
        if any(real(z) > 1e-6), rhp = '  <-- RHP zero (non-minimum phase)'; end
        fprintf('    G_%s/%s num: %s\n', G.outputs{i}, G.inputs{j}, ...
                poly2str(G.num{i,j}, 's'));
        fprintf('        zeros: %s%s\n', mat2str(round(z.', 4)), rhp);
        G.zeros{i,j} = z;
    end
end

%% (g) State transition matrix
x0s = [1; 0; 0; deg2rad(2); 5];
u0s = [deg2rad(1); 0];
S = stm(A, B, x0s, u0s, (0:0.05:40)');
fprintf('\n(g) STATE TRANSITION MATRIX, Phi(t) = V exp(Lambda t) V^-1\n');
print_mat('Phi(1 s)', S.Phi(1));
fprintf('    ||Phi(0) - I||               = %.2e\n', norm(S.Phi(0) - eye(5)));
fprintf('    ||Phi(1.7) - Phi(0.5)Phi(1.2)|| = %.2e\n', ...
        norm(S.Phi(1.7) - S.Phi(0.5)*S.Phi(1.2)));
fprintf('    ||Phi(2.3) - expm(2.3 A)||   = %.2e\n', norm(S.Phi(2.3) - expm(2.3*A)));
fprintf('    Gamma(t) from expm([A B; 0 0] t) since A^-1 does not exist\n');

%% (h) Zero-input and zero-state responses
fprintf('\n(h) ZERO-INPUT AND ZERO-STATE RESPONSES\n');
fprintf('    x0 = [1 m/s, 0, 0, 2 deg, 5 m], constant de = 1 deg\n');
fprintf('    at t = 40 s: ||x_zi|| = %.4f, ||x_zs|| = %.4f\n', ...
        norm(S.x_zi(end,:)), norm(S.x_zs(end,:)));

f = new_fig(660, 560);
for i = 1:5
    subplot(5, 1, i);
    plot(S.t, disp_unit(S.x_zi(:,i), i), '-', 'LineWidth', 1.2); hold on;
    plot(S.t, disp_unit(S.x_zs(:,i), i), '--', 'LineWidth', 1.0);
    plot(S.t, disp_unit(S.x(:,i), i), ':', 'LineWidth', 1.4);
    grid on; ylabel(sprintf('%s [%s]', NT{i}, UN{i}));
end
subplot(5, 1, 1); title('Zero-input and zero-state decomposition');
legend('zero input', 'zero state', 'total', 'Location', 'northeast');
subplot(5, 1, 5); xlabel('t [s]');
save_fig(f, 'h_zero_input_zero_state');

%% (i) Canonical realisations (elevator input, altimeter output)
Kc = canonical_forms(A, B(:,1), C(4,:));
fprintf('\n(i) CANONICAL FORMS, input de, output h\n');
fprintf('    characteristic polynomial: %s\n', poly2str(Kc.charpoly, 's'));
snap = @(M) M.*(abs(M) > 1e-8*norm(M));     % hide round-off for display
print_mat('A_ccf', snap(Kc.ccf.A), '%11.4g');
print_mat('b_ccf''', snap(Kc.ccf.b).', '%11.4g');
print_mat('c_ccf', Kc.ccf.c, '%11.4g');
print_mat('T_ccf', Kc.ccf.T, '%11.4g');
print_mat('A_ocf', snap(Kc.ocf.A), '%11.4g');
print_mat('b_ocf''', Kc.ocf.b.', '%11.4g');
print_mat('c_ocf', snap(Kc.ocf.c), '%11.4g');
print_mat('T_ocf', Kc.ocf.T, '%11.4g');
print_mat('J (real modal form)', snap(Kc.jcf.Jr));
fprintf('    residuals: ccf %.1e, ocf %.1e, jordan %.1e\n', ...
        Kc.resid.ccf, Kc.resid.ocf, Kc.resid.jcf);

%% (j) Controllability and observability
St = ctrb_obsv(A, B, C);
fprintf('\n(j) CONTROLLABILITY AND OBSERVABILITY\n');
fprintf('    rank ctrb = %d, rank obsv = %d (n = %d)\n', ...
        St.rank_ctrb, St.rank_obsv, St.n);
fprintf('    controllability indices [%s], mu_c = %d\n', num2str(St.ctrb_index), St.mu_c);
fprintf('    observability indices   [%s], mu_o = %d\n', num2str(St.obsv_index), St.mu_o);
fprintf('    PBH test:\n');
for k = 1:5
    pk = St.pbh(k);
    fprintf('      lambda = %9.4f %+9.4fi   rank[A-lI B] = %d   rank[A-lI; C] = %d\n', ...
            real(pk.lambda), imag(pk.lambda), pk.rank_c, pk.rank_o);
end

%% (k) Partial controllability and observability
fprintf('\n(k) PARTIAL CONTROLLABILITY AND OBSERVABILITY\n');
for j = 1:2
    s = St.partial_in(j);
    fprintf('    input %-3s alone:  rank %d, smallest singular value %.3f\n', ...
            s.name, s.rank, s.sigma_min);
end
for i = 1:4
    s = St.partial_out(i);
    lost = '';
    if ~s.full
        [~, ib] = max(abs(s.unobs_dir));
        lost = ['  (loses ' NS{ib} ')'];
    end
    fprintf('    output %-6s alone: rank %d%s\n', s.name, s.rank, lost);
end
for k = 1:numel(St.subsets)
    fprintf('    outputs {%s}: rank %d\n', St.subsets(k).names, St.subsets(k).rank);
end

%% Design choices for (l)-(p)
% Regulator: phugoid and short period damped to zeta ~ 0.7, integrator moved
% to -0.5. Observer: twice as fast (the sweep in (o) justifies the factor).
pd_ctrl = [-0.5; -0.35+0.357i; -0.35-0.357i; -7.7+7.85i; -7.7-7.85i];
obs_scale = 2;
pd_obs = obs_scale*pd_ctrl;
pd_red = obs_scale*[-0.5; -0.7; -7.7+7.85i; -7.7-7.85i];
sigma  = [deg2rad(0.05); deg2rad(0.1); 0.2; 1.0];   % gyro, AHRS, pitot, baro
iy     = 4;                                         % altimeter
x0p    = [0.5; 0; 0; deg2rad(1); 2];                % perturbation for (l), (p)

%% (l) Full-state feedback
F = state_feedback(A, B(:,1), pd_ctrl);
fprintf('\n(l) FULL-STATE FEEDBACK, elevator\n');
fprintf('    desired poles: %s\n', mat2str(pd_ctrl.', 4));
fprintf('    K (pole placement) = [%s]\n', sprintf('%11.6f', F.K_place));
fprintf('    K (Ackermann)      = [%s]\n', sprintf('%11.6f', F.K_acker));
fprintf('    K (Lyapunov)       = [%s]\n', sprintf('%11.6f', F.K_lyap));
fprintf('    methods agree to %.2e; vs place %.2e, vs acker %.2e\n', F.agree, ...
        norm(F.K_place - place(A, B(:,1), pd_ctrl), inf), ...
        norm(F.K_acker - acker(A, B(:,1), pd_ctrl), inf));
fprintf('    Lyapunov certificate: P > 0 is %d, residual %.2e\n', ...
        F.P_posdef, F.lyap_resid);

% Simulation with the true state fed back
tl = (0:0.01:20)';
[~, ~, Xl] = initial(ss(F.Acl, zeros(5,1), eye(5), 0), x0p, tl);
Ul = -Xl*F.K_place.';
ts = 0;
for i = 1:5
    out = find(abs(Xl(:,i)) > 0.02*max(abs(Xl(:,i))), 1, 'last');
    ts = max(ts, tl(min(out + 1, numel(tl))));
end
fb_sim.t = tl;  fb_sim.X = Xl;  fb_sim.U = Ul;  fb_sim.ts = ts;
fb_sim.peak_de = max(abs(Ul));
fprintf('    closed loop from x0 = [0.5 m/s, 0, 0, 1 deg, 2 m]:\n');
fprintf('      2%% settling time (all states)   %.2f s\n', ts);
for i = find(x0p).'
    os = 100*max(-sign(x0p(i))*Xl(:,i))/abs(x0p(i));
    fprintf('      overshoot in %-6s              %.1f %%\n', NS{i}, max(os, 0));
    fb_sim.overshoot.(NS{i}) = max(os, 0);
end
fprintf('      peak elevator                   %.2f deg\n', rad2deg(fb_sim.peak_de));

f = new_fig(660, 640);
for i = 1:5
    subplot(6, 1, i);
    plot(tl, disp_unit(Xl(:,i), i), 'LineWidth', 1.2); grid on;
    ylabel(sprintf('%s [%s]', NT{i}, UN{i}));
end
subplot(6, 1, 1); title('Full-state feedback, true state, from a perturbed trim');
subplot(6, 1, 6);
plot(tl, rad2deg(Ul), 'LineWidth', 1.2); grid on;
ylabel('\delta_e [deg]'); xlabel('t [s]');
save_fig(f, 'l_state_feedback');

%% (m) Full-order observer
O = observer_design(A, B, C, pd_obs, pd_red, iy);
fprintf('\n(m) FULL-ORDER OBSERVER, poles = %g x regulator\n', obs_scale);
fprintf('    L (pole placement) = [%s]''\n', sprintf('%11.4f', O.L_place));
fprintf('    L (Ackermann)      = [%s]''\n', sprintf('%11.4f', O.L_acker));
fprintf('    L (Lyapunov)       = [%s]''\n', sprintf('%11.4f', O.L_lyap));
fprintf('    methods agree to %.2e, pole error %.2e\n', O.agree_siso, O.err_full);
fprintf('    four-sensor gain L_mimo (5x4), pole error %.2e\n', O.err_mimo);
print_mat('L_mimo', O.L_mimo);

% Noise-free estimation error, e' = (A - L c) e, observer started at zero
te = (0:0.01:10)';
Ls = {O.L_place, O.L_acker, O.L_lyap};
Ee = cell(1, 3);
for k = 1:3
    [~, ~, Ee{k}] = initial(ss(A - Ls{k}*O.c_exact, zeros(5,1), eye(5), 0), x0p, te);
end
f = new_fig(660, 560);
sty = {'-', '--', ':'};
for i = 1:5
    subplot(5, 1, i); hold on;
    for k = 1:3
        plot(te, disp_unit(Ee{k}(:,i), i), sty{k}, 'LineWidth', 1.4);
    end
    grid on; ylabel(sprintf('e_{%s} [%s]', NT{i}, UN{i}));
end
subplot(5, 1, 1); title('Full-order observer estimation error, noise free');
legend('pole placement', 'Ackermann', 'Lyapunov', 'Location', 'northeast');
subplot(5, 1, 5); xlabel('t [s]');
save_fig(f, 'm_observer_error');

%% (n) Reduced-order observer
fprintf('\n(n) REDUCED-ORDER OBSERVER, order %d, altimeter only\n', size(O.Ared, 1));
fprintf('    L = [%s]'', pole error %.2e\n', sprintf('%11.4f', O.L_red), O.err_red);
fprintf('    the altimeter is the only single sensor giving observability (k)\n');

%% (o) Observer performance with and without noise
K = F.K_place;
cfgs = {'mimo', 'full', 'reduced'};
lbl  = {'full order, 4 sensors', 'full order, altimeter', 'reduced order'};
fprintf('\n(o) OBSERVERS WITH AND WITHOUT NOISE\n');
fprintf(['    noise sigma: gyro %.2f deg/s, AHRS %.2f deg, pitot %.2f m/s, ' ...
         'baro %.2f m\n'], ...
        rad2deg(sigma(1)), rad2deg(sigma(2)), sigma(3), sigma(4));
fprintf('    %-22s %13s %13s %14s\n', ...
        'observer', 'rms|e| clean', 'rms|e| noisy', 'rms de [deg]');
for c = 1:3
    cl.clean.(cfgs{c}) = cl_sim(A, B, C, K, O, 'obs', cfgs{c}, 'T', 30);
    cl.noisy.(cfgs{c}) = cl_sim(A, B, C, K, O, 'obs', cfgs{c}, 'T', 30, 'sigma', sigma);
    rc = cl.clean.(cfgs{c});  rn = cl.noisy.(cfgs{c});
    fprintf('    %-22s %13.3e %13.3e %14.2f\n', lbl{c}, norm(rc.rms_err_ss), ...
            norm(rn.rms_err_ss), rad2deg(rn.rms_u_ss));
end

% Observer bandwidth sweep
cl.sweep = struct('scale', {}, 'mode', {}, 'rms_err', {}, 'rms_u_deg', {});
fprintf('    bandwidth sweep, rms de [deg]:\n');
fprintf('      %-22s%8s%8s%8s%8s\n', '', '2x', '3x', '5x', '10x');
for c = 1:3
    fprintf('      %-22s', lbl{c});
    for s = [2 3 5 10]
        Os = observer_design(A, B, C, s*pd_ctrl, s*pd_red/obs_scale, iy);
        r = cl_sim(A, B, C, K, Os, 'obs', cfgs{c}, 'T', 30, 'sigma', sigma);
        cl.sweep(end+1) = struct('scale', s, 'mode', cfgs{c}, ...
            'rms_err', norm(r.rms_err_ss), 'rms_u_deg', rad2deg(r.rms_u_ss));
        fprintf('%8.1f', rad2deg(r.rms_u_ss));
    end
    fprintf('\n');
end

f = new_fig(700, 460);
subplot(2, 1, 1); hold on;
for c = 1:3
    r = cl.noisy.(cfgs{c});
    plot(r.t(1:10:end), vecnorm(r.E(1:10:end,:), 2, 2), 'LineWidth', 1.1);
end
grid on; set(gca, 'YScale', 'log');
ylabel('||x - x_{hat}|| [-]'); xlabel('t [s]');
title('Estimation error with measurement noise'); legend(lbl, 'Location', 'northeast');
subplot(2, 1, 2);
M = reshape([cl.sweep.rms_u_deg], 4, 3);
semilogy([2 3 5 10], M, 'o-', 'LineWidth', 1.2); grid on;
xlabel('observer bandwidth / regulator bandwidth [-]'); ylabel('rms \delta_e [deg]');
title('Control activity against observer bandwidth');
legend(lbl, 'Location', 'northwest');
save_fig(f, 'o_noise');

%% (p) Combined controller and observer
fprintf('\n(p) COMBINED CONTROLLER AND OBSERVER, x0 = [0.5 m/s, 0, 0, 1 deg, 2 m]\n');
for c = 1:3
    cl.comb.(cfgs{c}) = cl_sim(A, B, C, K, O, 'obs', cfgs{c}, 'T', 30, 'x0', x0p);
    r = cl.comb.(cfgs{c});
    fprintf('    %-22s final ||x|| = %.3e, peak de = %6.2f deg\n', lbl{c}, ...
            norm(r.X(end,:)), rad2deg(r.peak_u));
end
cl.separation_err = cl.comb.full.separation_err;
fprintf('    separation principle: spectrum error %.2e\n', cl.separation_err);
fprintf('    regulator poles %s\n', mat2str(cl.comb.full.eig_reg.', 4));
fprintf('    observer poles  %s\n', mat2str(cl.comb.full.eig_obs.', 4));

% Same controller on the nonlinear aircraft, elevator limited to +/-25 deg
cl.nonlinear = cl_sim(A, B, C, K, O, 'obs', 'mimo', 'T', 30, 'x0', x0p, ...
                      'plant', 'nonlinear', 'P', P, 'xt', xt, 'ut', ut, ...
                      'demax', deg2rad(25));
fprintf(['    nonlinear plant, |de| <= 25 deg: final ||x - x*|| = %.3e, ' ...
         'peak de = %.2f deg\n'], ...
        norm(cl.nonlinear.X(end,:)), rad2deg(max(abs(ut(1) + cl.nonlinear.U(:,1)))));

f = new_fig(700, 560);
for i = 1:5
    subplot(5, 1, i); hold on;
    for c = 1:3
        r = cl.comb.(cfgs{c});
        plot(r.t(1:10:end), disp_unit(r.X(1:10:end,i), i), 'LineWidth', 1.1);
    end
    grid on; ylabel(sprintf('%s [%s]', NT{i}, UN{i}));
end
subplot(5, 1, 1); title('Observer-based regulation, noise free');
legend(lbl, 'Location', 'northeast');
subplot(5, 1, 5); xlabel('t [s]');
save_fig(f, 'p_closed_loop');

r = cl.nonlinear;
f = new_fig(660, 420);
subplot(2, 1, 1);
plot(r.t, r.X(:,1), r.t, r.X(:,5), 'LineWidth', 1.2); grid on;
ylabel('perturbation [m/s], [m]'); legend('u - u^*', 'h - h^*');
title('Observer-based controller on the nonlinear aircraft');
subplot(2, 1, 2);
plot(r.t, rad2deg(ut(1) + r.U(:,1)), 'LineWidth', 1.2); grid on;
yline(-25, '--'); yline(25, '--');
ylim([-30 30]);                         % keep the +/-25 deg limit lines in view
ylabel('\delta_e [deg]'); xlabel('t [s]'); legend('elevator', 'limit');
save_fig(f, 'p_nonlinear');

%% Save results and verify
R = struct('P', P, 'xt', xt, 'ut', ut, 'info', info, 'equil', eq, ...
           'A', A, 'B', B, 'C', C, 'D', D, 'cmp', cmp, 'eig', E, 'tf', tfc, ...
           'tfm', G, 'stm', S, 'canon', Kc, 'struct', St, 'fb', F, ...
           'fb_sim', fb_sim, 'obs', O, 'cl', cl);
R.design = struct('pd_ctrl', pd_ctrl, 'obs_scale', obs_scale, 'pd_obs', pd_obs, ...
                  'pd_red', pd_red, 'sigma', sigma, 'iy', iy, 'x0p', x0p);
R.stm = rmfield(R.stm, {'Phi', 'Gamma'});      % function handles don't save well
R.stm.Phi1 = S.Phi(1);
save(fullfile(root, 'results', 'results.mat'), 'R');

check_results(R, S);
diary off;
fprintf('\nDone. Figures in figures/, results in results/.\n');

%% Local functions
function v = disp_unit(v, i)
% Pitch rate and pitch angle are shown in degrees
if i == 3 || i == 4
    v = rad2deg(v);
end
end
