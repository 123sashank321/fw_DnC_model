# Longitudinal dynamics and control of a fixed-wing UAV

AE695 State Space Methods for Flight Vehicles, IIT Bombay. **Group 1:**
Dhipauk Selvakumar (26M0025), Sashank Erukala (26M0028),
Rukmini Beeraka (26D0004).

The longitudinal plane of the Aerosonde UAV, carried through parts (a)–(p) of the
project brief: modelling, equilibria, linearisation, open-loop analysis,
transfer functions, state transition matrix, canonical forms,
controllability/observability, state feedback, full- and reduced-order
observers, a noise study and the combined controller–observer.

## How to run

```matlab
main
```

That is the only file to run. It prints every result part by part, saves
figures to `figures/` (PNG, 300 dpi), saves all results to
`results/results.mat` with a copy of the console output in
`results/main_log.txt`, and finishes with 50 verification checks. Runtime is
under a minute.

**Requirements:** MATLAB R2023b or later, Control System Toolbox.

## System

```
x = [u  w  q  theta  h]'     body velocities, pitch rate, pitch angle, altitude
u = [de  dt]'                elevator, throttle
y = [q  theta  Va  h]'       rate gyro, AHRS, pitot tube, barometric altimeter
```

Lateral states are held at zero. Parameters are the Aerosonde set from Beard &
McLain, *Small Unmanned Aircraft*, Appendix E (Python drag values; see
`params/aerosonde_params.m`), trimmed in level flight at 25 m/s.

## Files

| File | Part | Purpose |
|---|---|---|
| `main.m` | all | Master script, one `%%` section per part |
| `params/aerosonde_params.m` | – | Aircraft parameters |
| `model/f_lon.m` | (a) | Nonlinear equations of motion and thrust |
| `model/lon_output.m` | (a) | Measurement equation y = h(x,u) |
| `model/trim_lon.m` | (b) | Equilibrium by two scalar root-finds |
| `model/linearize_lon.m` | (c) | Jacobians A, B, C, D by finite differences |
| `analysis/compare_lin_nl.m` | (d) | Nonlinear vs linearised doublet response |
| `analysis/eig_analysis.m` | (e) | Eigenvalues, eigenvectors, stability |
| `analysis/tf_coeffs.m` | (f) | Classical transfer-function coefficients |
| `analysis/tf_matrix.m` | (f) | Transfer matrix (Leverrier–Faddeev) |
| `analysis/stm.m` | (g)(h) | State transition matrix, zero-input/zero-state |
| `analysis/canonical_forms.m` | (i) | Controllable, observable, Jordan forms |
| `analysis/ctrb_obsv.m` | (j)(k) | Ranks, PBH, indices, partial cases |
| `design/state_feedback.m` | (l) | Pole placement, Ackermann, Lyapunov |
| `design/observer_design.m` | (m)(n) | Full-order and reduced-order observers |
| `design/cl_sim.m` | (o)(p) | Observer-based closed loop, noise, saturation |
| `tests/check_results.m` | – | Verification checks, run by `main` |
| `utils/` | – | RK4 step, figure and printing helpers |

Pole placement, Ackermann's formula and the Sylvester/Lyapunov method are
implemented directly, since the brief asks for the methods; MATLAB's `place`
and `acker` are used only as a cross-check.

## Key results

| Quantity | Value |
|---|---|
| Trim at 25 m/s | α = 2.85°, δe = −7.10°, δt = 0.773 |
| Open-loop poles | 0, −0.143 ± 0.478i (phugoid), −4.895 ± 9.870i (short period) |
| Stability | marginally stable: altitude is an integrator |
| Controllability / observability indices | [3 2], [2 1 1 1] |
| Observable from one sensor | altimeter only |
| Right-half-plane zero, h/δe | +40.0 rad/s (non-minimum phase) |
| rms elevator under noise | 3.6° (4 sensors), 18.4° (altimeter), 282.6° (reduced order) |
