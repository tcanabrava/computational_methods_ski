# Uncertainty, gusts and robust posture control

## Reproduction
From the original repository root: `pip install numpy scipy numba matplotlib` and `python scripts/mukhamed_uncertainty.py`. The script is standalone relative to the original repository; previous policies are embedded at full precision. It does not modify existing model files or results. The output metric throughout is horizontal landing coordinate X, not official scored jump distance.

## Model
The original hill, initial ground velocity at 0.4 s after take-off, and Seo polynomial coefficients are retained. For time-dependent spatially uniform horizontal wind W(t)=W0+A sin(2*pi*t/T+phase), integrate ground velocity components vx, vy instead of air-relative polar velocity. With u=vx-W(t), U=hypot(u,vy), beta=atan2(vy,u), alpha=phi-beta-theta, the equations are X'=vx, Y'=vy, vx'=(-D*u-L*vy)/(m*U), vy'=(-D*vy+L*u)/(m*U)-g, phi'=omega, omega'=M/I. D, L and M are the original aerodynamic force/moment multiplied by independent scenario factors. No extra inertial wind term is needed in ground coordinates. Simulation time starts 0.4 s after take-off. Angle envelope alpha 0–50, theta 0–40, lambda 0–25 degrees is enforced at RK4 stages; invalid runs are reported as NaN. The measured air-speed range is still exceeded. RK4 with landing bisection is retained. Constant-wind baseline checks at -3, 0, +3 m/s agree with the original solver within 6e-11 m at h=0.005 s.

## E. One-at-a-time sensitivity
Vary mass, density, and each aerodynamic multiplier by +/-5%, and inertia by +/-10%, one at a time, at zero wind. Compare baseline, calm rate-5 policy and previous free 12-node policy. All optimized gains remain positive. For the calm rate-5 policy, lift multiplier changes X from 148.726 to 157.488 m; mass from 155.818 to 150.412 m; density from 150.233 to 155.694 m. These are assumed perturbation ranges, not measured error estimates or independent evidence about real athletes. The factors multiply whole forces, not individual polynomial coefficients.

## F/G. Monte Carlo and robust optimization
Generate independent uniform samples for mass [57,63] kg, density [1.14,1.26] kg/m3, inertia [9,11] kg m2, D/L/M factors each [0.95,1.05], mean wind [-3,3] m/s, gust amplitude [0,2] m/s, period [1.5,4] s, phase [0,2*pi]. Training: 32 samples (seed 20261212); test: 1000 independent samples (seed 20261213), not used by optimizer. All policies are evaluated on identical scenarios. The scenario distribution is synthetic, not a meteorological or athlete population model.

Use eight nodes per angle, equally spaced over 4.5 s of simulation, cubic smoothstep interpolation, then constant terminal pose. Fix initial theta=7, lambda=25 and cap both angle rates at 5 deg/s. With this interpolation the constraint on adjacent nodes is 5*(4.5/7)/1.5 degrees. Optimize both angle schedules with local SLSQP (two warm starts, h=0.04 s). Mean objective maximizes mean paired gain over the matching baseline. Tail objective maximizes the mean of the lowest ceil(0.2*N) training gains (7 of 32). This is an empirical lower-tail criterion, not a guaranteed worst-case bound. Both fits converged and retained lambda=25 degrees throughout. Evaluation at h=0.01 s. The previous free12 policy is an unconstrained comparator with different initial theta and is not rate-matched.

All 6000 held-out runs were valid. Mean gains in m: calm rate5 1.696154; previous robust rate5 1.699419; free12 1.910980; new mean rate5 1.699435; new tail rate5 1.587516. The tail policy improved all 1000 scenarios, minimum gain 0.133642 m, compared with -0.315900 m for calm rate5. Worst 20% mean gain is 1.160205 m vs 0.961472 m for calm rate5. The mean policy offers effectively no extra mean gain relative to prior robust rate5. This is a trade-off, not a new nominal distance record. No statistical guarantee or global optimum is claimed. Summary statistics are paired over valid baseline/policy cases, with invalid counts reported; no invalid cases occurred in this experiment.

## H. Gust phase scan
At nominal parameters and zero mean wind, use amplitudes 0,1,2,3 m/s, period 2.5 s, and 12 equally spaced phases. At amplitude 3, minimum paired gains are 0.284 m (free12), 0.601 m (calm rate5), and 0.773 m (tail rate5). This is a deterministic stress test, not a measured gust record. Zero-amplitude phase repetitions are identical.

## Numerical checks and limitations
For all six policies at nominal conditions and first two test scenarios, recompute at h=0.02,0.01,0.005 s and compare with independent original Python aerodynamic force evaluation plus original RK4/event solver in ground coordinates. Largest h=0.01 to 0.005 discrepancy 5.37e-7 m; largest Python vs accelerated solver difference 1.42e-13 m at h=0.005. This is a numerical verification, not physical validation. Geometry remains approximate, constants unverified, aerodynamics quasi-static and extrapolated in speed, no biomechanics or landing safety constraints, wind sinusoidal and spatially uniform. Policies are open-loop, not feedback controls. Test sample size and uncertainty ranges were chosen for exploratory investigation. Further work should verify model constants and hill profile against measurements and test broader uncertainty/feedback/landing constraints.

## Outputs
- sensitivity.csv: one-factor results and paired gains.
- training.csv and test.csv: all inputs and policy distances, with separate seeds.
- summary.csv: paired test statistics, invalid counts, nominal X.
- gust_scan.csv: deterministic phase tests.
- control_nodes.csv: exact angle knots and simulation/physical times.
- constant_wind_check.csv and step_check.csv: numerical validation.
- sensitivity.png, gain_distribution.png, gust_phase.png, controls.png: figures.
