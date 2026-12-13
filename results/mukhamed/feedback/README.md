# Sampled feedback and predictive control

## Reproduction
From the repository root, with the previous uncertainty experiment installed:

```bash
pip install numpy scipy numba matplotlib
python scripts/mukhamed_feedback.py
```

This script imports the existing ground-frame dynamics, scenario sampler and original hill profile from `mukhamed_uncertainty.py`. It does not modify previous experiments. The code uses a Matplotlib-compatible boxplot call without the removed `labels` argument. All distances are horizontal landing coordinates X, not official hill-distance measurements.

## Methods
- Initial state: original state at 0.4 s after take-off; theta=7 deg, lambda=25 deg. The new controllers have a hard 5 deg/s actuator rate bound and use linear angle ramps between decisions. The free12 comparator does not obey that bound. The previous tail nodes are copied from the user's reproduced result to eight decimal places (rounding gives a negligible 1.7e-8 deg/s excess in the analytical bound).
- Sampled-tail comparator: track the previous robust reference at 0.2 s intervals, without feedback. P and PID controllers add a correction proportional to measured angle-of-attack error relative to the nominal tail trajectory and measured wind. PID also uses an integral clipped to +/-15 degree-seconds and a backward difference derivative. The command tracks the corrected next reference, limited to [0,40] degrees and +/-5 deg/s. Lambda is fixed.
- P/PID gains: differential evolution, popsize 5, maxiter 8, no polish; 32 training scenarios, seed 20261214; objective is half mean paired gain plus half mean gain of worst seven scenarios (ceil(20% of 32)). Gain bounds: Kp [-2,2], Kw [-3,3], Ki [-1,1], Kd [-0.5,0.5]. Finite budget, no global-optimality claim.
- MPC: one-move discrete receding-horizon controller (0.4 s decisions). Evaluate tracking command and rates -5,-2.5,0,2.5,5 deg/s, clipped to angle bounds; forecast remaining flight with nominal plant, constant measured wind and subsequent reference tracking. Predictive RK4 step 0.08 s. Apply only the first move; fall back to reference tracking if all forecasts invalid. This is not a full sequence-optimized nonlinear MPC. Actual RK4 simulation uses 0.01 s for main test, landing event bisection. The controller does not observe the true uncertain parameters or future gusts.
- Independent test: 1000 scenarios from same distributions as uncertainty study, seed 20261215. Same scenario for every policy; comparisons are paired. Invalid simulations counted separately, not silently imputed. Worst-tail metric averages smallest ceil(20% of paired gains). All main-test simulations valid.
- Sensor stress: 100 independent scenarios, seed 20261217, Gaussian pitch/wind observation noise SD 0.5 deg and 0.3 m/s, seed 20261216; delay 0.4 s; same noise arrays across methods. MPC extrapolates delayed state with recorded actuator commands and constant last measured wind, using nominal dynamics; P/PID use delayed error. Initial observation at t=0 assumed available. Other state channels and actuator angle are exact apart from delay. Stress RK4 step 0.02 s.
- Gust stress: nominal plant, zero mean wind, 16 equally spaced phases per amplitude 0,1,2,3,4 m/s, period 2.5 s. These are hypothetical stress tests, not measured winds. Nominal no-gust cases are duplicates across phase.

## Findings
MPC yields mean paired gain 2.0099 m, worst-20% mean 1.4057 m and minimum 0.8948 m on the main test. P feedback yields 1.9873 m, PID 1.9493 m, prior tail 1.5943 m. All three feedback policies beat the baseline in all 1000 scenarios. MPC's nominal X is 153.1413 m, below the unrestricted 12-node record of 153.2321 m. Under combined sensor noise and 0.4 s delay, MPC improves all 100 stress cases (minimum 0.3729 m); P and PID improve 97 and 98 cases respectively. At gust amplitude 4 m/s, minimum paired gains are 1.1746 m (P), 1.1838 m (PID), 0.7208 m (MPC), 0.4672 m (prior tail), -0.3155 m (free12). No claim of guaranteed robustness outside sampled cases. Three-scenario step refinement compares 0.02,0.01,0.005 s actual RK4; max absolute difference between last two is 2.76e-8 m, not a bound on model error or predictor discretization.

## Limitations
Reference, gains, rate limit, decision intervals, noise, and forecast grid are experimental design choices, not validated athlete capabilities. The original hill and aerodynamic extrapolation limitations remain. The model omits full body/actuator dynamics, sensor estimation and landing safety constraints. MPC assumes all state channels accessible (with specified noise/delay); no real-time hardware or physical validation. Its update interval differs from P/PID. Small training population and finite optimization budget, no proof of optimality. Independent test distribution is synthetic; 100% sample success is not a physical or universal guarantee. Do not equate horizontal X with measured competition distance.

## Outputs
`controller_parameters.csv` (gains), `summary.csv` (main metrics), `test.csv` (all paired scenarios), `sensor_stress.csv`, `gust_stress.csv`, `step_check.csv`, `example_trace.csv`, and three PNG plots. The test/summary numbers use a new seed, so earlier studies' sample means need not match.
