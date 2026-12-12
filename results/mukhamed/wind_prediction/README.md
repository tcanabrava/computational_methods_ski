# Wind prediction in sampled predictive control

## Reproduction
From repository root, after installing the preceding uncertainty and feedback experiments:

```bash
pip install numpy scipy numba matplotlib
python scripts/mukhamed_wind.py
```

This script imports the prior model and controller helpers; it leaves earlier scripts and outputs unchanged. All distances refer to horizontal landing coordinate X, not competition hill distance. Simulation time starts 0.4 s after take-off. Negative mean wind is headwind.

## Design
The plant is identical to the previous feedback study: ground-frame velocity components, wind W(t)=W0+A sin(2*pi*t/T+phi), nominal initial state, original hill, lambda=25 deg for the controlled strategies. Actual RK4 step 0.01 s, landing located by bisection. The three MPC variants use identical candidate first rates (reference tracking, -5,-2.5,0,2.5,5 deg/s), 0.4 s decision interval, [0,40] deg angle bound, rate limit 5 deg/s, prediction RK4 step 0.08 s and reference tracking for remaining forecast. Plant parameters in forecasts are nominal. Only the wind forecast changes. The previous P/PID controllers use their original gains and 0.2 s update interval; the previous tail reference is also included. These MPC variants optimize a single move, not the full future control sequence.

- Constant: hold last measured wind until landing, matching prior MPC without state measurement noise or delay.
- Harmonic: fit c+a*sin(2*pi*t/T)+b*cos(2*pi*t/T) on up to 12 past/current wind measurements at 0.4 s intervals. Grid 51 periods from 1.5 to 4 s; minimize squared residuals + 0.02*(a^2+b^2). Reject abs(c)>5 m/s or amplitude>5 m/s. Constant forecast for first four samples, blend fitted forecast with persistence at weights 1/3, 2/3 and 1 from sample five onward; fall back to persistence if no fit admissible. Fixed design choices, no tuning against reported test outcomes. Uses no future observations.
- Oracle wind: true future W(t) known, but uncertain plant parameters remain hidden. Diagnostic only; not a realizable controller or a mathematical upper bound on distance.

Main sample: same 1000 scenarios as previous feedback study (seed 20261215) for exact paired comparability, not a fresh validation set. Same uniform independent parameter distributions as uncertainty study; mean wind [-3,3] m/s, A [0,2] m/s, T [1.5,4] s. Gust stress: nominal physical parameters, mean wind zero, amplitudes 0,1,2,3,4 m/s, periods 1.5,2.5,4 s, 16 equally spaced phases per combination (240 evaluations per strategy, zero-amplitude repeats). Noise: 100 independent scenarios seed 20261217, common Gaussian wind measurement errors seed 20261222, SD 0,0.3,0.6 m/s. Only MPC variants compared under noise; all other observed state channels exact, no delay. Oracle unaffected by wind measurement noise. Forecast RMSE assessed independently of flight duration, at fixed issue times 0..2.0 s (early) and 2.4..4.4 s (late), horizons 0.4,0.8,1.6 s. Future wind can be evaluated even past landing in this synthetic diagnostic.

## Results
On the main sample, all 7000 simulations valid. Constant MPC reproduced exactly (mean paired gain 2.009923 m); harmonic MPC 2.028738 m (+0.018814 m vs constant); oracle 2.060513 m. Harmonic improves over constant on 546/1000, is worse on 239, unchanged within 1e-8 m on 215. All three MPC methods beat baseline on all 1000. Worst-20% mean gain: constant 1.405711 m, harmonic 1.421466 m, oracle 1.464349 m. Main mean X for harmonic 153.090111 m; nominal no-wind X unchanged at 153.141292 m.

For A=4 m/s, T=2.5 s, harmonic improves mean gain from 2.465297 to 2.644758 m, minimum gain from 0.720814 to 0.947192 m, still below PID (mean 2.944177, min 1.183803 m). At T=1.5 s, A=4, constant MPC invalid on 2/16, harmonic 1/16, oracle and PID 0/16, tail 8/16. Harmonic valid-case minimum -0.059607 m, constant -1.014805 m; do not treat invalid runs as successes. At T=4 s, A=4, harmonic mean gain 1.964380 m vs constant 1.871316 m. Valid-case statistics use finite pairs; mean_delta_vs_constant_MPC_m uses cases valid for both MPC constant and the named comparator, which can differ from the baseline-paired samples. No imputation for invalid trajectories.

Main late 0.8 s prediction RMSE drops from 1.330561 to 0.053882 m/s. At noise SD 0.6 m/s, late 0.8 s RMSE 1.506228 vs 0.638852 m/s, and mean paired gains 2.020395 vs 2.042312 m. All 100 MPC cases valid and positive vs baseline at each noise level. Three-scenario step refinement: max abs difference h=0.01 vs 0.005 s 2.03e-8 m for MPC variants; not a global numerical error bound.

## Limitations
The synthetic plant generates exactly the sinusoidal wind family used by the predictor, so forecast accuracy is optimistic. Early measurements are insufficient to identify the wind and late accuracy cannot correct past actions. Reuse of the prior test set supports paired comparisons but does not establish independent generalization. No measured gusts, turbulence, spatial wind gradients, wind-estimation sensor dynamics, or physical validation. Nominal model and hill limitations unchanged; strong gusts can leave the model's valid aerodynamic domain. Oracle is privileged-information diagnostic, not feasible or guaranteed superior in every case. No safety claims. The study does not optimize the full action sequence, and the rate limit is an assumed experimental constraint.

## Files
`summary.csv`, `test.csv`, `gust_summary.csv`, `gust_cases.csv`, `noise_summary.csv`, `forecast_rmse.csv`, `step_check.csv`, `example_trace.csv`, plus four PNG figures. All summary gains are relative to the baseline on the same scenario, except the explicitly labeled comparison with constant MPC.
