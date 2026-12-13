# Adaptive hybrid wind prediction for one-move MPC

## Reproduction
From the repository root, with the previous stage scripts installed, run `python scripts/mukhamed_hybrid.py` (NumPy, SciPy, Numba, Matplotlib). Default: 100 independent synthetic scenarios per family. `--n 200` increases the sample size and overwrites this stage's outputs. The fixed seeds in the script reproduce the scenarios. No previous results are overwritten.

## Method
Compare persistence (constant), harmonic and mean-reverting predictors with hard selection and a soft ensemble. At each 0.4 s decision, score forecasts made 0.4, 0.8 and 1.6 s earlier against the current measured wind. Average the available squared errors, update each error score as 0.7 times its old value plus 0.3 times the new error. Hard selection chooses the minimum score (ties favour constant); soft selection uses normalized exp(-score / 1.0), with temperature in (m/s)^2. The resulting forecast is used for the same one-move MPC search as the previous experiments. Only past and current observations enter decisions; actual future wind in the trace is diagnostic only. The oracle is a noncausal reference, not a practical controller or a guaranteed global upper bound. The actual solver uses RK4 with step 0.01 s, the rate limit is 5 deg/s and ski opening is 25 degrees.

Four families: OU, pulse, shift (same distributions as the turbulence stage, new seeds), and sinusoidal wind with amplitude 0.5–4 m/s, period 1.5–4 s, random phase. The physical parameters are sampled using the previous uncertainty model. No controller tuning on this sample was performed. There are 400 scenarios x 10 strategies, plus noise tests on the first 30 scenarios per family, and eight step-size checks. Forecast RMSE is computed on fixed wind-only times 2.4–4.0 s, even if a simulated flight has already ended.

## Results
On the 394 scenarios valid for all ten strategies, mean paired gains over baseline (m): constant 2.017333; harmonic 2.021586; mean-reverting 2.021876; hard switching 2.032814; soft hybrid 2.040178; oracle 2.178809. Soft hybrid improves upon constant by 0.022844 m (paired standard error 0.004053 m). It is not the best strategy in every family. Soft hybrid has 1 invalid simulation, and 396 improvements among 396 paired valid cases; 3 baseline scenarios are invalid. Mean-reverting and P/PID have no invalid simulations. Invalid means no finite in-domain landing was returned, not an actual fall. Common-case averages may be affected by selection. The largest observed difference between 0.01 and 0.005 s for the two new strategies over the eight step checks is 1.62e-7 m. The single-step MPC and synthetic longitudinal winds are not physically validated; gains are horizontal landing coordinates, not official ski-jump distances. No real-world generalization is claimed.

## Outputs
- `summary.csv`: per-family counts, paired improvements, common-case gains, paired delta vs constant and its standard error, rate and fallback count.
- `test.csv`: landing coordinates by family and scenario ID (`NaN` for invalid).
- `forecast_rmse.csv`: wind-only forecasts at three horizons, with and without noise.
- `noise_summary.csv`: results on the same first 30 cases per family, with 0 and 0.3 m/s measurement noise.
- `step_check.csv`: 8 integration step comparisons.
- `example_weights.csv`: first case per family, observed wind, angle, rate, predictor weights and diagnostic forecast/actual wind.
- PNG figures: mean gains, RMSE and example weight trajectories.
