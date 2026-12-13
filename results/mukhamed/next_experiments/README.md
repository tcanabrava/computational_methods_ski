# Follow-up experiments: control resolution, rate limits, wind adaptation and hill sensitivity

## Reproduction
From the repository root run:

```bash
pip install numpy scipy numba matplotlib
python scripts/mukhamed_next.py
```

This is a standalone addition to the original repository. It does not depend on the previous extension script. The earlier four-node solution is embedded at full precision as a warm start and reference. No existing notebook, coefficient table, model or result is modified. Output is written to `results/mukhamed/next_experiments/`.

## Method
The objective is the horizontal landing coordinate X, not the measured distance along the hill. The original six-state model, initial conditions at 0.4 s after take-off, aerodynamic coefficients, angular limits (alpha 0–50°, theta 0–40°, lambda 0–25°), and model parameters are unchanged. Candidates with invalid angle domains at any integration stage are rejected. Each control is represented by N equally spaced knots over simulation time [0, 4.5] s, smoothstep interpolation between knots, and a constant value thereafter. These knot grids are not nested; an increase in N is not a theoretical guarantee of improved results.

The search uses L-BFGS-B for the angle bounds and SLSQP for the additional linear rate constraints. Local optimization is initialized from resampled previous solutions and the constant baseline (and, for wind, also the common-policy solution). The compiled RK4 search uses h=0.04 s. All tabulated distances are independently recomputed using the original aerodynamic API and `make_plots.simulate` at h=0.005 s. The fast solver and reference solver agree within 1e-6 m for reported evaluations. Across all listed convergence cases, the maximum difference between h=0.01 and 0.005 s is 7.50e-8 m. This validates the discretization in the current model, not physical accuracy. Local searches do not establish global optimality.

For smoothstep, the maximum absolute derivative within a knot interval is exactly 1.5 times the absolute angle change divided by the knot spacing. Rate caps are enforced for both controls throughout each interval. The rate-limited experiments additionally anchor theta(0)=7° and lambda(0)=25°. The caps of 3, 5, 8 and 12°/s are hypothetical sensitivity parameters, not measured biomechanical limits.

## A. Control resolution
| Knots per angle | X (m) | Gain from original baseline (m) |
|---:|---:|---:|
| 4 | 152.997697 | 1.732834 |
| 6 | 153.027796 | 1.762934 |
| 8 | 153.210977 | 1.946115 |
| 12 | 153.232105 | 1.967243 |

The 12-knot result improves the previous 4-knot strategy by 0.234409 m. The incremental improvement from 8 to 12 knots is only 0.021128 m. Every solution retained lambda=25° at all knots. The maximum theta rate for the 12-knot strategy is 11.88°/s; this is not a rate-constrained result.

## B. Rate limits
| Rate cap (deg/s) | X (m) | Gain (m) |
|---:|---:|---:|
| 3 | 152.497083 | 1.232221 |
| 5 | 152.981711 | 1.716849 |
| 8 | 153.201960 | 1.937097 |
| 12 | 153.210976 | 1.946114 |

At 8°/s, the strategy retains 98.47% of the gain achieved by the best unconstrained 12-knot solution, while preserving the original initial posture. The 8-knot rate-capped solution is a useful candidate for further validation, not a proven feasible human motion. No acceleration or additional posture dynamics constraints are imposed.

## C. Wind adaptation
With eight knots, the original initial posture and a 5°/s rate cap, compare (1) a calm-optimized control, (2) one common control maximizing the equal-weight mean over W=-3,-1,0,1,3 m/s, and (3) separate controls optimized for each known constant wind. The mean X is 152.748749, 152.750988 and 152.956929 m, respectively, compared with 151.075439 m for the corresponding constant-posture baseline. The common policy increases the sample mean by only 0.002239 m relative to the calm policy; it is not a worst-case optimization or an out-of-sample validation. Wind-specific adaptation increases X by 0.687407 m over the calm-optimized policy at W=+3 m/s. All wind-specific controls retain lambda=25°. Wind is known in advance and constant, so this is open-loop adaptation rather than real-time feedback or a gust model. The equal-weight mean is a scenario statistic, not a weather probability estimate.

## D. Hill profile sensitivity
The existing approximate profile has slope-angle nodes X=[0,35,98,118,150] m and angles [25,37,37,30,0] degrees. Replace only the last angle by 0,5,10,15 degrees; as in the original implementation, the terminal angle is held constant beyond X=150 m. Integrate the slope to generate each profile. Evaluate the original baseline, previous four-knot solution, best 12-knot solution, and 5°/s constrained control without reoptimization. The 12-knot gain relative to each matching baseline increases from 1.967 to 3.573 m. Absolute X changes from 153.232 to 164.108 m, a much larger effect than the control refinement. These profiles are hypothetical, not measured Okurayama geometries. Do not compare distances across different profiles as performance improvements. Both X and the model's along-hill arc length are recorded in the CSV; the latter is not verified against official scoring conventions.

## Limitations and next steps
The aerodynamic speed range of 20–25 m/s is exceeded in the original model and these experiments. Mass, inertia, density and hill geometry remain unverified. The pitching model treats variable posture quasi-statically. All numerical results are conditional on these assumptions. Next, verify the hill geometry and model constants against the paper, and test sensitivity to mass, inertia, density and aerodynamic coefficients, before attempting more elaborate optimal control. The original paper's improvement has not been reproduced simply by increasing the model's landing coordinate.

## Files
- `resolution.csv`, `rate_limits.csv`, `wind.csv`, `hill_sensitivity.csv`: experimental results.
- `control_nodes.csv`: full precision control schedules, including both simulation time and time after take-off.
- `step_check.csv`: RK4 convergence for each fitted strategy at its design wind (for the common policy, W=0).
- `resolution.png`, `rate_limits.png`, `controls.png`, `wind.png`, `hill_sensitivity.png`: plots.
