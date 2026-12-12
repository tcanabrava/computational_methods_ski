# Numerical optimization and wind-aware control of ski-jump flight

## Abstract

We investigate the effect of posture optimization and uncertain longitudinal wind on a six-state ski-jump flight model. A fourth-order Runge–Kutta solver is used to evaluate static and time-dependent posture, constrained optimization, feedback and single-move model predictive control (MPC). The best unconstrained twelve-node posture increases the nominal horizontal landing coordinate from 151.265 to 153.232 m (+1.967 m). Under four synthetic wind families, an adaptive ensemble of three wind predictors achieves a mean paired gain of 2.040 m on 394 common valid cases, with an assumed forward-lean rate limit of 5°/s. The additional gain over constant MPC is only 0.023 m. These results establish numerical improvement within the implemented model rather than experimentally verified improvements in actual ski jumping.

## 1. Objective and numerical model

The objective is to maximize horizontal coordinate X at the first modeled hill contact. This is not official ski-jump distance measured along the hill. Initial conditions are specified at 0.4 s after take-off. The nominal mass, air density and pitching inertia are 60 kg, 1.2 kg/m³ and 10 kg·m². The aerodynamic polynomial implementation is inherited from the team model, based on Seo et al. (2004). Forward lean θ, ski opening λ and angle of attack α are restricted to [0,40], [0,25] and [0,50] degrees, respectively. A rejected or nonfinite trajectory is classified as invalid, not as an observed athlete fall. Negative horizontal wind denotes headwind.

For time-varying wind, the six-state ground-frame representation uses horizontal and vertical position, ground-relative velocity components, pitch and pitching rate. The air-relative horizontal velocity is v_x − W(t), and the air-relative speed is the Euclidean norm of that component and v_y. The aerodynamic forces and moment are evaluated from the instantaneous relative flow and posture. RK4 integrates the equations with wind evaluated at intermediate stages, and a landing-event search locates hill contact. The time-step checks in the stage folders assess selected cases only; they do not prove physical accuracy or a global integration-error bound.

## 2. Posture optimization in calm conditions

The original fixed grid finds θ = 7.75°, λ = 25°. A restricted smooth λ transition adds less than a millimetre compared with baseline. A more flexible schedule uses evenly spaced angle knots over 4.5 s of model time, interpolating with 3q² − 2q³ and holding the terminal value thereafter. Differential evolution and local refinement are used in the extension; subsequent node-count and rate-limited experiments use local constrained searches. They are finite optimizations, not proofs of global optimality.

| Strategy | X (m) | Gain (m) |
|---|---:|---:|
| Fixed baseline | 151.264862 | 0 |
| Optimized fixed posture | 151.312782 | 0.047920 |
| Four dynamic nodes | 152.997696 | 1.732834 |
| Six nodes | 153.027796 | 1.762934 |
| Eight nodes | 153.210977 | 1.946115 |
| Twelve nodes | 153.232105 | 1.967243 |
| Eight nodes, fixed start, 5°/s | 152.981711 | 1.716849 |
| Constant-wind MPC, 5°/s | 153.141292 | 1.876430 |

![Nominal comparison](nominal_comparison.png)

The dynamic optimum repeatedly holds λ at its upper allowed bound of 25°. This finding is conditional on the coefficient model and angular restrictions, not a general statement that changing ski opening is ineffective. The gain from increasing eight to twelve knots is only 0.021 m. Rate-constrained optimization reduces the gain but preserves much of the benefit. The 5°/s limit is a design assumption rather than a measured physiological limit. The unconstrained twelve-node solution has a different initial lean and a maximum lean rate of approximately 11.88°/s, so it is not a rate-matched comparator.

## 3. Uncertainty and open-loop robustness

One-factor perturbations and Monte Carlo tests vary mass, density, inertia, aerodynamic force/moment multipliers and wind. The distributions are synthetic, uniform and independent as specified in the uncertainty-stage README. Training uses 32 scenarios; a separate 1000-case sample evaluates the selected policies. Optimizing the lower 20% of training gains improves empirical lower-tail performance. The tail-optimized policy has mean gain 1.588 m and minimum gain 0.134 m on that held-out sample, versus mean 1.696 m and minimum −0.316 m for calm rate-limited optimization. The unconstrained policy has a larger mean gain but negative gains in some cases. A finite sample with no negative outcomes does not guarantee improvement in all conditions.

## 4. Feedback and predictive control

P and PID controllers correct the reference lean using observed angle-of-attack error and wind. A single-move receding-horizon MPC evaluates a discrete set of first rates at 0.4 s intervals, predicts the remaining trajectory under reference tracking and a nominal plant, then applies only the first move. This is not full nonlinear sequence optimization. The actual solver uses RK4 with step 0.01 s in the main controller experiments. The chosen policy respects the assumed 5°/s actuator rate and retains λ = 25°.

On an independent 1000-scenario feedback sample, P, PID and constant MPC yield mean paired gains of 1.987, 1.949 and 2.010 m, respectively, and each improves all baseline-paired cases. Harmonic forecasting raises the mean MPC gain to 2.029 m on the same sample, so the two studies are paired rather than independent validations. A harmonic predictor is particularly well matched to the synthetic sinusoidal wind generator. In a separate nonperiodic study, mean-reverting MPC has mean gain 2.006 m on 597 common valid cases, compared with 2.003 m for constant MPC. No predictor dominates every wind family.

## 5. Adaptive hybrid MPC (final experiment)

The three wind forecasts are persistence, harmonic fitting and exponential return to an estimated mean. At each decision, past predictions at 0.4, 0.8 and 1.6 s horizons are scored against the current observation. The exponentially smoothed squared error uses retention 0.7. Hard switching selects the minimum score; soft blending uses normalized exp(−E/T) with temperature 1 (m/s)². Only available observations enter the practical controller. The oracle uses the true future wind and serves as a diagnostic, not a practical controller or a guaranteed upper bound.

A fresh sample consists of 100 cases for each of four wind families: correlated OU turbulence, isolated pulse, shift in mean wind and harmonic wind. Every controller is evaluated on the same cases. Means below use the intersection of 394 cases with finite results for all ten strategies. Invalid counts use all 400 cases; paired improvements require a finite baseline and policy result. These denominators must not be interchanged.

| Strategy | Common-case mean gain (m) | Invalid / 400 |
|---|---:|---:|
| Robust open-loop | 1.571710 | 2 |
| P | 1.991228 | 0 |
| PID | 1.974106 | 0 |
| Constant MPC | 2.017333 | 3 |
| Harmonic MPC | 2.021586 | 2 |
| Mean-reverting MPC | 2.021876 | 0 |
| Hard switching MPC | 2.032814 | 1 |
| Soft hybrid MPC | 2.040178 | 1 |
| Oracle | 2.178809 | 1 |

![Hybrid comparison](hybrid_comparison.png)

The soft hybrid improves 396 of 396 valid paired baseline comparisons; one of its 400 simulations is invalid, and three baseline simulations are invalid. The mean paired difference between hybrid and constant MPC on the common sample is 0.022844 m, with standard error 0.004053 m and an approximate normal 95% interval [0.01490, 0.03079] m. This interval describes the selected synthetic sample and common-case estimand, not a field confidence interval. Conditioning on common valid cases may induce selection bias. Mean-reverting MPC and P/PID have fewer invalid results, so hybrid is best only by the reported mean-gain criterion among the practical policies tested. Its minimum common-case gain is 0.591 m. Small differences justify ending the algorithm search and concentrating on the interpretation and reproducibility of the numerical results.

## 6. Model assumptions and limitations

The original hill flattens after X = 150 m, and the original baseline is already on that flat section. The synthetic hill sensitivity experiment shows that absolute horizontal landing coordinates depend strongly on the assumed profile. The results are conditional on this geometry and should not be interpreted as official ski-jump distances.

Other limitations include unverified nominal physical parameters and hill geometry, aerodynamic speed extrapolation beyond 20–25 m/s, quasi-static posture changes without explicit biomechanics, two-dimensional spatially uniform synthetic longitudinal winds, uncertain sensing assumptions and no explicit landing-safety constraints. Numerical convergence cannot resolve these systematic uncertainties. No causal claim about athlete performance follows from the present work.

## 7. Conclusion

Dynamic forward-lean control is the main source of nominal improvement. Feedback reduces sensitivity to uncertain wind, and adaptive hybrid forecasting offers a small further improvement in mean simulated distance while maintaining the assumed rate limit. The study achieves approximately two metres of model-relative improvement, both in the best calm open-loop experiment and in the mean synthetic-wind hybrid experiment, under different conditions. The next scientific priority is better physical calibration and independent validation, not another controller variant.

## Sources and reproducibility

This consolidation is based on the saved numerical results, code and stage-level READMEs in this repository. See the [original tasks](../ORIGINAL_TASKS.md) and the [main experiment index](../README.md) for detailed methodology. The underlying aerodynamic model retains its original literature basis: Seo, Murakami and Yoshida (2004), *Optimal flight technique for V-style ski jumping*. The [audit](AUDIT.md) documents the numerical checks and their scope.
