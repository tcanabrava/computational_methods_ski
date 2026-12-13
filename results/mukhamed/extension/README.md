# Additional experiments: time-dependent forward lean and ski opening

## Reproduction
From the repository root, install `numpy scipy numba matplotlib` and run `python scripts/mukhamed_extended.py`. The original notebook, model and prior results are unchanged. Output is written to this directory. The script uses the existing coefficient table, hill, initial conditions, air density, mass and moment of inertia. It evaluates the same polynomials with Horner's method in a compiled RK4 search, then independently verifies selected candidates with the original aerodynamic API and RK4 implementation. Random seed: 42. The search uses differential evolution (population multiplier 7, 45 generations maximum) and L-BFGS-B local refinement at h=0.04 s. This is a finite search, not proof of global optimality.

## Method
Each angle is described by four values at simulation times 0, 1.5, 3 and 4.5 s (0.4, 1.9, 3.4 and 4.9 s after take-off). Between consecutive nodes, interpolate using smoothstep 3q²−2q³; hold the final value thereafter. Bounds: theta 0–40 degrees, lambda 0–25 degrees. Reject candidates with alpha outside 0–50 degrees at any RK4 stage. In the fixed-start experiment theta(0)=7 degrees and lambda(0)=25 degrees. There are no explicit biomechanical rate constraints or additional posture dynamics. The selected four-node family is distinct from the original single-ramp lambda search.

## Findings
- Baseline: X=151.264862 m. Previous best fixed posture: X=151.312782 m.
- Dynamic theta only (lambda=25 degrees): X=152.997696 m, gain=1.732834 m over baseline.
- Dynamic lambda only (theta=7 degrees): the four-node search retained the constant baseline. This does not invalidate the earlier single-ramp gain of 0.000357 m; it is a different control family.
- Joint control: X=152.997696 m, essentially identical to dynamic theta only. The best found lambda remained 25 degrees at every node. The four theta nodes are 6.8273, 1.5176, 9.0868, 14.4604 degrees.
- Joint control with original initial posture: X=152.996304 m. Thus the improvement does not rely on changing the initial posture.
- For wind W=-3,-1,0,+1,+3 m/s, the joint strategy improves X over the corresponding baseline by 2.157, 1.889, 1.733, 1.541 and 1.027 m respectively. The controls were not reoptimized for wind. Validation uses h=0.01 s.
- At h=0.01 and 0.005 s the joint result differs by about 4.83e-8 m. The final state is on the hill to floating-point precision. For joint control, alpha along the saved trajectory spans 14.74–29.37 degrees and U spans 27.63–34.91 m/s.

## Limitations
The goal is horizontal landing coordinate X, not distance along the hill. The original approximate hill is flat after X=150 m; the selected calm-wind landing is on that flat section. The aerodynamic speed range of 20–25 m/s is exceeded, as in the original experiment. Mass, inertia, and air density are unverified baseline settings. Variable posture is treated quasi-statically by the original aerodynamic and pitching equations, without additional biomechanical effects. These results demonstrate improvement within this numerical model, not an experimentally validated gain or reproduction of Seo et al. (2004). Neither physical feasibility nor global optimality has been established. Further tests should vary knot spacing, impose rate limits, investigate model geometry and parameter uncertainty, and compare the same strategy under alternative verified hill profiles.

## Files
- `strategies.csv`: angle nodes, landing coordinate, gains and diagnostic ranges (h=0.005 s).
- `step_check.csv`: convergence results.
- `wind_validation.csv`: fixed-policy tests under constant winds.
- `controls.png`, `gains.png`, `wind_validation.png`: figures.
