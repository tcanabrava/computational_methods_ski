# Numerical optimization of ski-jump flight under uncertain wind

## Executive summary

The study investigates whether time-dependent posture and wind-aware feedback improve the horizontal landing coordinate **within the team's numerical model**. The baseline uses forward lean θ = 7° and ski opening λ = 25°, and reaches X = 151.264862 m in calm conditions. Static optimization adds 0.047920 m. A twelve-node dynamic posture reaches 153.232105 m (+1.967243 m, 1.30%) without an explicit rate constraint. A one-move adaptive hybrid predictive controller achieves a mean gain of 2.040178 m on 394 common valid synthetic scenarios from four wind families, while respecting the assumed 5°/s rate limit. Its advantage over constant-wind MPC on those same cases is 0.022844 m, not two metres. These are different experimental settings and should not be treated as successive records.

The results are conditional on the implemented mathematical model and synthetic scenarios. The study is a numerical-methods investigation, not a recommendation for athletes; real-world applicability is not established.

## Navigation

| Study | Main result | Detailed method and files |
|---|---|---|
| Original tasks | Fixed posture +0.048 m; restricted λ transition +0.000357 m | [Original README](ORIGINAL_TASKS.md) and notebook section 5 |
| Dynamic posture | Four nodes +1.733 m | [Extension](extension/README.md) |
| Resolution, rates, constant wind | Twelve nodes +1.967 m; eight nodes at 5°/s +1.717 m | [Next experiments](next_experiments/README.md) |
| Parameter uncertainty | Tail optimization: +1.588 m average, 1000/1000 positive paired gains | [Uncertainty](uncertainty/README.md) |
| Feedback | Constant MPC +2.010 m on 1000 synthetic cases | [Feedback](feedback/README.md) |
| Periodic wind | Harmonic MPC +2.029 m on the same 1000 cases | [Wind prediction](wind_prediction/README.md) |
| Nonperiodic wind | Mean-reverting MPC +2.006 m on 597 common valid cases | [Turbulence](turbulence/README.md) |
| Adaptive ensemble | Soft hybrid +2.040 m on 394 common valid cases | [Hybrid](hybrid/README.md) |

## Final figures and report

![Nominal comparison](final/nominal_comparison.png)

![Hybrid comparison](final/hybrid_comparison.png)


- [Final report](final/FINAL_REPORT.md): consolidated methods, results, discussion and limitations.
- [Audit notes](final/AUDIT.md): scope, checks and unresolved issues.
- [Recomputed statistics](final/recomputed_statistics.csv) and [paired hybrid effect](final/hybrid_paired_effect.csv).

## Reproduction

Run from the repository root in an environment with mutually compatible versions of Python, NumPy, SciPy, Numba and Matplotlib (Jupyter for the original notebook). The audit and baseline smoke test were run using Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1 and Matplotlib 3.10.8. These are recorded versions, not a fully tested dependency lock for all stages or for macOS. The uncertainty plotting fix avoids the removed `boxplot(labels=...)` argument.

```bash
python -m pip install numpy scipy numba matplotlib jupyter
python scripts/mukhamed_final_audit.py
```

The audit uses saved CSVs and regenerates final figures without rerunning optimizers. To regenerate individual stages, consult the linked README files. The full sequence is `mukhamed_extended.py`, `mukhamed_next.py`, `mukhamed_uncertainty.py`, `mukhamed_feedback.py`, `mukhamed_wind.py`, `mukhamed_turbulence.py`, `mukhamed_hybrid.py`. Some scripts import earlier helpers and use constants copied from earlier runs; running later stages is not a dynamic pipeline that automatically ingests newly optimized policies. Original numerical and aerodynamic team files remain unchanged. Preserve saved outputs before rerunning, because stage scripts overwrite their own output folders. For reproducible comparisons, retain the default seeds and sample counts (hybrid default 100 per family).
