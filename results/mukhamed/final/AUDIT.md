# Final audit — saved results and numerical-model limitations

## Completed checks

- Consolidated the original repository and seven numerical experiment archives. Used the separately supplied corrected uncertainty script in place of its original archive version; only the plotting API differs by intent.
- `python scripts/mukhamed_final_audit.py`: recomputed means and counts from raw CSV files for uncertainty, feedback, wind prediction, turbulence and hybrid. Checked 85 per-stage/per-family summary rows against the saved summaries at absolute tolerance 1e-8. Recomputed aggregate common-case statistics separately. Verified the same 1000 inputs and baseline results in feedback and wind prediction. Hybrid common N=394, mean delta versus constant=0.022844456 m, SE=0.004052541 m.
- `python -m compileall -q scripts`: completed successfully (syntax check, not execution of every script).
- Imported uncertainty and hybrid modules successfully; executed nominal baseline via `u.land(u.BASE,u.NOM,.01)` = 151.2648622497601 m. This is consistent with the previously saved baseline. The saved corrected boxplot code sets ticks separately from the boxplot call, avoiding the removed keyword.
- Inspected the hybrid scoring/update and forecast rollout: predictor inputs use past/current history; future actual wind is saved in the trace for diagnostics and used by oracle only. This is a source review, not a formal information-flow proof.

## Scope and open issues

No full optimization or Monte Carlo rerun was performed for this consolidation. The audit checks saved results for internal consistency, not all code paths, numerical validity of every row. The script does not check every secondary stress-test or forecast table. The hybrid raw table stores outcome coordinates but not the full generated wind sequences; reproduction depends on code and fixed seeds. The default 400-case hybrid test is distinct from the earlier 1000-case feedback/wind sample. Changing sample size overwrites stage outputs and can change generated cases. The preceding convergence checks are case-specific, especially for discrete decisions.

The original geometry and physical constants are approximate. Source-speed extrapolation, quasi-static aerodynamic controls, rate-limit realism and lack of landing-safety constraints remain unresolved. Official ski-jump distance and horizontal X must remain distinct. Real-world applicability of the numerical results is not established. The oracle is not a realizable policy or an upper-bound proof. These issues must be disclosed during presentation.

## Packaging decisions

The original tasks README is preserved verbatim as `ORIGINAL_TASKS.md`; the new index README replaces the top-level Mukhamed README in the consolidated package only. Stage README, raw CSV and figure files are preserved. The audit script and final folder are new. No original team solver or notebook is modified. The archive is based on the uploaded snapshot, not any later local edits or current GitHub state.
