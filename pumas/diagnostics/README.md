# Pumas M3 arm — diagnostics (closed)

Checks on the one full M3 fit (design D, rep 1, R29 start, LaplaceI, Q fixed;
`../03_fit_full_one.jl` → `../results/D_M3_rep001_R29.csv`). Optim stopped after
70 iterations reporting "success", but only because the step stopped moving
(|x − x′| = 0); |g| was 1.65e5 against 1e-3. Kss went to 0.55 (truth 1.56). No
fit was run for any of the checks below. Pumas 2.8.1, Julia 1.11.8, 4 threads.
The scripts use absolute paths from the original machine.

| File | What it established |
|---|---|
| `grad_at_est.jl` / `.log` | Gradient at the estimate on Optim's scale (log for fixed effects, sigmas and Omega diagonals; Q constant; 18 components), using **undocumented** internals (`_to_constantcoef_model`, `totransform`, `_evaluate_objective_gradient!`). Largest component is CL at 1.83e5, 50% of the L2 norm. VP (1.79e5) and sig_add (−1.68e5) are about as large. Kss is only −1.5e3. Internal objective is 3797.085, matching the documented `loglikelihood`, not Optim's final 3796.197. One-sided finite differences on CL (×1.0001, ×1.01) give slopes of 13,543 and 287, far from the analytic value. |
| `fd_checks.jl` / `.log` | Two-sided CL steps: ×0.9999 → Δf +1.381 and ×1.0001 → +1.354. Smaller step ×1.000001 → +0.149, so there is no fixed floor. Repeatability: two evaluations from zero random-effect starts are bit-identical (3797.085376708429), so the objective is deterministic. Zero vs warm starts differ by only 3.3e-6. |
| `inner_tol.jl` / `.log` | CL ladder at h = ±1e-6, ±1e-4, ±1e-2 in log(CL), via documented `loglikelihood`. Δf: −0.256 / +0.188, then +1.381 / +1.354, then +3.055 / +2.857. The objective falls at −1e-6 but rises by about 1.37 on both sides at ±1e-4. It is rough between these scales, not a smooth minimum, so the earlier "local minimum along CL" reading is wrong. About 20 s per evaluation. All three arms are **bit-identical**. The Center arm makes no difference because each `loglikelihood` call starts from zero random effects anyway. |
| `inner_tol.log` (arm 2 printout) | `LaplaceI(optim_options = (; g_abstol = 1e-10, iterations = 1000))` was accepted without error, but the stored `Optim.Options` printed `g_abstol = 1.0e-5`, the same as `LaplaceI()`. So arm 2 never tested the tight tolerance. Only this one input was tried. The keyword constructor is undocumented, and its source ships serialized. |
| `inner_tol2.jl` | Retry of arm 2 through the positional constructor `LaplaceI(optim_alg, Optim.Options(g_abstol = 1e-10, iterations = 1000), randeffs_initialization)`, with a guard that the stored value is 1e-10. It ran for about 1 h 50 min (vs about 8 min expected), but **its output was lost** to a broken `sed` filter (BSD `sed` has no `\|`). No result. The arm is closed without it. |
| `fitdocs2_out.txt` | Installed docstrings for `fit`, `LaplaceI` and `empirical_bayes`. `fit` documents no setting for the inner random-effect optimiser (only `init_randeffs`), and `LaplaceI` has no written docstring, only the auto-generated field summary. |
| `watch_fit.sh` | macOS notification watcher used during the full fit (every 10 Optim iterations, and on finish). |

The Pumas licence banner (licensee, institution, licence counts and dates) was
removed from the four logs. Nothing else in them was changed.
