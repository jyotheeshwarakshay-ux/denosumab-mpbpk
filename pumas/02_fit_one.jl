# ===========================================================================
# PAPER 2 - STEP 6c, Pumas: ONE M3 fit, timed. Sizes the full run.
# Read this block first.
#
#   PURPOSE: fit design D, replicate 1, with M3 censoring, from the SAME
#   starting values R/29 used, and measure how long one fit takes. Nothing
#   is interpreted as a result: one trial says nothing about bias.
#
#   WHY THE TIMING MATTERS: the Pumas licence expires 2027-01-31. The full
#   run is 2 designs x 20 replicates x 2 starts = 80 fits. At 10 min a fit
#   that is 13 h; at 1 h a fit it is 80 h and needs planning. We decide the
#   shape of the run from this number.
#
#   MUST MATCH the nlmixr2 run (R/29), or the comparison is void:
#     - same data file, written by R/36 from the same seeds
#     - same starting values, read from pumas/starts.csv (rep 1, "R29")
#     - Q FIXED at 0.20 (no IIV), exactly as in Paper 1 and R/29
#     - IIV and residual parameters start at their true values
#     - M3: dv is at the LLOQ for below-limit records and the model's
#       censored_latent lower limit is the LLOQ
#
#   PRE-CHECK: this script first confirms that read_pumas really built 1920
#   observations and 113 at the LLOQ for this trial - counted from the
#   PARSED population, not from the CSV.
#
#   RUN (from the project root):
#     julia +Pumas@2.8.1 --startup-file=no pumas/02_fit_one.jl
# ===========================================================================

using Pumas, CSV, DataFrames, Printf

include(joinpath(@__DIR__, "model.jl"))   # constants, tmdd, p_truth

REP, DESIGN = 1, "D"

# --- data -----------------------------------------------------------------
df  = CSV.read(joinpath(@__DIR__, "data", "$(DESIGN)_rep$(lpad(REP,3,'0')).csv"),
               DataFrame; missingstring = ".")
pop = read_pumas(df; observations = [:dv], covariates = Symbol[], event_data = true)

# PRE-CHECK, counted from the parsed population (not the CSV)
n_obs = sum(count(!ismissing, s.observations.dv) for s in pop)
n_at  = sum(count(x -> !ismissing(x) && isapprox(x, LLOQ; atol = 1e-9), s.observations.dv)
            for s in pop)
@printf("Parsed population: %d subjects, %d observations, %d at the LLOQ\n",
        length(pop), n_obs, n_at)
println("[expected: 80 subjects, 1920 observations, 113 at the LLOQ]")
(length(pop) == 80 && n_obs == 1920 && n_at == 113) ||
    error("read_pumas did not build the data as written. Stop here.")

# --- starting values: the R29 draw for this replicate ---------------------
st = CSV.read(joinpath(@__DIR__, "starts.csv"), DataFrame)
s  = only(eachrow(st[(st.rep .== REP) .& (st.start .== "R29"), :]))
@printf("Start (rep %d, R29): KA %.5f VC %.3f VP %.3f CL %.5f KINT %.5f KSS %.3f KSYN %.5f R0 %.2f\n",
        REP, s.KA, s.VC, s.VP, s.CL, s.KINT, s.KSS, s.KSYN, s.R0)

init = (tvka = s.KA, tvvc = s.VC, tvvp = s.VP, tvcl = s.CL, tvq = 0.20,
        tvkint = s.KINT, tvkss = s.KSS, tvksyn = s.KSYN, tvr0 = s.R0,
        Omega = p_truth.Omega, sig_add = 0.72, sig_prop = 0.07)

# --- capped fit, timed: 3 iterations only ---------------------------------
# FOCE rejects Censored in Pumas 2.8.1, so M3 needs LaplaceI. This is a
# timing probe, not a fit: Optim stops after 3 iterations.
println("\nJulia threads: ", Threads.nthreads())
println("Fitting, capped at 3 iterations (LaplaceI, Q fixed at 0.20, M3 at $LLOQ nM) ...")
flush(stdout)
t = @elapsed ft = fit(tmdd, pop, init, LaplaceI(); constantcoef = (:tvq,),
                      optim_options = (; iterations = 3, show_trace = true))
n_it = Pumas.Optim.iterations(ft.optim)

c = coef(ft)
@printf("\n=== D rep %d, M3, R29 start - %d iterations in %.1f min (%.1f min per iteration) ===\n",
        REP, n_it, t / 60, t / 60 / max(n_it, 1))
for (nm, st0, got) in zip(
        ["KA","VC","VP","Q","CL","KINT","KSS","KSYN","R0","sig_add","sig_prop"],
        [init.tvka, init.tvvc, init.tvvp, init.tvq, init.tvcl, init.tvkint, init.tvkss,
         init.tvksyn, init.tvr0, init.sig_add, init.sig_prop],
        [c.tvka, c.tvvc, c.tvvp, c.tvq, c.tvcl, c.tvkint, c.tvkss,
         c.tvksyn, c.tvr0, c.sig_add, c.sig_prop])
    @printf("  %-8s before %11.6f  after %11.6f  (%+.2f%%)\n", nm, st0, got, 100 * (got / st0 - 1))
end
@printf("  Omega diagonal moved: max %.2f%%\n",
        100 * maximum(abs(c.Omega[i, i] / init.Omega[i, i] - 1) for i in 1:8))
println("\nTIMING PROBE ONLY - 3 iterations, not converged, not a result.")
