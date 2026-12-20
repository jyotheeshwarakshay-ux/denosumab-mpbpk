# ===========================================================================
# PAPER 2 - STEP 6c, Pumas: ONE full M3 fit (no iteration cap), timed.
# Read this block first.
#
#   PURPOSE: fit design D, replicate 1, with M3 censoring under LaplaceI, from
#   the SAME R29 starting values as 02_fit_one.jl, and let it run to Optim's
#   own stopping rule. One trial says nothing about bias - this measures the
#   full-fit time and whether Kss moves away from its start.
#
#   AS IN 02_fit_one.jl: same data, same R29 start, Q FIXED at 0.20,
#   LaplaceI (FOCE rejects censored distributions in Pumas 2.8.1).
#   Only change: no `iterations` cap.
#
#   OUTPUT: pumas/results/D_M3_rep001_R29.jls (the whole fit object, via
#   Serialization - keeps the final random effects), D_M3_rep001_R29.csv
#   (numbers written with repr: exact Float64 round-trip), and the trace on
#   stdout. Reload the .jls with `using Pumas, Serialization`, include model.jl,
#   then deserialize(path).
#
#   RUN (from the project root; script -F keeps the log live):
#     caffeinate -i script -q -F pumas/results/03_fit_full_one.log \
#       julia +Pumas@2.8.1 -t auto --startup-file=no pumas/03_fit_full_one.jl
# ===========================================================================

using Pumas, CSV, DataFrames, Printf, Serialization

include(joinpath(@__DIR__, "model.jl"))   # constants, tmdd, p_truth

REP, DESIGN = 1, "D"
OUT = joinpath(@__DIR__, "results", "$(DESIGN)_M3_rep$(lpad(REP,3,'0'))_R29.csv")
JLS = replace(OUT, r"\.csv$" => ".jls")

# --- data -----------------------------------------------------------------
df  = CSV.read(joinpath(@__DIR__, "data", "$(DESIGN)_rep$(lpad(REP,3,'0')).csv"),
               DataFrame; missingstring = ".")
pop = read_pumas(df; observations = [:dv], covariates = Symbol[], event_data = true)

# PRE-CHECK, counted from the parsed population (not the CSV)
n_obs = sum(count(!ismissing, s.observations.dv) for s in pop)
n_at  = sum(count(x -> !ismissing(x) && isapprox(x, LLOQ; atol = 1e-9), s.observations.dv)
            for s in pop)
@printf("Parsed population: %d subjects, %d observations, %d at the LLOQ\n",
        length(pop), n_obs, n_at); flush(stdout)
println("[expected: 80 subjects, 1920 observations, 113 at the LLOQ]"); flush(stdout)
(length(pop) == 80 && n_obs == 1920 && n_at == 113) ||
    error("read_pumas did not build the data as written. Stop here.")

# --- starting values: the R29 draw for this replicate ---------------------
st = CSV.read(joinpath(@__DIR__, "starts.csv"), DataFrame)
s  = only(eachrow(st[(st.rep .== REP) .& (st.start .== "R29"), :]))
@printf("Start (rep %d, R29): KA %.5f VC %.3f VP %.3f CL %.5f KINT %.5f KSS %.3f KSYN %.5f R0 %.2f\n",
        REP, s.KA, s.VC, s.VP, s.CL, s.KINT, s.KSS, s.KSYN, s.R0); flush(stdout)

init = (tvka = s.KA, tvvc = s.VC, tvvp = s.VP, tvcl = s.CL, tvq = 0.20,
        tvkint = s.KINT, tvkss = s.KSS, tvksyn = s.KSYN, tvr0 = s.R0,
        Omega = p_truth.Omega, sig_add = 0.72, sig_prop = 0.07)

# --- full fit, timed ------------------------------------------------------
println("\nJulia threads: ", Threads.nthreads()); flush(stdout)
println("Fitting, no iteration cap (LaplaceI, Q fixed at 0.20, M3 at $LLOQ nM) ..."); flush(stdout)
t = @elapsed ft = fit(tmdd, pop, init, LaplaceI(); constantcoef = (:tvq,),
                      optim_options = (; show_trace = true))
n_it = Pumas.Optim.iterations(ft.optim)
conv = Pumas.Optim.converged(ft.optim)
nll  = Pumas.Optim.minimum(ft.optim)

# --- save first, so the result survives a lost log ------------------------
mkpath(dirname(OUT))
serialize(JLS, ft)                       # exact final point + random effects
println("\nSaved: ", JLS); flush(stdout)
c   = coef(ft)
pn  = ["KA","VC","VP","Q","CL","KINT","KSS","KSYN","R0","sig_add","sig_prop"]
st0 = [init.tvka, init.tvvc, init.tvvp, init.tvq, init.tvcl, init.tvkint, init.tvkss,
       init.tvksyn, init.tvr0, init.sig_add, init.sig_prop]
est = [c.tvka, c.tvvc, c.tvvp, c.tvq, c.tvcl, c.tvkint, c.tvkss,
       c.tvksyn, c.tvr0, c.sig_add, c.sig_prop]
tru = [0.0078, 1.58, 6.06, 0.20, 0.006, 0.022, 1.56, 0.01, 15.23, 0.72, 0.07]
on  = ["om_KA","om_VC","om_VP","om_CL","om_KINT","om_KSS","om_KSYN","om_R0"]
res = DataFrame(
    design = DESIGN, rep = REP, start = "R29", method = "M3_LaplaceI",
    parameter = vcat(pn, on),
    start_value = vcat(st0, [init.Omega[i, i] for i in 1:8]),
    estimate = vcat(est, [c.Omega[i, i] for i in 1:8]),
    truth = vcat(tru, [p_truth.Omega[i, i] for i in 1:8]),
    nll = nll, iterations = n_it, converged = conv, minutes = t / 60,
    threads = Threads.nthreads())
for col in (:start_value, :estimate, :truth, :nll, :minutes)
    res[!, col] = repr.(res[!, col])      # full Float64 precision, no rounding
end
CSV.write(OUT, res)
println("Saved: ", OUT); flush(stdout)
println("Optim minimizer (unconstrained scale): ", repr(Pumas.Optim.minimizer(ft.optim))); flush(stdout)

# --- report ---------------------------------------------------------------
println("\n", ft.optim); flush(stdout)   # Optim's own status and stopping reasons
@printf("\n=== D rep %d, M3, R29 start - %d iterations, %.1f min total, converged = %s ===\n",
        REP, n_it, t / 60, conv); flush(stdout)
@printf("  final negative log-likelihood: %.3f\n", nll); flush(stdout)
for i in eachindex(pn)
    @printf("  %-8s start %11.6f  est %11.6f  truth %9.5f  (est vs start %+7.2f%%, vs truth %+7.2f%%)\n",
            pn[i], st0[i], est[i], tru[i], 100 * (est[i] / st0[i] - 1), 100 * (est[i] / tru[i] - 1))
    flush(stdout)
end
for i in 1:8
    @printf("  %-8s start %11.6f  est %11.6f  truth %9.5f\n",
            on[i], init.Omega[i, i], c.Omega[i, i], p_truth.Omega[i, i])
    flush(stdout)
end
println("\nONE TRIAL ONLY - not a result on bias."); flush(stdout)
