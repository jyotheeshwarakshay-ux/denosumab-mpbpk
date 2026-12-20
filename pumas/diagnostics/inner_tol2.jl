# CL finite-difference ladder under three LaplaceI inner settings. No fit.
using Pumas, CSV, DataFrames, Printf, Serialization
const ROOT = "/Users/jyotheeshwarakshay/pharmacometrics/denosumab-mpbpk/pumas"
include(joinpath(ROOT, "model.jl"))
println("threads = ", Threads.nthreads()); flush(stdout)

println("\n--- What we rely on (LaplaceI has no written docstring) ---")
println(replace(string(Base.Docs.doc(LaplaceI)), r"\n+" => "\n"))
for m in methods(LaplaceI); println("method: ", m, "   kwargs: ", Base.kwarg_decl(m)); end
println("RandeffsInitialization values: ", instances(Pumas.RandeffsInitialization.T)); flush(stdout)

df  = CSV.read(joinpath(ROOT, "data", "D_rep001.csv"), DataFrame; missingstring = ".")
pop = read_pumas(df; observations = [:dv], covariates = Symbol[], event_data = true)
est = CSV.read(joinpath(ROOT, "results", "D_M3_rep001_R29.csv"), DataFrame)
e(p) = est.estimate[findfirst(==(p), est.parameter)]
omn = ["om_KA","om_VC","om_VP","om_CL","om_KINT","om_KSS","om_KSYN","om_R0"]
param = (tvka = e("KA"), tvvc = e("VC"), tvvp = e("VP"), tvcl = e("CL"), tvq = e("Q"),
         tvkint = e("KINT"), tvkss = e("KSS"), tvksyn = e("KSYN"), tvr0 = e("R0"),
         Omega = Diagonal([e(o) for o in omn]), sig_add = e("sig_add"), sig_prop = e("sig_prop"))

# kw form (as asked) - check whether it is honoured
kw = LaplaceI(optim_options = (; g_abstol = 1e-10, iterations = 1000))
println("kw form LaplaceI(optim_options = (; g_abstol = 1e-10, iterations = 1000)): stored g_abstol = ", kw.optim_options.g_abstol)
d = LaplaceI()
tight = LaplaceI(d.optim_alg, Pumas.Optim.Options(g_abstol = 1e-10, iterations = 1000), d.randeffs_initialization)
println("positional form: stored g_abstol = ", tight.optim_options.g_abstol, ", iterations = ", tight.optim_options.iterations)
tight.optim_options.g_abstol == 1e-10 || error("tight tolerance not stored - stop")
settings = ["g_abstol=1e-10 (positional constructor)" => tight]
for (n, a) in settings
    println("\n[", n, "] optim_alg = ", a.optim_alg, "\n  optim_options = ", a.optim_options, "\n  randeffs_initialization = ", a.randeffs_initialization)
end
flush(stdout)

nll(p, a) = -loglikelihood(tmdd, pop, p, a)
nll(param, LaplaceI())   # warm-up compile, not timed
steps = [-1e-2, -1e-4, -1e-6, 1e-6, 1e-4, 1e-2]   # in log(CL): CL * exp(h)
for (n, a) in settings
    println("\n=== ", n, " ==="); flush(stdout)
    times = Float64[]
    t = @elapsed f0 = nll(param, a); push!(times, t)
    println("f0 = ", repr(f0), "   (", round(t, digits = 1), " s)"); flush(stdout)
    df_ = Dict{Float64,Float64}()
    for h in steps
        t = @elapsed f1 = nll(merge(param, (tvcl = param.tvcl * exp(h),)), a); push!(times, t)
        df_[h] = f1 - f0
        @printf("  h = %+.0e   f = %s   Δf = %+.6e   (%.1f s)\n", h, repr(f1), f1 - f0, t); flush(stdout)
    end
    for h in (1e-6, 1e-4, 1e-2)
        sym = (df_[h] + df_[-h]) / 2; asym = (df_[h] - df_[-h]) / 2
        @printf("  |h| = %.0e   symmetric part %+.6e   antisymmetric part %+.6e   central slope %+.6e\n", h, sym, asym, asym / h)
    end
    @printf("  ratio symmetric(1e-4)/symmetric(1e-6) = %.4g   (quadratic => 1e4, |h| => 1e2, sqrt => 10)\n",
            ((df_[1e-4] + df_[-1e-4]) / 2) / ((df_[1e-6] + df_[-1e-6]) / 2))
    @printf("  wall time per objective eval: mean %.1f s, min %.1f, max %.1f\n", sum(times) / length(times), minimum(times), maximum(times))
    flush(stdout)
end
