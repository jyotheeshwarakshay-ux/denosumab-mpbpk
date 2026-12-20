# Gradient at the D rep 1 M3 estimate, via undocumented Pumas internals. No fit.
using Pumas, CSV, DataFrames
const TV = Pumas.TransformVariables
const ROOT = "/Users/jyotheeshwarakshay/pharmacometrics/denosumab-mpbpk/pumas"
include(joinpath(ROOT, "model.jl"))
println("threads = ", Threads.nthreads()); flush(stdout)

df  = CSV.read(joinpath(ROOT, "data", "D_rep001.csv"), DataFrame; missingstring = ".")
pop = read_pumas(df; observations = [:dv], covariates = Symbol[], event_data = true)
println("subjects = ", length(pop), "  obs = ", sum(count(!ismissing, s.observations.dv) for s in pop)); flush(stdout)

est = CSV.read(joinpath(ROOT, "results", "D_M3_rep001_R29.csv"), DataFrame)
e(p) = est.estimate[findfirst(==(p), est.parameter)]
omn = ["om_KA","om_VC","om_VP","om_CL","om_KINT","om_KSS","om_KSYN","om_R0"]
param = (tvka = e("KA"), tvvc = e("VC"), tvvp = e("VP"), tvcl = e("CL"), tvq = e("Q"),
         tvkint = e("KINT"), tvkss = e("KSS"), tvksyn = e("KSYN"), tvr0 = e("R0"),
         Omega = Diagonal([e(o) for o in omn]), sig_add = e("sig_add"), sig_prop = e("sig_prop"))
println("param = ", param); flush(stdout)

println("documented loglikelihood at estimate = ", loglikelihood(tmdd, pop, param, LaplaceI())); flush(stdout)

cc = Pumas._to_constantcoef_model(tmdd, pop, param, (:tvq,))
println("typeof(_to_constantcoef_model result) = ", typeof(cc).name.name); flush(stdout)
m2 = cc isa Tuple ? cc[1] : cc
trf = Pumas.totransform(m2.param)
ks  = keys(getfield(trf, :inner))
println("transform keys = ", ks)
for k in ks; println("  ", k, " => ", getfield(trf, :inner)[k]); end
psub = NamedTuple{ks}(map(k -> param[k], ks))
vparam = collect(TV.inverse(trf, psub))
# label the flat vector
labels = String[]
for k in ks
    d = TV.dimension(getfield(trf, :inner)[k])
    if k == :Omega; append!(labels, omn) else; d == 1 ? push!(labels, string(k)) : append!(labels, ["$(k)[$i]" for i in 1:d]); end
end
println("vparam length = ", length(vparam)); flush(stdout)

dopt = Pumas._default_diffeq_options((;))
println("diffeq option keys = ", keys(dopt)); flush(stdout)
ebe = [zeros(8) for _ in pop]
g = similar(vparam)
t = @elapsed r = Pumas._evaluate_objective_gradient!(g, m2, pop, param, vparam, ebe, LaplaceI(), trf, dopt, EnsembleThreads(); update_ebes = true)
println("gradient call: ", round(t, digits = 1), " s, returned ", r); flush(stdout)

L2 = sqrt(sum(abs2, g))
println("\nGradient on Optim's scale (unconstrained vparam):")
println(rpad("param", 10), lpad("vparam", 14), lpad("gradient", 16), lpad("share of L2^2", 15))
for i in eachindex(g)
    println(rpad(labels[i], 10), lpad(round(vparam[i], sigdigits = 7), 14), lpad(round(g[i], sigdigits = 7), 16), lpad(string(round(100 * g[i]^2 / L2^2, digits = 2), "%"), 15))
end
imax = argmax(abs.(g))
println("max |g| = ", maximum(abs, g), " (", labels[imax], ")   L2 = ", L2, "   |g_max|/L2 = ", abs(g[imax]) / L2); flush(stdout)

# Finite differences on the natural scale of the largest-gradient parameter.
ebe0 = deepcopy(ebe)
obj(p) = Pumas._evaluate_objective!(m2, pop, p, deepcopy(ebe0), LaplaceI(), dopt, EnsembleThreads(); update_ebes = true)
f0 = obj(param)
println("\nobjective at estimate (internal) = ", f0); flush(stdout)
name = labels[imax]
function bump(p, fac)
    if name in omn
        j = findfirst(==(name), omn); d = [p.Omega[i, i] for i in 1:8]; d[j] *= fac
        merge(p, (Omega = Diagonal(d),))
    else
        merge(p, NamedTuple{(Symbol(name),)}((p[Symbol(name)] * fac,)))
    end
end
for fac in (1.0001, 1.01)
    p1 = bump(param, fac)
    v1 = collect(TV.inverse(trf, NamedTuple{ks}(map(k -> p1[k], ks))))
    dx = v1[imax] - vparam[imax]
    others = maximum(abs, deleteat!(copy(v1 - vparam), imax))
    f1 = obj(p1)
    println("x", fac, ": f = ", f1, "  Δf = ", f1 - f0, "  Δvparam = ", dx, " (other comps moved ", others, ")  slope = ", (f1 - f0) / dx, "  analytic = ", g[imax]); flush(stdout)
end
