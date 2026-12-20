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

println("gradient tvcl = ", g[findfirst(==("tvcl"), labels)])
println("EBEs updated in place by gradient call: max|ebe| = ", maximum(maximum(abs, v) for v in ebe)); flush(stdout)

ebe0 = deepcopy(ebe)
obj(p, start) = Pumas._evaluate_objective!(m2, pop, p, deepcopy(start), LaplaceI(), dopt, EnsembleThreads(); update_ebes = true)
bumpcl(p, fac) = merge(p, (tvcl = p.tvcl * fac,))
ic = findfirst(==(:tvcl), ks)

println("\n-- A/C. Steps on CL, EBE start = EBEs from gradient call (as in the previous run)")
f0 = obj(param, ebe0)
println("f0 = ", repr(f0), "   (previous run: 3797.0853800201444, identical = ", f0 == 3797.0853800201444, ")"); flush(stdout)
for fac in (0.9999, 1.0001, 1.000001)
    f1 = obj(bumpcl(param, fac), ebe0)
    dx = log(param.tvcl * fac) - log(param.tvcl)
    println("CL x ", fac, ": f = ", repr(f1), "  Δf = ", f1 - f0, "  Δlog(CL) = ", dx, "  slope = ", (f1 - f0) / dx); flush(stdout)
end

println("\n-- B. Repeatability, EBE start = zeros, twice")
z() = [zeros(8) for _ in pop]
r1 = obj(param, z()); r2 = obj(param, z())
println("run 1 = ", repr(r1)); println("run 2 = ", repr(r2))
println("bit-identical: ", r1 === r2, "   difference: ", r1 - r2, "   vs warm-start f0: ", r1 - f0); flush(stdout)
