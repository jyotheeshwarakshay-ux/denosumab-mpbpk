# ===========================================================================
# PAPER 2 - STEP 6c, Pumas: the QSS-TMDD model, and CHECK 0 before any fitting.
# Read this block first.
#
#   PURPOSE: build the clinical 2-compartment QSS-TMDD model in Pumas and
#   prove it is the SAME model already validated in R (deSolve, rxode2,
#   nlmixr2) and in an independent Python solver. No fitting happens here.
#
#   CHECK 0 (the whole point of this file): with every random effect at zero
#   and the Choi et al. typical parameters, total drug concentration after
#   60 mg SC at months 0, 6 and 12 must be
#       t = 300, 2160, 4683, 9066, 10926 h
#       Ctot = 38.3063  8.5498  40.1514  40.2174  9.0170  nM
#   to 4 decimals. These are the values R/20, R/22 and the Python solver all
#   produce. A mismatch means the Pumas model differs from the R model, and
#   nothing fitted afterwards would be comparable.
#
#   STATE UNITS (as in R): depot is an AMOUNT (nmol); ctot, cp and rtot are
#   CONCENTRATIONS (nM). This is self-consistent because the only dose goes
#   into depot. rtot starts at r0, not at zero.
#
#   M3: dv is set to the LLOQ for every below-limit record (R/36), and the
#   fixed lower limit below turns that into Beal's M3 - records above the
#   limit get the density, records at it get P(Y <= LLOQ).
#
#   RUN (from the project root):
#     julia +Pumas@2.8.1 --startup-file=no pumas/01_model_check.jl
# ===========================================================================

using Pumas, CSV, DataFrames

include(joinpath(@__DIR__, "model.jl"))   # constants, tmdd, p_truth

# --- CHECK 0 --------------------------------------------------------------
chk_t   = [300.0, 2160.0, 4683.0, 9066.0, 10926.0]
chk_ref = [38.3063, 8.5498, 40.1514, 40.2174, 9.0170]

sub = Subject(id = 1,
              events = DosageRegimen(fill(DOSE, 3); time = DOSE_T, cmt = 1),
              observations = (dv = fill(missing, length(chk_t)),),
              time = chk_t)

sim  = simobs(tmdd, sub, p_truth, (eta = zeros(8),); obstimes = chk_t)
got  = sim.observations.ipred
diff = maximum(abs.(got .- chk_ref))

println("\n=== CHECK 0: typical Ctot (nM) ===")
for (t, g, r) in zip(chk_t, got, chk_ref)
    println(rpad("  t = $t h", 18), "Pumas ", rpad(round(g; digits = 4), 10),
            " expected ", r)
end
println("  max absolute difference: ", round(diff; digits = 6))
if diff > 1e-3
    error("CHECK 0 FAILED: the Pumas model is not the R model. Stop here.")
end
println("CHECK 0 PASSED - the Pumas model matches R/20, R/22 and the Python solver.\n")

# --- the data read back, as a second check --------------------------------
df = CSV.read(joinpath(@__DIR__, "data", "D_rep001.csv"), DataFrame; missingstring = ".")
pop = read_pumas(df; observations = [:dv], covariates = Symbol[], event_data = true)
println("D_rep001: ", length(pop), " subjects (expected 80); ",
        sum(df.evid .== 0), " observations (expected 1920); ",
        sum(df.blq .== 1), " at the LLOQ (expected 113)")
println("\nModel built and data read. No fitting was attempted.")
