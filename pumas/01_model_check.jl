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

const LLOQ    = 0.1361                 # nM = 20 ng/mL (Choi 2025, Sec 2.2)
const MONTH_H = 30.44 * 24             # 730.56 h
const DOSE    = 60e-3 / 147000 * 1e9   # 408.1633 nmol
const DOSE_T  = [0.0, 6 * MONTH_H, 12 * MONTH_H]

# --- the model ------------------------------------------------------------
tmdd = @model begin
    @param begin
        tvka   ∈ RealDomain(lower = 0.0)
        tvvc   ∈ RealDomain(lower = 0.0)
        tvvp   ∈ RealDomain(lower = 0.0)
        tvcl   ∈ RealDomain(lower = 0.0)
        tvq    ∈ RealDomain(lower = 0.0)
        tvkint ∈ RealDomain(lower = 0.0)
        tvkss  ∈ RealDomain(lower = 0.0)
        tvksyn ∈ RealDomain(lower = 0.0)
        tvr0   ∈ RealDomain(lower = 0.0)
        Omega  ∈ PDiagDomain(8)
        sig_add  ∈ RealDomain(lower = 0.0)
        sig_prop ∈ RealDomain(lower = 0.0)
    end

    @random begin
        eta ~ MvNormal(Omega)   # order: KA VC VP CL KINT KSS KSYN R0
    end

    @pre begin
        ka   = tvka   * exp(eta[1])
        vc   = tvvc   * exp(eta[2])
        vp   = tvvp   * exp(eta[3])
        cl   = tvcl   * exp(eta[4])
        q    = tvq                       # fixed, no IIV (as in Paper 1)
        kint = tvkint * exp(eta[5])
        kss  = tvkss  * exp(eta[6])
        ksyn = tvksyn * exp(eta[7])
        r0   = tvr0   * exp(eta[8])
        kdeg = ksyn / r0
    end

    @init begin
        rtot = r0                        # target at baseline, not zero
    end

    @vars begin
        bq    = ctot - rtot - kss
        cfree = 0.5 * (bq + sqrt(bq * bq + 4 * kss * ctot))   # QSS free drug
        rc    = ctot - cfree                                   # complex
    end

    @dynamics begin
        depot' = -ka * depot
        ctot'  = ka * depot / vc - (cl + q) * cfree / vc - kint * rc + q * cp / vp
        cp'    = q / vc * cfree - q / vp * cp
        rtot'  = ksyn - kdeg * rtot - (kint - kdeg) * rc
    end

    @derived begin
        ipred = @. ctot
        dv ~ @. censored_latent(Normal(ctot, sqrt(sig_add^2 + (sig_prop * ctot)^2)),
                                LLOQ, nothing)
    end
end

# --- truth (Choi et al. 2025, Table 3; same values as R/20) ---------------
cv2(cv) = log(1 + (cv / 100)^2)

p_truth = (
    tvka = 0.0078, tvvc = 1.58, tvvp = 6.06, tvcl = 0.006, tvq = 0.20,
    tvkint = 0.022, tvkss = 1.56, tvksyn = 0.01, tvr0 = 15.23,
    Omega = Diagonal([cv2(56.57), cv2(61.69), cv2(15.55), cv2(26.39),
                      cv2(7.88), cv2(58.12), cv2(22.46), cv2(158.3)]),
    sig_add = 0.72, sig_prop = 0.07,
)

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
