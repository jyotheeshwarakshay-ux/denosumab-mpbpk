# ===========================================================================
# PAPER 2 - STEP 6c, Pumas: the clinical 2-compartment QSS-TMDD model.
# Constants, the @model block and the simulation truth only - no printing,
# no data reading. Included by 01_model_check.jl (CHECK 0) and 02_fit_one.jl.
#
#   STATE UNITS (as in R): depot is an AMOUNT (nmol); ctot, cp and rtot are
#   CONCENTRATIONS (nM). rtot starts at r0, not at zero.
#   M3: dv is at the LLOQ for below-limit records (R/36); censored_latent
#   with lower = LLOQ gives Beal's M3.
# ===========================================================================

using Pumas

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
