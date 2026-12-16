#!/usr/bin/env python3
"""Cushing's Syndrome QSP model - independent Python (SciPy) reference implementation.

This file is the specification against which `cs_mrgsolve_model.R` is checked.
Both implement exactly the same 30-state ODE system; `cs_validation_check.R`
compares the two trajectory-by-trajectory.

Units
-----
time            h (t = 0 is midnight, 00:00 clock time)
CRH             pg/mL
ACTH            pg/mL
cortisol        ug/dL (serum TOTAL cortisol; free cortisol is algebraic)
11-deoxycortisol ug/dL
DHEAS           ug/dL
adrenal mass    relative (1 = healthy)
tumour mass     relative (1 = at diagnosis)
UFC             ug (accumulator; daily UFC = 24 h increment)
glucose         mmol/L      insulin  uU/mL
VAT, muscle     kg          BMD      g/cm2 (T = (BMD - 1.0)/0.12)
SBP             mmHg        K+       mmol/L
drug amounts    mg (depot / central / peripheral); concentrations = A/V

Written 2026-12-16 during the scheduled validation of `cushings-syndrome/`.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------------------
# state index map
# ----------------------------------------------------------------------------
NAMES = [
    "CRH", "ACTH", "CORT", "S11D", "DHEAS", "ADR", "ACTHL", "TUMOR", "PITCAP", "GRACT", "GRL", "UFC_ACC",
    "GLU", "INS", "VAT", "MUS", "BMD", "SBP", "KPL", "HC_D",
    "PAS_D", "PAS_C", "PAS_P", "OSI_D", "OSI_C", "MET_D", "MET_C",
    "KET_D", "KET_C", "MIF_D", "MIF_C", "MIF_P", "CAB_D", "CAB_C",
]
IDX = {n: i for i, n in enumerate(NAMES)}
NST = len(NAMES)

# ----------------------------------------------------------------------------
# parameters
# ----------------------------------------------------------------------------
P = dict(
    # --- aetiology switches -------------------------------------------------
    CS_type=1.0,      # 0 healthy, 1 Cushing disease, 2 ectopic ACTH, 3 adrenal adenoma
    # --- CRH ----------------------------------------------------------------
    k_CRH=9.0,        # pg/mL/h  maximal CRH secretion
    kd_CRH=1.0,       # 1/h      CRH degradation (t1/2 ~42 min)
    A1=1.2504,          # 1st harmonic amplitude of the circadian CRH drive
    phi1=6.2473,         # h  phase of the 1st harmonic
    A2=-0.3892,          # 2nd harmonic amplitude
    phi2=-0.6326,         # h  phase of the 2nd harmonic
    IC50_CRH=1.0,     # GR activity giving 50% suppression of CRH (1 = healthy mean)
    nFB=2.0,
    # --- ACTH ---------------------------------------------------------------
    k_ACTH=36.147,      # (pg/mL)/h per (pg/mL) CRH
    kd_ACTH=4.0,      # 1/h  plasma ACTH t1/2 ~10 min
    IC50_ACTH=1.0,
    cap_IC50=1.00,    # chronic GR exposure giving half suppression of eutopic corticotrophs
    cap_n=8.0,
    k_cap_dn=0.004,   # 1/h  suppression of eutopic corticotroph capacity (t1/2 ~7 d)
    k_cap_up=0.0002,  # 1/h  recovery of eutopic corticotroph capacity (t1/2 ~144 d)
    k_tum=448.0,       # pg/mL/h  corticotroph adenoma ACTH secretion (CD)
    IC50_tum=1.8,     # GR activity for 50% suppression of tumour ACTH (resistant)
    k_ect=800.0,       # pg/mL/h  ectopic ACTH secretion (feedback independent)
    f_ect_pas=0.35,   # fraction of ectopic secretion that is SSTR5-sensitive
    # --- adrenal ------------------------------------------------------------
    k_ACTHL=0.03,     # 1/h  low-pass of plasma ACTH driving adrenal mass (t1/2 ~23 h)
    k_ADR=0.030,      # 1/h   adrenal functional involution (t1/2 ~23 h)
    k_ADR_up=0.0008,  # 1/h   adrenal regrowth rate (t1/2 ~36 d; slower than involution)
    ADR_pow=0.5,      # mass scales with (ACTH/ACTH_n)^ADR_pow
    ACTH_n=20.0,      # pg/mL reference (healthy 24 h mean)
    ADR_max=3.0,
    ADR_ref=1.0,      # healthy value of the adrenal-mass state (reporting only)
    Vmax_P=10.20,      # ug/dL/h maximal 11-deoxycortisol production
    Km_A=25.0,        # pg/mL   ACTH Km for steroidogenesis
    AUTO=9.0,         # ug/dL/h autonomous (ACTH-independent) precursor flux - adrenal adenoma
    k_11b1=9.0,       # 1/h     CYP11B1 conversion 11-deoxycortisol -> cortisol
    kel_S=3.0,        # 1/h     other clearance of 11-deoxycortisol
    k_DHEA=17.1,      # ug/dL/h DHEAS production scale
    Km_A_D=10.0,      # pg/mL ACTH Km of the zona reticularis (DHEAS)
    kel_DHEA=0.055,   # 1/h     DHEAS t1/2 ~12.6 h
    # --- cortisol binding / disposition (Coolens 1987 free-cortisol equation) -
    CBG=700.0,        # nmol/L
    Kd_CBG=33.3,      # nmol/L
    N_alb=1.74,       # albumin (non-specific) binding coefficient
    kel_F=5.70,       # 1/h  metabolic clearance acting on FREE cortisol
    V_cort=20.0,      # L    cortisol distribution volume (for exogenous HC)
    CL_u=2.78,        # ug/h per (ug/dL) free  -> urinary free cortisol
    # --- GR -----------------------------------------------------------------
    Kd_GR=0.18,       # ug/dL free cortisol for half GR occupancy (~5 nmol/L)
    Ki_mife=0.35,     # ug/mL mifepristone for competitive GR blockade
    k_GR=0.35,        # 1/h   GR signal turnover (tissue lag ~2 h)
    k_GRL=0.02,       # 1/h   chronic (remodelling) GR exposure signal, t1/2 ~35 h
    GR_ref=0.6562,    # healthy 24 h mean GR occupancy (normalisation constant)
    # --- metabolic ----------------------------------------------------------
    kin_g=1.04, kout_g=0.20, GLU_n=5.2, Eg=1.00, Er_ir=1.09,
    kin_i=2.10, kout_i=0.30, INS_n=7.0, Ei=1.02, p_ins=2.0,
    kin_v=0.0009, kout_v=0.0003, Ev=1.73,
    kin_m=0.0120, kout_m=0.0004, Em=0.406,
    kform=0.00012, kres=0.00012, Ef=0.175, Erb=0.175,
    kin_b=0.48, kout_b=0.004, Eb=0.159, Eb_mr=0.0171, Ek=0.08,
    kin_K=0.42, kout_K=0.10, K_n=4.2, w_F=0.0200, w_S=0.0185,
    Fr_n=0.437,        # ug/dL healthy 24 h mean FREE cortisol
    S_n=0.276,         # ug/dL healthy 24 h mean 11-deoxycortisol
    # --- hydrocortisone replacement ----------------------------------------
    ka_hc=2.0, F_hc=0.95,
    # --- pasireotide s.c. ---------------------------------------------------
    ka_pas=3.0, CL_pas=7.6, V_pas=60.0, Q_pas=8.0, V2_pas=120.0,
    Emax_pas=0.80, EC50_pas=2.5, nH_pas=1.0,
    Emax_pas_ins=0.65, EC50_pas_ins=4.0,
    # --- osilodrostat -------------------------------------------------------
    ka_osi=1.5, CL_osi=17.0, V_osi=100.0,
    Emax_osi=0.97, EC50_osi=1.5, nH_osi=1.3,
    # --- metyrapone ---------------------------------------------------------
    ka_met=2.5, CL_met=40.0, V_met=100.0,
    Emax_met=0.95, EC50_met=0.30, nH_met=1.0,
    # --- ketoconazole -------------------------------------------------------
    ka_ket=1.2, CL_ket=10.0, V_ket=80.0,
    Emax_ket=0.75, EC50_ket=3.0, nH_ket=1.5,       # CYP11B1
    Emax_ket17=0.80, EC50_ket17=2.0,               # CYP17A1 / CYP11A1 (upstream)
    # --- mifepristone -------------------------------------------------------
    ka_mif=0.60, CL_mif=4.0, V_mif=200.0, Q_mif=6.0, V2_mif=300.0,
    # --- cabergoline --------------------------------------------------------
    ka_cab=0.80, CL_cab=6.0, V_cab=600.0,
    Emax_cab=0.45, EC50_cab=0.4,
)

HEALTHY_OVERRIDES = dict(CS_type=0.0)


def free_cortisol(total_ugdL: float, p: dict) -> float:
    """Coolens free-cortisol equation, ug/dL in -> ug/dL out."""
    T = max(total_ugdL, 0.0) * 27.59                      # nmol/L
    a = 1.0 + p["N_alb"]
    b = a * p["Kd_CBG"] + p["CBG"] - T
    c = -T * p["Kd_CBG"]
    fr = (-b + math.sqrt(b * b - 4.0 * a * c)) / (2.0 * a)
    return fr / 27.59


def hill(c, emax, ec50, n=1.0):
    if c <= 0.0:
        return 0.0
    cn = c ** n
    return emax * cn / (ec50 ** n + cn)


def rhs(t, y, p):
    s = {n: y[i] for i, n in enumerate(NAMES)}
    d = np.zeros(NST)

    # ---- drug concentrations ------------------------------------------------
    C_pas = s["PAS_C"] / p["V_pas"] * 1000.0      # mg/L*1000 = ug/L = ng/mL
    C_osi = s["OSI_C"] / p["V_osi"] * 1000.0      # ng/mL
    C_met = s["MET_C"] / p["V_met"]               # mg/L = ug/mL
    C_ket = s["KET_C"] / p["V_ket"]               # ug/mL
    C_mif = s["MIF_C"] / p["V_mif"]               # ug/mL
    C_cab = s["CAB_C"] / p["V_cab"] * 1000.0      # ng/mL

    E_pas = hill(C_pas, p["Emax_pas"], p["EC50_pas"], p["nH_pas"])
    E_pas_ins = hill(C_pas, p["Emax_pas_ins"], p["EC50_pas_ins"])
    E_cab = hill(C_cab, p["Emax_cab"], p["EC50_cab"])
    E_osi = hill(C_osi, p["Emax_osi"], p["EC50_osi"], p["nH_osi"])
    E_met = hill(C_met, p["Emax_met"], p["EC50_met"], p["nH_met"])
    E_ket = hill(C_ket, p["Emax_ket"], p["EC50_ket"], p["nH_ket"])
    E_ket17 = hill(C_ket, p["Emax_ket17"], p["EC50_ket17"])
    # CYP11B1 blockade: Bliss independence of the three inhibitors
    inh_11b1 = 1.0 - (1.0 - E_osi) * (1.0 - E_met) * (1.0 - E_ket)

    # ---- cortisol binding, GR occupancy ------------------------------------
    Fr = free_cortisol(s["CORT"], p)
    Kd_app = p["Kd_GR"] * (1.0 + C_mif / p["Ki_mife"])
    occ = Fr / (Kd_app + Fr)
    X = s["GRACT"] / p["GR_ref"]                  # 1.0 in health

    # ---- HPA ---------------------------------------------------------------
    circ = max(0.0, 1.0 + p["A1"] * math.cos(2.0 * math.pi * (t - p["phi1"]) / 24.0)
               + p["A2"] * math.cos(4.0 * math.pi * (t - p["phi2"]) / 24.0))
    FB_CRH = 1.0 / (1.0 + (X / p["IC50_CRH"]) ** p["nFB"])
    FB_ACTH = 1.0 / (1.0 + (X / p["IC50_ACTH"]) ** p["nFB"])
    FB_TUM = 1.0 / (1.0 + (X / p["IC50_tum"]) ** p["nFB"])

    S_tum = 0.0
    if p["CS_type"] == 1.0:
        S_tum = p["k_tum"] * s["TUMOR"] * FB_TUM * (1.0 - E_pas) * (1.0 - E_cab)
    elif p["CS_type"] == 2.0:
        S_tum = p["k_ect"] * s["TUMOR"] * (1.0 - p["f_ect_pas"] * E_pas)

    d[IDX["CRH"]] = p["k_CRH"] * circ * FB_CRH - p["kd_CRH"] * s["CRH"]
    d[IDX["ACTH"]] = (p["k_ACTH"] * s["CRH"] * FB_ACTH * s["PITCAP"] + S_tum
                      - p["kd_ACTH"] * s["ACTH"])

    # eutopic corticotroph secretory capacity: silenced by chronic hypercortisolism,
    # slow to recover - this is what makes post-operative adrenal insufficiency last
    XL = s["GRL"] / p["GR_ref"]
    cap_t = min(1.0, (1.0 + (1.0 / p["cap_IC50"]) ** p["cap_n"])
                / (1.0 + (max(XL, 0.0) / p["cap_IC50"]) ** p["cap_n"]))
    d[IDX["PITCAP"]] = ((p["k_cap_up"] if cap_t > s["PITCAP"] else p["k_cap_dn"])
                        * (cap_t - s["PITCAP"]))

    # ---- adrenal -----------------------------------------------------------
    d[IDX["ACTHL"]] = p["k_ACTHL"] * (s["ACTH"] - s["ACTHL"])
    adr_target = min((max(s["ACTHL"], 1e-6) / p["ACTH_n"]) ** p["ADR_pow"], p["ADR_max"])
    k_adr = p["k_ADR_up"] if adr_target > s["ADR"] else p["k_ADR"]
    d[IDX["ADR"]] = k_adr * (adr_target - s["ADR"])

    acth_frac = s["ACTH"] / (p["Km_A"] + s["ACTH"])
    auto = p["AUTO"] if p["CS_type"] == 3.0 else 0.0
    Pflux = (p["Vmax_P"] * s["ADR"] * acth_frac + auto) * (1.0 - E_ket17)
    conv = p["k_11b1"] * (1.0 - inh_11b1) * s["S11D"]

    d[IDX["S11D"]] = Pflux - conv - p["kel_S"] * s["S11D"]
    acth_frac_D = s["ACTH"] / (p["Km_A_D"] + s["ACTH"])
    d[IDX["DHEAS"]] = (p["k_DHEA"] * math.sqrt(max(s["ADR"], 0.0) / p["ADR_ref"])
                       * acth_frac_D * (1.0 - E_ket17)
                       - p["kel_DHEA"] * s["DHEAS"])

    hc_in = p["ka_hc"] * s["HC_D"] * p["F_hc"] * 100.0 / p["V_cort"]  # mg -> ug/dL
    d[IDX["HC_D"]] = -p["ka_hc"] * s["HC_D"]
    d[IDX["CORT"]] = conv + hc_in - p["kel_F"] * Fr

    d[IDX["TUMOR"]] = 0.0
    d[IDX["GRACT"]] = p["k_GR"] * (occ - s["GRACT"])
    d[IDX["GRL"]] = p["k_GRL"] * (s["GRACT"] - s["GRL"])
    d[IDX["UFC_ACC"]] = p["CL_u"] * Fr

    # ---- clinical modules --------------------------------------------------
    # chronic GR exposure drives every remodelling process; exponential effect
    # terms keep all gains strictly positive for any fx (no sign flips).
    fx = max(s["GRL"] / p["GR_ref"] - 1.0, -0.95)
    d[IDX["GLU"]] = (p["kin_g"] * math.exp(p["Eg"] * fx)
                     - p["kout_g"] * s["GLU"] * (s["INS"] / p["INS_n"])
                     * math.exp(-p["Er_ir"] * fx))
    d[IDX["INS"]] = (p["kin_i"] * (s["GLU"] / p["GLU_n"]) ** p["p_ins"]
                     * math.exp(p["Ei"] * fx) * (1.0 - E_pas_ins)
                     - p["kout_i"] * s["INS"])
    d[IDX["VAT"]] = p["kin_v"] * math.exp(p["Ev"] * fx) - p["kout_v"] * s["VAT"]
    d[IDX["MUS"]] = p["kin_m"] - p["kout_m"] * math.exp(p["Em"] * fx) * s["MUS"]
    d[IDX["BMD"]] = (p["kform"] * math.exp(-p["Ef"] * fx)
                     - p["kres"] * math.exp(p["Erb"] * fx) * s["BMD"])

    mr = (p["w_F"] * max(Fr - p["Fr_n"], 0.0) / p["Fr_n"]
          + p["w_S"] * max(s["S11D"] - p["S_n"], 0.0) / p["S_n"])
    d[IDX["KPL"]] = p["kin_K"] - p["kout_K"] * s["KPL"] * (1.0 + mr)
    # blood pressure: GR-mediated + mineralocorticoid (free cortisol spilling
    # over 11beta-HSD2 onto MR) + a hypokalaemia term
    mr_bp = min(max(Fr / p["Fr_n"] - 1.0, 0.0), 8.0)
    d[IDX["SBP"]] = (p["kin_b"] * math.exp(p["Eb"] * fx + p["Eb_mr"] * mr_bp
                                           + p["Ek"] * max(p["K_n"] - s["KPL"], 0.0))
                     - p["kout_b"] * s["SBP"])

    # ---- drug PK -----------------------------------------------------------
    d[IDX["PAS_D"]] = -p["ka_pas"] * s["PAS_D"]
    d[IDX["PAS_C"]] = (p["ka_pas"] * s["PAS_D"]
                       - (p["CL_pas"] + p["Q_pas"]) / p["V_pas"] * s["PAS_C"]
                       + p["Q_pas"] / p["V2_pas"] * s["PAS_P"])
    d[IDX["PAS_P"]] = (p["Q_pas"] / p["V_pas"] * s["PAS_C"]
                       - p["Q_pas"] / p["V2_pas"] * s["PAS_P"])
    d[IDX["OSI_D"]] = -p["ka_osi"] * s["OSI_D"]
    d[IDX["OSI_C"]] = p["ka_osi"] * s["OSI_D"] - p["CL_osi"] / p["V_osi"] * s["OSI_C"]
    d[IDX["MET_D"]] = -p["ka_met"] * s["MET_D"]
    d[IDX["MET_C"]] = p["ka_met"] * s["MET_D"] - p["CL_met"] / p["V_met"] * s["MET_C"]
    d[IDX["KET_D"]] = -p["ka_ket"] * s["KET_D"]
    d[IDX["KET_C"]] = p["ka_ket"] * s["KET_D"] - p["CL_ket"] / p["V_ket"] * s["KET_C"]
    d[IDX["MIF_D"]] = -p["ka_mif"] * s["MIF_D"]
    d[IDX["MIF_C"]] = (p["ka_mif"] * s["MIF_D"]
                       - (p["CL_mif"] + p["Q_mif"]) / p["V_mif"] * s["MIF_C"]
                       + p["Q_mif"] / p["V2_mif"] * s["MIF_P"])
    d[IDX["MIF_P"]] = (p["Q_mif"] / p["V_mif"] * s["MIF_C"]
                       - p["Q_mif"] / p["V2_mif"] * s["MIF_P"])
    d[IDX["CAB_D"]] = -p["ka_cab"] * s["CAB_D"]
    d[IDX["CAB_C"]] = p["ka_cab"] * s["CAB_D"] - p["CL_cab"] / p["V_cab"] * s["CAB_C"]
    return d


INIT = dict(CRH=1.0, ACTH=20.0, CORT=10.0, S11D=0.2, DHEAS=150.0, ADR=1.0,
            ACTHL=20.0, TUMOR=1.0, PITCAP=1.0, GRACT=0.656, GRL=0.656, UFC_ACC=0.0, GLU=5.2, INS=7.0, VAT=3.0,
            MUS=30.0, BMD=1.0, SBP=120.0, KPL=4.2, HC_D=0.0)


def y0(**over):
    y = np.zeros(NST)
    for k, v in INIT.items():
        y[IDX[k]] = v
    for k, v in over.items():
        y[IDX[k]] = v
    return y


def simulate(p, y_init, t_end, doses=(), dt=0.25, rtol=1e-8, atol=1e-10,
             t_start=0.0, max_step=2.0):
    """doses: iterable of (time_h, state_name, amount) bolus inputs."""
    events = sorted(doses, key=lambda d: d[0])
    tout = np.arange(t_start, t_end + 1e-9, dt)
    y = np.array(y_init, dtype=float)
    res_t, res_y = [], []
    breaks = sorted({0.0, t_end} | {e[0] for e in events if 0.0 <= e[0] <= t_end})
    for i in range(len(breaks) - 1):
        t0, t1 = breaks[i], breaks[i + 1]
        for (te, nm, amt) in events:
            if abs(te - t0) < 1e-12:
                y[IDX[nm]] += amt
        grid = tout[(tout >= t0 - 1e-9) & (tout <= t1 + 1e-9)]
        sol = solve_ivp(rhs, (t0, t1), y, args=(p,),
                        t_eval=(grid if len(grid) else None),
                        method="LSODA", rtol=rtol, atol=atol, max_step=max_step)
        res_t.append(sol.t)
        res_y.append(sol.y)
        y = sol.y[:, -1].copy()
    for (te, nm, amt) in events:
        if abs(te - t_end) < 1e-12:
            y[IDX[nm]] += amt
    T = np.concatenate(res_t)
    Y = np.concatenate(res_y, axis=1)
    # keep the LAST record at each time point, i.e. the post-dose state, which
    # is the convention mrgsolve uses for its output records
    rt = np.round(T, 9)
    last = {}
    for j, t in enumerate(rt):
        last[t] = j
    keep = np.array([last[t] for t in sorted(last)])
    return T[keep], Y[:, keep]


def derived(T, Y, p):
    """Return dict of derived outputs (free cortisol, UFC/24 h, T-score ...)."""
    cort = Y[IDX["CORT"]]
    fr = np.array([free_cortisol(c, p) for c in cort])
    out = dict(
        time=T, cortisol=cort, free=fr, ACTH=Y[IDX["ACTH"]],
        S11D=Y[IDX["S11D"]], DHEAS=Y[IDX["DHEAS"]], ADR=Y[IDX["ADR"]],
        GR=Y[IDX["GRACT"]] / p["GR_ref"], glucose=Y[IDX["GLU"]],
        insulin=Y[IDX["INS"]], VAT=Y[IDX["VAT"]], muscle=Y[IDX["MUS"]],
        Tscore=(Y[IDX["BMD"]] - 1.0) / 0.12, SBP=Y[IDX["SBP"]],
        K=Y[IDX["KPL"]], UFC_ACC=Y[IDX["UFC_ACC"]],
        LNSC=np.interp(T % 24.0, [0, 24], [0, 0]) * 0 + fr * 27.59 * 0.11,
    )
    return out


def daily_ufc(T, Y, day):
    """UFC excreted on `day` (0-based) = 24 h increment of the accumulator."""
    a = np.interp(24.0 * day, T, Y[IDX["UFC_ACC"]])
    b = np.interp(24.0 * (day + 1), T, Y[IDX["UFC_ACC"]])
    return b - a


def day_mean(T, Y, idx, day):
    m = (T >= 24.0 * day) & (T <= 24.0 * (day + 1))
    return float(np.trapezoid(Y[idx][m], T[m]) / 24.0)


def steady_state(p, y_init=None, days=400, dt=0.25, rtol=1e-8, atol=1e-10):
    """Run to a periodic (24 h) steady state; return (T, Y) of the last 2 days."""
    yi = np.array(y0() if y_init is None else y_init, dtype=float)
    burn = 24.0 * max(days - 2, 0)
    if burn > 0:
        sol = solve_ivp(rhs, (0.0, burn), yi, args=(p,), method="LSODA",
                        rtol=rtol, atol=atol, max_step=2.0)
        yi = sol.y[:, -1].copy()
    T, Y = simulate(p, yi, 48.0, dt=dt, rtol=rtol, atol=atol)
    return T, Y, Y[:, -1]


def params(**over):
    p = dict(P)
    p.update(over)
    return p


SCENARIOS = {
    # name: (parameter overrides, drug depot, dose mg, interval h, days)
    "healthy":      (dict(CS_type=0.0), None, 0.0, 24.0, 2),
    "cushing":      (dict(CS_type=1.0), None, 0.0, 24.0, 2),
    "ectopic":      (dict(CS_type=2.0), None, 0.0, 24.0, 2),
    "adenoma":      (dict(CS_type=3.0), None, 0.0, 24.0, 2),
    "osilodrostat": (dict(CS_type=1.0), "OSI_D", 2.0, 12.0, 84),
    "metyrapone":   (dict(CS_type=1.0), "MET_D", 500.0, 6.0, 84),
    "ketoconazole": (dict(CS_type=1.0), "KET_D", 400.0, 8.0, 84),
    "pasireotide":  (dict(CS_type=1.0), "PAS_D", 0.6, 12.0, 84),
    "mifepristone": (dict(CS_type=1.0), "MIF_D", 600.0, 24.0, 84),
    "cabergoline":  (dict(CS_type=1.0), "CAB_D", 3.0, 168.0, 84),
    "hydrocortisone": (dict(CS_type=0.0), "HC_D", 20.0, 24.0, 3),
}


def baseline_state(p, days=500):
    _, _, ye = steady_state(p, y_init=y0(), days=days, dt=1.0,
                            rtol=1e-8, atol=1e-10)
    return ye


def run_scenario(name, days=None, dt=1.0, surgery=False):
    over, depot, dose, ii, nd = SCENARIOS[name]
    nd = days or nd
    p = params(**over)
    y = baseline_state(p)
    if surgery:
        y = y.copy()
        y[IDX["TUMOR"]] = 0.0
    doses = []
    if depot:
        t = 0.0
        while t < nd * 24.0 - 1e-9:
            doses.append((t, depot, dose))
            t += ii
    T, Y = simulate(p, y, nd * 24.0, doses=doses, dt=dt, rtol=1e-8, atol=1e-10)
    return p, T, Y


def export(path, names=None, days=None):
    import csv
    names = names or list(SCENARIOS)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["scenario", "time"] + NAMES + ["free", "UFC_day"])
        for nm in names:
            surg = nm == "surgery"
            key = "cushing" if surg else nm
            p, T, Y = run_scenario(key, days=(540 if surg else days),
                                   dt=(6.0 if surg else 1.0), surgery=surg)
            for j, t in enumerate(T):
                fr = free_cortisol(Y[IDX["CORT"], j], p)
                w.writerow([nm, f"{t:.6f}"] + [f"{v:.10g}" for v in Y[:, j]]
                           + [f"{fr:.10g}", f"{p['CL_u'] * fr * 24.0:.10g}"])


if __name__ == "__main__":
    import json
    import sys

    if len(sys.argv) > 2 and sys.argv[1] == "export":
        export(sys.argv[2], names=(list(SCENARIOS) + ["surgery"]))
        print("exported", sys.argv[2])
        raise SystemExit(0)

    def summarise(label, p, extra_init=None, days=400):
        T, Y, yend = steady_state(p, y_init=y0(**(extra_init or {})), days=days)
        fr = np.array([free_cortisol(c, p) for c in Y[IDX["CORT"]]])
        ufc = daily_ufc(T, Y, 0)
        i8 = int(np.argmin(np.abs(T - 8.0)))
        i0 = int(np.argmin(np.abs(T - 24.0)))
        row = dict(
            scenario=label,
            cort_mean=round(day_mean(T, Y, IDX["CORT"], 0), 2),
            cort_0800=round(float(Y[IDX["CORT"]][i8]), 2),
            cort_2400=round(float(Y[IDX["CORT"]][i0]), 2),
            free_mean=round(float(np.trapezoid(fr[T <= 24], T[T <= 24]) / 24.0), 3),
            UFC=round(float(ufc), 1),
            ACTH_mean=round(day_mean(T, Y, IDX["ACTH"], 0), 1),
            ACTH_0800=round(float(Y[IDX["ACTH"]][i8]), 1),
            S11D=round(day_mean(T, Y, IDX["S11D"], 0), 2),
            DHEAS=round(day_mean(T, Y, IDX["DHEAS"], 0), 0),
            ADR=round(float(Y[IDX["ADR"]][-1]), 2),
            GR=round(day_mean(T, Y, IDX["GRACT"], 0) / p["GR_ref"], 3),
            glucose=round(float(Y[IDX["GLU"]][-1]), 2),
            insulin=round(float(Y[IDX["INS"]][-1]), 1),
            VAT=round(float(Y[IDX["VAT"]][-1]), 2),
            muscle=round(float(Y[IDX["MUS"]][-1]), 1),
            Tscore=round((float(Y[IDX["BMD"]][-1]) - 1.0) / 0.12, 2),
            SBP=round(float(Y[IDX["SBP"]][-1]), 1),
            K=round(float(Y[IDX["KPL"]][-1]), 2),
        )
        return row, yend

    rows = []
    r, _ = summarise("healthy", params(CS_type=0.0))
    rows.append(r)
    r, _ = summarise("cushing-disease", params(CS_type=1.0))
    rows.append(r)
    r, _ = summarise("ectopic-ACTH", params(CS_type=2.0))
    rows.append(r)
    r, _ = summarise("adrenal-adenoma", params(CS_type=3.0, AUTO=4.5))
    rows.append(r)
    for r in rows:
        print(json.dumps(r))
