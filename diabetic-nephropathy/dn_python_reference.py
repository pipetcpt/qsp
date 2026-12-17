#!/usr/bin/env python3
"""Independent Python reference implementation of the Diabetic Nephropathy QSP
model (dn_mrgsolve_model.R, v1.1).

Written from the model documentation rather than by transcribing the C++ in the
mrgsolve `$ODE` block, so that agreement between the two is evidence that the R
model integrates the system it claims to.  Run it after the R model:

    DN_RUN=0 Rscript -e 'source("dn_mrgsolve_model.R");
        for (sc in dn_scenarios) write.csv(dn_simulate(sc, 1095, 7),
            paste0("/tmp/dn_R_", sc, ".csv"), row.names = FALSE)'
    python3 -I dn_python_reference.py --compare /tmp

Without --compare it just prints its own 3-year endpoints.

Requires numpy and scipy.
"""
import argparse
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

# --------------------------------------------------------------------------
# Parameters — identical values to $PARAM in dn_mrgsolve_model.R v1.1
# --------------------------------------------------------------------------
P = dict(
    # PK (1/day, L, L/day)
    ka_acei=6.0, V_acei=90.0, CL_acei=136.0, F_acei=0.37, keo_acei=6.0,
    ka_arb=10.0, V_arb=56.0, CL_arb=103.0, F_arb=0.14, keo_arb=4.0,
    ka_sglt2=8.0, V_sglt2=74.0, CL_sglt2=255.0, F_sglt2=0.78, keo_sglt2=3.0,
    ka_fine=12.0, V_fine=52.0, CL_fine=346.0, F_fine=0.44, keo_fine=1.0,
    # PD
    Emax_acei=0.95, EC50_acei=1.5, Emax_arb=0.95, EC50_arb=40.0,
    Emax_sglt2=0.70, EC50_sglt2=10.0, Emax_fine=0.90, EC50_fine=12.0,
    # glycaemia
    BG_base=8.5, kBG=1.0, g_sglt2=0.18,
    HbA1c_base=8.2, kHb=0.025, s_hb=0.55,
    AGE_ss=3.0, kAGE_out=0.000548, AGE_hill=1.5,
    # RAAS
    AngII_base=1.0, kAng=24.0, acei_max=0.70, arb_rise=0.45, arb_max=0.92,
    # haemodynamics
    Pglo_ref=52.0, Pglo_norm=42.0, kP_AT1=4.033, kP_hyper=1.034,
    dPmax=11.12, dP50=5.340,
    h50_hyper=2.997, dP_sglt2=10.88, GFR0_ref=55.0,
    # ROS / inflammation / TGF
    kROS=1.0, wR_BG=0.80, wR_AGE=1.400, wR_AT1=0.30, wR_TGF=0.25,
    kINF=0.1429, wI_AT1=0.50, wI_ROS=0.50, wI_AGE=0.30, fin_inf=0.350,
    kTGF=0.10, wT_AT1=0.32, wT_ROS=0.30, wT_INF=0.35, wT_AGE=0.950,
    fin_tgf=0.314, sg_tgf=0.600,
    kECM=0.00333,
    # podocytes / albuminuria
    aP_Pglo=1.01e-6, aP_TGF=2.00e-5, aP_ROS=5.00e-6, kPod_rep=1.0e-5,
    UACR_base=300.0, kUACR=0.0714, bPod=0.1029, bP=0.1087, bT=0.0500,
    bF=0.5955, UACR_max=15000.0,
    # tubules / fibrosis
    kTub0=1.2e-4, aT_UACR=2.5e-4, aT_INF=3.0e-4, hyp_sglt2=0.797,
    kTub_rep=2.0e-4,
    kFib_in=2.0e-4, wF_TGF=1.0, wF_Tub=3.0, kFib_out=0.002, Fib_base=0.10,
    fin_fib=0.129,
    # GFR
    GFR_0=55.0, GFR_floor=4.0, ECM_hlt=0.35, Fib_hlt=0.03,
    g0_age=0.00274, gE_ECM=0.00792, gF_Fib=0.00200, gPod=0.00500,
    kh_gfr=0.10, gh_Pglo=1.009,
    # BP / K
    SBP_base=145.0, kBP=0.20, a_acei=12.0, a_arb=13.0, a_sglt2=6.5, a_fine=5.0,
    K_base=4.40, kK=0.20, kK_acei=0.20, kK_arb=0.20, kK_fine=0.38,
    kK_sglt2=0.15, kK_gfr=0.04,
)

NAMES = ["GI_acei", "CE_acei", "EF_acei", "GI_arb", "CE_arb", "EF_arb",
         "GI_sglt2", "CE_sglt2", "EF_sglt2", "GI_fine", "CE_fine", "EF_fine",
         "BG", "HbA1c", "AGE_c", "AngII_c", "ROS_c", "INF_c", "TGF_c",
         "ECM_c", "Pod_c", "UACR_c", "Tub_c", "Fib_c", "GFR_str", "hGFR",
         "SBP_c", "K_c", "TRT_on"]
IX = {n: i for i, n in enumerate(NAMES)}
N = len(NAMES)


def y0(p=P):
    y = np.zeros(N)
    y[IX["BG"]] = p["BG_base"]
    y[IX["HbA1c"]] = p["HbA1c_base"]
    y[IX["AGE_c"]] = 1.0
    y[IX["AngII_c"]] = p["AngII_base"]
    y[IX["ROS_c"]] = 1.0
    y[IX["INF_c"]] = 1.0
    y[IX["TGF_c"]] = 1.0
    y[IX["ECM_c"]] = 1.0
    y[IX["Pod_c"]] = 1.0
    y[IX["UACR_c"]] = p["UACR_base"]
    y[IX["Tub_c"]] = 1.0
    y[IX["Fib_c"]] = p["Fib_base"]
    y[IX["GFR_str"]] = p["GFR_0"]
    y[IX["hGFR"]] = 0.0
    y[IX["SBP_c"]] = p["SBP_base"]
    y[IX["K_c"]] = p["K_base"]
    return y


def rhs(t, y, p=P):
    d = np.zeros(N)
    g = lambda n: y[IX[n]]

    # ---- PK -------------------------------------------------------------
    for drug in ("acei", "arb", "sglt2", "fine"):
        gi, ce, ef = IX["GI_" + drug], IX["CE_" + drug], IX["EF_" + drug]
        ka, V, CL = p["ka_" + drug], p["V_" + drug], p["CL_" + drug]
        d[gi] = -ka * y[gi]
        d[ce] = ka * y[gi] - (CL / V) * y[ce]
        Cp = y[ce] / V * 1000.0
        d[ef] = p["keo_" + drug] * (Cp - y[ef])

    E = {}
    for drug in ("acei", "arb", "sglt2", "fine"):
        ce_conc = y[IX["EF_" + drug]]
        E[drug] = p["Emax_" + drug] * ce_conc / (p["EC50_" + drug] + ce_conc)

    d[IX["TRT_on"]] = 1.0 if sum(E.values()) > 0.01 else 0.0

    # ---- glycaemia ------------------------------------------------------
    BG_t = p["BG_base"] * (1.0 - p["g_sglt2"] * E["sglt2"])
    d[IX["BG"]] = p["kBG"] * (BG_t - g("BG"))
    HbA1c_t = p["HbA1c_base"] + p["s_hb"] * (g("BG") - p["BG_base"])
    d[IX["HbA1c"]] = p["kHb"] * (HbA1c_t - g("HbA1c"))

    # ---- AGE ------------------------------------------------------------
    drive = (g("BG") / p["BG_base"]) ** p["AGE_hill"]
    d[IX["AGE_c"]] = p["kAGE_out"] * (p["AGE_ss"] * drive - g("AGE_c"))

    # ---- RAAS -----------------------------------------------------------
    AngII_t = (p["AngII_base"] * (1.0 - p["acei_max"] * E["acei"])
               * (1.0 + p["arb_rise"] * E["arb"]))
    d[IX["AngII_c"]] = p["kAng"] * (AngII_t - g("AngII_c"))
    AT1 = g("AngII_c") * (1.0 - p["arb_max"] * E["arb"])

    # ---- glomerular pressure (saturating hyperfiltration) ---------------
    gstr = max(g("GFR_str"), p["GFR_floor"])
    hyper_raw = p["GFR0_ref"] / gstr - 1.0
    hyper = hyper_raw / (hyper_raw + p["h50_hyper"])
    dP_raw = p["kP_AT1"] * (p["AngII_base"] - AT1) + p["dP_sglt2"] * E["sglt2"]
    dP_eff = (p["dPmax"] * dP_raw / (dP_raw + p["dP50"])) if dP_raw > 0 else dP_raw
    Pglo = p["Pglo_ref"] + p["kP_hyper"] * hyper - dP_eff
    Pglo_exc = max(Pglo - p["Pglo_norm"], 0.0)

    # ---- ROS / inflammation / TGF ---------------------------------------
    ROS_t = max(1.0 + p["wR_BG"] * (g("BG") / p["BG_base"] - 1.0)
                + p["wR_AGE"] * (g("AGE_c") - 1.0)
                + p["wR_AT1"] * (AT1 - p["AngII_base"])
                + p["wR_TGF"] * (g("TGF_c") - 1.0), 0.05)
    d[IX["ROS_c"]] = p["kROS"] * (ROS_t - g("ROS_c"))

    INF_t = max((1.0 + p["wI_AT1"] * (AT1 - p["AngII_base"])
                 + p["wI_ROS"] * (g("ROS_c") - 1.0)
                 + p["wI_AGE"] * (g("AGE_c") - 1.0))
                * (1.0 - p["fin_inf"] * E["fine"]), 0.05)
    d[IX["INF_c"]] = p["kINF"] * (INF_t - g("INF_c"))

    TGF_t = max((1.0 + p["wT_AT1"] * (AT1 - p["AngII_base"])
                 + p["wT_ROS"] * (g("ROS_c") - 1.0)
                 + p["wT_INF"] * (g("INF_c") - 1.0)
                 + p["wT_AGE"] * (g("AGE_c") - 1.0))
                * (1.0 - p["fin_tgf"] * E["fine"])
                * (1.0 - p["sg_tgf"] * E["sglt2"]), 0.05)
    d[IX["TGF_c"]] = p["kTGF"] * (TGF_t - g("TGF_c"))

    d[IX["ECM_c"]] = p["kECM"] * (g("TGF_c") - g("ECM_c"))

    # ---- podocytes ------------------------------------------------------
    pod_loss = (p["aP_Pglo"] * Pglo_exc
                + p["aP_TGF"] * max(g("TGF_c") - 1.0, 0.0)
                + p["aP_ROS"] * max(g("ROS_c") - 1.0, 0.0))
    d[IX["Pod_c"]] = -pod_loss * g("Pod_c") + p["kPod_rep"] * (1.0 - g("Pod_c"))

    # ---- albuminuria ----------------------------------------------------
    pod_term = 1.0 / max(g("Pod_c"), 0.05) - 1.0
    raw = p["UACR_base"] * np.exp(p["bPod"] * pod_term
                                  + p["bP"] * (Pglo - p["Pglo_ref"])
                                  + p["bT"] * (g("TGF_c") - 1.0)
                                  - p["bF"] * E["fine"])
    UACR_t = p["UACR_max"] * raw / (p["UACR_max"] + raw)
    d[IX["UACR_c"]] = p["kUACR"] * (UACR_t - g("UACR_c"))

    # ---- tubules / fibrosis ---------------------------------------------
    tub_inj = ((p["kTub0"] + p["aT_UACR"] * np.log1p(g("UACR_c") / 300.0)
                + p["aT_INF"] * max(g("INF_c") - 1.0, 0.0))
               * (1.0 - p["hyp_sglt2"] * E["sglt2"]))
    d[IX["Tub_c"]] = -tub_inj * g("Tub_c") + p["kTub_rep"] * (1.0 - g("Tub_c"))

    d[IX["Fib_c"]] = (p["kFib_in"]
                      * (p["wF_TGF"] * g("TGF_c") + p["wF_Tub"] * (1.0 - g("Tub_c")))
                      * (1.0 - p["fin_fib"] * E["fine"])
                      - p["kFib_out"] * g("Fib_c"))

    # ---- GFR ------------------------------------------------------------
    str_loss = (p["g0_age"]
                + p["gE_ECM"] * max(g("ECM_c") - p["ECM_hlt"], 0.0)
                + p["gF_Fib"] * max(g("Fib_c") - p["Fib_hlt"], 0.0)
                + p["gPod"] * max(1.0 - g("Pod_c"), 0.0))
    fade = min(max((g("GFR_str") - p["GFR_floor"]) / 5.0, 0.0), 1.0)
    d[IX["GFR_str"]] = -str_loss * fade

    hGFR_t = p["gh_Pglo"] * (Pglo - p["Pglo_ref"]) * (g("GFR_str") / p["GFR_0"])
    d[IX["hGFR"]] = p["kh_gfr"] * (hGFR_t - g("hGFR"))

    # ---- BP / potassium -------------------------------------------------
    SBP_t = (p["SBP_base"] - p["a_acei"] * E["acei"] - p["a_arb"] * E["arb"]
             - p["a_sglt2"] * E["sglt2"] - p["a_fine"] * E["fine"])
    d[IX["SBP_c"]] = p["kBP"] * (SBP_t - g("SBP_c"))

    eGFR = g("GFR_str") + g("hGFR")
    K_gfr = max(45.0 - eGFR, 0.0) * p["kK_gfr"] / 10.0
    K_t = (p["K_base"] + p["kK_acei"] * E["acei"] + p["kK_arb"] * E["arb"]
           + p["kK_fine"] * E["fine"] - p["kK_sglt2"] * E["sglt2"] + K_gfr)
    d[IX["K_c"]] = p["kK"] * (K_t - g("K_c"))

    return d


# --------------------------------------------------------------------------
# Dosing (mirrors dn_events(); time unit is DAYS, so BID is ii = 0.5)
# --------------------------------------------------------------------------
REGIMENS = {
    "acei":  ("GI_acei",  10.0 * 0.37, 0.5),
    "arb":   ("GI_arb",  100.0 * 0.14, 1.0),
    "sglt2": ("GI_sglt2", 25.0 * 0.78, 1.0),
    "fine":  ("GI_fine",  20.0 * 0.44, 1.0),
}
SCEN = {
    "S0": [], "S1": ["acei"], "S2": ["arb"], "S3": ["sglt2"],
    "S4": ["acei", "sglt2"], "S5": ["acei", "fine"],
    "S6": ["arb", "sglt2"], "S7": ["acei", "sglt2", "fine"],
}


def simulate(scen, end=1095.0, out_step=7.0, p=P):
    doses = []
    for drug in SCEN[scen]:
        cmt, amt, ii = REGIMENS[drug]
        t = 0.0
        while t <= end + 1e-9:
            doses.append((round(t, 6), IX[cmt], amt))
            t += ii
    dose_times = sorted(set(t for t, _, _ in doses))
    obs = np.arange(0.0, end + 1e-9, out_step)

    y = y0(p)
    for _, cmt, amt in [d for d in doses if d[0] == 0.0]:
        y[cmt] += amt

    rec_t, rec_y = [0.0], [y.copy()]
    t_cur = 0.0
    marks = sorted(set([t for t in dose_times if t > 0.0] + [end]))
    for mark in marks:
        pts = [t for t in obs if t_cur < t <= mark]
        sol = solve_ivp(rhs, (t_cur, mark), y, t_eval=pts if pts else None,
                        method="LSODA", rtol=1e-9, atol=1e-11, args=(p,))
        if not sol.success:
            raise RuntimeError(sol.message)
        if pts:
            for k, tt in enumerate(sol.t):
                rec_t.append(tt)
                rec_y.append(sol.y[:, k].copy())
        y = sol.y[:, -1].copy()
        t_cur = mark
        for _, cmt, amt in [d for d in doses if d[0] == mark]:
            y[cmt] += amt
    return np.array(rec_t), np.array(rec_y)


def outputs(T, Y, p=P):
    eGFR = Y[:, IX["GFR_str"]] + Y[:, IX["hGFR"]]
    return dict(time=T, eGFR=eGFR, UACR_o=Y[:, IX["UACR_c"]],
                SBP_c=Y[:, IX["SBP_c"]], K_c=Y[:, IX["K_c"]],
                HbA1c=Y[:, IX["HbA1c"]], TGF_c=Y[:, IX["TGF_c"]],
                Fib_c=Y[:, IX["Fib_c"]], Pod_c=Y[:, IX["Pod_c"]],
                ECM_c=Y[:, IX["ECM_c"]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compare", metavar="DIR",
                    help="directory holding dn_R_<scenario>.csv written by R")
    ap.add_argument("--end", type=float, default=1095.0)
    args = ap.parse_args()

    cols = ["eGFR", "UACR_o", "SBP_c", "K_c", "HbA1c", "TGF_c", "Fib_c",
            "Pod_c", "ECM_c"]
    worst = 0.0
    print(f"{'scen':5s} " + " ".join(f"{c:>10s}" for c in
                                     ["eGFR_d1095", "UACR_d1095", "K_d1095"]))
    for sc in SCEN:
        T, Y = simulate(sc, end=args.end)
        o = outputs(T, Y)
        print(f"{sc:5s} {o['eGFR'][-1]:10.3f} {o['UACR_o'][-1]:10.1f} "
              f"{o['K_c'][-1]:10.3f}")

        if args.compare:
            import csv
            path = os.path.join(args.compare, f"dn_R_{sc}.csv")
            if not os.path.exists(path):
                print(f"   (no R output at {path})")
                continue
            with open(path) as fh:
                rows = list(csv.DictReader(fh))
            rt = np.array([float(r["time"]) for r in rows])
            for c in cols:
                rv = np.array([float(r[c]) for r in rows])
                pv = np.interp(rt, o["time"], o[c])
                scale = max(np.max(np.abs(rv)), 1e-9)
                rel = np.max(np.abs(pv - rv)) / scale
                worst = max(worst, rel)
                if rel > 1e-3:
                    print(f"   !! {sc} {c}: max rel. difference {rel:.2e}")
    if args.compare:
        print(f"\nworst relative R-vs-Python difference across all "
              f"scenarios and outputs: {worst:.3e}")
        sys.exit(0 if worst < 1e-3 else 1)


if __name__ == "__main__":
    main()
