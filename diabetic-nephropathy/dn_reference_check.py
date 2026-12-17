#!/usr/bin/env python3
"""Independent reference implementation of the Diabetic Nephropathy QSP model.

This re-implements `dn_mrgsolve_model.R` (v1.1) from scratch in pure Python
(explicit RK4, fixed step, no third-party packages) so that the mrgsolve build
can be checked against something that shares no code with it.  It is also the
tool used to diagnose the structural properties of the system - steady states,
loop stability, drug exposure - independently of mrgsolve's LSODA solver.

Everything is in DAYS.  PK rate constants are per day; dosing intervals are
0.5 d (BID) or 1.0 d (QD).

Run:  python3 -I dn_reference_check.py
"""
from __future__ import annotations

# ---------------------------------------------------------------------------
# Parameters - must stay identical to $PARAM of dn_mrgsolve_model.R
# ---------------------------------------------------------------------------
P = dict(
    # ================= drug PK (per day) =================
    # ACEi - enalapril -> enalaprilat (active)
    F_acei=0.40, ka_acei=15.0, Vd_acei=60.0, CL_acei=90.0,
    # ARB - losartan -> EXP3174 (active)
    F_arb=0.14, ka_arb=12.0, Vd_arb=60.0, CL_arb=145.0,
    # SGLT2i - empagliflozin
    F_sglt2=1.0, ka_sglt2=14.0, Vd_sglt2=209.0, CL_sglt2=281.0,
    # Finerenone
    F_fine=0.44, ka_fine=20.0, Vd_fine=46.0, CL_fine=308.0,
    # effect-site equilibration (per day)
    ke0_acei=6.0, ke0_arb=2.0, ke0_sglt2=3.0, ke0_fine=1.2,
    # ================= drug PD (Emax on effect site, ng/mL) =================
    Emax_acei=0.95, EC50_acei=1.5,
    Emax_arb=0.90, EC50_arb=25.0,
    Emax_sglt2=0.90, EC50_sglt2=30.0,
    Emax_fine=0.88, EC50_fine=18.0,
    # ================= glucose / glycaemia =================
    BG_base=8.5, kBG_turn=2.0, kBG_sglt2=0.45,
    HbA1c_base=8.2, kHbA1c=0.025, HbA1c_BG=0.60,
    kAGE_in=0.0020, kAGE_out=0.0020,
    # ================= RAAS =================
    kAngII_out=4.0, RAAS_esc=0.30, ARB_fb=0.60,
    Pglo_norm=45.0, kPglo_AT1=7.0, dPglo_sglt2=3.0,
    # ================= TGF-beta / ROS =================
    kTGF_out=0.35, TGF_AT1=0.15, TGF_AGE=0.25, TGF_ROS=0.30,
    TGF_fine=0.25, TGF_sglt2=0.35,
    kROS_out=0.50, ROS_BG=0.50, ROS_AT1=0.25, ROS_TGF=0.20,
    # ================= ECM / glomerulosclerosis =================
    kECM_in=0.018, kECM_out=0.010, ECM_fine=0.30,
    # ================= podocytes =================
    kPod_loss=2.1e-4, Pod_TGF=0.50, Pod_ROS=0.30, Pod_Pglo=0.80,
    Pod_min=0.20, Pglo_exc_ref=7.0,
    # ================= albuminuria =================
    UACR_base=300.0, kUACR_out=0.25, kUACR_Pod=2.50, kUACR_Pglo=3.50,
    U_fine=0.58, U_sglt2=0.25, Pglo_ref=52.0,
    # ================= tubule =================
    kTub_loss=2.0e-4, Tub_UACR=0.10, Tub_BG=0.30, Tub_sglt2=0.35,
    kTub_out=5.0e-5, UACR_norm=30.0,
    # ================= interstitial fibrosis =================
    Fib_0=0.18, kFib_in=9.0e-4, kFib_out=1.5e-3,
    Fib_TGF=0.60, Fib_Tub=0.40, Fib_fine=0.40,
    # ================= eGFR =================
    GFR_min=5.0, kGFR_base=3.00e-3, kGFR_Pglo=2.0e-4,
    kGFR_Fib=2.40e-2, kGFR_ECM=4.5e-3, kGFR_Pod=1.5e-2,
    dip_raas=4.0, dip_sglt2=3.5, dip_fine=2.0, dip_max=6.0,
    # ================= blood pressure =================
    SBP_base=145.0, DBP_base=88.0,
    dSBP_raas=19.0, dSBP_sglt2=5.6, dSBP_fine=5.0,
    # ================= potassium =================
    K_base=4.40, kK=0.50, dK_fine=0.45, dK_raas=0.25,
    dK_sglt2=0.10, dK_gfr=0.60,
)

NAMES = [
    "GI_acei", "CENT_acei", "GI_arb", "CENT_arb",
    "GI_sglt2", "CENT_sglt2", "GI_fine", "CENT_fine",
    "CE_acei", "CE_arb", "CE_sglt2", "CE_fine",
    "BG", "HbA1c", "AGE", "AngII", "TGF", "ROS", "ECM",
    "Pod", "UACR", "Tub", "Fib", "GFR", "Kplus",
]
IDX = {n: i for i, n in enumerate(NAMES)}
NEQ = len(NAMES)


def initial_state(p=P, GFR0=55.0, UACR0=300.0, BG0=None, Fib0=None,
                  HbA1c0=None, K0=None):
    y = [0.0] * NEQ
    y[IDX["BG"]] = p["BG_base"] if BG0 is None else BG0
    y[IDX["HbA1c"]] = p["HbA1c_base"] if HbA1c0 is None else HbA1c0
    y[IDX["AGE"]] = 1.0
    y[IDX["AngII"]] = 1.0
    y[IDX["TGF"]] = 1.0
    y[IDX["ROS"]] = 1.0
    y[IDX["ECM"]] = 1.0
    y[IDX["Pod"]] = 1.0
    y[IDX["UACR"]] = UACR0
    y[IDX["Tub"]] = 1.0
    y[IDX["Fib"]] = p["Fib_0"] if Fib0 is None else Fib0
    y[IDX["GFR"]] = GFR0
    y[IDX["Kplus"]] = p["K_base"] if K0 is None else K0
    return y


def _emax(ce, emax, ec50):
    return emax * ce / (ec50 + ce) if ce > 0 else 0.0


def derived(y, p):
    """Everything the ODEs and the output table share."""
    Ce_acei = y[IDX["CE_acei"]] / p["Vd_acei"] * 1000.0
    Ce_arb = y[IDX["CE_arb"]] / p["Vd_arb"] * 1000.0
    Ce_sglt2 = y[IDX["CE_sglt2"]] / p["Vd_sglt2"] * 1000.0
    Ce_fine = y[IDX["CE_fine"]] / p["Vd_fine"] * 1000.0

    E_acei = _emax(Ce_acei, p["Emax_acei"], p["EC50_acei"])
    E_arb = _emax(Ce_arb, p["Emax_arb"], p["EC50_arb"])
    E_sglt2 = _emax(Ce_sglt2, p["Emax_sglt2"], p["EC50_sglt2"])
    E_fine = _emax(Ce_fine, p["Emax_fine"], p["EC50_fine"])

    # AT1-receptor signal: ACEi lowers the ligand, ARB blocks the receptor
    AT1 = y[IDX["AngII"]] * (1.0 - E_arb)
    Pglo = p["Pglo_norm"] + p["kPglo_AT1"] * AT1 - p["dPglo_sglt2"] * E_sglt2
    Pglo_exc = max(Pglo - p["Pglo_norm"], 0.0)
    return dict(Ce_acei=Ce_acei, Ce_arb=Ce_arb, Ce_sglt2=Ce_sglt2,
                Ce_fine=Ce_fine, E_acei=E_acei, E_arb=E_arb,
                E_sglt2=E_sglt2, E_fine=E_fine, AT1=AT1,
                Pglo=Pglo, Pglo_exc=Pglo_exc)


def rhs(y, p):
    d = [0.0] * NEQ
    g = derived(y, p)
    E_acei, E_arb = g["E_acei"], g["E_arb"]
    E_sglt2, E_fine = g["E_sglt2"], g["E_fine"]
    AT1, Pglo, Pglo_exc = g["AT1"], g["Pglo"], g["Pglo_exc"]

    BG = y[IDX["BG"]]
    HbA1c = y[IDX["HbA1c"]]
    AGE = y[IDX["AGE"]]
    AngII = y[IDX["AngII"]]
    TGF = y[IDX["TGF"]]
    ROS = y[IDX["ROS"]]
    ECM = y[IDX["ECM"]]
    Pod = y[IDX["Pod"]]
    UACR = y[IDX["UACR"]]
    Tub = y[IDX["Tub"]]
    Fib = y[IDX["Fib"]]
    GFR = y[IDX["GFR"]]
    Kp = y[IDX["Kplus"]]

    # ---------------- PK: depot -> central -> effect site ----------------
    for drug in ("acei", "arb", "sglt2", "fine"):
        gi, cent, ce = f"GI_{drug}", f"CENT_{drug}", f"CE_{drug}"
        ka, V, CL = p[f"ka_{drug}"], p[f"Vd_{drug}"], p[f"CL_{drug}"]
        ke0 = p[f"ke0_{drug}"]
        d[IDX[gi]] = -ka * y[IDX[gi]]
        d[IDX[cent]] = ka * y[IDX[gi]] - (CL / V) * y[IDX[cent]]
        d[IDX[ce]] = ke0 * (y[IDX[cent]] - y[IDX[ce]])

    # ---------------- glycaemia ----------------
    # Turnover form: the untreated patient sits exactly at BG_base.
    d[IDX["BG"]] = (p["kBG_turn"] * (p["BG_base"] - BG)
                    - p["kBG_sglt2"] * E_sglt2 * BG)
    HbA1c_tgt = p["HbA1c_base"] + p["HbA1c_BG"] * (BG - p["BG_base"])
    d[IDX["HbA1c"]] = p["kHbA1c"] * (HbA1c_tgt - HbA1c)
    # AGE: untreated steady state is exactly 1 AU
    d[IDX["AGE"]] = p["kAGE_in"] * (BG / p["BG_base"]) - p["kAGE_out"] * AGE

    # ---------------- RAAS ----------------
    # ACEi lowers AngII but only down to the chymase-dependent escape floor;
    # an ARB raises circulating AngII by removing AT1-mediated feedback.
    AngII_tgt = ((p["RAAS_esc"] + (1 - p["RAAS_esc"]) * (1 - E_acei))
                 * (1 + p["ARB_fb"] * E_arb))
    d[IDX["AngII"]] = p["kAngII_out"] * (AngII_tgt - AngII)

    # ---------------- TGF-beta ----------------
    TGF_tgt = (1.0 + p["TGF_AT1"] * (AT1 - 1.0)
               + p["TGF_AGE"] * (AGE - 1.0)
               + p["TGF_ROS"] * (ROS - 1.0))
    TGF_tgt *= (1 - p["TGF_fine"] * E_fine) * (1 - p["TGF_sglt2"] * E_sglt2)
    TGF_tgt = max(TGF_tgt, 0.05)
    d[IDX["TGF"]] = p["kTGF_out"] * (TGF_tgt - TGF)

    # ---------------- oxidative stress ----------------
    ROS_tgt = (1.0 + p["ROS_BG"] * (BG - p["BG_base"]) / p["BG_base"]
               + p["ROS_AT1"] * (AT1 - 1.0)
               + p["ROS_TGF"] * (TGF - 1.0))
    ROS_tgt = max(ROS_tgt, 0.05)
    d[IDX["ROS"]] = p["kROS_out"] * (ROS_tgt - ROS)

    # ---------------- ECM / glomerulosclerosis ----------------
    d[IDX["ECM"]] = (p["kECM_in"] * TGF * (1 - p["ECM_fine"] * E_fine)
                     - p["kECM_out"] * ECM)

    # ---------------- podocytes (absorbing floor at Pod_min) ----------------
    Pod_loss = p["kPod_loss"] * (1.0
                                 + p["Pod_TGF"] * (TGF - 1.0)
                                 + p["Pod_ROS"] * (ROS - 1.0)
                                 + p["Pod_Pglo"] * Pglo_exc / p["Pglo_exc_ref"])
    Pod_loss = max(Pod_loss, 0.0)
    d[IDX["Pod"]] = -Pod_loss * max(Pod - p["Pod_min"], 0.0)

    # ---------------- albuminuria ----------------
    UACR_ss = (p["UACR_base"]
               * (1 + p["kUACR_Pod"] * (1.0 - Pod))
               * max(1 + p["kUACR_Pglo"] * (Pglo - p["Pglo_ref"]) / p["Pglo_ref"], 0.05)
               * (1 - p["U_fine"] * E_fine)
               * (1 - p["U_sglt2"] * E_sglt2))
    d[IDX["UACR"]] = p["kUACR_out"] * (UACR_ss - UACR)

    # ---------------- tubule ----------------
    Tub_loss = p["kTub_loss"] * (1.0
                                 + p["Tub_UACR"] * (UACR - p["UACR_norm"]) / p["UACR_norm"]
                                 + p["Tub_BG"] * (BG - p["BG_base"]) / p["BG_base"])
    Tub_loss *= (1 - p["Tub_sglt2"] * E_sglt2)
    Tub_loss = max(Tub_loss, 0.0)
    d[IDX["Tub"]] = -Tub_loss * Tub + p["kTub_out"] * (1.0 - Tub)

    # ---------------- interstitial fibrosis (logistic, bounded 0-1) --------
    Fib_drive = p["Fib_TGF"] * TGF + p["Fib_Tub"] * (1.0 - Tub) / 0.25
    d[IDX["Fib"]] = (p["kFib_in"] * Fib_drive * (1 - p["Fib_fine"] * E_fine)
                     * (1.0 - Fib) - p["kFib_out"] * Fib)

    # ---------------- eGFR (monotonically non-increasing) ----------------
    GFR_loss = (p["kGFR_base"]
                + p["kGFR_Pglo"] * Pglo_exc
                + p["kGFR_Fib"] * max(Fib - p["Fib_0"], 0.0)
                + p["kGFR_ECM"] * max(ECM - 1.0, 0.0)
                + p["kGFR_Pod"] * max(1.0 - Pod, 0.0))
    GFR_loss = max(GFR_loss, 0.0)
    d[IDX["GFR"]] = -GFR_loss if GFR > p["GFR_min"] else 0.0

    # ---------------- serum potassium ----------------
    K_tgt = (p["K_base"] + p["dK_fine"] * E_fine
             + p["dK_raas"] * max(1.0 - AT1, 0.0)
             - p["dK_sglt2"] * E_sglt2
             + p["dK_gfr"] * max(45.0 - GFR, 0.0) / 45.0)
    d[IDX["Kplus"]] = p["kK"] * (K_tgt - Kp)

    return d


def table(y, p):
    """Algebraic outputs - the $TABLE block of the mrgsolve model."""
    g = derived(y, p)
    AT1 = g["AT1"]
    # The three classes lower intraglomerular pressure through one shared
    # mechanism, so their acute dips combine sub-additively, not by addition.
    f_r = p["dip_raas"] * max(1.0 - AT1, 0.0) / p["dip_max"]
    f_s = p["dip_sglt2"] * g["E_sglt2"] / p["dip_max"]
    f_f = p["dip_fine"] * g["E_fine"] / p["dip_max"]
    dip = p["dip_max"] * (1.0 - (1 - f_r) * (1 - f_s) * (1 - f_f))
    eGFR = max(y[IDX["GFR"]] - dip, 1.0)
    SBP = (p["SBP_base"] - p["dSBP_raas"] * max(1.0 - AT1, 0.0)
           - p["dSBP_sglt2"] * g["E_sglt2"] - p["dSBP_fine"] * g["E_fine"])
    DBP = (p["DBP_base"] - 0.5 * p["dSBP_raas"] * max(1.0 - AT1, 0.0)
           - 0.5 * p["dSBP_sglt2"] * g["E_sglt2"]
           - 0.5 * p["dSBP_fine"] * g["E_fine"])
    if eGFR >= 90:
        stage = 1.0
    elif eGFR >= 60:
        stage = 2.0
    elif eGFR >= 45:
        stage = 3.1
    elif eGFR >= 30:
        stage = 3.2
    elif eGFR >= 15:
        stage = 4.0
    else:
        stage = 5.0
    out = dict(g)
    out.update(eGFR=eGFR, GFR_struct=y[IDX["GFR"]], dip=dip, SBP=SBP, DBP=DBP,
               CKD_stage=stage, UACR=y[IDX["UACR"]], TGF=y[IDX["TGF"]],
               ROS=y[IDX["ROS"]], ECM=y[IDX["ECM"]], Pod=y[IDX["Pod"]],
               Tub=y[IDX["Tub"]], Fib=y[IDX["Fib"]], BG=y[IDX["BG"]],
               HbA1c=y[IDX["HbA1c"]], AGE=y[IDX["AGE"]],
               AngII=y[IDX["AngII"]], Kplus=y[IDX["Kplus"]])
    return out


# ---------------------------------------------------------------------------
# Dosing regimens (depot compartment, mg, interval in DAYS)
# ---------------------------------------------------------------------------
DOSE = dict(acei=10.0, arb=100.0, sglt2=25.0, fine=20.0)
REGIMENS = {
    "S0": [],
    "S1": [("acei", 0.5)],
    "S2": [("arb", 1.0)],
    "S3": [("sglt2", 1.0)],
    "S4": [("acei", 0.5), ("sglt2", 1.0)],
    "S5": [("sglt2", 1.0), ("fine", 1.0)],
    "S6": [("acei", 0.5), ("sglt2", 1.0), ("fine", 1.0)],
}
LABELS = {
    "S0": "S0 no treatment", "S1": "S1 ACEi", "S2": "S2 ARB",
    "S3": "S3 SGLT2i", "S4": "S4 ACEi+SGLT2i",
    "S5": "S5 SGLT2i+finerenone", "S6": "S6 ACEi+SGLT2i+finerenone",
}


def simulate(scenario="S0", end=730.0, dt=1.0 / 48.0, p=None, y0=None,
             record_every=7.0, doses=None):
    p = P if p is None else p
    y = list(initial_state(p) if y0 is None else y0)
    doses = DOSE if doses is None else doses

    events = {}
    for drug, ii in REGIMENS[scenario]:
        amt = doses[drug] * p[f"F_{drug}"]
        t = 0.0
        while t <= end + 1e-9:
            events.setdefault(round(t, 6), []).append((f"GI_{drug}", amt))
            t += ii

    nsteps = int(round(end / dt))
    rec = []
    next_rec = 0.0
    for step in range(nsteps + 1):
        t = step * dt
        key = round(t, 6)
        if key in events:
            for cmt, amt in events[key]:
                y[IDX[cmt]] += amt
        if t + 1e-9 >= next_rec:
            rec.append((t, list(y)))
            next_rec += record_every
        if step == nsteps:
            break
        k1 = rhs(y, p)
        y2 = [y[i] + dt / 2 * k1[i] for i in range(NEQ)]
        k2 = rhs(y2, p)
        y3 = [y[i] + dt / 2 * k2[i] for i in range(NEQ)]
        k3 = rhs(y3, p)
        y4 = [y[i] + dt * k3[i] for i in range(NEQ)]
        k4 = rhs(y4, p)
        y = [y[i] + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
             for i in range(NEQ)]
    return rec


# ---------------------------------------------------------------------------
# Analyses
# ---------------------------------------------------------------------------
def chronic_slope(rec, t_from=90.0):
    """eGFR slope (mL/min/1.73m2/yr) fitted after the acute dip has settled."""
    pts = [(t, table(y, P)["eGFR"]) for t, y in rec if t >= t_from]
    n = len(pts)
    sx = sum(t for t, _ in pts)
    sy = sum(v for _, v in pts)
    sxx = sum(t * t for t, _ in pts)
    sxy = sum(t * v for t, v in pts)
    slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    return slope * 365.0


def main():
    print("=" * 78)
    print("Diabetic Nephropathy QSP model - independent Python RK4 reference")
    print("=" * 78)

    runs = {sc: simulate(sc, end=1095.0) for sc in REGIMENS}

    print("\n--- A1. Drug-free stability (S0 must have no numerical blow-up) ---")
    last = table(runs["S0"][-1][1], P)
    print(f"  at 3 y: eGFR {last['eGFR']:.1f}  UACR {last['UACR']:.0f}  "
          f"BG {last['BG']:.2f}  TGF {last['TGF']:.3f}  ROS {last['ROS']:.3f}")
    print(f"          Pod {last['Pod']:.3f}  Tub {last['Tub']:.3f}  "
          f"Fib {last['Fib']:.3f}  ECM {last['ECM']:.3f}  K+ {last['Kplus']:.2f}")
    ok = all(0 < last[k] < 1e4 for k in ("eGFR", "UACR", "TGF", "ROS", "ECM"))
    print(f"  bounded: {'PASS' if ok else 'FAIL'}")

    print("\n--- A2. Signalling block sits at its presenting steady state ---")
    wk1 = table(runs["S0"][1][1], P)
    for k in ("BG", "AGE", "AngII", "TGF", "ROS", "HbA1c"):
        print(f"  {k:6s} day 0 -> day 7 : "
              f"{table(runs['S0'][0][1], P)[k]:8.4f} -> {wk1[k]:8.4f}")

    print("\n--- A3. 2-year outcomes by scenario ---")
    print(f"  {'scenario':26s} {'eGFR':>7s} {'dGFR':>7s} {'UACR':>7s} "
          f"{'dUACR%':>7s} {'SBP':>6s} {'K+':>5s} {'HbA1c':>6s} {'Fib':>6s}")
    two_y = {}
    for sc in REGIMENS:
        rec = [r for r in runs[sc] if r[0] <= 730.0][-1]
        tb = table(rec[1], P)
        two_y[sc] = tb
        print(f"  {LABELS[sc]:26s} {tb['eGFR']:7.1f} {tb['eGFR']-55:7.1f} "
              f"{tb['UACR']:7.0f} {(tb['UACR']-300)/3:7.1f} {tb['SBP']:6.1f} "
              f"{tb['Kplus']:5.2f} {tb['HbA1c']:6.2f} {tb['Fib']:6.3f}")

    print("\n--- A4. Chronic eGFR slope (mL/min/1.73m2/yr, fitted from day 90) ---")
    slopes = {}
    for sc in REGIMENS:
        slopes[sc] = chronic_slope(runs[sc])
        print(f"  {LABELS[sc]:26s} {slopes[sc]:+6.2f}")
    print(f"  SGLT2i vs none           : {slopes['S3']-slopes['S0']:+6.2f}"
          "   (CREDENCE chronic-slope benefit +1.52)")
    print(f"  ACEi vs none             : {slopes['S1']-slopes['S0']:+6.2f}")

    print("\n--- A5. Acute haemodynamic dip, vs the untreated arm at day 28 ---")
    fine_runs = {sc: simulate(sc, end=120.0, record_every=1.0)
                 for sc in ("S0", "S1", "S2", "S3", "S5")}
    ref28 = [table(y, P)["eGFR"] for t, y in fine_runs["S0"] if abs(t - 28) < .5][0]
    for sc in ("S1", "S2", "S3", "S5"):
        v = [table(y, P)["eGFR"] for t, y in fine_runs[sc] if abs(t - 28) < .5][0]
        print(f"  {LABELS[sc]:26s} {v - ref28:+6.2f} mL/min at day 28")

    print("\n--- A6. UACR change at 6 months vs untreated (calibration anchors) ---")
    base6 = None
    for sc in REGIMENS:
        rec = [r for r in runs[sc] if r[0] <= 182.0][-1]
        u = table(rec[1], P)["UACR"]
        if sc == "S0":
            base6 = u
        print(f"  {LABELS[sc]:26s} UACR {u:6.0f}  vs untreated "
              f"{(u-base6)/base6*100:+6.1f}%")

    print("\n--- A7. Steady-state drug exposure (day 365, trough-to-peak) ---")
    for sc, drug in (("S1", "acei"), ("S2", "arb"), ("S3", "sglt2"),
                     ("S5", "fine")):
        rec = simulate(sc, end=366.0, record_every=1.0 / 24.0)
        win = [table(y, P) for t, y in rec if t >= 365.0]
        e = [w[f"E_{drug}"] for w in win]
        c = [w[f"Ce_{drug}"] for w in win]
        print(f"  {drug:6s} Ce {min(c):7.1f}-{max(c):7.1f} ng/mL   "
              f"inhibition {min(e)*100:5.1f}-{max(e)*100:5.1f} %")

    print("\n--- A8. Potassium safety signal (finerenone arms) ---")
    for sc in ("S0", "S3", "S5", "S6"):
        rec = [r for r in runs[sc] if r[0] <= 730.0][-1]
        tb = table(rec[1], P)
        print(f"  {LABELS[sc]:26s} K+ {tb['Kplus']:.2f} mmol/L "
              f"({tb['Kplus']-P['K_base']:+.2f} vs baseline)")

    print("\n--- A9. Mass/structural invariants ---")
    bad = []
    for sc in REGIMENS:
        for t, y in runs[sc]:
            if not (P["Pod_min"] - 1e-9 <= y[IDX["Pod"]] <= 1.0 + 1e-9):
                bad.append((sc, t, "Pod", y[IDX["Pod"]]))
            if not (0.0 <= y[IDX["Tub"]] <= 1.0 + 1e-9):
                bad.append((sc, t, "Tub", y[IDX["Tub"]]))
            if not (0.0 <= y[IDX["Fib"]] <= 1.0 + 1e-9):
                bad.append((sc, t, "Fib", y[IDX["Fib"]]))
            if y[IDX["GFR"]] > 55.0 + 1e-9:
                bad.append((sc, t, "GFR", y[IDX["GFR"]]))
    print(f"  bound violations: {len(bad)} "
          f"{'PASS' if not bad else bad[:3]}")

    print("\n--- A10. Solver-step convergence (RK4 dt halved) ---")
    coarse = table(simulate("S6", end=730.0, dt=1 / 48.0)[-1][1], P)
    fine = table(simulate("S6", end=730.0, dt=1 / 192.0)[-1][1], P)
    for k in ("eGFR", "UACR", "TGF", "Fib", "Kplus"):
        rel = abs(coarse[k] - fine[k]) / max(abs(fine[k]), 1e-9) * 100
        print(f"  {k:6s} dt=1/48 {coarse[k]:10.4f}  dt=1/192 {fine[k]:10.4f}"
              f"   rel diff {rel:.4f} %")


if __name__ == "__main__":
    main()
