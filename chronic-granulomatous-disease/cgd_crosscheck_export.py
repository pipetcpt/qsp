"""cgd_crosscheck_export.py - v1.1 validation helper.

Runs the Python reference patient model (cgd_python_reference.py) for a fixed
set of scenarios and writes daily trajectories of key states to
cgd_python_crosscheck.csv, which cgd_validate.R compares with the mrgsolve
model equation by equation.  Uses the calibrated constants in
cgd_calibration.json (run cgd_analysis.py first).

    python3 cgd_crosscheck_export.py
"""
import csv
import json
import os

import cgd_python_reference as M

HERE = os.path.dirname(os.path.abspath(__file__))
cal = json.load(open(os.path.join(HERE, "cgd_calibration.json")))
hp = cal["Kphi_hill"]
wb = cal["whole_body"]
M.CALW.update(dict(amp_IL1=wb["amp_IL1"], k_gran=wb["k_gran"],
                   k_h_bact=2.0e-5, k_h_fung=1.0e-4))
M.P["k_COL"] = wb["k_COL"]

SCEN = [
    ("healthy", dict(f_normal=1.0, phi_res=1.0)),
    ("xcgd_null", dict(f_normal=0.0, phi_res=0.0)),
    ("carrier20", dict(f_normal=0.2, phi_res=0.0)),
    ("hypo20", dict(f_normal=0.0, phi_res=0.2)),
    ("xcgd_triple", dict(f_normal=0.0, phi_res=0.0,
                         regimen=dict(tmpsmx=1, itra=1, ifng=1))),
    ("xcgd_pred", dict(f_normal=0.0, phi_res=0.0, regimen=dict(pred=1))),
    ("xcgd_anakinra", dict(f_normal=0.0, phi_res=0.0, regimen=dict(anakinra=1))),
    ("staph1e4_cotrim", dict(f_normal=0.0, phi_res=0.0, seed_bact=1e4,
                             regimen=dict(tmpsmx=1))),
    ("asperg1e4_vori_ifn", dict(f_normal=0.0, phi_res=0.0, seed_conid=1e4,
                                regimen=dict(vori=1, ifng=1))),
    ("hsct95", dict(f_normal=0.0, phi_res=0.0, chim_target=0.95)),
]
KEEP = ["ANC", "GCSF", "MONO", "NEUT_T", "MAC", "BACT", "BACT_i", "HYPH", "IL1B", "IL6",
        "IL10", "CRP", "APOP", "GRAN", "COL", "FIB", "TRP", "KYN", "TMP_c", "ITZ_c",
        "OHITZ", "VOR_c", "IFN_c", "PRED_c", "ANA_c", "CHIM", "SURV", "ALT"]

rows = []
for name, kw in SCEN:
    days = 120.0
    r = M.simulate(days=days, hp=hp, **kw)
    for k, t in enumerate(r["t"]):
        if abs(t - round(t)) > 1e-9 or int(round(t)) % 5:
            continue
        row = dict(scenario=name, time=float(t))
        for v in KEEP:
            row[v] = float(r["y"][M.S[v], k])
        rows.append(row)
with open(os.path.join(HERE, "cgd_python_crosscheck.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=["scenario", "time"] + KEEP)
    wr.writeheader()
    wr.writerows(rows)
print("wrote cgd_python_crosscheck.csv,", len(rows), "rows")
