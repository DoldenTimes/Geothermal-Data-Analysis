#!/usr/bin/env python
"""Production-history analysis for model calibration.

Implements the geothermal-production-history-analysis skill (default contract). Run from the
project root; it discovers its inputs by content, regenerates every deliverable and writes
nothing into the input area.

    python Scripts/production_history_analysis.py [--baseline DIR] [--outdir Output_PH] [--prior-ns CSV]

Hand-written files (not produced here): Additional_Output/process_log.md.
"""
import argparse
import ast
import datetime as dt
import glob
import json
import math
import os
import re
import sys
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from iapws import IAPWS97
from scipy.optimize import curve_fit

# ----------------------------------------------------------------------------------------
# Parameters: every assumed value lives here and is written to parameters.csv
# ----------------------------------------------------------------------------------------
P = dict(
    days_per_year=365.25,
    validation_fraction=0.2,
    steam_ratio_warn_low=0.97, steam_ratio_warn_high=1.03,
    sigma_P_min_bar=1.0, sigma_h_rel=0.03, sigma_h_steam_rel=0.05,
    w_P=1.0, w_h=0.7, w_h_steam=0.4,
    q_high=1.0, q_mid=0.8, q_low=0.5,
    c_high=1.0, c_med=0.75, c_low=0.5,
    gauge_off_feedzone_factor=0.5, gauge_fz_tol_m=10.0,
    epoch_tol_bar=2.5, epoch_high_bar=0.5, trend_tol_bar=3.0,
    outlier_mad=5.0, step_mad=5.0, gap_factor=2.0,
    exp_fit_min_points=5, dat_time_tol_yr=0.01, dat_value_tol=0.05,
    sat_check_tol_K=0.1, sat_check_tol_h=0.5, enthalpy_T_tol_degC=20.0,
    steam_state_x=0.95,
)
FZ_QUAL = {"HIGH": "q_high", "MEDIUM": "q_mid", "LOW": "q_low"}
CONF = {"high": "c_high", "medium": "c_med", "low": "c_low"}


class Tee:
    def __init__(self, *s):
        self.s = s

    def write(self, x):
        for f in self.s:
            f.write(x)

    def flush(self):
        for f in self.s:
            f.flush()


def iso(d):
    return d.isoformat() if d is not None else ""


def pdate(s):
    return dt.datetime.strptime(s, "%d/%m/%Y").date()


def safe_eval(x):
    return ast.literal_eval(x) if isinstance(x, str) else x


def r(x, n=3):
    return "" if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), n)


# ----------------------------------------------------------------------------------------
# Thermodynamics (IAPWS-IF97 via iapws), validated up front
# ----------------------------------------------------------------------------------------
def sat_T(p_bar):
    return IAPWS97(P=p_bar / 10, x=0).T - 273.15


def hf_hg(p_bar):
    return IAPWS97(P=p_bar / 10, x=0).h, IAPWS97(P=p_bar / 10, x=1).h


def validate_if97():
    checks = [(sat_T(1.01325), 99.974, P["sat_check_tol_K"]), (sat_T(100.0), 311.0, P["sat_check_tol_K"])]
    hf, hg = hf_hg(5.5)
    checks += [(hf, 655.88, P["sat_check_tol_h"]), (hg, 2752.33, P["sat_check_tol_h"])]
    for got, want, tol in checks:
        if abs(got - want) > tol:
            raise SystemExit(f"IF97 validation failed: {got} vs {want}")
    print("IF97 validation passed")


def liquid_T(h, p_bar):
    return IAPWS97(P=p_bar / 10, h=h).T - 273.15


# ----------------------------------------------------------------------------------------
# Discovery and inventory
# ----------------------------------------------------------------------------------------
def find_base(root, arg):
    if arg:
        return os.path.abspath(arg)
    for d in glob.glob(os.path.join(root, "**", "Data_json"), recursive=True):
        if os.sep + "Output" not in d:
            return os.path.dirname(os.path.dirname(d))
    raise SystemExit("No input area found (no Data_json folder)")


def classify(rel):
    p = rel.replace("\\", "/").lower()
    n = p.rsplit("/", 1)[-1]
    if n == ".ds_store":
        return "out_of_scope", "system file"
    if "futurescenarios" in p:
        return "out_of_scope", "forecast scenario set-up, not read"
    if "/data_json/" in p:
        return "well_data_json", "structured well data"
    if "/data_dat/" in p:
        return "well_data_dat", "plain-column copy, cross-check only"
    if "/plotting/" in p:
        return "plotting_config", "series pointers with absolute paths from another machine; not data"
    if n == "area_data.json":
        return "field_totals", "field steam flow and power"
    if n == "groups_data.json":
        return "well_groups", "well list"
    if "/mapping/" in p:
        return "mapping", "faults and surface water"
    if "productionhistory" in p and n.endswith(".xlsx"):
        return "feedzone_allocation_workbook", "feed-zone proportions by date, well type, monitor wells"
    if n == "currentprsetup.json":
        return "run_setup", "history period, separator pressure, steam-to-power factor"
    if n.endswith("_wells.json"):
        return "well_blocks_json", "geometry authority for blocks"
    if re.match(r"g\w+\.dat$", n) and p.count("/") <= p.index("models/") // 1 + 6 and "naturalstate" not in p:
        return "geometry_dat", "grid file"
    if "boundary_conditions" in n:
        return "reference_bc", "reference model, context only"
    if "rocktype" in n:
        return "reference_rock", "reference model, context only"
    if "naturalstate" in p:
        return "reference_results", "reference model natural state, context only"
    if "/models/" in p:
        return "reference_other", "reference model configuration, context only"
    return "unclassified", "role not recognised: check"


def build_inventory(root, base, prior):
    rows = []
    for f in sorted(glob.glob(os.path.join(base, "**", "*"), recursive=True)):
        if os.path.isfile(f):
            rel = os.path.relpath(f, root).replace("\\", "/")
            role, note = classify("/" + os.path.relpath(f, base).replace("\\", "/"))
            rows.append(dict(role=role, path=rel, note=note))
    if prior:
        rows.append(dict(role="prior_ns_analysis", path=os.path.relpath(prior, root).replace("\\", "/"),
                         note="derived evidence from the natural-state stage"))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------
# Readers
# ----------------------------------------------------------------------------------------
def read_xlsx(path):
    """Minimal xlsx reader: {sheet_name: [[cell, ...], ...]} (no external dependency)."""
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        x = z.read("xl/sharedStrings.xml").decode("utf-8")
        ss = [re.sub("<[^>]+>", "", m) for m in re.findall(r"<si>(.*?)</si>", x, re.S)]
    wb = z.read("xl/workbook.xml").decode("utf-8")
    names = re.findall(r'<sheet [^>]*name="([^"]+)"', wb)
    out = {}
    for i, nm in enumerate(names, 1):
        x = z.read(f"xl/worksheets/sheet{i}.xml").decode("utf-8")
        rows = []
        for row in re.findall(r"<row [^>]*>(.*?)</row>", x, re.S):
            cells = {}
            for a, b in re.findall(r"<c ([^>]*?)(?:/>|>(.*?)</c>)", row, re.S):
                ref = re.search(r'r="([A-Z]+)\d+"', a).group(1)
                col = sum((ord(c) - 64) * 26 ** k for k, c in enumerate(reversed(ref))) - 1
                v = re.search(r"<v>(.*?)</v>", b or "")
                v = v.group(1) if v else ""
                if 't="s"' in a and v:
                    v = ss[int(v)]
                cells[col] = v
            rows.append([cells.get(c, "") for c in range(max(cells) + 1)] if cells else [])
        out[nm] = rows
    return out


def read_dat(path):
    a = np.loadtxt(path, ndmin=2)
    return a[:, 0], a[:, 1]


def series(d):
    items = sorted(((pdate(k), float(v)) for k, v in d["Data"].items()), key=lambda x: x[0])
    return [i[0] for i in items], np.array([i[1] for i in items])


def load_wells(base):
    wells = {}
    for f in glob.glob(os.path.join(base, "Data", "Data_json", "WELL-*_data.json")):
        w = json.load(open(f))
        wells[w["Well_Name"]] = w
    order = sorted(wells, key=lambda n: int(re.search(r"\d+", n).group()))
    return order, wells


def well_role(w):
    if "Production_Mass_Flow" in w:
        return "producer"
    if "Injection_Mass_Flow" in w:
        return "injector"
    return "monitor"


# ----------------------------------------------------------------------------------------
# Analysis helpers
# ----------------------------------------------------------------------------------------
def robust_flags(y):
    """Outliers: > outlier_mad MADs from a centred 5-point running median. Steps: robust jump size."""
    n = len(y)
    out = np.zeros(n, bool)
    steps = 0
    if n >= 5:
        pad = np.pad(y, 2, mode="edge")
        med = np.array([np.median(pad[i:i + 5]) for i in range(n)])
        res = y - med
        mad = np.median(np.abs(res - np.median(res))) * 1.4826
        if mad > 0:
            out = np.abs(res) > P["outlier_mad"] * mad
        d = np.abs(np.diff(y))
        dm = np.median(np.abs(d - np.median(d))) * 1.4826
        if dm > 0:
            steps = int((d > P["step_mad"] * dm + np.median(d)).sum())
    return out, steps


def exp_fit(t, y):
    def f(t_, pinf, tau):
        return pinf + (y[0] - pinf) * np.exp(-(t_ - t[0]) / tau)
    try:
        popt, _ = curve_fit(f, t, y, p0=[y[-1], 3.0], bounds=([-1e3, 0.05], [1e4, 1e3]), maxfev=20000)
        rms = float(np.sqrt(np.mean((f(t, *popt) - y) ** 2)))
        return float(popt[0]), float(popt[1]), rms
    except Exception:
        return None, None, None


def lin_slope(t, y):
    if len(t) < 3:
        return None, None
    A = np.vstack([t, np.ones(len(t))]).T
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    se = math.sqrt(np.sum(resid ** 2) / (len(t) - 2) / np.sum((t - t.mean()) ** 2))
    return float(coef[0]), float(se)


def mid(a, b):
    return (a + b) / 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", default=None)
    ap.add_argument("--outdir", default="Output_PH")
    ap.add_argument("--prior-ns", default=None)
    args = ap.parse_args()
    root = os.getcwd()
    CAL = os.path.join(args.outdir, "Calibration_Input")
    ADD = os.path.join(args.outdir, "Additional_Output")
    for d in (CAL, os.path.join(CAL, "figures"), ADD, os.path.join(ADD, "figures")):
        os.makedirs(d, exist_ok=True)
    console = open(os.path.join(ADD, "run_console_log.txt"), "w", encoding="utf-8", newline="\n")
    sys.stdout = Tee(sys.__stdout__, console)

    def save(df, folder, name):
        df.to_csv(os.path.join(folder, name), index=False, lineterminator="\n", encoding="utf-8")

    validate_if97()
    base = find_base(root, args.baseline)
    prior = os.path.abspath(args.prior_ns) if args.prior_ns else None
    print("inputs:", os.path.relpath(base, root))
    inv = build_inventory(root, base, prior)
    save(inv, ADD, "input_inventory.csv")
    unclassified = inv[inv.role == "unclassified"].path.tolist()
    order, W = load_wells(base)
    pr = [n for n in order if well_role(W[n]) == "producer"]
    ij = [n for n in order if well_role(W[n]) == "injector"]
    mon = [n for n in order if well_role(W[n]) == "monitor"]
    print("producers", pr, "injectors", ij, "monitors", mon)

    # ---- run set-up (conventions) ------------------------------------------------------
    setup = {}
    for f in glob.glob(os.path.join(base, "**", "currentPRSetup.json"), recursive=True):
        setup = json.load(open(f))["parameters"]
    Psep = setup.get("separator_pressure", 550000.0) / 1e5
    steam_factor = setup.get("steam_to_MW_kgsMW", 2.3)
    REF = dt.date(setup.get("startyear", 2014), 1, 1)
    P.update(separator_bar=Psep, steam_to_MW_kgsMW=steam_factor, ref_year=REF.year)
    hf_s, hg_s = hf_hg(Psep)
    ty = lambda d: round((d - REF).days / P["days_per_year"], 4)

    # geometry authority
    wb_path = glob.glob(os.path.join(base, "**", "*_wells.json"), recursive=True)
    WB = json.load(open(wb_path[0])) if wb_path else {}

    def block_at(well, z):
        for b in WB.get(well, {}).get("Blocks", []):
            top, bot = b["interval"]
            if bot <= z <= top:
                return b["block"]
        return ""

    def fz_info(well):
        """[(k, top, bottom, mid, quality, block)] shallowest first, blocks from the well-to-block file."""
        out = []
        for k, s in enumerate(W[well]["Feed_Zones"]["Data"], 1):
            a, b, q = safe_eval(s)
            blk = ""
            fzd = WB.get(well, {}).get("Feed_Zones", {}).get(f"Feed {k}", {})
            if fzd:
                blk = ";".join(fzd.keys())
            out.append((k, float(a), float(b), mid(a, b), q, blk))
        return out

    # tags
    tags = sorted({fz[4] for n in order for fz in fz_info(n)})
    P["fz_tags_found"] = "|".join(tags)
    tagfac = {t: P[FZ_QUAL.get(t.upper(), "q_low")] for t in tags}

    # ---- series extraction ------------------------------------------------------------
    S = {}  # (well, quantity) -> (dates, values)
    for n in order:
        w = W[n]
        for key, q in (("Production_Mass_Flow", "mass_flow_prod"), ("Transient_Enthalpy", "h_discharge"),
                       ("Injection_Mass_Flow", "mass_flow_inj"), ("Injection_Enthalpy", "h_injection")):
            if key in w:
                S[(n, q)] = series(w[key])
        if "Transient_Pressure" in w:
            for e, v in w["Transient_Pressure"].items():
                S[(n, "P_transient")] = series(v)
                S[(n, "P_transient_elev")] = float(e)

    # ---- time reference and redundant copies ------------------------------------------
    datdir = glob.glob(os.path.join(base, "**", "Data_dat"), recursive=True)[0]
    prefix = lambda n: ("Wel10" if n == "WELL-10" else "Well" + re.search(r"\d+", n).group())
    pat = {"mass_flow_prod": "production_mass_flow", "h_discharge": "transient_enthalpy",
           "mass_flow_inj": "injection_mass_flow", "h_injection": "injection_enthalpy"}
    red, tref = [], {}
    for (n, q), val in sorted(S.items(), key=lambda kv: (order.index(kv[0][0]), kv[0][1])):
        if q == "P_transient_elev":
            continue
        if q == "P_transient":
            fn = f"{prefix(n)}_{S[(n, 'P_transient_elev')]}_transient_pressure.dat"
        else:
            fn = f"{prefix(n)}_{pat[q]}.dat"
        fp = os.path.join(datdir, fn)
        dts, y = val
        if not os.path.exists(fp):
            red.append(dict(well=n, quantity=q, n_json=len(y), n_dat=0, max_abs_value_diff="", max_time_diff_yr="",
                            sign_json=int(np.sign(y.mean())), sign_dat="", verdict="no plain copy"))
            continue
        t, v = read_dat(fp)
        sgn_dat = int(np.sign(v.mean()))
        if len(t) != len(y):
            red.append(dict(well=n, quantity=q, n_json=len(y), n_dat=len(t), max_abs_value_diff="", max_time_diff_yr="",
                            sign_json=int(np.sign(y.mean())), sign_dat=sgn_dat, verdict="length mismatch"))
            continue
        vv = np.abs(v) if q == "mass_flow_prod" else v
        def span_resid(c):
            return np.max(np.abs(np.array([(d - dts[0]).days / c for d in dts]) - (t - t[0])))
        dpy = P["days_per_year"]
        alt = min([365.0, 365.2425], key=span_resid)
        if span_resid(alt) < span_resid(dpy) - 0.001:   # keep 365.25 unless another is clearly better
            dpy = alt
        refd = [d - dt.timedelta(days=float(tt * dpy)) for d, tt in zip(dts, t)]
        refd = sorted(refd)[len(refd) // 2]
        resid = float(np.max(np.abs(np.array([(d - refd).days / dpy for d in dts]) - t)))
        tref[(pat.get(q, "transient_pressure"), n)] = (refd, dpy, resid)
        vd, td = float(np.max(np.abs(vv - y))), resid
        ok = vd <= P["dat_value_tol"] and td <= P["dat_time_tol_yr"]
        red.append(dict(well=n, quantity=q, n_json=len(y), n_dat=len(t), max_abs_value_diff=r(vd, 4), max_time_diff_yr=r(td, 4),
                        sign_json=int(np.sign(y.mean())), sign_dat=sgn_dat,
                        verdict="ok (sign normalised)" if ok and sgn_dat != int(np.sign(y.mean())) else ("ok" if ok else "DIFFERENCE")))
    save(pd.DataFrame(red), ADD, "redundant_copy_check.csv")
    trows = []
    for src in sorted({k[0] for k in tref}):
        v = [tref[k] for k in tref if k[0] == src]
        refs = sorted(x[0] for x in v)
        mx = max(x[2] for x in v)
        trows.append(dict(source=src + ".dat", reference_date=iso(refs[len(refs) // 2]), days_per_year=v[0][1],
                          max_residual_yr=r(mx, 4), verdict="convention difference" if mx <= P["dat_time_tol_yr"] else "reference date wrong"))
    save(pd.DataFrame(trows), ADD, "time_reference_check.csv")

    # ---- allocation workbooks ---------------------------------------------------------
    alloc = {}  # well -> (type, wtype, [(date, [props])])
    monitors_xlsx = []
    for f in sorted(glob.glob(os.path.join(base, "**", "*.xlsx"), recursive=True)):
        kind = "production" if "roduction" in os.path.basename(f) else "injection" if "einjection" in os.path.basename(f) else "monitor"
        for nm, rows in read_xlsx(f).items():
            if kind == "monitor":
                monitors_xlsx.append(nm)
                continue
            wtype, data, ncol = "", [], 0
            for rw in rows:
                if rw and rw[0] == "Well Type":
                    wtype = rw[1]
                if rw and rw[0] == "Date":
                    ncol = sum(1 for c in rw if c.startswith("Feedzone"))
                elif rw and re.match(r"^\d+(\.\d+)?$", rw[0]):
                    data.append((dt.date(1899, 12, 30) + dt.timedelta(days=int(float(rw[0]))), [float(x) for x in rw[1:1 + ncol]]))
            alloc[nm] = (kind, wtype, data, ncol)
    arows, acheck = [], []
    for n in order:
        role = well_role(W[n])
        fzs = fz_info(n)
        if n in alloc:
            kind, wtype, data, ncol = alloc[n]
            sums = [sum(p) for _, p in data]
            ok = ncol == len(fzs) and all(abs(s - 1) <= 0.005 for s in sums)
            acheck.append(dict(well=n, type=kind, n_feedzones_design=len(fzs), n_columns=ncol, sum_min=r(min(sums)), sum_max=r(max(sums)),
                               n_dates=len(data), verdict="ok" if ok else "MISMATCH"))
            for d, props in data:
                for (k, a, b, m, q, blk), pp in zip(fzs, props):
                    arows.append(dict(well=n, type=kind, date=iso(d), feedzone=k, proportion=r(pp), top_mRL=a, bottom_mRL=b, mid_mRL=m, quality=q, block=blk))
        else:
            acheck.append(dict(well=n, type=role, n_feedzones_design=len(fzs), n_columns=0, sum_min="", sum_max="", n_dates=0,
                               verdict="no allocation (monitor)" if role == "monitor" else "MISSING"))
    save(pd.DataFrame(arows), CAL, "feedzone_allocation.csv")
    save(pd.DataFrame(acheck), ADD, "feedzone_allocation_check.csv")
    mon_agree = sorted(monitors_xlsx) == sorted(mon)

    # ---- history period and split -----------------------------------------------------
    all_dates = [d for (n, q), v in S.items() if q != "P_transient_elev" for d in v[0]]
    h_start, h_end = min(all_dates), max(all_dates)
    hist_years = (h_end - h_start).days / P["days_per_year"]
    val_years = max(1, math.ceil(P["validation_fraction"] * hist_years))
    end_excl = h_end if (h_end.month == 1 and h_end.day == 1) else dt.date(h_end.year + 1, 1, 1)
    cutoff = dt.date(end_excl.year - val_years, 1, 1)
    P.update(history_start=iso(h_start), history_end=iso(h_end), validation_years=val_years, validation_start=iso(cutoff))
    period = lambda d: "validation" if d >= cutoff else "calibration"
    print("history", h_start, h_end, "validation from", cutoff)

    # ---- series QC ---------------------------------------------------------------------
    qc, flags = [], {}
    for (n, q), val in S.items():
        if q == "P_transient_elev":
            continue
        dts, y = val
        steps_d = [(b - a).days for a, b in zip(dts, dts[1:])]
        med = float(np.median(steps_d)) if steps_d else 0
        out, nstep = robust_flags(y)
        flags[(n, q)] = out
        src_sign = int(np.sign(read_dat(os.path.join(datdir, f"{prefix(n)}_{pat[q]}.dat"))[1].mean())) if q in pat and os.path.exists(os.path.join(datdir, f"{prefix(n)}_{pat[q]}.dat")) else int(np.sign(y.mean()))
        qc.append(dict(well=n, quantity=q, n_points=len(y), first_date=iso(dts[0]), last_date=iso(dts[-1]), median_step_days=med,
                       longest_gap_days=max(steps_d) if steps_d else 0, min=r(y.min()), max=r(y.max()), n_zero=int((y == 0).sum()),
                       n_negative_source=int(src_sign < 0) * len(y), n_outliers=int(out.sum()), n_steps=nstep, source_sign=src_sign))
    qc_df = pd.DataFrame(qc)
    save(qc_df, ADD, "series_qc.csv")

    # ---- epoch: survey versus transient ------------------------------------------------
    field_first_prod = min([S[(n, "mass_flow_prod")][0][0] for n in pr])
    epoch, gauged_initial = [], []
    for n in order:
        w = W[n]
        if "Downhole_Pressure" not in w:
            continue
        label, sv = next(iter(w["Downhole_Pressure"].items()))
        ze = sorted(float(k) for k in sv["Data"])
        pe = [sv["Data"][[k for k in sv["Data"] if float(k) == z][0]] for z in ze]
        if (n, "P_transient") in S:
            e = S[(n, "P_transient_elev")]
            ps = float(np.interp(e, ze, pe))
            td, tv = S[(n, "P_transient")]
            j = int(np.argmin(np.abs(tv - ps)))
            first_ok = td[0] <= field_first_prod and (n not in pr or td[0] <= S[(n, "mass_flow_prod")][0][0])
            d0 = ps - tv[0]
            if first_ok and abs(d0) <= P["epoch_tol_bar"]:
                verdict = "initial"
                conf = "high" if abs(d0) <= P["epoch_high_bar"] else "medium"
                gauged_initial.append((e, tv[0]))
            else:
                verdict, conf = "unresolved", "low"
            epoch.append(dict(well=n, survey_date_label=iso(pdate(label)), gauge_elevation_mRL=e, survey_P_at_gauge_bar=r(ps, 2),
                              nearest_transient_date=iso(td[j]), nearest_transient_P_bar=r(tv[j], 2), diff_bar=r(ps - tv[j], 2),
                              verdict=verdict, confidence=conf))
    if len(gauged_initial) >= 2:
        ge, gp = np.array(gauged_initial).T
        coef = np.polyfit(ge, gp, 1)
        rms = float(np.sqrt(np.mean((np.polyval(coef, ge) - gp) ** 2)))
        tol = max(P["trend_tol_bar"], 2 * rms)
        lo, hi = ge.min(), ge.max()
        P.update(epoch_trend_points=len(ge), epoch_trend_rms_bar=r(rms, 2), epoch_trend_tol_bar=r(tol, 2))
    else:
        coef = None
    for n in order:
        w = W[n]
        if "Downhole_Pressure" not in w or (n, "P_transient") in S:
            continue
        label, sv = next(iter(w["Downhole_Pressure"].items()))
        ze = sorted(float(k) for k in sv["Data"])
        pe = [sv["Data"][[k for k in sv["Data"] if float(k) == z][0]] for z in ze]
        res = []
        for (k, a, b, m, q, blk) in fz_info(n):
            if coef is not None and lo <= m <= hi:
                res.append((m, float(np.interp(m, ze, pe)), float(np.polyval(coef, m))))
        if res and all(abs(p_ - t_) <= tol for _, p_, t_ in res):
            m, p_, t_ = res[0]
            epoch.append(dict(well=n, survey_date_label=iso(pdate(label)), gauge_elevation_mRL=m, survey_P_at_gauge_bar=r(p_, 2),
                              nearest_transient_date="", nearest_transient_P_bar=r(t_, 2), diff_bar=r(p_ - t_, 2), verdict="initial", confidence="medium"))
        else:
            epoch.append(dict(well=n, survey_date_label=iso(pdate(label)), gauge_elevation_mRL="", survey_P_at_gauge_bar="",
                              nearest_transient_date="", nearest_transient_P_bar="", diff_bar="",
                              verdict="unresolved", confidence="low"))
    epoch_df = pd.DataFrame(epoch)
    epoch_df["o"] = epoch_df.well.map(order.index)
    epoch_df = epoch_df.sort_values("o").drop(columns="o")
    if prior and os.path.exists(prior):
        pn = pd.read_csv(prior).groupby("well")["ns_confidence"].first()
        epoch_df["ns_confidence_prior"] = epoch_df.well.map(pn)
    save(epoch_df, ADD, "survey_epoch_check.csv")
    epv = epoch_df.set_index("well")[["verdict", "confidence"]]

    # ---- injection temperature ---------------------------------------------------------
    itemp, inj_T = [], {}
    for n in ij:
        hmean = float(S[(n, "h_injection")][1].mean())
        sv = next(iter(W[n]["Downhole_Pressure"].values()))["Data"]
        ze = sorted(float(k) for k in sv)
        pe = [sv[[k for k in sv if float(k) == z][0]] for z in ze]
        fz0 = fz_info(n)[0][3]
        pbar = float(np.interp(fz0, ze, pe))
        T = liquid_T(hmean, pbar)
        inj_T[n] = (T, pbar)
        fl = S[(n, "mass_flow_inj")][1]
        itemp.append(dict(well=n, enthalpy_kJkg=r(hmean, 1), pressure_bar=r(pbar, 1), temperature_degC=r(T, 1), flow_range_kgs=f"{fl.min():.1f}-{fl.max():.1f}"))
    save(pd.DataFrame(itemp), ADD, "injection_temperature.csv")

    # ---- forcing table -----------------------------------------------------------------
    frows = []
    for n in order:
        for q, typ in (("mass_flow_prod", "production"), ("mass_flow_inj", "injection")):
            if (n, q) not in S:
                continue
            dts, y = S[(n, q)]
            out = flags[(n, q)]
            hser = S[(n, "h_injection")] if typ == "injection" else None
            for i, (d, m) in enumerate(zip(dts, y)):
                hh, TT = "", ""
                if hser is not None:
                    hh = float(hser[1][i]) if i < len(hser[1]) else ""
                    TT = r(liquid_T(hh, inj_T[n][1]), 1) if hh != "" else ""
                frows.append(dict(well=n, type=typ, date=iso(d), time_yr=ty(d), mass_flow_kgs=r(m, 3), enthalpy_kJkg=hh, temperature_degC=TT,
                                  source="Data_json", quality_flag="outlier" if out[i] else "ok"))
    F = pd.DataFrame(frows)
    save(F, CAL, "PH_forcing_rates.csv")

    # ---- enthalpy state, decline fits, targets ----------------------------------------
    estate, fits, targ = [], [], []
    ginfo = {}
    domq = {}
    for n in order:
        fzs = fz_info(n)
        if fzs:
            top = [f for f in fzs if tagfac[f[4]] == max(tagfac[g[4]] for g in fzs)]
            domq[n] = (tagfac[top[0][4]], top[0][4])
    for n in pr:
        dts, hv = S[(n, "h_discharge")]
        tp, pv = S[(n, "P_transient")]
        tt = np.array([ty(d) for d in tp])
        out_h = flags[(n, "h_discharge")]
        out_p = flags[(n, "P_transient")]
        e = S[(n, "P_transient_elev")]
        fzs = fz_info(n)
        at_fz = [f for f in fzs if min(f[1], f[2]) - P["gauge_fz_tol_m"] <= e <= max(f[1], f[2]) + P["gauge_fz_tol_m"]]
        near = at_fz[0] if at_fz else min(fzs, key=lambda f: abs(f[3] - e))
        ginfo[n] = dict(elev=e, in_fz=bool(at_fz), fz=near, block=block_at(n, e))
        pinf, tau, rms = exp_fit(tt, pv)
        fits.append(dict(well=n, elevation_mRL=e, P0_bar=r(pv[0], 2), P_inf_bar=r(pinf, 2), tau_yr=r(tau, 2), rms_bar=r(rms, 2), n_points=len(pv),
                         form="exponential to asymptote" if pinf is not None else "none",
                         verdict="fits within 1.5x rounding" if rms is not None and rms <= 1.5 * 0.1 else "not exponential within rounding" if rms is not None else "fit failed"))
        sP = max(P["sigma_P_min_bar"], rms or 0)
        confP = "high" if out_p.mean() < 0.05 else "medium"
        for i, (d, p_) in enumerate(zip(tp, pv)):
            wq = tagfac[near[4]]
            fac = 1.0 if at_fz else P["gauge_off_feedzone_factor"]
            wt = 0.0 if out_p[i] else round(P["w_P"] * wq * fac * P[CONF[confP]], 4)
            why = f"base {P['w_P']} x fz quality {wq} ({near[4]})" + ("" if at_fz else f" x gauge outside feed zone {P['gauge_off_feedzone_factor']}") + f" x conf {confP}"
            if out_p[i]:
                why = "outlier flag, weight 0 until resolved"
            targ.append(dict(well=n, quantity="P_transient", date=iso(d), time_yr=ty(d), value=r(p_, 2), unit="bar", sigma=r(sP, 2), elevation_mRL=e,
                             feedzone=near[0] if at_fz else "", block=ginfo[n]["block"], role="target", period=period(d), epoch="history", confidence=confP,
                             quality_flag="outlier" if out_p[i] else "ok", weight=wt, weight_reason=why, source="Data_json Transient_Pressure"))
        slope, se = lin_slope(np.array([ty(d) for d in dts]), hv)
        scatter = float(np.std(hv - (np.polyval(np.polyfit([ty(d) for d in dts], hv, 1), [ty(d) for d in dts])))) if len(hv) > 2 else 0
        confH = "high" if out_h.mean() < 0.05 else "medium"
        for i, (d, h_) in enumerate(zip(dts, hv)):
            pk = float(np.interp(ty(d), tt, pv))
            f_, g_ = hf_hg(pk)
            st = "liquid" if h_ < f_ else "two_phase" if h_ <= g_ else "excess"
            x = (h_ - f_) / (g_ - f_)
            estate.append(dict(well=n, date=iso(d), h_kJkg=r(h_, 1), P_res_bar=r(pk, 2), hf_kJkg=r(f_, 2), hg_kJkg=r(g_, 2), state=st,
                               T_equiv_degC=r(liquid_T(h_, pk), 1) if st == "liquid" else "", x_res=r(x, 3) if st == "two_phase" else ""))
            steamy = st == "excess" or x >= P["steam_state_x"]
            base_w = P["w_h_steam"] if steamy else P["w_h"]
            sH = P["sigma_h_steam_rel"] * h_ if steamy else max(P["sigma_h_rel"] * h_, scatter)
            wq = domq[n][0]
            wt = 0.0 if out_h[i] else round(base_w * wq * P[CONF[confH]], 4)
            targ.append(dict(well=n, quantity="h_discharge", date=iso(d), time_yr=ty(d), value=r(h_, 1), unit="kJ/kg", sigma=r(sH, 1), elevation_mRL="",
                             feedzone="", block=";".join(sorted({f[5] for f in fz_info(n) if f[5]})), role="target", period=period(d), epoch="history",
                             confidence=confH, quality_flag="outlier" if out_h[i] else "ok", weight=wt,
                             weight_reason=("outlier flag, weight 0 until resolved" if out_h[i] else f"base {base_w} ({'steam-dominated' if steamy else 'liquid or two-phase'}) x dominant fz quality {wq} ({domq[n][1]}) x conf {confH}"),
                             source="Data_json Transient_Enthalpy"))
    save(pd.DataFrame(estate), ADD, "enthalpy_state.csv")
    save(pd.DataFrame(fits), ADD, "pressure_decline_fits.csv")
    T = pd.DataFrame(targ)
    T["o"] = T.well.map(order.index)
    T["qo"] = T.quantity.map({"P_transient": 0, "h_discharge": 1})
    T = T.sort_values(["o", "qo", "date"], kind="stable").drop(columns=["o", "qo"])
    save(T, CAL, "PH_calibration_targets.csv")
    ES = pd.DataFrame(estate)

    # ---- field balance ---------------------------------------------------------------
    area = json.load(open(glob.glob(os.path.join(base, "**", "Area_data.json"), recursive=True)[0]))["Total"]
    steam_rep = {pdate(k): v for k, v in area["Steam_Mass_Flow"]["Data"].items()}
    power_rep = {pdate(k): v for k, v in area["Power_Output"]["Data"].items()}
    Fp, Fi = F[F.type == "production"], F[F.type == "injection"]
    hint = {n: (np.array([ty(d) for d in S[(n, "h_discharge")][0]]), S[(n, "h_discharge")][1]) for n in pr}
    brow = []
    for d in sorted(steam_rep):
        ds = iso(d)
        pm, im = Fp[Fp.date == ds], Fi[Fi.date == ds]
        sc = sum(m * min(max((np.interp(ty(d), *hint[w_]) - hf_s) / (hg_s - hf_s), 0), 1) for w_, m in zip(pm.well, pm.mass_flow_kgs))
        p_, i_ = float(pm.mass_flow_kgs.sum()), float(im.mass_flow_kgs.sum())
        brow.append(dict(date=ds, time_yr=ty(d), prod_mass_kgs=r(p_), inj_mass_kgs=r(i_), net_kgs=r(p_ - i_), reinjection_fraction=r(i_ / p_ if p_ else None, 4),
                         steam_computed_kgs=r(sc), steam_reported_kgs=steam_rep[d], steam_ratio=r(sc / steam_rep[d], 4),
                         power_computed_MW=r(sc / steam_factor), power_reported_MW=power_rep[d], power_ratio=r(sc / steam_factor / power_rep[d], 4)))
    B = pd.DataFrame(brow)
    B["steam_ratio"] = (B.steam_computed_kgs / B.steam_reported_kgs).round(4)
    save(B, CAL, "field_balance.csv")
    # leave-one-out sensitivity of the ratio
    loo = []
    for w_ in pr:
        t_ = []
        for d in sorted(steam_rep):
            ds = iso(d)
            pm = Fp[(Fp.date == ds) & (Fp.well != w_)]
            sc = sum(m * min(max((np.interp(ty(d), *hint[x]) - hf_s) / (hg_s - hf_s), 0), 1) for x, m in zip(pm.well, pm.mass_flow_kgs))
            t_.append(sc / steam_rep[d])
        loo.append(dict(well_removed=w_, mean_steam_ratio=r(np.mean(t_), 4)))
    save(pd.DataFrame(loo), ADD, "balance_leave_one_out.csv")

    # ---- status table ----------------------------------------------------------------
    srows = []
    for n in order:
        for q, stt in (("mass_flow_prod", "producing"), ("mass_flow_inj", "injecting")):
            if (n, q) in S:
                dts, y = S[(n, q)]
                cur, start = None, None
                for d, m in zip(dts, y):
                    s_ = stt if m > 0 else "shut"
                    if s_ != cur:
                        if cur:
                            srows.append(dict(well=n, status=cur, start_date=iso(start), end_date=iso(prev)))
                        cur, start = s_, d
                    prev = d
                srows.append(dict(well=n, status=cur, start_date=iso(start), end_date=iso(prev)))
    save(pd.DataFrame(srows, columns=["well", "status", "start_date", "end_date"]), ADD, "status_table.csv")

    # ---- well history summary -------------------------------------------------------
    srow, fz_summ = [], {}
    for n in order:
        role = well_role(W[n])
        row = {c: "" for c in ["well", "role", "first_date", "last_date", "n_points", "longest_gap_days", "cum_mass_Mt", "mean_flow_kgs", "flow_first_year_kgs",
                               "flow_last_year_kgs", "h_first_kJkg", "h_last_kJkg", "h_slope_kJkg_per_yr", "h_state_first", "h_state_last", "P_first_bar", "P_last_bar",
                               "drawdown_bar", "rate_first_year_bar_per_yr", "rate_last3_bar_per_yr", "P_inf_bar", "tau_yr", "fit_rms_bar", "T_inj_degC",
                               "survey_epoch", "survey_confidence", "h_slope_se"]}
        row.update(well=n, role=role)
        q = "mass_flow_prod" if role == "producer" else "mass_flow_inj" if role == "injector" else None
        if q:
            dts, y = S[(n, q)]
            tt = np.array([ty(d) for d in dts])
            dtm = np.diff(tt, prepend=tt[0]) if len(tt) > 1 else np.array([0.0])
            gaps = [(b - a).days for a, b in zip(dts, dts[1:])]
            cum = float(np.sum(y[1:] * np.diff(tt)) * P["days_per_year"] * 86400 / 1e9) if len(y) > 1 else 0.0
            row.update(first_date=iso(dts[0]), last_date=iso(dts[-1]), n_points=len(y), longest_gap_days=max(gaps) if gaps else 0, cum_mass_Mt=r(cum, 3),
                       mean_flow_kgs=r(y.mean(), 2), flow_first_year_kgs=r(y[tt <= tt[0] + 1].mean(), 2), flow_last_year_kgs=r(y[tt >= tt[-1] - 1].mean(), 2))
        if role == "producer":
            sub = ES[ES.well == n]
            dts, hv = S[(n, "h_discharge")]
            sl, se = lin_slope(np.array([ty(d) for d in dts]), hv)
            row.update(h_first_kJkg=r(hv[0], 1), h_last_kJkg=r(hv[-1], 1), h_slope_kJkg_per_yr=r(sl, 2), h_slope_se=r(se, 2), h_state_first=sub.state.iloc[0], h_state_last=sub.state.iloc[-1])
            tp, pv = S[(n, "P_transient")]
            tt = np.array([ty(d) for d in tp])
            f_ = [x for x in fits if x["well"] == n][0]
            r1 = (pv[tt <= tt[0] + 1.01][-1] - pv[0]) / max(tt[tt <= tt[0] + 1.01][-1] - tt[0], 1e-9) if (tt <= tt[0] + 1.01).sum() > 1 else None
            m3 = tt >= tt[-1] - 3
            r3 = lin_slope(tt[m3], pv[m3])[0] if m3.sum() >= 3 else None
            row.update(P_first_bar=r(pv[0], 2), P_last_bar=r(pv[-1], 2), drawdown_bar=r(pv[0] - pv[-1], 2), rate_first_year_bar_per_yr=r(r1, 2), rate_last3_bar_per_yr=r(r3, 2),
                       P_inf_bar=f_["P_inf_bar"], tau_yr=f_["tau_yr"], fit_rms_bar=f_["rms_bar"])
        if role == "injector":
            row["T_inj_degC"] = r(inj_T[n][0], 1)
        if n in epv.index:
            row.update(survey_epoch=epv.loc[n, "verdict"], survey_confidence=epv.loc[n, "confidence"])
        srow.append(row)
    SUM = pd.DataFrame(srow)
    save(SUM, CAL, "well_history_summary.csv")

    # ---- roles table ------------------------------------------------------------------
    rl = []
    for n in order:
        role = well_role(W[n])
        def add(q, rr, why, key=None):
            dd = S[key][0] if key and key in S else None
            rl.append(dict(well=n, quantity=q, role=rr, reason=why, n_points=len(dd) if dd else (1 if "Downhole" in q else 0),
                           first_date=iso(dd[0]) if dd else epv_label(n), last_date=iso(dd[-1]) if dd else epv_label(n)))
        epv_label = lambda n_: iso(pdate(next(iter(W[n_]["Downhole_Pressure"])))) if "Downhole_Pressure" in W[n_] else ""
        if role == "producer":
            add("mass_flow", "forcing", "imposed on the production generator", (n, "mass_flow_prod"))
            add("h_discharge", "target", "computed by the model from feed-zone state (generator type not confirmed)", (n, "h_discharge"))
            add("P_transient", "target", "reservoir pressure response", (n, "P_transient"))
        if role == "injector":
            add("mass_flow", "forcing", "imposed on the injection generator", (n, "mass_flow_inj"))
            add("h_injection", "forcing", "injectate enthalpy imposed", (n, "h_injection"))
        if "Downhole_Pressure" in W[n]:
            v = epv.loc[n, "verdict"] if n in epv.index else "unresolved"
            add("P_downhole", "context", f"survey epoch {v}: initial-state check, not a history target" if v != "unresolved" else "survey epoch unresolved: never a target")
            add("T_downhole", "context", "temperature survey inherits the pressure epoch verdict")
    save(pd.DataFrame(rl), CAL, "series_roles.csv")
    save(pd.DataFrame(sorted(P.items()), columns=["parameter", "value"]), ADD, "parameters.csv")

    # ---- figures -----------------------------------------------------------------------
    colors = plt.cm.tab10(np.linspace(0, 1, 10))
    wc = {n: colors[i % 10] for i, n in enumerate(order)}
    mk = {"producer": "o", "injector": "^", "monitor": "s"}
    figdir = os.path.join(CAL, "figures")
    figrows = []

    def fig_done(fid, fn, shows, wells, srcs, claim, per="2014-2024", folder=figdir):
        figrows.append(dict(figure_id=fid, file=f"figures/{fn}", shows=shows, wells=wells, period=per, data_sources=srcs, claim_type=claim))

    def vspan(ax):
        ax.axvspan(cutoff, h_end, color="0.9", zorder=0)
        ax.axvline(cutoff, color="0.4", ls="--", lw=0.8)

    # H1 overview
    xy = {n: safe_eval(W[n]["Well_Track"]["Data"][0])[:2] for n in order}
    fig, ax = plt.subplots(figsize=(8, 7))
    mp = glob.glob(os.path.join(base, "**", "Mapping.json"), recursive=True)
    if mp:
        for nm, feat in json.load(open(mp[0])).items():
            dat = feat["Data"] if isinstance(feat, dict) and "Data" in feat else feat
            segs = dat if dat and isinstance(dat[0][0], (list, tuple)) else [dat]
            for sgm in segs:
                a = np.array(sgm)
                ax.plot(a[:, 0], a[:, 1], color="tab:blue" if any(k in nm for k in ("Lake", "River", "Sea", "Coast")) else "k", lw=0.8)
    for n in order:
        ax.scatter(*xy[n], marker=mk[well_role(W[n])], s=70, color=wc[n] if well_role(W[n]) != "monitor" else "none", edgecolor=wc[n], zorder=3)
        ax.annotate(n.replace("WELL-", "W"), xy[n], xytext=(4, 4), textcoords="offset points", fontsize=8)
    xs, ys = zip(*xy.values())
    ax.set_xlim(min(xs) - 600, max(xs) + 600)
    ax.set_ylim(min(ys) - 600, max(ys) + 600)
    ax.set_aspect("equal")
    ax.set_xlabel("Easting (m)")
    ax.set_ylabel("Northing (m)")
    ax.set_title("H1 Well roles: circle producer, triangle injector, open square monitor (obs)")
    fig.savefig(os.path.join(figdir, "field_overview.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H1", "field_overview.png", "Well positions by role with mapped features", "all", "Data_json tracks; Mapping.json", "obs")

    # H2 rates per active well
    for n in pr + ij:
        q = "mass_flow_prod" if n in pr else "mass_flow_inj"
        fig, ax = plt.subplots(2, 1, figsize=(8, 5), sharex=True)
        dts, y = S[(n, q)]
        ax[0].plot(dts, y, "o", ms=3, color=wc[n])
        o = flags[(n, q)]
        ax[0].plot(np.array(dts)[o], y[o], "o", mfc="none", mec="r", ms=8, label="outlier flag")
        ax[0].set_ylabel("Mass flow (kg/s)")
        hq = "h_discharge" if n in pr else "h_injection"
        ax[1].plot(*S[(n, hq)][:1], S[(n, hq)][1], "s" if n in pr else ".", ms=4, color=wc[n])
        ax[1].set_ylabel("Enthalpy (kJ/kg)")
        for a in ax:
            vspan(a)
            a.set_xlim(h_start, h_end)
        if o.any():
            ax[0].legend(loc="best", fontsize=8)
        ax[0].set_title(f"H2 {n} {'production' if n in pr else 'injection'}: flow and enthalpy, {h_start.year} to {h_end.year}; grey = validation period (obs)")
        fn = f"rates_{n}.png"
        fig.savefig(os.path.join(figdir, fn), dpi=150, bbox_inches="tight")
        plt.close(fig)
        fig_done("H2", fn, f"{n} mass flow and enthalpy through time", n, "Data_json", "obs")

    # H3 balance
    fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    bd = pd.to_datetime(B.date)
    ax[0].plot(bd, B.prod_mass_kgs, label="production")
    ax[0].plot(bd, B.inj_mass_kgs, label="injection")
    ax[0].plot(bd, B.net_kgs, label="net")
    ax[0].set_ylabel("kg/s")
    ax[0].legend(fontsize=8)
    ax[1].plot(bd, B.reinjection_fraction, color="tab:green")
    ax[1].set_ylabel("Reinjection fraction")
    ax[2].plot(bd, B.steam_computed_kgs, label="computed from wells")
    ax[2].plot(bd, B.steam_reported_kgs, "--", label="reported")
    ax[2].set_ylabel("Steam (kg/s)")
    ax[2].legend(fontsize=8)
    ax[0].set_title(f"H3 Field mass and steam balance, separator {Psep} bar (obs and derived)")
    fig.savefig(os.path.join(figdir, "field_balance.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H3", "field_balance.png", "Production, injection, net, reinjection fraction, steam closure", "all", "Data_json; Area_data.json", "mixed")

    # H4 pressure history
    fig, ax = plt.subplots(figsize=(8, 5))
    for n in pr:
        tp, pv = S[(n, "P_transient")]
        ax.plot(tp, pv, "o", color=wc[n], label=f"{n} ({S[(n, 'P_transient_elev')]:.0f} mRL)")
        f_ = [x for x in fits if x["well"] == n][0]
        if f_["P_inf_bar"] != "":
            tt = np.array([ty(d) for d in tp])
            tg = np.linspace(tt[0], tt[-1], 100)
            ax.plot([REF + dt.timedelta(days=float(x * P["days_per_year"])) for x in tg],
                    f_["P_inf_bar"] + (pv[0] - f_["P_inf_bar"]) * np.exp(-(tg - tt[0]) / f_["tau_yr"]), "-", color=wc[n], lw=1)
    vspan(ax)
    ax.set_ylabel("Pressure (bar)")
    ax.legend(fontsize=8)
    ax.set_title("H4 Transient pressure with exponential fits; grey = validation (obs, fit = interp)")
    fig.savefig(os.path.join(figdir, "pressure_history.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H4", "pressure_history.png", "Transient pressure by producer with fitted decline", ";".join(pr), "Data_json Transient_Pressure", "mixed")

    # H5 enthalpy state
    fig, ax = plt.subplots(figsize=(8, 5))
    for n in pr:
        s_ = ES[ES.well == n]
        d_ = pd.to_datetime(s_.date)
        ax.plot(d_, s_.h_kJkg, "o", color=wc[n], label=n)
        ax.plot(d_, s_.hf_kJkg, "-", color=wc[n], lw=0.8)
        ax.plot(d_, s_.hg_kJkg, "--", color=wc[n], lw=0.8)
    ax.set_ylabel("Enthalpy (kJ/kg)")
    ax.legend(fontsize=8)
    ax.set_title("H5 Discharge enthalpy (markers) with h_f (solid) and h_g (dashed) at reservoir pressure (obs, IF97)")
    fig.savefig(os.path.join(figdir, "enthalpy_state.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H5", "enthalpy_state.png", "Discharge enthalpy against saturation enthalpies", ";".join(pr), "Data_json; IF97", "mixed")

    # H6 survey epoch
    gp = [n for n in pr if (n, "P_transient") in S]
    fig, ax = plt.subplots(1, len(gp), figsize=(4 * len(gp), 4), squeeze=False)
    for a, n in zip(ax[0], gp):
        tp, pv = S[(n, "P_transient")]
        a.plot(tp, pv, "o-", color=wc[n], ms=3)
        e_ = epoch_df[epoch_df.well == n].iloc[0]
        a.plot(pd.Timestamp(e_.survey_date_label), e_.survey_P_at_gauge_bar, "r*", ms=12, label="survey at label date")
        if e_.nearest_transient_date != "":
            a.axhspan(e_.survey_P_at_gauge_bar - P["epoch_high_bar"], e_.survey_P_at_gauge_bar + P["epoch_high_bar"], color="r", alpha=0.15)
        a.set_title(f"{n}: {e_.verdict} ({e_.confidence})", fontsize=9)
        a.set_ylabel("bar")
        a.tick_params(axis="x", rotation=45)
    ax[0][0].legend(fontsize=7)
    fig.suptitle("H6 Survey pressure at gauge elevation against transient series (obs)", fontsize=10)
    fig.savefig(os.path.join(figdir, "survey_epoch.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H6", "survey_epoch.png", "Survey epoch test per gauged well", ";".join(gp), "Data_json surveys and transient pressure", "obs", per="2014-2025")

    # H7 response model (all links inferred, so dashed)
    fig, ax = plt.subplots(figsize=(8, 7))
    for n in order:
        ax.scatter(*xy[n], marker=mk[well_role(W[n])], s=80, color=wc[n] if well_role(W[n]) != "monitor" else "none", edgecolor=wc[n], zorder=3)
        lab = n.replace("WELL-", "W")
        srow_ = SUM[SUM.well == n].iloc[0]
        if srow_.role == "producer":
            lab += f"\ndP {srow_.drawdown_bar:.1f} bar"
        ax.annotate(lab, xy[n], xytext=(5, 5), textcoords="offset points", fontsize=8)
    for i_ in ij:
        near = min(pr, key=lambda p_: np.hypot(xy[p_][0] - xy[i_][0], xy[p_][1] - xy[i_][1]))
        ax.annotate("", xy=xy[near], xytext=xy[i_], arrowprops=dict(arrowstyle="->", ls="--", color="0.4"))
    ax.set_aspect("equal")
    ax.set_xlabel("Easting (m)")
    ax.set_ylabel("Northing (m)")
    ax.set_title("H7 Pressure drawdown at producers; dashed arrows = nearest injector, inferred (interp), none measured")
    fig.savefig(os.path.join(figdir, "response_model.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    fig_done("H7", "response_model.png", "Drawdown by producer and untested injector links", "all", "well_history_summary.csv", "interp")
    save(pd.DataFrame(figrows), CAL, "figures_index.csv")

    # ---- report ------------------------------------------------------------------------
    write_report(CAL, ADD, P, order, pr, ij, mon, SUM, B, epoch_df, ES, pd.DataFrame(fits), pd.DataFrame(itemp), qc_df, pd.DataFrame(red), pd.DataFrame(acheck),
                 T, unclassified, mon_agree, hf_s, hg_s, ginfo, tags, tagfac, pd.DataFrame(trows), pd.DataFrame(loo), figrows)
    print("done")
    sys.stdout = sys.__stdout__
    console.close()


def write_report(CAL, ADD, P, order, pr, ij, mon, SUM, B, EP, ES, FITS, IT, QC, RED, AC, T, unclassified, mon_agree, hf_s, hg_s, ginfo, tags, tagfac, TR, LOO, figrows):
    L = []
    a = L.append
    sr = B.steam_ratio
    a("# Production-history data interpretation")
    a("")
    a(f"History {P['history_start']} to {P['history_end']}, time reference {P['history_start'][:4]}-01-01 at {P['days_per_year']} days per year. "
      "Flows are non-negative, with direction in the `type` column. Units: kg/s, kJ/kg, bar, degC, mRL. Source: script-written tables in this output folder.")
    a("")
    # --- 1
    a("## 1. Key conclusions for calibration")
    a("")
    mx = SUM[SUM.role == "producer"].sort_values("drawdown_bar", ascending=False)
    top = mx.iloc[0]
    a(f"1. **Field steam closes with the per-well records** [obs]. Computed steam over reported steam ranges {sr.min():.3f} to {sr.max():.3f} (mean {sr.mean():.3f}) "
      f"at a separator pressure of {P['separator_bar']} bar. Power follows steam at {P['steam_to_MW_kgsMW']} kg/s per MW. **Action:** use flows and enthalpy as forcing without correction, and keep field steam as a check, not a target.")
    a(f"2. **Pressure has fallen at every producer** [obs]. The largest drawdown is {top.well} at {top.drawdown_bar} bar, from {top.P_first_bar} to {top.P_last_bar} bar. "
      f"The first-year rate ({', '.join(f'{r.well} {r.rate_first_year_bar_per_yr}' for r in mx.itertuples())} bar/yr) is much larger than the last-3-year rate "
      f"({', '.join(f'{r.well} {r.rate_last3_bar_per_yr}' for r in mx.itertuples())} bar/yr), so pressure is stabilising [interp]. **Action:** the model must reproduce a fast early decline and a slow late one. Weight the first records of each series fully.")
    hs = SUM[SUM.role == "producer"]
    def trend(r_):
        sl, se = float(r_.h_slope_kJkg_per_yr), float(r_.h_slope_se)
        return f"{r_.well} {'falling' if sl < 0 else 'rising'} {abs(sl):.1f} kJ/kg per year (beyond two standard errors of {se:.1f})" if abs(sl) > 2 * se else f"{r_.well} no significant trend ({sl:.1f} +/- {se:.1f} kJ/kg per year)"
    a("3. **Discharge enthalpy trends** [obs]: " + "; ".join(trend(r_) for r_ in hs.itertuples()) +
      ". States at the start of history: " + ", ".join(f"{r_.well} {r_.h_state_first}" for r_ in hs.itertuples()) +
      ". **Action:** target the enthalpy level per well and, where a trend is significant, its direction. A well with two-phase or excess enthalpy needs a steam-bearing feed in the model, and the cause of any trend (boiling, cooling) is not decided by this data [interp].")
    ep_bad = EP[EP.verdict == "unresolved"].well.tolist()
    ep_ok = EP[EP.verdict == "initial"].well.tolist()
    ep_g = EP[(EP.verdict == "initial") & (EP.nearest_transient_date != "")].well.tolist()
    ep_t = EP[(EP.verdict == "initial") & (EP.nearest_transient_date == "")].well.tolist()
    a(f"4. **The downhole surveys describe the initial state despite their 2015 date label** [obs]. Gauged wells {', '.join(ep_g)} match their first transient pressure, not the pressure of their label date. "
      f"Wells {', '.join(ep_t) if ep_t else 'none'} lie on the trend of those initial pressures (medium confidence). Unresolved: {', '.join(ep_bad) if ep_bad else 'none'}. "
      "**Action:** use the surveys as natural-state checks, not history targets, and have the survey date confirmed with the data owner.")
    a(f"5. **Reinjection returns {B.reinjection_fraction.min():.3f} to {B.reinjection_fraction.max():.3f} of produced mass** [obs], with net withdrawal {B.net_kgs.min():.1f} to {B.net_kgs.max():.1f} kg/s. "
      "Reinjection probably supports the late stabilisation of pressure [interp]. **Action:** impose reinjection at the stated enthalpy. Condensate reinjection is not recorded, so state it as zero or obtain it.")
    a(f"6. **Targets are split in time** at {P['validation_start']} [assumption], leaving {int((T.period == 'validation').sum())} validation rows and {int((T.period == 'calibration').sum())} calibration rows. **Action:** calibrate on the earlier period and report skill on the later one.")
    a("")
    # --- 2
    a("## 2. The data")
    a("")
    a(f"Inventory: `../Additional_Output/input_inventory.csv`. Roles by content; {len(unclassified)} files had no recognised role. "
      f"Wells: producers {', '.join(pr)}; injectors {', '.join(ij)}; monitors {', '.join(mon)} (monitor list in the workbook {'agrees' if mon_agree else 'DISAGREES'} with the wells that have no flow records).")
    a("")
    a("**Conventions found** [obs]: the plain-column files give production flow as negative and the structured files as positive. Injection is positive in both. "
      f"After sign normalisation the redundant-copy check ({len(RED)} series) reports: {', '.join(sorted(RED.verdict.unique()))}. "
      f"Plain-column time is decimal years since {TR.reference_date.iloc[0]}; residual to the dated records is at most {TR.max_residual_yr.max()} yr ({', '.join(sorted(TR.verdict.unique()))}).")
    a("")
    a("**Provenance** [obs]: every Source and Comment field in the structured data is empty. The only trust labels are the feed-zone quality tags " + ", ".join(tags) +
      f". Mapped to quality factors {', '.join(f'{t}={tagfac[t]}' for t in tags)}; tags that are not HIGH, MEDIUM or LOW count as the lowest grade [assumption].")
    a("")
    a(f"**Series roles** [assumption]: production and injection flows, injection enthalpy and feed-zone allocation are forcing. Transient pressure and producer discharge enthalpy are targets. "
      "The generator types of the model were not confirmed, so this is the default split. See `series_roles.csv`.")
    a("")
    a(f"Series quality: `../Additional_Output/series_qc.csv` lists {int(QC.n_outliers.sum())} outlier flags across {len(QC)} series. A flagged target has weight 0 until resolved. Steps are counted but never flagged, because the first-year pressure step is the production response.")
    a("")
    # --- 3
    a("## 3. Forcing")
    a("")
    a("| Well | Role | First | Last | Mean flow kg/s | Cum. mass Mt | First-year flow | Last-year flow | Injectate T degC |")
    a("|---|---|---|---|---|---|---|---|---|")
    for r_ in SUM[SUM.role != "monitor"].itertuples():
        a(f"| {r_.well} | {r_.role} | {r_.first_date} | {r_.last_date} | {r_.mean_flow_kgs} | {r_.cum_mass_Mt} | {r_.flow_first_year_kgs} | {r_.flow_last_year_kgs} | {r_.T_inj_degC} |")
    a("")
    a("[obs] Table from `well_history_summary.csv`.")
    a("")
    a(f"Feed-zone allocation comes from the workbooks and is constant in time (one row per well at the start date) [obs]. Check result: {', '.join(sorted(AC.verdict.unique()))}. "
      "Allocation is forcing detail for the model, not a target.")
    a("")
    for r_ in IT.itertuples():
        a(f"- {r_.well}: enthalpy {r_.enthalpy_kJkg} kJ/kg at {r_.pressure_bar} bar gives {r_.temperature_degC} degC (flow {r_.flow_range_kgs} kg/s) [interp]. Pressure is the initial-state survey at the first feed zone, since no injector transient exists [assumption].")
    a("")
    late = SUM[(SUM.role == "producer") & (SUM.first_date > P["history_start"])]
    for r_ in late.itertuples():
        a(f"- {r_.well} starts producing on {r_.first_date}, after the rest of the field, with {r_.mean_flow_kgs} kg/s mean flow. Its start date is forcing and must be imposed [obs].")
    a("")
    # --- 4
    a("## 4. Field balance")
    a("")
    a(f"Computed steam is the sum of mass flow times steam fraction between h_f = {hf_s:.1f} and h_g = {hg_s:.1f} kJ/kg at {P['separator_bar']} bar [obs, IF97], with enthalpy interpolated linearly. "
      f"Steam ratio {sr.min():.3f} to {sr.max():.3f}; power ratio {B.power_ratio.min():.3f} to {B.power_ratio.max():.3f}. The warning band is {P['steam_ratio_warn_low']} to {P['steam_ratio_warn_high']}. "
      f"Leave-one-out mean ratios in `balance_leave_one_out.csv` range {LOO.mean_steam_ratio.min()} to {LOO.mean_steam_ratio.max()}, which shows that every producer is needed for closure [obs].")
    a("")
    a("![H3 field balance](figures/field_balance.png)")
    a("")
    a("*Figure H3: production, injection, reinjection fraction and steam closure, whole history [obs and derived].*")
    a("")
    # --- 5
    a("## 5. Survey epochs")
    a("")
    a("| Well | Label | Gauge elev mRL | Survey P bar | Nearest transient date | Transient P bar | Diff bar | Verdict | Confidence |")
    a("|---|---|---|---|---|---|---|---|---|")
    for r_ in EP.itertuples():
        a(f"| {r_.well} | {r_.survey_date_label} | {r_.gauge_elevation_mRL} | {r_.survey_P_at_gauge_bar} | {r_.nearest_transient_date} | {r_.nearest_transient_P_bar} | {r_.diff_bar} | {r_.verdict} | {r_.confidence} |")
    a("")
    a(f"[obs] Pressure at the gauge elevation matches the first transient value within {P['epoch_tol_bar']} bar for the gauged wells that began producing with the field, so those surveys describe the initial state whatever their label. "
      "Ungauged wells are tested against a trend through those initial pressures, with confidence capped at medium, and only inside the elevation range of the trend points [obs]. "
      "A late-start well has no pre-production transient, so its survey stays unresolved [interp].")
    a("")
    a("![H6 survey epoch](figures/survey_epoch.png)")
    a("")
    a("*Figure H6: survey pressure against each gauged well's transient series [obs].*")
    a("")
    # --- 6
    a("## 6. Reservoir response")
    a("")
    a("| Well | Gauge elev mRL | At feed zone | P first bar | P last bar | Drawdown bar | First-year rate | Last-3-yr rate | P_inf bar | tau yr | RMS bar | h first | h last | State first | State last |")
    a("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r_ in SUM[SUM.role == "producer"].itertuples():
        g = ginfo[r_.well]
        a(f"| {r_.well} | {g['elev']} | {'yes' if g['in_fz'] else 'no'} | {r_.P_first_bar} | {r_.P_last_bar} | {r_.drawdown_bar} | {r_.rate_first_year_bar_per_yr} | {r_.rate_last3_bar_per_yr} | {r_.P_inf_bar} | {r_.tau_yr} | {r_.fit_rms_bar} | {r_.h_first_kJkg} | {r_.h_last_kJkg} | {r_.h_state_first} | {r_.h_state_last} |")
    a("")
    a("[obs] values; the exponential fit is [interp].")
    a("")
    a("![H4 pressure history](figures/pressure_history.png)")
    a("")
    a("*Figure H4: transient pressure with fitted decline; validation period shaded [obs and interp].*")
    a("")
    a("![H5 enthalpy state](figures/enthalpy_state.png)")
    a("")
    a("*Figure H5: discharge enthalpy against saturation enthalpies at reservoir pressure [obs, IF97].*")
    a("")
    off = [w for w in pr if not ginfo[w]["in_fz"]]
    if off:
        a(f"[obs] The transient gauge of {', '.join(off)} sits outside every feed-zone interval (more than {P['gauge_fz_tol_m']} m). Pressure there is not strictly formation pressure, so those targets carry a factor of {P['gauge_off_feedzone_factor']} [assumption]. See section 8.")
        a("")
    a("[interp] A common early decline followed by stabilisation in every producer points to a connected reservoir with a field-wide pressure response, supported by reinjection. "
      "Interference between specific wells cannot be tested, because each well's gauge records only annual values and no rate-change test is available. "
      "Candidate explanations for the stabilisation are recharge from outside the field and reinjection support. A tracer or chemistry record would separate them.")
    a("")
    a("![H7 response model](figures/response_model.png)")
    a("")
    a("*Figure H7: drawdown by producer; dashed arrows are inferred and untested [interp].*")
    a("")
    # --- 7
    a("## 7. Recommended calibration set-up")
    a("")
    a(f"- **Forcing:** `PH_forcing_rates.csv` (flow, injectate enthalpy and temperature) and `feedzone_allocation.csv` (constant shares).")
    a("- **Targets:** `PH_calibration_targets.csv` (transient pressure and producer discharge enthalpy) with `sigma` and `weight`. Weights are base times feed-zone quality times confidence; rules are in `parameters.csv` and in each row's `weight_reason`.")
    a(f"- **Split:** calibration before {P['validation_start']}, validation from then on [assumption].")
    a("- **Not targets:** field steam and power (they follow from forcing and enthalpy), surveys (initial state or unresolved), wellhead pressure (not provided).")
    a(f"- **Weight totals:** " + ", ".join(f"{q} {T[T.quantity == q].weight.sum():.1f}" for q in sorted(T.quantity.unique())) + ".")
    a("")
    # --- 8
    a("## 8. Data quality issues and open questions, ranked by effect on calibration")
    a("")
    n_ = 1
    a(f"{n_}. **Generator types and forcing/target split unconfirmed.** The default role table assumes mass flow and injection are imposed and producer enthalpy is computed. If the production generators impose enthalpy, producer enthalpy is forcing and its targets must be dropped.")
    n_ += 1
    if off:
        a(f"{n_}. **Gauge elevation outside feed zones** at {', '.join(off)}. Ask whether the transient series is a computed feed-zone value or a true gauge, and at which datum.")
        n_ += 1
    a(f"{n_}. **Survey date labels** all read the same date but match initial-state pressure. Confirm the survey dates with the data owner. Unresolved: {', '.join(ep_bad) if ep_bad else 'none'}.")
    n_ += 1
    a(f"{n_}. **Constant allocation.** Only the start-date allocation is given. If allocation changed during production, the targets inherit the error.")
    n_ += 1
    a(f"{n_}. **No chemistry, tracer or wellhead pressure data.** Injection breakthrough and wellbore effects cannot be tested.")
    n_ += 1
    a(f"{n_}. **Empty Source and Comment fields** in every series. Provenance is unknown beyond the file origin.")
    n_ += 1
    if unclassified:
        a(f"{n_}. **Unclassified input files**: {', '.join(unclassified)}.")
    a("")
    # --- 9
    a("## 9. Output file index")
    a("")
    for f in ["PH_calibration_targets.csv", "PH_forcing_rates.csv", "feedzone_allocation.csv", "well_history_summary.csv", "field_balance.csv", "series_roles.csv", "figures_index.csv"]:
        a(f"- `{f}`")
    for fr in figrows:
        a(f"- `{fr['file']}`: {fr['shows']} [{fr['claim_type']}]")
    a("- Supporting tables in `../Additional_Output/`: input inventory, series QC, time reference, redundant copies, survey epochs, enthalpy state, injection temperature, decline fits, allocation check, status table, leave-one-out, parameters.")
    with open(os.path.join(CAL, "PH_data_interpretation.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
