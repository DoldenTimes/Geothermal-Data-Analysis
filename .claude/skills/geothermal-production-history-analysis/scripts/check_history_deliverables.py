"""Acceptance check for a production-history analysis run (default contract in
references/output_contract.md).

Dataset-agnostic. Run from the project root after the final run of
Scripts/production_history_analysis.py:

    python .claude/skills/geothermal-production-history-analysis/scripts/check_history_deliverables.py
    python .../check_history_deliverables.py --rerun     # also re-run the script in a temp copy

Options:
    --root DIR     project to check (default: current directory)
    --outdir DIR   output folder name under the root (default Output)
    --inputs DIR   input directory; if given, every file in it must be covered by input_inventory.csv

It only reads inputs. It writes Output/Additional_Output/acceptance_check.txt and exits 1 if any
check FAILs, 0 otherwise. Explain every WARN in the process log.

Checks (ID: what it catches):
  I1  input inventory: columns, paths exist, (with --inputs) every input file covered
  F1  required files exist in their folders
  F2  figures_index.csv lists every standard figure; every listed file exists
  F3  Calibration_Input holds only standard files; nothing loose in Output/
  S1  required leading columns, in order, in every standard CSV
  S2  UTF-8, LF line endings, ISO dates, integer feed-zone numbers
  S3  fixed row order: dates non-decreasing within each well and quantity
  C1  sign and unit convention: flows non-negative, type in {production, injection}
  C2  targets table: allowed quantity, role, period, epoch; unresolved epoch is never a target
  C3  forcing and target are disjoint (a series imposed on the model is not also a target)
  C4  time_yr agrees with date through one reference date (365.25 d/yr, tolerance 4 d)
  C5  calibration/validation split: both present, validation after calibration
  C6  enthalpy state recomputed with IAPWS-IF97 (if iapws is installed) and steam table validated
  B1  field balance: steam ratio within 0.97-1.03 (WARN) or 0.90-1.10 (FAIL); ratios recomputed
  B2  balance mass terms: net = production - injection; reinjection fraction; match forcing table
  W1  weights in [0, 1], sigma > 0, flagged rows weight 0, weight_reason filled
  W2  survey epoch and confidence agree across files; uniform confidence or weights is a WARN
  R1  every number in the report can be found in an output table (FAIL above 25 % unmatched)
  R2  the analysis script writes the report
  R3  (--rerun) re-running the script reproduces every CSV and the report
  R4  no unfilled template text ({name}, nan) in the report
  P1  the process log has the prompt, departures and the acceptance-check output
"""
import argparse
import datetime as dt
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

OUTDIR = "Output"
CAL = os.path.join(OUTDIR, "Calibration_Input")
ADD = os.path.join(OUTDIR, "Additional_Output")
SCRIPT = os.path.join("Scripts", "production_history_analysis.py")

COLS = {
    "PH_calibration_targets.csv": ["well", "quantity", "date", "time_yr", "value", "unit", "sigma",
                                   "elevation_mRL", "feedzone", "block", "role", "period", "epoch",
                                   "confidence", "quality_flag", "weight", "weight_reason", "source"],
    "PH_forcing_rates.csv": ["well", "type", "date", "time_yr", "mass_flow_kgs", "enthalpy_kJkg",
                             "temperature_degC", "source", "quality_flag"],
    "feedzone_allocation.csv": ["well", "type", "date", "feedzone", "proportion", "top_mRL",
                                "bottom_mRL", "mid_mRL", "quality", "block"],
    "well_history_summary.csv": ["well", "role", "first_date", "last_date", "n_points",
                                 "longest_gap_days", "cum_mass_Mt", "mean_flow_kgs",
                                 "flow_first_year_kgs", "flow_last_year_kgs", "h_first_kJkg",
                                 "h_last_kJkg", "h_slope_kJkg_per_yr", "h_state_first",
                                 "h_state_last", "P_first_bar", "P_last_bar", "drawdown_bar",
                                 "rate_first_year_bar_per_yr", "rate_last3_bar_per_yr", "P_inf_bar",
                                 "tau_yr", "fit_rms_bar", "T_inj_degC", "survey_epoch",
                                 "survey_confidence"],
    "field_balance.csv": ["date", "time_yr", "prod_mass_kgs", "inj_mass_kgs", "net_kgs",
                          "reinjection_fraction", "steam_computed_kgs", "steam_reported_kgs",
                          "steam_ratio", "power_computed_MW", "power_reported_MW", "power_ratio"],
    "series_roles.csv": ["well", "quantity", "role", "reason", "n_points", "first_date", "last_date"],
    "figures_index.csv": ["figure_id", "file", "shows", "wells", "period", "data_sources", "claim_type"],
}
ADD_COLS = {
    "input_inventory.csv": ["role", "path", "note"],
    "series_qc.csv": ["well", "quantity", "n_points", "first_date", "last_date", "median_step_days",
                      "longest_gap_days", "min", "max", "n_zero", "n_negative_source", "n_outliers",
                      "n_steps", "source_sign"],
    "time_reference_check.csv": ["source", "reference_date", "days_per_year", "max_residual_yr", "verdict"],
    "redundant_copy_check.csv": ["well", "quantity", "n_json", "n_dat", "max_abs_value_diff",
                                 "max_time_diff_yr", "sign_json", "sign_dat", "verdict"],
    "survey_epoch_check.csv": ["well", "survey_date_label", "gauge_elevation_mRL", "survey_P_at_gauge_bar",
                               "nearest_transient_date", "nearest_transient_P_bar", "diff_bar",
                               "verdict", "confidence"],
    "enthalpy_state.csv": ["well", "date", "h_kJkg", "P_res_bar", "hf_kJkg", "hg_kJkg", "state",
                           "T_equiv_degC", "x_res"],
    "injection_temperature.csv": ["well", "enthalpy_kJkg", "pressure_bar", "temperature_degC",
                                  "flow_range_kgs"],
    "pressure_decline_fits.csv": ["well", "elevation_mRL", "P0_bar", "P_inf_bar", "tau_yr", "rms_bar",
                                  "n_points", "form", "verdict"],
    "feedzone_allocation_check.csv": ["well", "type", "n_feedzones_design", "n_columns", "sum_min",
                                      "sum_max", "n_dates", "verdict"],
    "status_table.csv": ["well", "status", "start_date", "end_date"],
}
FIXED = {}


def set_outdir(outdir):
    """Point the checker at another output folder (for example when Output/ holds another stage)."""
    global OUTDIR, CAL, ADD, FIXED
    OUTDIR = outdir
    CAL = os.path.join(OUTDIR, "Calibration_Input")
    ADD = os.path.join(OUTDIR, "Additional_Output")
    FIXED = {"PH_data_interpretation.md": CAL, **{k: CAL for k in COLS}, **{k: ADD for k in ADD_COLS}}


set_outdir(OUTDIR)
STD_FIG_PATTERNS = [r"^field_overview\.png$", r"^rates_.+\.png$", r"^field_balance\.png$",
                    r"^pressure_history\.png$", r"^enthalpy_state\.png$", r"^survey_epoch\.png$",
                    r"^response_model\.png$"]
QUANTITIES = {"P_transient", "P_downhole", "T_downhole", "h_discharge", "steam_flow", "power"}
EPOCHS = {"initial", "history", "unresolved"}
FLAGS = {"ok", "gap_filled", "outlier", "step", "unresolved"}
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")

results = []


def record(cid, status, msg):
    results.append((cid, status, msg))


def path(root, name):
    return os.path.join(root, FIXED[name], name)


def read(root, name, **kw):
    p = path(root, name)
    return pd.read_csv(p, **kw) if os.path.exists(p) else None


def blank(s):
    return s.isna() | (s.astype(str).str.strip() == "")


# ------------------------------------------------------------------------------ thermo
def validate_if97():
    try:
        from iapws import IAPWS97
    except ImportError:
        return None
    t = IAPWS97(P=0.101325, x=0).T - 273.15
    t100 = IAPWS97(P=10.0, x=0).T - 273.15
    hf, hg = IAPWS97(P=0.55, x=0).h, IAPWS97(P=0.55, x=1).h
    ok = abs(t - 99.974) < 0.1 and abs(t100 - 311.0) < 0.1 and abs(hf - 656) < 2 and abs(hg - 2752) < 2
    return ok


# ------------------------------------------------------------------------------ checks
def check_inventory(root, inputs):
    p = path(root, "input_inventory.csv")
    if not os.path.exists(p):
        return record("I1", "FAIL", "input_inventory.csv missing")
    inv = pd.read_csv(p, dtype=str).fillna("")
    if list(inv.columns[:3]) != ["role", "path", "note"]:
        return record("I1", "FAIL", f"inventory columns are {list(inv.columns)}")
    missing = [x for x in inv["path"] if x and not os.path.exists(os.path.join(root, x))]
    if missing:
        record("I1", "FAIL", f"{len(missing)} inventory paths do not exist, e.g. {missing[:3]}")
    if inputs:
        covered = [os.path.normpath(os.path.join(root, x)) for x in inv["path"] if x]
        unc = []
        for f in glob.glob(os.path.join(inputs, "**", "*"), recursive=True):
            if os.path.isfile(f) and not any(os.path.normpath(f) == c or
                                             os.path.normpath(f).startswith(c + os.sep) for c in covered):
                unc.append(os.path.relpath(f, root))
        if unc:
            record("I1", "FAIL", f"{len(unc)} input files not covered, e.g. {unc[:3]}")
        else:
            record("I1", "PASS", "every input file is covered by the inventory")
    elif not missing:
        record("I1", "PASS", "inventory readable, paths exist (use --inputs to test coverage)")


def check_files(root):
    miss = [n for n in FIXED if not os.path.exists(path(root, n))]
    record("F1", "FAIL" if miss else "PASS", f"missing: {miss}" if miss else "all required files exist")
    for n in ("run_console_log.txt", "process_log.md"):
        if not os.path.exists(os.path.join(root, ADD, n)):
            record("F1", "WARN", f"{n} missing (needed before finishing)")


def check_figures(root):
    figdir = os.path.join(root, CAL, "figures")
    files = sorted(os.listdir(figdir)) if os.path.isdir(figdir) else []
    idx = read(root, "figures_index.csv")
    if idx is None:
        return
    listed = set(idx["file"].astype(str).map(os.path.basename))
    bad = [f for f in files if not any(re.match(p, f) for p in STD_FIG_PATTERNS)]
    absent = [f for f in listed if f not in files]
    unlisted = [f for f in files if f not in listed]
    missing_ids = [i for i in ["H1", "H2", "H3", "H4", "H5", "H6", "H7"]
                   if i not in set(idx["figure_id"].astype(str))]
    st = "FAIL" if absent or unlisted or missing_ids else "PASS"
    record("F2", st, f"missing ids {missing_ids}; listed but absent {absent}; unlisted {unlisted}"
           if st == "FAIL" else f"{len(files)} figures indexed")
    loose = [f for f in os.listdir(os.path.join(root, OUTDIR)) if f not in ("Calibration_Input", "Additional_Output")]
    extra = [f for f in os.listdir(os.path.join(root, CAL))
             if f not in COLS and f != "PH_data_interpretation.md" and f != "figures"]
    record("F3", "FAIL" if bad or loose or extra else "PASS",
           f"non-standard figures {bad}; loose in Output {loose}; extra in Calibration_Input {extra}"
           if bad or loose or extra else "placement ok")


def check_columns_and_formats(root):
    bad = []
    for name, cols in {**COLS, **ADD_COLS}.items():
        p = path(root, name) if name in FIXED else None
        if not p or not os.path.exists(p):
            continue
        df = pd.read_csv(p, nrows=0)
        if list(df.columns[:len(cols)]) != cols:
            bad.append((name, [c for c in cols if c not in df.columns] or "order"))
    record("S1", "FAIL" if bad else "PASS", f"column problems: {bad}" if bad else "columns ok")
    probs = []
    for name in FIXED:
        p = path(root, name)
        if not os.path.exists(p):
            continue
        raw = open(p, "rb").read()
        try:
            raw.decode("utf-8")
        except UnicodeDecodeError:
            probs.append(f"{name}: not UTF-8")
        if b"\r\n" in raw:
            probs.append(f"{name}: CRLF")
        if name.endswith(".csv"):
            df = pd.read_csv(p, dtype=str).fillna("")
            for c in df.columns:
                if c.endswith("date") or c == "date" or c.endswith("_date") or c == "survey_date_label":
                    vals = df[c][df[c] != ""]
                    if len(vals) and not vals.str.match(DATE_RE).all():
                        probs.append(f"{name}.{c}: non-ISO dates")
            if "feedzone" in df.columns:
                fz = df["feedzone"][df["feedzone"] != ""]
                if not fz.str.match(r"^\d+$").all():
                    probs.append(f"{name}.feedzone: not integers")
    record("S2", "FAIL" if probs else "PASS", "; ".join(probs[:6]) if probs else "UTF-8, LF, ISO dates")
    order = []
    for name, keys in (("PH_calibration_targets.csv", ["well", "quantity"]), ("PH_forcing_rates.csv", ["well", "type"])):
        df = read(root, name)
        if df is None or df.empty:
            continue
        for k, g in df.groupby(keys, sort=False):
            d = pd.to_datetime(g["date"], errors="coerce")
            if not d.is_monotonic_increasing:
                order.append(f"{name}:{k}")
    record("S3", "FAIL" if order else "PASS", f"dates not ordered in {order[:4]}" if order else "row order ok")


def check_conventions(root):
    f = read(root, "PH_forcing_rates.csv")
    if f is None:
        return
    probs = []
    if (pd.to_numeric(f["mass_flow_kgs"], errors="coerce") < 0).any():
        probs.append("negative mass_flow_kgs (signed flow written)")
    if not set(f["type"]).issubset({"production", "injection"}):
        probs.append(f"type values {sorted(set(f['type']))}")
    if f["quality_flag"].isin(FLAGS).all() is False or not set(f["quality_flag"].fillna("ok")).issubset(FLAGS):
        probs.append("unknown quality_flag")
    bal = read(root, "field_balance.csv")
    if bal is not None and ((bal[["prod_mass_kgs", "inj_mass_kgs"]] < 0).any().any()):
        probs.append("negative production or injection in field_balance")
    record("C1", "FAIL" if probs else "PASS", "; ".join(probs) if probs else "flows non-negative, types valid")

    t = read(root, "PH_calibration_targets.csv")
    if t is None:
        return
    probs = []
    if not set(t["quantity"]).issubset(QUANTITIES):
        probs.append(f"quantities {sorted(set(t['quantity']) - QUANTITIES)}")
    if not (t["role"] == "target").all():
        probs.append("role not 'target' in targets table")
    if not set(t["period"]).issubset({"calibration", "validation"}):
        probs.append("period values")
    if not set(t["epoch"]).issubset(EPOCHS):
        probs.append("epoch values")
    if (t["epoch"] == "unresolved").any():
        probs.append("unresolved-epoch rows used as targets")
    if (t["epoch"].eq("initial") & t["quantity"].isin(["P_downhole", "T_downhole"]) & (t["period"] == "calibration")).any():
        probs.append("initial-epoch surveys used as history targets")
    record("C2", "FAIL" if probs else "PASS", "; ".join(probs) if probs else "targets table valid")

    prod_h = set(f.loc[(f["type"] == "production") & f["enthalpy_kJkg"].notna(), "well"])
    clash = sorted(prod_h & set(t.loc[t["quantity"] == "h_discharge", "well"]))
    record("C3", "FAIL" if clash else "PASS",
           f"enthalpy both imposed and targeted for {clash}" if clash else "forcing and targets disjoint")

    refs = []
    for df in (f, t):
        d = pd.to_datetime(df["date"], errors="coerce")
        refs.append(d - pd.to_timedelta(pd.to_numeric(df["time_yr"], errors="coerce") * 365.25, unit="D"))
    allref = pd.concat(refs).dropna()
    spread = (allref.max() - allref.min()).days if len(allref) else None
    record("C4", "FAIL" if spread is None or spread > 4 else "PASS",
           f"time_yr implies reference dates spread over {spread} days" if spread is None or spread > 4
           else f"single reference date {allref.min().date()} (spread {spread} d)")

    cal, val = t[t.period == "calibration"], t[t.period == "validation"]
    if cal.empty or val.empty:
        record("C5", "FAIL", "calibration or validation period empty")
    elif pd.to_datetime(val["date"]).min() < pd.to_datetime(cal["date"]).max():
        record("C5", "FAIL", "validation observations earlier than calibration observations")
    else:
        record("C5", "PASS", f"{len(cal)} calibration, {len(val)} validation rows, split in time")

    ok = validate_if97()
    if ok is None:
        record("C6", "WARN", "iapws not installed: enthalpy state and steam table not recomputed")
    elif not ok:
        record("C6", "FAIL", "IF97 implementation fails verification values")
    else:
        from iapws import IAPWS97
        es = read(root, "enthalpy_state.csv")
        bad = 0
        if es is not None and len(es):
            for _, r in es.dropna(subset=["P_res_bar"]).sample(min(len(es), 40), random_state=0).iterrows():
                P = r.P_res_bar / 10
                if P < 22.064:
                    if abs(IAPWS97(P=P, x=0).h - r.hf_kJkg) > 0.5 or abs(IAPWS97(P=P, x=1).h - r.hg_kJkg) > 0.5:
                        bad += 1
                    st = "liquid" if r.h_kJkg < r.hf_kJkg else ("two_phase" if r.h_kJkg <= r.hg_kJkg else "excess")
                    if not str(r.state).replace("-", "_").startswith(st[:4]):
                        bad += 1
        record("C6", "FAIL" if bad else "PASS", f"{bad} enthalpy-state rows disagree with IF97" if bad
               else "IF97 verified; enthalpy states reproduced")


def check_balance(root):
    b = read(root, "field_balance.csv")
    if b is None or b.empty:
        return
    r = b["steam_ratio"].dropna()
    calc = (b["steam_computed_kgs"] / b["steam_reported_kgs"]).dropna()
    if len(r) and not np.allclose(r.values, calc.values[:len(r)], atol=0.002):
        record("B1", "FAIL", "steam_ratio is not computed/reported")
    elif len(r) and (r.min() < 0.90 or r.max() > 1.10):
        record("B1", "FAIL", f"steam ratio {r.min():.3f}-{r.max():.3f} outside 0.90-1.10")
    elif len(r) and (r.min() < 0.97 or r.max() > 1.03):
        record("B1", "WARN", f"steam ratio {r.min():.3f}-{r.max():.3f} outside 0.97-1.03: explain in log")
    else:
        record("B1", "PASS", f"steam ratio {r.min():.3f}-{r.max():.3f}" if len(r) else "no steam ratio rows")
    probs = []
    if not np.allclose(b["net_kgs"], b["prod_mass_kgs"] - b["inj_mass_kgs"], atol=0.05):
        probs.append("net != production - injection")
    rf = (b["inj_mass_kgs"] / b["prod_mass_kgs"].replace(0, np.nan)).dropna()
    if len(rf) and not np.allclose(rf.values, b.loc[rf.index, "reinjection_fraction"].values, atol=0.005):
        probs.append("reinjection_fraction != injection/production")
    f = read(root, "PH_forcing_rates.csv")
    if f is not None and len(f):
        p = f[f.type == "production"].groupby("date")["mass_flow_kgs"].sum()
        m = b.set_index("date")["prod_mass_kgs"]
        common = m.index.intersection(p.index)
        if len(common) and (np.abs(m[common] - p[common]) > 0.5).mean() > 0.05:
            probs.append("production in field_balance differs from the forcing table on over 5 % of dates")
    record("B2", "FAIL" if probs else "PASS", "; ".join(probs) if probs else "mass terms consistent")


def check_weights(root):
    t = read(root, "PH_calibration_targets.csv")
    if t is None or t.empty:
        return
    probs = []
    w = pd.to_numeric(t["weight"], errors="coerce")
    if w.isna().any() or ((w < 0) | (w > 1)).any():
        probs.append("weights outside [0, 1] or missing")
    if (pd.to_numeric(t["sigma"], errors="coerce") <= 0).any():
        probs.append("sigma not positive")
    if ((t["quality_flag"].fillna("ok") != "ok") & (w > 0)).any():
        probs.append("flagged rows with non-zero weight")
    if blank(t["weight_reason"]).any():
        probs.append("empty weight_reason")
    record("W1", "FAIL" if probs else "PASS", "; ".join(probs) if probs else "weights valid")
    se = read(root, "survey_epoch_check.csv")
    hs = read(root, "well_history_summary.csv")
    msgs, st = [], "PASS"
    if se is not None and hs is not None and len(se):
        a = se.set_index("well")[["verdict", "confidence"]]
        b = hs.set_index("well")[["survey_epoch", "survey_confidence"]]
        common = a.index.intersection(b.index)
        diff = [w_ for w_ in common if (str(a.loc[w_, "verdict"]), str(a.loc[w_, "confidence"])) !=
                (str(b.loc[w_, "survey_epoch"]), str(b.loc[w_, "survey_confidence"]))]
        if diff:
            st = "FAIL"
            msgs.append(f"epoch/confidence differ between files for {diff}")
        if len(a) > 1 and a["confidence"].nunique() == 1:
            st = "WARN" if st == "PASS" else st
            msgs.append("survey confidence is uniform: justify in the report")
    if w.nunique() == 1:
        st = "WARN" if st == "PASS" else st
        msgs.append("all weights identical")
    record("W2", st, "; ".join(msgs) if msgs else "epochs consistent and weights vary")


def numbers(text):
    return {round(float(x), 6) for x in re.findall(r"(?<![\w.])-?\d+(?:\.\d+)?(?![\w.])", text)}


def check_report(root):
    p = path(root, "PH_data_interpretation.md")
    if not os.path.exists(p):
        return
    text = open(p, encoding="utf-8").read()
    body = re.sub(r"\]\([^)]*\)", "]", text)
    body = re.sub(r"`[^`]*`", "", body)
    probs = [m for m in re.findall(r"\{[A-Za-z_]+\}|\bnan\b|\bNaN\b|TODO|XXX", body)]
    record("R4", "FAIL" if probs else "PASS", f"template text {sorted(set(probs))}" if probs else "no template text")
    table = set()
    for d in (CAL, ADD):
        for f in glob.glob(os.path.join(root, d, "*.csv")):
            try:
                for v in pd.read_csv(f).select_dtypes("number").values.ravel():
                    if np.isfinite(v):
                        table |= {round(float(v), 6), round(float(v), 3), round(float(v), 2), round(float(v), 1), round(float(v), 0)}
            except Exception:
                pass
    nums = [n for n in numbers(body) if not (1900 <= n <= 2100) and abs(n) > 9 or (abs(n) <= 9 and n != int(n))]
    if nums:
        miss = [n for n in nums if n not in table]
        frac = len(miss) / len(nums)
        record("R1", "FAIL" if frac > 0.25 else ("WARN" if frac > 0.10 else "PASS"),
               f"{len(miss)}/{len(nums)} report numbers not found in any table ({frac:.0%})")
    sp = os.path.join(root, SCRIPT)
    ok = os.path.exists(sp) and "PH_data_interpretation" in open(sp, encoding="utf-8").read()
    record("R2", "PASS" if ok else "FAIL", "script writes the report" if ok else f"{SCRIPT} does not write the report")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def check_rerun(root):
    before = {n: sha(path(root, n)) for n in FIXED if os.path.exists(path(root, n))}
    tmp = tempfile.mkdtemp()
    try:
        dst = os.path.join(tmp, "p")
        shutil.copytree(root, dst, ignore=shutil.ignore_patterns(OUTDIR, ".git", "__pycache__"))
        r = subprocess.run([sys.executable, SCRIPT, "--outdir", OUTDIR], cwd=dst, capture_output=True, text=True)
        if r.returncode != 0:
            return record("R3", "FAIL", f"script failed: {r.stderr[-300:]}")
        diff = [n for n in before if not os.path.exists(os.path.join(dst, FIXED[n], n))
                or sha(os.path.join(dst, FIXED[n], n)) != before[n]]
        record("R3", "FAIL" if diff else "PASS", f"not reproduced: {diff}" if diff else "clean re-run reproduces all outputs")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def check_log(root):
    p = os.path.join(root, ADD, "process_log.md")
    if not os.path.exists(p):
        return record("P1", "FAIL", "process_log.md missing")
    t = open(p, encoding="utf-8").read().lower()
    miss = [k for k in ("prompt", "departure", "acceptance") if k not in t]
    record("P1", "FAIL" if miss else "PASS", f"log lacks sections {miss}" if miss else "process log complete")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--inputs", default=None)
    ap.add_argument("--outdir", default="Output", help="output folder under the root (default Output)")
    ap.add_argument("--rerun", action="store_true")
    a = ap.parse_args()
    root = os.path.abspath(a.root)
    set_outdir(a.outdir)
    inputs = os.path.abspath(a.inputs) if a.inputs else None
    if not os.path.isdir(os.path.join(root, OUTDIR)):
        print("No output folder: run the analysis script first")
        sys.exit(1)
    check_inventory(root, inputs)
    check_files(root)
    check_figures(root)
    check_columns_and_formats(root)
    check_conventions(root)
    check_balance(root)
    check_weights(root)
    check_report(root)
    if a.rerun:
        check_rerun(root)
    check_log(root)
    lines = [f"{c:<3} {s:<5} {m}" for c, s, m in results]
    n_fail = sum(s == "FAIL" for _, s, _ in results)
    n_warn = sum(s == "WARN" for _, s, _ in results)
    lines.append(f"SUMMARY: {n_fail} FAIL, {n_warn} WARN, {len(results) - n_fail - n_warn} PASS")
    out = "\n".join(lines)
    print(out)
    os.makedirs(os.path.join(root, ADD), exist_ok=True)
    with open(os.path.join(root, ADD, "acceptance_check.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write(out + "\n")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
