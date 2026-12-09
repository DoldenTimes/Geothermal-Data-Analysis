#!/usr/bin/env python
"""Natural-state analysis of well data -> calibration targets, checks, figures and report.

Run from the project root:   python Scripts/natural_state_analysis.py
Regenerates every file under Output/ (the process log excepted, which is hand-written).
Inputs under Baseline/ are read-only.  Contract: default output contract of the
geothermal-data-analysis skill (no project CLAUDE.md exists).
"""
import ast
import csv
import datetime as dt
import glob
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd

BASE = "Baseline"
DATA = os.path.join(BASE, "Teaching_Model_3D", "Data")
MODEL = os.path.join(BASE, "Teaching_Model_3D", "Models", "TE14515")
CAL = os.path.join("Output", "Calibration_Input")
ADD = os.path.join("Output", "Additional_Output")
CALFIG = os.path.join(CAL, "figures")
ADDFIG = os.path.join(ADD, "figures")

G = 9.80665
P_ATM = 1.01325
P_CRIT = 220.64
PRESS_RES = 0.1          # bar, resolution of the pressure data (1 decimal place)
TEMP_RES = 0.1           # degC
TOL_MIN_BAR = 3.0        # [default] trend tolerance floor
INJ_UNC = 2.0            # [default] degC, combined injectate-temperature uncertainty
CONF_FACTOR = {"high": 1.0, "medium": 0.75, "low": 0.5}
QUALITY_FACTOR = {"HIGH": 1.0, "MEDIUM": 0.8, "LOW": 0.5}
BAND_H = 500.0

LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


# ======================================================================================
# IAPWS-IF97 (Region 4 own implementation; Region 1 from the iapws package), validated
# ======================================================================================
_N = [None, 0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
      -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
      -0.23855557567849, 0.65017534844798e3]


def tsat_c(p_bar):
    """IF97 Region 4 saturation temperature (degC); NaN at or above the critical pressure."""
    p = p_bar / 10.0
    if not (611.213e-6 <= p < 22.064):
        return float("nan")
    n = _N
    b = p ** 0.25
    e = b * b + n[3] * b + n[6]
    f = n[1] * b * b + n[4] * b + n[7]
    g = n[2] * b * b + n[5] * b + n[8]
    d = 2 * g / (-f - math.sqrt(f * f - 4 * e * g))
    t = (n[10] + d - math.sqrt((n[10] + d) ** 2 - 4 * (n[9] + n[10] * d))) / 2
    return t - 273.15


from iapws import IAPWS97  # noqa: E402


def rho_liq(p_bar, t_c):
    """Liquid density (kg/m3), IF97 Region 1."""
    return IAPWS97(P=p_bar / 10.0, T=t_c + 273.15).rho


def h_liq(p_bar, t_c):
    return IAPWS97(P=p_bar / 10.0, T=t_c + 273.15).h


def t_from_h(p_bar, h):
    s = IAPWS97(P=p_bar / 10.0, h=h)
    assert s.region == 1 or s.x == 0, "enthalpy is not in the liquid region"
    return s.T - 273.15


def validate_if97():
    """Fail loudly if the steam-table implementation misses published IF97 verification values."""
    # Region 4 (IF97 Table 35) and the two familiar points
    for p_mpa, t_k in [(0.1, 372.755919), (1.0, 453.035632), (10.0, 584.149488)]:
        err = abs(tsat_c(p_mpa * 10) + 273.15 - t_k)
        assert err < 1e-4, f"Region 4 error {err} K at {p_mpa} MPa"
    assert abs(tsat_c(1.01325) - 99.97) < 0.1 and abs(tsat_c(100.0) - 311.0) < 0.1
    # Region 1 (IF97 Table 5): v [m3/kg] and h [kJ/kg]
    for t_k, p_mpa, v, h in [(300, 3, 0.100215168e-2, 0.115331273e3),
                             (300, 80, 0.971180894e-3, 0.184142828e3),
                             (500, 3, 0.120241800e-2, 0.975542239e3)]:
        s = IAPWS97(T=t_k, P=p_mpa)
        assert abs(1 / s.rho - v) / v < 1e-7 and abs(s.h - h) / h < 1e-7, "Region 1 error"
    # the package's Region 4 agrees with the own implementation
    for p in (2.0, 20.0, 60.0, 120.0, 200.0):
        assert abs(IAPWS97(P=p / 10, x=0).T - 273.15 - tsat_c(p)) < 1e-3
    say("IF97 validation passed: Region 4 and Region 1 reproduce published verification values (<1e-4 K).")


# ======================================================================================
# Input readers
# ======================================================================================
def lit(v):
    return ast.literal_eval(v) if isinstance(v, str) else v


def iso(d):
    return dt.datetime.strptime(d, "%d/%m/%Y").date().isoformat()


def well_num(name):
    return int(name.split("-")[1])


def load_wells():
    wells = {}
    for f in glob.glob(os.path.join(DATA, "Data_json", "WELL-*_data.json")):
        d = json.load(open(f))
        w = d["Well_Name"]
        T = d["Downhole_Temperature"]
        P = d["Downhole_Pressure"]
        assert len(T) == 1 and len(P) == 1 and list(T) == list(P), f"{w}: survey dates unexpected"
        date = list(T)[0]
        tz = {float(k): v for k, v in T[date]["Data"].items()}
        pz = {float(k): v for k, v in P[date]["Data"].items()}
        assert set(tz) == set(pz), f"{w}: T and P survey elevations differ"
        track = np.array([lit(x) for x in d["Well_Track"]["Data"]], float)
        design = [lit(x) for x in d["Well_Design"]["Data"]]
        fzs = []
        for x in d["Feed_Zones"]["Data"]:
            top, bot, q = lit(x)
            fzs.append(dict(top=float(top), bottom=float(bot), quality=str(q)))
        wells[w] = dict(
            name=w, raw=d, survey_date=iso(date), tz=tz, pz=pz, track=track, design=design, fz=fzs,
            survey_meta=dict(T_src=T[date].get("Source", ""), T_comment=T[date].get("Comment", ""),
                             P_src=P[date].get("Source", ""), P_comment=P[date].get("Comment", ""),
                             stable=T[date].get("StableFlag"), stableP=P[date].get("StableFlag")),
            design_src=d["Well_Design"].get("Source", ""),
        )
    order = json.load(open(os.path.join(DATA, "Groups_data.json")))["Areas"]
    groups = {k: v for area in order.values() for k, v in area.items()}
    well_order = []
    for g_ in groups.values():
        for w in g_:
            if w not in well_order:
                well_order.append(w)
    assert set(well_order) == set(wells), "well list and well files disagree"
    return {w: wells[w] for w in well_order}, groups


def read_section(path, header, ntok):
    rows, on = [], False
    with open(path) as f:
        for line in f:
            if line.startswith(header):
                on = True
                continue
            if on:
                p = line.split()
                if len(p) != ntok:
                    break
                rows.append(p)
    return rows


def load_grid():
    path = os.path.join(MODEL, "gTE14515.dat")
    lines = open(path).read().split("\n")
    layers_raw = {int(p[0]): (float(p[1]), float(p[2])) for p in read_section(path, "LAYERS", 3)}
    layers = {i: dict(top=layers_raw[i - 1][0], bottom=layers_raw[i][0], centre=layers_raw[i][1])
              for i in sorted(layers_raw) if i > 0}
    # layers must tile
    idx = sorted(layers)
    for a, b in zip(idx[:-1], idx[1:]):
        assert abs(layers[a]["bottom"] - layers[b]["top"]) < 1e-6, "layers do not tile"
    surf = {p[0]: float(p[1]) for p in read_section(path, "SURFA", 2)}
    # vertices: 3-letter name then x, y as fixed-precision decimals
    verts, on = {}, False
    pat = re.compile(r"^([a-z]{3})(\d{7}\.\d{2})(\d{7}\.\d{2})$")
    for l in lines:
        if l.strip() == "VERTICES":
            on = True
            continue
        if on:
            m = pat.match(l.strip())
            if not m:
                break
            verts[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    # columns: a header line "<col><digit> <nvert>" followed by nvert vertex names
    cols, i0 = {}, lines.index("GRID") + 1
    i = i0
    while i < len(lines) and lines[i].strip() != "CONNECTIONS" and lines[i].strip():
        p = lines[i].split()
        if len(p) == 2 and p[1].isdigit() and len(p[0]) >= 4:
            name, nv = p[0][:3], int(p[1])
            cols[name] = [verts[lines[i + 1 + k].strip()] for k in range(nv)]
            i += 1 + nv
        else:
            i += 1
    return dict(layers=layers, surf=surf, verts=verts, cols=cols, path=path)


def load_blocks():
    wj = json.load(open(os.path.join(MODEL, "gTE14515_wells.json")))
    return wj


def load_mapping():
    d = json.load(open(os.path.join(DATA, "Mapping", "Mapping.json")))
    feats = {}
    for name, v in d.items():
        data = v["Data"]
        kind = v.get("type")
        if kind == "multiplot":
            segs = [np.array(s, float) for s in data]
        elif kind == "fill":
            segs = [np.array(data, float)]
        else:
            segs = [np.array(data, float)]
        feats[name] = dict(segs=segs, kind=kind, legend=v.get("legend", ""))
    return feats


# ======================================================================================
# Small helpers
# ======================================================================================
def blocks_at(wj, well, z, tol=0.5):
    hits = []
    for b in wj[well]["Blocks"]:
        top, bot = max(b["interval"]), min(b["interval"])
        if bot - tol <= z <= top + tol:
            hits.append(b["block"])
    return hits


def split_block(b):
    m = re.match(r"^([a-z]{3})(\d+)$", b)
    return m.group(1), int(m.group(2))


def track_xy(track, z):
    zs, xs, ys = track[:, 2], track[:, 0], track[:, 1]
    o = np.argsort(zs)
    return float(np.interp(z, zs[o], xs[o])), float(np.interp(z, zs[o], ys[o]))


def pt_in_poly(x, y, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
    return inside


def dist_pt_seg(p, a, b):
    ab = b - a
    t = np.clip(np.dot(p - a, ab) / np.dot(ab, ab), 0, 1) if np.dot(ab, ab) > 0 else 0.0
    return float(np.linalg.norm(p - (a + t * ab)))


def dist_to_feature(x, y, feat):
    p = np.array([x, y])
    best = np.inf
    for s in feat["segs"]:
        if feat["kind"] == "fill" and pt_in_poly(x, y, s):
            return 0.0
        for a, b in zip(s[:-1], s[1:]):
            best = min(best, dist_pt_seg(p, a, b))
    return best


def interp_desc(zs, vs, z):
    """Linear interpolation on data given top-down; None outside the surveyed range."""
    zs = np.asarray(zs, float)
    vs = np.asarray(vs, float)
    if z > zs.max() + 1e-9 or z < zs.min() - 1e-9:
        return None
    o = np.argsort(zs)
    return float(np.interp(z, zs[o], vs[o]))


def f2(v, nd=2):
    return "" if v is None or (isinstance(v, float) and math.isnan(v)) else round(float(v), nd)


def write_csv(df, folder, name):
    os.makedirs(folder, exist_ok=True)
    df.to_csv(os.path.join(folder, name), index=False, lineterminator="\n", encoding="utf-8")


def write_text(path, txt):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(txt)


# ======================================================================================
# Points, geometry and integrity
# ======================================================================================
def casing_shoe(w):
    """Elevation of the bottom of the (non-slotted) production casing."""
    return min(d[1] for d in w["design"] if not d[3])


def liner_top(w):
    return max(d[0] for d in w["design"] if d[3])


def in_fz(w, z):
    return any(f["bottom"] - 1e-9 <= z <= f["top"] + 1e-9 for f in w["fz"])


def build_points(W, grid, wj):
    rows = []
    for wn, w in W.items():
        col0, _ = split_block(wj[wn]["Blocks"][0]["block"])
        surf = grid["surf"].get(col0, grid["layers"][min(grid["layers"])]["top"])
        w["model_surface"] = surf
        w["top_block"] = wj[wn]["Blocks"][0]["block"]
        shoe = casing_shoe(w)
        for z in sorted(w["tz"], reverse=True):
            T, P = w["tz"][z], w["pz"][z]
            x, y = track_xy(w["track"], z)
            hits = blocks_at(wj, wn, z)
            block = hits[0] if hits else ""
            col, lay = split_block(block) if block else ("", -1)
            ts = tsat_c(P)
            rows.append(dict(
                well=wn, x=round(x, 1), y=round(y, 1), elevation_mRL=z, T_degC=T, P_bar=P,
                Tsat_degC=ts, boiling_margin_degC=(ts - T) if not math.isnan(ts) else float("nan"),
                column=col, layer=lay, block=block, in_feedzone=in_fz(w, z),
                behind_casing=z >= shoe - 1e-9, above_model_surface=z > surf + 1e-6,
                all_blocks="/".join(hits)))
    return pd.DataFrame(rows)


def geometry_table(W, grid, wj, feats):
    rows = []
    for wn, w in W.items():
        tr = w["track"]
        wh = float(tr[0, 2])
        dev = float(np.max(np.hypot(tr[:, 0] - tr[0, 0], tr[:, 1] - tr[0, 1])))
        d = {k: dist_to_feature(tr[0, 0], tr[0, 1], f) for k, f in feats.items()}
        faults = {k: v for k, v in d.items() if k.lower().startswith("fault")}
        water = {k: v for k, v in d.items() if not k.lower().startswith("fault")}
        nf = min(faults, key=faults.get)
        nw = min(water, key=water.get)
        row = dict(well=wn, wellhead_mRL=wh, model_surface_mRL=w["model_surface"],
                   wellhead_minus_surface_m=round(wh - w["model_surface"], 2),
                   max_horizontal_deviation_m=round(dev, 1), nearest_fault=nf,
                   dist_nearest_fault_m=round(faults[nf], 0), nearest_water_body=nw,
                   dist_nearest_water_body_m=round(water[nw], 0))
        for k, v in d.items():
            row["dist_" + re.sub(r"\W+", "_", k) + "_m"] = round(v, 0)
        row["well_x"], row["well_y"] = tr[0, 0], tr[0, 1]
        rows.append(row)
    return pd.DataFrame(rows)


def integrity_checks(W, grid, wj, pts):
    """Integrity cross-checks; returns a DataFrame (check, well, result, detail)."""
    out = []

    def add(chk, well, ok, detail):
        out.append(dict(check=chk, well=well, result="PASS" if ok else "FLAG", detail=detail))

    for wn, w in W.items():
        tr = w["track"]
        zt, zb = tr[:, 2].max(), tr[:, 2].min()
        zs = np.array(list(w["tz"]))
        add("survey within track", wn, zs.max() <= zt + 1e-9 and zs.min() >= zb - 1e-9,
            f"survey {zs.max():g} to {zs.min():g} mRL; track {zt:g} to {zb:g} mRL")
        add("survey reaches wellhead", wn, abs(zs.max() - zt) < 1e-9,
            f"top survey point {zs.max():g} mRL vs wellhead {zt:g} mRL (partial surveys start below wellhead)")
        add("survey reaches total depth", wn, abs(zs.min() - zb) < 1e-9,
            f"deepest survey point {zs.min():g} mRL vs track bottom {zb:g} mRL")
        for i, f in enumerate(w["fz"], 1):
            add(f"feed zone {i} within track", wn, f["bottom"] >= zb and f["top"] <= zt,
                f"{f['top']:g} to {f['bottom']:g} mRL ({f['quality']})")
            lt = liner_top(w)
            lb = min(d[1] for d in w["design"] if d[3])
            add(f"feed zone {i} within slotted liner", wn, f["top"] <= lt and f["bottom"] >= lb,
                f"liner {lt:g} to {lb:g} mRL")
        cas = [d for d in w["design"] if not d[3]][0]
        liner = [d for d in w["design"] if d[3]][0]
        add("casing top = wellhead = first track point", wn, abs(cas[0] - zt) < 1e-9,
            f"casing top {cas[0]:g}, track top {zt:g}")
        add("liner bottom = track bottom", wn, abs(liner[1] - zb) < 0.5, f"liner bottom {liner[1]:g}, track bottom {zb:g}")
        add("casing and liner overlap", wn, liner[0] >= cas[1], f"liner top {liner[0]:g} >= casing shoe {cas[1]:g}")
        # own point-in-polygon column vs well-to-block file
        p = pts[pts.well == wn]
        bad = 0
        for _, r in p.iterrows():
            x, y = track_xy(w["track"], r.elevation_mRL)
            mine = [c for c, poly in grid["cols"].items() if pt_in_poly(x, y, poly)]
            if r.column not in mine:
                bad += 1
        add("own column search = well-to-block file", wn, bad == 0,
            f"{bad}/{len(p)} survey points fall in a different column in my own polygon search")
        # block layer consistent with grid layer elevations
        bad = 0
        for _, r in p.iterrows():
            L = grid["layers"].get(int(r.layer))
            if L is None or not (L["bottom"] - 0.5 <= r.elevation_mRL <= L["top"] + 0.5):
                bad += 1
        add("block layer contains survey elevation", wn, bad == 0, f"{bad}/{len(p)} points outside their block's layer")
        add("wellhead below / at model surface", wn, w["track"][0, 2] <= w["model_surface"] + 1e-6,
            f"wellhead {w['track'][0,2]:g} mRL, model surface {w['model_surface']:g} mRL")
    return pd.DataFrame(out)


def dat_crosscheck(W):
    """Compare plain-column .dat copies with the JSON data, point by point."""
    rows = []
    files = sorted(glob.glob(os.path.join(DATA, "Data_dat", "*.dat")))
    for f in files:
        name = os.path.basename(f)
        m = re.match(r"^Wel(?:l)?(\d+)_(.*)\.dat$", name)
        wn = f"WELL-{int(m.group(1))}"
        kind = m.group(2)
        arr = np.loadtxt(f, ndmin=2)
        w = W[wn]
        raw = w["raw"]
        note = ""
        irregular = not name.startswith(f"Well{int(m.group(1))}_")
        if kind == "downhole_temperature" or kind == "downhole_pressure":
            ref = w["tz"] if kind.endswith("temperature") else w["pz"]
            vals = {round(float(e), 3): float(v) for v, e in arr}
            n_match = sum(1 for z, v in ref.items() if round(z, 3) in vals and abs(vals[round(z, 3)] - v) < 1e-6)
            rows.append(dict(file=name, well=wn, quantity=kind, n_dat=len(arr), n_json=len(ref),
                             n_matching=n_match, max_abs_diff=0.0 if n_match == len(ref) == len(arr) else float("nan"),
                             reference_date="", sign_convention="value elevation_mRL", irregular_name=irregular, note=note))
        else:
            if kind.endswith("transient_pressure"):
                z = kind.split("_")[0]
                series = raw["Transient_Pressure"][z]["Data"]
                sign = 1
            elif kind == "production_mass_flow":
                series = raw["Production_Mass_Flow"]["Data"]
                sign = None
            elif kind == "injection_mass_flow":
                series = raw["Injection_Mass_Flow"]["Data"]
                sign = None
            elif kind == "transient_enthalpy":
                series = raw["Transient_Enthalpy"]["Data"]
                sign = 1
            elif kind == "injection_enthalpy":
                series = raw["Injection_Enthalpy"]["Data"]
                sign = 1
            else:
                rows.append(dict(file=name, well=wn, quantity=kind, note="unrecognised file", irregular_name=True))
                continue
            dts = [dt.datetime.strptime(k, "%d/%m/%Y").date() for k in series]
            vals = np.array(list(series.values()), float)
            t = arr[:, 0]
            # recover the reference date: json date minus time-in-years (365.25 d)
            ref0 = dts[0] - dt.timedelta(days=float(t[0]) * 365.25)
            if sign is None:
                sign = -1 if np.nanmedian(arr[:, 1]) * np.nanmedian(vals) < 0 else 1
            if len(arr) == len(vals):
                diff = float(np.max(np.abs(arr[:, 1] * sign - vals)))
                tdiff = max(abs((dts[i] - ref0).days / 365.25 - t[i]) for i in range(len(dts)))
            else:
                diff, tdiff = float("nan"), float("nan")
            rows.append(dict(file=name, well=wn, quantity=kind, n_dat=len(arr), n_json=len(vals),
                             n_matching=len(vals) if diff < 1e-6 else 0, max_abs_diff=diff,
                             reference_date=ref0.isoformat(),
                             sign_convention="dat = -json" if sign == -1 else "same sign as json",
                             irregular_name=irregular, note=f"max time mismatch {tdiff:.3f} yr"))
    return pd.DataFrame(rows)


# ======================================================================================
# Feed zones, gauge test, pressure trend, injectors, verdicts
# ======================================================================================
def feedzone_table(W, wj, pts, grid):
    rows = []
    for wn, w in W.items():
        p = pts[pts.well == wn]
        zs, Ts, Ps = p.elevation_mRL.values, p.T_degC.values, p.P_bar.values
        fzj = list(wj[wn]["Feed_Zones"].values())
        assert len(fzj) == len(w["fz"]), f"{wn}: feed-zone count differs from the well-to-block file"
        for i, f in enumerate(w["fz"], 1):
            mid = 0.5 * (f["top"] + f["bottom"])
            T = interp_desc(zs, Ts, mid)
            P = interp_desc(zs, Ps, mid)
            ts = tsat_c(P)
            blk = sorted(fzj[i - 1].keys())
            rows.append(dict(well=wn, feedzone=i, top_mRL=f["top"], bottom_mRL=f["bottom"], mid_mRL=mid,
                             quality=f["quality"], T_degC=T, P_bar=P, Tsat_degC=ts,
                             boiling_margin_degC=(ts - T) if not math.isnan(ts) else float("nan"),
                             block=blk[0], thickness_m=f["top"] - f["bottom"],
                             above_model_surface=mid > w["model_surface"] + 1e-6))
    return pd.DataFrame(rows)


def gauge_table(W):
    """Gauge test: survey P at gauge elevation vs the first transient reading."""
    rows = []
    for wn, w in W.items():
        tp = w["raw"].get("Transient_Pressure", {})
        pe = w["raw"].get("Production_Mass_Flow") or w["raw"].get("Injection_Mass_Flow")
        first_flow = iso(list(pe["Data"])[0]) if pe else ""
        if not tp:
            rows.append(dict(well=wn, gauge_elev_mRL="", survey_P_at_gauge_bar="", first_gauge_date="",
                             first_gauge_P_bar="", diff_survey_minus_first_bar="", gauge_n=0,
                             well_first_flow_date=first_flow, at_survey_node=""))
            continue
        z, v = list(tp.items())[0]
        zf = float(z)
        data = v["Data"]
        d0 = list(data)[0]
        sp = interp_desc(list(w["pz"]), list(w["pz"].values()), zf)
        rows.append(dict(well=wn, gauge_elev_mRL=zf, survey_P_at_gauge_bar=round(sp, 3),
                         first_gauge_date=iso(d0), first_gauge_P_bar=data[d0],
                         diff_survey_minus_first_bar=round(sp - data[d0], 3), gauge_n=len(data),
                         well_first_flow_date=first_flow,
                         at_survey_node=bool(any(abs(zf - zz) < 1e-9 for zz in w["pz"]))))
    return pd.DataFrame(rows)


def fit_trend(z, p):
    """Simplest of linear/quadratic that leaves every residual within the pressure resolution;
    otherwise the best (quadratic) fit.  Returns (coeffs, form, rms, within_precision)."""
    z, p = np.asarray(z, float), np.asarray(p, float)
    best = None
    for deg, form in ((1, "linear"), (2, "quadratic")):
        if len(z) <= deg:
            continue
        c = np.polyfit(z, p, deg)
        res = p - np.polyval(c, z)
        rms = float(np.sqrt(np.mean(res ** 2)))
        best = (c, form, rms, bool(np.max(np.abs(res)) <= PRESS_RES + 1e-9))
        if best[3]:
            return best
    return best


def injectate_table(W, fz, pts):
    rows = []
    for wn, w in W.items():
        raw = w["raw"]
        if "Injection_Enthalpy" not in raw:
            continue
        h = np.array(list(raw["Injection_Enthalpy"]["Data"].values()), float)
        flow = np.array(list(raw["Injection_Mass_Flow"]["Data"].values()), float)
        f = fz[fz.well == wn]
        # injection ran from the first record (2014) until the survey (2015-07-29)
        for _, r in f.iterrows():
            tinj = t_from_h(r.P_bar, float(np.median(h)))
            diff = r.T_degC - tinj
            cls = ("hotter" if diff > INJ_UNC else "colder" if diff < -INJ_UNC else "indeterminate")
            # an isothermal open-hole section near the injectate temperature would be an injection signature
            pw = pts[pts.well == wn]
            fl = isothermal_flags(pw.elevation_mRL.values, pw.T_degC.values, ~pw.behind_casing.values)
            near = bool(fl.any() and np.any(np.abs(pw.T_degC.values[fl] - tinj) <= INJ_UNC))
            if cls == "colder" and near:
                cls = "indeterminate"
            rows.append(dict(well=wn, test_level="feed zone %d" % r.feedzone, test_mid_mRL=r.mid_mRL,
                             P_bar=r.P_bar, injectate_enthalpy_kJkg=float(np.median(h)), iso_section_near_injectate_T=near,
                             enthalpy_min_kJkg=h.min(), enthalpy_max_kJkg=h.max(),
                             injectate_T_degC=tinj, formation_T_degC=r.T_degC,
                             formation_minus_injectate_degC=diff, unc_degC=INJ_UNC, class_=cls,
                             injection_first_date=iso(list(raw["Injection_Enthalpy"]["Data"])[0]),
                             median_flow_kgs=float(np.median(flow))))
    return pd.DataFrame(rows)


def isothermal_flags(z, t, openhole):
    """Isothermal section [default]: consecutive open-hole points spanning >= 300 m with T within 5 degC."""
    flag = np.zeros(len(z), bool)
    n = len(z)
    for i in range(n):
        if not openhole[i]:
            continue
        j = i
        while j + 1 < n and openhole[j + 1] and (max(t[i:j + 2]) - min(t[i:j + 2])) <= 5.0:
            j += 1
        if z[i] - z[j] >= 300.0:
            flag[i:j + 1] = True
    return flag


def natural_state(W, pts, fz, gauges, inj):
    """Verdicts per the default rubric.  Returns (verdict DataFrame, trend dict)."""
    # step 1: gauge verification
    verified = []
    gv = {}
    for _, g in gauges.iterrows():
        if g.gauge_n == 0:
            gv[g.well] = None
            continue
        diff = float(g.diff_survey_minus_first_bar)
        pre = g.first_gauge_date <= g.well_first_flow_date or g.first_gauge_date <= "2014-01-01"
        # first gauge reading date equals start of the production record; treated as the pre-production reading
        gv[g.well] = dict(diff=diff, match=abs(diff) <= 2 * 0.5 * PRESS_RES + 1e-9, pre_production=bool(pre))
        if gv[g.well]["match"] and gv[g.well]["pre_production"]:
            verified.append(g.well)
    # step 2: trend from feed-zone pressures of verified wells
    f = fz[fz.well.isin(verified)]
    c, form, rms, ok = fit_trend(f.mid_mRL, f.P_bar)
    zmin, zmax = float(f.mid_mRL.min()), float(f.mid_mRL.max())
    tol = max(TOL_MIN_BAR, 2 * rms)
    trend = dict(coef=c, form=form, rms=rms, within_precision=ok, zmin=zmin, zmax=zmax, tol=tol,
                 n=len(f), wells=verified)
    # step 3: verdict per well
    rows = []
    for wn, w in W.items():
        fw = fz[fz.well == wn].copy()
        fw["trend_P"] = [np.polyval(c, z) if zmin <= z <= zmax else np.nan for z in fw.mid_mRL]
        fw["resid"] = fw.P_bar - fw.trend_P
        have_trend = fw.resid.notna().all() and len(verified) >= 2
        on_trend = bool(have_trend and (fw.resid.abs() <= tol).all())
        maxres = float(fw.resid.abs().max()) if fw.resid.notna().any() else float("nan")
        g = gv.get(wn)
        injw = inj[inj.well == wn]
        isinj = len(injw) > 0
        cls = list(injw.class_) if isinj else []
        reason = []
        if g and g["match"] and g["pre_production"]:
            verdict, conf = "natural state", "high"
            reason.append(f"survey matches the first gauge reading (diff {g['diff']:+.2f} bar, within +/-{PRESS_RES:.1f} bar rounding)")
        elif isinj and any(c_ in ("hotter", "indeterminate") for c_ in cls):
            verdict, conf = "probably natural state", "low"
            reason.append("injector: formation not colder than injectate at the feed zone(s) (" + ", ".join(cls) +
                          f"), so cooling by injection could be hidden")
        elif g and not g["match"] and g["pre_production"] and on_trend:
            verdict, conf = "probably natural state", "medium"
            reason.append(f"gauge misses by {g['diff']:+.2f} bar (> rounding) but feed-zone pressures lie on the trend (max residual {maxres:.2f} bar <= {tol:.2f})")
        elif g and not g["pre_production"] and on_trend:
            verdict, conf = "probably natural state", "medium"
            reason.append(f"no pre-production gauge reading (first gauge {gauges.set_index('well').loc[wn,'first_gauge_date']} postdates field production); feed-zone pressures on trend (max residual {maxres:.2f} bar <= {tol:.2f})")
        elif on_trend:
            verdict, conf = "probably natural state", "medium"
            reason.append(f"no gauge; feed-zone pressures on trend (max residual {maxres:.2f} bar <= {tol:.2f})")
            if isinj:
                reason.append("injector with formation colder than injectate at the feed zone, no injection signature")
        else:
            verdict, conf = "possibly disturbed", "low"
            if not have_trend:
                reason.append("no trend available at this well's feed-zone elevations")
            else:
                reason.append(f"feed-zone pressure off trend by up to {maxres:.2f} bar (> {tol:.2f})")
        rows.append(dict(well=wn, ns_verdict=verdict, ns_confidence=conf, reason="; ".join(reason),
                         fz_max_abs_resid_bar=maxres, trend_tol_bar=tol, on_trend=on_trend,
                         injector=isinj, gauge_diff=(g["diff"] if g else float("nan"))))
    vd = pd.DataFrame(rows)
    return vd, trend, fz.assign(
        trend_P=[np.polyval(c, z) if zmin <= z <= zmax else np.nan for z in fz.mid_mRL]
    ).assign(resid=lambda d: d.P_bar - d.trend_P)


# ======================================================================================
# Weights
# ======================================================================================
def quality_factor(q, tags):
    """Highest tag in the dataset 1.0, intermediate 0.8, lowest or non-grade tags 0.5."""
    return QUALITY_FACTOR.get(q.upper(), 0.5)


def add_weights(pts, W, vd):
    conf = vd.set_index("well").ns_confidence
    ws, why, wp, confs = [], [], [], []
    for wn, g in pts.groupby("well", sort=False):
        w = W[wn]
        cf = CONF_FACTOR[conf[wn]]
        z = g.elevation_mRL.values
        t = g.T_degC.values
        iso_flag = isothermal_flags(z, t, ~g.behind_casing.values)
        top = w["track"][0, 2]
        for k, (_, r) in enumerate(g.iterrows()):
            if r.above_model_surface:
                loc, reason = 0.0, "above model surface"
            elif (top - r.elevation_mRL) <= 30.0 or r.block == w["top_block"]:
                loc, reason = 0.3, "within 30 m of wellhead or in top block"
            elif r.in_feedzone:
                loc, reason = 1.0, "feed zone"
            elif r.behind_casing:
                loc, reason = 0.5, "behind casing"
            elif iso_flag[k]:
                loc, reason = 0.5, "open hole in isothermal section"
            else:
                loc, reason = 0.8, "open hole"
            ws.append(round(loc * cf, 4))
            why.append(f"{reason} {loc:g} x confidence {conf[wn]} {cf:g}")
            if r.in_feedzone and not r.above_model_surface:
                fzq = [f["quality"] for f in w["fz"] if f["bottom"] - 1e-9 <= r.elevation_mRL <= f["top"] + 1e-9]
                qf = max(quality_factor(q, None) for q in fzq)
                wp.append(round(qf * cf, 4))
            else:
                wp.append(0.0)
            confs.append(conf[wn])
    pts = pts.copy()
    pts["ns_confidence"], pts["weight"], pts["weight_reason"], pts["weight_P"] = confs, ws, why, wp
    return pts


def feedzone_weights(fz, W, vd):
    conf = vd.set_index("well").ns_confidence
    fz = fz.copy()
    wt, wpp, cc = [], [], []
    for _, r in fz.iterrows():
        w = W[r.well]
        cf = CONF_FACTOR[conf[r.well]]
        top = w["track"][0, 2]
        if r.above_model_surface:
            loc = 0.0
        elif (top - r.mid_mRL) <= 30.0 or blocks_in_top(w, r.block):
            loc = 0.3
        else:
            loc = 1.0
        wt.append(round(loc * cf, 4))
        wpp.append(round(quality_factor(r.quality, None) * cf, 4))
        cc.append(conf[r.well])
    fz["ns_confidence"], fz["weight_T"], fz["weight_P"] = cc, wt, wpp
    return fz


def blocks_in_top(w, block):
    return block == w["top_block"]


# ======================================================================================
# Per-well characteristics (definitions of interpretation_for_calibration.md)
# ======================================================================================
def liquid_mask(p, bm):
    return (p >= 1.5) & ((bm >= 0) | (np.isnan(bm) & (p > P_CRIT)))


def crossing(z, t, x):
    for i in range(len(t) - 1):
        if t[i] < x <= t[i + 1]:
            return z[i] + (x - t[i]) * (z[i + 1] - z[i]) / (t[i + 1] - t[i])
    return float("nan")


def summarise_well(g, fz_bottom):
    g = g.sort_values("elevation_mRL", ascending=False)
    z = g.elevation_mRL.to_numpy(float)
    t = g.T_degC.to_numpy(float)
    p = g.P_bar.to_numpy(float)
    bm = g.boiling_margin_degC.to_numpy(float)
    e = {}
    i = int(np.nanargmax(t))
    e["Tmax_degC"], e["Tmax_elev_mRL"] = t[i], z[i]
    e["T_at_TD_degC"], e["TD_mRL"] = t[-1], z[-1]
    run_max, run_z, best = -np.inf, np.nan, (0.0, np.nan, np.nan)
    for zi, ti in zip(z, t):
        if ti > run_max:
            run_max, run_z = ti, zi
        if run_max - ti > best[0]:
            best = (run_max - ti, run_z, zi)
    inv = best if best[0] >= 3 else (np.nan, np.nan, np.nan)
    e["inversion_degC"], e["inversion_top_mRL"], e["inversion_base_mRL"] = inv
    liq = liquid_mask(p, bm)
    zl, tl, pl, bml = z[liq], t[liq], p[liq], bm[liq]
    e["shallow_gradient_degC_per_km"] = float("nan")
    if len(zl):
        w = zl >= zl[0] - 300
        if w.sum() >= 3:
            e["shallow_gradient_degC_per_km"] = -np.polyfit(zl[w], tl[w], 1)[0] * 1000
    bounds = [b for b in (inv[2], fz_bottom) if not np.isnan(b)]
    sel = z <= min(bounds) if bounds else np.ones_like(z, bool)
    e["deep_gradient_degC_per_km"] = float("nan")
    if sel.sum() >= 3 and z[sel].max() - z[sel].min() >= 300:
        e["deep_gradient_degC_per_km"] = -np.polyfit(z[sel], t[sel], 1)[0] * 1000
    e["z_100C_mRL"], e["z_200C_mRL"] = crossing(z, t, 100.0), crossing(z, t, 200.0)
    ok = ~np.isnan(bml)
    if ok.any():
        j = int(np.argmin(np.where(ok, bml, np.inf)))
        e["min_boiling_margin_degC"], e["min_boiling_margin_elev_mRL"] = bml[j], zl[j]
    else:
        e["min_boiling_margin_degC"] = e["min_boiling_margin_elev_mRL"] = float("nan")
    e["water_level_mRL"] = float("nan")
    e["water_level_extrap_m"] = float("nan")
    if len(zl) >= 3:
        b, a = np.polyfit(zl[:3], pl[:3], 1)
        if b != 0:
            e["water_level_mRL"] = (P_ATM - a) / b
            e["water_level_extrap_m"] = e["water_level_mRL"] - zl[0]
    if ok.any() and np.nanmin(bml) <= 1:
        reg = "two-phase"
    elif e["Tmax_degC"] < 100:
        reg = "recharge/downflow"
    elif not np.isnan(inv[0]) and inv[0] >= 10:
        reg = "outflow"
    elif e["Tmax_degC"] >= 200 and np.isnan(inv[0]):
        reg = "upflow"
    else:
        reg = "conductive"
    e["regime"] = reg
    e["near_boiling_flag"] = bool(ok.any() and np.nanmin(bml) < 5)
    return e


def well_summary_table(pts, fz, W, vd):
    rows = []
    vdi = vd.set_index("well")
    for wn in W:
        g = pts[pts.well == wn]
        f = fz[fz.well == wn]
        e = summarise_well(g, f.bottom_mRL.min() if len(f) else float("nan"))
        # pivot: highest quality factor, then thickest, then deepest
        f = f.assign(qf=[quality_factor(q, None) for q in f.quality], th=(f.top_mRL - f.bottom_mRL).abs())
        pv = f.sort_values(["qf", "th", "mid_mRL"], ascending=[False, False, True]).iloc[0]
        e["pivot_elev_mRL"], e["pivot_P_bar"] = pv.mid_mRL, pv.P_bar
        e["ns_verdict"], e["ns_confidence"] = vdi.loc[wn, "ns_verdict"], vdi.loc[wn, "ns_confidence"]
        rows.append(dict(well=wn, **e))
    df = pd.DataFrame(rows)
    cols = ["well", "Tmax_degC", "Tmax_elev_mRL", "T_at_TD_degC", "TD_mRL", "inversion_degC", "inversion_top_mRL",
            "inversion_base_mRL", "shallow_gradient_degC_per_km", "deep_gradient_degC_per_km", "z_100C_mRL",
            "z_200C_mRL", "min_boiling_margin_degC", "min_boiling_margin_elev_mRL", "water_level_mRL",
            "pivot_elev_mRL", "pivot_P_bar", "regime", "ns_verdict", "ns_confidence"]
    extra = [c for c in df.columns if c not in cols]
    return df[cols + extra]


# ======================================================================================
# Hydrostatic windows
# ======================================================================================
def hydrostatic_table(pts, W):
    rows = []
    for wn, w in W.items():
        g = pts[pts.well == wn].sort_values("elevation_mRL", ascending=False)
        z, T, P = g.elevation_mRL.values, g.T_degC.values, g.P_bar.values
        bm = g.boiling_margin_degC.values
        elig = (P >= 1.5) & ((bm >= 10) | (np.isnan(bm) & (P > P_CRIT)))
        shoe = casing_shoe(w)
        bounds = [f["top"] for f in w["fz"]] + [shoe]
        rho = np.array([rho_liq(p_, t_) for p_, t_ in zip(P, T)])
        # contiguous runs of eligible points
        runs, i = [], 0
        while i < len(z):
            if elig[i]:
                j = i
                while j + 1 < len(z) and elig[j + 1]:
                    j += 1
                runs.append((i, j))
                i = j + 1
            else:
                i += 1
        for (a, b) in runs:
            wins, s = [], a
            for j in range(a + 1, b + 1):
                length = z[s] - z[j]
                crossed = any(z[j - 1] > B >= z[j] for B in bounds)
                if length >= 300 and crossed:
                    wins.append([s, j])
                    s = j
            if s < b:
                if wins and z[s] - z[b] < 300:
                    wins[-1][1] = b
                elif z[s] - z[b] >= 300:
                    wins.append([s, b])
                elif not wins:
                    pass
            elif s == b and wins and wins[-1][1] != b:
                wins[-1][1] = b
            for (s_, e_) in wins:
                dz = z[s_] - z[e_]
                dpm = P[e_] - P[s_]
                dpi = sum(G * 0.5 * (rho[k] + rho[k + 1]) * (z[k] - z[k + 1]) / 1e5 for k in range(s_, e_))
                above_shoe = max(0.0, min(z[s_], z[s_]) - max(z[e_], shoe)) if z[s_] > shoe else 0.0
                band = "cased" if above_shoe >= 0.5 * dz else "open"
                rows.append(dict(
                    well=wn, z_top_mRL=z[s_], z_bottom_mRL=z[e_], length_m=dz, band=band, dP_measured_bar=dpm,
                    dP_IF97_bar=dpi, ratio_measured_to_IF97=dpm / dpi,
                    rho_implied_kgm3=dpm * 1e5 / (G * dz),
                    ratio_rounding_unc=PRESS_RES / dpi,
                    T_top_degC=T[s_], T_bottom_degC=T[e_], n_points=e_ - s_ + 1,
                    spans_feed_zone=bool(any(f["bottom"] <= z[s_] and f["top"] >= z[e_] for f in w["fz"])),
                    spans_shoe=bool(z[s_] > shoe > z[e_])))
    return pd.DataFrame(rows)


def hydrostatic_summary(hy, summ):
    rows = []
    cold = set(summ[summ.Tmax_degC < 100].well)
    for band in ("cased", "open"):
        for label, sel in (("all wells", hy.band == band),
                           ("cold wells (Tmax<100 C)", (hy.band == band) & hy.well.isin(cold)),
                           ("hot wells", (hy.band == band) & ~hy.well.isin(cold))):
            h = hy[sel]
            if len(h):
                rows.append(dict(band=band, group=label, n_windows=len(h), total_length_m=h.length_m.sum(),
                                 ratio_min=h.ratio_measured_to_IF97.min(),
                                 ratio_median=h.ratio_measured_to_IF97.median(),
                                 ratio_max=h.ratio_measured_to_IF97.max(),
                                 rho_implied_min=h.rho_implied_kgm3.min(), rho_implied_max=h.rho_implied_kgm3.max()))
    return pd.DataFrame(rows)


# ======================================================================================
# Elevation bands and layer centres
# ======================================================================================
def band_table(pts, trend):
    tops = np.arange(500, -3000, -BAND_H)
    rows = []
    for top in tops:
        bot = top - BAND_H
        sub = pts[(pts.elevation_mRL <= top) & (pts.elevation_mRL > bot) & ~pts.above_model_surface]
        per = {}
        for wn, g in sub.groupby("well", sort=False):
            tr = np.array([np.polyval(trend["coef"], z) if trend["zmin"] <= z <= trend["zmax"] else np.nan
                           for z in g.elevation_mRL])
            res = g.P_bar.values - tr
            per[wn] = dict(n=len(g), T=g.T_degC.mean(), P=g.P_bar.mean(),
                           dP=float(np.nanmean(res)) if np.isfinite(res).any() else float("nan"))
        med = float(np.median([v["T"] for v in per.values()])) if per else float("nan")
        for wn in pts.well.unique():
            if wn in per:
                v = per[wn]
                rows.append(dict(well=wn, band_top_mRL=top, band_bottom_mRL=bot, n_points=v["n"], T_mean_degC=v["T"],
                                 T_field_median_degC=med, T_minus_field_median_degC=v["T"] - med,
                                 P_mean_bar=v["P"], P_minus_trend_bar=v["dP"]))
    order = {w: i for i, w in enumerate(pts.well.unique())}
    df = pd.DataFrame(rows)
    df["_o"] = df.well.map(order)
    return df.sort_values(["_o", "band_top_mRL"], ascending=[True, False]).drop(columns="_o").reset_index(drop=True)


def layer_centre_table(pts, W, grid, wj):
    rows = []
    for wn, w in W.items():
        g = pts[pts.well == wn]
        zs, Ts, Ps = g.elevation_mRL.values, g.T_degC.values, g.P_bar.values
        for lay in sorted(grid["layers"]):
            c = grid["layers"][lay]["centre"]
            T, P = interp_desc(zs, Ts, c), interp_desc(zs, Ps, c)
            if T is None or c > w["model_surface"]:
                continue
            hits = [b for b in blocks_at(wj, wn, c) if split_block(b)[1] == lay]
            if not hits:
                continue
            ts = tsat_c(P)
            rows.append(dict(well=wn, layer=lay, layer_centre_mRL=c, block=hits[0], T_degC=T, P_bar=P, Tsat_degC=ts,
                             boiling_margin_degC=(ts - T) if not math.isnan(ts) else float("nan")))
    return pd.DataFrame(rows)


# ======================================================================================
# Figures
# ======================================================================================
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Polygon as MPolygon  # noqa: E402
from scipy.interpolate import LinearNDInterpolator  # noqa: E402

DPI = 150
SECTION_LINES = {"A": ("WELL-8", "WELL-9", 450.0), "B": ("WELL-10", "WELL-1", 300.0), "C": ("WELL-2", "WELL-6", 500.0)}
CTX = {}


def savefig(fig, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def setup_ctx(W, grid, pts, trend):
    names = list(W)
    CTX["colors"] = {w: plt.cm.tab10(i % 10) for i, w in enumerate(names)}
    tops = [float(w["track"][0, 2]) for w in W.values()]
    CTX["zmax"] = math.ceil(max(tops) / 100.0) * 100.0
    CTX["zmin"] = math.floor(pts.elevation_mRL.min() / 100.0) * 100.0
    CTX["Tmax"] = math.ceil(pts.T_degC.max() / 50.0) * 50.0
    v = np.array(list(grid["verts"].values()))
    CTX["xlim"] = (v[:, 0].min() - 500, v[:, 0].max() + 500)
    CTX["ylim"] = (v[:, 1].min() - 500, v[:, 1].max() + 500)
    CTX["trend"] = trend
    CTX["pmax"] = math.ceil(pts.P_bar.max() / 50.0) * 50.0


def trend_p(z):
    t = CTX["trend"]
    return np.polyval(t["coef"], z) if t["zmin"] <= z <= t["zmax"] else float("nan")


def scalebar(ax, length=2000.0):
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    xs, ys = x0 + 0.04 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    ax.plot([xs, xs + length], [ys, ys], "k-", lw=3)
    ax.text(xs + length / 2, ys + 0.01 * (y1 - y0), f"{length / 1000:g} km", ha="center", va="bottom", fontsize=7)


def base_map(ax, W, grid, feats, lines=None, label=True, track=True, fault_labels=True):
    """One base layer: grid extent (dashed), faults (black, named), water (blue), wellheads, tracks."""
    v = np.array(list(grid["verts"].values()))
    x0, x1, y0, y1 = v[:, 0].min(), v[:, 0].max(), v[:, 1].min(), v[:, 1].max()
    ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color="0.4", ls="--", lw=0.8, zorder=1)
    for name, f in feats.items():
        if name.lower().startswith("fault"):
            for s in f["segs"]:
                ax.plot(s[:, 0], s[:, 1], "k-", lw=1.8, zorder=2)
                if fault_labels:
                    xl, yl = CTX["xlim"], CTX["ylim"]
                    tt = np.linspace(0, 1, 400)
                    pp = s[0][None, :] + tt[:, None] * (s[-1] - s[0])[None, :]
                    ins = pp[(pp[:, 0] > xl[0] + 600) & (pp[:, 0] < xl[1] - 600) & (pp[:, 1] > yl[0] + 600) & (pp[:, 1] < yl[1] - 600)]
                    if len(ins):
                        m = ins[int(0.8 * (len(ins) - 1))] if name.endswith("3") else ins[int(0.1 * (len(ins) - 1))]
                        ax.text(m[0], m[1], " " + name, fontsize=7, rotation=0, va="bottom", ha="left", zorder=2,
                                bbox=dict(fc="w", ec="none", alpha=0.7, pad=0.5))
        elif f["kind"] == "fill":
            ax.fill(f["segs"][0][:, 0], f["segs"][0][:, 1], color="lightskyblue", zorder=1)
        else:
            for s in f["segs"]:
                ax.plot(s[:, 0], s[:, 1], color="steelblue", lw=1.2, zorder=1)
    for wn, w in W.items():
        tr = w["track"]
        c = CTX["colors"][wn]
        if track and len(tr) > 2:
            ax.plot(tr[:, 0], tr[:, 1], "-", color=c, lw=1.5, zorder=3)
        ax.plot(tr[0, 0], tr[0, 1], "o", color=c, mec="k", ms=6, zorder=4)
        if label:
            ax.annotate(wn.replace("WELL-", "W"), (tr[0, 0], tr[0, 1]), xytext=(4, 4), textcoords="offset points",
                        fontsize=7, zorder=5)
    if lines:
        for k, (a, b) in lines.items():
            ax.plot([a[0], b[0]], [a[1], b[1]], "m-.", lw=1.1, zorder=3)
            ax.text(a[0], a[1], f"{k}", color="m", fontsize=9, weight="bold", ha="center", va="center", zorder=6)
            ax.text(b[0], b[1], f"{k}'", color="m", fontsize=9, weight="bold", ha="center", va="center", zorder=6)
    ax.set_xlim(*CTX["xlim"])
    ax.set_ylim(*CTX["ylim"])
    ax.set_aspect("equal")
    ax.tick_params(labelsize=6)
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_xlabel("Easting (m)", fontsize=7)
    ax.set_ylabel("Northing (m)", fontsize=7)
    scalebar(ax)


def section_lines_geometry(W):
    lines = {}
    for k, (a, b, tol) in SECTION_LINES.items():
        pa, pb = W[a]["track"][0, :2], W[b]["track"][0, :2]
        lines[k] = (pa, pb, tol)
    return lines


def project(W, line):
    pa, pb, tol = line
    d = pb - pa
    L = float(np.linalg.norm(d))
    u = d / L
    n = np.array([-u[1], u[0]])
    out = []
    for wn, w in W.items():
        p = w["track"][0, :2] - pa
        s, off = float(p @ u), float(p @ n)
        if abs(off) <= tol and -tol <= s <= L + tol:
            out.append(dict(well=wn, s=s, off=off))
    out.sort(key=lambda r: r["s"])
    return out, L


def section_values(pts, wells, var):
    prof = {}
    for r in wells:
        g = pts[pts.well == r["well"]].sort_values("elevation_mRL")
        z = g.elevation_mRL.values
        if var == "T":
            v = g.T_degC.values
        else:
            v = np.array([p - trend_p(zz) for p, zz in zip(g.P_bar.values, z)])
        prof[r["well"]] = (z, v)
    return prof


def envelope_grid(wells, prof, zgrid, sgrid):
    """Piecewise-linear fill between neighbouring wells where both have data at that elevation."""
    V = np.full((len(zgrid), len(sgrid)), np.nan)
    cols = {}
    for r in wells:
        z, v = prof[r["well"]]
        ok = np.isfinite(v)
        zi = np.interp(zgrid, z[ok], v[ok], left=np.nan, right=np.nan) if ok.sum() > 1 else np.full(len(zgrid), np.nan)
        # no interpolation across gaps in the trend range (nan stretches)
        inside = (zgrid >= z[ok].min()) & (zgrid <= z[ok].max()) if ok.any() else np.zeros(len(zgrid), bool)
        zi = np.where(inside, zi, np.nan)
        cols[r["well"]] = zi
    for a, b in zip(wells[:-1], wells[1:]):
        sel = (sgrid >= a["s"]) & (sgrid <= b["s"])
        w_ = (sgrid[sel] - a["s"]) / (b["s"] - a["s"])
        va, vb = cols[a["well"]][:, None], cols[b["well"]][:, None]
        V[:, sel] = (1 - w_)[None, :] * va + w_[None, :] * vb
    return V


def feature_crossings(feats, line):
    pa, pb, tol = line
    d = pb - pa
    L = float(np.linalg.norm(d))
    out = []
    for name, f in feats.items():
        for seg in f["segs"]:
            for a, b in zip(seg[:-1], seg[1:]):
                M = np.array([d, a - b]).T
                if abs(np.linalg.det(M)) < 1e-9:
                    continue
                t, u = np.linalg.solve(M, a - pa)
                if 0 <= t <= 1 and 0 <= u <= 1:
                    out.append((name, t * L))
    return out


def surface_profile(W, wells, sgrid):
    xs = [r["s"] for r in wells]
    ys = [W[r["well"]]["model_surface"] for r in wells]
    return np.interp(sgrid, xs, ys)


def draw_section(ax, W, pts, feats, wells, L, line, var, interp=False, cmap=None, norm=None):
    zgrid = np.arange(CTX["zmin"], CTX["zmax"] + 1, 10.0)
    sgrid = np.linspace(min(r["s"] for r in wells) - 150, max(r["s"] for r in wells) + 150, 500)
    prof = section_values(pts, wells, var)
    sx = np.array([r["s"] for r in wells])
    smin, smax = sx.min(), sx.max()
    Senv = np.linspace(smin, smax, 500)
    Venv = envelope_grid(wells, prof, zgrid, Senv)
    surf = surface_profile(W, wells, sgrid)
    ax.set_xlim(sgrid.min(), sgrid.max())
    ax.set_ylim(CTX["zmin"], CTX["zmax"])
    ax.add_patch(plt.Rectangle((sgrid.min(), CTX["zmin"]), sgrid.max() - sgrid.min(), CTX["zmax"] - CTX["zmin"],
                               facecolor="0.92", edgecolor="0.7", hatch="///", lw=0, zorder=0))
    if not interp:
        im = ax.pcolormesh(Senv, zgrid, np.ma.masked_invalid(Venv), cmap=cmap, norm=norm, shading="auto", zorder=1)
        mask = np.isfinite(Venv).astype(float)
        env_c = ax.contour(Senv, zgrid, mask, levels=[0.5], colors="k", linestyles="--", linewidths=0.9, zorder=4)
        cs_data = Venv
        cs_s = Senv
    else:
        X, Z, V = [], [], []
        for r in wells:
            z, v = prof[r["well"]]
            for zz, vv in zip(z, v):
                if np.isfinite(vv):
                    X.append(r["s"])
                    Z.append(zz)
                    V.append(vv)
        f = LinearNDInterpolator(np.c_[X, Z], V)
        SS, ZZ = np.meshgrid(Senv, zgrid)
        Vi = f(SS, ZZ)
        im = ax.pcolormesh(Senv, zgrid, np.ma.masked_invalid(Vi), cmap=cmap, norm=norm, shading="auto", zorder=1)
        mask = np.isfinite(envelope_grid(wells, prof, zgrid, Senv)).astype(float)
        ax.contour(Senv, zgrid, mask, levels=[0.5], colors="k", linestyles="--", linewidths=0.9, zorder=4)
        ax.scatter(X, Z, s=6, c="k", zorder=6)
        cs_data, cs_s = Vi, Senv
    if var == "T":
        levels = np.arange(50, CTX["Tmax"] + 1, 50)
        try:
            cs = ax.contour(cs_s, zgrid, np.ma.masked_invalid(cs_data), levels=levels,
                            colors="k", linewidths=[1.8 if l in (100, 200) else 0.7 for l in levels], zorder=5)
            ax.clabel(cs, fmt="%d", fontsize=6)
        except Exception:
            pass
    # air above the model surface: white
    ax.fill_between(sgrid, surf, CTX["zmax"], color="white", zorder=3)
    ax.plot(sgrid, surf, "k-", lw=1.0, zorder=5)
    for r in wells:
        wn = r["well"]
        z, v = prof[wn]
        ax.plot([r["s"], r["s"]], [z.min(), W[wn]["track"][0, 2]], "-", color=CTX["colors"][wn], lw=1.3, zorder=7)
        if not interp:
            ax.scatter(np.full(len(z), r["s"]), z, s=7, color="k", zorder=8)
        for f in W[wn]["fz"]:
            ax.plot([r["s"] - 40, r["s"] + 40], [0.5 * (f["top"] + f["bottom"])] * 2, color="m", lw=2, zorder=8)
        ax.text(r["s"], W[wn]["track"][0, 2] + 15, wn.replace("WELL-", "W") + (f"\n({r['off']:+.0f} m)" if abs(r["off"]) > 1 else ""),
                ha="center", va="bottom", fontsize=7, zorder=9, color=CTX["colors"][wn])
    used = []
    for name, s in feature_crossings(feats, line):
        if sgrid.min() <= s <= sgrid.max():
            ax.axvline(s, color="b" if not name.lower().startswith("fault") else "k", ls=":", lw=1, zorder=4)
            shift = 45 * sum(abs(s - u) < 60 for u in used)
            used.append(s)
            ax.text(s + shift, CTX["zmin"] + 40, name, rotation=90, fontsize=6, va="bottom", ha="right")
    ax.set_xlabel("Distance along line (m)", fontsize=8)
    ax.set_ylabel("Elevation (mRL)", fontsize=8)
    ax.tick_params(labelsize=7)
    return im


def fig_section(W, pts, feats, lines, key, var, path, interp=False):
    line = lines[key]
    wells, L = project(W, line)
    cmap, norm, label = section_style(var)
    fig, ax = plt.subplots(figsize=(11, 6))
    im = draw_section(ax, W, pts, feats, wells, L, line, var, interp, cmap, norm)
    cb = fig.colorbar(im, ax=ax, orientation="vertical", fraction=0.025, pad=0.02)
    cb.set_label(label, fontsize=8)
    wl = ", ".join(w["well"].replace("WELL-", "W") for w in wells)
    what = "Temperature" if var == "T" else "Pressure minus feed-zone trend"
    pre = "[interpolated, not data] " if interp else ""
    ax.set_title(f"{pre}{what}, section {key}-{key}' through {wl} (offsets from the line in brackets)", fontsize=9)
    handles = [Line2D([], [], color="m", lw=2, label="feed zone"), Line2D([], [], color="k", ls="--", label="data envelope"),
               Patch(facecolor="0.92", hatch="///", edgecolor="0.7", label="no data"),
               Line2D([], [], color="k", marker="o", ls="", ms=3, label="survey point")]
    if interp:
        handles.append(Patch(facecolor="w", edgecolor="k", label="colour outside dashed envelope is unconstrained\n(linear Delaunay interpolation, no extrapolation)"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.12, 1.0), fontsize=7, frameon=False)
    savefig(fig, path)


def section_style(var):
    if var == "T":
        return plt.cm.YlOrRd, Normalize(0, CTX["Tmax"]), "Temperature (degC)"
    return plt.cm.RdBu_r, Normalize(-8, 8), "P - trend (bar); red = higher than trend"


def fig_well_map(W, grid, feats, lines, path):
    fig, ax = plt.subplots(figsize=(9, 8))
    base_map(ax, W, grid, feats, {k: (v[0], v[1]) for k, v in lines.items()})
    handles = [Line2D([], [], color="k", lw=1.8, label="fault (mapped)"), Patch(color="lightskyblue", label="lake / river"),
               Line2D([], [], color="0.4", ls="--", label="model grid extent"),
               Line2D([], [], color="m", ls="-.", label="section line"),
               Line2D([], [], marker="o", color="w", mec="k", mfc="0.7", label="wellhead (coloured by well)")]
    handles.append(Line2D([], [], color="0.5", lw=1.5, label="deviated well track (WELL-8, WELL-9)"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7, frameon=False)
    ax.set_title("Base map: wellheads, deviated tracks, mapped faults and water, section lines A and B (plan view, NZTM)", fontsize=9)
    savefig(fig, path)


def profile_axes(axT, axP, W, wn, pts, fz, trend_line=True, small=False):
    w = W[wn]
    g = pts[pts.well == wn]
    z, T, P = g.elevation_mRL.values, g.T_degC.values, g.P_bar.values
    ts = g.Tsat_degC.values
    c = CTX["colors"][wn]
    shoe = casing_shoe(w)
    for ax in (axT, axP):
        for f in w["fz"]:
            ax.axhspan(f["bottom"], f["top"], color="m", alpha=0.25, lw=0, zorder=0)
        ax.axhline(shoe, color="0.3", ls="--", lw=0.8)
        ax.axhline(w["track"][0, 2], color="k", lw=0.8)
        ax.axhline(w["model_surface"], color="g", ls=":", lw=0.9)
        ax.set_ylim(CTX["zmin"], CTX["zmax"])
        ax.grid(alpha=0.25)
        ax.tick_params(labelsize=6 if small else 8)
    ok = np.isfinite(ts)
    axT.plot(ts[ok], z[ok], "-", color="0.45", lw=1.0, label="Tsat(P) (derived)")
    axT.plot(T, z, "-", color=c, lw=0.8, zorder=2)
    axT.plot(T, z, "o", color=c, ms=3 if small else 4, mec="k", mew=0.3, zorder=3)
    bm = g.boiling_margin_degC.values
    near = np.isfinite(bm) & (bm < 5) & (g.P_bar.values >= 1.5)
    if near.any():
        axT.plot(T[near], z[near], "o", mfc="none", mec="r", ms=8, label="margin < 5 degC")
    for X in (100, 200):
        cr = crossing(z, T, X)
        if np.isfinite(cr):
            axT.plot([X], [cr], marker="D", color="k", ms=4, ls="")
            if not small:
                axT.annotate(f"{X} degC at {cr:.0f} m", (X, cr), xytext=(6, -3), textcoords="offset points", fontsize=7)
    axT.set_xlim(0, CTX["Tmax"] + 20)
    axP.plot(P, z, "-", color=c, lw=0.8)
    axP.plot(P, z, "o", color=c, ms=3 if small else 4, mec="k", mew=0.3)
    f = fz[fz.well == wn]
    axP.plot(f.P_bar, f.mid_mRL, "*", color="m", ms=7 if small else 11, mec="k", mew=0.4, label="feed-zone mid", zorder=4)
    if trend_line:
        zz = np.linspace(CTX["trend"]["zmin"], CTX["trend"]["zmax"], 50)
        axP.plot([trend_p(x) for x in zz], zz, "--", color="k", lw=1.0, label="FZ trend (verified wells)")
    axP.set_xlim(0, CTX["pmax"] + 20)
    if not small:
        axT.set_xlabel("Temperature (degC)", fontsize=8)
        axP.set_xlabel("Pressure (bar)", fontsize=8)
        axT.set_ylabel("Elevation (mRL)", fontsize=8)


def fig_profile(W, wn, pts, fz, vd, path):
    fig, (axT, axP) = plt.subplots(1, 2, figsize=(9, 7), sharey=True)
    profile_axes(axT, axP, W, wn, pts, fz)
    v = vd.set_index("well").loc[wn]
    fig.suptitle(f"{wn}: temperature and pressure survey {W[wn]['survey_date']} (observations); verdict: {v.ns_verdict}, {v.ns_confidence} confidence",
                 fontsize=9, y=0.97)
    handles = [Patch(color="m", alpha=0.25, label="feed zone"),
               Line2D([], [], color="0.3", ls="--", label="casing shoe"), Line2D([], [], color="k", label="wellhead"),
               Line2D([], [], color="g", ls=":", label="model surface"),
               Line2D([], [], color="0.45", label="Tsat(P), derived"),
               Line2D([], [], marker="D", color="k", ls="", label="100 / 200 degC crossing"),
               Line2D([], [], marker="o", mfc="none", mec="r", ls="", ms=8, label="boiling margin < 5 degC"),
               Line2D([], [], marker="*", color="m", mec="k", ls="", ms=9, label="feed-zone mid pressure"),
               Line2D([], [], color="k", ls="--", label="pressure trend, verified feed zones")]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.92, 0.5), fontsize=7, frameon=False)
    fig.subplots_adjust(top=0.93)
    savefig(fig, path)


def fig_profile_panels(W, group, names, pts, fz, path):
    n = len(names)
    fig, axs = plt.subplots(2, n, figsize=(2.3 * n, 9), sharey=True)
    for i, wn in enumerate(names):
        profile_axes(axs[0, i], axs[1, i], W, wn, pts, fz, small=True)
        axs[0, i].set_title(wn.replace("WELL-", "W"), fontsize=9, color=CTX["colors"][wn])
        if i == 0:
            axs[0, i].set_ylabel("Elevation (mRL)", fontsize=8)
            axs[1, i].set_ylabel("Elevation (mRL)", fontsize=8)
        axs[1, i].set_xlabel("P (bar)", fontsize=7)
        axs[0, i].set_xlabel("T (degC)", fontsize=7)
    fig.suptitle(f"Group '{group}': temperature (top) and pressure (bottom) surveys, same axes for all wells (observations)", fontsize=10, y=0.94)
    handles = [Patch(color="m", alpha=0.25, label="feed zone"), Line2D([], [], color="0.3", ls="--", label="casing shoe"),
               Line2D([], [], color="0.45", label="Tsat(P) derived"), Line2D([], [], color="g", ls=":", label="model surface"),
               Line2D([], [], color="k", ls="--", label="FZ trend")]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.02))
    savefig(fig, path)


T_CLASSES = [-1e9, -100, -50, -20, 20, 50, 100, 1e9]
P_CLASSES = [-1e9, -8, -4, -2, 2, 4, 8, 1e9]


def fig_band_maps(W, grid, feats, bands, kind, path):
    col = "T_minus_field_median_degC" if kind == "T" else "P_minus_trend_bar"
    classes = T_CLASSES if kind == "T" else P_CLASSES
    cmap = plt.cm.RdBu_r
    norm = BoundaryNorm(classes, cmap.N)
    tops = sorted(bands.band_top_mRL.unique(), reverse=True)
    allbands = [t for t in np.arange(500, -3000, -BAND_H)]
    fig, axs = plt.subplots(2, 4, figsize=(20, 11))
    axs = axs.ravel()
    for ax, top in zip(axs, allbands):
        bot = top - BAND_H
        base_map(ax, W, grid, feats, label=False, track=False, fault_labels=False)
        ax.set_title(f"{top:.0f} to {bot:.0f} mRL", fontsize=9)
        sub = bands[bands.band_top_mRL == top].set_index("well")
        for wn, w in W.items():
            x, y = track_xy(w["track"], top - BAND_H / 2)
            if wn in sub.index and np.isfinite(sub.loc[wn, col]):
                val = sub.loc[wn, col]
                ax.scatter([x], [y], c=[val], cmap=cmap, norm=norm, s=90, edgecolor="k", zorder=6)
                ax.annotate(f"{wn.replace('WELL-', 'W')}\n{val:+.0f}" if kind == "T" else f"{wn.replace('WELL-', 'W')}\n{val:+.1f}",
                            (x, y), xytext=(7, 3), textcoords="offset points", fontsize=6, zorder=7)
            elif wn in sub.index:
                ax.scatter([x], [y], marker="X", c="0.5", s=70, edgecolor="k", zorder=6)
                ax.annotate(wn.replace("WELL-", "W") + "\nno trend", (x, y), xytext=(6, 5), textcoords="offset points", fontsize=6)
            else:
                ax.scatter([x], [y], facecolor="none", edgecolor="0.4", s=110, zorder=6)
        ax.set_xlabel("")
        ax.set_ylabel("")
    for ax in axs[len(allbands):]:
        ax.axis("off")
    ax = axs[-1]
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    ax.axis("off")
    cb = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.5, pad=0.0, ticks=classes[1:-1])
    cb.set_label("T minus field median per band (degC)" if kind == "T" else "P minus feed-zone trend (bar)", fontsize=9)
    ax.text(0.5, 0.75, "filled circle: well has data in band (mean of survey points)\nopen circle: no survey point in band\n"
            + ("" if kind == "T" else "grey cross: data but outside the trend's elevation range\n")
            + "symbols at each well's track position at band mid-elevation; no interpolation",
            ha="center", va="top", fontsize=8, transform=ax.transAxes)
    what = ("Temperature deviation from the field median (observations; median of wells with data in each band)" if kind == "T"
            else "Pressure deviation from the verified feed-zone trend (observations; wellbore pressure, context only away from feed zones)")
    fig.suptitle(what + " - plan view by 500 m elevation band", fontsize=11, y=0.93)
    savefig(fig, path)


def fig_band_interp(W, grid, feats, bands, kind, path):
    col = "T_minus_field_median_degC" if kind == "T" else "P_minus_trend_bar"
    lim = 100 if kind == "T" else 8
    cmap, norm = plt.cm.RdBu_r, Normalize(-lim, lim)
    allbands = [t for t in np.arange(500, -3000, -BAND_H)]
    fig, axs = plt.subplots(2, 4, figsize=(20, 11))
    axs = axs.ravel()
    xx = np.linspace(*CTX["xlim"], 220)
    yy = np.linspace(*CTX["ylim"], 220)
    X, Y = np.meshgrid(xx, yy)
    im = None
    for ax, top in zip(axs, allbands):
        base_map(ax, W, grid, feats, label=False, track=False, fault_labels=False)
        ax.set_xlabel("")
        ax.set_ylabel("")
        sub = bands[bands.band_top_mRL == top]
        sub = sub[np.isfinite(sub[col])]
        ax.set_title(f"[interpolated, not data] {top:.0f} to {top - BAND_H:.0f} mRL", fontsize=9)
        xy = np.array([track_xy(W[w]["track"], top - BAND_H / 2) for w in sub.well])
        if len(sub) >= 3:
            try:
                f = LinearNDInterpolator(xy, sub[col].values)
                Z = f(X, Y)
                ax.add_patch(plt.Rectangle((CTX["xlim"][0], CTX["ylim"][0]), CTX["xlim"][1] - CTX["xlim"][0],
                                           CTX["ylim"][1] - CTX["ylim"][0], facecolor="0.92", hatch="///", edgecolor="0.7", lw=0, zorder=0))
                im = ax.pcolormesh(X, Y, np.ma.masked_invalid(Z), cmap=cmap, norm=norm, shading="auto", zorder=1, alpha=0.85)
            except Exception:
                pass
        ax.scatter(xy[:, 0] if len(xy) else [], xy[:, 1] if len(xy) else [], c="k", s=18, zorder=6)
        for wn in sub.well:
            x, y = track_xy(W[wn]["track"], top - BAND_H / 2)
            ax.annotate(wn.replace("WELL-", "W"), (x, y), xytext=(4, 4), textcoords="offset points", fontsize=7, zorder=7)
    for ax in axs[len(allbands):]:
        ax.axis("off")
    ax = axs[-1]
    if im is not None:
        fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.5, pad=0.0).set_label(
            "T minus field median (degC)" if kind == "T" else "P minus trend (bar)")
    ax.text(0.5, 0.75, "Linear interpolation on a Delaunay triangulation of well values.\nColour only inside the convex hull;\n"
            "hatched grey = no data (unconstrained); panels with < 3 wells show symbols only.",
            ha="center", va="top", fontsize=8, transform=ax.transAxes)
    fig.suptitle("[interpolated, not data] " + ("Temperature minus field median" if kind == "T" else "Pressure minus feed-zone trend")
                 + " by 500 m band", fontsize=11, y=0.93)
    savefig(fig, path)


def fig_pt_state(W, pts, fz, path):
    fig, ax = plt.subplots(figsize=(8.5, 7))
    pp = np.linspace(1.01325, P_CRIT - 1e-6, 400)
    ax.plot([tsat_c(p) for p in pp], pp, "k-", lw=1.5, label="saturation curve (IF97 Region 4, derived)")
    ax.plot([373.95], [P_CRIT], "ko", ms=5)
    ax.annotate("critical point", (373.95, P_CRIT), xytext=(-70, -4), textcoords="offset points", fontsize=7)
    for wn in W:
        g = pts[pts.well == wn]
        ax.plot(g.T_degC, g.P_bar, "o", color=CTX["colors"][wn], ms=3.5, label=wn, mec="none")
    ax.plot(fz.T_degC, fz.P_bar, "*", color="m", mec="k", mew=0.5, ms=11, label="feed-zone mid", zorder=5)
    ax.set_xlabel("Temperature (degC)")
    ax.set_ylabel("Pressure (bar)")
    ax.set_xlim(0, 380)
    ax.set_ylim(0, 300)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7, frameon=False)
    ax.set_title("P-T state of all survey points (observations) against the saturation curve; points left/above the curve are liquid", fontsize=9)
    savefig(fig, path)


def fig_gauge(W, gauges, path):
    g = gauges[gauges.gauge_n > 0]
    fig, axs = plt.subplots(1, len(g), figsize=(4.6 * len(g), 4.8), sharey=False)
    axs = np.atleast_1d(axs)
    for ax, (_, r) in zip(axs, g.iterrows()):
        w = W[r.well]
        z = f"{r.gauge_elev_mRL:.1f}"
        key = list(w["raw"]["Transient_Pressure"])[0]
        data = w["raw"]["Transient_Pressure"][key]["Data"]
        d = [dt.datetime.strptime(k, "%d/%m/%Y") for k in data]
        ax.plot(d, list(data.values()), "o-", color=CTX["colors"][r.well], ms=4)
        sp = r.survey_P_at_gauge_bar
        ax.axhline(sp, color="k", ls="--", lw=1.0, label=f"survey at gauge elevation: {sp:g} bar")
        ax.axhspan(sp - PRESS_RES, sp + PRESS_RES, color="k", alpha=0.2, label=f"+/-{PRESS_RES:g} bar precision")
        sd = dt.datetime.strptime(w["survey_date"], "%Y-%m-%d")
        ax.axvline(sd, color="g", ls=":", label=f"survey date label {w['survey_date']}")
        ff = dt.datetime.strptime(r.well_first_flow_date, "%Y-%m-%d")
        ax.axvline(ff, color="r", ls="-.", label=f"first flow record {r.well_first_flow_date}")
        ax.set_title(f"{r.well}: gauge at {z} mRL\nfirst reading {r.first_gauge_date}: {r.first_gauge_P_bar:g} bar\nsurvey minus first = {r.diff_survey_minus_first_bar:+.2f} bar", fontsize=8)
        ax.set_ylabel("Pressure (bar)")
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=6, loc="upper right")
    fig.suptitle("Natural-state test: transient gauge pressure versus survey pressure at the gauge elevation (observations)", fontsize=10, y=1.02)
    savefig(fig, path)


# ======================================================================================
# Inventory
# ======================================================================================
def inventory_table():
    R = []

    def add(role, path, note):
        R.append(dict(role=role, path=path, note=note))

    d = "Baseline/Teaching_Model_3D/Data"
    m = "Baseline/Teaching_Model_3D/Models/TE14515"
    for n in range(1, 11):
        add("well_data_json", f"{d}/Data_json/WELL-{n}_data.json",
            "structured well data: track, design, feed zones, surveys, transients, flows (primary data)")
    add("well_data_dat", f"{d}/Data_dat", "38 plain-column copies of survey, transient and flow series; cross-check only "
                                         "(irregular names: Wel10_* prefix, gauge elevation embedded in transient file names)")
    add("mapping", f"{d}/Mapping/Mapping.json", "faults (3 polylines), Lake Tarawera polygon, Tarawera River and river (ragged segment lists)")
    add("well_groups", f"{d}/Groups_data.json", "one group 'All' listing WELL-1 to WELL-10")
    add("out_of_scope", f"{d}/Area_data.json", "field-total production/injection history; production data, not read")
    add("out_of_scope", f"{d}/Plotting", "plotting configurations for the model-run tool; not read")
    add("geometry_dat", f"{m}/gTE14515.dat", "model grid: vertices, columns, layers, surface section (geometry only)")
    add("well_blocks_json", f"{m}/gTE14515_wells.json", "well-to-block mapping: blocks along each track and per feed zone (geometry authority)")
    add("reference_rock", f"{m}/gTE14515_dict_rocktype.json", "reference model rock types; context only, not read")
    add("reference_bc", f"{m}/gTE14515_boundary_conditions.json", "reference model boundary conditions; context only, not read")
    add("reference_results", f"{m}/NaturalState", "reference model natural-state input, initial conditions and set-up; context only, not read")
    add("reference_other", f"{m}/gTE14515.auxjson", "scene/plot configuration of the model tool; context only (first lines inspected to identify the file)")
    add("reference_other", f"{m}/currentGeomSetup.json", "model-tool set-up; context only, not read")
    add("out_of_scope", f"{m}/Production", "production model set-up; out of scope")
    add("out_of_scope", f"{m}/FutureScenarios", "forecast scenario set-up; out of scope")
    add("out_of_scope", "Baseline/Teaching_Model_3D/Parameters", "production, monitoring and reinjection history spreadsheets and a .DS_Store file; out of scope")
    return pd.DataFrame(R)


# ======================================================================================
# Main pipeline
# ======================================================================================
def compute_all():
    validate_if97()
    W, groups = load_wells()
    grid = load_grid()
    wj = load_blocks()
    feats = load_mapping()
    say(f"Loaded {len(W)} wells, {len(grid['cols'])} grid columns, {len(grid['layers'])} layers, {len(feats)} mapped features.")
    pts = build_points(W, grid, wj)
    geo = geometry_table(W, grid, wj, feats)
    integ = integrity_checks(W, grid, wj, pts)
    dat = dat_crosscheck(W)
    fz = feedzone_table(W, wj, pts, grid)
    gauges = gauge_table(W)
    inj = injectate_table(W, fz, pts)
    vd, trend, fz_resid = natural_state(W, pts, fz, gauges, inj)
    pts = add_weights(pts, W, vd)
    fz = feedzone_weights(fz, W, vd)
    summ = well_summary_table(pts, fz, W, vd)
    hy = hydrostatic_table(pts, W)
    hys = hydrostatic_summary(hy, summ)
    bands = band_table(pts, trend)
    lc = layer_centre_table(pts, W, grid, wj)
    return dict(W=W, groups=groups, grid=grid, wj=wj, feats=feats, pts=pts, geo=geo, integ=integ, dat=dat, fz=fz,
                gauges=gauges, inj=inj, vd=vd, trend=trend, fz_resid=fz_resid, summ=summ, hy=hy, hys=hys,
                bands=bands, lc=lc)


def write_tables(R):
    W, pts, fz, summ, vd, gauges = R["W"], R["pts"], R["fz"], R["summ"], R["vd"], R["gauges"]
    # ---- Calibration_Input ----
    t = pts.copy()
    t["above_model_surface"] = t.above_model_surface
    cols = ["well", "x", "y", "elevation_mRL", "T_degC", "P_bar", "Tsat_degC", "boiling_margin_degC", "column", "layer",
            "block", "in_feedzone", "behind_casing", "above_model_surface", "ns_confidence", "weight", "weight_reason", "weight_P"]
    t = t[cols].copy()
    for c in ("T_degC", "P_bar"):
        t[c] = t[c].round(2)
    t["Tsat_degC"] = t.Tsat_degC.round(2)
    t["boiling_margin_degC"] = t.boiling_margin_degC.round(2)
    write_csv(t, CAL, "NS_calibration_targets.csv")
    R["targets_csv"] = t
    f = fz[["well", "feedzone", "top_mRL", "bottom_mRL", "mid_mRL", "quality", "T_degC", "P_bar", "Tsat_degC",
            "boiling_margin_degC", "block", "ns_confidence", "weight_T", "weight_P"]].copy()
    for c in ("T_degC", "P_bar", "Tsat_degC", "boiling_margin_degC"):
        f[c] = f[c].round(2)
    write_csv(f, CAL, "feedzones.csv")
    lc = R["lc"].copy()
    for c in ("T_degC", "P_bar", "Tsat_degC", "boiling_margin_degC"):
        lc[c] = lc[c].round(2)
    write_csv(lc, CAL, "T_P_at_layer_centres.csv")
    s = summ.copy()
    for c in s.columns:
        if s[c].dtype.kind == "f":
            s[c] = s[c].round(2)
    write_csv(s, CAL, "well_summary.csv")
    R["summ_csv"] = s
    # ---- Additional_Output ----
    write_csv(inventory_table(), ADD, "input_inventory.csv")
    pc = gauges.merge(vd[["well", "ns_verdict", "ns_confidence", "reason"]], on="well")
    pc = pc.rename(columns={"ns_verdict": "verdict", "ns_confidence": "confidence"})
    pc = pc[["well", "gauge_elev_mRL", "survey_P_at_gauge_bar", "first_gauge_date", "first_gauge_P_bar",
             "diff_survey_minus_first_bar", "verdict", "confidence", "reason", "well_first_flow_date"]]
    write_csv(pc, ADD, "pressure_consistency_check.csv")
    hy = R["hy"].copy()
    for c in hy.columns:
        if hy[c].dtype.kind == "f":
            hy[c] = hy[c].round(3)
    write_csv(hy, ADD, "hydrostatic_check.csv")
    R["hy_csv"] = hy
    hys = R["hys"].copy()
    for c in hys.columns:
        if hys[c].dtype.kind == "f":
            hys[c] = hys[c].round(3)
    write_csv(hys, ADD, "hydrostatic_summary.csv")
    write_csv(R["geo"], ADD, "well_geometry_check.csv")
    b = R["bands"].copy()
    for c in b.columns:
        if b[c].dtype.kind == "f":
            b[c] = b[c].round(2)
    write_csv(b, ADD, "T_P_at_elevation_bands.csv")
    write_csv(R["integ"], ADD, "integrity_checks.csv")
    d = R["dat"].copy()
    write_csv(d, ADD, "dat_vs_json_crosscheck.csv")
    inj = R["inj"].copy()
    for c in inj.columns:
        if inj[c].dtype.kind == "f":
            inj[c] = inj[c].round(2)
    write_csv(inj.rename(columns={"class_": "class"}), ADD, "injector_test.csv")
    fr = R["fz_resid"].copy()
    for c in ("trend_P", "resid", "T_degC", "P_bar", "Tsat_degC", "boiling_margin_degC"):
        fr[c] = fr[c].round(2)
    write_csv(fr[["well", "feedzone", "mid_mRL", "quality", "P_bar", "trend_P", "resid"]], ADD, "feedzone_pressure_trend_residuals.csv")
    v = vd.copy()
    for c in v.columns:
        if v[c].dtype.kind == "f":
            v[c] = v[c].round(2)
    write_csv(v, ADD, "ns_verdicts.csv")
    tr = R["trend"]
    trd = pd.DataFrame([dict(form=tr["form"], n_points=tr["n"], wells=" ".join(tr["wells"]), z_min_mRL=tr["zmin"], z_max_mRL=tr["zmax"],
                             rms_residual_bar=round(tr["rms"], 3), tolerance_bar=round(tr["tol"], 2),
                             fits_within_resolution=tr["within_precision"],
                             coef_a2=f"{tr['coef'][0]:.6e}", coef_a1=f"{tr['coef'][1]:.6e}", coef_a0=f"{tr['coef'][2]:.6f}")])
    write_csv(trd, ADD, "pressure_trend.csv")
    par = pd.DataFrame([
        ("pressure data resolution", PRESS_RES, "bar", "data: values stored to 0.1 bar"),
        ("gauge match tolerance", 2 * 0.5 * PRESS_RES, "bar", "assumption: two readings each rounded to 0.1 bar"),
        ("trend tolerance floor", TOL_MIN_BAR, "bar", "[default] skill rubric"),
        ("injectate test uncertainty", INJ_UNC, "degC", "[default] skill rubric, enthalpy-to-temperature conversion plus survey resolution"),
        ("hydrostatic window minimum length", 300, "m", "[default] skill"),
        ("hydrostatic eligibility boiling margin", 10, "degC", "[default] skill"),
        ("near-boiling flag", 5, "degC", "[default] skill"),
        ("gravity", G, "m/s2", "standard gravity"),
        ("critical pressure", P_CRIT, "bar", "IAPWS-IF97"),
        ("atmospheric pressure", P_ATM, "bar", "standard"),
        ("elevation band height", BAND_H, "m", "[default] skill"),
        ("confidence factors", "high 1.0, medium 0.75, low 0.5", "", "[default] skill"),
        ("quality factors", "HIGH 1.0, MEDIUM 0.8, LOW 0.5, other tags 0.5", "", "[default] skill; tag 'Synthetic' (WELL-10) treated as a non-grade tag"),
    ], columns=["parameter", "value", "unit", "source"])
    write_csv(par, ADD, "parameters.csv")
    lines = []
    for k, line in section_lines_geometry(W).items():
        wells, L = project(W, line)
        for r in wells:
            lines.append(dict(line=k, length_m=round(L, 0), well=r["well"], distance_along_m=round(r["s"], 0), offset_from_line_m=round(r["off"], 0)))
    write_csv(pd.DataFrame(lines), ADD, "section_lines.csv")


def make_figures(R):
    W, grid, feats, pts, fz, vd, gauges = R["W"], R["grid"], R["feats"], R["pts"], R["fz"], R["vd"], R["gauges"]
    setup_ctx(W, grid, pts, R["trend"])
    lines = section_lines_geometry(W)
    idx = []

    def reg(fid, file, shows, wells, where, src, claim):
        idx.append(dict(figure_id=fid, file=file.replace("\\", "/"), shows=shows, wells=wells, elevation_or_line=where,
                        data_sources=src, claim_type=claim))

    p = os.path.join(CALFIG, "well_map.png")
    fig_well_map(W, grid, feats, lines, p)
    reg("F1", p, "Base map: grid extent, faults, rivers and lake, wellheads, deviated tracks, section lines A and B",
        "all", "plan view", "Well_Track; Mapping.json; grid vertices", "obs")
    for wn in W:
        p = os.path.join(CALFIG, f"profile_{wn}.png")
        fig_profile(W, wn, pts, fz, vd, p)
        reg("F2", p, f"{wn} temperature and pressure profiles with shoe, feed zones, Tsat, 100/200 degC crossings",
            wn, "full survey", "Downhole_Temperature; Downhole_Pressure; Feed_Zones; Well_Design", "obs")
    for g, names in R["groups"].items():
        p = os.path.join(CALFIG, f"profile_panels_{g}.png")
        fig_profile_panels(W, g, names, pts, fz, p)
        reg("F2", p, f"Small multiples of all wells in group {g} on common axes", "all", "full survey",
            "Downhole_Temperature; Downhole_Pressure; Feed_Zones", "obs")
    p = os.path.join(CALFIG, "maps_temperature_bands.png")
    fig_band_maps(W, grid, feats, R["bands"], "T", p)
    reg("F3", p, "Plan maps of T deviation from field median per 500 m band (symbols, no interpolation)", "all",
        "500 m bands 500 to -3000 mRL", "Downhole_Temperature", "obs")
    p = os.path.join(CALFIG, "maps_pressure_bands.png")
    fig_band_maps(W, grid, feats, R["bands"], "P", p)
    reg("F3", p, "Plan maps of P deviation from the verified feed-zone trend per 500 m band (symbols, no interpolation)",
        "all", "500 m bands; trend range -1910 to -260 mRL", "Downhole_Pressure; feed-zone trend", "mixed")
    for k in lines:
        wells, L = project(W, lines[k])
        wl = " ".join(r["well"] for r in wells)
        p = os.path.join(CALFIG, f"section_{k}.png")
        fig_section(W, pts, feats, lines, k, "T", p)
        reg("F4", p, f"Temperature section {k}-{k}' (data envelope between neighbouring wells, isotherms, no-data hatched)",
            wl, f"line {k}", "Downhole_Temperature; Well_Track; Mapping.json", "mixed")
        p = os.path.join(CALFIG, f"section_{k}_P.png")
        fig_section(W, pts, feats, lines, k, "P", p)
        reg("F4", p, f"Pressure minus feed-zone trend, section {k}-{k}' (trend range only)", wl, f"line {k}",
            "Downhole_Pressure; feed-zone trend", "mixed")
        fig_section(W, pts, feats, lines, k, "T", os.path.join(ADDFIG, f"section_{k}_interpolated.png"), interp=True)
        fig_section(W, pts, feats, lines, k, "P", os.path.join(ADDFIG, f"section_{k}_P_interpolated.png"), interp=True)
    p = os.path.join(CALFIG, "PT_state.png")
    fig_pt_state(W, pts, fz, p)
    reg("F5", p, "All survey points and feed-zone mids in T-P space with the IF97 saturation curve", "all", "full survey",
        "Downhole_Temperature; Downhole_Pressure", "obs")
    p = os.path.join(CALFIG, "conceptual_model.png")
    fig_conceptual(R, lines, p)
    reg("F6", p, "Conceptual model: plan view and section B with numbered, keyed elements (dashed = inferred)", "all",
        "plan; line B", "all survey data, feed zones, mapped faults and water", "interp")
    p = os.path.join(CALFIG, "gauge_check.png")
    fig_gauge(W, gauges, p)
    reg("F7", p, "Transient gauge pressure versus survey pressure at the gauge elevation, precision band, dates",
        " ".join(gauges[gauges.gauge_n > 0].well), "gauge elevations", "Transient_Pressure; Downhole_Pressure; flow records", "obs")
    fig_band_interp(W, grid, feats, R["bands"], "T", os.path.join(ADDFIG, "maps_temperature_interpolated.png"))
    fig_band_interp(W, grid, feats, R["bands"], "P", os.path.join(ADDFIG, "maps_pressure_interpolated.png"))
    df = pd.DataFrame(idx)
    write_csv(df, CAL, "figures_index.csv")
    R["fig_index"] = df


def key_elements(R):
    """Numbered conceptual-model elements; every number is read from the output tables."""
    S = R["summ"].set_index("well")
    G_ = R["geo"].set_index("well")
    fz = R["fz"]
    hy = R["hys"]
    return S, G_, fz, hy


def nearest_on_seg(p, a, b):
    ab = b - a
    t = np.clip(np.dot(p - a, ab) / np.dot(ab, ab), 0, 1)
    return a + t * ab


def num_marker(ax, x, y, n, color="k"):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=9, weight="bold", color="w", zorder=10,
            bbox=dict(boxstyle="circle,pad=0.25", fc=color, ec="w", lw=1))


def fig_conceptual(R, lines, path):
    W, grid, feats, S = R["W"], R["grid"], R["feats"], R["summ"].set_index("well")
    fig = plt.figure(figsize=(18, 8.5))
    axp = fig.add_axes([0.04, 0.08, 0.40, 0.82])
    axs = fig.add_axes([0.52, 0.08, 0.40, 0.82])
    base_map(axp, W, grid, feats, {"B": (lines["B"][0], lines["B"][1])})
    P = {w: W[w]["track"][0, :2] for w in W}
    hot = [w for w in W if S.loc[w, "Tmax_degC"] >= 250]
    cold = [w for w in W if S.loc[w, "regime"] == "recharge/downflow"]
    outflow = [w for w in W if S.loc[w, "regime"] == "outflow"]
    # 1 upflow (inferred; observation at WELL-10)
    c10 = P["WELL-10"]
    axp.add_patch(plt.Circle(c10, 450, fill=False, ec="r", ls="--", lw=2, zorder=4))
    num_marker(axp, c10[0] - 500, c10[1] + 450, 1, "r")
    # 2 outflow arrows (dashed: direction inferred from falling Tmax with distance)
    for tgt in ("WELL-3", "WELL-9", "WELL-6", "WELL-7", "WELL-5"):
        axp.annotate("", xy=P[tgt], xytext=c10, arrowprops=dict(arrowstyle="-|>", ls="--", color="darkorange", lw=1.6, alpha=0.9), zorder=5)
    num_marker(axp, (c10[0] + P["WELL-3"][0]) / 2 + 150, (c10[1] + P["WELL-3"][1]) / 2 + 250, 2, "darkorange")
    # 3 cold downflow wells (observed profiles)
    for w in cold:
        axp.add_patch(plt.Circle(P[w], 400, fill=False, ec="b", lw=2, zorder=4))
    num_marker(axp, P["WELL-4"][0] + 650, P["WELL-4"][1] + 250, 3, "b")
    num_marker(axp, P["WELL-8"][0] - 650, P["WELL-8"][1] - 250, 3, "b")
    # 5 eastern margin (conductive)
    num_marker(axp, P["WELL-1"][0] + 600, P["WELL-1"][1] + 450, 5, "0.4")
    # 6 faults near hot wells
    for fname, wname, off in (("Fault 3", "WELL-2", (-450, 350)), ("Fault 1", "WELL-6", (-450, -150))):
        seg = feats[fname]["segs"][0]
        q = nearest_on_seg(P[wname], seg[0], seg[-1])
        num_marker(axp, q[0] + off[0], q[1] + off[1], 6, "k")
    axp.set_title("Plan view: red dashed = inferred upflow; orange dashed arrows = inferred outflow (direction from falling Tmax);\n"
                  "blue solid = cold-downflow profiles (observed)", fontsize=8)
    # ---- section B ----
    wells, L = project(W, lines["B"])
    sx = {r["well"]: r["s"] for r in wells}
    axs.set_xlim(min(sx.values()) - 300, max(sx.values()) + 300)
    axs.set_ylim(CTX["zmin"], CTX["zmax"])
    sg = np.linspace(*axs.get_xlim(), 200)
    surf = surface_profile(W, wells, sg)
    axs.fill_between(sg, surf, CTX["zmin"], color="0.95")
    axs.plot(sg, surf, "k-", lw=1)
    x_ = [sx[r["well"]] for r in wells]
    # cap base = 200 degC isotherm elevation at each well (dashed line between wells = inferred)
    capz = [(sx[r["well"]], S.loc[r["well"], "z_200C_mRL"]) for r in wells if np.isfinite(S.loc[r["well"], "z_200C_mRL"])]
    if len(capz) >= 2:
        axs.plot([c[0] for c in capz], [c[1] for c in capz], "g--", lw=2, label="200 degC isotherm at wells (dashed between wells: inferred)")
        axs.fill_between([c[0] for c in capz], [np.interp(c[0], sg, surf) for c in capz], [c[1] for c in capz], color="g", alpha=0.12)
        mx = np.mean([c[0] for c in capz])
        num_marker(axs, mx, np.mean([c[1] for c in capz]) + 120, 4, "g")
    tm = [(sx[r["well"]], S.loc[r["well"], "Tmax_elev_mRL"]) for r in wells]
    axs.plot([a for a, _ in tm], [b for _, b in tm], "r--", lw=2, label="elevation of Tmax at each well (dashed between wells: inferred outflow layer)")
    for r in wells:
        wn = r["well"]
        z = W[wn]["tz"]
        zs = np.array(list(z))
        axs.plot([sx[wn]] * 2, [zs.min(), W[wn]["track"][0, 2]], color=CTX["colors"][wn], lw=2)
        axs.plot(sx[wn], S.loc[wn, "Tmax_elev_mRL"], "^", color="r", mec="k", ms=10, zorder=6)
        axs.text(sx[wn], W[wn]["track"][0, 2] + 20, f"{wn.replace('WELL-', 'W')}\nTmax {S.loc[wn, 'Tmax_degC']:.0f} degC", ha="center", fontsize=7)
    num_marker(axs, sx["WELL-10"] - 150, S.loc["WELL-10", "Tmax_elev_mRL"] - 200, 1, "r")
    num_marker(axs, np.mean([sx["WELL-3"], sx["WELL-5"]]), np.mean([S.loc["WELL-3", "Tmax_elev_mRL"], S.loc["WELL-5", "Tmax_elev_mRL"]]) - 200, 2, "darkorange")
    num_marker(axs, sx["WELL-1"], S.loc["WELL-1", "Tmax_elev_mRL"] + 250, 5, "0.4")
    for name, s in feature_crossings(feats, lines["B"]):
        if axs.get_xlim()[0] <= s <= axs.get_xlim()[1] and name.lower().startswith("fault"):
            axs.axvline(s, color="k", ls=":", lw=1)
            axs.text(s, CTX["zmin"] + 50, name, rotation=90, fontsize=7, ha="right")
            num_marker(axs, s, CTX["zmin"] + 450, 6, "k")
    axs.set_xlabel("Distance along line B (m)")
    axs.set_ylabel("Elevation (mRL)")
    axs.legend(fontsize=7, loc="lower left")
    axs.set_title("Section B-B' (WELL-10 to WELL-1): cap, hot outflow elevations; solid markers = observed, dashed = inferred", fontsize=8)
    fig.suptitle("Conceptual model from well data alone (interpretation; numbers key to the table in the report)", fontsize=11)
    savefig(fig, path)



# ======================================================================================
# Report
# ======================================================================================
def md_table(df, cols=None, fmt=None):
    cols = cols or list(df.columns)
    fmt = fmt or {}
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                v = "" if np.isnan(v) else (f"{v:.{fmt.get(c, 2)}f}".rstrip("0").rstrip(".") if fmt.get(c, 2) else f"{v:.0f}")
            cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def build_report(R):
    S = R["summ_csv"].set_index("well")
    vd = R["vd"].set_index("well")
    geo = R["geo"].set_index("well")
    fz = pd.read_csv(os.path.join(CAL, "feedzones.csv"))
    hy = R["hy_csv"]
    hys = pd.read_csv(os.path.join(ADD, "hydrostatic_summary.csv"))
    gauges = pd.read_csv(os.path.join(ADD, "pressure_consistency_check.csv"))
    inj = pd.read_csv(os.path.join(ADD, "injector_test.csv"))
    tr = pd.read_csv(os.path.join(ADD, "pressure_trend.csv")).iloc[0]
    resid = pd.read_csv(os.path.join(ADD, "feedzone_pressure_trend_residuals.csv"))
    bands = pd.read_csv(os.path.join(ADD, "T_P_at_elevation_bands.csv"))
    tg = R["targets_csv"]
    integ = R["integ"]
    dat = R["dat"]
    W = R["W"]

    def H(band, group, col):
        return float(hys[(hys.band == band) & (hys.group == group)][col].iloc[0])

    wells = list(W)
    hot = ["WELL-10", "WELL-2", "WELL-3"]
    n_pts = len(tg)
    n_fz = len(fz)
    conf_counts = vd.ns_confidence.value_counts()
    tags = sorted({f["quality"] for w in W.values() for f in w["fz"]})
    L = []
    A = L.append
    A("# Natural-state data interpretation for model calibration")
    A("")
    A(f"Generated {dt.date.today().isoformat()} by `Scripts/natural_state_analysis.py`. Claim tags: `[obs]` observation, `[interp]` interpretation, `[assumption]` assumed parameter, `[reference model]` reference-model content (none used as evidence).")
    A("")
    A("## 1. Key conclusions for calibration")
    A("")
    c10, c2, c3 = S.loc["WELL-10"], S.loc["WELL-2"], S.loc["WELL-3"]
    A(f"1. **The hottest water is in the west-northwest cluster of WELL-10, WELL-2 and WELL-3.** WELL-10 reaches {c10.Tmax_degC} degC at {c10.Tmax_elev_mRL} mRL and is still {c10.T_at_TD_degC} degC at its total depth of {c10.TD_mRL} mRL with no inversion. Its minimum boiling margin is {c10.min_boiling_margin_degC} degC at {c10.min_boiling_margin_elev_mRL} mRL. WELL-2 peaks at {c2.Tmax_degC} degC and WELL-3 at {c3.Tmax_degC} degC `[obs]`. **Action:** place the deep heat input of the model under or immediately beside WELL-10, and calibrate temperatures near WELL-10 with the near-boiling condition respected (do not let the model exceed the boiling curve there).")
    A(f"2. **Temperature falls with distance from that cluster, and the temperature maximum deepens away from it.** The maxima lie at {c10.Tmax_elev_mRL} mRL (WELL-10), {c3.Tmax_elev_mRL} mRL (WELL-3), {S.loc['WELL-5'].Tmax_elev_mRL} mRL (WELL-5) and {S.loc['WELL-7'].Tmax_elev_mRL} mRL (WELL-7). Inversions below the maximum of {c2.inversion_degC} degC (WELL-2), {c3.inversion_degC} degC (WELL-3), {S.loc['WELL-6'].inversion_degC} degC (WELL-6), {S.loc['WELL-7'].inversion_degC} degC (WELL-7) and {S.loc['WELL-9'].inversion_degC} degC (WELL-9) show hot lateral flow above cooler water `[obs]`; the direction and extent are `[interp]`. **Action:** the model needs a permeable lateral outflow layer between about {c10.Tmax_elev_mRL} and {S.loc['WELL-9'].Tmax_elev_mRL} mRL running away from the WELL-10 area, and the temperature targets in that layer carry most of the calibration weight.")
    A(f"3. **Two wells show cold downflow, not reservoir heat.** WELL-4 has Tmax {S.loc['WELL-4'].Tmax_degC} degC over its whole surveyed length, and WELL-8 has Tmax {S.loc['WELL-8'].Tmax_degC} degC at its total depth with an almost isothermal open-hole section near 64-68 degC from about -650 to -1500 mRL `[obs]`. **Action:** the model needs cold recharge or downflow at these two locations; do not tune permeability there to match a hot outflow.")
    A(f"4. **Nine of ten wells pass the natural-state test at medium or high confidence; one (WELL-5) is low.** WELL-2 and WELL-3 match their first gauge reading to {abs(gauges.set_index('well').loc['WELL-2','diff_survey_minus_first_bar'])} bar (the rounding limit) `[obs]` and are high confidence. WELL-5 is low confidence because it is an injector hotter than its injectate. **Action:** use the weights in `NS_calibration_targets.csv`; do not treat the survey date label (2015-07-29) as evidence of disturbance, because the gauge comparison decides (section 2).")
    A(f"5. **Deep feed-zone pressures lie on one common curve across the field.** All {len(resid)} feed-zone pressures fall within {resid.resid.abs().max()} bar of a {tr.form} trend fitted to the feed zones of WELL-2 and WELL-3 (RMS {tr.rms_residual_bar} bar, tolerance {tr.tolerance_bar} bar) `[obs]`. This is compatible with one connected deep pressure system `[interp]`. **Action:** apply pressure targets at the {n_fz} feed zones only (`feedzones.csv`, `weight_P`), and give the model a single hydrostatic-like deep pressure state; the trend rests on only two verified wells, both hot.")
    A(f"6. **Measured pressure gradients in cased hole are far above what the measured temperatures can support, and this is unresolved.** In cased intervals the measured-to-IF97 pressure-change ratio ranges from {H('cased','all wells','ratio_min')} to {H('cased','all wells','ratio_max')} (median {H('cased','all wells','ratio_median')}), with implied densities up to {H('cased','all wells','rho_implied_max')} kg/m3, which exceeds the density of cold water `[obs]`. Open-hole ratios are {H('open','all wells','ratio_min')} to {H('open','all wells','ratio_max')}. **Action:** give no pressure weight to non-feed-zone points (already applied), and ask the data owner to re-check the shallow pressure surveys before any shallow pressure behaviour is calibrated (section 7).")
    A("7. **Several wells sit tens of metres below the model ground surface.** " + ", ".join(f"{w.replace('WELL-','W')} {geo.loc[w,'wellhead_minus_surface_m']} m" for w in wells if geo.loc[w, 'wellhead_minus_surface_m'] < -40) + f" (wellhead minus model surface). WELL-1 is the extreme and also records {S.loc['WELL-1'].water_level_mRL} mRL as its extrapolated water level `[obs]`. **Action:** use `block` and `layer` from the targets table (taken from the well-to-block file), and ask for the wellhead elevations to be confirmed against the model surface.")
    A("")
    A("## 2. The data")
    A("")
    A("### 2.1 Inventory and checks")
    A("")
    A(f"All files under `Baseline/` are listed with a role in `../Additional_Output/input_inventory.csv`. Roles: structured well data (10 JSON files, primary), plain-column copies (38 `.dat` files, cross-check only), mapping (3 faults, one lake polygon, two river features), well list (one group of ten wells), model grid and well-to-block file (geometry only), and reference-model, production and forecast files (context only or out of scope; not used as evidence). Reference-model content is `[reference model]` and appears nowhere in the targets.")
    A("")
    ok_dat = int((dat.n_matching == dat.n_json).sum())
    A(f"- Plain-column copies agree with the JSON at every point for {ok_dat} of {len(dat)} files (`dat_vs_json_crosscheck.csv`) `[obs]`. Flow files carry the opposite sign for production flow (dat = -json). Transient files use years since 2014-01-01 (to a day or two). Five `Wel10_*` files have an irregular name prefix, and gauge elevations are embedded in the transient file names.")
    flags = integ[integ.result == "FLAG"]
    A(f"- Integrity checks (`integrity_checks.csv`): {len(integ)} checks, {len(flags)} flags. The flags are: surveys of WELL-4 and WELL-10 start below the wellhead (partial surveys), and WELL-4's liner bottom (-3251 mRL) lies far below its track end (-750 mRL), a design/track mismatch. Every feed zone lies inside the track and the slotted liner; my own point-in-polygon column search agrees with the well-to-block file at every survey point; blocks contain the survey elevations.")
    A(f"- Survey provenance: every well has one temperature and one pressure survey dated 2015-07-29, flagged stable (`StableFlag` true), with blank source and comment fields. Well design source: `Synthetic data`. No other quality labels exist. Feed-zone quality tags found: {', '.join(tags)}. Mapping to quality factors: HIGH 1.0, MEDIUM 0.8, LOW 0.5, and the non-grade tag Synthetic (WELL-10) 0.5 `[assumption]`.")
    A("- Production and injection began on 2014-01-01 (first record of every flow series except WELL-10, which starts on 2019-12-01), 18 months before the survey date. That date conflict is a data question, not a downgrade: the gauge comparison decides.")
    A("")
    A("### 2.2 Natural-state test, per well")
    A("")
    g = gauges.copy()
    A(md_table(g[g.gauge_elev_mRL.notna()], ["well", "gauge_elev_mRL", "survey_P_at_gauge_bar", "first_gauge_date", "first_gauge_P_bar", "diff_survey_minus_first_bar"], {"gauge_elev_mRL": 1}))
    A("")
    A(f"*Figure: `figures/gauge_check.png` (F7), gauge pressure against survey pressure at the gauge elevation, `[obs]`.* ![gauge check](figures/gauge_check.png)")
    A("")
    A(f"- WELL-2 and WELL-3 match the first reading (2014-01-01) within {PRESS_RES} bar `[obs]`, even though their gauge series falls by several bar by the date the survey carries. The first gauge reading is taken as the pre-production reading `[assumption]`. The surveys therefore represent pre-production pressure, so the label 2015-07-29 is a date-label question only.")
    A(f"- WELL-9 misses its first reading by {gauges.set_index('well').loc['WELL-9','diff_survey_minus_first_bar']} bar (survey higher). The gauge elevation (-675 mRL) lies between survey points and in open hole between feed zones. Its feed-zone pressures lie on the trend, so it is medium confidence and the miss is logged as a data question.")
    A(f"- WELL-10's gauge starts on {gauges.set_index('well').loc['WELL-10','first_gauge_date']}, after the field had produced for six years, and reads {gauges.set_index('well').loc['WELL-10','first_gauge_P_bar']} bar against a survey value of {gauges.set_index('well').loc['WELL-10','survey_P_at_gauge_bar']} bar. A fall in gauge pressure after the survey is the expected direction `[interp]`, but it cannot verify the survey, so the trend route applies (medium).")
    A("")
    A(f"**Pressure trend.** Built from the {tr.n_points} feed-zone pressures of the gauge-verified wells ({tr.wells}); form {tr.form} (no linear fit stays within {PRESS_RES} bar, so the best fit is used and this is said here); elevation range {tr.z_min_mRL} to {tr.z_max_mRL} mRL; RMS residual {tr.rms_residual_bar} bar; tolerance {tr.tolerance_bar} bar (the {TOL_MIN_BAR:g} bar floor exceeds twice the RMS). Outside the range there is no trend, and no residual is reported. Residuals are taken at feed-zone mid-elevations only (`feedzone_pressure_trend_residuals.csv`).")
    A("")
    A("**Injectors** (`injector_test.csv`). Injectate enthalpy from each flow record converted to temperature with IF97 Region 1 at the feed-zone pressure, tested at the feed zones; the combined uncertainty used is " + f"{INJ_UNC:g} degC `[assumption]` (default for the enthalpy conversion and survey resolution).")
    A("")
    A(md_table(inj, ["well", "test_level", "P_bar", "injectate_enthalpy_kJkg", "injectate_T_degC", "formation_T_degC", "class"], {"P_bar": 1, "injectate_enthalpy_kJkg": 1}))
    A("")
    A("WELL-4 and WELL-8 are colder than the injectate with no isothermal open-hole section near the injectate temperature, so there is no injection signature `[obs]`. WELL-5 is hotter than the injectate at both feed zones, so cooling could be hidden and the confidence is low `[interp]`. Injection started on 2014-01-01.")
    A("")
    A("**Verdicts** (one verdict and one confidence per well, used in every file):")
    A("")
    vt = vd.reset_index()[["well", "ns_verdict", "ns_confidence", "fz_max_abs_resid_bar", "reason"]]
    A(md_table(vt))
    A("")
    A(f"Confidence takes three values across wells ({conf_counts.get('high', 0)} high, {conf_counts.get('medium', 0)} medium, {conf_counts.get('low', 0)} low), so the confidence factor does change relative weights.")
    A("")
    A("## 3. Temperature structure")
    A("")
    cols = ["Tmax_degC", "Tmax_elev_mRL", "T_at_TD_degC", "TD_mRL", "inversion_degC", "inversion_base_mRL", "shallow_gradient_degC_per_km", "deep_gradient_degC_per_km", "z_100C_mRL", "z_200C_mRL", "min_boiling_margin_degC", "regime"]
    A(md_table(S.reset_index(), ["well"] + cols, {c: 1 for c in cols}))
    A("")
    A("All values `[obs]` computed from the targets table with the default definitions; regimes follow the first-match rule and are `[interp]`. Near-boiling flag (margin below 5 degC): " + ", ".join(w for w in wells if S.loc[w, "near_boiling_flag"]) + ".")
    A("")
    A("Figures: ![well map](figures/well_map.png) *F1, base map and section lines, `[obs]`.*")
    A("")
    A("![profile panels](figures/profile_panels_All.png) *F2, all wells on common axes, `[obs]`. Individual profiles: `figures/profile_<well>.png`.*")
    A("")
    A("![temperature bands](figures/maps_temperature_bands.png) *F3, temperature deviation from the field median per 500 m band, symbols only, `[obs]`.* An interpolated companion exists (`../Additional_Output/figures/maps_temperature_interpolated.png`, `[interp]`); no value in this report is taken from it.")
    A("")
    A("![section C](figures/section_C.png) *F4, temperature on line C through WELL-2, WELL-10, WELL-3 and WELL-6, colour only between neighbouring wells, `[obs]` with interpolation inside the dashed envelope `[interp]`.* Sections A and B are `figures/section_A.png` and `figures/section_B.png`; interpolated companions are in `../Additional_Output/figures/` (`[interp]`).")
    A("")
    A("![P-T state](figures/PT_state.png) *F5, all points against the saturation curve, `[obs]`.*")
    A("")
    A("Findings: the shallow temperature gradients are steep in the hot cluster (" + ", ".join(f"{w.replace('WELL-','W')} {S.loc[w,'shallow_gradient_degC_per_km']} degC/km" for w in hot) + ") `[obs]`, which is the signature of a conductive cap `[interp]`. The 200 degC isotherm is at " + ", ".join(f"{S.loc[w,'z_200C_mRL']} mRL in {w}" for w in hot) + " `[obs]`. Deep gradients are low where defined (" + ", ".join(f"{S.loc[w,'deep_gradient_degC_per_km']} in {w.replace('WELL-','W')}" for w in wells if np.isfinite(S.loc[w, 'deep_gradient_degC_per_km'])) + " degC/km) `[obs]`, which is the thermal state below the outflow `[interp]`. WELL-1 has no inversion, Tmax of " + f"{S.loc['WELL-1'].Tmax_degC} degC at its total depth, and a conductive regime `[obs]`.")
    A("")
    A("## 4. Pressure structure")
    A("")
    b = bands[(bands.band_top_mRL.isin([-500.0, -1000.0, -1500.0]))][["well", "band_top_mRL", "band_bottom_mRL", "n_points", "P_mean_bar", "P_minus_trend_bar"]]
    A("Pressure minus the feed-zone trend by 500 m band (`T_P_at_elevation_bands.csv`, bands inside the trend's elevation range; wellbore pressure away from feed zones, context only):")
    A("")
    A(md_table(b, None, {"band_top_mRL": 0, "band_bottom_mRL": 0, "P_mean_bar": 1}))
    A("")
    A("![pressure bands](figures/maps_pressure_bands.png) *F3, pressure deviation from the trend per band, `[obs]` relative to a fitted `[interp]` trend.* Section figures `figures/section_<line>_P.png` show the same quantity (`[obs]`/`[interp]`).")
    A("")
    A("**Hydrostatic windows** (`hydrostatic_check.csv`, `hydrostatic_summary.csv`): single-phase liquid intervals with boiling margin at least 10 degC, windows of at least 300 m closed at feed zones or the casing shoe, measured pressure change compared with IF97 liquid density integrated over the measured temperatures.")
    A("")
    A(md_table(hys, None, {c: 3 for c in hys.columns if c not in ("n_windows",)}))
    A("")
    A(f"- Open hole: ratios {H('open','all wells','ratio_min')} to {H('open','all wells','ratio_max')}, median {H('open','all wells','ratio_median')}, implied densities {H('open','all wells','rho_implied_min')} to {H('open','all wells','rho_implied_max')} kg/m3 `[obs]`. The rounding uncertainty of each ratio is about 0.003 or less (column `ratio_rounding_unc`).")
    A(f"- Cased hole: ratios {H('cased','all wells','ratio_min')} to {H('cased','all wells','ratio_max')}, implied density up to {H('cased','all wells','rho_implied_max')} kg/m3 `[obs]`. The cold wells (Tmax below 100 degC) give a field-wide component with median ratio {H('cased','cold wells (Tmax<100 C)','ratio_median')} in cased hole and {H('open','cold wells (Tmax<100 C)','ratio_median')} in open hole; this is a possible datum or convention issue, not physical overpressure `[interp]`. Hot wells exceed it in cased hole (median {H('cased','hot wells','ratio_median')}).")
    A("")
    A("**Unexplained super-hydrostatic intervals** (unresolved; no explanation is stated as fact).")
    A("")
    A("1. *Pattern* `[obs]`: every hot well shows cased-hole ratios above 1 by far more than the rounding; the excess tends to be larger where the cased window spans a larger temperature range; open-hole ratios are mostly near 1 and are highest in the first open windows of WELL-2 and WELL-3 (see `hydrostatic_check.csv`). Windows that span the shoe are assigned to the band holding most of their length (`spans_shoe` column).")
    A("2. *Candidate causes* `[interp]`: (a) a measurement or processing effect in the shallow part of the pressure survey (for example depth or elevation scaling, or non-static wellbore conditions during the run). It would be tested by a repeat pressure run with a second tool, a depth check and the shut-in history. (b) A real pressure excess in the formation that the cased well column reflects through its feed zones. It would be tested by feed-zone pressures at several depths against a wellhead pressure record. Neither is established.")
    A(f"3. *Bound on datum and unit error*: the open-hole ratio range {H('open','all wells','ratio_min')} to {H('open','all wells','ratio_max')} bounds any datum, gravity or unit error, because such errors would act at every depth. Two-phase fluid would lighten the column, not make it heavier, and no point is two-phase.")
    A("4. No structural conclusion (permeability or upflow location) is drawn from this anomaly.")
    A("5. *Calibration treatment* (separate from cause): pressure targets exist only at feed zones, so the affected band gets no pressure weight whichever cause is correct.")
    A("")
    A("## 5. Conceptual model")
    A("")
    A("![conceptual model](figures/conceptual_model.png) *F6, plan view and section B. Solid markers are observed; dashed shapes and arrows are inferred. `[interp]`.*")
    A("")
    ck = S.loc["WELL-6"]
    CM = [
        (1, "Upflow near WELL-10", f"WELL-10 hottest ({c10.Tmax_degC} degC), still {c10.T_at_TD_degC} degC at TD, no inversion, min margin {c10.min_boiling_margin_degC} degC (near-boiling), regime {c10.regime}; it lies {geo.loc['WELL-10','dist_Fault_3_m']} m from Fault 3. Alternative: the upflow is beneath WELL-2 (its Tmax is {c2.Tmax_degC} degC at {c2.Tmax_elev_mRL} mRL). Deciding data: a deep survey of WELL-10 and WELL-2.", "interp (supported by obs)"),
        (2, "Lateral outflow from the hot cluster toward the south, east and north-east", f"Inversions of {c2.inversion_degC}, {c3.inversion_degC}, {ck.inversion_degC}, {S.loc['WELL-7'].inversion_degC}, {S.loc['WELL-9'].inversion_degC} degC at WELL-2, 3, 6, 7, 9; Tmax falls to {S.loc['WELL-5'].Tmax_degC} degC at WELL-5 and {S.loc['WELL-1'].Tmax_degC} degC at WELL-1 with the maximum deepening to {S.loc['WELL-9'].Tmax_elev_mRL} mRL at WELL-9. Direction from the temperature pattern only; no flow measurement.", "interp"),
        (3, "Cold downflow or recharge at WELL-4 and WELL-8", f"WELL-4 Tmax {S.loc['WELL-4'].Tmax_degC} degC to {S.loc['WELL-4'].TD_mRL} mRL; WELL-8 Tmax {S.loc['WELL-8'].Tmax_degC} degC at TD, regime {S.loc['WELL-8'].regime}. WELL-4 is {geo.loc['WELL-4','dist_Fault_3_m']} m from Fault 3; WELL-8 is {geo.loc['WELL-8','dist_Tarawera_River_m']} m from the Tarawera River. Possible surface-water recharge or fault-guided cold flow; the data cannot choose.", "obs (profiles), interp (cause)"),
        (4, "Conductive cap over the hot cluster", f"Shallow gradients {S.loc['WELL-10','shallow_gradient_degC_per_km']}, {c2.shallow_gradient_degC_per_km}, {c3.shallow_gradient_degC_per_km} degC/km at WELL-10, 2, 3; 200 degC at {S.loc['WELL-10','z_200C_mRL']}, {c2.z_200C_mRL}, {c3.z_200C_mRL} mRL.", "obs (gradients), interp (cap)"),
        (5, "Cool eastern margin", f"WELL-1: Tmax {S.loc['WELL-1'].Tmax_degC} degC at TD, no inversion, regime {S.loc['WELL-1'].regime}.", "obs"),
        (6, "Faults close to the hot and cold wells", f"WELL-2 is {geo.loc['WELL-2','dist_Fault_3_m']} m, WELL-10 {geo.loc['WELL-10','dist_Fault_3_m']} m and WELL-4 {geo.loc['WELL-4','dist_Fault_3_m']} m from Fault 3; WELL-6 is {geo.loc['WELL-6','dist_Fault_1_m']} m from Fault 1. Faults as pathways is a possibility; no data show fault permeability.", "interp"),
        (7, "Deep pressure connected across the field", f"Feed-zone pressures of all wells within {resid.resid.abs().max()} bar of one trend over {tr.z_min_mRL} to {tr.z_max_mRL} mRL.", "obs (residuals), interp (connection)"),
    ]
    A("| # | Element | Supporting observation | Claim type |")
    A("|---|---|---|---|")
    for n_, e_, o_, c_ in CM:
        A(f"| {n_} | {e_} | {o_} | {c_} |")
    A("")
    A("## 6. Recommended calibration set-up")
    A("")
    A(f"- **Targets.** `NS_calibration_targets.csv` has {n_pts} survey points with temperature and pressure, block, layer, flags and weights; `feedzones.csv` has {n_fz} feed zones; `T_P_at_layer_centres.csv` has interpolated values at model layer centres inside each survey range.")
    A(f"- **Weights** (`[assumption]` defaults): temperature weight = location factor x confidence factor. Location: above model surface 0; within 30 m of the wellhead or in the top block 0.3; feed zone 1.0; behind casing 0.5; open hole inside an isothermal section (at least 300 m within 5 degC) 0.5; other open hole 0.8. Confidence factors high 1.0, medium 0.75, low 0.5. Pressure weight is non-zero only at feed zones: quality factor x confidence factor.")
    A("- **Heat and mass.** Heat input is needed near WELL-10 (element 1); mass and heat leave the hot cluster laterally in an outflow layer (element 2); cold water must enter near WELL-4 and WELL-8 (element 3). These are `[interp]`.")
    A("- **Permeability structure the data imply** `[interp]`: a permeable lateral layer at the elevations of the temperature maxima; low-permeability cap over the hot cluster; no value for any permeability is implied by the data.")
    A("- **Boundary requirements**: a deep pressure state consistent with the feed-zone trend; shallow pressures are not constrained by the data (section 4). The water level is extrapolated from three shallow points and is listed per well in `well_summary.csv` (`water_level_mRL`).")
    A("")
    A("## 7. Data quality issues and open questions, ranked by effect on calibration")
    A("")
    A("1. **Super-hydrostatic cased-hole pressure gradients** (section 4): unresolved; affects all shallow pressure behaviour. Request repeat surveys or the survey method.")
    A("2. **Pressure trend rests on two verified wells** (WELL-2, WELL-3), both in the hot cluster: the medium-confidence verdicts for seven wells depend on it. A gauge reading before production at another well would test it.")
    A("3. **Survey date label (2015-07-29) versus first production (2014-01-01)**: the surveys of WELL-2 and WELL-3 match 2014 readings, so they look pre-production; confirm the true survey date.")
    A(f"4. **WELL-9 gauge misses by {gauges.set_index('well').loc['WELL-9','diff_survey_minus_first_bar']} bar** and **WELL-10's gauge postdates the survey**; the natural-state status of both rests on the trend.")
    A("5. **WELL-5 is an injector hotter than its injectate**: confidence low; hidden cooling cannot be excluded.")
    A("6. **Wellhead elevations below the model surface** (section 1, item 7), and WELL-1 records pressure above atmospheric at its wellhead.")
    A("7. **WELL-4 design versus track** (liner bottom far below track end) and **partial surveys** at WELL-4 and WELL-10; WELL-10 is not surveyed below -350 mRL, so the deep temperature below the hottest well is unknown.")
    A("8. **Single survey per well**, blank source and comment fields, and the WELL-10 feed-zone tag `Synthetic` (treated as the lowest quality).")
    A("9. WELL-8 and WELL-9 are deviated (horizontal deviation " + f"{geo.loc['WELL-8','max_horizontal_deviation_m']} m and {geo.loc['WELL-9','max_horizontal_deviation_m']} m); positions in the targets table follow the track.")
    A("")
    A("## 8. Output file index")
    A("")
    A("**`Output/Calibration_Input/`**: `NS_data_interpretation.md` (this report); `NS_calibration_targets.csv`; `feedzones.csv`; `T_P_at_layer_centres.csv`; `well_summary.csv`; `figures_index.csv`; `figures/` (F1 well map; F2 profiles per well and `profile_panels_All.png`; F3 band maps; F4 sections A, B, C for T and P; F5 `PT_state.png`; F6 `conceptual_model.png`; F7 `gauge_check.png`).")
    A("")
    A("**`Output/Additional_Output/`**: `input_inventory.csv`; `pressure_consistency_check.csv`; `hydrostatic_check.csv`; `hydrostatic_summary.csv`; `well_geometry_check.csv`; `T_P_at_elevation_bands.csv`; `integrity_checks.csv`; `dat_vs_json_crosscheck.csv`; `injector_test.csv`; `ns_verdicts.csv`; `pressure_trend.csv`; `feedzone_pressure_trend_residuals.csv`; `parameters.csv`; `section_lines.csv`; `figures/` (interpolated companions, `[interp]`); `run_console_log.txt`; `acceptance_check.txt`; `process_log.md`.")
    A("")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    R = compute_all()
    write_tables(R)
    make_figures(R)
    write_text(os.path.join(CAL, "NS_data_interpretation.md"), build_report(R))
    say("tables, figures and report written")
    write_text(os.path.join(ADD, "run_console_log.txt"), "\n".join(LOG) + "\n")
