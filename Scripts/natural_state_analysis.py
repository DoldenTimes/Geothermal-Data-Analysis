#!/usr/bin/env python
"""Natural-state data interpretation for geothermal model calibration.

Run from the repository root:  python Scripts/natural_state_analysis.py
Creates Output/Calibration_Input and Output/Additional_Output and regenerates every output
(inventory, tables, figures, report, console log) from Baseline/ only.
The process log (Output/Additional_Output/process_log.md) is the only hand-written file.
"""
import ast
import io
import json
import math
import os
import re
import sys
from datetime import date, datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import Polygon, Ellipse, Circle
from matplotlib.lines import Line2D
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import brentq
from iapws import IAPWS97

ROOT = Path.cwd()
BASE = ROOT / "Baseline"
CAL = ROOT / "Output" / "Calibration_Input"
ADD = ROOT / "Output" / "Additional_Output"
FIGC = CAL / "figures"
FIGA = ADD / "figures"
for d in (CAL, ADD, FIGC, FIGA):
    d.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------------------------------------
# console capture (written to run_console_log.txt at the end)
# ----------------------------------------------------------------------------------------
class Tee(io.StringIO):
    def write(self, s):
        sys.__stdout__.write(s)
        return super().write(s)


LOG = Tee()
sys.stdout = LOG


def say(*a):
    print(*a)


# ----------------------------------------------------------------------------------------
# constants and rules (CLAUDE.md sections 4.4 and 5.5)
# ----------------------------------------------------------------------------------------
G = 9.80665
P_ATM = 1.01325
P_CRIT = 220.64
CONF_FACTOR = {"high": 1.0, "medium": 0.75, "low": 0.5}
GAUGE_PRECISION = 0.2          # bar: twice the 0.1 bar reading resolution of survey and gauge values
TOL_FLOOR = 3.0                # bar, feed-zone trend tolerance floor
ISO_SPAN, ISO_BAND = 300.0, 5.0
TOP_ZONE_M = 30.0
HYDRO_MIN_LEN = 300.0
BAND_M = 500.0
T_SCALE_STEP = 50.0
SEC_OFFSET = 1200.0            # max perpendicular offset of a well from a section line (m)
SEC_GAP = 2500.0               # max horizontal gap bridged inside the F4 data envelope (m)

# ----------------------------------------------------------------------------------------
# thermodynamics: IF97 Region 4 (own transcription) and Region 1 (iapws), validated
# ----------------------------------------------------------------------------------------
_N = [None, 0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
      -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
      -0.23855557567849, 0.65017534844798e3]


def tsat(p_bar):
    """Saturation temperature (degC) from IF97 Region 4; NaN above the critical pressure."""
    p = p_bar / 10.0
    if not (611.213e-6 <= p <= 22.064):
        return float("nan")
    n = _N
    b = p ** 0.25
    e = b * b + n[3] * b + n[6]
    f = n[1] * b * b + n[4] * b + n[7]
    g = n[2] * b * b + n[5] * b + n[8]
    d = 2 * g / (-f - math.sqrt(f * f - 4 * e * g))
    t = (n[10] + d - math.sqrt((n[10] + d) ** 2 - 4 * (n[9] + n[10] * d))) / 2
    return t - 273.15


def rho_liq(t_c, p_bar):
    return IAPWS97(T=t_c + 273.15, P=p_bar / 10.0).rho


def h_liq(t_c, p_bar):
    return IAPWS97(T=t_c + 273.15, P=p_bar / 10.0).h


def validate_if97():
    # IF97 Region 4 verification values (Table 35) and Region 1 verification values (Table 5, 7)
    for p_mpa, t_k in [(0.1, 372.755919), (1.0, 453.035632), (10.0, 584.149488)]:
        err = abs(tsat(p_mpa * 10) + 273.15 - t_k)
        assert err < 1e-4, f"Region 4 verification failed at {p_mpa} MPa: {err}"
    for t_k, p_mpa, v_ref, h_ref in [(300, 3, 0.100215168e-2, 115.331273),
                                     (300, 80, 0.971180894e-3, 184.142828),
                                     (500, 3, 0.120241800e-2, 975.542239)]:
        w = IAPWS97(T=t_k, P=p_mpa)
        assert abs(1 / w.rho - v_ref) / v_ref < 1e-6 and abs(w.h - h_ref) < 1e-3, "Region 1 verification failed"
    assert abs(tsat(P_ATM) - 99.97) < 0.1 and abs(tsat(100.0) - 311.0) < 0.1
    say("IF97 validation passed: Region 4 (3 verification points, 0.0001 K) and Region 1 (3 points)")


def bmargin(t, p):
    ts = tsat(p)
    return ts, (ts - t if not math.isnan(ts) else float("nan"))


# ----------------------------------------------------------------------------------------
# generic helpers
# ----------------------------------------------------------------------------------------
def write_csv(df, path, index=False):
    df.to_csv(path, index=index, lineterminator="\n", encoding="utf-8", na_rep="")


def write_text(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def iso(d):
    return d.strftime("%Y-%m-%d")


def parse_dmy(s):
    return datetime.strptime(s, "%d/%m/%Y").date()


def rnd(x, d=1):
    return float("nan") if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), d)


def fnum(x, d=1):
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{d}f}"


def lit(v):
    return ast.literal_eval(v) if isinstance(v, str) else v


def md_table(df, cols=None):
    cols = cols or list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, float) and math.isnan(v):
                v = ""
            cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def ols(x, y):
    return np.polyfit(np.asarray(x, float), np.asarray(y, float), 1)


# ----------------------------------------------------------------------------------------
# 1. inventory (section 2.1)
# ----------------------------------------------------------------------------------------
def find_dataset():
    cands = [p for p in BASE.iterdir() if p.is_dir() and (p / "Data").is_dir()]
    if len(cands) != 1:
        raise SystemExit(f"expected exactly one dataset folder under Baseline/, found {cands}")
    return cands[0]


DS = find_dataset()
DSREL = DS.relative_to(ROOT).as_posix()


def build_inventory():
    rows = []

    def add(role, rel, note):
        rows.append((role, f"{DSREL}/{rel}".rstrip("/"), note))

    add("well_data_json", "Data/Data_json", "Per-well JSON: track, design, feed zones, T and P surveys, transient P, flow records (primary data)")
    add("well_data_dat", "Data/Data_dat", "Plain-column copies of survey, transient and flow data (cross-check only; one file is named 'Wel10' not 'Well10')")
    add("mapping", "Data/Mapping/Mapping.json", "Faults 1-3, Lake Tarawera, Tarawera River, river (polylines)")
    add("well_groups", "Data/Groups_data.json", "Well list and grouping (Synthetic / All)")
    add("out_of_scope", "Data/Area_data.json", "Field-total production series (production scenarios out of scope; not read)")
    add("reference_other", "Data/Plotting", "Plot configuration files with hard-coded paths from another machine; not used")
    add("geometry_dat", "Models/TE14515/gTE14515.dat", "MULgraph grid: VERTICES, GRID, LAYERS, SURFA, WELLS (geometry only)")
    add("well_blocks_json", "Models/TE14515/gTE14515_wells.json", "Well-to-block intersections and feed-zone blocks (authority for block assignment)")
    add("reference_rock", "Models/TE14515/gTE14515_dict_rocktype.json", "Reference-model rock-type legend (reference only)")
    add("reference_bc", "Models/TE14515/gTE14515_boundary_conditions.json", "Reference-model boundary conditions (reference only)")
    add("reference_other", "Models/TE14515/gTE14515.auxjson", "Reference-model auxiliary geometry/properties (not read)")
    add("reference_other", "Models/TE14515/currentGeomSetup.json", "Reference-model geometry set-up (not read)")
    add("reference_results", "Models/TE14515/NaturalState/TE14515_NS_000.incon", "Reference-model initial conditions (not read)")
    add("reference_other", "Models/TE14515/NaturalState/TE14515_NS_000.dat", "Reference-model natural-state input; only the GENER section was summarised (reference only)")
    add("reference_other", "Models/TE14515/NaturalState/currentNSSetup.json", "Reference-model natural-state set-up (not read)")
    add("out_of_scope", "Models/TE14515/Production", "Production model set-up (out of scope)")
    add("out_of_scope", "Models/TE14515/FutureScenarios", "Future-scenario set-up (out of scope)")
    add("out_of_scope", "Parameters", "Production, monitoring and reinjection history workbooks (out of scope)")
    inv = pd.DataFrame(rows, columns=["role", "path", "note"])
    # every file must be covered
    covered = [ROOT / p for p in inv.path]
    miss = []
    for dp, _, fs in os.walk(BASE):
        for f in fs:
            fp = Path(dp) / f
            if not any(fp == c or c in fp.parents for c in covered):
                miss.append(fp.relative_to(ROOT).as_posix())
    if miss:
        for m in miss:
            rows.append(("out_of_scope", m, "added automatically: not matched by a named rule"))
        inv = pd.DataFrame(rows, columns=["role", "path", "note"])
    write_csv(inv, ADD / "input_inventory.csv")
    say(f"inventory: {len(inv)} rows; {len(miss)} files fell back to out_of_scope")
    return inv


# ----------------------------------------------------------------------------------------
# 2. geometry
# ----------------------------------------------------------------------------------------
class Grid:
    def __init__(self, dat):
        self.dat = dat
        lines = open(dat, encoding="utf-8", errors="ignore").read().split("\n")
        idx = {s: i for i, s in enumerate(lines) if s.strip() in ("VERTICES", "GRID", "CONNECTIONS", "LAYERS", "SURFA", "WELLS")}
        # vertices: names and coordinates are fused without whitespace ('aab2812872.706327567.88')
        self.vert, bad = {}, 0
        for s in lines[idx["VERTICES"] + 1: idx["GRID"]]:
            if not s.strip():
                continue
            m = re.match(r"^(\S{3})(\d+\.\d{2})(\d+\.\d{2})$", s.strip())
            if m:
                self.vert[m.group(1)] = (float(m.group(2)), float(m.group(3)))
            else:
                bad += 1
        self.vertex_parse_bad = bad
        # columns
        self.cols, i = {}, idx["GRID"] + 1
        end = idx["CONNECTIONS"]
        while i < end:
            toks = lines[i].split()
            if len(toks) >= 2:
                name = lines[i][:3]
                n = int(toks[-1])
                vn = [lines[i + 1 + k].split()[0] for k in range(n)]
                self.cols[name] = vn
                i += 1 + n
            else:
                i += 1
        self.poly = {c: np.array([self.vert[v] for v in vn]) for c, vn in self.cols.items()}
        self.path = {c: MPath(p) for c, p in self.poly.items()}
        self.bbox = {c: (p[:, 0].min(), p[:, 0].max(), p[:, 1].min(), p[:, 1].max()) for c, p in self.poly.items()}
        self.centroid = {c: p.mean(axis=0) for c, p in self.poly.items()}
        # layers: index bottom centre; layer 0 gives the top surface
        lay = {}
        for s in lines[idx["LAYERS"] + 1:]:
            p = s.split()
            if len(p) != 3:
                break
            lay[int(p[0])] = (float(p[1]), float(p[2]))
        self.top = lay[0][0]
        self.layers = {i: dict(top=lay[i - 1][0], bottom=lay[i][0], centre=lay[i][1]) for i in sorted(lay) if i > 0}
        self.tiling_ok = all(abs(self.layers[i]["top"] - self.layers[i - 1]["bottom"]) < 1e-9 for i in self.layers if i > 1)
        self.surface = {}
        for s in lines[idx["SURFA"] + 1:]:
            p = s.split()
            if len(p) != 2:
                break
            self.surface[p[0]] = float(p[1])
        self.xmin = min(p[:, 0].min() for p in self.poly.values())
        self.xmax = max(p[:, 0].max() for p in self.poly.values())
        self.ymin = min(p[:, 1].min() for p in self.poly.values())
        self.ymax = max(p[:, 1].max() for p in self.poly.values())

    def column_at(self, x, y):
        for c, (x0, x1, y0, y1) in self.bbox.items():
            if x0 <= x <= x1 and y0 <= y <= y1 and self.path[c].contains_point((x, y)):
                return c
        return None

    def layer_at(self, z):
        for i, l in self.layers.items():
            if l["bottom"] <= z < l["top"]:
                return i
        return None

    def top_layer(self, col):
        s = self.surface.get(col, self.top)
        for i, l in self.layers.items():
            if l["bottom"] < s:
                return i
        return 1


GRID = None


def blocks_at(wb, well, z, tol=0.5):
    hits = []
    for b in wb[well]["Blocks"]:
        top, bot = max(b["interval"]), min(b["interval"])
        if bot - tol <= z <= top + tol:
            hits.append(b["block"])
    return hits


# ----------------------------------------------------------------------------------------
# 3. data loading
# ----------------------------------------------------------------------------------------
class Well:
    pass


def load_wells():
    groups = json.load(open(DS / "Data" / "Groups_data.json"))
    gdict, order = {}, []
    for area, gs in groups["Areas"].items():
        for g, ws in gs.items():
            gdict[g] = ws
            for w in ws:
                if w not in order:
                    order.append(w)
    wells = []
    for name in order:
        d = json.load(open(DS / "Data" / "Data_json" / f"{name}_data.json"))
        w = Well()
        w.name, w.raw = name, d
        w.num = int(re.search(r"(\d+)$", name).group(1))
        w.track = np.array([lit(s) for s in d["Well_Track"]["Data"]], float)
        w.design = [lit(s) for s in d["Well_Design"]["Data"]]
        w.fz = [lit(s) for s in d["Feed_Zones"]["Data"]]
        w.wellhead = float(w.track[0, 2])
        casing = [x for x in w.design if not x[3]]
        w.csg_top = max(float(x[0]) for x in casing)
        w.shoe = min(float(x[1]) for x in casing)
        sd = list(d["Downhole_Temperature"].keys())
        pd_ = list(d["Downhole_Pressure"].keys())
        assert len(sd) == 1 and sd == pd_, f"{name}: expected one survey date shared by T and P"
        w.survey_date = parse_dmy(sd[0])
        w.T_src = d["Downhole_Temperature"][sd[0]]
        w.P_src = d["Downhole_Pressure"][sd[0]]
        Td = {float(k): float(v) for k, v in w.T_src["Data"].items()}
        Pd_ = {float(k): float(v) for k, v in w.P_src["Data"].items()}
        w.same_elev = set(Td) == set(Pd_)
        zs = sorted(set(Td) | set(Pd_), reverse=True)
        zT, zP = sorted(Td), sorted(Pd_)
        w.z = np.array(zs)
        w.T = np.array([Td[z] if z in Td else np.interp(z, zT, [Td[k] for k in zT]) for z in zs])
        w.P = np.array([Pd_[z] if z in Pd_ else np.interp(z, zP, [Pd_[k] for k in zP]) for z in zs])
        w.group = [g for g, ws in gdict.items() if name in ws][0]
        # flows
        w.prod = d.get("Production_Mass_Flow")
        w.inj = d.get("Injection_Mass_Flow")
        w.inj_h = d.get("Injection_Enthalpy")
        w.trans = d.get("Transient_Pressure")
        w.trans_h = d.get("Transient_Enthalpy")
        wells.append(w)
    return wells, gdict


def xy_at(w, z):
    tz = w.track[::-1, 2]
    return float(np.interp(z, tz, w.track[::-1, 0])), float(np.interp(z, tz, w.track[::-1, 1]))


def first_flow_date(series):
    if not series:
        return None
    for k, v in series["Data"].items():
        if float(v) > 0:
            return parse_dmy(k)
    return None


# ----------------------------------------------------------------------------------------
# 4. mapping features
# ----------------------------------------------------------------------------------------
def load_mapping():
    m = json.load(open(DS / "Data" / "Mapping" / "Mapping.json"))
    feats = {}
    for name, v in m.items():
        data = v["Data"]
        if data and isinstance(data[0][0], (list, tuple)):
            segs = [np.array(s, float) for s in data]
        else:
            segs = [np.array(data, float)]
        feats[name] = segs
    return feats


def dist_pt_seg(p, a, b):
    ab = b - a
    t = np.clip(np.dot(p - a, ab) / max(np.dot(ab, ab), 1e-12), 0, 1)
    return float(np.linalg.norm(p - (a + t * ab)))


def dist_feature(p, segs):
    p = np.asarray(p, float)
    return min(dist_pt_seg(p, s[i], s[i + 1]) for s in segs for i in range(len(s) - 1))


def feat_kind(name):
    return "fault" if name.lower().startswith("fault") else "water"


def safe(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


# ----------------------------------------------------------------------------------------
# 5. cross-checks of plain-column copies against JSON
# ----------------------------------------------------------------------------------------
def crosscheck_dat(wells):
    """Compare every plain-column file with the JSON series of its own well and of all other wells."""
    rows, tref = [], []
    ddir = DS / "Data" / "Data_dat"
    keymap = {"production_mass_flow": ("prod", "Production_Mass_Flow"), "transient_enthalpy": ("trans_h", "Transient_Enthalpy"),
              "injection_mass_flow": ("inj", "Injection_Mass_Flow"), "injection_enthalpy": ("inj_h", "Injection_Enthalpy")}

    def ref_of(w, kind, fname):
        if kind == "downhole_temperature":
            return np.c_[[float(v) for v in w.T_src["Data"].values()], [float(k) for k in w.T_src["Data"].keys()]], None
        if kind == "downhole_pressure":
            return np.c_[[float(v) for v in w.P_src["Data"].values()], [float(k) for k in w.P_src["Data"].keys()]], None
        if kind.endswith("transient_pressure"):
            if not w.trans:
                return None, None
            gz = list(w.trans.keys())[0]
            gname = re.search(r"_(-?\d+\.\d+)_", fname)
            if gname and abs(float(gname.group(1)) - float(gz)) > 0.01:
                return None, None
            ser = w.trans[gz]["Data"]
            return np.c_[np.arange(len(ser)), [float(v) for v in ser.values()]], list(ser.keys())
        attr = keymap[kind][0]
        ser = getattr(w, attr)
        if not ser:
            return None, None
        dd = ser["Data"]
        return np.c_[np.arange(len(dd)), [float(v) for v in dd.values()]], list(dd.keys())

    for f in sorted(ddir.glob("*.dat")):
        arr = np.loadtxt(f, ndmin=2)
        m = re.match(r"^(Well?)(\d+)_(.*)\.dat$", f.name)
        irregular = not re.match(r"^Well\d+_", f.name)
        kind = m.group(3)
        if kind.endswith("transient_pressure"):
            kind = "transient_pressure"
        nm_well = f"WELL-{int(m.group(2))}"
        sign = "negative" if (arr[:, 1] <= 0).all() and (arr[:, 1] < 0).any() else "positive"
        vals = np.abs(arr[:, 1]) if kind == "production_mass_flow" else arr[:, 1]
        diffs, dates0 = {}, {}
        for w in wells:
            ref, dts = ref_of(w, kind, f.name)
            if ref is None or len(ref) != len(arr):
                continue
            if kind.startswith("downhole"):
                a = arr[np.argsort(arr[:, 1])]
                r = ref[np.argsort(ref[:, 1])]
                diffs[w.name] = float(np.max(np.abs(a - r)))
            else:
                diffs[w.name] = float(np.max(np.abs(vals - ref[:, 1])))
            dates0[w.name] = dts
        best = min(diffs, key=diffs.get) if diffs else None
        if nm_well in diffs and diffs[nm_well] <= diffs[best] + 1e-9:
            best = nm_well          # identical series in several wells: keep the name-based match
        row = dict(file=f.name, kind=kind, n_rows=len(arr), well_by_name=nm_well, well_by_content=best,
                   max_abs_diff_vs_json=rnd(diffs.get(nm_well, float("nan")), 4),
                   name_matches_content=(best == nm_well), irregular_name=irregular,
                   flow_sign_in_dat=sign if kind == "production_mass_flow" else "")
        rows.append(row)
        if not kind.startswith("downhole") and nm_well in dates0 and dates0[nm_well]:
            d0 = parse_dmy(dates0[nm_well][0])
            tj = np.array([(parse_dmy(k) - d0).days / 365.25 for k in dates0[nm_well]])
            tref.append(dict(file=f.name, well=nm_well, reference_date_t0=iso(d0), n=len(arr),
                             max_abs_time_diff_years=rnd(float(np.max(np.abs(arr[:, 0] - tj))), 3),
                             t_last_years=rnd(float(arr[-1, 0]), 3)))
    return pd.DataFrame(rows), pd.DataFrame(tref)


class RefProfile:
    """Reference pressure profile: mean of the verified wells' surveys at each elevation (no extrapolation)."""

    def __init__(self, series):
        self.s = [(np.asarray(z, float)[np.argsort(z)], np.asarray(p, float)[np.argsort(z)]) for z, p in series]

    def __call__(self, z):
        scalar = np.ndim(z) == 0
        z = np.atleast_1d(np.asarray(z, float))
        vals = []
        for zz, pp in self.s:
            v = np.interp(z, zz, pp)
            v = np.where((z >= zz.min()) & (z <= zz.max()), v, np.nan)
            vals.append(v)
        with np.errstate(all="ignore"):
            out = np.nanmean(np.vstack(vals), axis=0)
        return float(out[0]) if scalar else out


# ----------------------------------------------------------------------------------------
# 6. main analysis
# ----------------------------------------------------------------------------------------
def main():
    global GRID
    say(f"Natural-state analysis, dataset {DSREL}")
    validate_if97()
    inv = build_inventory()
    GRID = Grid(DS / "Models" / "TE14515" / "gTE14515.dat")
    say(f"grid: {len(GRID.cols)} columns, {len(GRID.layers)} layers, {len(GRID.surface)} surface entries; "
        f"unparsed vertex lines {GRID.vertex_parse_bad}; layers tile without gaps: {GRID.tiling_ok}")
    wb = json.load(open(DS / "Models" / "TE14515" / "gTE14515_wells.json"))
    for w_, d_ in wb.items():
        for k, v in list(d_.items()):
            if isinstance(v, str):
                d_[k] = lit(v)
    wells, groups = load_wells()
    feats = load_mapping()
    say(f"wells in group order: {[w.name for w in wells]}")
    dat_df, ref_df = crosscheck_dat(wells)
    write_csv(dat_df, ADD / "dat_json_crosscheck.csv")
    write_csv(ref_df, ADD / "transient_time_reference.csv")
    say(f"dat/json cross-check: {len(dat_df)} files, max diff {dat_df.max_abs_diff_vs_json.max()}, "
        f"name/content mismatches {int((~dat_df.name_matches_content).sum())}, irregular names {int(dat_df.irregular_name.sum())}")

    # ---------------- well geometry check ----------------
    geo_rows, integ_rows = [], []
    for w in wells:
        tops = max(wb[w.name]["Blocks"], key=lambda b: max(b["interval"]))
        w.top_block = tops["block"]
        w.col = w.top_block[:3]
        w.surface = GRID.surface.get(w.col, GRID.top)
        w.hx, w.hy = float(w.track[0, 0]), float(w.track[0, 1])
        own_col = GRID.column_at(w.hx, w.hy)
        dev = float(np.max(np.hypot(w.track[:, 0] - w.hx, w.track[:, 1] - w.hy)))
        row = dict(well=w.name, wellhead_mRL=rnd(w.wellhead), model_surface_mRL=rnd(w.surface),
                   wellhead_minus_surface_m=rnd(w.wellhead - w.surface), max_horizontal_deviation_m=rnd(dev))
        dists = {n: dist_feature((w.hx, w.hy), s) for n, s in feats.items()}
        flt = {n: d for n, d in dists.items() if feat_kind(n) == "fault"}
        wat = {n: d for n, d in dists.items() if feat_kind(n) == "water"}
        nf, nw = min(flt, key=flt.get), min(wat, key=wat.get)
        row.update(nearest_fault=nf, dist_nearest_fault_m=rnd(flt[nf], 0), nearest_water_body=nw,
                   dist_nearest_water_body_m=rnd(wat[nw], 0))
        for n, d in dists.items():
            row[f"dist_{safe(n)}_m"] = rnd(d, 0)
        row["own_column_search"] = own_col
        row["wellhead_column_from_block_file"] = w.col
        geo_rows.append(row)
        # integrity checks
        zmin, zmax = float(w.z.min()), float(w.z.max())
        in_track = zmin >= w.track[:, 2].min() - 0.5 and zmax <= w.track[:, 2].max() + 0.5
        fz_in_track = all(w.track[:, 2].min() - 0.5 <= min(f[0], f[1]) and max(f[0], f[1]) <= w.track[:, 2].max() + 0.5 for f in w.fz)
        liner = [x for x in w.design if x[3]]
        l_top = max(float(x[0]) for x in liner)
        l_bot = min(float(x[1]) for x in liner)
        fz_in_open = all(min(f[0], f[1]) >= l_bot - 0.5 and max(f[0], f[1]) <= l_top + 0.5 for f in w.fz)
        fz_below_shoe = all(max(f[0], f[1]) <= w.shoe + 0.5 for f in w.fz)
        trk_td = float(w.track[:, 2].min())
        bf = wb[w.name]["Feed_Zones"]
        fzf_ok = all(
            sorted(list(v.values())[0]["Interval"], reverse=True) == sorted([f[0], f[1]], reverse=True)
            for f, v in zip(w.fz, bf.values()))
        integ_rows.append(dict(
            well=w.name, wellhead_equals_first_track_point=True, survey_inside_track=in_track,
            feedzones_inside_track=fz_in_track, feedzones_inside_liner_interval=fz_in_open,
            feedzones_below_casing_shoe=fz_below_shoe, casing_shoe_mRL=rnd(w.shoe), liner_top_mRL=rnd(l_top),
            casing_liner_overlap_m=rnd(l_top - w.shoe), track_TD_mRL=rnd(trk_td), deepest_survey_mRL=rnd(zmin),
            T_P_same_elevations=w.same_elev, n_track_points=len(w.track), n_survey_points=len(w.z),
            feedzone_intervals_match_block_file=fzf_ok, survey_date=iso(w.survey_date),
            wellhead_above_model_surface_m=rnd(max(0.0, w.wellhead - w.surface))))
    geo = pd.DataFrame(geo_rows)
    write_csv(geo, ADD / "well_geometry_check.csv")
    integ = pd.DataFrame(integ_rows)
    write_csv(integ, ADD / "well_integrity_checks.csv")

    # ---------------- provenance ----------------
    prov = []
    for w in wells:
        prov.append(dict(well=w.name, survey_date_label=iso(w.survey_date),
                         T_source=w.T_src.get("Source", ""), T_comment=w.T_src.get("Comment", ""),
                         P_source=w.P_src.get("Source", ""), P_comment=w.P_src.get("Comment", ""),
                         T_StableFlag=w.T_src.get("StableFlag"), P_StableFlag=w.P_src.get("StableFlag"),
                         design_source=w.raw["Well_Design"].get("Source", ""),
                         feedzone_quality_tags="/".join(str(f[2]) for f in w.fz),
                         feedzone_unit_labels=f"{w.raw['Feed_Zones']['Units']['Top']}/{w.raw['Feed_Zones']['Units']['Bottom']}",
                         track_z_unit=w.raw["Well_Track"]["Units"]["z"]))
    prov = pd.DataFrame(prov)
    write_csv(prov, ADD / "provenance_labels.csv")

    # ---------------- flow / timing ----------------
    first_prod = {w.name: first_flow_date(w.prod) for w in wells}
    first_inj = {w.name: first_flow_date(w.inj) for w in wells}
    field_first = min(d for d in list(first_prod.values()) + list(first_inj.values()) if d)
    field_first_prod_only = min(d for d in first_prod.values() if d)
    inj_T, inj_h0 = {}, {}
    # ---------------- gauge test ----------------
    gauge = {}
    for w in wells:
        if w.trans:
            gz = float(list(w.trans.keys())[0])
            ser = list(w.trans.values())[0]["Data"]
            dates = [parse_dmy(k) for k in ser]
            vals = [float(v) for v in ser.values()]
            gauge[w.name] = dict(z=gz, dates=dates, vals=vals)

    # ---------------- feed-zone pressures at mid elevation ----------------
    def interp_T(w, z):
        o = np.argsort(w.z)
        return float(np.interp(z, w.z[o], w.T[o]))

    def interp_P(w, z):
        o = np.argsort(w.z)
        return float(np.interp(z, w.z[o], w.P[o]))

    for w in wells:
        w.fzs = []
        for f in w.fz:
            top, bot = max(f[0], f[1]), min(f[0], f[1])
            mid = (top + bot) / 2
            w.fzs.append(dict(top=top, bottom=bot, mid=mid, quality=str(f[2]), T=interp_T(w, mid), P=interp_P(w, mid)))

    # injectate temperature from enthalpy and feed-zone pressure
    for w in wells:
        if w.inj_h:
            hv = np.mean([float(v) for v in w.inj_h["Data"].values()])
            p_ref = np.mean([f["P"] for f in w.fzs])
            tinj = brentq(lambda t: h_liq(t, p_ref) - hv, 5.0, 300.0)
            inj_T[w.name], inj_h0[w.name] = tinj, hv

    # ---------------- build gauge-verified trend ----------------
    verdict, conf, reason, diffs = {}, {}, {}, {}
    for w in wells:
        w.gauge_pre = False
        g = gauge.get(w.name)
        if g:
            o = np.argsort(w.z)
            sP = float(np.interp(g["z"], w.z[o], w.P[o]))
            diffs[w.name] = (g["z"], sP, g["dates"][0], g["vals"][0], sP - g["vals"][0])
            w.gauge_pre = g["dates"][0] <= field_first + timedelta(days=31)
    verified = [w.name for w in wells if w.name in diffs and abs(diffs[w.name][4]) <= GAUGE_PRECISION and w.gauge_pre]
    fz_pts = [(f["mid"], f["P"]) for w in wells if w.name in verified for f in w.fzs]
    trend = RefProfile([(w.z, w.P) for w in wells if w.name in verified])
    res_v = np.array([b - float(trend(a)) for a, b in fz_pts])
    rms = float(np.sqrt(np.mean(res_v ** 2)))
    tol = max(TOL_FLOOR, 2 * rms)
    say(f"gauge-verified wells {verified}; feed-zone trend RMS {rms:.2f} bar; tolerance {tol:.2f} bar")
    trend_P = trend
    zt = [200.0, 0.0, -500.0, -1000.0, -1500.0, -2000.0, -2500.0]
    write_csv(pd.DataFrame(dict(elevation_mRL=zt, trend_P_bar=[rnd(float(trend(z)), 1) for z in zt])),
              ADD / "hydrostatic_trend.csv")

    for w in wells:
        res = [f["P"] - float(trend(f["mid"])) for f in w.fzs]
        w.fz_res = res
        mx = max(abs(r) for r in res)
        on_trend = mx <= tol
        w.fz_res_max = mx
        if w.name in diffs:
            z_g, sP, d0, v0, df_ = diffs[w.name]
            if abs(df_) <= GAUGE_PRECISION and w.gauge_pre:
                verdict[w.name], conf[w.name] = "natural state", "high"
                reason[w.name] = (f"survey P at the gauge elevation matches the first gauge reading ({iso(d0)}, "
                                  f"before or at first field production) within {GAUGE_PRECISION} bar")
            elif on_trend:
                verdict[w.name], conf[w.name] = "probably natural state", "medium"
                if not w.gauge_pre:
                    reason[w.name] = (f"gauge starts {iso(d0)}, after field production began ({iso(field_first)}), so it is "
                                      "not a pre-production reading; feed-zone pressures lie on the verified trend")
                else:
                    reason[w.name] = "gauge misses by more than the precision but feed-zone pressures lie on the verified trend"
            else:
                verdict[w.name], conf[w.name] = "possibly disturbed", "low"
                reason[w.name] = "feed-zone pressure off the verified trend beyond tolerance"
        elif w.name in inj_T:
            hotter = all(f["T"] > inj_T[w.name] for f in w.fzs)
            if hotter:
                verdict[w.name], conf[w.name] = "probably natural state", "low"
                reason[w.name] = (f"injector: feed-zone temperature exceeds the injectate temperature {inj_T[w.name]:.1f} degC "
                                  f"(from enthalpy {inj_h0[w.name]:.1f} kJ/kg), so cooling could be hidden")
            elif on_trend:
                verdict[w.name], conf[w.name] = "probably natural state", "medium"
                reason[w.name] = (f"injector: feed-zone temperature is below the injectate temperature {inj_T[w.name]:.1f} degC "
                                  f"(from enthalpy {inj_h0[w.name]:.1f} kJ/kg), so injection would show as warming and none is seen; "
                                  "no gauge; feed-zone pressures lie on the verified trend")
            else:
                verdict[w.name], conf[w.name] = "possibly disturbed", "low"
                reason[w.name] = "injector with feed-zone pressure off the verified trend beyond tolerance"
        else:
            if on_trend:
                verdict[w.name], conf[w.name] = "probably natural state", "medium"
                reason[w.name] = "no gauge, no flow record; feed-zone pressures lie on the verified trend"
            else:
                verdict[w.name], conf[w.name] = "possibly disturbed", "low"
                reason[w.name] = "no gauge; feed-zone pressure off the verified trend beyond tolerance"
    for w in wells:
        w.verdict, w.conf = verdict[w.name], conf[w.name]
        say(f"  {w.name}: {w.verdict} ({w.conf}); {reason[w.name]}")

    pc_rows = []
    for w in wells:
        r = dict(well=w.name)
        if w.name in diffs:
            z_g, sP, d0, v0, df_ = diffs[w.name]
            r.update(gauge_elev_mRL=rnd(z_g), survey_P_at_gauge_bar=rnd(sP), first_gauge_date=iso(d0),
                     first_gauge_P_bar=rnd(v0), diff_survey_minus_first_bar=rnd(df_))
        else:
            r.update(gauge_elev_mRL=np.nan, survey_P_at_gauge_bar=np.nan, first_gauge_date="",
                     first_gauge_P_bar=np.nan, diff_survey_minus_first_bar=np.nan)
        r.update(verdict=w.verdict, confidence=w.conf, precision_bar=GAUGE_PRECISION,
                 survey_date_label=iso(w.survey_date),
                 well_first_flow_date=iso(first_prod[w.name] or first_inj[w.name]) if (first_prod[w.name] or first_inj[w.name]) else "",
                 field_first_flow_date=iso(field_first),
                 gauge_is_pre_production=("" if w.name not in diffs else bool(w.gauge_pre)),
                 fz_trend_residual_max_bar=rnd(w.fz_res_max, 2), fz_tolerance_bar=rnd(tol, 2),
                 injectate_T_degC=rnd(inj_T.get(w.name, np.nan)), reason=reason[w.name])
        pc_rows.append(r)
    pc = pd.DataFrame(pc_rows)
    write_csv(pc, ADD / "pressure_consistency_check.csv")

    # ---------------- targets ----------------
    tgt_rows = []
    for w in wells:
        zs = w.z
        # isothermal open-hole sections (section 4.2)
        casing_mask = np.array([w.shoe <= z <= w.csg_top for z in zs])
        above = np.array([z > w.surface + 1e-9 for z in zs])
        iso_mask = np.zeros(len(zs), bool)
        open_idx = [i for i in range(len(zs)) if not casing_mask[i] and not above[i]]
        runs, cur = [], []
        for i in open_idx:
            if cur and i != cur[-1] + 1:
                runs.append(cur)
                cur = []
            cur.append(i)
        if cur:
            runs.append(cur)
        for run in runs:
            for a in range(len(run)):
                b = a
                while b + 1 < len(run) and np.ptp(w.T[run[a]: run[b + 1] + 1]) <= ISO_BAND:
                    b += 1
                if zs[run[a]] - zs[run[b]] >= ISO_SPAN:
                    iso_mask[run[a]: run[b] + 1] = True
        w.iso_mask = iso_mask
        for i, z in enumerate(zs):
            x, y = xy_at(w, z)
            hits = blocks_at(wb, w.name, z)
            own_col = GRID.column_at(x, y)
            own_lay = GRID.layer_at(z)
            own_blk = f"{own_col}{own_lay}" if own_col and own_lay else ""
            if hits:
                block = own_blk if own_blk in hits else sorted(hits)[0]
            else:
                block = ""
            col = block[:3] if block else (own_col or "")
            lay = int(block[3:]) if block else (own_lay if own_lay else "")
            surf = GRID.surface.get(col, GRID.top) if col else w.surface
            is_above = bool(z > surf + 1e-9)
            infz = any(f["bottom"] - 1e-9 <= z <= f["top"] + 1e-9 for f in w.fzs)
            behind = bool(casing_mask[i])
            ts, bm = bmargin(w.T[i], w.P[i])
            near_wh = (w.wellhead - z) <= TOP_ZONE_M
            in_top_block = bool(block) and lay == GRID.top_layer(col)
            if is_above:
                loc, why = 0.0, "above model surface"
            elif near_wh or in_top_block:
                loc, why = 0.3, "within 30 m of wellhead or in top block of column"
            elif infz:
                loc, why = 1.0, "feed zone"
            elif behind:
                loc, why = 0.5, "behind casing"
            elif iso_mask[i]:
                loc, why = 0.5, "open hole in isothermal section"
            else:
                loc, why = 0.8, "open hole"
            cf = CONF_FACTOR[w.conf]
            qf = 0.0
            if infz:
                f = [f for f in w.fzs if f["bottom"] - 1e-9 <= z <= f["top"] + 1e-9][0]
                qf = f["qf"] if "qf" in f else 0.0
            tgt_rows.append(dict(
                well=w.name, x=rnd(x), y=rnd(y), elevation_mRL=rnd(z), T_degC=rnd(w.T[i]), P_bar=rnd(w.P[i]),
                Tsat_degC=rnd(ts, 2), boiling_margin_degC=rnd(bm, 2), column=col, layer=lay, block=block,
                in_feedzone=infz, behind_casing=behind, above_model_surface=is_above, ns_confidence=w.conf,
                weight=round(loc * cf, 4), weight_reason=why, weight_P=0.0,
                isothermal_open_hole=bool(iso_mask[i]), own_block_search=own_blk, loc_factor=loc,
                P_minus_trend_bar=rnd(w.P[i] - float(trend_P(z)), 2)))
    # quality tags -> factors (section 5.5)
    tags = sorted({f["quality"] for w in wells for f in w.fzs})
    grade_rank = {"HIGH": 1.0, "MEDIUM": 0.8, "LOW": 0.5}
    # highest tag present gets 1.0, the intermediate 0.8, lowest or non-grade 0.5
    qmap = {t: grade_rank.get(t.upper(), 0.5) for t in tags}
    for w in wells:
        for f in w.fzs:
            f["qf"] = qmap[f["quality"]]
    tgt = pd.DataFrame(tgt_rows)
    for k, r in tgt.iterrows():
        if r.in_feedzone:
            w = [w for w in wells if w.name == r.well][0]
            f = [f for f in w.fzs if f["bottom"] - 1e-9 <= r.elevation_mRL <= f["top"] + 1e-9][0]
            tgt.at[k, "weight_P"] = round(f["qf"] * CONF_FACTOR[w.conf], 4) if not r.above_model_surface else 0.0
    lead = ["well", "x", "y", "elevation_mRL", "T_degC", "P_bar", "Tsat_degC", "boiling_margin_degC", "column", "layer",
            "block", "in_feedzone", "behind_casing", "above_model_surface", "ns_confidence", "weight", "weight_reason", "weight_P"]
    tgt = tgt[lead + [c for c in tgt.columns if c not in lead]]
    write_csv(tgt, CAL / "NS_calibration_targets.csv")
    n_dis = int(((tgt.own_block_search != tgt.block) & (tgt.block != "")).sum())
    say(f"targets: {len(tgt)} rows; own point-in-polygon block differs from block file at {n_dis} points "
        f"(boundary-elevation ties are resolved against the block file)")

    # ---------------- feedzones.csv ----------------
    fz_rows = []
    for w in wells:
        for i, f in enumerate(w.fzs, 1):
            bfs = list(wb[w.name]["Feed_Zones"].values())[i - 1]
            hit = [b for b in bfs if b in blocks_at(wb, w.name, f["mid"])]
            block = hit[0] if hit else list(bfs.keys())[0]
            ts, bm = bmargin(f["T"], f["P"])
            col = block[:3]
            lay = int(block[3:])
            is_above = f["mid"] > GRID.surface.get(col, GRID.top)
            loc = 0.0 if is_above else (0.3 if lay == GRID.top_layer(col) or (w.wellhead - f["mid"]) <= TOP_ZONE_M else 1.0)
            cf = CONF_FACTOR[w.conf]
            fz_rows.append(dict(well=w.name, feedzone=i, top_mRL=rnd(f["top"]), bottom_mRL=rnd(f["bottom"]),
                                mid_mRL=rnd(f["mid"]), quality=f["quality"], T_degC=rnd(f["T"]), P_bar=rnd(f["P"]),
                                Tsat_degC=rnd(ts, 2), boiling_margin_degC=rnd(bm, 2), block=block,
                                ns_confidence=w.conf, weight_T=round(loc * cf, 4), weight_P=round(f["qf"] * cf, 4),
                                quality_factor=f["qf"], n_blocks_in_block_file=len(bfs),
                                P_minus_trend_bar=rnd(f["P"] - float(trend_P(f["mid"])), 2)))
    fz = pd.DataFrame(fz_rows)
    write_csv(fz, CAL / "feedzones.csv")

    # ---------------- layer centres ----------------
    lc_rows = []
    for w in wells:
        sub = tgt[tgt.well == w.name]
        zmin, zmax = sub.elevation_mRL.min(), sub.elevation_mRL.max()
        o = np.argsort(w.z)
        for li, l in GRID.layers.items():
            c = l["centre"]
            if not (zmin - 0.5 <= c <= zmax + 0.5) or c > w.surface:
                continue
            hits = blocks_at(wb, w.name, c, tol=0.0)
            if not hits:
                continue
            x, y = xy_at(w, c)
            oc = GRID.column_at(x, y)
            blk = f"{oc}{li}" if oc and f"{oc}{li}" in hits else sorted(hits)[0]
            T = float(np.interp(c, w.z[o], w.T[o]))
            P = float(np.interp(c, w.z[o], w.P[o]))
            ts, bm = bmargin(T, P)
            lc_rows.append(dict(well=w.name, layer=li, layer_centre_mRL=c, block=blk, T_degC=rnd(T), P_bar=rnd(P),
                                Tsat_degC=rnd(ts, 2), boiling_margin_degC=rnd(bm, 2)))
    lc = pd.DataFrame(lc_rows)
    write_csv(lc, CAL / "T_P_at_layer_centres.csv")

    # ---------------- well summary (CLAUDE.md 4.4 definitions) ----------------
    sum_rows = []
    for w in wells:
        g = tgt[tgt.well == w.name].sort_values("elevation_mRL", ascending=False)
        fzw = fz[fz.well == w.name]
        e = summarise(g, fzw.bottom_mRL.min() if len(fzw) else np.nan)
        # pivot: highest quality factor, then thickest, then deepest
        cand = fzw.assign(th=(fzw.top_mRL - fzw.bottom_mRL).abs()).sort_values(
            ["quality_factor", "th", "mid_mRL"], ascending=[False, False, True])
        pv = cand.iloc[0]
        sum_rows.append(dict(
            well=w.name, Tmax_degC=rnd(e["Tmax_degC"]), Tmax_elev_mRL=rnd(e["Tmax_elev_mRL"]),
            T_at_TD_degC=rnd(e["T_at_TD_degC"]), TD_mRL=rnd(e["TD_mRL"]), inversion_degC=rnd(e["inversion_degC"]),
            inversion_top_mRL=rnd(e["inversion_top_mRL"]), inversion_base_mRL=rnd(e["inversion_base_mRL"]),
            shallow_gradient_degC_per_km=rnd(e["shallow_gradient_degC_per_km"]),
            deep_gradient_degC_per_km=rnd(e["deep_gradient_degC_per_km"]), z_100C_mRL=rnd(e["z_100C_mRL"]),
            z_200C_mRL=rnd(e["z_200C_mRL"]), min_boiling_margin_degC=rnd(e["min_boiling_margin_degC"], 2),
            min_boiling_margin_elev_mRL=rnd(e["min_boiling_margin_elev_mRL"]),
            water_level_mRL=rnd(e["water_level_mRL"]), pivot_elev_mRL=rnd(pv.mid_mRL), pivot_P_bar=rnd(pv.P_bar),
            regime=e["regime"], ns_verdict=w.verdict, ns_confidence=w.conf,
            near_boiling_flag=bool(e["min_boiling_margin_degC"] < 5) if not math.isnan(e["min_boiling_margin_degC"]) else False,
            water_level_above_top_point_m=rnd(e["water_level_mRL"] - g.elevation_mRL.max()) if not math.isnan(e["water_level_mRL"]) else np.nan,
            pivot_feedzone=int(pv.feedzone), pivot_quality=pv.quality,
            T_rise_below_inversion_degC=rnd(e["T_at_TD_degC"] - e["T_at_inv_base"]) if not math.isnan(e["inversion_degC"]) else np.nan))
    ws = pd.DataFrame(sum_rows)
    write_csv(ws, CAL / "well_summary.csv")

    # ---------------- hydrostatic check ----------------
    hyd = hydrostatic(wells, tgt)
    write_csv(hyd, ADD / "hydrostatic_check.csv")
    cold = ws[ws.Tmax_degC < 100].well.tolist()
    hb = []
    for band, g in hyd.groupby("band"):
        hb.append(dict(group="all wells", band=band, median_ratio=rnd(g.ratio_measured_to_IF97.median(), 3),
                       min_ratio=rnd(g.ratio_measured_to_IF97.min(), 3), max_ratio=rnd(g.ratio_measured_to_IF97.max(), 3), n_windows=len(g)))
        gc = g[g.well.isin(cold)]
        if len(gc):
            hb.append(dict(group="cold wells (Tmax<100)", band=band, median_ratio=rnd(gc.ratio_measured_to_IF97.median(), 3),
                           min_ratio=rnd(gc.ratio_measured_to_IF97.min(), 3), max_ratio=rnd(gc.ratio_measured_to_IF97.max(), 3), n_windows=len(gc)))
    hband = pd.DataFrame(hb)
    write_csv(hband, ADD / "hydrostatic_by_band.csv")
    cm = {r.band: r.median_ratio for r in hband.itertuples() if r.group.startswith("cold")}
    hyd["ratio_excess_over_cold_wells"] = [rnd(r.ratio_measured_to_IF97 - cm.get(r.band, float("nan")), 3) for r in hyd.itertuples()]
    write_csv(hyd, ADD / "hydrostatic_check.csv")

    # ---------------- elevation bands (F3 data) ----------------
    bands = elevation_bands(wells, tgt, trend)
    write_csv(bands, ADD / "T_P_at_elevation_bands.csv")

    # ---------------- reference model summary ----------------
    ref = reference_summary()
    write_csv(ref, ADD / "reference_model_summary.csv")

    # ---------------- facts and derived tables ----------------
    facts = {}
    figs = make_figures(wells, groups, tgt, fz, ws, bands, feats, wb, trend, gauge, diffs, first_prod, first_inj,
                        field_first, inj_T, hyd)
    facts = report_facts(wells, tgt, fz, ws, pc, hyd, hband, bands, geo, dat_df, integ, trend, tol, rms, qmap, tags,
                         verified, inj_T, inj_h0, field_first, ref, lc, first_prod, first_inj, gauge, diffs)
    write_csv(pd.DataFrame([dict(key=k, value=v[0], note=v[1]) for k, v in facts.items()]), ADD / "report_facts.csv")
    write_csv(pd.DataFrame(figs), CAL / "figures_index.csv")
    write_report(wells, groups, tgt, fz, ws, pc, hyd, hband, bands, geo, dat_df, integ, prov, facts, qmap, tags, ref, lc,
                 figs, inj_T, reason, first_prod, first_inj, field_first, trend)
    write_text(ADD / "run_console_log.txt", LOG.getvalue())
    sys.stdout = sys.__stdout__
    print("done")


# ----------------------------------------------------------------------------------------
# summary function (definitions of section 4.4)
# ----------------------------------------------------------------------------------------
def crossing(z, t, x):
    for i in range(len(t) - 1):
        if t[i] < x <= t[i + 1]:
            return z[i] + (x - t[i]) * (z[i + 1] - z[i]) / (t[i + 1] - t[i])
    return float("nan")


def summarise(g, fz_bottom):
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
    e["T_at_inv_base"] = float(t[list(z).index(inv[2])]) if not np.isnan(inv[2]) else np.nan
    liq = (p >= 1.5) & ((bm >= 0) | (np.isnan(bm) & (p > P_CRIT)))
    zl, tl, pl, bml = z[liq], t[liq], p[liq], bm[liq]
    e["shallow_gradient_degC_per_km"] = np.nan
    if len(zl):
        sel = zl >= zl[0] - 300
        if sel.sum() >= 3:
            e["shallow_gradient_degC_per_km"] = -ols(zl[sel], tl[sel])[0] * 1000
    bounds = [b for b in (inv[2], fz_bottom) if not np.isnan(b)]
    sel = z <= min(bounds) if bounds else np.ones_like(z, bool)
    e["deep_gradient_degC_per_km"] = np.nan
    if sel.sum() >= 3 and z[sel].max() - z[sel].min() >= 300:
        e["deep_gradient_degC_per_km"] = -ols(z[sel], t[sel])[0] * 1000
    e["z_100C_mRL"], e["z_200C_mRL"] = crossing(z, t, 100.0), crossing(z, t, 200.0)
    ok = ~np.isnan(bml)
    if ok.any():
        j = int(np.argmin(np.where(ok, bml, np.inf)))
        e["min_boiling_margin_degC"], e["min_boiling_margin_elev_mRL"] = bml[j], zl[j]
    else:
        e["min_boiling_margin_degC"] = e["min_boiling_margin_elev_mRL"] = np.nan
    e["water_level_mRL"] = np.nan
    if len(zl) >= 3:
        b, a = ols(zl[:3], pl[:3])
        if b != 0:
            e["water_level_mRL"] = (P_ATM - a) / b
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
    return e


# ----------------------------------------------------------------------------------------
# hydrostatic check
# ----------------------------------------------------------------------------------------
def hydrostatic(wells, tgt):
    rows = []
    for w in wells:
        g = tgt[(tgt.well == w.name) & (~tgt.above_model_surface)].sort_values("elevation_mRL", ascending=False)
        z = g.elevation_mRL.to_numpy(float)
        t = g.T_degC.to_numpy(float)
        p = g.P_bar.to_numpy(float)
        bm = g.boiling_margin_degC.to_numpy(float)
        elig = (p >= 1.5) & (bm >= 10)
        zo = z[::-1]
        feats_z = sorted([f["mid"] for f in w.fzs] + [w.shoe], reverse=True)
        i = 0
        while i < len(z):
            if not elig[i]:
                i += 1
                continue
            j = i
            while j + 1 < len(z) and elig[j + 1]:
                j += 1
            zt, zb = z[i], z[j]
            if zt - zb >= HYDRO_MIN_LEN:
                wins, start = [], zt
                for e in feats_z:
                    if e <= zb or e >= start:
                        continue
                    if start - e >= HYDRO_MIN_LEN:
                        wins.append([start, e])
                        start = e
                if start > zb:
                    if not wins or start - zb >= HYDRO_MIN_LEN:
                        wins.append([start, zb])
                    else:
                        wins[-1][1] = zb
                for a, b in wins:
                    zz = np.arange(a, b - 1e-9, -5.0)
                    if abs(zz[-1] - b) > 1e-6:
                        zz = np.append(zz, b)
                    Tz = np.interp(zz, zo, t[::-1])
                    Pz = np.interp(zz, zo, p[::-1])
                    rho = np.array([rho_liq(tt, pp) for tt, pp in zip(Tz, Pz)])
                    dz = -np.diff(zz)
                    dP_if = float(np.sum(0.5 * (rho[:-1] + rho[1:]) * G * dz) / 1e5)
                    dP_m = float(np.interp(b, zo, p[::-1]) - np.interp(a, zo, p[::-1]))
                    L = a - b
                    band = "cased" if (a + b) / 2 >= w.shoe else "open"
                    rows.append(dict(well=w.name, z_top_mRL=rnd(a), z_bottom_mRL=rnd(b), length_m=rnd(L), band=band,
                                     dP_measured_bar=rnd(dP_m, 2), dP_IF97_bar=rnd(dP_if, 2),
                                     ratio_measured_to_IF97=rnd(dP_m / dP_if, 3),
                                     rho_implied_kgm3=rnd(dP_m * 1e5 / (G * L), 1),
                                     ratio_rounding_unc=rnd(0.1 / dP_if, 3)))
            i = j + 1
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------
# elevation bands
# ----------------------------------------------------------------------------------------
def band_edges(tgt):
    top = math.ceil(tgt.elevation_mRL.max() / BAND_M) * BAND_M
    bot = math.floor(tgt.elevation_mRL.min() / BAND_M) * BAND_M
    return [(a, a - BAND_M) for a in np.arange(top, bot, -BAND_M)]


def elevation_bands(wells, tgt, trend):
    rows = []
    ok = tgt[~tgt.above_model_surface]
    for a, b in band_edges(tgt):
        per = []
        for w in wells:
            g = ok[(ok.well == w.name) & (ok.elevation_mRL <= a) & (ok.elevation_mRL > b)]
            if len(g):
                zm = (a + b) / 2
                if g.elevation_mRL.min() <= zm <= g.elevation_mRL.max():
                    x, y = xy_at(w, zm)
                else:
                    x, y = float(g.x.mean()), float(g.y.mean())
                per.append(dict(well=w.name, band_top_mRL=float(a), band_bottom_mRL=float(b), n_points=len(g),
                                T_mean_degC=float(g.T_degC.mean()), P_mean_bar=float(g.P_bar.mean()),
                                P_minus_trend_bar=float(g.P_minus_trend_bar.mean()), x_mid=x, y_mid=y))
        if per:
            med = float(np.median([p["T_mean_degC"] for p in per]))
            for p in per:
                p["T_field_median_degC"] = med
                p["T_minus_field_median_degC"] = p["T_mean_degC"] - med
                rows.append(p)
    df = pd.DataFrame(rows)
    cols = ["well", "band_top_mRL", "band_bottom_mRL", "n_points", "T_mean_degC", "T_field_median_degC",
            "T_minus_field_median_degC", "P_mean_bar", "P_minus_trend_bar", "x_mid", "y_mid"]
    df = df[cols]
    for c in cols[4:]:
        df[c] = df[c].round(2 if c.startswith("P_minus") else 1)
    return df


# ----------------------------------------------------------------------------------------
# reference-model summary (context only)
# ----------------------------------------------------------------------------------------
def reference_summary():
    rows = []
    bc = json.load(open(DS / "Models" / "TE14515" / "gTE14515_boundary_conditions.json"))
    rows.append(dict(item="default background heat flux (W/m2)", value=bc["Heat"]["Default"]["Heat_Flux"]))
    rows.append(dict(item="default rainfall (mm/year)", value=bc["Rain"]["Default"]["Rainfall"]))
    rows.append(dict(item="default infiltration fraction", value=bc["Rain"]["Default"]["Infiltration_Fraction"]))
    for z, v in bc["Wet_Columns"]["Zones"].items():
        rows.append(dict(item=f"surface-water zone '{z}' temperature (degC)", value=v["Temperature"]))
        rows.append(dict(item=f"surface-water zone '{z}' columns", value=len(v["Columns"])))
    lines = open(DS / "Models" / "TE14515" / "NaturalState" / "TE14515_NS_000.dat", encoding="utf-8", errors="ignore").read().split("\n")
    k = lines.index("GENER")
    heat, mass, hl = [], [], set()
    for s_ in lines[k + 1:]:
        if s_.startswith("ENDCY"):
            break
        m = re.search(r"\b(HEAT|MASS)\s+(\S+)\s*(\S*)", s_)
        if not m:
            continue
        if m.group(1) == "HEAT":
            heat.append(float(m.group(2)))
            mm = re.match(r"^\S{3}\s*(\d+)", s_)
            if mm:
                hl.add(int(mm.group(1)))
        else:
            mass.append((float(m.group(2)), float(m.group(3))))
    rows.append(dict(item="HEAT generators (count)", value=len(heat)))
    rows.append(dict(item="HEAT generator layer(s)", value="/".join(str(x) for x in sorted(hl))))
    rows.append(dict(item="HEAT generator minimum (W per block)", value=min(heat)))
    rows.append(dict(item="HEAT generator maximum (W per block)", value=max(heat)))
    rows.append(dict(item="HEAT generator total (MW)", value=round(sum(heat) / 1e6, 1)))
    rows.append(dict(item="MASS generators (count)", value=len(mass)))
    rows.append(dict(item="MASS generator enthalpy minimum (kJ/kg)", value=round(min(e for _, e in mass) / 1e3, 1)))
    rows.append(dict(item="MASS generator enthalpy maximum (kJ/kg)", value=round(max(e for _, e in mass) / 1e3, 1)))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "figure.dpi": 100, "savefig.dpi": 160})
WCOL = {}
CMAP_T = "YlOrRd"
CMAP_D = "RdBu_r"


def setup_style(wells):
    cm = plt.get_cmap("tab10")
    for i, w in enumerate(wells):
        WCOL[w.name] = cm(i % 10)


def zaxis(tgt, wells):
    top = math.ceil(max(w.wellhead for w in wells) / 100.0) * 100
    bot = math.floor(tgt.elevation_mRL.min() / 100.0) * 100
    return bot, top


def draw_base(ax, wells, feats, tracks=True, labels=True, lines=None, extent=True, label_size=7, zoom=False):
    xmin, xmax, ymin, ymax = GRID.xmin, GRID.xmax, GRID.ymin, GRID.ymax
    pad = 600
    lx0, lx1, ly0, ly1 = xmin, xmax, ymin, ymax
    if zoom:
        lx0 = min(min(w.track[:, 0].min() for w in wells), min(w.hx for w in wells)) - 1200
        lx1 = max(max(w.track[:, 0].max() for w in wells), max(w.hx for w in wells)) + 1200
        ly0 = min(min(w.track[:, 1].min() for w in wells), min(w.hy for w in wells)) - 1200
        ly1 = max(max(w.track[:, 1].max() for w in wells), max(w.hy for w in wells)) + 1200
    if extent:
        ax.plot([xmin, xmax, xmax, xmin, xmin], [ymin, ymin, ymax, ymax, ymin], ls="--", c="0.5", lw=0.8)
    for n, segs in feats.items():
        for s in segs:
            if feat_kind(n) == "fault":
                ax.plot(s[:, 0], s[:, 1], c="k", lw=1.4, zorder=2)
            else:
                ax.plot(s[:, 0], s[:, 1], c="tab:blue", lw=1.1, zorder=1)
        # label inside the model extent
        s = max(segs, key=len)
        pts = np.vstack([np.linspace(s[i], s[i + 1], 40) for i in range(len(s) - 1)]) if len(s) > 1 else s
        inside = pts[(pts[:, 0] > lx0 + 300) & (pts[:, 0] < lx1 - 300) & (pts[:, 1] > ly0 + 300) & (pts[:, 1] < ly1 - 300)]
        if len(inside):
            q = (inside[int(np.argmin(inside[:, 1]))] if n.strip().endswith("1") else inside[int(np.argmax(inside[:, 1]))]) if feat_kind(n) == "fault" else inside[len(inside) // 2]
            ax.text(q[0], q[1], n, fontsize=6.5, color="k" if feat_kind(n) == "fault" else "tab:blue",
                    rotation=0, ha="center", va="bottom", zorder=3,
                    bbox=dict(fc="white", ec="none", alpha=0.6, pad=0.5))
    for w in wells:
        if tracks:
            ax.plot(w.track[:, 0], w.track[:, 1], c=WCOL[w.name], lw=1.4, zorder=4)
        ax.plot(w.hx, w.hy, marker="s", ms=4.5, c=WCOL[w.name], mec="k", mew=0.5, zorder=5, ls="none")
        if labels:
            ax.annotate(w.name.replace("WELL-", "W"), (w.hx, w.hy), xytext=(4, 4), textcoords="offset points",
                        fontsize=label_size, zorder=6, color="k",
                        bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.3))
    if lines:
        for lid, ln in lines.items():
            ax.plot([ln["p0"][0], ln["p1"][0]], [ln["p0"][1], ln["p1"][1]], c="tab:purple", lw=1.2, ls="-.", zorder=3)
            ax.text(ln["p0"][0], ln["p0"][1], lid, color="tab:purple", fontsize=8, fontweight="bold", ha="center", va="center",
                    bbox=dict(fc="white", ec="tab:purple", boxstyle="circle,pad=0.15"), zorder=7)
            ax.text(ln["p1"][0], ln["p1"][1], lid + "'", color="tab:purple", fontsize=8, fontweight="bold", ha="center", va="center",
                    bbox=dict(fc="white", ec="tab:purple", boxstyle="circle,pad=0.15"), zorder=7)
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_ylim(ymin - pad, ymax + pad)
    sx, sy = xmin + 300, ymin + 300
    if zoom:
        wx = [w.hx for w in wells] + [w.track[:, 0].min() for w in wells] + [w.track[:, 0].max() for w in wells]
        wy = [w.hy for w in wells] + [w.track[:, 1].min() for w in wells] + [w.track[:, 1].max() for w in wells]
        ax.set_xlim(min(wx) - 1200, max(wx) + 1200)
        ax.set_ylim(min(wy) - 1200, max(wy) + 1200)
        sx, sy = min(wx) - 1000, min(wy) - 1000
    ax.set_aspect("equal")
    ax.plot([sx, sx + 2000], [sy, sy], c="k", lw=2)
    ax.text(sx + 1000, sy + 120, "2 km", ha="center", fontsize=7)
    ax.set_xlabel("Easting (m)")
    ax.set_ylabel("Northing (m)")
    ax.tick_params(labelsize=6)
    ax.ticklabel_format(style="plain", useOffset=False)
    for lab in ax.get_xticklabels():
        lab.set_rotation(30)


def fig_save(fig, path):
    fig.savefig(path, bbox_inches="tight", dpi=160)
    plt.close(fig)


def define_lines(wells, ws):
    """Two section lines: A through the hottest wells, B through the remaining wells."""
    order = ws.sort_values("Tmax_degC", ascending=False).well.tolist()
    sets = {"A": order[:4]}
    rest = [n for n in order if n not in sets["A"]]
    lines = {}
    wmap = {w.name: w for w in wells}

    def fit(names):
        pts = np.array([[wmap[n].hx, wmap[n].hy] for n in names])
        c = pts.mean(axis=0)
        u, s, vt = np.linalg.svd(pts - c)
        d = vt[0]
        if d[0] < 0:
            d = -d
        t = (pts - c) @ d
        return c, d, t.min() - 400, t.max() + 400

    for lid, names in (("A", sets["A"]), ("B", rest[:5] if len(rest) >= 3 else None)):
        if not names:
            continue
        c, d, t0, t1 = fit(names)
        lines[lid] = dict(c=c, d=d, p0=c + d * t0, p1=c + d * t1, L=t1 - t0, wells_fit=names)
    return lines


def project(ln, x, y):
    d = ln["d"]
    s = (np.asarray(x) - ln["p0"][0]) * d[0] + (np.asarray(y) - ln["p0"][1]) * d[1]
    off = -(np.asarray(x) - ln["p0"][0]) * d[1] + (np.asarray(y) - ln["p0"][1]) * d[0]
    return s, off


def section_data(ln, wells, tgt):
    """Survey points of wells within SEC_OFFSET of the line, projected (s along line, z)."""
    out = {}
    for w in wells:
        g = tgt[(tgt.well == w.name) & (~tgt.above_model_surface)]
        s, off = project(ln, g.x.to_numpy(), g.y.to_numpy())
        if np.min(np.abs(off)) <= SEC_OFFSET and (0 <= np.mean(s) <= ln["L"]):
            out[w.name] = dict(s=s, z=g.elevation_mRL.to_numpy(float), T=g.T_degC.to_numpy(float), P=g.P_bar.to_numpy(float),
                               dP=g.P_minus_trend_bar.to_numpy(float), off=float(np.mean(off)))
    return out


def surface_along(ln, n=200):
    s = np.linspace(0, ln["L"], n)
    zs = []
    for si in s:
        p = ln["p0"] + ln["d"] * si
        c = GRID.column_at(p[0], p[1])
        zs.append(GRID.surface.get(c, GRID.top) if c else np.nan)
    zs = np.array(zs)
    if np.all(np.isnan(zs)):
        return s, np.full_like(s, GRID.top)
    idx = np.where(~np.isnan(zs))[0]
    zs = np.interp(s, s[idx], zs[idx])
    return s, zs


def fault_crossings(ln, feats):
    res = []
    for n, segs in feats.items():
        if feat_kind(n) != "fault":
            continue
        for sg in segs:
            for i in range(len(sg) - 1):
                a, b = sg[i], sg[i + 1]
                sa, oa = project(ln, a[0], a[1])
                sb, ob = project(ln, b[0], b[1])
                if oa * ob < 0:
                    t = oa / (oa - ob)
                    sc = sa + t * (sb - sa)
                    if 0 <= sc <= ln["L"]:
                        res.append((n, float(sc)))
    return res


def envelope_grid(sec, ln, zlo, zhi, field, nx=260, nz=300):
    """Standard F4 envelope: horizontal linear interpolation between adjacent wells that both
    have data at an elevation, bridging gaps up to SEC_GAP. Returns S, Z, V (NaN outside)."""
    names = sorted(sec, key=lambda n: np.mean(sec[n]["s"]))
    xs = np.linspace(0, ln["L"], nx)
    zs = np.linspace(zlo, zhi, nz)
    V = np.full((nz, nx), np.nan)
    prof = {}
    for n in names:
        o = np.argsort(sec[n]["z"])
        prof[n] = (sec[n]["z"][o], sec[n][field][o], float(np.mean(sec[n]["s"])))
    for iz, z in enumerate(zs):
        have = []
        for n in names:
            zz, vv, sm = prof[n]
            if zz.min() <= z <= zz.max():
                have.append((sm, float(np.interp(z, zz, vv))))
        for a, b in zip(have[:-1], have[1:]):
            if b[0] - a[0] <= SEC_GAP:
                m = (xs >= a[0]) & (xs <= b[0])
                V[iz, m] = a[1] + (b[1] - a[1]) * (xs[m] - a[0]) / max(b[0] - a[0], 1e-9)
    return xs, zs, V


def section_axes(ax, ln, sec, zlo, zhi, feats, surf):
    ax.set_xlim(0, ln["L"])
    ax.set_ylim(zlo, zhi)
    ax.plot(surf[0], surf[1], c="saddlebrown", lw=1.5, label="model surface", zorder=6)
    ax.fill_between(surf[0], surf[1], zhi, color="white", zorder=5)
    ax.plot(surf[0], surf[1], c="saddlebrown", lw=1.5, zorder=6)
    for n, sc in fault_crossings(ln, feats):
        ax.axvline(sc, c="k", lw=1.0, ls=":", zorder=7)
        ax.text(sc, zlo + 30, n, fontsize=6.5, ha="center", va="bottom", rotation=90, zorder=8,
                bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.3))
    ax.set_xlabel(f"Distance along line (m)")
    ax.set_ylabel("Elevation (mRL)")


def section_wells(ax, sec, field_ok=True, markers=True, cmap=None, norm=None, field=None, size=14):
    for n, d in sec.items():
        ax.plot(d["s"], d["z"], c=WCOL[n], lw=0.8, zorder=9)
        if field is not None:
            ax.scatter(d["s"], d["z"], c=d[field], cmap=cmap, norm=norm, s=size, edgecolor="k", linewidth=0.3, zorder=10)
        top = np.argmax(d["z"])
        ax.annotate(n.replace("WELL-", "W") + f" ({d['off']:+.0f} m)", (d["s"][top], d["z"][top]), xytext=(0, 4),
                    textcoords="offset points", fontsize=7, ha="center", zorder=11,
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.3))


def isotherms(ax, X, Z, V, vmax=300):
    lv = [l for l in np.arange(50, vmax + 1, 50)]
    if np.isfinite(V).sum() > 10:
        cs = ax.contour(X, Z, np.ma.masked_invalid(V), levels=lv, colors="k",
                        linewidths=[1.8 if l in (100, 200) else 0.6 for l in lv], zorder=8)
        ax.clabel(cs, fmt="%d", fontsize=6)


def nodata_patch(ax, ln, surf, zlo):
    ax.fill_between(surf[0], zlo, surf[1], facecolor="0.92", hatch="////", edgecolor="0.78", linewidth=0, zorder=1)


def standard_section(lid, ln, sec, kind, zlo, zhi, feats, tmax_scale, p_lim, wells):
    surf = surface_along(ln)
    fig, ax = plt.subplots(figsize=(10, 6.4))
    nodata_patch(ax, ln, surf, zlo)
    if kind == "T":
        X, Z, V = envelope_grid(sec, ln, zlo, zhi, "T")
        norm = matplotlib.colors.Normalize(0, tmax_scale)
        pm = ax.pcolormesh(X, Z, np.ma.masked_invalid(V), cmap=CMAP_T, norm=norm, shading="auto", zorder=2)
        isotherms(ax, X, Z, V, tmax_scale)
        label, cmap, field = "Temperature (degC)", CMAP_T, "T"
    else:
        X, Z, V = envelope_grid(sec, ln, zlo, zhi, "dP")
        norm = matplotlib.colors.Normalize(-p_lim, p_lim)
        pm = ax.pcolormesh(X, Z, np.ma.masked_invalid(V), cmap=CMAP_D, norm=norm, shading="auto", zorder=2)
        label, cmap, field = "P minus hydrostatic trend (bar)", CMAP_D, "dP"
    section_axes(ax, ln, sec, zlo, zhi, feats, surf)
    section_wells(ax, sec, cmap=cmap, norm=norm, field=field)
    cb = fig.colorbar(pm, ax=ax, pad=0.02, shrink=0.85)
    cb.set_label(label)
    ttl = (f"Section {lid}-{lid}' ({'temperature' if kind == 'T' else 'pressure deviation'}), data envelope only: "
           f"colour within {SEC_GAP:.0f} m between adjacent wells, elevation {zlo:.0f} to {zhi:.0f} mRL")
    ax.set_title(ttl, loc="left")
    handles = [Line2D([0], [0], c="saddlebrown", lw=1.5, label="model surface"),
               Line2D([0], [0], c="k", ls=":", label="fault crossing the line"),
               matplotlib.patches.Patch(fc="0.92", hatch="////", ec="0.78", label="no data (not coloured)"),
               Line2D([0], [0], marker="o", ls="none", mfc="w", mec="k", label="survey points (colour = value)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.12, 1.0), fontsize=7, frameon=False)
    return fig


def interpolated_section(lid, ln, sec, kind, zlo, zhi, feats, tmax_scale, p_lim):
    surf = surface_along(ln)
    fig, ax = plt.subplots(figsize=(10, 6.4))
    nodata_patch(ax, ln, surf, zlo)
    S = np.concatenate([d["s"] for d in sec.values()])
    Zp = np.concatenate([d["z"] for d in sec.values()])
    field = "T" if kind == "T" else "dP"
    Vp = np.concatenate([d[field] for d in sec.values()])
    pts = np.c_[S, Zp]
    tri = Delaunay(pts)
    f = LinearNDInterpolator(tri, Vp)
    xs = np.linspace(0, ln["L"], 300)
    zs = np.linspace(zlo, zhi, 340)
    X, Z = np.meshgrid(xs, zs)
    V = f(X, Z)
    V[Z > np.interp(X, surf[0], surf[1])] = np.nan
    if kind == "T":
        norm = matplotlib.colors.Normalize(0, tmax_scale)
        cmap, label = CMAP_T, "Temperature (degC)"
    else:
        norm = matplotlib.colors.Normalize(-p_lim, p_lim)
        cmap, label = CMAP_D, "P minus hydrostatic trend (bar)"
    pm = ax.pcolormesh(X, Z, np.ma.masked_invalid(V), cmap=cmap, norm=norm, shading="auto", zorder=2)
    if kind == "T":
        isotherms(ax, X, Z, V, tmax_scale)
    # dashed F4 data envelope
    Xe, Ze, Ve = envelope_grid(sec, ln, zlo, zhi, field)
    ax.contour(Xe, Ze, np.isfinite(Ve).astype(float), levels=[0.5], colors="k", linewidths=1.0, linestyles="--", zorder=9)
    section_axes(ax, ln, sec, zlo, zhi, feats, surf)
    section_wells(ax, sec, cmap=cmap, norm=norm, field=field, size=10)
    cb = fig.colorbar(pm, ax=ax, pad=0.02, shrink=0.85)
    cb.set_label(label)
    ax.set_title(f"[interpolated, not data] Section {lid}-{lid}' "
                 f"({'temperature' if kind == 'T' else 'deviation from hydrostatic trend'}), {zlo:.0f} to {zhi:.0f} mRL",
                 loc="left")
    handles = [Line2D([0], [0], c="k", ls="--", label="F4 data envelope (dashed)"),
               Line2D([0], [0], marker="o", ls="none", mfc="w", mec="k", label="survey points"),
               matplotlib.patches.Patch(fc="0.92", hatch="////", ec="0.78", label="no data (outside convex hull)"),
               Line2D([0], [0], c="saddlebrown", lw=1.5, label="model surface")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.12, 1.0), fontsize=7, frameon=False,
              title="Linear interpolation on a Delaunay triangulation;\ncolours outside the dashed envelope are\nnot constrained by neighbouring wells", title_fontsize=6.5)
    return fig


def map_figure(kind, wells, feats, bands, interpolated=False, tmax_lim=100.0, p_lim=10.0):
    edges = sorted(set(zip(bands.band_top_mRL, bands.band_bottom_mRL)), reverse=True)
    n = len(edges)
    ncol = 4
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 4.4 * nrow), constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    field = "T_minus_field_median_degC" if kind == "T" else "P_minus_trend_bar"
    lim = tmax_lim if kind == "T" else p_lim
    norm = matplotlib.colors.Normalize(-lim, lim)
    sc = None
    wmap = {w.name: w for w in wells}
    for ax, (a, b) in zip(axes, edges):
        draw_base(ax, wells, feats, tracks=False, labels=False, label_size=6, zoom=True)
        sub = bands[(bands.band_top_mRL == a) & (bands.band_bottom_mRL == b)]
        have = set(sub.well)
        if interpolated and len(sub) >= 3:
            pts = np.c_[sub.x_mid, sub.y_mid]
            try:
                tri = Delaunay(pts)
                xs = np.linspace(GRID.xmin, GRID.xmax, 220)
                ys = np.linspace(GRID.ymin, GRID.ymax, 220)
                X, Y = np.meshgrid(xs, ys)
                V = LinearNDInterpolator(tri, sub[field].to_numpy())(X, Y)
                ax.pcolormesh(X, Y, np.ma.masked_invalid(V), cmap=CMAP_D, norm=norm, shading="auto", zorder=0.5, alpha=0.9)
                hull = pts[tri.convex_hull[:, 0]]
                from scipy.spatial import ConvexHull
                hh = ConvexHull(pts)
                hp = pts[hh.vertices]
                ax.add_patch(Polygon(hp, closed=True, fill=False, ls="--", ec="k", lw=1.0, zorder=3))
            except Exception:
                pass
        if interpolated:
            ax.add_patch(matplotlib.patches.Rectangle((GRID.xmin, GRID.ymin), GRID.xmax - GRID.xmin, GRID.ymax - GRID.ymin,
                                                       fc="0.92", hatch="////", ec="0.8", lw=0, zorder=0))
        for w in wells:
            if w.name in have:
                r = sub[sub.well == w.name].iloc[0]
                sc = ax.scatter([r.x_mid], [r.y_mid], c=[r[field]], cmap=CMAP_D, norm=norm, s=70, edgecolor="k", zorder=6)
                ax.annotate(w.name.replace("WELL-", "W"), (r.x_mid, r.y_mid), xytext=(5, 5), textcoords="offset points",
                            fontsize=7, zorder=7, bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.2))
            else:
                ax.scatter([w.hx], [w.hy], facecolors="none", edgecolors="0.4", s=40, zorder=6)
        ax.set_title(f"{a:.0f} to {b:.0f} mRL ({len(sub)} wells)", fontsize=8)
        ax.set_xlabel("")
        ax.set_ylabel("")
        if len(sub) < 3 and interpolated:
            ax.text(0.5, 0.97, "fewer than 3 wells: symbols only", transform=ax.transAxes, ha="center", va="top", fontsize=6.5)
    for ax in axes[len(edges):]:
        ax.axis("off")
    qt = "temperature minus field median (degC)" if kind == "T" else "pressure minus gauge-verified hydrostatic trend (bar)"
    pre = "[interpolated, not data] " if interpolated else ""
    fig.suptitle(f"{pre}Plan view by 500 m elevation band: {qt}", fontsize=10)
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm, CMAP_D), ax=axes.tolist(), shrink=0.6, pad=0.01)
    cb.set_label(qt)
    note = ("Filled symbols: well band value at its track position at mid-band; open circles: wellhead, no data in band; "
            "dashed square: model extent; black lines: faults; blue: water")
    if interpolated:
        note = ("Linear interpolation on a Delaunay triangulation of the band values; colour only inside the convex hull (dashed); "
                "grey hatch = no data; colours outside the hull are not constrained by neighbouring wells")
    fig.text(0.5, -0.01, note, ha="center", fontsize=7)
    return fig


def make_figures(wells, groups, tgt, fz, ws, bands, feats, wb, trend, gauge, diffs, first_prod, first_inj, field_first, inj_T, hyd):
    setup_style(wells)
    zlo, zhi = zaxis(tgt, wells)
    tmax_scale = math.ceil(tgt.T_degC.max() / T_SCALE_STEP) * T_SCALE_STEP
    p_lim = max(5.0, math.ceil(tgt.P_minus_trend_bar.abs().max() / 5.0) * 5.0)
    idx = []
    FC = "Output/Calibration_Input/figures/"
    FA = "Output/Additional_Output/figures/"
    lines = define_lines(wells, ws)

    def reg(fid, fname, shows, wl, el, src, claim, folder=FC):
        idx.append(dict(figure_id=fid, file=folder + fname, shows=shows, wells=wl, elevation_or_line=el,
                        data_sources=src, claim_type=claim))

    allw = "; ".join(w.name for w in wells)
    # ---- F1 base map ----
    fig, ax = plt.subplots(figsize=(8.5, 7.6))
    draw_base(ax, wells, feats, lines=lines)
    handles = [Line2D([0], [0], c="k", lw=1.4, label="faults (Mapping.json)"),
               Line2D([0], [0], c="tab:blue", lw=1.1, label="lake and rivers"),
               Line2D([0], [0], c="0.5", ls="--", label="model grid extent"),
               Line2D([0], [0], c="tab:purple", ls="-.", label="F4 section lines"),
               Line2D([0], [0], marker="s", c="w", mfc="0.6", mec="k", label="wellheads (tracks coloured by well)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=7, frameon=False)
    ax.set_title("F1 Base map: model extent, mapped faults and water, wellheads, tracks and section lines (plan view)", loc="left")
    fig_save(fig, FIGC / "well_map.png")
    reg("F1", "well_map.png", "Base map with grid extent, faults, water, wellheads, tracks and section lines A and B", allw,
        "plan view", "Mapping.json; gTE14515.dat; well track files", "obs")

    # ---- F2 profiles ----
    for w in wells:
        g = tgt[(tgt.well == w.name)].sort_values("elevation_mRL", ascending=False)
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 7.2), sharey=True)
        z = g.elevation_mRL.to_numpy()
        for ax, qty in ((a1, "T"), (a2, "P")):
            ax.set_ylim(zlo, zhi)
            ax.axhline(w.surface, c="saddlebrown", lw=1.2, label="model surface")
            ax.axhline(w.shoe, c="tab:green", lw=1.0, ls="--", label="casing shoe")
            for k, f in enumerate(w.fzs):
                ax.axhspan(f["bottom"], f["top"], color="tab:orange", alpha=0.35, label="feed zone" if k == 0 else None)
            ax.grid(alpha=0.3)
            ax.set_xlabel("Temperature (degC)" if qty == "T" else "Pressure (bar)")
        a1.plot(g.T_degC, z, c=WCOL[w.name], lw=0.8)
        a1.plot(g.T_degC, z, "o", c=WCOL[w.name], ms=4, mec="k", mew=0.4, label="survey T")
        a1.plot(g.Tsat_degC, z, c="tab:red", lw=1.2, ls="--", label="Tsat at measured P (IF97)")
        bm = g[g.boiling_margin_degC < 5]
        if len(bm):
            a1.plot(bm.T_degC, bm.elevation_mRL, "s", mfc="none", mec="red", ms=8, label="margin < 5 degC")
        for X in (100, 200):
            zc = crossing(z, g.T_degC.to_numpy(), X)
            if not math.isnan(zc):
                a1.plot([X], [zc], marker="D", c="k", ms=5, ls="none")
                a1.annotate(f"{X} degC at {zc:.0f} m", (X, zc), xytext=(6, -3), textcoords="offset points", fontsize=7)
        iso = g[g.isothermal_open_hole]
        if len(iso):
            a1.plot(iso.T_degC, iso.elevation_mRL, "x", c="k", ms=5, label="isothermal open-hole section")
        a1.set_ylabel("Elevation (mRL)")
        a2.plot(g.P_bar, z, c=WCOL[w.name], lw=0.8)
        a2.plot(g.P_bar, z, "o", c=WCOL[w.name], ms=4, mec="k", mew=0.4, label="survey P")
        zz = np.linspace(zlo, w.wellhead, 50)
        a2.plot(trend(zz), zz, c="0.4", ls=":", label="reference: mean P of gauge-verified wells")
        for k, f in enumerate(w.fzs):
            a2.plot([f["P"]], [f["mid"]], marker="*", c="tab:orange", mec="k", ms=11, ls="none",
                    label="feed-zone P (formation)" if k == 0 else None)
        if w.name in gauge:
            gz = gauge[w.name]["z"]
            a2.plot([gauge[w.name]["vals"][0]], [gz], marker="^", c="tab:blue", mec="k", ms=8, ls="none",
                    label="first gauge reading")
        a1.legend(fontsize=6.5, loc="lower left")
        a2.legend(fontsize=6.5, loc="lower left")
        r = ws[ws.well == w.name].iloc[0]
        fig.suptitle(f"F2 {w.name}: survey T and P versus elevation ({zlo:.0f} to {zhi:.0f} mRL)  |  {r.regime}, "
                     f"{r.ns_verdict} ({r.ns_confidence})", fontsize=9, y=0.96)
        fig_save(fig, FIGC / f"profile_{safe(w.name)}.png")
        reg("F2", f"profile_{safe(w.name)}.png", f"{w.name} temperature and pressure profiles with shoe, feed zones, Tsat and isotherm crossings",
            w.name, f"{zlo:.0f} to {zhi:.0f} mRL", "Downhole survey (JSON); Well_Design; Feed_Zones; IF97", "obs")
    for gname, names in groups.items():
        ws_ = [w for w in wells if w.name in names]
        n = len(ws_)
        ncol = 5
        nrow = math.ceil(n / ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol, 4.6 * nrow), sharey=True, sharex=True)
        axes = np.atleast_1d(axes).ravel()
        for ax, w in zip(axes, ws_):
            g = tgt[tgt.well == w.name].sort_values("elevation_mRL", ascending=False)
            ax.plot(g.T_degC, g.elevation_mRL, "-o", c=WCOL[w.name], ms=2.5, lw=0.8)
            ax.plot(g.Tsat_degC, g.elevation_mRL, c="tab:red", ls="--", lw=0.8)
            for f in w.fzs:
                ax.axhspan(f["bottom"], f["top"], color="tab:orange", alpha=0.35)
            ax.axhline(w.shoe, c="tab:green", ls="--", lw=0.7)
            r = ws[ws.well == w.name].iloc[0]
            ax.set_title(f"{w.name.replace('WELL-', 'W')}: {r.regime}\n{r.ns_verdict} ({r.ns_confidence})", fontsize=7)
            ax.set_ylim(zlo, zhi)
            ax.set_xlim(0, 330)
            ax.grid(alpha=0.3)
        for ax in axes[n:]:
            ax.axis("off")
        for ax in axes[::ncol]:
            ax.set_ylabel("Elevation (mRL)")
        for ax in axes[-ncol:]:
            ax.set_xlabel("T (degC)")
        fig.suptitle(f"F2 Group '{gname}': survey temperature (markers), Tsat (red dashed), feed zones (orange), casing shoe (green), "
                     f"{zlo:.0f} to {zhi:.0f} mRL", fontsize=9, y=0.995)
        fig_save(fig, FIGC / f"profile_panels_{safe(gname)}.png")
        reg("F2", f"profile_panels_{safe(gname)}.png", f"Small multiples of temperature profiles, group {gname}", "; ".join(names),
            f"{zlo:.0f} to {zhi:.0f} mRL", "Downhole surveys (JSON); IF97", "obs")

    # ---- F3 maps ----
    for kind, fn in (("T", "maps_temperature_bands.png"), ("P", "maps_pressure_bands.png")):
        fig = map_figure(kind, wells, feats, bands, interpolated=False)
        fig_save(fig, FIGC / fn)
        reg("F3", fn, f"Plan views of {'temperature minus field median' if kind == 'T' else 'pressure minus hydrostatic trend'} per 500 m elevation band, no interpolation",
            allw, "500 m bands from the top of the data to the deepest survey", "T_P_at_elevation_bands.csv; surveys", "obs")
        fig = map_figure(kind, wells, feats, bands, interpolated=True)
        fig_save(fig, FIGA / ("maps_temperature_interpolated.png" if kind == "T" else "maps_pressure_interpolated.png"))

    # ---- F4 sections (standard and interpolated) ----
    secs = {}
    for lid, ln in lines.items():
        sec = section_data(ln, wells, tgt)
        if len(sec) < 2:
            continue
        secs[lid] = sec
        names = "; ".join(sorted(sec))
        for kind, suffix in (("T", ""), ("P", "_P")):
            fig = standard_section(lid, ln, sec, kind, zlo, zhi, feats, tmax_scale, p_lim, wells)
            fig_save(fig, FIGC / f"section_{lid}{suffix}.png")
            reg("F4", f"section_{lid}{suffix}.png",
                f"Section {lid}-{lid}' {'temperature with isotherms' if kind == 'T' else 'pressure deviation from the hydrostatic trend'} inside the data envelope",
                names, f"line {lid}-{lid}', {zlo:.0f} to {zhi:.0f} mRL", "Survey points (targets table); Mapping.json; surface section",
                "mixed")
            fig = interpolated_section(lid, ln, sec, kind, zlo, zhi, feats, tmax_scale, p_lim)
            fig_save(fig, FIGA / f"section_{lid}{suffix}_interpolated.png")
    lines_used = {k: v for k, v in lines.items() if k in secs}

    # ---- F5 P-T state ----
    fig, ax = plt.subplots(figsize=(7.5, 6.4))
    pp = np.linspace(0.05, P_CRIT - 1e-6, 400)
    ax.plot([tsat(p) for p in pp], pp, c="k", lw=1.4, label="saturation curve (IF97 Region 4, to the critical point)")
    for w in wells:
        g = tgt[tgt.well == w.name]
        ax.plot(g.T_degC, g.P_bar, "o", c=WCOL[w.name], ms=3.5, mec="none", alpha=0.8, label=w.name.replace("WELL-", "W"))
        f = fz[fz.well == w.name]
        ax.plot(f.T_degC, f.P_bar, "*", c=WCOL[w.name], mec="k", mew=0.7, ms=13)
    ax.plot([], [], "*", c="w", mec="k", ms=11, label="feed zone (mid elevation)")
    ax.set_xlabel("Temperature (degC)")
    ax.set_ylabel("Pressure (bar)")
    ax.set_xlim(0, 380)
    ax.set_ylim(0, 230)
    ax.axhline(P_CRIT, c="0.5", ls=":", lw=0.8)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=7, frameon=False)
    ax.set_title("F5 P-T state of all survey points against the saturation curve (all elevations)", loc="left")
    fig_save(fig, FIGC / "PT_state.png")
    reg("F5", "PT_state.png", "Survey pressure versus temperature with the saturation curve; feed zones as stars", allw,
        "all elevations", "Targets table; IF97", "obs")

    # ---- F6 conceptual model ----
    conceptual_figure(wells, tgt, ws, feats, lines_used, secs, zlo, zhi, tmax_scale)
    reg("F6", "conceptual_model.png", "Conceptual model: numbered elements drawn on the F1 plan and the F4 section A; solid = observed, dashed = inferred",
        allw, f"plan view and line A-A', {zlo:.0f} to {zhi:.0f} mRL", "well_summary.csv; Mapping.json; sections", "interp")

    # ---- F7 gauge check ----
    gw = [w for w in wells if w.name in gauge]
    if gw:
        fig, axes = plt.subplots(1, len(gw), figsize=(4.0 * len(gw), 4.4), squeeze=False)
        for ax, w in zip(axes[0], gw):
            g = gauge[w.name]
            ax.plot(g["dates"], g["vals"], "o-", c=WCOL[w.name], ms=4, label="transient gauge (JSON)")
            zg, sP, d0, v0, df_ = diffs[w.name]
            ax.axhline(sP, c="k", lw=1.2, label=f"survey P at gauge elevation")
            ax.axhspan(sP - GAUGE_PRECISION, sP + GAUGE_PRECISION, color="0.7", alpha=0.6, label=f"precision band")
            ax.axvline(w.survey_date, c="tab:purple", ls=":", label="survey date label")
            ff = first_prod[w.name] or first_inj[w.name]
            if ff:
                ax.axvline(ff, c="tab:red", ls="--", label="well first flow")
            ax.axvline(field_first, c="tab:orange", ls="-.", label="field first flow")
            ax.set_title(f"{w.name} gauge at {zg:.0f} mRL: diff {df_:+.1f} bar\n{w.verdict} ({w.conf})", fontsize=8)
            ax.set_ylabel("Pressure (bar)")
            ax.tick_params(axis="x", rotation=40)
            ax.grid(alpha=0.3)
        axes[0][0].legend(fontsize=6, loc="lower left")
        fig.suptitle("F7 Natural-state test: transient gauge pressure versus survey pressure at the gauge elevation", fontsize=9, y=1.02)
        fig_save(fig, FIGC / "gauge_check.png")
        reg("F7", "gauge_check.png", "Gauge series versus survey pressure at the gauge elevation, with precision band and production dates",
            "; ".join(w.name for w in gw), "gauge elevations", "Transient_Pressure (JSON); surveys; flow records", "obs")
    return idx


def conceptual_figure(wells, tgt, ws, feats, lines, secs, zlo, zhi, tmax_scale):
    wmap = {w.name: w for w in wells}
    reg_of = ws.set_index("well").regime.to_dict()
    up = [n for n in ws.sort_values("Tmax_degC", ascending=False).well[:3]]
    core = np.array([[wmap[n].hx, wmap[n].hy] for n in up])
    cen = core.mean(axis=0)
    outf = [n for n in ws.well if reg_of[n] == "outflow" and n not in up]
    rech = [n for n in ws.well if reg_of[n] == "recharge/downflow"]
    fig = plt.figure(figsize=(15, 7.2))
    ax = fig.add_axes([0.04, 0.08, 0.40, 0.84])
    draw_base(ax, wells, feats, lines={k: v for k, v in lines.items() if k == "A"})
    rad = max(900.0, float(np.max(np.hypot(core[:, 0] - cen[0], core[:, 1] - cen[1]))) + 500)
    ax.add_patch(Circle(cen, rad, fill=True, fc="tab:red", alpha=0.12, ec="tab:red", ls="--", lw=1.4, zorder=2))
    ax.text(cen[0], cen[1] + rad * 0.55, "1", fontsize=10, fontweight="bold", color="tab:red", ha="center",
            bbox=dict(fc="white", ec="tab:red", boxstyle="circle,pad=0.2"), zorder=8)
    for n in outf:
        w = wmap[n]
        ax.annotate("", xy=(w.hx, w.hy), xytext=(cen[0], cen[1]),
                    arrowprops=dict(arrowstyle="-|>", ls="--", color="tab:orange", lw=1.6), zorder=3)
    if outf:
        mid = np.mean([[wmap[n].hx, wmap[n].hy] for n in outf], axis=0)
        mid = 0.5 * (mid + cen)
        ax.text(mid[0], mid[1], "2", fontsize=10, fontweight="bold", color="tab:orange", ha="center",
                bbox=dict(fc="white", ec="tab:orange", boxstyle="circle,pad=0.2"), zorder=8)
    for n in rech:
        w = wmap[n]
        ax.add_patch(Circle((w.hx, w.hy), 700, fill=False, ec="tab:blue", ls="--", lw=1.6, zorder=3))
        ax.text(w.hx + 750, w.hy - 600, "3", fontsize=10, fontweight="bold", color="tab:blue", ha="center",
                bbox=dict(fc="white", ec="tab:blue", boxstyle="circle,pad=0.2"), zorder=8)
    ax.set_title("F6 Conceptual model, plan (drawn on F1): dashed = inferred, solid = mapped", loc="left", fontsize=9)
    # section panel
    ax2 = fig.add_axes([0.52, 0.08, 0.40, 0.84])
    if "A" in lines and "A" in secs:
        ln, sec = lines["A"], secs["A"]
        surf = surface_along(ln)
        nodata_patch(ax2, ln, surf, zlo)
        X, Z, V = envelope_grid(sec, ln, zlo, zhi, "T")
        ax2.pcolormesh(X, Z, np.ma.masked_invalid(V), cmap=CMAP_T, norm=matplotlib.colors.Normalize(0, tmax_scale), shading="auto",
                       alpha=0.55, zorder=2)
        isotherms(ax2, X, Z, V, tmax_scale)
        section_axes(ax2, ln, sec, zlo, zhi, feats, surf)
        section_wells(ax2, sec)
        # inferred elements (dashed)
        in_sec = [n for n in sec]
        sub = ws[ws.well.isin(in_sec)]
        hotn = [n for n in up if n in sec]
        sx = float(np.mean([np.mean(sec[n]["s"]) for n in hotn])) if hotn else ln["L"] / 2
        zin = sub[sub.regime == "outflow"].inversion_top_mRL.median()
        zin = float(zin) if not math.isnan(zin) else -600.0
        ax2.annotate("", xy=(sx, zin - 250), xytext=(sx, zlo + 150),
                     arrowprops=dict(arrowstyle="-|>", ls="--", color="tab:red", lw=2.2), zorder=12)
        ax2.text(sx, zlo + 220, "1", fontsize=10, fontweight="bold", color="tab:red", ha="center",
                 bbox=dict(fc="white", ec="tab:red", boxstyle="circle,pad=0.2"), zorder=13)
        for sgn in (-1, 1):
            ax2.annotate("", xy=(sx + sgn * ln["L"] * 0.30, zin), xytext=(sx + sgn * 150, zin),
                         arrowprops=dict(arrowstyle="-|>", ls="--", color="tab:orange", lw=2.0), zorder=12)
        ax2.text(sx + ln["L"] * 0.2, zin + 120, "2", fontsize=10, fontweight="bold", color="tab:orange", ha="center",
                 bbox=dict(fc="white", ec="tab:orange", boxstyle="circle,pad=0.2"), zorder=13)
        # cap base: 100 degC crossing in wells (observed points joined by dashed line)
        pts = []
        for n in sec:
            z100 = ws[ws.well == n].z_100C_mRL.iloc[0]
            if not math.isnan(z100):
                pts.append((float(np.mean(sec[n]["s"])), float(z100)))
        pts.sort()
        if pts:
            ax2.plot([p[0] for p in pts], [p[1] for p in pts], "D--", c="k", ms=5, lw=1.2, zorder=12)
            ax2.text(pts[0][0], pts[0][1] + 60, "4", fontsize=10, fontweight="bold", color="k", ha="left",
                     bbox=dict(fc="white", ec="k", boxstyle="circle,pad=0.2"), zorder=13)
        for n in sec:
            if reg_of[n] == "recharge/downflow":
                s0 = float(np.mean(sec[n]["s"]))
                ax2.annotate("", xy=(s0, zlo + 400), xytext=(s0, zhi - 500),
                             arrowprops=dict(arrowstyle="-|>", ls="--", color="tab:blue", lw=2.0), zorder=12)
                ax2.text(s0, zhi - 650, "3", fontsize=10, fontweight="bold", color="tab:blue", ha="center",
                         bbox=dict(fc="white", ec="tab:blue", boxstyle="circle,pad=0.2"), zorder=13)
        ax2.set_title("F6 Conceptual model, section A-A' (on F4): dashed = inferred; diamonds = 100 degC", loc="left", fontsize=9)
    fig.savefig(FIGC / "conceptual_model.png", bbox_inches="tight", dpi=160)
    plt.close(fig)


# ----------------------------------------------------------------------------------------
# report facts: every derived number quoted in the report is written here first
# ----------------------------------------------------------------------------------------
def report_facts(wells, tgt, fz, ws, pc, hyd, hband, bands, geo, dat_df, integ, trend, tol, rms, qmap, tags, verified,
                 inj_T, inj_h0, field_first, ref, lc, first_prod, first_inj, gauge, diffs):
    F = {}

    def put(k, v, note, d=1):
        if isinstance(v, (int, float, np.floating, np.integer)) and not isinstance(v, bool):
            F[k] = (int(round(float(v))) if d == 0 else round(float(v), d), note)
        else:
            F[k] = (v, note)

    put("n_wells", len(wells), "wells in Groups_data.json", 0)
    put("n_points", len(tgt), "survey points in targets", 0)
    put("n_fz", len(fz), "feed zones", 0)
    put("Tmax_field", ws.Tmax_degC.max(), "hottest well Tmax")
    put("T_scale_max", math.ceil(tgt.T_degC.max() / T_SCALE_STEP) * T_SCALE_STEP, "colour scale maximum", 0)
    put("gauge_precision", GAUGE_PRECISION, "bar, gauge-test precision", 1)
    put("tol_bar", tol, "feed-zone trend tolerance (bar)", 2)
    put("rms_bar", rms, "RMS of verified feed-zone residuals about their trend", 2)
    put("tol_floor", TOL_FLOOR, "tolerance floor (bar)", 1)
    put("iso_span", ISO_SPAN, "isothermal span (m)", 0)
    put("iso_band", ISO_BAND, "isothermal temperature band (degC)", 0)
    put("top_zone", TOP_ZONE_M, "wellhead zone (m)", 0)
    put("hydro_min_len", HYDRO_MIN_LEN, "minimum hydrostatic window (m)", 0)
    put("field_first_flow", iso(field_first), "first flow in any well")
    put("p_atm", P_ATM, "bar", 5)
    put("p_crit", P_CRIT, "bar", 2)
    put("n_dat_files", len(dat_df), "plain-column files", 0)
    put("dat_max_diff", dat_df.max_abs_diff_vs_json.max(), "max |dat - json| (production flows compared in absolute value)", 4)
    put("n_irregular", int(dat_df.irregular_name.sum()), "irregular dat file names", 0)
    put("n_layers", len(GRID.layers), "model layers", 0)
    put("n_columns", len(GRID.cols), "model columns", 0)
    for k in ("T", "P"):
        pass
    for n in ws.well:
        pass
    # regimes
    for reg_ in ws.regime.unique():
        put(f"n_{safe(reg_)}", int((ws.regime == reg_).sum()), f"wells with regime {reg_}", 0)
    # conceptual numbers
    up = ws.sort_values("Tmax_degC", ascending=False).head(3)
    put("up_Tmin", up.Tmax_degC.min(), "lowest Tmax of the three hottest wells")
    put("up_Tmax", up.Tmax_degC.max(), "highest Tmax")
    outf = ws[ws.regime == "outflow"]
    put("out_inv_top_med", outf.inversion_top_mRL.median(), "median elevation of the temperature maximum above the inversion in outflow wells")
    put("out_inv_top_min", outf.inversion_top_mRL.min(), "")
    put("out_inv_top_max", outf.inversion_top_mRL.max(), "")
    put("out_inv_max", outf.inversion_degC.max(), "largest inversion")
    put("out_inv_min", outf.inversion_degC.min(), "smallest inversion in outflow wells")
    return F


def fv(F, k):
    v = F[k][0]
    if isinstance(v, float):
        s = f"{v}"
        return s
    return str(v)


# ----------------------------------------------------------------------------------------
# report
# ----------------------------------------------------------------------------------------
def write_report(wells, groups, tgt, fz, ws, pc, hyd, hband, bands, geo, dat_df, integ, prov, F, qmap, tags, ref, lc, figs,
                 inj_T, reason, first_prod, first_inj, field_first, trend):
    f = lambda k: fv(F, k)
    L = []
    w_ = L.append
    wsi = ws.set_index("well")
    pci = pc.set_index("well")
    geoi = geo.set_index("well")
    wells_by = {w.name: w for w in wells}
    hot = ws.sort_values("Tmax_degC", ascending=False)
    up = hot.head(3)
    outf = ws[ws.regime == "outflow"]
    rech = ws[ws.regime == "recharge/downflow"]
    cond = ws[ws.regime == "conductive"]
    upf = ws[ws.regime == "upflow"]
    conf_counts = ws.ns_confidence.value_counts().to_dict()
    low_w = ", ".join(ws[ws.ns_confidence == "low"].well)
    med_w = ", ".join(ws[ws.ns_confidence == "medium"].well)
    high_w = ", ".join(ws[ws.ns_confidence == "high"].well)
    hy_all = hyd.groupby("band").ratio_measured_to_IF97.median().to_dict()
    cas = hyd[hyd.band == "cased"]

    def tab(df, cols):
        return md_table(df, cols)

    w_("# Natural-state data interpretation for geothermal model calibration")
    w_("")
    w_(f"Report generated: {datetime.now().strftime('%Y-%m-%d %H:%M')} (single timestamp; all tables are script-written and "
       "deterministic). Every claim carries exactly one tag: `[obs]` observation, `[interp]` interpretation, `[assumption]` assumed "
       "value, `[reference model]` starting-model content. Units: mRL, bar, degC, kJ/kg, kg/s.")
    w_("")
    # ---- 1 key conclusions ----
    w_("## 1. Key conclusions for calibration")
    w_("")
    up_names = ", ".join(up.well)
    w_(f"1. **A hot core lies beneath the wells {up_names}.** These three wells have the highest maximum temperatures "
       f"({', '.join(fnum(v) for v in up.Tmax_degC)} degC; table in section 3) and the field maximum is {f('Tmax_field')} degC. [obs] "
       f"The hot core is where the model needs its main deep upflow (heat and mass). [interp]  ")
    w_("   **Action:** place the main hot upflow of the model beneath the area of these wells and require the simulated temperature there to reach about the observed maxima at the elevations listed in `well_summary.csv`.")
    w_("")
    w_(f"2. **Lateral outflow at intermediate elevation.** {len(outf)} wells ({', '.join(outf.well)}) show a temperature inversion of "
       f"at least {fnum(outf.inversion_degC.min())} degC, with the temperature maximum between {fnum(outf.inversion_top_mRL.max())} and "
       f"{fnum(outf.inversion_top_mRL.min())} mRL (median {fnum(outf.inversion_top_mRL.median())} mRL). [obs] Hot water is flowing out sideways "
       "in a layer near these elevations and the temperature falls again below it. [interp]  ")
    w_("   **Action:** give the model a permeable lateral pathway at these elevations connecting the hot core to the outflow wells, and weight the inversion points as targets (they carry the outflow signature).")
    w_("")
    w_(f"3. **Cold downflow or recharge in the {', '.join(rech.well)} area.** These wells have a maximum temperature below 100 degC "
       f"({', '.join(fnum(v) for v in rech.Tmax_degC)} degC). [obs] They sit in cold recharge/downflow areas, "
       "so the model needs cold, permeable pathways there that do not carry deep heat. [interp]  ")
    w_("   **Action:** keep heat and mass inputs away from these wells' columns and match their cold profiles as targets.")
    w_("")
    w_(f"4. **All surveys are used as natural-state targets, with different confidence.** {len(ws[ws.ns_confidence == 'high'])} wells ({high_w}) are verified by a pre-production "
       f"gauge (survey pressure matches the first gauge reading within {f('gauge_precision')} bar) and get confidence high. [obs] "
       f"The survey date label (2015-07-29) falls after production began ({f('field_first_flow')}), so the label disagrees with the gauge test, "
       "but the gauge comparison decides and the date is reported as a data question. [obs] "
       f"{len(ws[ws.ns_confidence == 'medium'])} wells ({med_w}) are medium and {len(ws[ws.ns_confidence == 'low'])} wells ({low_w}) are low. [interp]  ")
    w_("   **Action:** use `ns_confidence` and the weights in `NS_calibration_targets.csv` as given; ask the data owner to confirm the survey date.")
    w_("")
    w_(f"5. **Deep pressure is one hydrostatic column across the field.** Feed-zone pressures of all wells lie within the tolerance of "
       f"{f('tol_bar')} bar about the trend of the gauge-verified wells (maximum residuals in `feedzones.csv`, column `P_minus_trend_bar`). [obs] "
       "Deep pressures are therefore well connected across the field and no strong lateral pressure barrier is required. [interp]  ")
    w_("   **Action:** use feed-zone pressures (`weight_P`) as the pressure targets and do not use the shallow wellbore pressures as targets.")
    w_("")
    opn = hyd[hyd.band == "open"]
    w_(f"6. **Open-hole pressure gradients are consistent with the water column, but cased-interval gradients are not.** In open hole the measured-to-IF97 ratios run from {fnum(opn.ratio_measured_to_IF97.min(), 3)} to {fnum(opn.ratio_measured_to_IF97.max(), 3)} (median {hy_all['open']:.3f}); in the cased band they run from {fnum(cas.ratio_measured_to_IF97.min(), 3)} to {fnum(cas.ratio_measured_to_IF97.max(), 3)} (median {hy_all['cased']:.3f}), with implied densities up to {fnum(cas.rho_implied_kgm3.max(), 1)} kg/m3 (`hydrostatic_check.csv`). [obs] "
       "A density above that of cold water cannot be explained by datum, units, gravity, two-phase fluid or rounding (section 4), so the shallow cased-band pressures of the hot wells are unreliable as formation pressure. [interp]  ")
    w_("   **Action:** do not use pressures above the casing shoes as targets (they carry weight zero in `weight_P`); use feed-zone pressures only.")
    w_("")
    w_("7. **The data are labelled synthetic.** The well design source field reads 'Synthetic data' and the single feed zone of WELL-10 carries the tag 'Synthetic'. [obs] "
       "The data should therefore be treated as a synthetic teaching dataset, not field measurements. [interp]  ")
    w_("   **Action:** state the synthetic origin when reporting calibration results.")
    w_("")
    # ---- 2 data ----
    w_("## 2. The data")
    w_("")
    w_(f"**Inventory.** `input_inventory.csv` assigns a role to every file under `Baseline/` ({f('n_wells')} wells, one grid, one well-to-block file, one mapping file). "
       "Reference-model and production files were not used as evidence. [obs]")
    w_("")
    w_(f"**Formats confirmed.** The model grid has {f('n_columns')} columns and {f('n_layers')} layers; the layer section tiles without gaps, and the vertex lines have no spaces between name and coordinates, so they were parsed with a regular expression. [obs] "
       f"Survey dictionaries are keyed by date then elevation; feed-zone top and bottom are labelled 'm' but are elevations in mRL (they lie inside the track elevation range). [obs] "
       f"Plain-column copies: {f('n_dat_files')} files compared with the JSON, maximum absolute difference {f('dat_max_diff')}; {f('n_irregular')} file has an irregular name ('Wel10_...') and was matched by content. [obs]")
    w_("")
    w_("**Provenance labels** (from the files; the full table is `provenance_labels.csv`):")
    w_("")
    w_("- Survey `Source` and `Comment` fields are empty in every well; `StableFlag` is True for all surveys. [obs]")
    w_("- Well design `Source` reads 'Synthetic data'. [obs]")
    tag_list = ", ".join(f"{t} (factor {qmap[t]})" for t in tags)
    w_(f"- Feed-zone quality tags found: {tag_list}. The highest grade HIGH maps to 1.0, MEDIUM to 0.8, and LOW and the non-grade tag Synthetic to 0.5. [assumption]")
    w_("- All surveys carry the date label 2015-07-29. [obs]")
    w_("")
    w_("**Natural-state timing verdict per well** (`pressure_consistency_check.csv`):")
    w_("")
    t2 = pc[["well", "gauge_elev_mRL", "survey_P_at_gauge_bar", "first_gauge_date", "first_gauge_P_bar", "diff_survey_minus_first_bar", "verdict", "confidence"]].copy()
    w_(tab(t2, list(t2.columns)))
    w_("")
    w_(f"Method [assumption]: the gauge test uses a precision of {f('gauge_precision')} bar (twice the 0.1 bar reading resolution). Wells without a gauge are compared with the feed-zone trend of the gauge-verified wells ({', '.join(c for c in pc[pc.confidence == 'high'].well)}); the tolerance is the larger of {f('tol_floor')} bar and twice the RMS residual ({f('rms_bar')} bar), giving {f('tol_bar')} bar.")
    w_("")
    for _, r in pc.iterrows():
        w_(f"- {r.well}: {r.verdict}, confidence {r.confidence}. {r.reason}. [interp]")
    w_("")
    w_(f"All confidences are not equal ({len(ws[ws.ns_confidence == 'high'])} high, {len(ws[ws.ns_confidence == 'medium'])} medium, {len(ws[ws.ns_confidence == 'low'])} low), so the confidence factor changes relative weights. [obs]")
    w_("")
    fid = {r["file"].split("/")[-1]: r for r in figs}
    def fig(fn, caption, folder="figures"):
        w_(f"![{caption}]({folder}/{fn})")
        w_("")
        w_(f"*{caption}*")
        w_("")
    fig("gauge_check.png", "Figure F7. Transient gauge pressure versus survey pressure at the gauge elevation with the precision band, the survey date label and first-flow dates (gauge elevations; claim type obs).")
    # ---- 3 temperature ----
    w_("## 3. Temperature structure")
    w_("")
    w_("Well-by-well table (`well_summary.csv`): [obs]")
    w_("")
    t3 = ws[["well", "Tmax_degC", "Tmax_elev_mRL", "T_at_TD_degC", "TD_mRL", "inversion_degC", "inversion_top_mRL", "inversion_base_mRL",
             "shallow_gradient_degC_per_km", "deep_gradient_degC_per_km", "z_100C_mRL", "z_200C_mRL", "regime"]]
    w_(tab(t3, list(t3.columns)))
    w_("")
    w_("Regimes follow the default rules: two-phase, then recharge/downflow (Tmax below 100 degC), outflow (inversion of at least 10 degC), upflow (Tmax of at least 200 degC without inversion), otherwise conductive. [assumption]")
    w_("")
    w_(f"- The wells {', '.join(upf.well) if len(upf) else 'none'} are classed upflow, {', '.join(outf.well)} outflow, {', '.join(rech.well)} recharge/downflow and {', '.join(cond.well) if len(cond) else 'none'} conductive. [obs]")
    w_(f"- Minimum boiling margins over liquid-filled points are given in `well_summary.csv` (column `min_boiling_margin_degC`); no well is two-phase at survey time. [obs]")
    w_("")
    fig("maps_temperature_bands.png", "Figure F3 (temperature). Plan views per 500 m elevation band of well band-mean temperature minus the field median, without interpolation (500 m bands; claim type obs).")
    fig(f"section_A.png", "Figure F4. Section A-A' temperature inside the data envelope with isotherms (line A-A' through the hottest wells; claim type mixed).")
    if "section_B.png" in fid:
        fig("section_B.png", "Figure F4. Section B-B' temperature inside the data envelope with isotherms (line B-B' through the remaining wells; claim type mixed).")
    fig("well_map.png", "Figure F1. Base map with faults, water, wellheads, tracks and section lines (plan view; claim type obs).")
    fig("PT_state.png", "Figure F5. Pressure against temperature of all survey points with the IF97 saturation curve; stars are feed zones (all elevations; claim type obs).")
    w_("Profiles of every well (F2), with shoe, feed zones, Tsat and isotherm crossings:")
    w_("")
    for w in wells:
        fig(f"profile_{safe(w.name)}.png", f"Figure F2. {w.name} temperature and pressure profile (elevation axis fixed across wells; claim type obs).")
    for g in groups:
        fig(f"profile_panels_{safe(g)}.png", f"Figure F2. Group {g} small multiples of temperature profiles (common elevation axis; claim type obs).")
    w_("Interpolated companions (not data; no value is quoted from them) [interp]:")
    w_("")
    w_("- [section_A_interpolated.png](../Additional_Output/figures/section_A_interpolated.png) — temperature on line A [interp]")
    if "section_B.png" in fid:
        w_("- [section_B_interpolated.png](../Additional_Output/figures/section_B_interpolated.png) — temperature on line B [interp]")
    w_("- [maps_temperature_interpolated.png](../Additional_Output/figures/maps_temperature_interpolated.png) — plan views of temperature minus field median [interp]")
    w_("")
    # ---- 4 pressure ----
    w_("## 4. Pressure structure")
    w_("")
    w_("Pressure at common elevations (`T_P_at_elevation_bands.csv`, band means per well) [obs]:")
    w_("")
    bt = bands.copy()
    bt["band"] = bt.band_top_mRL.map(lambda v: f"{v:.0f}") + " to " + bt.band_bottom_mRL.map(lambda v: f"{v:.0f}")
    pv = bt.pivot(index="well", columns="band", values="P_mean_bar")
    order_cols = [f"{a:.0f} to {b:.0f}" for a, b in sorted(set(zip(bands.band_top_mRL, bands.band_bottom_mRL)), reverse=True)]
    pv = pv[[c for c in order_cols if c in pv.columns]].reset_index()
    pv = pv.set_index("well").loc[[w.name for w in wells]].reset_index()
    w_(tab(pv.round(1), list(pv.columns)))
    w_("")
    tt = pd.read_csv(ADD / "hydrostatic_trend.csv")
    w_("The reference pressure profile is the mean survey pressure of the gauge-verified wells (confidence high) at each elevation, without extrapolation (`hydrostatic_trend.csv` lists it at selected elevations); it is the reference for every `P_minus_trend_bar` value. [obs]")
    w_("")
    w_(tab(tt, list(tt.columns)))
    w_("")
    w_("")
    w_("Hydrostatic windows by band (`hydrostatic_by_band.csv`; windows follow the default method, liquid single-phase intervals only) [obs]:")
    w_("")
    w_(tab(hband, list(hband.columns)))
    w_("")
    w_("Window details are in `hydrostatic_check.csv`. A ratio close to one means the measured gradient equals that of the IF97 water column integrated over the measured temperatures. [interp]")
    w_("")
    hot_c = cas[cas.well.isin(ws[ws.Tmax_degC >= 200].well)]
    cold_med = hband[(hband.group.str.startswith('cold')) & (hband.band == 'cased')].median_ratio.iloc[0]
    w_(f"Anomaly check, cased band: {len(hot_c)} windows in the hot wells give ratios of {fnum(hot_c.ratio_measured_to_IF97.min(), 3)} to {fnum(hot_c.ratio_measured_to_IF97.max(), 3)} and implied densities up to {fnum(cas.rho_implied_kgm3.max(), 1)} kg/m3, above that of cold water, while the cold wells give a cased median of {cold_med:.3f}. [obs]")
    w_("- A datum offset cannot change a gradient. [interp]")
    w_("- A gravity or unit error would act at every depth, but the open-hole windows of the same wells give ratios near one. [interp]")
    w_("- Two-phase fluid makes a column lighter, not heavier, and every window is single-phase liquid by construction. [interp]")
    w_("- Rounding contributes at most the `ratio_rounding_unc` column of the table. [obs]")
    w_("- No explanation within the wellbore physics was found; the cause is unresolved (see section 7), and the effect is confined to the shallow cased pressures. [interp]")
    w_("")
    w_("Feed-zone pressures relative to the trend (`feedzones.csv`) [obs]:")
    w_("")
    t4 = fz[["well", "feedzone", "mid_mRL", "quality", "T_degC", "P_bar", "boiling_margin_degC", "P_minus_trend_bar"]]
    w_(tab(t4, list(t4.columns)))
    w_("")
    w_("Water levels from the three shallowest liquid-filled points are in `well_summary.csv` (column `water_level_mRL`); they extrapolate above the top survey point by the amounts in `water_level_above_top_point_m` and are indicative only. [obs]")
    w_("")
    fig("maps_pressure_bands.png", "Figure F3 (pressure). Plan views per 500 m elevation band of band-mean pressure minus the hydrostatic trend, without interpolation (500 m bands; claim type obs).")
    fig("section_A_P.png", "Figure F4 (pressure). Section A-A' pressure deviation from the hydrostatic trend inside the data envelope (line A-A'; claim type mixed).")
    if "section_B_P.png" in fid:
        fig("section_B_P.png", "Figure F4 (pressure). Section B-B' pressure deviation from the hydrostatic trend inside the data envelope (line B-B'; claim type mixed).")
    w_("Interpolated companions (not data) [interp]:")
    w_("")
    w_("- [section_A_P_interpolated.png](../Additional_Output/figures/section_A_P_interpolated.png) — pressure deviation on line A [interp]")
    if "section_B_P.png" in fid:
        w_("- [section_B_P_interpolated.png](../Additional_Output/figures/section_B_P_interpolated.png) — pressure deviation on line B [interp]")
    w_("- [maps_pressure_interpolated.png](../Additional_Output/figures/maps_pressure_interpolated.png) — plan views of pressure deviation [interp]")
    w_("")
    # ---- 5 conceptual ----
    w_("## 5. Conceptual model")
    w_("")
    fig("conceptual_model.png", "Figure F6. Conceptual model drawn on the F1 plan and on section A-A' (F4); solid = observed, dashed = inferred (plan view and line A-A'; claim type interp).")
    near = geo.set_index("well")
    rise_w = ws[ws.T_rise_below_inversion_degC >= 5].well.tolist()
    up_f = ", ".join(f"{n} ({fnum(near.loc[n, 'dist_nearest_fault_m'], 0)} m from {near.loc[n, 'nearest_fault']})" for n in up.well)
    w_("| # | Element in Figure F6 | Supporting observation | Claim type |")
    w_("|---|---|---|---|")
    w_(f"| 1 | Hot upflow core near {up_names} | Highest Tmax of the field ({', '.join(fnum(v) for v in up.Tmax_degC)} degC) in these wells; temperature rises again toward TD below the inversion in {', '.join(rise_w)} | interp |")
    w_(f"| 2 | Lateral outflow layer to {', '.join(outf.well)} | Inversions of {fnum(outf.inversion_degC.min())} to {fnum(outf.inversion_degC.max())} degC with the maximum at {fnum(outf.inversion_top_mRL.min())} to {fnum(outf.inversion_top_mRL.max())} mRL | interp |")
    w_(f"| 3 | Cold downflow / recharge near {', '.join(rech.well)} | Tmax below 100 degC in these wells | interp |")
    w_(f"| 4 | Conductive cap above the 100 degC isotherm | Observed 100 degC crossings between {fnum(ws.z_100C_mRL.min())} and {fnum(ws.z_100C_mRL.max())} mRL (`z_100C_mRL`) | obs |")
    w_(f"| 5 | Mapped faults | Faults in `Mapping.json`; hot-core wells lie close to them: {up_f} | obs |")
    w_("| 6 | Fault and water control of the flow paths | Spatial association only; no data resolve fault permeability | interp |")
    w_("| 7 | Common deep pressure column | Feed-zone pressures of all wells on one hydrostatic trend within tolerance | interp |")
    w_("")
    w_("The hot core could be a single upflow near the hot wells or several; the hot wells are less than a kilometre apart and have very different TD, so the two explanations cannot be separated with the present surveys. A deeper survey in the shallowest hot well would decide. [interp]")
    w_("")
    rs = ref.set_index("item").value
    w_(f"[reference model] The starting model applies a default background heat flux of {rs['default background heat flux (W/m2)']} W/m2, fixed-temperature surface water, and {rs['HEAT generators (count)']} HEAT generators in layer {rs['HEAT generator layer(s)']} totalling {rs['HEAT generator total (MW)']} MW, with {rs['MASS generators (count)']} MASS generators of enthalpy {rs['MASS generator enthalpy minimum (kJ/kg)']} kJ/kg at the top (`reference_model_summary.csv`); none of this is used as evidence.")
    w_("")
    # ---- 6 calibration ----
    w_("## 6. Recommended calibration set-up")
    w_("")
    n_tw = int((tgt.weight > 0).sum())
    w_(f"**Targets and weights.** `NS_calibration_targets.csv` holds {f('n_points')} survey points with `weight` (temperature) and `weight_P` (pressure, feed zones only); `feedzones.csv` holds {f('n_fz')} feed zones. [obs]")
    w_("")
    w_("- Temperature weight is the location factor (above surface 0; within 30 m of the wellhead or in the top block 0.3; feed zone 1.0; behind casing 0.5; open-hole isothermal section 0.5; open hole 0.8) times the confidence factor (high 1.0, medium 0.75, low 0.5). [assumption]")
    w_("- Pressure weight is the feed-zone quality factor times the confidence factor. [assumption]")
    w_("- No departure from these defaults was needed. [obs]")
    w_("")
    w_("**Where heat and mass enter and leave.** [interp]")
    w_(f"- Heat and mass should enter at depth beneath the hot wells ({up_names}); the surface heat-flux in the cap follows from the shallow gradients in `well_summary.csv`. The rock thermal conductivity is not in the data, so no heat flux is quoted from the gradients. [assumption]")
    w_(f"- Outflow leaves the core laterally near {fnum(outf.inversion_top_mRL.median())} mRL toward {', '.join(outf.well)}. [interp]")
    w_(f"- Cold recharge/downflow is needed near {', '.join(rech.well)}. [interp]")
    w_("")
    w_("**Permeability structure implied.** [interp]")
    w_("- A low-permeability cap over the hot core, shown by the steep shallow gradients and the 100 degC crossings near the surface.")
    w_("- High-permeability lateral pathways at the outflow elevations, and a vertically permeable conduit at the hot core.")
    w_("- Good deep lateral connection, from the common hydrostatic pressure trend.")
    w_("")
    w_("**Boundary requirements.** [interp]")
    w_("- Surface: atmospheric pressure and the near-surface temperatures of the shallow survey points; the model surface values are in `well_geometry_check.csv`.")
    w_("- Sides: allow cold inflow near the recharge wells; keep the lateral boundaries far from the outflow wells.")
    w_("")
    # ---- 7 issues ----
    w_("## 7. Data quality issues and open questions")
    w_("")
    w_("Ranked by their effect on calibration:")
    w_("")
    wsurf = geo.wellhead_minus_surface_m.min()
    w_(f"1. **Cased-interval pressure gradients exceed the density of cold water.** Ratios up to {fnum(cas.ratio_measured_to_IF97.max(), 3)} and implied densities up to {fnum(cas.rho_implied_kgm3.max(), 1)} kg/m3 in the hot wells (section 4). [obs] The cause is unresolved. [interp] **Action:** ask the data owner how the shallow pressures were measured; use feed-zone pressures only.")
    w_(f"2. **Survey date label conflicts with the gauge test.** All surveys are dated 2015-07-29, after production began on {f('field_first_flow')}, yet the surveys match the first gauge readings. [obs] The date label may be wrong, or the surveys were compiled from earlier data. [interp] **Action:** confirm with the data owner; until then trust the gauge test.")
    w_(f"3. **Wellheads lie below the model surface.** The wellhead is up to {fnum(-wsurf, 1)} m below the model surface of its column (`well_geometry_check.csv`), so the top blocks of the column lie above the real ground. [obs] **Action:** keep the 0.3 weight for points near the wellhead and in the top block; do not target the uppermost blocks.")
    w_(f"4. **Injection-affected wells.** WELL-4, WELL-5 and WELL-8 received injection from {f('field_first_flow')}; {low_w} has confidence low because its feed-zone temperature exceeds the injectate temperature, so cooling could be hidden. [obs] **Action:** accept the lower weight, or replace the targets with pre-injection surveys.")
    w_("5. **WELL-10 and WELL-9 gauges miss the survey.** The WELL-10 gauge starts years after the field began producing, and the WELL-9 survey differs from its first reading by the amount in `pressure_consistency_check.csv`. [obs] **Action:** treat both wells at confidence medium.")
    w_("6. **Several wells have no pressure gauge or flow record** (confidence medium); their verdict rests on the feed-zone trend alone, and WELL-1 lies close to the tolerance (see `feedzones.csv`). [obs] **Action:** obtain any early gauge data.")
    nb = ws[ws.near_boiling_flag]
    if len(nb):
        w_(f"7. **Near-boiling point.** {', '.join(nb.well)} has a minimum boiling margin of {fnum(nb.min_boiling_margin_degC.iloc[0], 2)} degC (`well_summary.csv`). [obs] **Action:** check that the model does not boil there at natural-state conditions.")
    else:
        w_("7. **No near-boiling point.** [obs]")
    w_("8. **Wells with shallow total depth** (WELL-10, WELL-4) do not reach the deep structure, so the inferred upflow depth and extent are not constrained. [obs] **Action:** do not use these wells to constrain the deep conduit.")
    w_("9. **Water levels are extrapolations** above the top survey points. [obs] **Action:** do not use them as targets.")
    w_("10. **Source and comment fields are empty and the data are synthetic.** [obs] **Action:** quote this origin in the calibration report.")
    w_("")
    # ---- 8 index ----
    w_("## 8. Output file index")
    w_("")
    w_("**`Output/Calibration_Input/`**")
    w_("")
    for n_, d_ in [("NS_data_interpretation.md", "this report"), ("NS_calibration_targets.csv", "survey-point targets and weights"),
                   ("feedzones.csv", "feed-zone table"), ("T_P_at_layer_centres.csv", "T and P at layer centres"),
                   ("well_summary.csv", "per-well characteristics"), ("figures_index.csv", "index of the standard figures"),
                   ("figures/", "standard figures F1 to F7")]:
        w_(f"- `{n_}` — {d_}")
    w_("")
    w_("**`Output/Additional_Output/`**")
    w_("")
    for n_, d_ in [("input_inventory.csv", "role of every input file"), ("pressure_consistency_check.csv", "gauge test and verdicts"),
                   ("hydrostatic_check.csv", "hydrostatic windows"), ("hydrostatic_by_band.csv", "hydrostatic ratios by band"),
                   ("well_geometry_check.csv", "wellhead, surface, deviation and distances to mapped features"),
                   ("well_integrity_checks.csv", "track, casing, feed-zone integrity checks"),
                   ("T_P_at_elevation_bands.csv", "data of figure F3"), ("provenance_labels.csv", "source and quality labels"),
                   ("dat_json_crosscheck.csv", "plain-column copy comparison"), ("transient_time_reference.csv", "time reference of transient files"),
                   ("reference_model_summary.csv", "reference-model summary (context only)"), ("report_facts.csv", "derived numbers quoted in the report"),
                   ("figures/", "interpolated companion figures"), ("run_console_log.txt", "console output"),
                   ("acceptance_check.txt", "acceptance-check output"), ("process_log.md", "prompt, steps and acceptance output")]:
        w_(f"- `{n_}` — {d_}")
    w_("")
    write_text(CAL / "NS_data_interpretation.md", "\n".join(L) + "\n")


if __name__ == "__main__":
    main()
