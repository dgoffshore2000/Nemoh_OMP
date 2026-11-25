#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nemoh_drift_unify.py -- unified mean-drift-force post-processor for NEMOH (v1.0)

WHY
  NEMOH writes two independent estimates of the second-order mean drift force:

    results/Nearfield_Force.tec   pressure integration (Pinkster), 6 components
                                  (Fx Fy Fz Mx My Mz) about each body's COG
    results/Farfield_Force.tec    Kochin-spectrum momentum flux (Maruo /
                                  Newman), 3 components (Fx Fy Mz) about the
                                  MESH ORIGIN

  Measured on MPV / SEMI / CFPSO against AQWA the far field is accurate to
  0.1-0.2 % (and is insensitive to the Kochin theta resolution), while the near
  field is ill conditioned: three nearly cancelling terms (waterline I,
  |grad phi|^2 II, d.grad(phi) III) are amplified by a condition number that
  reaches 200 in long waves.  Horizontal drift force therefore has to be taken
  from the far field; the vertical / roll / pitch components have no far-field
  counterpart and must stay near field.

WHAT IT DOES
  Reads both .tec files, checks that they share the same frequency / heading
  grid, then writes a single 6-component file:

      Fx, Fy, Mz  <- far field     (with the moment reference point corrected)
      Fz, Mx, My  <- near field

  The existing Nearfield_Force.tec / Farfield_Force.tec are NEVER modified, so
  the 350-file byte-exact regression baseline is untouched.  Nothing here is
  part of the compiled chain; it is pure post-processing.

MOMENT REFERENCE POINT (important)
  Far-field Mz is about the mesh origin (x, y) = (0, 0); near-field moments are
  about the COG read from Nemoh.cal.  Copying Mz across without a shift is
  wrong by  Mz_O - Mz_C = x_c*Fy - y_c*Fx  (0.06 m for MPV, but 80 m for the
  two-body case).  The shift is applied here:

      M_C = M_O - r x F        (same convention as MPP_NearField.f90)

  --moment-ref body    output moments about the COG (default, AQWA-comparable,
                       identical to Nearfield_Force.tec convention)
  --moment-ref origin  output moments about the mesh origin (0, 0, 0)

USAGE
  python nemoh_drift_unify.py <case_dir>
  python nemoh_drift_unify.py <case_dir> --csv --detail
  python nemoh_drift_unify.py --near A.tec --far B.tec --out C.tec
  python nemoh_drift_unify.py <case_dir> --horizontal near      # passthrough
  python nemoh_drift_unify.py <case_dir> --moment-ref origin
  python nemoh_drift_unify.py <case_dir> --dry-run              # report only

  <case_dir> is a directory holding Nemoh.cal (so the COG is known) or the
  results/ directory itself.  Exit code 0 = ok, 1 = failure.

Multi-body cases: the far field is a single global value (it sums every body's
Kochin function), so per-body horizontal forces cannot be recovered from it.
In that case the output is a single 6-component total: Fx/Fy/Mz from the far
field, Fz/Mx/My summed from the near-field per-body blocks after translating
each block to the mesh origin.  A warning is printed.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import sys

__version__ = "1.0"

COMP = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")
FAR_COMPS = ("Fx", "Fy", "Mz")


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def md5_of(path, blocksize=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(blocksize)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def fmt_e(x, width=16, prec=7):
    """Fortran-like %16.7E (upper case exponent)."""
    return f"{x:{width}.{prec}E}"


def peak(values):
    return max((abs(v) for v in values), default=0.0)


def mean_abs(values):
    return sum(abs(v) for v in values) / len(values) if values else 0.0


# --------------------------------------------------------------------------- #
# Tecplot ASCII reader
# --------------------------------------------------------------------------- #
def _parse_beta(title):
    """Return beta in degrees from a Zone title, or None when the title is
    unparsable (Nearfield_Force.tec writes 'beta = *******' for negative
    headings because the Fortran format is one character too narrow)."""
    m = re.search(r"beta\s*=\s*([^\s,\"]+)", title, re.I)
    if not m:
        return None
    tok = m.group(1)
    if "*" in tok:
        return None
    try:
        return float(tok)
    except ValueError:
        return None


def read_tec(path):
    """Parse a NEMOH .tec ASCII file.

    Returns dict(path, md5, title, names, zones) where each zone is
    dict(title, beta, rows) and rows are lists of floats of equal length.
    """
    if not os.path.isfile(path):
        raise SystemExit(f"ERROR: file not found: {path}")

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        raw = fh.read().splitlines()

    title = ""
    names = []
    zones = []
    cur = None
    for line in raw:
        s = line.strip()
        if not s:
            continue
        low = s.lower()
        if low.startswith("title"):
            if "=" in s:
                title = s.split("=", 1)[1].strip().strip('"')
            continue
        if low.startswith("variables"):
            names = [m.strip().strip('"') for m in re.findall(r'"([^"]*)"', s)]
            continue
        if low.startswith("zone"):
            cur = {"title": s, "beta": _parse_beta(s), "rows": []}
            zones.append(cur)
            continue
        if s.startswith("#") or s.startswith("!"):
            continue
        if cur is None:
            continue
        toks = s.replace(",", " ").split()
        try:
            vals = [float(t) for t in toks]
        except ValueError:
            continue                      # stray text / footer
        cur["rows"].append(vals)

    if not zones:
        raise SystemExit(f"ERROR: no Zone found in {path}")

    # drop trailing rows with the wrong width (defensive)
    ncol = max(len(r) for z in zones for r in z["rows"]) if zones else 0
    for z in zones:
        z["rows"] = [r for r in z["rows"] if len(r) == ncol]

    return {
        "path": path,
        "md5": md5_of(path),
        "title": title,
        "names": names,
        "zones": zones,
        "ncol": ncol,
    }


def split_columns(tec):
    """Map the .tec variable list onto (nbody, index of w, per-body comp idx).

    NEMOH writes 'w' then 6 columns per body for the near field, and 'w' then
    Fx Fy Mz for the far field.  Column order is taken from the VARIABLES line
    and cross-checked against the file width.
    """
    ncol = tec["ncol"]
    nvar = ncol - 1                       # everything except w
    nbody, rem = divmod(nvar, 6)
    if rem == 0 and nbody >= 1:
        layout = "near"
    elif nvar == 3:
        layout = "far"
        nbody = 1
    else:
        # unknown: fall back to names
        layout = "other"
        nbody = 1

    # sanity check against the declared names when they can be parsed
    names = tec["names"]
    if len(names) == ncol:
        got = []
        for nm in names[1:]:
            m = re.match(r"[A-Za-z]+", nm)
            got.append(m.group(0) if m else nm)
        if layout == "near":
            want = [c for _ in range(nbody) for c in COMP]
            if got != want:
                sys.stderr.write("WARNING: VARIABLES order is not the expected "
                                 "Fx..Mz per body; assuming positional layout.\n")
        elif layout == "far" and got != list(FAR_COMPS):
            sys.stderr.write("WARNING: far-field VARIABLES are %s, expected "
                             "Fx Fy Mz.\n" % got)

    return {"layout": layout, "nbody": nbody, "ncol": ncol}


# --------------------------------------------------------------------------- #
# Nemoh.cal reader (COG + headings)
# --------------------------------------------------------------------------- #
def read_nemoh_cal(path):
    """Return dict(bodies=[{mesh, cog}], betas=[...] or None)."""
    if not os.path.isfile(path):
        return None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = [ln.split("!")[0].rstrip() for ln in fh]

    bodies = []
    i = 0
    n = len(lines)

    def next_data(k):
        while k < n and not lines[k].strip():
            k += 1
        return k

    while i < n:
        if lines[i].strip().lower().startswith("--- body"):
            j = next_data(i + 1)
            mesh = lines[j].strip() if j < n else ""
            j = next_data(j + 1)
            cog = None
            # The COG line is the first record that holds EXACTLY three numbers.
            # GUIs may keep the "number of points and panels" line
            # between the mesh name and the COG, and that one holds two numbers;
            # taking it as the COG used to crash later with "not enough values
            # to unpack (expected 3, got 2)".
            k = j
            for _ in range(4):
                if k >= n:
                    break
                try:
                    vals = [float(t) for t in lines[k].split()]
                except ValueError:
                    vals = None
                if vals is not None and len(vals) == 3:
                    cog = vals
                    j = k
                    break
                k = next_data(k + 1)
            if j < n:
                j = next_data(j + 1)          # motion DOF
                j = next_data(j + 1)          # force DOF
                k = next_data(j)
                nadd = 0
                if k < n:
                    try:
                        nadd = int(float(lines[k].split()[0]))
                    except (ValueError, IndexError):
                        nadd = 0
                j = k + 1 + max(nadd, 0)
            bodies.append({"mesh": mesh, "cog": cog})
            i = j
        else:
            i += 1

    betas = None
    for k, ln in enumerate(lines):
        if "number of wave directions" in ln.lower():
            try:
                nb = int(float(ln.split()[0]))
            except (ValueError, IndexError):
                continue
            vals = []
            m = k + 1
            while m < n and len(vals) < nb:
                s = lines[m].strip()
                m += 1
                if not s:
                    continue
                try:
                    vals.append(float(s.split()[0]))
                except ValueError:
                    pass
            if len(vals) == nb:
                betas = vals
            break

    return {"bodies": bodies, "betas": betas}


# --------------------------------------------------------------------------- #
# grid / heading matching
# --------------------------------------------------------------------------- #
def match_grid(near, far, cal_betas, tol_deg=1e-3):
    """Align far-field zones with near-field zones; verify the frequency axis.

    Returns (pairs, notes) where pairs is [(near_zone, far_zone, beta)].
    """
    nz_near = near["zones"]
    nz_far = far["zones"]
    notes = []

    if len(nz_near) != len(nz_far):
        raise SystemExit(
            "ERROR: zone (wave-direction) count differs: near=%d far=%d. "
            "Both files must come from the same Nemoh.cal run."
            % (len(nz_near), len(nz_far)))

    # --- heading identification ------------------------------------------
    near_betas = [z["beta"] for z in nz_near]
    far_betas = [z["beta"] for z in nz_far]
    n_unparsed = sum(b is None for b in near_betas)
    m_unparsed = sum(b is None for b in far_betas)

    pairs = []
    if m_unparsed == 0 and n_unparsed == 0:
        # both readable: match by value, tolerate ordering differences
        for z in nz_near:
            hit = [f for f in nz_far if abs(f["beta"] - z["beta"]) <= tol_deg]
            if not hit:
                raise SystemExit("ERROR: near-field heading %g deg has no "
                                 "far-field counterpart." % z["beta"])
            pairs.append((z, hit[0], z["beta"]))
    elif m_unparsed == 0:
        # near titles broken (the usual case): trust the shared zone order
        for k, (z, f) in enumerate(zip(nz_near, nz_far)):
            if z["beta"] is not None and abs(z["beta"] - f["beta"]) > tol_deg:
                raise SystemExit(
                    "ERROR: zone %d heading mismatch: near=%g far=%g. The two "
                    "files were not written in the same direction order."
                    % (k + 1, z["beta"], f["beta"]))
            pairs.append((z, f, f["beta"]))
        if n_unparsed:
            notes.append("near-field Zone titles unreadable in %d/%d zones "
                         "(Fortran format overflow); heading order taken from "
                         "Farfield_Force.tec" % (n_unparsed, len(nz_near)))
    elif n_unparsed == 0:
        for k, (z, f) in enumerate(zip(nz_near, nz_far)):
            f["beta"] = z["beta"]
            pairs.append((z, f, z["beta"]))
        notes.append("far-field Zone titles unreadable in %d/%d zones; heading "
                     "order taken from Nearfield_Force.tec"
                     % (m_unparsed, len(nz_far)))
    else:
        if cal_betas and len(cal_betas) == len(nz_near):
            for k, (z, f) in enumerate(zip(nz_near, nz_far)):
                z["beta"] = cal_betas[k]
                f["beta"] = cal_betas[k]
                pairs.append((z, f, cal_betas[k]))
            notes.append("both files have unreadable Zone titles; headings "
                         "taken from Nemoh.cal")
        else:
            for k, (z, f) in enumerate(zip(nz_near, nz_far)):
                z["beta"] = f["beta"] = float("nan")
                pairs.append((z, f, float("nan")))
            notes.append("no readable headings anywhere; zone order assumed")

    # --- frequency axis ---------------------------------------------------
    for z_n, z_f, beta in pairs:
        wn = [r[0] for r in z_n["rows"]]
        wf = [r[0] for r in z_f["rows"]]
        if len(wn) != len(wf):
            raise SystemExit(
                "ERROR: frequency count differs at beta=%s deg: near=%d far=%d."
                % (beta, len(wn), len(wf)))
        if wn and wf:
            scale = max(max(abs(x) for x in wn), 1e-30)
            dmax = max(abs(a - b) for a, b in zip(wn, wf))
            if dmax > 1e-5 * scale:
                notes.append("frequency axis differs by up to %.3g rad/s at "
                             "beta=%s deg (rows still paired by index)"
                             % (dmax, beta))

    # --- horizontal reference point consistency ---------------------------
    return pairs, notes


# --------------------------------------------------------------------------- #
# unification
# --------------------------------------------------------------------------- #
def unify(near, far, info_near, info_far, pairs, args):
    """Return list of output zones: dict(beta, rows=[w, 6 comps])."""
    nbody = info_near["nbody"]
    out = []

    cogs = args.cogs or []
    ref_x = ref_y = ref_z = 0.0
    if nbody == 1:
        if cogs:
            ref_x, ref_y, ref_z = cogs[0]
        elif args.moment_ref == "body":
            args._notes.append(
                "no COG found (Nemoh.cal missing or unparsable); moments are "
                "left about the mesh origin, i.e. --moment-ref origin")

    mz_shift_max = 0.0
    mz_shift_at = None
    multi = nbody > 1

    for z_n, z_f, beta in pairs:
        rows = []
        for rn, rf in zip(z_n["rows"], z_f["rows"]):
            w = rn[0]
            # near-field per-body blocks
            nb = [[rn[1 + 6 * b + k] for k in range(6)] for b in range(nbody)]
            fx_n = sum(v[0] for v in nb)
            fy_n = sum(v[1] for v in nb)
            fz_n = sum(v[2] for v in nb)

            # ---- horizontal triple: Fx, Fy (and Mz) -----------------------
            if args.horizontal == "far":
                fx, fy = rf[1], rf[2]
            else:
                fx, fy = fx_n, fy_n

            # ---- vertical triple: Fz, Mx, My (near only) ------------------
            if multi:
                mx = my = 0.0
                for b, v in enumerate(nb):
                    rx, ry, rz = (cogs[b] if b < len(cogs) else (0.0, 0.0, 0.0))
                    mx += v[3] + (ry * v[2] - rz * v[1])     # M_O = M_C + r x F
                    my += v[4] + (rz * v[0] - rx * v[2])
                fz = fz_n
            else:
                fz = nb[0][2]
                mx = nb[0][3]
                my = nb[0][4]
                if args.moment_ref == "origin":
                    # COG -> origin, using the reported force vector so that the
                    # 6 output numbers form ONE consistent force system
                    mx += ref_y * fz - ref_z * fy
                    my += ref_z * fx - ref_x * fz

            # ---- Mz ------------------------------------------------------
            if args.horizontal == "far":
                if multi or args.moment_ref == "origin":
                    mz = rf[3]                     # already about the origin
                else:
                    d = ref_x * fy - ref_y * fx    # Mz_O - Mz_C
                    mz = rf[3] - d
                    if abs(d) > mz_shift_max:
                        mz_shift_max = abs(d)
                        mz_shift_at = (beta, w)
            else:
                if multi:
                    mz = 0.0
                    for b, v in enumerate(nb):
                        rx, ry, _ = (cogs[b] if b < len(cogs) else (0.0, 0.0, 0.0))
                        mz += v[5] + (rx * v[1] - ry * v[0])
                else:
                    mz = nb[0][5]
                    if args.moment_ref == "origin":
                        mz += ref_x * fy_n - ref_y * fx_n

            rows.append([w, fx, fy, fz, mx, my, mz])
        out.append({"beta": beta, "rows": rows})

    args._mz_shift_max = mz_shift_max
    args._mz_shift_at = mz_shift_at
    return out


def write_tec(path, zones, header_lines):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(header_lines[0] + "\n")
        fh.write(header_lines[1] + "\n")
        for ln in header_lines[2:]:
            fh.write(ln + "\n")
        for z in zones:
            beta = z["beta"]
            btxt = "%9.3f" % beta if beta is not None and not math.isnan(beta) else "  (n/a)  "
            fh.write('Zone T="beta =%s deg", I=%d, F=POINT\n' % (btxt, len(z["rows"])))
            for row in z["rows"]:
                fh.write("".join(fmt_e(v) for v in row) + "\n")


def write_csv(path, zones, detail=False):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        head = ["beta_deg", "w_rad_s"] + list(COMP)
        if detail:
            head += ["near_" + c for c in COMP] + ["far_" + c for c in FAR_COMPS]
        fh.write(",".join(head) + "\n")
        for z in zones:
            for i, row in enumerate(z["rows"]):
                vals = ["%.6g" % z["beta"], "%.7g" % row[0]] + ["%.7g" % v for v in row[1:7]]
                if detail:
                    rn = z["near"][i]
                    rf = z["far"][i]
                    vals += ["%.7g" % v for v in rn[1:7]]
                    vals += ["%.7g" % v for v in rf[1:4]]
                fh.write(",".join(vals) + "\n")


# --------------------------------------------------------------------------- #
# reporting
# --------------------------------------------------------------------------- #
def report(args, near, far, info_near, info_far, pairs, zones_out, notes):
    nbody = info_near["nbody"]
    out = []
    out.append("nemoh_drift_unify %s" % __version__)
    out.append("  near : %s\n         md5 %s  (%d headings x %d frequencies, %s layout, %d body/bodies)"
               % (near["path"], near["md5"], len(near["zones"]),
                  len(near["zones"][0]["rows"]), info_near["layout"], nbody))
    out.append("  far  : %s\n         md5 %s  (%d headings x %d frequencies, %s layout)"
               % (far["path"], far["md5"], len(far["zones"]),
                  len(far["zones"][0]["rows"]), info_far["layout"]))
    if args.cogs and nbody == 1:
        out.append("  COG  : (%.5f, %.5f, %.5f) m  [moment reference for --moment-ref body]"
                   % args.cogs[0])
    if args.horizontal == "far":
        out.append("  rule : Fx,Fy,Mz <- far field;  Fz,Mx,My <- near field")
    else:
        out.append("  rule : ALL six components <- near field (passthrough)")
    for n in notes:
        out.append("  note : " + n)
    out.append("")

    # component comparison near vs far
    comp_near = {c: [] for c in COMP}
    comp_far = {c: [] for c in ("Fx", "Fy", "Mz")}
    for z_n, z_f, _ in pairs:
        for rn, rf in zip(z_n["rows"], z_f["rows"]):
            for k, c in enumerate(COMP):
                comp_near[c].append(rn[1 + k])
            for k, c in enumerate(("Fx", "Fy", "Mz")):
                comp_far[c].append(rf[1 + k])

    out.append("  component   peak(near)     peak(far)      peak(out)    "
               "MAE(near,far)/peak")
    out_peak = {c: peak([z["rows"][i][1 + k] for z in zones_out
                         for i in range(len(z["rows"]))])
                for k, c in enumerate(COMP)}
    for c in COMP:
        pk_n = peak(comp_near[c])
        pk_f = peak(comp_far[c]) if c in comp_far else float("nan")
        pk_o = out_peak[c]
        if c in comp_far:
            d = [a - b for a, b in zip(comp_near[c], comp_far[c])]
            den = pk_o if pk_o > 0 else 1.0
            out.append("  %-4s     %12.4e  %12.4e  %12.4e   %8.2f %%"
                       % (c, pk_n, pk_f, pk_o, 100.0 * mean_abs(d) / den))
        else:
            extra = "   (no far-field counterpart)" if args.horizontal == "far" else ""
            out.append("  %-4s     %12.4e  %12s  %12.4e   %8s%s"
                       % (c, pk_n, "-", pk_o, "-", extra))

    if nbody == 1 and args.moment_ref == "body" and args.horizontal == "far":
        out.append("")
        out.append("  Mz reference shift applied: |Mz_O - Mz_C| max = %.4e N.m"
                   % getattr(args, "_mz_shift_max", 0.0))
    if nbody > 1:
        out.append("")
        out.append("  WARNING: multi-body case -> output is a TOTAL only. The far field "
                   "sums\n           every body's Kochin function, so per-body Fx/Fy/Mz "
                   "cannot be\n           reconstructed; Fz/Mx/My totals are summed from the "
                   "near-field\n           per-body blocks translated to the mesh origin.")
    return "\n".join(out)


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="nemoh_drift_unify.py",
        description="Merge NEMOH near-field and far-field mean drift forces into "
                    "one 6-component file (Fx,Fy,Mz <- far; Fz,Mx,My <- near).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Existing *.tec files are never modified.")
    ap.add_argument("case", nargs="?", help="case directory (contains Nemoh.cal) "
                                           "or its results/ directory")
    ap.add_argument("--near", help="path to Nearfield_Force.tec")
    ap.add_argument("--far", help="path to Farfield_Force.tec")
    ap.add_argument("--out", help="output .tec (default <results>/Drift_Force_unified.tec)")
    ap.add_argument("--csv", nargs="?", const="", default=None,
                    help="also write a CSV (default name next to --out)")
    ap.add_argument("--detail", action="store_true",
                    help="CSV gets extra near_*/far_* columns")
    ap.add_argument("--horizontal", choices=("far", "near"), default="far",
                    help="source of Fx/Fy (and Mz): far (default) or near")
    ap.add_argument("--moment-ref", choices=("body", "origin"), default="body",
                    help="moment reference point of the output (default: body COG)")
    ap.add_argument("--cog", nargs=3, type=float, metavar=("X", "Y", "Z"),
                    help="override the COG read from Nemoh.cal")
    ap.add_argument("--cal", help="explicit path to Nemoh.cal")
    ap.add_argument("--title", help="TITLE of the output file")
    ap.add_argument("--dry-run", action="store_true", help="report only, write nothing")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--version", action="version", version="%(prog)s " + __version__)
    args = ap.parse_args(argv)
    args._notes = []

    # ---- locate inputs ---------------------------------------------------
    case = args.case
    if not (args.near and args.far):
        if not case:
            ap.error("give a case directory, or both --near and --far")
        if os.path.isdir(os.path.join(case, "results")):
            resdir = os.path.join(case, "results")
        else:
            resdir = case
        args.near = args.near or os.path.join(resdir, "Nearfield_Force.tec")
        args.far = args.far or os.path.join(resdir, "Farfield_Force.tec")
        cal = args.cal or os.path.join(case, "Nemoh.cal")
        if not os.path.isfile(cal):
            parent = os.path.dirname(os.path.abspath(resdir))
            cal = args.cal or os.path.join(parent, "Nemoh.cal")
    else:
        resdir = os.path.dirname(os.path.abspath(args.near))
        cal = args.cal or os.path.join(resdir, "..", "Nemoh.cal")

    # ---- input sanity ----------------------------------------------------
    if not os.path.isfile(args.far):
        raise SystemExit(
            "ERROR: far-field file not found: %s\n"
            "       The far field is required (it supplies Fx, Fy and Mz).\n"
            "       Check that Nemoh.cal has '1 ! Far-field (Kochin spectra)' and\n"
            "       that the run reached the post-processing stage." % args.far)
    if not os.path.isfile(args.near):
        raise SystemExit(
            "ERROR: near-field file not found: %s\n"
            "       Check that Nemoh.cal has '1 ! Near-field (pressure integration)'."
            % args.near)

    near = read_tec(args.near)
    far = read_tec(args.far)
    info_near = split_columns(near)
    info_far = split_columns(far)
    if info_near["layout"] != "near":
        raise SystemExit("ERROR: %s does not look like a near-field file "
                         "(expected 6 columns per body)." % args.near)
    if info_far["layout"] != "far":
        raise SystemExit("ERROR: %s does not look like a far-field file "
                         "(expected 3 columns)." % args.far)
    if info_near["nbody"] != 1 and args.moment_ref == "body":
        sys.stderr.write("WARNING: multi-body case; forcing --moment-ref origin.\n")
        args.moment_ref = "origin"

    calinfo = read_nemoh_cal(cal) if os.path.isfile(cal) else None
    cogs = None
    if args.cog:
        cogs = [tuple(args.cog)]
    elif calinfo and calinfo["bodies"]:
        cogs = [tuple(b["cog"]) if b["cog"] else (0.0, 0.0, 0.0)
                for b in calinfo["bodies"]]
    args.cogs = cogs
    if cogs is None:
        args._notes.append("Nemoh.cal not found at %s" % cal)
    elif len(cogs) < info_near["nbody"]:
        args._notes.append("Nemoh.cal lists %d body/bodies but the near-field file "
                           "has %d: missing COGs treated as (0,0,0)"
                           % (len(cogs), info_near["nbody"]))

    pairs, notes = match_grid(near, far, calinfo["betas"] if calinfo else None)
    notes = args._notes + notes

    # a far field of exact zeros means the Kochin spectra were never used
    # (Switch_RAO = 0, or the file is a leftover placeholder)
    far_all = [rf[1 + k] for _, zf, _ in pairs for rf in zf["rows"] for k in range(3)]
    if far_all and peak(far_all) == 0.0:
        notes.append("far-field values are all zero - the Kochin spectra were "
                     "probably not computed (check Switch_RAO); "
                     "the output is then near-field only in effect")

    # ---- unify -----------------------------------------------------------
    zones_out = unify(near, far, info_near, info_far, pairs, args)

    # stash near/far for the CSV detail view
    for zo, (z_n, z_f, _) in zip(zones_out, pairs):
        zo["near"] = z_n["rows"]
        zo["far"] = z_f["rows"]

    # ---- header ----------------------------------------------------------
    title = args.title or ("NEMOH unified mean drift force (Fx,Fy,Mz far-field; "
                           "Fz,Mx,My near-field) - per metre of incident amplitude "
                           "(a = 1 m)")
    hdr = ['TITLE = "%s"' % title,
           'VARIABLES="w (rad/s)" "Fx (N)" "Fy (N)" "Fz (N)" "Mx (N.m)" "My (N.m)" "Mz (N.m)"',
           "# Generated by nemoh_drift_unify.py %s" % __version__,
           "#   near-field source : %s (md5 %s)" % (os.path.basename(near["path"]), near["md5"]),
           "#   far-field  source : %s (md5 %s)" % (os.path.basename(far["path"]), far["md5"]),
           "#   rule: Fx, Fy, Mz from the far field (Kochin / momentum flux);",
           "#         Fz, Mx, My from the near field (pressure integration).",
           "#   Reason: the near-field pressure integral is ill conditioned (I, II and",
           "#   III nearly cancel, condition number up to ~200 in long waves); the far",
           "#   field agrees with AQWA and with its own theta resolution to ~0.2 %.",
           "#   Moments are taken about %s"
           % ("the body COG (Nemoh.cal force cases 4-6)" if args.moment_ref == "body"
              else "the mesh origin (0,0,0)"),
           "#   For a wave of amplitude a multiply every column by a*a.",
           ]
    if args.horizontal == "near":
        hdr[5] = "#   rule: ALL components from the near field (passthrough mode);"
        hdr[6] = "#         the far field is only used for the cross-check table."
        if not args.title:
            hdr[0] = ('TITLE = "NEMOH mean drift force, near-field passthrough '
                      '(no far-field substitution) - per metre of incident amplitude '
                      '(a = 1 m)"')

    # ---- write -----------------------------------------------------------
    out_path = args.out
    if not out_path:
        out_path = os.path.join(resdir, "Drift_Force_unified.tec")

    text = report(args, near, far, info_near, info_far, pairs, zones_out, notes)
    if not args.dry_run:
        write_tec(out_path, zones_out, hdr)
        if args.csv is not None:
            csv_path = args.csv or os.path.splitext(out_path)[0] + ".csv"
            write_csv(csv_path, zones_out, detail=args.detail)
            text += "\n  wrote %s" % csv_path
        text += "\n  wrote %s" % out_path
        # ---- verify: re-read and compare against the sources --------------
        chk = read_tec(out_path)
        err = 0.0
        scale = peak([v for z in zones_out for r in z["rows"] for v in r[1:]])
        if len(chk["zones"]) != len(zones_out):
            err = float("inf")
        else:
            for zo, zc in zip(zones_out, chk["zones"]):
                for ro, rc in zip(zo["rows"], zc["rows"]):
                    for a, b in zip(ro, rc):
                        err = max(err, abs(a - b))
        # the .tec carries 8 significant digits, so the round trip can only be
        # exact to ~1e-7 of the largest number in the file
        if err > 1e-6 * max(scale, 1.0):
            text += "\n  VERIFY FAILED: round-trip error %.3e (scale %.3e)" % (err, scale)
            print(text)
            return 2
        text += ("\n  verify: round-trip max error %.3e = %.2e of peak (formatting limit)"
                 % (err, err / max(scale, 1e-300)))

    if not args.quiet:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
