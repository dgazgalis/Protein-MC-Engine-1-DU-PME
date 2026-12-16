"""Post-process dupme_gcmc SACP output: cluster binding sites, fit per-site B_half and dG,
identify Protein/ATP/Mg2+ contacts, and emit sites.json, sites.pdb, and visualize_sacp.pml.

Usage:
  python python/analyze_sacp.py path/to/run_dir [--hydration-dg -20.5 "literature"] [--cluster-radius 0.25]
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np


def _minimg_diff(a: np.ndarray, b: np.ndarray, box: np.ndarray) -> np.ndarray:
    d = a - b
    return d - box * np.rint(d / box)


def parse_sacp_pdb(pdb_path: Path, species_name: Optional[str] = None) -> Tuple[np.ndarray, List[Dict[str, object]]]:
    """Read MODEL blocks from sacp_traj.pdb and return (box_nm, frames).

    Each frame dict has: sweep, rep, window, B_ref, B, coms_nm (list of shape-(3,) arrays).
    """
    frames = []
    box_nm = np.array([10.0, 10.0, 10.0], dtype=float)
    cur_meta: Dict[str, object] = {}
    cur_mols: Dict[Tuple[str, int], List[List[float]]] = {}
    in_model = False

    rem_re = re.compile(r"(\w+)=([^\s]+)")
    for line in pdb_path.read_text().splitlines():
        if line.startswith("MODEL"):
            in_model = True
            cur_meta = {"sweep": "down", "rep": 1, "window": 0, "B_ref": 0.0, "B": 0.0}
            cur_mols = {}
        elif line.startswith("REMARK") and in_model:
            for k, v in rem_re.findall(line):
                if k in ("rep", "window", "step", "N"):
                    cur_meta[k] = int(v)
                elif k in ("B_ref", "B", "U"):
                    cur_meta[k] = float(v)
                else:
                    cur_meta[k] = v
        elif line.startswith("CRYST1"):
            box_nm = np.array([float(line[6:15]) / 10.0, float(line[15:24]) / 10.0, float(line[24:33]) / 10.0])
        elif line.startswith("HETATM") and in_model:
            rname = line[17:20].strip()
            if species_name and rname != species_name[:3]:
                continue
            occ = float(line[54:60])
            if occ < 0.5:
                continue  # stationary molecule outside region
            chain = line[21]
            rid = int(line[22:26])
            x, y, z = float(line[30:38]) / 10.0, float(line[38:46]) / 10.0, float(line[46:54]) / 10.0
            cur_mols.setdefault((chain, rid), []).append([x, y, z])
        elif line.startswith("ENDMDL") and in_model:
            mol_coords = [np.array(coords, dtype=float) for coords in cur_mols.values()]
            coms = [np.mean(c, axis=0) for c in mol_coords]
            cur_meta["coms"] = coms
            cur_meta["mol_coords"] = mol_coords
            frames.append(cur_meta)
            in_model = False
    return box_nm, frames


def load_host_atoms(host_pdb: Path) -> List[Dict[str, object]]:
    atoms = []
    if not host_pdb.exists():
        return atoms
    for line in host_pdb.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "atom_name": line[12:16].strip(),
                "res_name": line[17:20].strip(),
                "chain": line[21].strip() or "A",
                "res_id": int(line[22:26]),
                "xyz_nm": np.array([float(line[30:38]) / 10.0, float(line[38:46]) / 10.0, float(line[46:54]) / 10.0]),
            })
    return atoms


def fit_langmuir(b_vals: np.ndarray, occ: np.ndarray) -> float:
    """Fit 1-site Langmuir curve theta(B) = 1 / (1 + exp(-(B - B_half))) via grid + Gauss-Newton."""
    if len(b_vals) == 0:
        return float("nan")
    lo = float(np.min(b_vals)) - 5.0
    hi = float(np.max(b_vals)) + 5.0
    grid = np.linspace(lo, hi, 400)
    losses = [float(np.sum((occ - 1.0 / (1.0 + np.exp(-np.clip(b_vals - g, -60, 60)))) ** 2)) for g in grid]
    bh = float(grid[int(np.argmin(losses))])
    for _ in range(30):
        th = 1.0 / (1.0 + np.exp(-np.clip(b_vals - bh, -60, 60)))
        dth = -th * (1.0 - th)
        r = th - occ
        h = float(np.sum(dth * dth))
        if h <= 1e-18:
            break
        bh -= float(np.sum(r * dth)) / h
    return bh


def cluster_poses(
    all_points: np.ndarray,
    box_nm: np.ndarray,
    radius_nm: float = 0.25,
    min_points: int = 3,
) -> List[Dict[str, object]]:
    """Greedy density-seeded spherical clustering in periodic minimum-image coordinates."""
    if len(all_points) == 0:
        return []
    n = len(all_points)
    r2 = radius_nm * radius_nm
    # Compute local neighbor counts
    remaining = np.ones(n, dtype=bool)
    clusters = []

    while True:
        rem_idx = np.flatnonzero(remaining)
        if len(rem_idx) < min_points:
            break
        pts = all_points[rem_idx]
        # Sample up to 1500 candidates for O(N) speed on huge trajectories
        step = max(1, len(pts) // 1500)
        cand_idx = np.arange(0, len(pts), step)
        best_count = -1
        best_center = None
        for ci in cand_idx:
            d = _minimg_diff(pts, pts[ci], box_nm)
            cnt = int(np.sum(np.sum(d * d, axis=1) <= r2))
            if cnt > best_count:
                best_count = cnt
                best_center = pts[ci]
        if best_count < min_points or best_center is None:
            break
        # Refine center to mean of members within radius
        d = _minimg_diff(pts, best_center, box_nm)
        mask = np.sum(d * d, axis=1) <= r2
        members = pts[mask]
        mean_disp = np.mean(_minimg_diff(members, best_center, box_nm), axis=0)
        center = (best_center + mean_disp) % box_nm
        # Re-gather around refined center
        d2 = _minimg_diff(pts, center, box_nm)
        mask2 = np.sum(d2 * d2, axis=1) <= r2
        if int(np.sum(mask2)) < min_points:
            remaining[rem_idx[mask]] = False
            continue
        remaining[rem_idx[mask2]] = False
        clusters.append({"center_nm": center, "count": int(np.sum(mask2))})
    return clusters


def main():
    ap = argparse.ArgumentParser(description="Analyze dupme_gcmc SACP trajectory and rank binding sites")
    ap.add_argument("run_dir", type=Path, help="Directory containing sacp_summary.json, sacp_traj.pdb, host.pdb")
    ap.add_argument("--cluster-radius", type=float, default=0.25, help="Site clustering radius (nm, default 0.25 = 2.5 A)")
    ap.add_argument("--min-frames", type=int, default=2, help="Minimum total frames occupied to report a site")
    ap.add_argument("--contact-cutoff", type=float, default=0.45, help="Host contact cutoff (nm, default 0.45 = 4.5 A)")
    ap.add_argument("--hydration-dg", type=float, default=None, help="Fragment gas->water dG (kJ/mol) for dG_bind estimate")
    ap.add_argument("--hydration-source", type=str, default="", help="Citation/source for hydration dG")
    args = ap.parse_args()

    summary = json.loads((args.run_dir / "sacp_summary.json").read_text())
    sp_name = summary["target_species"]
    kT = float(summary["kT_kJ_mol"])

    pdb_path = args.run_dir / "sacp_traj.pdb"
    box_nm, all_frames = parse_sacp_pdb(pdb_path, species_name=sp_name)
    # Exclude opening load-phase frames from B_half curve fitting (if tagged with phase=load)
    frames = [f for f in all_frames if f.get("phase") != "load"]
    if not frames:
        frames = all_frames
    host_atoms = load_host_atoms(args.run_dir / "host.pdb")

    # Collect all poses from the lower half of the B schedule (or all frames if small) to seed tight sites
    b_all = sorted({float(f["B_ref"]) for f in frames})
    b_thresh = b_all[len(b_all) // 2] if len(b_all) >= 4 else max(b_all, default=0.0)
    seed_pts = [c for f in frames if float(f["B_ref"]) <= b_thresh + 1e-6 for c in f["coms"]]
    if len(seed_pts) < args.min_frames:
        seed_pts = [c for f in frames for c in f["coms"]]

    clusters = cluster_poses(
        np.array(seed_pts, dtype=float) if seed_pts else np.zeros((0, 3)),
        box_nm,
        radius_nm=args.cluster_radius,
        min_points=args.min_frames,
    )

    host_xyz = np.array([a["xyz_nm"] for a in host_atoms], dtype=float) if host_atoms else np.zeros((0, 3))
    r2 = args.cluster_radius ** 2

    # Score every cluster across B_ref windows (separating down vs up sweeps)
    b_unique = sorted({float(f["B_ref"]) for f in frames}, reverse=True)
    sites_out = []
    for cl in clusters:
        center = cl["center_nm"]
        down_occ, up_occ, all_occ = [], [], []
        for b in b_unique:
            f_down = [f for f in frames if f["sweep"] == "down" and abs(float(f["B_ref"]) - b) < 1e-5]
            f_up = [f for f in frames if f["sweep"] == "up" and abs(float(f["B_ref"]) - b) < 1e-5]
            f_both = f_down + f_up

            def frac_occ(flist):
                if not flist:
                    return float("nan")
                hits = 0
                for fr in flist:
                    if any(float(np.sum(_minimg_diff(c, center, box_nm) ** 2)) <= r2 for c in fr["coms"]):
                        hits += 1
                return hits / len(flist)

            down_occ.append(frac_occ(f_down))
            up_occ.append(frac_occ(f_up))
            all_occ.append(frac_occ(f_both))

        b_arr = np.array(b_unique, dtype=float)
        occ_arr = np.array(all_occ, dtype=float)
        b_half = fit_langmuir(b_arr, occ_arr)
        d_arr = np.array(down_occ, dtype=float)
        u_arr = np.array(up_occ, dtype=float)
        b_half_down = fit_langmuir(b_arr[np.isfinite(d_arr)], d_arr[np.isfinite(d_arr)]) if np.any(np.isfinite(d_arr)) else float("nan")
        b_half_up = fit_langmuir(b_arr[np.isfinite(u_arr)], u_arr[np.isfinite(u_arr)]) if np.any(np.isfinite(u_arr)) else float("nan")
        dg_dry = kT * b_half

        # Nearest host residue contacts using actual fragment atom coordinates from closest pose!
        rep_atoms = None
        best_c_dist2 = 1e30
        for fr in frames:
            for c, mcoords in zip(fr["coms"], fr["mol_coords"]):
                d2c = float(np.sum(_minimg_diff(c, center, box_nm) ** 2))
                if d2c <= r2 and d2c < best_c_dist2:
                    best_c_dist2 = d2c
                    rep_atoms = mcoords

        contacts = []
        if len(host_xyz) > 0:
            if rep_atoms is not None and len(rep_atoms) > 0:
                # Min atom-to-atom distance between representative fragment pose and each host atom
                # First prefilter host atoms within contact_cutoff + 0.6 nm of COM for speed
                dc = _minimg_diff(host_xyz, center, box_nm)
                cand = np.flatnonzero(np.sum(dc * dc, axis=1) <= (args.contact_cutoff + 0.6) ** 2)
                res_min: Dict[Tuple[str, str, int], float] = {}
                for idx in cand:
                    hpos = host_xyz[idx]
                    da = _minimg_diff(rep_atoms, hpos, box_nm)
                    md = float(np.sqrt(np.min(np.sum(da * da, axis=1))))
                    if md <= args.contact_cutoff:
                        a = host_atoms[idx]
                        key = (a["res_name"], a["chain"], a["res_id"])
                        if key not in res_min or md < res_min[key]:
                            res_min[key] = md
            else:
                d = _minimg_diff(host_xyz, center, box_nm)
                dists = np.sqrt(np.sum(d * d, axis=1))
                res_min = {}
                for idx in np.flatnonzero(dists <= args.contact_cutoff):
                    a = host_atoms[idx]
                    key = (a["res_name"], a["chain"], a["res_id"])
                    if key not in res_min or dists[idx] < res_min[key]:
                        res_min[key] = float(dists[idx])
            for (rn, ch, rid), dist_nm in sorted(res_min.items(), key=lambda kv: kv[1])[:10]:
                contacts.append({"residue": f"{rn}:{ch}:{rid}", "min_dist_A": round(dist_nm * 10.0, 2)})

        entry = {
            "center_nm": [round(float(x), 4) for x in center],
            "center_A": [round(float(x) * 10.0, 3) for x in center],
            "B_ref_half": round(b_half, 3),
            "B_ref_half_down": round(b_half_down, 3) if math.isfinite(b_half_down) else None,
            "B_ref_half_up": round(b_half_up, 3) if math.isfinite(b_half_up) else None,
            "dG_gas_to_site_kJ_mol": round(dg_dry, 3),
            "dG_gas_to_site_kcal_mol": round(dg_dry / 4.184, 3),
            "peak_occupancy": round(float(np.nanmax(occ_arr)), 3),
            "contacts": contacts,
            "curve": [
                {"B_ref": b, "occ_all": round(oa, 4),
                 "occ_down": round(od, 4) if math.isfinite(od) else None,
                 "occ_up": round(ou, 4) if math.isfinite(ou) else None}
                for b, oa, od, ou in zip(b_unique, all_occ, down_occ, up_occ)
            ],
        }
        if args.hydration_dg is not None:
            dg_bind = dg_dry - args.hydration_dg
            entry["dG_bind_dry_receptor_kJ_mol"] = round(dg_bind, 3)
            entry["dG_bind_dry_receptor_kcal_mol"] = round(dg_bind / 4.184, 3)
            entry["hydration_dg_kJ_mol"] = args.hydration_dg
            entry["hydration_source"] = args.hydration_source
        sites_out.append(entry)

    # Rank sites most favorable (most negative B_ref_half) first
    sites_out.sort(key=lambda s: s["B_ref_half"])
    for rank, s in enumerate(sites_out, start=1):
        s["rank"] = rank

    report = {
        "target_species": sp_name,
        "temperature_K": summary["temperature"],
        "n_frames": len(frames),
        "n_sites": len(sites_out),
        "max_hysteresis_z": summary.get("max_hysteresis_z", 0.0),
        "sites": sites_out,
    }
    (args.run_dir / "sites.json").write_text(json.dumps(report, indent=2) + "\n")

    # Write sites.pdb (B-factor = -B_ref_half so stronger sites glow warmer in PyMOL!)
    pdb_lines = [f"CRYST1{box_nm[0]*10:9.3f}{box_nm[1]*10:9.3f}{box_nm[2]*10:9.3f}  90.00  90.00  90.00 P 1           1"]
    for s in sites_out:
        x, y, z = s["center_A"]
        pdb_lines.append(
            f"HETATM{s['rank']:5d}  S{s['rank']:<2d} SIT S{s['rank']:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{s['peak_occupancy']:6.2f}{-s['B_ref_half']:6.2f}           S"
        )
    pdb_lines.append("END")
    (args.run_dir / "sites.pdb").write_text("\n".join(pdb_lines) + "\n")

    # Write PyMOL visualization script
    dx_name = f"{sp_name.lower()}_occupancy.dx"
    pml = f"""# PyMOL visualization script generated by dupme_gcmc/python/analyze_sacp.py
reinitialize
load host.pdb, host
load sites.pdb, sites
load sacp_traj.pdb, traj
{"load " + dx_name + ", occ_map" if (args.run_dir / dx_name).exists() else "# no dx map found"}

hide everything
show cartoon, host and polymer
color slate, host and polymer
show sticks, host and resn ATP+ADP
util.cbay("host and resn ATP+ADP")
show spheres, host and resn MG
color brightorange, host and resn MG
set sphere_scale, 0.55, host and resn MG

show spheres, sites
spectrum b, blue_white_red, sites
set sphere_scale, 0.9, sites
label sites, f"S{{resi}} B1/2={{-b:.1f}}"

show sticks, traj
color cyan, traj and elem C
{"isomesh occ_mesh, occ_map, 0.02" if (args.run_dir / dx_name).exists() else ""}
{"color tv_green, occ_mesh" if (args.run_dir / dx_name).exists() else ""}
zoom host and (resn ATP+ADP+MG or sites), 8
"""
    (args.run_dir / "visualize_sacp.pml").write_text(pml)

    print(f"Found {len(sites_out)} recurring {sp_name} binding sites across {len(frames)} frames:")
    for s in sites_out[:10]:
        ct = ", ".join(f"{c['residue']}({c['min_dist_A']}A)" for c in s["contacts"][:5])
        print(f"  #{s['rank']:2d}: B_ref_half={s['B_ref_half']:7.2f}  dG_gas->site={s['dG_gas_to_site_kJ_mol']:7.2f} kJ/mol"
              f"  occ={s['peak_occupancy']:.2f}  contacts=[{ct}]")


if __name__ == "__main__":
    main()
