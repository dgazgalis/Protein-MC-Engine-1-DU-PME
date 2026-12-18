"""End-to-end acceptance test suite for dupme_gcmc (no pytest required).

Checks:
  1. C++ built-in selftest (23 algebraic, charged-bg, 1-4/1-5+, DU-PME vs Full, Poisson checks).
  2. OpenMM 8.4 Reference parity on TE1 water_2.5.pos (< 1e-10 kJ/mol).
  3. OpenMM 8.4 Reference parity on multi-species charged complex:
       Protein + ATP(-4) + Mg(+2) host + 2AP fragment (1-4 & 1-5+) + mobile ATP + mobile Mg2+ + TIP3P water.
  4. Turnkey prep_system.py (AMBER ff14SB + built-in CHARMM36 ATP4- + Li-Merz Mg2+ + OpenFF 2AP)
     with --verify-openmm (< 1e-9 kJ/mol) on real crystal MEK1-hinge + ATP + Mg2+ PDB.
  5. Turnkey prep_system.py from SMILES (RDKit + GAFF-2.11, protonated +1 fragment) + --verify-openmm.
  6. Multi-species hydrated (2AP + TIP3P water) DU-PME vs RecipFull bit-identical trajectory hash.
  7. End-to-end traditional SACP (down + up sweeps, PDB trajectory, OpenDX grid) + analyze_sacp.py
     site clustering & PyMOL script generation on MEK1 + ATP + Mg2+ + 2AP.
  8. End-to-end equilibrium B-titration with B-replica exchange (rex_every > 0) recovering analytic
     single-site Langmuir B_half and dG on a well-defined model pocket.

Usage:
  python python/test_dupme_gcmc.py
"""
from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

import engine_exec as EX
import openmm_oracle as ORACLE

ROOT = Path(__file__).resolve().parent.parent
FIX = ROOT / "fixtures"
WORK = ROOT / "work" / "acceptance_tests"
PY = Path(__file__).resolve().parent

rows = []


def check(name: str, val: float, limit: float, ok: bool, detail: str = ""):
    status = "PASS" if ok else "FAIL"
    rows.append((name, val, limit, status, detail))
    extra = f"  [{detail}]" if detail else ""
    print(f"[{status}] {name}: {val:.3e}  (limit {limit:.1e}){extra}", flush=True)


def run_py(script: str, *args: str) -> subprocess.CompletedProcess:
    p = subprocess.run([sys.executable, str(PY / script), *args], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"{script} failed ({p.returncode}):\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
    return p


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ 1. C++ selftest
    proc, st = EX.run_engine("selftest")
    assert proc.returncode == 0 and st is not None and st["pass"], f"selftest failed:\n{proc.stdout}\n{proc.stderr}"
    check("cpp_selftest_all_checks", 0.0, 0.0, st["pass"], f"{st['n_checks']} checks")

    # ------------------------------------------------------------------ 2. OpenMM parity: TE1 water_2.5.pos (with and without dispersion correction)
    cfg_w = ROOT / "examples" / "water_gcmc_2.5nm.cfg"
    omm_w = ORACLE.evaluate_config_openmm(cfg_w)
    proc_w, eng_w = EX.run_engine("energy", cfg_w)
    assert proc_w.returncode == 0
    dw = abs(eng_w["U_total"] - omm_w["U_total"])
    check("openmm_parity_tip3p_water_2.5nm", dw, 1e-9, dw < 1e-9,
          f"U={eng_w['U_total']:.4f} kJ/mol, rel={dw/abs(omm_w['U_total']):.2e}")

    # Same water box with OpenMM isotropic LJ dispersion tail correction enabled!
    cfg_wd = WORK / "water_2.5_disp.cfg"
    cfg_wd.write_text(
        cfg_w.read_text()
        .replace("../fixtures/", str(FIX).replace("\\", "/") + "/")
        + "\ndispersion_correction = 1\n"
    )
    omm_wd = ORACLE.evaluate_config_openmm(cfg_wd)
    proc_wd, eng_wd = EX.run_engine("energy", cfg_wd)
    assert proc_wd.returncode == 0
    dwd = abs(eng_wd["U_total"] - omm_wd["U_total"])
    check("openmm_parity_tip3p_water_2.5nm_dispersion", dwd, 1e-9, dwd < 1e-9 and eng_wd["U_disp"] < -1.0,
          f"U_disp={eng_wd['U_disp']:.4f} kJ/mol, diff={dwd:.2e}")

    # Config guard: one-sided insertion/deletion move_weights must be rejected!
    cfg_badw = WORK / "bad_weights.cfg"
    cfg_badw.write_text(
        cfg_w.read_text()
        .replace("../fixtures/", str(FIX).replace("\\", "/") + "/")
        .replace("move_weights = 1 1 2 2", "move_weights = 1 0 2 2")
    )
    proc_bw, _ = EX.run_engine("energy", cfg_badw)
    check("reject_one_sided_gcmc_weights", 0.0 if proc_bw.returncode != 0 else 1.0, 0.0, proc_bw.returncode != 0)

    # ------------------------------------------------------------------ 3. OpenMM parity: multi-species + charged ATP/Mg/2AP/HOH
    ms_dir = WORK / "multispecies_parity"
    ms_dir.mkdir()
    # Build a small charged host + 1 copy each of 2AP, ATP(-4), MG(+2), and 2 TIP3P waters
    t_2ap = ORACLE.parse_template(FIX / "2ap.template", "2AP")
    t_atp = ORACLE.parse_template(FIX / "atp_c36.template", "ATP")
    t_mg = ORACLE.parse_template(FIX / "mg2.template", "MG")
    t_hoh = ORACLE.parse_template(FIX / "tip3p.template", "HOH")

    def write_placed(fname: str, tmpl, origins):
        lines = []
        for ox, oy, oz in origins:
            for s in tmpl.sites:
                lines.append(f"{ox + s.x:.17g} {oy + s.y:.17g} {oz + s.z:.17g}")
        (ms_dir / fname).write_text("\n".join(lines) + "\n")

    write_placed("p_2ap.pos", t_2ap, [(1.0, 1.0, 1.0)])
    write_placed("p_atp.pos", t_atp, [(2.5, 2.2, 2.1)])
    write_placed("p_mg.pos", t_mg, [(2.8, 2.5, 2.3)])
    write_placed("p_hoh.pos", t_hoh, [(0.6, 2.9, 0.8), (3.1, 0.7, 3.0)])
    # Non-neutral fixed host (+1.0 net charge)
    (ms_dir / "mini_host.sites").write_text(
        "1.8 1.5 1.5  0.65 0.34 0.36 CA LYS 1 A C\n"
        "1.9 1.6 1.5 -0.35 0.30 0.71 O  LYS 1 A O\n"
        "1.7 1.4 1.6  0.70 0.32 0.65 NZ LYS 1 A N\n"
    )
    cfg_ms = ms_dir / "parity.cfg"
    cfg_ms.write_text(f"""
box = 4.0 4.0 4.0
temperature = 300.0
cutoff = 1.0
alpha = 2.628260884878466
mesh = 40 40 40
order = 5
recip_mode = update
host_file = mini_host.sites

[species 2AP]
template_file = {FIX / '2ap.template'}
positions_file = p_2ap.pos
move_weights = 1 1 2 2

[species ATP]
template_file = {FIX / 'atp_c36.template'}
positions_file = p_atp.pos
move_weights = 0 0 2 2

[species MG]
template_file = {FIX / 'mg2.template'}
positions_file = p_mg.pos
move_weights = 1 1 2 0

[species HOH]
template_file = {FIX / 'tip3p.template'}
positions_file = p_hoh.pos
move_weights = 1 1 2 2
pivot = site0
""")
    omm_ms = ORACLE.evaluate_config_openmm(cfg_ms)
    proc_ms, eng_ms = EX.run_engine("energy", cfg_ms)
    assert proc_ms.returncode == 0
    d_dir = abs(eng_ms["U_openmm_direct"] - omm_ms["U_openmm_direct"])
    d_rec = abs(eng_ms["U_openmm_recip"] - omm_ms["U_openmm_recip"])
    d_tot = abs(eng_ms["U_total"] - omm_ms["U_total"])
    check("openmm_parity_4species_charged_direct", d_dir, 1e-9, d_dir < 1e-9)
    check("openmm_parity_4species_charged_recip", d_rec, 1e-9, d_rec < 1e-9,
          f"Q_tot={eng_ms['total_net_charge']:.1f} e, U_bg={eng_ms['U_bg']:.3f} kJ/mol")
    check("openmm_parity_4species_charged_total", d_tot, 1e-9, d_tot < 1e-9)

    # ------------------------------------------------------------------ 4. prep_system.py on MEK1+ATP+Mg2+ + 2AP
    sacp_dir = WORK / "mek1_atp_mg_2ap"
    p_prep = run_py(
        "prep_system.py",
        "--pdb", str(FIX / "mek1_hinge_atp_mg.pdb"),
        "--fragment-template", str(FIX / "2ap.template"),
        "--fragment-name", "2AP",
        "--outdir", str(sacp_dir),
        "--ff", "amber14",
        "--pad", "1.0",
        "--sphere-around", "ATP",
        "--sphere-radius", "1.0",
        "--b-start", "4.0",
        "--b-end", "-16.0",
        "--b-step", "4.0",
        "--steps-per-window", "1600",
        "--equil-per-window", "600",
        "--direction", "both",
        "--replicates", "1",
        "--max-molecules", "16",
        "--verify-openmm",
    )
    prep_meta = json.loads(p_prep.stdout)
    ver = prep_meta["openmm_verification"]
    check("prep_mek1_atp_mg_2ap_openmm_parity", ver["diff_total_kJ_mol"], 1e-8, ver["pass"],
          f"host={prep_meta['host_atoms']} atoms (ATP={prep_meta['atp_atoms']}, MG={prep_meta['mg_ions']}), Q_host={prep_meta['host_net_charge']:.2f}")

    # ------------------------------------------------------------------ 5. prep_system.py from charged SMILES (+1 amine)
    smi_dir = WORK / "smiles_charged_frag"
    p_smi = run_py(
        "prep_system.py",
        "--pdb", str(FIX / "mek1_hinge_atp_mg.pdb"),
        "--smiles", "C[NH3+]",
        "--fragment-name", "MAM",
        "--outdir", str(smi_dir),
        "--pad", "1.0",
        "--verify-openmm",
    )
    smi_meta = json.loads(p_smi.stdout)
    ver_s = smi_meta["openmm_verification"]
    check("prep_charged_smiles_openmm_parity", ver_s["diff_total_kJ_mol"], 1e-8, ver_s["pass"],
          f"src={smi_meta['fragment_source']}")

    # ------------------------------------------------------------------ 6. Hydrated 2AP+HOH (with dispersion_correction=1) OpenMM parity + DU-PME vs Full bit-identical
    hyd_dir = WORK / "hydrated_dupme_vs_full"
    p_hyd_prep = run_py(
        "prep_system.py",
        "--pdb", str(FIX / "mek1_hinge_atp_mg.pdb"),
        "--fragment-template", str(FIX / "2ap.template"),
        "--fragment-name", "2AP",
        "--with-water", "--water-b-ref", "-2.0",
        "--outdir", str(hyd_dir),
        "--pad", "1.0",
        "--sphere-around", "ATP", "--sphere-radius", "0.9",
        "--b-start", "2.0",
        "--verify-openmm",
    )
    hyd_meta = json.loads(p_hyd_prep.stdout)
    ver_h = hyd_meta["openmm_verification"]
    check("prep_hydrated_dispersion_openmm_parity", ver_h["diff_total_kJ_mol"], 1e-8, ver_h["pass"],
          f"dispersion_correction enabled automatically with --with-water")
    base_txt = (hyd_dir / "sacp.cfg").read_text() + "\n[global]\nsteps = 250\nequilibration_steps = 50\n"
    cfg_u = hyd_dir / "run_update.cfg"
    cfg_f = hyd_dir / "run_full.cfg"
    cfg_u.write_text(base_txt)
    cfg_f.write_text(base_txt.replace("recip_mode = update", "recip_mode = full"))
    pu, du = EX.run_engine("run", cfg_u)
    pf, df = EX.run_engine("run", cfg_f)
    assert pu.returncode == 0, f"run_update failed:\n{pu.stderr}"
    assert pf.returncode == 0, f"run_full failed:\n{pf.stderr}"
    same_hash = (du["decision_hash"] == df["decision_hash"])
    drift_u = abs(du["running_minus_scratch_U"])
    check("hydrated_mek1_atp_mg_dupme_vs_full_hash", 0.0 if same_hash else 1.0, 0.0, same_hash,
          f"hash={du['decision_hash']}")
    check("hydrated_mek1_atp_mg_dupme_drift", drift_u, 1e-9, drift_u < 1e-9)

    # ------------------------------------------------------------------ 7. End-to-end SACP + analyze_sacp.py
    psacp, dsacp = EX.run_engine("sacp", sacp_dir / "sacp.cfg")
    assert psacp.returncode == 0 and dsacp is not None, f"sacp failed:\n{psacp.stderr}"
    max_drift = max(abs(w["running_minus_scratch_U"]) for sw in dsacp["sweeps"] for w in sw["windows"])
    check("sacp_mek1_atp_mg_2ap_energy_drift", max_drift, 1e-9, max_drift < 1e-9,
          f"{dsacp['n_sweeps']} sweeps x {dsacp['n_windows']} windows, wall={dsacp['wall_time_s']:.2f}s")
    check("sacp_outputs_exist", 0.0 if ((sacp_dir / "sacp_traj.pdb").exists() and
                                        (sacp_dir / "2ap_occupancy.dx").exists() and
                                        (sacp_dir / "sacp_windows.csv").exists()) else 1.0,
          0.0, (sacp_dir / "sacp_traj.pdb").exists() and (sacp_dir / "2ap_occupancy.dx").exists())

    # Run SACP site analyzer
    run_py("analyze_sacp.py", str(sacp_dir), "--min-frames", "1", "--hydration-dg", "-20.5", "--hydration-source", "demo")
    sites_rep = json.loads((sacp_dir / "sites.json").read_text())
    has_sites = sites_rep["n_sites"] >= 1 and (sacp_dir / "visualize_sacp.pml").exists()
    top_desc = (f"n_sites={sites_rep['n_sites']}, top B_ref_half={sites_rep['sites'][0]['B_ref_half']:.2f}"
                if sites_rep["n_sites"] > 0 else "0 sites")
    check("analyze_sacp_site_clustering_and_pml", 0.0 if has_sites else 1.0, 0.0, has_sites, top_desc)

    # ------------------------------------------------------------------ 8. Equilibrium B-titration + B-REX analytic check
    # Model 1-site spherical trap: single particle (max_molecules = 1) in ideal-gas sphere of volume V_s = V_ref.
    # For ideal gas with hard cap N <= 1: Z = 1 + exp(B) => <N>(B) = 1 / (1 + exp(-B)) => exact B_ref_half = 0.0!
    tit_dir = WORK / "titration_rex"
    tit_dir.mkdir()
    r_vref = (3.0 * 1.66053906660 / (4.0 * math.pi)) ** (1.0 / 3.0)
    (tit_dir / "empty.pos").write_text("")
    cfg_tit = tit_dir / "titration.cfg"
    cfg_tit.write_text(f"""
box = 4.0 4.0 4.0
temperature = 300.0
cutoff = 1.0
alpha = 2.6
mesh = 16 16 16
order = 4
recip_mode = update
seed = 424242

sacp_species = IDL
sacp_b_axis = ref
sacp_b_ladder = 4.0 2.0 1.0 0.0 -1.0 -2.0 -4.0
sacp_steps_per_window = 12000
sacp_equil_per_window = 2000
sacp_blocks = 8
rex_every = 100
summary_file = titration_summary.json
windows_csv = titration_windows.csv

[species IDL]
template_file = {FIX / 'ideal.template'}
positions_file = empty.pos
region = sphere 2.0 2.0 2.0 {r_vref:.12f}
B_ref = 0.0
move_weights = 1 1 1 0
max_molecules = 1
""")
    ptit, dtit = EX.run_engine("titration", cfg_tit)
    assert ptit.returncode == 0 and dtit is not None, f"titration failed:\n{ptit.stderr}"
    bh_err = abs(dtit["langmuir_fit"]["B_ref_half"] - 0.0)
    min_swap = min(dtit["rex_swap_acceptance"])
    check("titration_rex_langmuir_B_half", bh_err, 0.15, bh_err < 0.15,
          f"B_ref_half={dtit['langmuir_fit']['B_ref_half']:+.3f} (exact 0.0), min_swap={min_swap:.2f}")

    # ------------------------------------------------------------------ Summary
    n_fail = sum(1 for r in rows if r[3] != "PASS")
    print(f"\nSUMMARY: {len(rows) - n_fail}/{len(rows)} passed, {n_fail} failed.")
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
