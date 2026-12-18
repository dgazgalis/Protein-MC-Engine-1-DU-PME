"""Turnkey preparation CLI for Protein + ATP + Mg2+ + Fragment (+ optional Water) SACP/titration.

Supports:
  1. PDB complex containing Protein + ATP + Mg2+ (built-in AMBER ff14SB / CHARMM36 + built-in
     verified ATP4- & Li-Merz Mg2+ + optional custom --atp-xml / --mg-xml), plus a fragment
     from OpenMM XML (--fragment + --fragment-xml), hardcoded .template (--fragment-template),
     or SDF/MOL2/PDB/SMILES via RDKit + GAFF-2.11!
  2. Direct OpenMM System XML import (--openmm-system host_system.xml --pdb host.pdb) for 100%
     custom force fields (AMBER/tleap, OpenFF, Espaloma, CHARMM-GUI, etc.).

Automatically computes padded orthorhombic box, OpenMM-matched Ewald alpha & 5-smooth PME mesh,
writes host.sites, host.pdb, templates, sacp.cfg, titration.cfg, and optionally verifies exact
OpenMM Reference-platform energy parity (< 1e-9 kJ/mol).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

try:
    import openmm as mm
    from openmm import app, unit
except ImportError:
    mm = None  # type: ignore[assignment]
    app = None  # type: ignore[assignment]
    unit = None  # type: ignore[assignment]


def _require_openmm() -> None:
    if mm is None:
        raise ImportError(
            "OpenMM is required for dupme-prep. Install via conda/mamba "
            "(`mamba install -c conda-forge openmm`) or `pip install 'dupme-gcmc[prep]'`."
        )

from . import builtin_params as BP
from . import engine_exec as EX
from . import fixture_path
from . import openmm_oracle as ORACLE


def next_5smooth(n: int) -> int:
    n = max(8, int(n))
    while True:
        x = n
        for p in (2, 3, 5):
            while x % p == 0:
                x //= p
        if x == 1:
            return n
        n += 1


def openmm_pme_defaults(box: Tuple[float, float, float], cutoff: float, tol: float = 5e-4) -> Tuple[float, Tuple[int, int, int]]:
    """OpenMM's exact default PME alpha and 5-smooth mesh formula for ewaldErrorTolerance=tol."""
    alpha = math.sqrt(-math.log(2.0 * tol)) / cutoff
    mesh = tuple(next_5smooth(math.ceil(2.0 * alpha * L / (3.0 * (tol ** 0.2)))) for L in box)
    return alpha, mesh  # type: ignore


def _filter_pdb_residues(pdb_path: Path, keep_predicate) -> Tuple[app.Topology, List[mm.Vec3]]:
    _require_openmm()
    pdb = app.PDBFile(str(pdb_path))
    mod = app.Modeller(pdb.topology, pdb.positions)
    to_delete = [r for r in mod.topology.residues() if not keep_predicate(r)]
    if to_delete:
        mod.delete(to_delete)
    return mod.topology, mod.positions


STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "CYX", "GLN", "GLU", "GLY", "HIS", "HID", "HIE", "HIP",
    "HSD", "HSE", "HSP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "ACE", "NME", "NHE",
}
WATER_NAMES = {"HOH", "WAT", "TIP3", "SOL"}


def parameterize_host_from_pdb(
    pdb_path: Path,
    ff_name: str = "amber14",
    atp_xml: Optional[Path] = None,
    mg_xml: Optional[Path] = None,
    add_hydrogens: bool = False,
    keep_waters: bool = False,
    strip_resnames: Optional[List[str]] = None,
) -> List[Dict[str, object]]:
    """Parameterize Protein + ATP + Mg2+ (+ optional waters) from a PDB into host site dicts."""
    _require_openmm()
    strip_set = set(strip_resnames or [])
    pdb = app.PDBFile(str(pdb_path))

    # Classify residues
    protein_res, atp_res, mg_res, water_res, other_res = [], [], [], [], []
    for r in pdb.topology.residues():
        rn = r.name.strip().upper()
        if rn in strip_set:
            continue
        if rn in STANDARD_AA:
            protein_res.append(r.index)
        elif rn in ("ATP", "ADP"):
            atp_res.append((r.index, rn))
        elif rn in ("MG", "MG2"):
            mg_res.append(r.index)
        elif rn in WATER_NAMES:
            if keep_waters:
                water_res.append(r.index)
        else:
            other_res.append((r.index, rn))

    if other_res:
        names = sorted({rn for _, rn in other_res})
        print(f"[prep] skipping unrecognized/ligand host residues: {names}", flush=True)

    host_atoms: List[Dict[str, object]] = []

    def append_topology_params(top: app.Topology, pos, params: List[Tuple[float, float, float]]):
        pos_nm = pos.value_in_unit(unit.nanometer)
        for atom, (q, sig, eps) in zip(top.atoms(), params):
            p = pos_nm[atom.index]
            el = atom.element.symbol if atom.element is not None else atom.name[0]
            host_atoms.append({
                "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
                "q": float(q), "sigma": float(sig), "eps": float(eps),
                "atom_name": atom.name.strip(),
                "res_name": atom.residue.name.strip(),
                "res_id": int(atom.residue.id) if str(atom.residue.id).lstrip("-").isdigit() else atom.residue.index + 1,
                "chain": (atom.residue.chain.id.strip() or "A")[0],
                "element": el,
            })

    # 1. Protein (+ crystallographic waters if requested)
    if protein_res or water_res:
        keep_idx = set(protein_res) | set(water_res)
        top_p, pos_p = _filter_pdb_residues(pdb_path, lambda r: r.index in keep_idx)
        ff_files = (["charmm36.xml", "charmm36/water.xml"] if ff_name == "charmm36"
                    else ["amber14/protein.ff14SB.xml", "amber14/tip3p.xml"])
        ff = app.ForceField(*ff_files)
        if add_hydrogens:
            mod = app.Modeller(top_p, pos_p)
            mod.addHydrogens(ff)
            top_p, pos_p = mod.topology, mod.positions
        sys_p = ff.createSystem(top_p, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
        par_p, _, _ = BP.extract_openmm_nonbonded(sys_p)
        append_topology_params(top_p, pos_p, par_p)

    # 2. ATP / ADP residues
    if atp_res:
        atp_idx = {idx for idx, _ in atp_res}
        top_a, pos_a = _filter_pdb_residues(pdb_path, lambda r: r.index in atp_idx)
        if atp_xml is not None:
            ff_a = app.ForceField(str(atp_xml))
            if add_hydrogens:
                mod = app.Modeller(top_a, pos_a)
                mod.addHydrogens(ff_a)
                top_a, pos_a = mod.topology, mod.positions
            sys_a = ff_a.createSystem(top_a, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
            par_a, _, _ = BP.extract_openmm_nonbonded(sys_a)
            append_topology_params(top_a, pos_a, par_a)
        else:
            # Built-in verified CHARMM36 ATP4- / ADP3- from OpenMM 8.4 (completes missing H + bonds!)
            ff_c36 = app.ForceField("charmm36.xml")
            for rn in sorted({rnm for _, rnm in atp_res}):
                top_a, pos_a = BP.complete_nucleotide_topology(top_a, pos_a, resname=rn)
            sys_a = ff_c36.createSystem(top_a, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
            par_a, _, _ = BP.extract_openmm_nonbonded(sys_a)
            append_topology_params(top_a, pos_a, par_a)

    # 3. Mg2+ ions
    if mg_res:
        mg_idx = set(mg_res)
        top_m, pos_m = _filter_pdb_residues(pdb_path, lambda r: r.index in mg_idx)
        if mg_xml is not None:
            ff_m = app.ForceField(str(mg_xml))
            sys_m = ff_m.createSystem(top_m, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
            par_m, _, _ = BP.extract_openmm_nonbonded(sys_m)
            append_topology_params(top_m, pos_m, par_m)
        else:
            mg_p = BP.get_mg_params(ff_name)
            pos_nm = pos_m.value_in_unit(unit.nanometer)
            for atom in top_m.atoms():
                p = pos_nm[atom.index]
                host_atoms.append({
                    "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
                    "q": mg_p.q, "sigma": mg_p.sigma, "eps": mg_p.eps,
                    "atom_name": "MG",
                    "res_name": "MG",
                    "res_id": int(atom.residue.id) if str(atom.residue.id).lstrip("-").isdigit() else atom.residue.index + 1,
                    "chain": (atom.residue.chain.id.strip() or "M")[0],
                    "element": "MG",
                })

    if not host_atoms:
        raise RuntimeError(f"No protein/ATP/Mg2+ host atoms found in {pdb_path}")
    return host_atoms


def parameterize_host_from_openmm_xml(sys_xml: Path, pdb_path: Path) -> List[Dict[str, object]]:
    """Direct OpenMM System XML + PDB importer for 100% custom force fields."""
    _require_openmm()
    system = mm.XmlSerializer.deserialize(sys_xml.read_text())
    pdb = app.PDBFile(str(pdb_path))
    params, _, _ = BP.extract_openmm_nonbonded(system)
    pos_nm = pdb.positions.value_in_unit(unit.nanometer)
    if len(params) != len(pos_nm):
        raise RuntimeError(f"OpenMM System has {len(params)} particles but PDB has {len(pos_nm)} atoms")
    out = []
    for atom, (q, sig, eps) in zip(pdb.topology.atoms(), params):
        p = pos_nm[atom.index]
        el = atom.element.symbol if atom.element is not None else atom.name[0]
        out.append({
            "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
            "q": float(q), "sigma": float(sig), "eps": float(eps),
            "atom_name": atom.name.strip(),
            "res_name": atom.residue.name.strip(),
            "res_id": int(atom.residue.id) if str(atom.residue.id).lstrip("-").isdigit() else atom.residue.index + 1,
            "chain": (atom.residue.chain.id.strip() or "A")[0],
            "element": el,
        })
    return out


def parameterize_fragment_from_openmm(
    frag_pdb: Path,
    frag_xml: Optional[Path] = None,
    frag_sys_xml: Optional[Path] = None,
    name: str = "FRG",
    exclude_all_intra: bool = False,
) -> Dict[str, object]:
    _require_openmm()
    pdb = app.PDBFile(str(frag_pdb))
    if frag_sys_xml is not None:
        system = mm.XmlSerializer.deserialize(frag_sys_xml.read_text())
    elif frag_xml is not None:
        ff = app.ForceField(str(frag_xml))
        system = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
    else:
        raise ValueError("Need frag_xml or frag_sys_xml")

    params, exceptions, _ = BP.extract_openmm_nonbonded(system)
    pos_nm = np.array([[p[0], p[1], p[2]] for p in pdb.positions.value_in_unit(unit.nanometer)], dtype=float)
    pos_nm -= pos_nm.mean(axis=0)
    sites = []
    for atom, p, (q, sig, eps) in zip(pdb.topology.atoms(), pos_nm, params):
        el = atom.element.symbol if atom.element is not None else atom.name[0]
        sites.append({
            "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
            "q": float(q), "sigma": float(sig), "eps": float(eps),
            "atom_name": atom.name.strip(),
            "element": el,
        })
    return {
        "name": name,
        "charge_source": str(frag_sys_xml or frag_xml),
        "exclude_all_intra": exclude_all_intra,
        "sites": sites,
        "exceptions": exceptions,
    }


def write_host_files(outdir: Path, host_atoms: List[Dict[str, object]], box: Tuple[float, float, float]) -> Tuple[Path, Path]:
    sites_path = outdir / "host.sites"
    pdb_path = outdir / "host.pdb"

    s_lines = ["# x(nm) y(nm) z(nm) q(e) sigma(nm) epsilon(kJ/mol) atom_name res_name res_id chain element"]
    p_lines = [
        f"CRYST1{box[0]*10:9.3f}{box[1]*10:9.3f}{box[2]*10:9.3f}  90.00  90.00  90.00 P 1           1"
    ]
    for i, a in enumerate(host_atoms, start=1):
        s_lines.append(
            f"{a['x']:.17g} {a['y']:.17g} {a['z']:.17g} "
            f"{a['q']:.17g} {a['sigma']:.17g} {a['eps']:.17g} "
            f"{a['atom_name']} {a['res_name']} {a['res_id']} {a['chain']} {a['element']}"
        )
        an = a["atom_name"][:4]
        an_pad = f" {an:<3s}" if len(an) < 4 else an
        rn = a["res_name"][:3].rjust(3)
        rec = "HETATM" if a["res_name"] in ("ATP", "ADP", "MG", "HOH", "WAT") else "ATOM  "
        p_lines.append(
            f"{rec}{i % 100000:5d} {an_pad} {rn} {a['chain']}{int(a['res_id']) % 10000:4d}    "
            f"{a['x']*10:8.3f}{a['y']*10:8.3f}{a['z']*10:8.3f}{1.0:6.2f}{a['q']:6.2f}          {a['element'][:2]:>2s}"
        )
    p_lines.append("END")
    sites_path.write_text("\n".join(s_lines) + "\n")
    pdb_path.write_text("\n".join(p_lines) + "\n")
    return sites_path, pdb_path


def main():
    ap = argparse.ArgumentParser(description="Prepare Protein + ATP + Mg2+ + Fragment for dupme_gcmc SACP / titration")
    ap.add_argument("--outdir", type=Path, required=True)
    # Host inputs
    ap.add_argument("--pdb", type=Path, required=True, help="PDB containing Protein (+ optional ATP/Mg2+)")
    ap.add_argument("--extra-host-pdb", type=Path, nargs="*", default=[],
                    help="Optional extra PDB files (e.g. separate ATP.pdb or MG.pdb) merged into the fixed host")
    ap.add_argument("--openmm-system", type=Path, default=None, help="Optional pre-built OpenMM System XML for host")
    ap.add_argument("--ff", choices=["amber14", "charmm36"], default="amber14")
    ap.add_argument("--atp-xml", type=Path, default=None, help="Optional custom OpenMM ForceField XML for ATP")
    ap.add_argument("--mg-xml", type=Path, default=None, help="Optional custom OpenMM ForceField XML for Mg2+")
    ap.add_argument("--add-hydrogens", action="store_true", help="Add missing hydrogens to protein/ATP via OpenMM Modeller")
    ap.add_argument("--keep-waters", action="store_true", help="Keep crystallographic waters as part of the fixed host")
    ap.add_argument("--strip-resnames", nargs="*", default=[], help="Residue names in PDB to exclude from host (e.g. co-crystal ligand)")

    # Fragment inputs (pick one)
    ap.add_argument("--fragment-name", default="FRG", help="3-letter species name for fragment")
    ap.add_argument("--fragment-template", type=Path, default=None, help="Pre-made dupme_gcmc .template file")
    ap.add_argument("--fragment", type=Path, default=None, help="Fragment PDB / SDF / MOL2 file")
    ap.add_argument("--fragment-xml", type=Path, default=None, help="OpenMM ForceField XML for fragment (used with --fragment PDB)")
    ap.add_argument("--fragment-system", type=Path, default=None, help="Pre-built OpenMM System XML for fragment")
    ap.add_argument("--smiles", type=str, default=None, help="Fragment SMILES (parameterized via RDKit + GAFF-2.11)")
    ap.add_argument("--charge-model", choices=["mmff94", "gasteiger"], default="mmff94")
    ap.add_argument("--exclude-all-intra", action="store_true", help="Exclude all intramolecular fragment pairs (rigid TE1 mode)")

    # Optional co-solvent water species
    ap.add_argument("--with-water", action="store_true", help="Include TIP3P water as a second GCMC species")
    ap.add_argument("--water-b-ref", type=float, default=-9.95, help="Water reservoir B_ref (kT) when --with-water is set")
    ap.add_argument("--dispersion-correction", dest="dispersion_correction", action="store_true", default=None,
                    help="Enable OpenMM isotropic LJ dispersion tail correction (default: enabled automatically with --with-water)")
    ap.add_argument("--no-dispersion-correction", dest="dispersion_correction", action="store_false",
                    help="Disable LJ dispersion tail correction even with --with-water")

    # Box / PME / Region / SACP settings
    ap.add_argument("--pad", type=float, default=1.2, help="Box padding around host on each side (nm)")
    ap.add_argument("--cutoff", type=float, default=1.0, help="Direct-space cutoff (nm)")
    ap.add_argument("--temperature", type=float, default=300.0, help="Temperature (K)")
    ap.add_argument("--sphere-around", type=str, default=None,
                    help="Restrict GCMC to sphere around 'ATP', 'MG', or 'cx,cy,cz' (in original PDB nm)")
    ap.add_argument("--sphere-radius", type=float, default=1.2, help="Spherical GCMC region radius (nm)")
    ap.add_argument("--b-start", type=float, default=0.0, help="SACP starting B_ref (kT)")
    ap.add_argument("--b-end", type=float, default=-40.0, help="SACP ending B_ref (kT)")
    ap.add_argument("--b-step", type=float, default=2.0, help="SACP step size in B_ref (kT)")
    ap.add_argument("--steps-per-window", type=int, default=50000)
    ap.add_argument("--equil-per-window", type=int, default=25000)
    ap.add_argument("--direction", choices=["down", "up", "both"], default="both")
    ap.add_argument("--replicates", type=int, default=1)
    ap.add_argument("--max-molecules", type=int, default=150)
    ap.add_argument("--verify-openmm", action="store_true", help="Verify exact energy parity against OpenMM Reference")
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    # 1. Host parameterization
    if args.openmm_system is not None:
        host_atoms = parameterize_host_from_openmm_xml(args.openmm_system, args.pdb)
    else:
        host_atoms = parameterize_host_from_pdb(
            args.pdb, ff_name=args.ff, atp_xml=args.atp_xml, mg_xml=args.mg_xml,
            add_hydrogens=args.add_hydrogens, keep_waters=args.keep_waters,
            strip_resnames=args.strip_resnames,
        )
        for extra_p in args.extra_host_pdb:
            host_atoms.extend(parameterize_host_from_pdb(
                extra_p, ff_name=args.ff, atp_xml=args.atp_xml, mg_xml=args.mg_xml,
                add_hydrogens=args.add_hydrogens, keep_waters=args.keep_waters,
                strip_resnames=args.strip_resnames,
            ))

    # Shift host into centered orthorhombic box with padding
    xyz = np.array([[a["x"], a["y"], a["z"]] for a in host_atoms], dtype=float)
    mins = xyz.min(axis=0)
    maxs = xyz.max(axis=0)
    span = maxs - mins
    min_edge = 2.0 * args.cutoff + 0.4
    box = tuple(float(max(min_edge, span[i] + 2.0 * args.pad)) for i in range(3))
    shift = np.array([0.5 * box[i] - 0.5 * (mins[i] + maxs[i]) for i in range(3)], dtype=float)
    for a in host_atoms:
        a["x"] += float(shift[0])
        a["y"] += float(shift[1])
        a["z"] += float(shift[2])

    host_q = sum(a["q"] for a in host_atoms)
    atp_cnt = sum(1 for a in host_atoms if a["res_name"] in ("ATP", "ADP"))
    mg_cnt = sum(1 for a in host_atoms if a["res_name"] == "MG")
    write_host_files(args.outdir, host_atoms, box)

    # Optional spherical region center
    region_line = "region = box"
    if args.sphere_around is not None:
        tok = args.sphere_around.strip()
        if tok.upper() in ("ATP", "ADP", "MG"):
            sel = np.array([[a["x"], a["y"], a["z"]] for a in host_atoms if a["res_name"] == tok.upper()])
            if len(sel) == 0:
                raise RuntimeError(f"--sphere-around {tok}: no atoms with residue name {tok} in host")
            c = sel.mean(axis=0)
        else:
            c0 = np.array([float(v) for v in tok.split(",")], dtype=float)
            c = c0 + shift
        region_line = f"region = sphere {c[0]:.6f} {c[1]:.6f} {c[2]:.6f} {args.sphere_radius:.6f}"

    # 2. Fragment parameterization
    frag_name = args.fragment_name[:3].upper()
    frag_tmpl_path = args.outdir / f"{frag_name.lower()}.template"
    if args.fragment_template is not None:
        frag_tmpl_path.write_text(args.fragment_template.read_text())
        frag_charge_src = str(args.fragment_template)
    elif args.fragment is not None and (args.fragment_xml is not None or args.fragment_system is not None):
        fdict = parameterize_fragment_from_openmm(
            args.fragment, frag_xml=args.fragment_xml, frag_sys_xml=args.fragment_system,
            name=frag_name, exclude_all_intra=args.exclude_all_intra,
        )
        BP.write_template_file(
            frag_tmpl_path, frag_name, fdict["sites"], fdict["exceptions"],
            exclude_all_intra=bool(fdict["exclude_all_intra"]),
            header_comment=f"Fragment {frag_name} from OpenMM ({fdict['charge_source']})",
        )
        frag_charge_src = str(fdict["charge_source"])
    elif args.fragment is not None or args.smiles is not None:
        fdict = BP.parameterize_fragment_rdkit(
            mol_path=args.fragment, smiles=args.smiles, name=frag_name,
            charge_model=args.charge_model, exclude_all_intra=args.exclude_all_intra,
        )
        BP.write_template_file(
            frag_tmpl_path, frag_name, fdict["sites"], fdict["exceptions"],
            exclude_all_intra=bool(fdict["exclude_all_intra"]),
            header_comment=f"Fragment {frag_name} via RDKit ({fdict['charge_source']}) + GAFF-2.11 LJ",
        )
        frag_charge_src = f"rdkit:{fdict['charge_source']}+gaff2"
    else:
        raise RuntimeError("Supply one of --fragment-template, --fragment, or --smiles")

    (args.outdir / "empty.pos").write_text("")

    # Optional water species
    water_block = ""
    if args.with_water:
        tip3p_src = fixture_path("tip3p.template")
        (args.outdir / "tip3p.template").write_text(tip3p_src.read_text())
        water_block = f"""
[species HOH]
template_file = tip3p.template
positions_file = empty.pos
{region_line}
B_ref = {args.water_b_ref}
move_weights = 1 1 2 2
max_translation = 0.02
max_rotation_deg = 20.0
max_molecules = 500
pivot = site0
"""

    alpha, mesh = openmm_pme_defaults(box, args.cutoff)
    pdb_every = max(100, (args.steps_per_window - args.equil_per_window) // 8)
    use_disp = bool(args.with_water) if args.dispersion_correction is None else bool(args.dispersion_correction)

    common_header = f"""# Generated by dupme_gcmc/python/prep_system.py
box = {box[0]:.6f} {box[1]:.6f} {box[2]:.6f}
temperature = {args.temperature:.2f}
cutoff = {args.cutoff:.4f}
alpha = {alpha:.15g}
mesh = {mesh[0]} {mesh[1]} {mesh[2]}
order = 5

recip_mode = update
refresh_every = 8
pending_age_limit = 32
pending_capacity = 16384
dispersion_correction = {1 if use_disp else 0}

host_file = host.sites
host_pdb = host.pdb
seed = 20261214
"""

    species_block = f"""
[species {frag_name}]
template_file = {frag_tmpl_path.name}
positions_file = empty.pos
final_positions = {frag_name.lower()}_final.pos
{region_line}
B_ref = {args.b_start}
move_weights = 1 1 2 2
max_translation = 0.05
max_rotation_deg = 25.0
max_molecules = {args.max_molecules}
pivot = com
gas_reference = auto
{water_block}"""

    sacp_cfg = common_header + f"""
sacp_species = {frag_name}
sacp_b_axis = ref
sacp_b_start = {args.b_start}
sacp_b_end = {args.b_end}
sacp_b_step = {args.b_step}
sacp_direction = {args.direction}
sacp_replicates = {args.replicates}
sacp_steps_per_window = {args.steps_per_window}
sacp_equil_per_window = {args.equil_per_window}
sacp_blocks = 8

summary_file = sacp_summary.json
windows_csv = sacp_windows.csv
pdb_file = sacp_traj.pdb
pdb_every = {pdb_every}
pdb_include_host = 0
grid_dx = {frag_name.lower()}_occupancy.dx
grid_spacing = 0.05
grid_species = {frag_name}
""" + species_block

    titration_cfg = common_header + f"""
sacp_species = {frag_name}
sacp_b_axis = ref
sacp_b_start = {args.b_start}
sacp_b_end = {args.b_end}
sacp_b_step = {args.b_step}
sacp_steps_per_window = {args.steps_per_window}
sacp_equil_per_window = {args.equil_per_window}
sacp_blocks = 8
rex_every = 500

summary_file = titration_summary.json
windows_csv = titration_windows.csv
""" + species_block

    (args.outdir / "sacp.cfg").write_text(sacp_cfg)
    (args.outdir / "titration.cfg").write_text(titration_cfg)

    meta = {
        "source_pdb": str(args.pdb),
        "ff": args.ff,
        "host_atoms": len(host_atoms),
        "host_net_charge": host_q,
        "atp_atoms": atp_cnt,
        "mg_ions": mg_cnt,
        "box_nm": list(box),
        "shift_nm": shift.tolist(),
        "cutoff_nm": args.cutoff,
        "alpha_nm_inv": alpha,
        "mesh": list(mesh),
        "fragment_name": frag_name,
        "fragment_source": frag_charge_src,
        "region": region_line,
    }

    # Optional OpenMM Reference-platform energy verification with 1 placed fragment copy!
    if args.verify_openmm:
        tmpl = ORACLE.parse_template(frag_tmpl_path, frag_name)
        # Place 1 test copy near the corner of the padded box (guaranteed clash-free)
        test_origin = np.array([0.4, 0.4, 0.4], dtype=float)
        test_pos = [
            f"{test_origin[0] + s.x:.17g} {test_origin[1] + s.y:.17g} {test_origin[2] + s.z:.17g}"
            for s in tmpl.sites
        ]
        verify_pos = args.outdir / "_verify_frag.pos"
        verify_pos.write_text("\n".join(test_pos) + "\n")
        verify_cfg = args.outdir / "_verify.cfg"
        verify_cfg.write_text(sacp_cfg.replace("positions_file = empty.pos", "positions_file = _verify_frag.pos", 1))
        omm = ORACLE.evaluate_config_openmm(verify_cfg)
        proc, eng = EX.run_engine("energy", verify_cfg)
        verify_pos.unlink(missing_ok=True)
        verify_cfg.unlink(missing_ok=True)
        if proc.returncode != 0 or eng is None:
            raise RuntimeError(f"dupme_gcmc energy failed during verification:\n{proc.stderr}")
        diff_dir = abs(eng["U_openmm_direct"] - omm["U_openmm_direct"])
        diff_rec = abs(eng["U_openmm_recip"] - omm["U_openmm_recip"])
        diff_tot = abs(eng["U_total"] - omm["U_total"])
        scale = max(1.0, abs(omm["U_total"]))
        ok = (max(diff_dir, diff_rec, diff_tot) < 1e-8) or (max(diff_dir, diff_rec, diff_tot) / scale < 1e-11)
        meta["openmm_verification"] = {
            "diff_openmm_direct_kJ_mol": diff_dir,
            "diff_openmm_recip_kJ_mol": diff_rec,
            "diff_total_kJ_mol": diff_tot,
            "rel_total": diff_tot / scale,
            "pass": ok,
        }
        if not meta["openmm_verification"]["pass"]:
            raise RuntimeError(f"OpenMM verification FAILED: {meta['openmm_verification']}")

    (args.outdir / "prep_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
