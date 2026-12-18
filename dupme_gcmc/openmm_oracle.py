"""OpenMM Reference-platform energy oracle for dupme_gcmc configs.

Matches dupme_gcmc's exact Hamiltonian:
  - NonbondedForce with PME, setPMEParameters(alpha, Kx, Ky, Kz), plain cutoff
    (no switching function, no dispersion correction), Lorentz-Berthelot rules.
  - Supports fixed non-neutral host (protein + ATP + Mg2+) AND arbitrary multiple
    mobile species (neutral or charged, with all-excluded rigid mode OR explicit
    1-2/1-3/1-4 exceptions + 1-5+ intramolecular nonbonded pairs).

Host-host direct-space pairs are cancelled in O(N_host) by evaluating OpenMM on
(host + mobile) and subtracting group0(host_only), avoiding O(N_host^2) exception lists:
  - OpenMM group0(full) - group0(host_only) == dupme_gcmc U_openmm_direct
  - OpenMM group1(full)                     == dupme_gcmc U_openmm_recip
  - OpenMM total(full)  - group0(host_only) == dupme_gcmc U_total

Usage:
  python python/openmm_oracle.py path/to/run.cfg [--compare]
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

try:
    import openmm as mm
    from openmm import unit
except ImportError:
    mm = None  # type: ignore[assignment]
    unit = None  # type: ignore[assignment]


def _require_openmm() -> None:
    if mm is None:
        raise ImportError(
            "OpenMM is required for dupme-oracle. Install via conda/mamba "
            "(`mamba install -c conda-forge openmm`) or `pip install 'dupme-gcmc[prep]'`."
        )


@dataclass
class Site:
    x: float
    y: float
    z: float
    q: float
    sigma: float
    eps: float
    atom_name: str = ""
    element: str = ""


@dataclass
class IntraExcl:
    i: int
    j: int
    qprod: float
    sigma: float
    eps: float


@dataclass
class Template:
    name: str
    sites: List[Site] = field(default_factory=list)
    exclude_all_intra: bool = True
    exceptions: List[IntraExcl] = field(default_factory=list)


@dataclass
class ParsedConfig:
    box: Tuple[float, float, float]
    cutoff: float
    alpha: float
    mesh: Tuple[int, int, int]
    order: int
    host_file: Optional[Path]
    species: List[Dict[str, Optional[Path]]]
    dispersion_correction: bool = False


def parse_template(path: Path, fallback_name: str = "MOL") -> Template:
    tmpl = Template(name=fallback_name)
    intra_mode_set = False
    for raw in path.read_text().splitlines():
        line = raw.split("#")[0].strip()
        if not line:
            continue
        toks = line.split()
        if toks[0] == "name":
            tmpl.name = toks[1]
            continue
        if toks[0] == "intra_mode":
            tmpl.exclude_all_intra = toks[1] == "all_excluded"
            intra_mode_set = True
            continue
        if toks[0] == "excl":
            i, j = int(toks[1]), int(toks[2])
            if i > j:
                i, j = j, i
            tmpl.exceptions.append(IntraExcl(i, j, float(toks[3]), float(toks[4]), float(toks[5])))
            if not intra_mode_set:
                tmpl.exclude_all_intra = False
            continue
        vals = [float(v) for v in toks[:6]]
        an = toks[6] if len(toks) > 6 else f"A{len(tmpl.sites) + 1}"
        el = toks[7] if len(toks) > 7 else ""
        tmpl.sites.append(Site(*vals, atom_name=an, element=el))
    return tmpl


def parse_host(path: Path) -> List[Site]:
    out = []
    for raw in path.read_text().splitlines():
        line = raw.split("#")[0].strip()
        if not line:
            continue
        toks = line.split()
        vals = [float(v) for v in toks[:6]]
        out.append(Site(*vals))
    return out


def parse_positions(path: Path) -> np.ndarray:
    rows = []
    for raw in path.read_text().splitlines():
        line = raw.split("#")[0].strip()
        if not line:
            continue
        toks = line.split()
        rows.append([float(toks[0]), float(toks[1]), float(toks[2])])
    if not rows:
        return np.zeros((0, 3), dtype=float)
    return np.array(rows, dtype=float)


def parse_config(cfg_path: Path) -> ParsedConfig:
    cfg_dir = cfg_path.resolve().parent

    def res(p: str) -> Path:
        pp = Path(p)
        return pp if pp.is_absolute() else (cfg_dir / pp)

    box = (0.0, 0.0, 0.0)
    cutoff = 1.0
    alpha = 0.0
    mesh = (32, 32, 32)
    order = 5
    dispersion_correction = False
    host_file: Optional[Path] = None
    species: List[Dict[str, Optional[Path]]] = []
    legacy: Dict[str, Optional[Path]] = {"name": "MOL", "template_file": None, "positions_file": None}
    in_sp = False

    for raw in cfg_path.read_text().splitlines():
        line = raw.split("#")[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            inner = line[1:-1].strip().split()
            if inner[0] == "species":
                name = inner[1] if len(inner) > 1 else f"SP{len(species)}"
                species.append({"name": name, "template_file": None, "positions_file": None})
                in_sp = True
            elif inner[0] == "global":
                in_sp = False
            continue
        if "=" not in line:
            continue
        k, v = [x.strip() for x in line.split("=", 1)]
        if in_sp:
            if k == "template_file":
                species[-1]["template_file"] = res(v)
            elif k == "positions_file":
                species[-1]["positions_file"] = res(v)
            continue
        if k == "box":
            box = tuple(float(x) for x in v.split())
        elif k == "cutoff":
            cutoff = float(v)
        elif k == "alpha":
            alpha = float(v)
        elif k == "mesh":
            mesh = tuple(int(x) for x in v.split())
        elif k == "order":
            order = int(v)
        elif k == "dispersion_correction":
            dispersion_correction = int(v) != 0
        elif k == "host_file":
            host_file = res(v) if v else None
        elif k == "template_file":
            legacy["template_file"] = res(v)
        elif k == "positions_file":
            legacy["positions_file"] = res(v)

    if not species:
        species = [legacy]
    return ParsedConfig(box=box, cutoff=cutoff, alpha=alpha, mesh=mesh, order=order,
                        host_file=host_file, species=species,
                        dispersion_correction=dispersion_correction)


def _eval_openmm_system(
    box: Tuple[float, float, float],
    cutoff: float,
    alpha: float,
    mesh: Tuple[int, int, int],
    positions: List[Tuple[float, float, float]],
    params: List[Tuple[float, float, float]],
    exceptions: List[Tuple[int, int, float, float, float]],
    use_dispersion_correction: bool = False,
) -> Dict[str, float]:
    _require_openmm()
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(
        mm.Vec3(box[0], 0.0, 0.0), mm.Vec3(0.0, box[1], 0.0), mm.Vec3(0.0, 0.0, box[2])
    )
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(mm.NonbondedForce.PME)
    nb.setCutoffDistance(cutoff)
    nb.setPMEParameters(alpha, mesh[0], mesh[1], mesh[2])
    nb.setUseDispersionCorrection(use_dispersion_correction)
    nb.setUseSwitchingFunction(False)
    nb.setForceGroup(0)
    nb.setReciprocalSpaceForceGroup(1)

    for q, sig, eps in params:
        system.addParticle(1.0)
        nb.addParticle(q, sig, eps)
    for i, j, qprod, sig, eps in exceptions:
        nb.addException(i, j, qprod, sig, eps)

    system.addForce(nb)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions([mm.Vec3(x, y, z) for x, y, z in positions])
    g0 = ctx.getState(getEnergy=True, groups={0}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    g1 = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    tot = ctx.getState(getEnergy=True, groups={0, 1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    used = nb.getPMEParametersInContext(ctx)
    del ctx
    return {
        "group0": g0,
        "group1": g1,
        "total": tot,
        "alpha_used": used[0],
        "mesh_used": [int(x) for x in used[1:]],
    }


def evaluate_config_openmm(cfg_path: Path) -> Dict[str, object]:
    _require_openmm()
    cfg = parse_config(cfg_path)
    if cfg.order != 5:
        raise ValueError(f"OpenMM Reference PME uses B-spline order 5; config has order={cfg.order}")

    host = parse_host(cfg.host_file) if cfg.host_file else []

    host_pos = [(h.x, h.y, h.z) for h in host]
    host_par = [(h.q, h.sigma, h.eps) for h in host]

    full_pos = list(host_pos)
    full_par = list(host_par)
    full_exc: List[Tuple[int, int, float, float, float]] = []

    n_mol_total = 0
    for sp in cfg.species:
        assert sp["template_file"] is not None
        tmpl = parse_template(sp["template_file"], str(sp["name"]))
        pos_arr = parse_positions(sp["positions_file"]) if sp["positions_file"] else np.zeros((0, 3))
        ns = len(tmpl.sites)
        assert len(pos_arr) % ns == 0, f"positions count mismatch for {tmpl.name}"
        nmol = len(pos_arr) // ns
        n_mol_total += nmol
        for m in range(nmol):
            base = len(full_pos)
            for s in range(ns):
                p = pos_arr[m * ns + s]
                st = tmpl.sites[s]
                full_pos.append((float(p[0]), float(p[1]), float(p[2])))
                full_par.append((st.q, st.sigma, st.eps))
            if tmpl.exclude_all_intra:
                for i in range(ns):
                    for j in range(i + 1, ns):
                        full_exc.append((base + i, base + j, 0.0, 1.0, 0.0))
            else:
                for ex in tmpl.exceptions:
                    full_exc.append((base + ex.i, base + ex.j, ex.qprod, ex.sigma, ex.eps))

    # Handle empty system cleanly
    if not full_pos:
        return {
            "openmm_version": mm.__version__,
            "host_sites": 0,
            "n_molecules": 0,
            "U_openmm_direct": 0.0,
            "U_openmm_recip": 0.0,
            "U_total": 0.0,
            "host_direct_subtracted": 0.0,
        }

    # Exclude close host-host pairs (r < 0.28 nm, e.g. covalent bonds/angles) symmetrically in both
    # sys_full and sys_host so bonded LJ (~1e8 kJ/mol) cancels BEFORE floating-point subtraction
    # (exceptions only alter group0; group1 reciprocal mesh + self + bg is 100% unaffected).
    host_close_exc: List[Tuple[int, int, float, float, float]] = []
    if len(host_pos) > 1:
        from scipy.spatial import cKDTree

        h_arr = np.array(host_pos, dtype=float)
        # Wrap into [0, box) for periodic KDTree query
        b_arr = np.array(cfg.box, dtype=float)
        h_wrap = np.mod(h_arr, b_arr)
        tree = cKDTree(h_wrap, boxsize=b_arr)
        for i, j in tree.query_pairs(r=0.28):
            host_close_exc.append((int(i), int(j), 0.0, 1.0, 0.0))

    res_full = _eval_openmm_system(
        cfg.box, cfg.cutoff, cfg.alpha, cfg.mesh, full_pos, full_par, host_close_exc + full_exc,
        use_dispersion_correction=cfg.dispersion_correction,
    )
    host_direct = 0.0
    if host_pos:
        res_host = _eval_openmm_system(
            cfg.box, cfg.cutoff, cfg.alpha, cfg.mesh, host_pos, host_par, host_close_exc,
            use_dispersion_correction=cfg.dispersion_correction,
        )
        host_direct = res_host["group0"]

    return {
        "openmm_version": mm.__version__,
        "platform": "Reference",
        "host_sites": len(host_pos),
        "n_molecules": n_mol_total,
        "U_openmm_direct": res_full["group0"] - host_direct,
        "U_openmm_recip": res_full["group1"],
        "U_total": res_full["total"] - host_direct,
        "host_direct_subtracted": host_direct,
        "alpha_used": res_full["alpha_used"],
        "mesh_used": res_full["mesh_used"],
    }


def main():
    ap = argparse.ArgumentParser(description="OpenMM Reference-platform energy oracle for dupme_gcmc configs")
    ap.add_argument("config", type=Path)
    ap.add_argument("--compare", action="store_true", help="Also run dupme_gcmc energy and report diffs")
    args = ap.parse_args()

    omm = evaluate_config_openmm(args.config)
    if args.compare:
        from . import engine_exec as ex

        proc, eng = ex.run_engine("energy", args.config)
        if proc.returncode != 0 or eng is None:
            raise RuntimeError(f"dupme_gcmc energy failed:\n{proc.stderr}")
        out = {
            "openmm": omm,
            "dupme_gcmc": eng,
            "diff_openmm_direct": eng["U_openmm_direct"] - omm["U_openmm_direct"],
            "diff_openmm_recip": eng["U_openmm_recip"] - omm["U_openmm_recip"],
            "diff_total": eng["U_total"] - omm["U_total"],
        }
        print(json.dumps(out, indent=2))
    else:
        print(json.dumps(omm, indent=2))


if __name__ == "__main__":
    main()
