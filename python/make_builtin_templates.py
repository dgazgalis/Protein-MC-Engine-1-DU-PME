"""Regenerate built-in templates (mg2.template, 2ap.template, atp_c36.template) in fixtures/.

Usage:
  python python/make_builtin_templates.py [--atp-pdb path/to/complex_with_atp.pdb]
                                          [--frag-pdb path/to/2ap.pdb --frag-xml path/to/2ap.xml]
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
from openmm import app, unit

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dupme_gcmc import builtin_params as BP
from dupme_gcmc import prep_system as PS

FIX = ROOT / "fixtures"
PKG_FIX = ROOT / "dupme_gcmc" / "fixtures"


def _sync_to_pkg(path: Path) -> None:
    if PKG_FIX.is_dir():
        (PKG_FIX / path.name).write_text(path.read_text())


def make_mg2_template() -> None:
    mg = BP.get_mg_params("amber14")
    out = FIX / "mg2.template"
    BP.write_template_file(
        out,
        "MG",
        [{"x": 0.0, "y": 0.0, "z": 0.0, "q": mg.q, "sigma": mg.sigma, "eps": mg.eps, "atom_name": "MG", "element": "MG"}],
        [],
        exclude_all_intra=True,
        header_comment="Li-Merz 2013 12-6 CM Mg2+ for TIP3P (extracted from OpenMM amber14/tip3p.xml)",
    )
    _sync_to_pkg(out)
    print("Wrote", out)


def make_2ap_template(frag_pdb: Path | None, frag_xml: Path | None) -> None:
    out = FIX / "2ap.template"
    if frag_pdb is not None and frag_xml is not None:
        f = PS.parameterize_fragment_from_openmm(frag_pdb, frag_xml=frag_xml, name="2AP", exclude_all_intra=False)
        BP.write_template_file(
            out, "2AP", f["sites"], f["exceptions"], exclude_all_intra=False,
            header_comment="2-aminopyrimidine (2AP), 12 atoms, OpenMM XML (centered at COM, 1-2/1-3/1-4 exceptions)",
        )
    else:
        f = BP.parameterize_fragment_rdkit(smiles="Nc1ncccn1", name="2AP", exclude_all_intra=False)
        BP.write_template_file(
            out, "2AP", f["sites"], f["exceptions"], exclude_all_intra=False,
            header_comment="2-aminopyrimidine (2AP), 12 atoms, RDKit MMFF94 + GAFF-2.11",
        )
    _sync_to_pkg(out)
    print("Wrote", out)


def make_atp_template(atp_pdb: Path) -> None:
    pdb = app.PDBFile(str(atp_pdb))
    mod = app.Modeller(pdb.topology, pdb.positions)
    mod.delete([r for r in mod.topology.residues() if r.name.strip() != "ATP"])
    top_a, pos_a = BP.complete_nucleotide_topology(mod.topology, mod.positions, resname="ATP")
    ff = app.ForceField("charmm36.xml")
    sys_a = ff.createSystem(top_a, nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
    params, excls, _ = BP.extract_openmm_nonbonded(sys_a)
    pos_nm = np.array([[p[0], p[1], p[2]] for p in pos_a.value_in_unit(unit.nanometer)], dtype=float)
    pos_nm -= pos_nm.mean(axis=0)
    sites = []
    for atom, p, (q, sig, eps) in zip(top_a.atoms(), pos_nm, params):
        el = atom.element.symbol if atom.element is not None else atom.name[0]
        sites.append({
            "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
            "q": float(q), "sigma": float(sig), "eps": float(eps),
            "atom_name": atom.name.strip(), "element": el,
        })
    out = FIX / "atp_c36.template"
    BP.write_template_file(
        out, "ATP", sites, excls, exclude_all_intra=False,
        header_comment="ATP4- (43 atoms, net charge -4.0 e), CHARMM36 parameters from OpenMM",
    )
    _sync_to_pkg(out)
    print(f"Wrote {out} ({len(sites)} atoms, q={sum(s['q'] for s in sites):.4f}, {len(excls)} exceptions)")


def main() -> None:
    ap = argparse.ArgumentParser(description="Regenerate built-in templates for dupme_gcmc")
    ap.add_argument("--atp-pdb", type=Path, default=FIX / "mek1_hinge_atp_mg.pdb")
    ap.add_argument("--frag-pdb", type=Path, default=None)
    ap.add_argument("--frag-xml", type=Path, default=None)
    args = ap.parse_args()

    make_mg2_template()
    make_2ap_template(args.frag_pdb, args.frag_xml)
    if args.atp_pdb and args.atp_pdb.exists():
        make_atp_template(args.atp_pdb)


if __name__ == "__main__":
    main()
