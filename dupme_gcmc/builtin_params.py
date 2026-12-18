"""Built-in verified OpenMM parameter extractors (ATP4-, ADP3-, Mg2+, TIP3P) and
RDKit/GAFF-2.11 fragment parameterizer for dupme_gcmc.

All ATP, Mg2+, and TIP3P parameters are extracted verbatim from OpenMM's installed
force-field XMLs (no hand-typed guesses), while custom user XMLs/templates always
take precedence when supplied.
"""
from __future__ import annotations

import math
import os
import xml.etree.ElementTree as ET
from dataclasses import dataclass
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
            "OpenMM is required for this operation. Install via conda/mamba "
            "(`mamba install -c conda-forge openmm`) or `pip install 'dupme-gcmc[prep]'`."
        )


@dataclass
class AtomParam:
    name: str
    element: str
    q: float
    sigma: float  # nm
    eps: float    # kJ/mol


def _openmm_data_dir() -> Path:
    _require_openmm()
    return Path(app.__file__).resolve().parent / "data"


def get_mg_params(ff: str = "amber14") -> AtomParam:
    """Return exact Mg2+ (+2.0 e) nonbonded parameters from OpenMM's installed XMLs."""
    d = _openmm_data_dir()
    if ff == "charmm36":
        tw = ET.parse(d / "charmm36" / "water.xml")
        for a in tw.findall(".//LennardJonesForce/Atom"):
            if a.attrib.get("type") == "MG":
                return AtomParam("MG", "MG", 2.0, float(a.attrib["sigma"]), float(a.attrib["epsilon"]))
        raise RuntimeError("MG not found in OpenMM charmm36/water.xml")
    # Default: amber14/tip3p.xml (Li-Merz 2013 12-6 CM set for TIP3P)
    ta = ET.parse(d / "amber14" / "tip3p.xml")
    for a in ta.findall(".//NonbondedForce/Atom"):
        if "Mg2+" in a.attrib.get("type", ""):
            return AtomParam("MG", "MG", 2.0, float(a.attrib["sigma"]), float(a.attrib["epsilon"]))
    raise RuntimeError("Mg2+ not found in OpenMM amber14/tip3p.xml")


def get_charmm36_nucleotide_params(resname: str = "ATP") -> Tuple[Dict[str, AtomParam], List[Tuple[str, str]]]:
    """Extract exact CHARMM36 ATP4- (43 atoms) or ADP3- parameters & bond graph from OpenMM."""
    d = _openmm_data_dir()
    tree = ET.parse(d / "charmm36.xml")
    lj_by_type: Dict[str, Tuple[float, float]] = {}
    for a in tree.findall(".//LennardJonesForce/Atom"):
        lj_by_type[a.attrib["type"]] = (float(a.attrib["sigma"]), float(a.attrib["epsilon"]))
    elem_by_type: Dict[str, str] = {}
    for tp in tree.findall(".//AtomTypes/Type"):
        elem_by_type[tp.attrib["name"]] = tp.attrib.get("element", "C")

    for r in tree.findall(".//Residues/Residue"):
        if r.attrib.get("name") == resname:
            atoms: Dict[str, AtomParam] = {}
            for a in r.findall("Atom"):
                nm = a.attrib["name"]
                tp = a.attrib["type"]
                q = float(a.attrib["charge"])
                sig, eps = lj_by_type[tp]
                el = elem_by_type.get(tp, nm[0])
                atoms[nm] = AtomParam(nm, el, q, sig, eps)
            bonds = [(b.attrib["atomName1"], b.attrib["atomName2"]) for b in r.findall("Bond")]
            return atoms, bonds
    raise RuntimeError(f"Residue {resname} not found in OpenMM charmm36.xml")


def normalize_atp_atom_name(name: str) -> str:
    """Normalize PDB nucleotide atom name variants (e.g., C4* -> C4', HO2' -> H2', H5'1 -> H5')."""
    n = name.strip().replace("*", "'")
    aliases = {
        "HO2'": "H2'",
        "HO3'": "H3T",
        "H2'1": "H2''",
        "H2'2": "H2'",
        "H5'1": "H5'",
        "H5'2": "H5''",
        "1H5'": "H5'",
        "2H5'": "H5''",
        "1H6": "H61",
        "2H6": "H62",
        "H6A": "H61",
        "H6B": "H62",
        "O1A": "O1A", "O2A": "O2A", "O3A": "O3A",
        "O1B": "O1B", "O2B": "O2B", "O3B": "O3B",
        "O1G": "O1G", "O2G": "O2G", "O3G": "O3G",
    }
    return aliases.get(n, n)


def _unit_vec(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-12 else np.array([1.0, 0.0, 0.0])


def complete_nucleotide_topology(
    top: app.Topology,
    positions,
    resname: str = "ATP",
) -> Tuple[app.Topology, List[mm.Vec3]]:
    """Ensure ATP/ADP residues have canonical CHARMM36 atom names, full bond graph, and all hydrogens.

    Works on heavy-atom-only crystal PDBs (where OpenMM's hydrogens.xml lacks ATP definitions).
    """
    ref_atoms, ref_bonds = get_charmm36_nucleotide_params(resname)
    adj: Dict[str, List[str]] = {k: [] for k in ref_atoms}
    for a, b in ref_bonds:
        adj[a].append(b)
        adj[b].append(a)

    pos_nm = [np.array([p[0], p[1], p[2]], dtype=float) for p in positions.value_in_unit(unit.nanometer)]
    new_top = app.Topology()
    new_top.setPeriodicBoxVectors(top.getPeriodicBoxVectors())
    new_pos: List[np.ndarray] = []

    for ch in top.chains():
        nch = new_top.addChain(ch.id)
        for res in ch.residues():
            nres = new_top.addResidue(res.name, nch, res.id, res.insertionCode)
            name_to_atom: Dict[str, app.Atom] = {}
            name_to_pos: Dict[str, np.ndarray] = {}
            for a in res.atoms():
                canon = normalize_atp_atom_name(a.name) if res.name.strip().upper() == resname else a.name.strip()
                el = a.element
                if el is None and canon in ref_atoms:
                    el = app.Element.getBySymbol(ref_atoms[canon].element)
                na = new_top.addAtom(canon, el, nres)
                p = pos_nm[a.index]
                name_to_atom[canon] = na
                name_to_pos[canon] = p
                new_pos.append(p)

            if res.name.strip().upper() == resname:
                # Place any missing hydrogens by heavy-atom parent geometry
                h_by_parent: Dict[str, List[str]] = {}
                for nm, ap in ref_atoms.items():
                    if ap.element == "H" and nm not in name_to_atom:
                        pnm = adj[nm][0]
                        h_by_parent.setdefault(pnm, []).append(nm)

                el_h = app.Element.getBySymbol("H")
                for pnm, hnames in h_by_parent.items():
                    if pnm not in name_to_pos:
                        raise RuntimeError(f"Missing heavy parent atom {pnm} in {resname}")
                    p0 = name_to_pos[pnm]
                    heavy_nbs = [nb for nb in adj[pnm] if ref_atoms[nb].element != "H" and nb in name_to_pos]
                    vecs = [_unit_vec(name_to_pos[nb] - p0) for nb in heavy_nbs]
                    el_p = ref_atoms[pnm].element
                    r_h = 0.096 if el_p == "O" else (0.101 if el_p == "N" else 0.109)

                    placed: List[np.ndarray] = []
                    if len(hnames) == 1 and len(vecs) >= 2:
                        # Methine sp3 (3 heavy) or aromatic sp2 CH (2 heavy)
                        d = _unit_vec(-sum(vecs))
                        placed.append(p0 + r_h * d)
                    elif len(hnames) == 2 and len(vecs) == 2:
                        # Methylene sp3 (C5' -> H5', H5'')
                        bis = _unit_vec(-(vecs[0] + vecs[1]))
                        perp = _unit_vec(np.cross(vecs[0], vecs[1]))
                        c_a, s_a = math.cos(math.radians(54.735)), math.sin(math.radians(54.735))
                        placed.append(p0 + r_h * (c_a * bis + s_a * perp))
                        placed.append(p0 + r_h * (c_a * bis - s_a * perp))
                    elif len(hnames) == 2 and len(vecs) == 1:
                        # Planar sp2 NH2 (N6 -> H61, H62), coplanar with C6's ring neighbors
                        u = -vecs[0]
                        gp_name = heavy_nbs[0]
                        gp_nbs = [nb for nb in adj[gp_name] if nb != pnm and nb in name_to_pos]
                        ref_v = _unit_vec(name_to_pos[gp_nbs[0]] - name_to_pos[gp_name]) if gp_nbs else np.array([0.0, 0.0, 1.0])
                        in_plane = _unit_vec(ref_v - float(np.dot(ref_v, u)) * u)
                        c_a, s_a = math.cos(math.radians(60.0)), math.sin(math.radians(60.0))
                        placed.append(p0 + r_h * (c_a * u + s_a * in_plane))
                        placed.append(p0 + r_h * (c_a * u - s_a * in_plane))
                    elif len(hnames) == 1 and len(vecs) == 1:
                        # Hydroxyl (O2' -> H2', O3' -> H3T), 109.5 deg staggered from grandparent
                        u = -vecs[0]
                        gp_name = heavy_nbs[0]
                        gp_nbs = [nb for nb in adj[gp_name] if nb != pnm and nb in name_to_pos]
                        ref_v = _unit_vec(name_to_pos[gp_nbs[0]] - name_to_pos[gp_name]) if gp_nbs else np.array([0.0, 0.0, 1.0])
                        ortho = _unit_vec(ref_v - float(np.dot(ref_v, u)) * u)
                        c_a, s_a = math.cos(math.radians(70.5)), math.sin(math.radians(70.5))
                        placed.append(p0 + r_h * (c_a * u + s_a * ortho))
                    else:
                        raise RuntimeError(f"Unexpected valence on {resname}:{pnm} ({len(hnames)} H, {len(vecs)} heavy)")

                    for hnm, hp in zip(hnames, placed):
                        na = new_top.addAtom(hnm, el_h, nres)
                        name_to_atom[hnm] = na
                        name_to_pos[hnm] = hp
                        new_pos.append(hp)

                # Add canonical CHARMM36 bond graph
                for a1, a2 in ref_bonds:
                    if a1 in name_to_atom and a2 in name_to_atom:
                        new_top.addBond(name_to_atom[a1], name_to_atom[a2])

    return new_top, [mm.Vec3(float(p[0]), float(p[1]), float(p[2])) for p in new_pos] * unit.nanometer


def extract_openmm_nonbonded(
    system: mm.System,
) -> Tuple[List[Tuple[float, float, float]], List[Tuple[int, int, float, float, float]], int]:
    """Extract (q, sigma, eps) per particle and (i, j, qprod, sigma, eps) exceptions from an OpenMM System.

    Handles both standard AMBER NonbondedForce AND CHARMM36 (charges in NonbondedForce,
    LJ in LennardJonesForce). Returns (params, exceptions, n_nbfix_pairs).
    """
    _require_openmm()
    nb_force: Optional[mm.NonbondedForce] = None
    lj_force = None
    lj14_force: Optional[mm.CustomBondForce] = None

    for f in system.getForces():
        if isinstance(f, mm.NonbondedForce):
            nb_force = f
        elif hasattr(mm, "LennardJonesForce") and isinstance(f, mm.LennardJonesForce):
            lj_force = f
        elif isinstance(f, mm.CustomNonbondedForce):
            expr = f.getEnergyFunction()
            if ("acoef" in expr and "bcoef" in expr) or ("sigma" in expr and "epsilon" in expr):
                lj_force = f
        elif isinstance(f, mm.CustomBondForce):
            expr = f.getEnergyFunction().replace(" ", "")
            if "4*epsilon*((sigma/r)^12-(sigma/r)^6)" in expr:
                lj14_force = f

    if nb_force is None:
        raise RuntimeError("OpenMM System has no NonbondedForce")

    n = nb_force.getNumParticles()
    params: List[Tuple[float, float, float]] = []
    all_eps_zero = True
    for i in range(n):
        q, sig, eps = nb_force.getParticleParameters(i)
        qf = q.value_in_unit(unit.elementary_charge)
        sf = sig.value_in_unit(unit.nanometer)
        ef = eps.value_in_unit(unit.kilojoule_per_mole)
        if ef != 0.0:
            all_eps_zero = False
        params.append((qf, sf, ef))

    n_nbfix = 0
    # Check for CHARMM36 CustomNonbondedForce holding per-particle LJ (acoef/bcoef)
    if all_eps_zero and lj_force is not None:
        if hasattr(mm, "LennardJonesForce") and isinstance(lj_force, mm.LennardJonesForce):
            for i in range(n):
                sig, eps = lj_force.getParticleParameters(i)
                params[i] = (
                    params[i][0],
                    sig.value_in_unit(unit.nanometer),
                    eps.value_in_unit(unit.kilojoule_per_mole),
                )
        elif isinstance(lj_force, mm.CustomNonbondedForce):
            pnames = [lj_force.getPerParticleParameterName(k) for k in range(lj_force.getNumPerParticleParameters())]
            if "type" in pnames and lj_force.getNumTabulatedFunctions() >= 2:
                t_idx = pnames.index("type")
                funcs = {lj_force.getTabulatedFunctionName(k): lj_force.getTabulatedFunction(k)
                         for k in range(lj_force.getNumTabulatedFunctions())}
                if "acoef" in funcs and "bcoef" in funcs:
                    nx, ny, avals = funcs["acoef"].getFunctionParameters()
                    _, _, bvals = funcs["bcoef"].getFunctionParameters()
                    # Discrete2DFunction stores values in column-major order (x + nx * y),
                    # and diagonal (t, t) has index t + nx * t = t * (nx + 1).
                    for i in range(n):
                        t = int(round(lj_force.getParticleParameters(i)[t_idx]))
                        A = avals[t + nx * t]
                        B = bvals[t + nx * t]
                        if A > 0.0 and B > 0.0:
                            sig = (A / B) ** (1.0 / 6.0)
                            eps = (B * B) / (4.0 * A)
                        else:
                            sig, eps = 0.0, 0.0
                        params[i] = (params[i][0], sig, eps)

    exc_map: Dict[Tuple[int, int], Tuple[float, float, float]] = {}
    for k in range(nb_force.getNumExceptions()):
        i, j, qp, sig, eps = nb_force.getExceptionParameters(k)
        if i > j:
            i, j = j, i
        exc_map[(int(i), int(j))] = (
            qp.value_in_unit(unit.elementary_charge ** 2),
            sig.value_in_unit(unit.nanometer),
            eps.value_in_unit(unit.kilojoule_per_mole),
        )

    # Merge CHARMM36 1-4 LJ pairs from CustomBondForce into exceptions
    if lj14_force is not None:
        bnames = [lj14_force.getPerBondParameterName(k) for k in range(lj14_force.getNumPerBondParameters())]
        if "sigma" in bnames and "epsilon" in bnames:
            si = bnames.index("sigma")
            ei = bnames.index("epsilon")
            for k in range(lj14_force.getNumBonds()):
                i, j, bpar = lj14_force.getBondParameters(k)
                if i > j:
                    i, j = j, i
                qp = exc_map.get((int(i), int(j)), (0.0, 1.0, 0.0))[0]
                exc_map[(int(i), int(j))] = (qp, float(bpar[si]), float(bpar[ei]))

    exceptions = [(i, j, qp, sig, eps) for (i, j), (qp, sig, eps) in sorted(exc_map.items())]
    return params, exceptions, n_nbfix


def _load_gaff_lj_table() -> Dict[str, Tuple[float, float]]:
    """Load GAFF-2.11 atom-type LJ parameters from DUPME_GAFF_XML if set, else built-in GAFF2 table."""
    env_xml = os.environ.get("DUPME_GAFF_XML")
    if env_xml:
        p = Path(env_xml)
        if p.exists():
            tree = ET.parse(p)
            out: Dict[str, Tuple[float, float]] = {}
            for a in tree.findall(".//NonbondedForce/Atom"):
                tp = a.attrib.get("type")
                if tp:
                    out[tp] = (float(a.attrib["sigma"]), float(a.attrib["epsilon"]))
            if out:
                return out
    # Built-in standard GAFF-2.11 LJ parameters (nm, kJ/mol)
    return {
        "c3": (0.339771, 0.451035), "ca": (0.331521, 0.413379), "c":  (0.331521, 0.413379),
        "n":  (0.325000, 0.711280), "nb": (0.325000, 0.711280), "nh": (0.325000, 0.711280),
        "n3": (0.325000, 0.711280), "o":  (0.295992, 0.878640), "oh": (0.306647, 0.880314),
        "os": (0.300001, 0.711280), "s":  (0.356359, 1.046000), "p5": (0.374177, 0.836800),
        "f":  (0.311815, 0.255224), "cl": (0.347094, 1.108760), "br": (0.395559, 1.338880),
        "i":  (0.418722, 1.673600), "hc": (0.264953, 0.065689), "ha": (0.259964, 0.062760),
        "hn": (0.106908, 0.065689), "ho": (0.053792, 0.019665),
    }


def _assign_gaff_type(atom) -> str:
    """Assign a clean GAFF2-compatible LJ atom type from RDKit atom properties."""
    z = atom.GetAtomicNum()
    hyb = str(atom.GetHybridization())
    arom = atom.GetIsAromatic()
    if z == 6:
        return "ca" if arom else ("c" if "SP2" in hyb else "c3")
    if z == 7:
        if arom:
            return "nb"
        if any(nb.GetAtomicNum() == 1 for nb in atom.GetNeighbors()):
            return "nh"
        return "n" if "SP2" in hyb else "n3"
    if z == 8:
        if any(nb.GetAtomicNum() == 1 for nb in atom.GetNeighbors()):
            return "oh"
        if atom.GetDegree() == 1:
            return "o"
        return "os"
    if z == 16:
        return "s"
    if z == 15:
        return "p5"
    if z == 9:
        return "f"
    if z == 17:
        return "cl"
    if z == 35:
        return "br"
    if z == 53:
        return "i"
    if z == 1:
        nbs = atom.GetNeighbors()
        if nbs:
            nz = nbs[0].GetAtomicNum()
            if nz == 8:
                return "ho"
            if nz == 7:
                return "hn"
            if nz == 6 and nbs[0].GetIsAromatic():
                return "ha"
        return "hc"
    return "c3"


def parameterize_fragment_rdkit(
    mol_path: Optional[Path] = None,
    smiles: Optional[str] = None,
    name: str = "FRG",
    charge_model: str = "mmff94",
    exclude_all_intra: bool = False,
) -> Dict[str, object]:
    """Parameterize a fragment from SDF/MOL2/PDB or SMILES using RDKit + GAFF-2.11 LJ + Amber 1-4 scaling."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol2_charges: Optional[List[float]] = None
    if smiles is not None:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv3()
        params.randomSeed = 20261214
        if AllChem.EmbedMolecule(mol, params) != 0:
            AllChem.EmbedMolecule(mol, randomSeed=20261214)
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol)
    elif mol_path is not None:
        ext = mol_path.suffix.lower()
        if ext in (".sdf", ".mol"):
            suppl = Chem.SDMolSupplier(str(mol_path), removeHs=False)
            mol = suppl[0]
        elif ext == ".mol2":
            mol = Chem.MolFromMol2File(str(mol_path), removeHs=False)
            # Parse Tripos @<TRIPOS>ATOM partial charges if present
            charges = []
            in_atoms = False
            for line in mol_path.read_text().splitlines():
                s = line.strip()
                if s.startswith("@<TRIPOS>"):
                    in_atoms = s == "@<TRIPOS>ATOM"
                    continue
                if in_atoms and s:
                    parts = s.split()
                    if len(parts) >= 9:
                        charges.append(float(parts[8]))
            if mol is not None and len(charges) == mol.GetNumAtoms():
                mol2_charges = charges
        elif ext == ".pdb":
            mol = Chem.MolFromPDBFile(str(mol_path), removeHs=False)
        else:
            raise ValueError(f"Unsupported fragment file extension: {ext}")
        if mol is None:
            raise RuntimeError(f"RDKit failed to load fragment: {mol_path}")
        if mol.GetNumConformers() == 0:
            mol = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, randomSeed=20261214)
    else:
        raise ValueError("Provide either mol_path or smiles")

    # Partial charges: prefer MOL2 charges if present, else MMFF94, else Gasteiger
    n_atoms = mol.GetNumAtoms()
    formal_q = float(Chem.GetFormalCharge(mol))
    charges: List[float]
    if mol2_charges is not None:
        charges = list(mol2_charges)
        q_source = "mol2"
    elif charge_model == "mmff94" and AllChem.MMFFHasAllMoleculeParams(mol):
        props = AllChem.MMFFGetMoleculeProperties(mol)
        charges = [float(props.GetMMFFPartialCharge(i)) for i in range(n_atoms)]
        q_source = "mmff94"
    else:
        AllChem.ComputeGasteigerCharges(mol)
        charges = []
        for i in range(n_atoms):
            v = float(mol.GetAtomWithIdx(i).GetProp("_GasteigerCharge"))
            charges.append(0.0 if not math.isfinite(v) else v)
        q_source = "gasteiger"

    # Correct tiny rounding residual so sum(q) == exact formal charge
    resid = formal_q - sum(charges)
    if abs(resid) > 1e-12:
        charges = [q + resid / n_atoms for q in charges]

    gaff_lj = _load_gaff_lj_table()
    conf = mol.GetConformer()
    coords = np.array([[conf.GetAtomPosition(i).x / 10.0,
                        conf.GetAtomPosition(i).y / 10.0,
                        conf.GetAtomPosition(i).z / 10.0] for i in range(n_atoms)], dtype=float)
    coords -= coords.mean(axis=0)  # center at geometric COM

    sites = []
    elem_counts: Dict[str, int] = {}
    for i in range(n_atoms):
        atom = mol.GetAtomWithIdx(i)
        el = atom.GetSymbol()
        elem_counts[el] = elem_counts.get(el, 0) + 1
        aname = f"{el}{elem_counts[el]}"
        gt = _assign_gaff_type(atom)
        sig, eps = gaff_lj.get(gt, (0.34, 0.36))
        sites.append({
            "x": float(coords[i, 0]),
            "y": float(coords[i, 1]),
            "z": float(coords[i, 2]),
            "q": float(charges[i]),
            "sigma": float(sig),
            "eps": float(eps),
            "atom_name": aname,
            "element": el,
        })

    # Topological distance matrix for 1-2, 1-3, 1-4 Amber exceptions
    dmat = Chem.GetDistanceMatrix(mol)
    exceptions = []
    if not exclude_all_intra:
        for i in range(n_atoms):
            for j in range(i + 1, n_atoms):
                dist = int(round(dmat[i, j]))
                if dist in (1, 2):
                    exceptions.append((i, j, 0.0, 1.0, 0.0))
                elif dist == 3:
                    # Standard Amber/GAFF 1-4 scaling: coulomb14scale = 1/1.2, lj14scale = 0.5
                    qp = (sites[i]["q"] * sites[j]["q"]) / 1.2
                    sig = 0.5 * (sites[i]["sigma"] + sites[j]["sigma"])
                    eps = 0.5 * math.sqrt(sites[i]["eps"] * sites[j]["eps"])
                    exceptions.append((i, j, qp, sig, eps))

    return {
        "name": name,
        "charge_source": q_source,
        "formal_charge": formal_q,
        "exclude_all_intra": exclude_all_intra,
        "sites": sites,
        "exceptions": exceptions,
    }


def write_template_file(
    path: Path,
    name: str,
    sites: List[Dict[str, object]],
    exceptions: List[Tuple[int, int, float, float, float]],
    exclude_all_intra: bool = False,
    header_comment: str = "",
) -> None:
    lines = []
    if header_comment:
        for ln in header_comment.splitlines():
            lines.append(f"# {ln}")
    lines.append(f"name {name}")
    lines.append(f"intra_mode {'all_excluded' if exclude_all_intra else 'exceptions'}")
    lines.append("# x(nm) y(nm) z(nm) q(e) sigma(nm) epsilon(kJ/mol) atom_name element")
    for s in sites:
        lines.append(
            f"{s['x']:.17g} {s['y']:.17g} {s['z']:.17g} "
            f"{s['q']:.17g} {s['sigma']:.17g} {s['eps']:.17g} "
            f"{s['atom_name']} {s['element']}"
        )
    if not exclude_all_intra:
        lines.append("# excl i j chargeProd(e^2) sigma(nm) epsilon(kJ/mol)")
        for i, j, qp, sig, eps in exceptions:
            lines.append(f"excl {i} {j} {qp:.17g} {sig:.17g} {eps:.17g}")
    path.write_text("\n".join(lines) + "\n")
