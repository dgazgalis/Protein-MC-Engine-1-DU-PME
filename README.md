# `dupme-gcmc` — Production Biomolecular DU-PME GCMC & SACP Engine

Standalone, installable C++17 + Python Grand Canonical Monte Carlo (GCMC) and Simulated Annealing of Chemical Potential (SACP) engine built directly on top of [**MC-Engine-1-DU-PME**](https://github.com/dgazgalis/MC-Engine-1-DU-PME)'s exact Deferred-Update Smooth Particle-Mesh Ewald (**DU-PME**) core, extended for **protein + cofactor (e.g., ATP, Mg²⁺) + fragment (+ optional water)** binding-site mapping with exact **OpenMM Reference-platform parity**.

Zero external C++ build dependencies beyond vendored header-only [pocketfft](third_party/pocketfft/LICENSE.md). Strict IEEE-754 floating-point semantics (`/fp:precise` on MSVC, `-fno-fast-math` on GCC/Clang).

---

## Installation

Requires a C++17 compiler (GCC, Clang, or MSVC) and CMake >= 3.16.

### Option 1: Install as a Python Package + CLI Tools (Recommended)

Compiles the C++17 `dupme_gcmc` binary via CMake, bundles it into the `dupme_gcmc` Python package, and installs `dupme-gcmc`, `dupme-prep`, `dupme-analyze`, and `dupme-oracle` onto your `PATH`:

```bash
git clone https://github.com/dgazgalis/dupme-gcmc.git
cd dupme-gcmc
pip install .

# Verify the compiled C++17 engine & bundled templates:
dupme-gcmc selftest
```

*(Install optional OpenMM + RDKit preparation dependencies via `conda install -c conda-forge openmm rdkit` or `pip install -e ".[prep]"`.)*

### Option 2: Standalone CMake Build & Install

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
cmake --install build --prefix /usr/local
```

Or use the direct build helpers: `cmd /c build_msvc.bat` (Windows MSVC) or `bash build_gcc.sh` (Linux/macOS/WSL with `-O3 -march=native`).

---

## Key Capabilities

1. **Multi-Species GCMC & NVT (`[species NAME]` blocks):**
   - Run dry fragment SACP, hydrated co-solvent (Fragment + Water) SACP, or arbitrary combinations of rigid neutral/charged species (fragments, waters, Mg²⁺, ATP⁴⁻, counterions), while remaining 100% backward-compatible with TE1 single-species configs.
   - Per-species Adams $B$ or reservoir $B_{\text{ref}}$ ($B = B_{\text{ref}} + \ln(V_{\text{region}} / V_{\text{ref}})$, $V_{\text{ref}} = 1.6605390666\;\text{nm}^3$), walled `box` or `sphere` regions, `max_molecules` cap, move weights `(ins, del, trans, rot)`, COM or site-0 rotation pivot, and per-species cell lists.
2. **Exact OpenMM Charged-System & Polyatomic Electrostatics:**
   - Supports **non-neutral hosts** (e.g., Protein + ATP⁴⁻ + Mg²⁺) and **non-neutral mobile species** (protonated amines/fragments, Mg²⁺, ATP⁴⁻).
   - Includes exact OpenMM Ewald uniform neutralizing background $U_{\text{bg}} = -\frac{k_e \pi}{2 \alpha^2 V} Q_{\text{tot}}^2$ and exact incremental $\Delta U_{\text{bg}}$ on charged insertions/deletions.
   - Supports OpenMM **intramolecular 1-2/1-3 exclusions, 1-4 scaled Coulomb/LJ exceptions, and 1-5+ nonbonded pairs** (`intra_mode = exceptions`) alongside TE1's rigid `all_excluded` mode, with automatic ideal-gas reference subtraction (`gas_reference = auto`) so $B_{\text{ref}} = 0$ corresponds strictly to 1 M ideal gas.
3. **Native Production SACP & Equilibrium $B$-Titration Subcommands:**
   - `dupme-gcmc sacp <cfg>`: Traditional SACP with optional opening load phase (`sacp_load_steps`), `down` / `up` / `both` sweeps (with hysteresis $z$-scores), multiple replicates, block-averaged $\langle N \rangle$ and $\text{SE}(\langle N \rangle)$, energy-drift audits, live-flushed multi-frame PDB trajectories (`pdb_file`, `pdb_every`, `pdb_all_steps`), CSV window tables (`windows_csv`), and 3D OpenDX occupancy grids (`grid_dx`, in Ångströms).
   - `dupme-gcmc titration <cfg>`: Equilibrium $B$-titration across a ladder of windows with optional $O(1)$ nearest-neighbor **Replica Exchange in $B$** (`rex_every`) and built-in one-site Langmuir $B_{1/2}$ / $\Delta G(\text{gas}\to\text{site}) = R T B_{1/2}$ fitting.
4. **Turnkey System Preparation, OpenMM Oracle & Site Analyzer:**
   - `dupme-prep`: Converts any PDB containing **Protein + ATP + Mg²⁺** (+ Fragment via OpenMM XML, `.template`, SDF, MOL2, PDB, or SMILES) — or a pre-built OpenMM `System.xml` — into ready-to-run `dupme_gcmc` configs and verifies exact energy parity against OpenMM Reference (`--verify-openmm`).
   - `dupme-analyze`: Clusters recurring fragment poses from `sacp_traj.pdb` into ranked binding sites, fits per-site $B_{\text{ref},1/2}$ and $\Delta G$, computes true atom-to-atom Protein/ATP/Mg²⁺ contacts, and writes `sites.json`, `sites.pdb`, and `visualize_sacp.pml`.
   - `dupme-oracle`: Standalone OpenMM Reference-platform energy comparator for arbitrary multi-species + charged hosts.

---

## Quickstart: Protein + ATP + Mg²⁺ + Fragment SACP

```bash
# 1. Prepare complex (with built-in OpenMM Reference parity verification)
dupme-prep \
  --pdb fixtures/mek1_hinge_atp_mg.pdb \
  --fragment-template fixtures/2ap.template --fragment-name 2AP \
  --outdir runs/mek1_2ap \
  --ff amber14 \
  --sphere-around ATP --sphere-radius 1.2 \
  --b-start 0.0 --b-end -36.0 --b-step 2.0 \
  --steps-per-window 50000 --equil-per-window 25000 \
  --direction both --replicates 2 \
  --verify-openmm

# 2. Run traditional SACP (or swap `sacp` -> `titration` for B-REX titration)
dupme-gcmc sacp runs/mek1_2ap/sacp.cfg

# 3. Cluster sites, fit B_half / dG, and generate PyMOL visualization
dupme-analyze runs/mek1_2ap --hydration-dg -20.5 --hydration-source "literature"
pymol runs/mek1_2ap/visualize_sacp.pml
```

### Other Preparation Modes

```bash
# Fragment PDB + OpenMM ForceField XML (e.g. OpenFF Sage / GAFF2) + custom Amber Meagher ATP XML:
dupme-prep --pdb complex.pdb --atp-xml ATP.xml --fragment frag.pdb --fragment-xml frag.xml --outdir runs/custom --verify-openmm

# Fragment from SMILES or SDF/MOL2 (RDKit MMFF94/MOL2 charges + GAFF-2.11 LJ):
dupme-prep --pdb complex.pdb --smiles "C[NH3+]" --fragment-name MAM --outdir runs/mam --verify-openmm

# Hydrated co-solvent SACP (Fragment + TIP3P Water):
dupme-prep --pdb complex.pdb --fragment-template fixtures/2ap.template --with-water --water-b-ref -9.95 --outdir runs/hydrated --verify-openmm

# Direct import from pre-built OpenMM System XML + PDB:
dupme-prep --openmm-system host_system.xml --pdb host.pdb --fragment frag.pdb --fragment-system frag_system.xml --outdir runs/openmm --verify-openmm
```

---

## Python API

```python
import dupme_gcmc

print("Engine binary:", dupme_gcmc.find_exe())
print("Bundled TIP3P:", dupme_gcmc.fixture_path("tip3p.template"))
proc, report = dupme_gcmc.run_engine("selftest")
assert report["pass"]
```

---

## Verification & CLI Reference

```bash
dupme-gcmc selftest                     # 23 built-in C++ algebraic, DU-PME vs Full, charged-bg, & Poisson checks
dupme-gcmc energy    <config.cfg>       # OpenMM-matched energy breakdown
dupme-gcmc run       <config.cfg>       # Single fixed-B multi-species GCMC/NVT run
dupme-gcmc sacp      <config.cfg>       # Traditional SACP sweep (optional load phase, down/up/both, PDB + OpenDX)
dupme-gcmc titration <config.cfg>       # Equilibrium B-titration (optional B-REX & Langmuir fit)
dupme-gcmc bench     <config.cfg>       # Per-trial DU-PME vs RecipFull timing breakdown

dupme-oracle <config.cfg> --compare     # Independent OpenMM Reference parity cross-check
python python/test_dupme_gcmc.py        # Full 13-test Python + OpenMM acceptance suite
```

## License

MIT License (see [LICENSE](LICENSE)). Vendored `pocketfft_hdronly.h` is BSD-3-Clause ([third_party/pocketfft/LICENSE.md](third_party/pocketfft/LICENSE.md)).
