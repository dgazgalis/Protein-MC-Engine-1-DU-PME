# Protein MC Engine 1 — Biomolecular GCMC & SACP with DU-PME

[![CI](https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME/actions/workflows/ci.yml/badge.svg)](https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Standalone, pip- and CMake-installable C++17 + Python **Grand Canonical Monte Carlo (GCMC)** and **Simulated Annealing of Chemical Potential (SACP)** engine (`dupme-gcmc`) for **protein + cofactor (e.g., ATP, Mg²⁺) + small-molecule fragment (+ optional water)** binding-site mapping with exact **OpenMM Reference-platform SPME parity**.

Built directly on the exact Deferred-Update Smooth Particle-Mesh Ewald (**DU-PME**) core of [**MC-Engine-1-DU-PME**](https://github.com/dgazgalis/MC-Engine-1-DU-PME), extending it from single-species rigid water benchmarks into a production biomolecular engine while preserving strict IEEE-754 floating-point semantics (`/fp:precise` on MSVC, `-fno-fast-math` on GCC/Clang) and **zero external C++ dependencies** beyond vendored header-only [pocketfft](third_party/pocketfft/LICENSE.md).

---

## Relationship to `MC-Engine-1-DU-PME`

`dupme-gcmc` keeps [**MC-Engine-1-DU-PME**](https://github.com/dgazgalis/MC-Engine-1-DU-PME)'s exact incremental SPME reciprocal-space algorithm ($\Delta E_{\text{rec}} = \Delta Q \cdot \phi + \tfrac{1}{2}\Delta Q \cdot G \cdot \Delta Q + \Delta Q \cdot G \cdot \Delta Q_{\text{pending}}$) and all five reciprocal comparators (`update`, `full`, `pgp_full`, `static`, `sf`) unchanged, and layers biomolecular GCMC/SACP support cleanly on top:

| Capability | `MC-Engine-1-DU-PME` | `dupme-gcmc` (this repository) |
|---|---|---|
| Core reciprocal electrostatics | Exact DU-PME + `full`/`pgp_full`/`static`/`sf` | Same exact DU-PME core (bit-identical to `full`) |
| Mobile species | Single neutral rigid species (e.g., TIP3P) | Arbitrary multi-species (`[species NAME]` blocks) + TE1 single-species compatibility |
| Net-charged hosts & species | Neutral mobile species only | Non-neutral hosts (Protein + ATP⁴⁻ + Mg²⁺) & charged fragments/ions with exact OpenMM $U_{\text{bg}}$ |
| Polyatomic fragment topology | All intramolecular pairs excluded | Explicit OpenMM 1-2/1-3 exclusions, 1-4 scaled Coulomb/LJ, 1-5+ pairs, COM pivot, & auto $U_{\text{gas}}$ |
| Protocols | Fixed-$B$ GCMC (`run`), `energy`, `bench`, `selftest` | Adds native `sacp` (load phase, down/up sweeps, hysteresis) & `titration` ($B$-replica exchange + Langmuir fit) |
| Biomolecular I/O & tooling | Plain text `.pos` / `.template` | Adds live-flushed multi-frame PDB, OpenDX `.dx` grids, `dupme-prep`, `dupme-oracle`, `dupme-analyze` |
| Packaging | Standalone CMake binary | Installable via `pip install .` (`dupme-gcmc`, `dupme-prep`, `dupme-analyze`, `dupme-oracle`) & `cmake --install` |

---

## Installation

Requires a C++17 compiler (GCC, Clang, or MSVC) and CMake >= 3.16 (on Windows, MSVC `cl.exe` via Visual Studio 2019/2022 Build Tools is also auto-detected automatically).

### Option 1: Conda / Mamba + `pip` (Recommended Full Setup — includes OpenMM & RDKit)

Creates a clean environment with the C++ toolchain, OpenMM, and RDKit, compiles the C++17 `dupme_gcmc` binary, and installs `dupme-gcmc`, `dupme-prep`, `dupme-analyze`, and `dupme-oracle` onto `PATH`:

```bash
mamba create -n dupme-gcmc -c conda-forge python=3.12 numpy scipy openmm rdkit cmake cxx-compiler
mamba activate dupme-gcmc

git clone https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME.git
cd Protein-MC-Engine-1-DU-PME
pip install .

# Verify the compiled C++17 engine (23 algebraic, charged-bg, 1-4/1-5+, DU-PME vs Full, and Poisson checks):
dupme-gcmc selftest
```

### Option 2: Direct `pip install` into an Existing Python Environment

If you already have a C++17 compiler and CMake (or MSVC Build Tools on Windows):

```bash
pip install git+https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME.git
# or from a local clone:
pip install .
# editable / developer install:
pip install --no-build-isolation -e .
```

- On Windows without Administrator rights, add `--user` (`pip install --user .`). If your user `Scripts` folder is not on `PATH`, run via `python -m dupme_gcmc selftest` (and `python -m dupme_gcmc.prep_system`, `python -m dupme_gcmc.analyze_sacp`, `python -m dupme_gcmc.openmm_oracle`).
- To install optional preparation/oracle packages via pip instead of conda: `pip install ".[prep]"`.

### Option 3: Standalone CMake Build & Install (C++ Binary Only)

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
cmake --install build --prefix /usr/local
```

Direct compiler scripts are also included:
- **Linux / macOS / WSL (GCC/Clang with `-O3 -march=native`):** `bash build_gcc.sh`
- **Windows (MSVC 2022, auto-detected via `vswhere`):** `cmd /c build_msvc.bat`

> **Performance note on Windows (MSVC):** `pocketfft` disables SIMD vectorization under MSVC (~1.7–2× slower FFTs than GCC/Clang `-O3 -march=native`). Use `build_gcc.sh` (or `pip install .` inside Linux/WSL) for production timing runs.

---

## Quickstart: Protein + ATP + Mg²⁺ + Fragment SACP

### 1. Prepare the Complex (with OpenMM Parity Verification)

`dupme-prep` ingests a PDB containing a protein plus cofactors (`ATP`/`ADP`, `Mg²⁺`) and a fragment (from a `.template`, OpenMM XML, SDF/MOL2/PDB, or SMILES), computes an OpenMM-matched orthorhombic box and 5-smooth PME mesh, writes `host.sites`, `host.pdb`, `sacp.cfg`, and `titration.cfg`, and verifies energy parity against OpenMM's Reference platform:

```bash
# Example A: Bundled MEK1-hinge + ATP + Mg2+ fixture with 2-aminopyrimidine (2AP)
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

# Example B: Custom Amber Meagher ATP XML + OpenFF/GAFF fragment XML
dupme-prep \
  --pdb protein_atp_mg.pdb --atp-xml ATP.xml \
  --fragment frag.pdb --fragment-xml frag.xml --fragment-name FRG \
  --outdir runs/custom_frag --verify-openmm

# Example C: Fragment directly from SMILES or SDF/MOL2 (RDKit MMFF94/MOL2 charges + GAFF-2.11 LJ)
dupme-prep \
  --pdb protein_atp_mg.pdb --smiles "C[NH3+]" --fragment-name MAM \
  --outdir runs/mam --verify-openmm

# Example D: Hydrated co-solvent SACP (Fragment + TIP3P water)
dupme-prep \
  --pdb protein_atp_mg.pdb --fragment-template fixtures/2ap.template --fragment-name 2AP \
  --with-water --water-b-ref -9.95 \
  --outdir runs/hydrated --verify-openmm

# Example E: Direct import from pre-built OpenMM System XML + PDB
dupme-prep \
  --openmm-system host_system.xml --pdb host.pdb \
  --fragment frag.pdb --fragment-system frag_system.xml \
  --outdir runs/from_openmm --verify-openmm
```

### 2. Run Traditional SACP or Equilibrium $B$-Titration

```bash
# Traditional SACP sweep (optional load phase + down/up sweeps + PDB trajectory + OpenDX grid)
dupme-gcmc sacp runs/mek1_2ap/sacp.cfg

# Equilibrium B-titration with O(1) nearest-neighbor Replica Exchange in B
dupme-gcmc titration runs/mek1_2ap/titration.cfg
```

### 3. Cluster Binding Sites, Fit $B_{1/2}$ / $\Delta G$, and Visualize in PyMOL

```bash
dupme-analyze runs/mek1_2ap --hydration-dg -20.5 --hydration-source "literature"
pymol runs/mek1_2ap/visualize_sacp.pml
```

`dupme-analyze` clusters recurring fragment poses across windows, fits per-site Langmuir $B_{\text{ref},1/2}$ and $\Delta G(\text{gas}\to\text{site})$, lists true atom-to-atom contacts to Protein / ATP / Mg²⁺ residues, and emits `sites.json`, `sites.pdb` (colored by affinity in the B-factor column), and `visualize_sacp.pml`.

---

## Energy Conventions & OpenMM Parity

All energies use OpenMM units (`nm`, `kJ/mol`, `K`, elementary charge `e`, `kCoulomb = 138.93545764438198 kJ mol^-1 nm e^-2`, Lorentz–Berthelot LJ combining rules, plain direct-space cutoff, no switching function, no dispersion correction, cardinal B-splines of order 5 by default):

$$U_{\text{total}} = U_{\text{LJ}} + U_{\text{real}} + U_{\text{excl}} + U_{14} + U_{\text{intra,nb}} + U_{\text{self}} + U_{\text{host,self}} + U_{\text{bg}} + U_{\text{rec}},$$

where the uniform neutralizing background for non-neutral hosts or charged mobile species is

$$U_{\text{bg}} = -\frac{k_e \pi}{2 \alpha^2 V} Q_{\text{tot}}^2, \qquad Q_{\text{tot}} = Q_{\text{host}} + \sum_m z_{s(m)}.$$

Chemical potentials follow Adams's grand-canonical convention on either the direct Adams $B$ axis or the 1 M standard-state reservoir axis $B_{\text{ref}}$ ($V_{\text{ref}} = 1.6605390666\;\text{nm}^3$):

$$B = B_{\text{ref}} + \ln\!\left(\frac{V_{\text{region}}}{V_{\text{ref}}}\right), \qquad \Delta G(\text{gas}\to\text{site}) = R T\, B_{\text{ref},1/2}.$$

With `gas_reference = auto` (default), each rigid species' bare vacuum intramolecular energy $U_{\text{gas}}$ (1-4 + 1-5+ pairs) is automatically subtracted on insertion and added on deletion, so $B_{\text{ref}} = 0$ corresponds strictly to a 1 M ideal gas while `dupme-gcmc energy` reports the exact unshifted OpenMM `NonbondedForce` potential energy (`U_openmm_direct` and `U_openmm_recip`).

---

## Configuration Example

Configs use plain `key = value` lines (`#` comments) with `[species NAME]` blocks (single-species `MC-Engine-1-DU-PME` configs remain 100% supported without `[species]` headers):

```ini
box = 7.78 7.56 6.54
temperature = 300.0
cutoff = 1.0
alpha = 2.628260884878466
mesh = 75 72 64
order = 5

recip_mode = update             # update (DU-PME) | full | pgp_full | static | sf
refresh_every = 32
pending_age_limit = 128
pending_capacity = 16384

host_file = host.sites          # fixed protein + ATP + Mg2+ sites
host_pdb = host.pdb
seed = 20261216

# SACP schedule
sacp_species = FRG
sacp_b_axis = ref               # ref (B_ref on 1 M axis) | adams (direct Adams B)
sacp_load_steps = 5000000       # optional opening load phase at sacp_b_start
sacp_b_start = 0.0
sacp_b_end = -50.0
sacp_b_step = 2.0
sacp_direction = down           # down | up | both (computes hysteresis z-scores)
sacp_replicates = 1
sacp_steps_per_window = 1000000
sacp_equil_per_window = 250000
sacp_blocks = 8

# Live-flushed outputs
summary_file = sacp_summary.json
windows_csv = sacp_windows.csv
pdb_file = sacp_traj.pdb
pdb_every = 250000
pdb_all_steps = 1               # 1 = print active fragments across load + all windows
pdb_include_host = 0            # 0 = active mobile species only (overlay with host.pdb)
grid_dx = frg_occupancy.dx      # OpenDX 3D occupancy grid (Angstroms)
grid_spacing = 0.05

[species FRG]
template_file = frg.template
positions_file = empty.pos
region = sphere 3.61 3.16 3.45 1.20
B_ref = 0.0
move_weights = 1 1 2 2          # insertion, deletion, translation, rotation
max_translation = 0.05          # nm
max_rotation_deg = 25.0         # degrees
max_molecules = 20              # saturation cap (0 = unlimited)
pivot = com                     # com (recommended for polyatomics) | site0
gas_reference = auto
```

---

## File Formats & Practical Run Notes

- **`template_file` (`.template`):** Optional header lines `name <RES3>` and `intra_mode all_excluded | exceptions`, followed by one site per line:
  `x y z q sigma epsilon [atom_name] [element]` (local coords in `nm`, `e`, `nm`, `kJ/mol`).
  When `intra_mode = exceptions`, add OpenMM-equivalent exception lines `excl i j chargeProd sigma epsilon` (0-based site indices; `chargeProd = 0, eps = 0` for 1-2/1-3 pairs, Amber-scaled values for 1-4 pairs; unlisted pairs are treated as 1-5+ nonbonded).
- **`host_file` (`host.sites`):** One fixed atom per line:
  `x y z q sigma epsilon [atom_name] [res_name] [res_id] [chain] [element]`.
- **`positions_file` (`.pos`):** Initial mobile-molecule coordinates (`x y z` in `nm`, `n_sites` consecutive lines per molecule; empty file starts from `N = 0`).
- **Choosing $B_{\text{ref}}$ ranges in dry SACP:**
  - **Neutral fragments** (e.g., imidazole, 2-aminopyrimidine, neutral amines): typically span `sacp_b_start = 0` to `sacp_b_end = -40` (or `-50`).
  - **Charged fragments** (e.g., `+1 e` alkylammonium probes in an anionic ATP/Glu/Asp pocket): gas-phase electrostatics are stronger, so unbinding transitions often sit near `B_ref = -90` to `-140` (use `sacp_b_end = -160` to see full emptying).
- **Performance tips (100% bit-identical):**
  - On large protein meshes (`64³–96³`), raise `refresh_every = 32` and `pending_age_limit = 128` to cut FFT refresh overhead without altering any Metropolis decision.
  - Each `dupme-gcmc` process uses 1 CPU core — launch WT, mutants, fragments, or replicates concurrently across CPU cores for linear throughput scaling.
  - Live progress is flushed to `stderr` after each window (and every 250k steps during `sacp_load_steps`); `sacp_traj.pdb` and `sacp_windows.csv` flush incrementally so you can inspect trajectories in PyMOL mid-run.

---

## CLI & Python API

```text
dupme-gcmc selftest                     # 23 built-in C++ algebraic, DU-PME vs Full, charged-bg, & Poisson checks
dupme-gcmc energy    <config.cfg>       # OpenMM-matched energy breakdown (JSON)
dupme-gcmc run       <config.cfg>       # Fixed-B multi-species GCMC/NVT run
dupme-gcmc sacp      <config.cfg>       # Traditional SACP sweep (optional load phase, down/up/both, PDB + DX)
dupme-gcmc titration <config.cfg>       # Equilibrium B-titration (optional B-REX via rex_every + Langmuir fit)
dupme-gcmc bench     <config.cfg>       # Per-trial DU-PME vs RecipFull timing breakdown

dupme-prep    ...                       # Protein + ATP + Mg2+ + Fragment prep + OpenMM parity check
dupme-analyze <run_dir>                 # Site clustering, Langmuir B_half/dG fit, contacts, & PyMOL script
dupme-oracle  <config.cfg> --compare    # Standalone OpenMM Reference energy cross-check
```

You can also invoke the engine via `python -m dupme_gcmc <subcmd>` or import it in Python:

```python
import dupme_gcmc

print("Binary:", dupme_gcmc.find_exe())
print("TIP3P template:", dupme_gcmc.fixture_path("tip3p.template"))
proc, report = dupme_gcmc.run_engine("selftest")
assert report["pass"]
```

## Verification Suite

```bash
# Built-in C++ self-test (no Python/OpenMM required):
dupme-gcmc selftest

# Full 13-test Python + OpenMM Reference acceptance suite (TIP3P, 4-species charged ATP/Mg2+/2AP/HOH,
# MEK1+ATP+Mg2+ under AMBER14 & CHARMM36, charged SMILES, bit-identical hydrated DU-PME vs Full hash,
# end-to-end SACP + site clustering, and B-REX titration):
python python/test_dupme_gcmc.py
```

---

## Repository Layout

```text
CMakeLists.txt             CMake build, install targets, and CTest registration
pyproject.toml / setup.py  PEP 517 Python package build (compiles & bundles C++17 binary)
build_msvc.bat / .sh       Direct MSVC (Windows) and GCC/Clang (Linux/macOS/WSL) build scripts
src/                       C++17 DU-PME multi-species GCMC / SACP / titration engine
dupme_gcmc/                Installable Python package (CLIs, prep, OpenMM oracle, analyzer, bundled templates)
fixtures/                  Verified TIP3P, Mg2+, CHARMM36 ATP4-, 2AP, ideal-gas, & MEK1+ATP+Mg2+ fixtures
examples/                  Backward-compatible example config
python/                    Compatibility script shims and full acceptance test suite
third_party/pocketfft/     Vendored header-only pocketfft (BSD-3-Clause)
.github/workflows/ci.yml   Cross-platform CI (Linux, macOS, Windows: CMake + CTest + pip install)
```

## License & Third-Party Notices

- **`dupme-gcmc`** is released under the [MIT License](LICENSE).
- Built on the exact DU-PME core of [**MC-Engine-1-DU-PME**](https://github.com/dgazgalis/MC-Engine-1-DU-PME) (MIT License).
- `third_party/pocketfft/pocketfft_hdronly.h` is Copyright (C) 2010–2018 Max-Planck-Society and distributed under the [BSD-3-Clause License](third_party/pocketfft/LICENSE.md).
