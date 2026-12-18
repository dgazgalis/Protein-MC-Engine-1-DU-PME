# Protein MC Engine 1 — Biomolecular GCMC & SACP with DU-PME

[![CI](https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME/actions/workflows/ci.yml/badge.svg)](https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

`dupme-gcmc` runs Grand Canonical Monte Carlo (GCMC) and Simulated Annealing of Chemical Potential (SACP) for small-molecule fragments and water on fixed proteins with cofactors like ATP and Mg²⁺.

It builds on [MC-Engine-1-DU-PME](https://github.com/dgazgalis/MC-Engine-1-DU-PME). The reciprocal-space engine is the same exact deferred-update PME (DU-PME) code, matching OpenMM's SPME conventions (`kCoulomb = 138.93545764438198 kJ mol^-1 nm e^-2`, cardinal B-splines with modulus repair, strict IEEE-754 math). The C++ engine has no external dependencies beyond vendored [pocketfft](third_party/pocketfft/LICENSE.md).

## What Changed from MC-Engine-1-DU-PME

- **Multiple mobile species:** Define one or more `[species NAME]` blocks (e.g. fragment + water). Single-species configs from `MC-Engine-1-DU-PME` still work as-is.
- **Charged hosts and fragments:** Allows non-neutral hosts (protein + ATP⁴⁻ + Mg²⁺) and charged probes (e.g. protonated amines). Includes OpenMM's neutralizing background term, $U_{\text{bg}} = -\frac{k_e \pi}{2 \alpha^2 V} Q_{\text{tot}}^2$.
- **Polyatomic fragments:** Supports OpenMM 1-2/1-3 exclusions, 1-4 scaled Coulomb/LJ exceptions, and 1-5+ nonbonded pairs (`intra_mode = exceptions`). Rotations pivot around the geometric center (`pivot = com`), and `gas_reference = auto` subtracts the vacuum intramolecular energy so $B_{\text{ref}} = 0$ is a 1 M ideal gas.
- **Exact TE2 reciprocal & host-pocket speedups:** Automatically uses exact $(2L)^3$ `ToeplitzSubBox` refreshes for localized spherical pockets, multi-species `PendingBuffer` coalescing, `PatchToeplitz` contractions for large molecules/batches, a contiguous CSR static host neighbor grid, early steric-clash short-circuiting before reciprocal pricing, and exact fixed-host cavity-biased insertion sampling (`cavity_bias = 1`).
- **SACP and parallel $B$-titration:** `sacp` runs an optional load phase followed by down/up sweeps with block errors, PDB frames, and OpenDX occupancy grids. `titration` runs fixed $B$ ladders with optional $B$-replica exchange, a one-site Langmuir fit, shared read-only host/mesh/cavity structures across replicas, and multi-threaded replica epochs (`titration_threads`, bit-identical to serial execution).
- **Optional OpenMM dispersion tail correction:** Exact analytical isotropic LJ dispersion tail correction (`dispersion_correction = 1`) matching OpenMM's `useDispersionCorrection = True` to `< 1e-9 kJ/mol`, automatically enabled by `dupme-prep --with-water`.
- **Python prep and analysis:** `dupme-prep` builds inputs from PDB/SMILES/OpenMM XML, `dupme-oracle` checks energies against OpenMM Reference, and `dupme-analyze` clusters poses into ranked binding sites with a PyMOL script.

## Install

Needs a C++17 compiler (GCC, Clang, or MSVC) and CMake >= 3.16.

### With Conda / Mamba (includes OpenMM + RDKit for prep and verification)

```bash
mamba create -n dupme-gcmc -c conda-forge python=3.12 numpy scipy openmm rdkit cmake cxx-compiler
mamba activate dupme-gcmc

git clone https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME.git
cd Protein-MC-Engine-1-DU-PME
pip install .

dupme-gcmc selftest
```

### Existing Python environment

```bash
pip install git+https://github.com/dgazgalis/Protein-MC-Engine-1-DU-PME.git
# or from a local clone:
pip install .
```

On Windows without admin rights, use `pip install --user .`. If the user `Scripts` directory isn't on `PATH`, run `python -m dupme_gcmc selftest` (or `python -m dupme_gcmc.prep_system`, `python -m dupme_gcmc.analyze_sacp`, `python -m dupme_gcmc.openmm_oracle`).

### C++ binary only (CMake or direct scripts)

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
cmake --install build --prefix /usr/local
```

Or compile directly with `bash build_gcc.sh` (Linux/macOS/WSL, `-O3 -march=native`) or `cmd /c build_msvc.bat` (Windows MSVC).

> **Windows timing note:** `pocketfft` turns off SIMD under MSVC, so mesh FFTs are ~1.7–2× slower than GCC/Clang `-O3 -march=native` on the same CPU. Use Linux/WSL with `build_gcc.sh` if you care about throughput.

## Running a Protein + ATP + Mg²⁺ + Fragment SACP

### 1. Prepare inputs

```bash
# Bundled MEK1-hinge + ATP + Mg2+ fixture with 2-aminopyrimidine:
dupme-prep \
  --pdb fixtures/mek1_hinge_atp_mg.pdb \
  --fragment-template fixtures/2ap.template --fragment-name 2AP \
  --outdir runs/mek1_2ap \
  --sphere-around ATP --sphere-radius 1.2 \
  --b-start 0.0 --b-end -36.0 --b-step 2.0 \
  --steps-per-window 50000 --equil-per-window 25000 \
  --direction both --replicates 2 \
  --verify-openmm
```

Other input modes supported by `dupme-prep`:

```bash
# Custom Amber Meagher ATP XML + OpenFF/GAFF fragment XML:
dupme-prep --pdb complex.pdb --atp-xml ATP.xml --fragment frag.pdb --fragment-xml frag.xml --outdir runs/custom --verify-openmm

# Fragment from SMILES or SDF/MOL2 (RDKit MMFF94/MOL2 charges + GAFF-2.11 LJ):
dupme-prep --pdb complex.pdb --smiles "C[NH3+]" --fragment-name MAM --outdir runs/mam --verify-openmm

# Fragment + TIP3P water co-solvent (auto-enables OpenMM LJ dispersion_correction = 1):
dupme-prep --pdb complex.pdb --fragment-template fixtures/2ap.template --with-water --water-b-ref -9.95 --outdir runs/hyd --verify-openmm

# Pre-built OpenMM System XML + PDB:
dupme-prep --openmm-system host_system.xml --pdb host.pdb --fragment frag.pdb --fragment-system frag_system.xml --outdir runs/omm --verify-openmm
```

Under `--ff amber14` (default), protein residues use `amber14/protein.ff14SB.xml`, `MG` uses Li–Merz 2013 12-6 CM (`amber14/tip3p.xml`), and `ATP`/`ADP` uses `--atp-xml` if given or OpenMM's `charmm36.xml` ATP⁴⁻ parameters otherwise (adding missing crystal hydrogens automatically). Pass `--ff charmm36` to parameterize the whole host in CHARMM36.

### 2. Run SACP or $B$-titration

```bash
dupme-gcmc sacp runs/mek1_2ap/sacp.cfg
# or equilibrium B-titration (with B-replica exchange when rex_every > 0):
dupme-gcmc titration runs/mek1_2ap/titration.cfg
```

### 3. Cluster sites and open in PyMOL

```bash
dupme-analyze runs/mek1_2ap --hydration-dg -20.5 --hydration-source "literature"
pymol runs/mek1_2ap/visualize_sacp.pml
```

This clusters fragment poses across windows, fits Langmuir $B_{\text{ref},1/2}$ and $\Delta G(\text{gas}\to\text{site}) = R T B_{\text{ref},1/2}$, reports minimum atom-to-atom distances to nearby host residues (including ATP and Mg²⁺), and writes `sites.json`, `sites.pdb`, and `visualize_sacp.pml`.

## Energy & Adams $B$ Conventions

Units are `nm`, `kJ/mol`, `K`, and elementary charge `e`, matching OpenMM `NonbondedForce` PME with plain cutoff, no switching function, Lorentz–Berthelot LJ combining rules, and optional analytical isotropic LJ dispersion correction (`dispersion_correction = 1`, enabled automatically by `dupme-prep --with-water`, disabled by default for dry vacuum SACP):

$$U_{\text{total}} = U_{\text{LJ}} + U_{\text{disp}} + U_{\text{real}} + U_{\text{excl}} + U_{14} + U_{\text{intra,nb}} + U_{\text{self}} + U_{\text{host,self}} + U_{\text{bg}} + U_{\text{rec}}$$

On the 1 M standard-state reservoir axis ($V_{\text{ref}} = 1.6605390666\;\text{nm}^3$),

$$B = B_{\text{ref}} + \ln\!\left(\frac{V_{\text{region}}}{V_{\text{ref}}}\right).$$

GCMC insertion and deletion acceptance includes the exact proposal-weight Hastings ratio ($w_{\text{del}} / w_{\text{ins}}$ on insertion, $w_{\text{ins}} / w_{\text{del}}$ on deletion; one-sided `w_ins` or `w_del` is rejected at config load) and, when `cavity_bias = 1` with a non-empty host, the exact voxel-weight Hastings correction. With `gas_reference = auto`, the isolated molecule's vacuum intramolecular energy (1-4 + 1-5+ pairs) is subtracted on insertion and added on deletion so $B_{\text{ref}} = 0$ is a 1 M ideal gas. `dupme-gcmc energy` prints the unshifted OpenMM `NonbondedForce` energy (`U_openmm_direct`, `U_openmm_recip`, `U_total`).

## Config Format

Plain `key = value` lines (`#` starts a comment) with `[species NAME]` sections. Relative paths resolve against the config file's directory.

```ini
box = 7.78 7.56 6.54
temperature = 300.0
cutoff = 1.0
alpha = 2.628260884878466
mesh = 75 72 64
order = 5

recip_mode = update             # update | full | pgp_full | static | sf
refresh_every = 32
pending_age_limit = 128
pending_capacity = 16384
use_subbox = 1                  # exact (2L)^3 ToeplitzSubBox when spherical pocket < full mesh
coalesce_pending = 1            # exact per-molecule pending buffer coalescing
patch_toeplitz = 1              # exact PatchToeplitz own_term & large cross_term
dispersion_correction = 0       # 1 for OpenMM isotropic LJ tail correction (auto-set by --with-water)
cavity_bias = 1                 # exact fixed-host cavity-biased insertion sampling (when host non-empty)
titration_threads = 0           # 0 = auto threads for `titration` replica epochs; 1 = serial

host_file = host.sites
host_pdb = host.pdb
seed = 20261216

sacp_species = MAM
sacp_b_axis = ref               # ref | adams
sacp_load_steps = 5000000       # optional opening load at sacp_b_start
sacp_b_start = 0.0
sacp_b_end = -50.0
sacp_b_step = 2.0
sacp_direction = down           # down | up | both
sacp_replicates = 1
sacp_steps_per_window = 1000000
sacp_equil_per_window = 250000
sacp_blocks = 8

summary_file = sacp_summary.json
windows_csv = sacp_windows.csv
pdb_file = sacp_traj.pdb
pdb_every = 250000
pdb_all_steps = 1               # emit PDB frames across load + all windows
pdb_include_host = 0            # mobile species only (overlay with host.pdb)
grid_dx = mam_occupancy.dx      # OpenDX occupancy grid (Angstroms)
grid_spacing = 0.05

[species MAM]
template_file = mam.template
positions_file = empty.pos
region = sphere 3.61 3.16 3.45 1.20
B_ref = 0.0
move_weights = 1 1 2 2          # insertion, deletion, translation, rotation
max_translation = 0.05
max_rotation_deg = 25.0
max_molecules = 20              # 0 = unlimited
pivot = com                     # com | site0
gas_reference = auto
```

### Data file formats

- **`.template`**: optional `name <RES3>` and `intra_mode all_excluded | exceptions`, then one site per line: `x y z q sigma epsilon [atom_name] [element]`. In `exceptions` mode, list OpenMM exceptions as `excl i j chargeProd sigma epsilon` (0-based indices; `chargeProd=0, eps=0` for 1-2/1-3 pairs, scaled values for 1-4; unlisted pairs are normal 1-5+ nonbonded).
- **`host.sites`**: `x y z q sigma epsilon [atom_name] [res_name] [res_id] [chain] [element]`, one fixed site per line.
- **`.pos`**: `x y z` in `nm`, `n_sites` consecutive lines per molecule (empty file starts at `N = 0`).

### Practical notes

- **Dry SACP $B_{\text{ref}}$ ranges:** neutral fragments typically empty between `0` and `-40` (or `-50`). Charged `+1` amines in a dry anionic ATP/Glu/Asp site bind much tighter in vacuum and typically unbind around `-90` to `-140`.
- **Deferral tuning:** on `64³–96³` protein meshes, setting `refresh_every = 32` and `pending_age_limit = 128` cuts FFT overhead substantially while giving bit-identical trajectories.
- **Parallelism:** `run` and `sacp` use 1 CPU thread per process (run WT, mutants, fragments, or replicates in separate processes across cores; `sacp` replicates share immutable host/mesh/cavity structures in memory). `titration` (including $B$-REX with `rex_every > 0`) shares immutable host, PME mesh, and cavity-grid memory across all replicas and executes independent replica epochs in parallel across `titration_threads` (default `0` = auto; bit-identical to `titration_threads = 1`). Progress prints to `stderr`, and `sacp_traj.pdb` / `sacp_windows.csv` flush incrementally so you can check runs mid-flight.

## CLI & Tests

```text
dupme-gcmc selftest                     # 49 built-in C++ checks
dupme-gcmc energy    <config.cfg>       # OpenMM-matched energy terms (JSON)
dupme-gcmc run       <config.cfg>       # Fixed-B GCMC/NVT run
dupme-gcmc sacp      <config.cfg>       # SACP sweep
dupme-gcmc titration <config.cfg>       # Equilibrium B-titration (optional rex_every)
dupme-gcmc bench     <config.cfg>       # Per-trial DU-PME vs RecipFull timing

dupme-prep    ...                       # Build host.sites / templates / configs
dupme-analyze <run_dir>                 # Site clustering, B_half, contacts, PyMOL script
dupme-oracle  <config.cfg> --compare    # Cross-check energy against OpenMM Reference
```

Full acceptance suite (requires OpenMM + RDKit):

```bash
python python/test_dupme_gcmc.py
```

## License

- Released under the [MIT License](LICENSE).
- Built on [MC-Engine-1-DU-PME](https://github.com/dgazgalis/MC-Engine-1-DU-PME) (MIT License).
- `third_party/pocketfft/pocketfft_hdronly.h` is Copyright (C) 2010–2018 Max-Planck-Society ([BSD-3-Clause](third_party/pocketfft/LICENSE.md)).
