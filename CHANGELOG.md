# Changelog

## v1.1.0

Correctness, performance, and physics upgrades across the C++17 engine and Python tooling:

- **Exact detailed balance for asymmetric insertion/deletion weights:** Added the `w_del / w_ins` (insertion) and `w_ins / w_del` (deletion) Hastings factors in GCMC acceptance, and rejected invalid one-sided `move_weights` (`w_ins == 0` with `w_del > 0` or vice versa) at config load.
- **Overlap & NaN safety:** Early-returned immediately on `r^2 < overlap^2` in `pose_vs_host` and `pose_vs_molecules` (preventing `0/0` `NaN` fallthrough on exact overlaps), guarded `!std::isfinite(dU_gcmc)` before acceptance, and replaced `std::min(1.0, acc)` (which auto-accepted `NaN` in C++) with a NaN-safe acceptance check.
- **Steric-clash short-circuit & exact fixed-host cavity bias:** Short-circuited dead real-space steric clashes before reciprocal-space `price()` (checking the static host first) and added exact fixed-host cavity-biased insertion sampling (`cavity_bias = 1`, `cavity_grid_spacing`, `cavity_core_radius`, `cavity_min_weight`) with exact Metropolis–Hastings reweighting.
- **TE2 reciprocal-space & static host speedups:** Ported `ToeplitzSubBox` (`use_subbox = 1`), multi-species `PendingBuffer` coalescing (`coalesce_pending = 1`), and `PatchToeplitz` (`patch_toeplitz = 1`) into `RecipUpdate`, and replaced heap-vector `host_cells_` with a contiguous cell-sorted CSR `SharedHost` neighbor grid.
- **Shared memory & multi-threaded B-REX `titration`:** Made `Mesh`, `SharedHost`, and `CavityGrid` immutable and shared across `titration` replicas and `sacp` replicates via `std::shared_ptr<const ...>`, and parallelized `titration` replica epochs across threads (`titration_threads = 0` auto) with bit-identical results to serial execution.
- **OpenMM isotropic LJ dispersion tail correction:** Added exact $O(n_{\text{species}}^2)$ analytical dispersion correction (`dispersion_correction = 1`) matching OpenMM `NonbondedForce` (`useDispersionCorrection = True`) to `< 1e-9 kJ/mol`; automatically enabled by `dupme-prep --with-water` (override with `--dispersion-correction` / `--no-dispersion-correction`) and verified by `dupme-oracle`.
- **Expanded verification:** Increased built-in C++ self-tests from 23 to 49 checks and Python/OpenMM acceptance suite from 13 to 16 checks.

## v1.0.0

First release of **Protein MC Engine 1 (`dupme-gcmc`)**, extending [MC-Engine-1-DU-PME](https://github.com/dgazgalis/MC-Engine-1-DU-PME) to protein + cofactor + fragment GCMC and SACP.

- Multi-species GCMC/NVT via `[species NAME]` blocks (backward-compatible with single-species configs).
- Non-neutral hosts and charged mobile species with OpenMM's uniform neutralizing background $U_{\text{bg}}$.
- Intramolecular 1-2/1-3/1-4 OpenMM exceptions, 1-5+ pairs, COM rotation pivots, and automatic vacuum reference subtraction (`gas_reference = auto`).
- Native `sacp` (optional opening load phase, down/up sweeps, live PDB trajectory + OpenDX grid) and `titration` ($B$-replica exchange + Langmuir $B_{1/2}$ fit) subcommands.
- Pip- and CMake-installable packaging (`dupme-gcmc`, `dupme-prep`, `dupme-analyze`, `dupme-oracle`) with bundled TIP3P, Mg²⁺, ATP⁴⁻, and 2AP templates.
- 23 built-in C++ self-tests, 13-test Python/OpenMM Reference acceptance suite, and cross-platform GitHub Actions CI.
