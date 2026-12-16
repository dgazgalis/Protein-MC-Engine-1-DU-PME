# Changelog

## v1.0.0 — Protein MC Engine 1 Initial Release

Production biomolecular GCMC & SACP engine built on the exact DU-PME core of [`MC-Engine-1-DU-PME`](https://github.com/dgazgalis/MC-Engine-1-DU-PME).

### Added
- **Multi-species GCMC & NVT core** (`[species NAME]` config blocks) with full backward compatibility for single-species `MC-Engine-1-DU-PME` configs.
- **Charged hosts and mobile species** with exact OpenMM Ewald neutralizing background $U_{\text{bg}}$ and incremental $\Delta U_{\text{bg}}$.
- **Polyatomic intramolecular topology** supporting OpenMM 1-2/1-3 exclusions, 1-4 scaled Coulomb/LJ exceptions, 1-5+ nonbonded pairs, geometric COM rotation pivots, and automatic ideal-gas reference subtraction (`gas_reference = auto`) on the 1 M $B_{\text{ref}}$ axis.
- **Native `sacp` protocol** with optional opening load phase (`sacp_load_steps`), `down` / `up` / `both` sweeps with hysteresis $z$-scores, block-averaged error bars, live-flushed multi-frame PDB trajectories, CSV window tables, and 3D OpenDX occupancy grids.
- **Native `titration` protocol** with $O(1)$ nearest-neighbor Replica Exchange in $B$ (`rex_every`), drift reporting, and one-site Langmuir $B_{1/2}$ / $\Delta G$ fitting.
- **Installable Python package & CLIs** (`pip install .` & `cmake --install`): `dupme-gcmc`, `dupme-prep`, `dupme-analyze`, and `dupme-oracle`, plus bundled verified `tip3p`, `mg2`, `atp_c36`, `2ap`, and `ideal` templates.
- **Verification & CI:** 23 built-in C++ self-tests (`dupme-gcmc selftest`), 13-test Python + OpenMM 8.4 Reference acceptance suite (`python/test_dupme_gcmc.py`), and cross-platform GitHub Actions CI (Linux, macOS, Windows).
