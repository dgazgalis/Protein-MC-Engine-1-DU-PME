# Changelog

## v1.0.0

First release of **Protein MC Engine 1 (`dupme-gcmc`)**, extending [MC-Engine-1-DU-PME](https://github.com/dgazgalis/MC-Engine-1-DU-PME) to protein + cofactor + fragment GCMC and SACP.

- Multi-species GCMC/NVT via `[species NAME]` blocks (backward-compatible with single-species configs).
- Non-neutral hosts and charged mobile species with OpenMM's uniform neutralizing background $U_{\text{bg}}$.
- Intramolecular 1-2/1-3/1-4 OpenMM exceptions, 1-5+ pairs, COM rotation pivots, and automatic vacuum reference subtraction (`gas_reference = auto`).
- Native `sacp` (optional opening load phase, down/up sweeps, live PDB trajectory + OpenDX grid) and `titration` ($B$-replica exchange + Langmuir $B_{1/2}$ fit) subcommands.
- Pip- and CMake-installable packaging (`dupme-gcmc`, `dupme-prep`, `dupme-analyze`, `dupme-oracle`) with bundled TIP3P, Mg²⁺, ATP⁴⁻, and 2AP templates.
- 23 built-in C++ self-tests, 13-test Python/OpenMM Reference acceptance suite, and cross-platform GitHub Actions CI.
