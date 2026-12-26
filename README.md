# Delta-Bio-MPC: Formally Certified Private Sequence Alignment & Virtual Drug Screening

Apache-2.0 open-source cryptographic circuits, zero-solver formal proof receipts (`BV-LRAT` / Netlist-TV), and live `MP-SPDZ v0.4.4` protocols (`3PC Rep3` + `2PC Yao`) for privacy-preserving bioinformatics and pharmaceutical screening.

All benchmark numbers below were executed live on localhost (`MP-SPDZ v0.4.4`, `replicated-ring-party.x -R 64`, `replicated-bin-party.x`, `yao-party.x`, 3-party TLS) and independently verified with zero-solver `LRAT` proof replay (`RAT = 0`, `0` Z3 / `0` CaDiCaL in the trusted computing base).

## Modules

### 1. `packchem_mpc/` — Private Pharmaceutical Virtual Drug Screening (`PackChem-MPC`)
Zero-carry lane packing inside $`\mathbb{Z}_{2^{64}}`$ (`5 x 12b` for `ECFP4-2048`/`ECFP4-1024`; `8 x 8b` for `MACCS-166`) combined with division-free rational linearizations for Tanimoto, Sørensen–Dice, asymmetric Tversky, and exact substructure queries.
- **100,000-compound `ECFP4-2048` pre-shared at-rest screening (`tau = 0.85`):** `3.56 MB` global communication (`1.23 MB` P0), `83` rounds, `0.871 s` localhost wall time, `100,000 / 100,000` bit-exact parity (`8` verified hits across real FDA-approved drugs and knife-edge boundary pairs).
  - **`43.9x`** leaner online communication than the optimal zero-padding Boolean CSA `Rep3` baseline (`156.14 MB`).
  - **`5,604.7x`** leaner than live `MP-SPDZ v0.4.4` 2PC Yao (`19,930.18 MB`) and **`3,745.4x`** leaner than 2-row Half-Gates Yao (`13,318.40 MB`).
- **100,000-compound `MACCS-166` (`8 x 8b` full 64-bit packing, `tau = 0.85`):** `2.52 MB` global, `80` rounds, `0.054 s` (`54 ms` live).
- **100,000-compound exact substructure (`Q subset L`):** `1.54 MB` global, `79` rounds, `0.691 s` (`22.8` joint ANDs/compound).
- **Honest fresh-upload tradeoff:** One-time secret-sharing upload of the packed 5-lane `sint` matrix costs `327.68 MB` (`25.88 MB` for CSA binary `sbits`), so `PackChem-MPC` crosses over at **`Q >= 2`** queries and converges to `43.9x` in persistent consortium deployments.
- **Zero-trust certification:** `5` split Basic Bristol circuits + `7` `u128`/algebraic lemmas (`12` receipts, `2,084,113` source RUP + `1,047,983` netlist-TV RUP, `RAT = 0`, `self_xor = 0`, `46/46` tamper checks rejected, `5/5` semantic mutants rejected, byte-identical HIT vs. NO-HIT transcripts).

### 2. `delta_swg_protein/` — Certified Private Protein `BLOSUM62` & Local Smith-Waterman-Gotoh (`Delta-SWG-Protein`)
Difference-encoded Basic Bristol circuits paired with `16 x 4b` lane-packed ring-hybrid `BLOSUM62` scoring (`9.29` `Rep3` AND-eq/cell) and column-reused `1-of-20` OT-share + `0`-AND Free-XOR for 2PC Yao.
- **Protein Local SWG (`BLOSUM62`, `PRKACA 96 x 1,000`, `96,000` cells, `tau = 128`):** **`3.23 MB`** global communication in 3PC `Rep3` (`1.80 s` localhost); `HBB 64 x 500`: `1.10 MB` (`19.35x` comm cut / `529.53x` localhost speedup vs. textbook `sbitint(16)`).
- **Protein Semi-Global (`BLOSUM62`, `HBB 64 x 500`):** `0.91 MB` in 3PC `Rep3` (`21.80x` comm cut / `315.16x` speedup) and `66.75 MB` incl. OT in 2PC Yao (`14.33x` comm cut / `25.72x` speedup).
- **DNA Local SWG (`100 x 1,000`, `GRCh38 ZNF717`):** `1.68 MB` in 3PC `Rep3` (`22.50x` comm cut / `581.42x` speedup) and `137.87 MB` / `0.117 s` in 2PC Yao (`18.38x` comm cut / `70.87x` speedup).
- **Zero-trust certification:** `11` Basic Bristol circuits + `4` `--mpc-split` + `6` lemmas (`17` receipts, `4,271,181` source RUP, `RAT = 0`, `73/73` tamper checks rejected, `16/16` byte-identical HIT vs. NO-HIT leakage checks).

### 3. `delta_gotoh/` — Certified Private DNA Affine-Gap Alignment (`Delta-Gotoh`)
Proven-minimal Basic Bristol affine-gap DP cells (`DNA_Affine1 = 18` ANDs/cell, `DNA_minimap2/2 = 26` ANDs/cell, `DNA_BWAMEM = 40` ANDs/cell) with formally verified locally self-inductive range invariants.
- **Global banded DNA alignment (`n = 1,000`, `T = 10%`, `GRCh38 ZNF717`):**
  - 3PC TLS `Rep3` (`DNA_minimap2/2`): **`1.09 MB`** global communication (`29.72x` comm cut / `351.91x` speedup vs. `sbitint(16)` `Rep3`).
  - 2PC Yao: `58.32 MB` / `0.070 s` (`DNA_Affine1`, `37.71x` comm cut), `84.13 MB` / `0.089 s` (`DNA_minimap2/2`, `26.14x` comm cut), `129.39 MB` / `0.142 s` (`DNA_BWAMEM`, `17.00x` comm cut). Scales to `n = 10,000` (`6.95–16.37 s` localhost).
- **Zero-trust certification:** `8` Basic Bristol circuits + `5` inductive/boundary lemmas (`6,776,425` source RUP, `RAT = 0`, `55/55` tamper checks rejected, `100%` exact Gotoh parity).

## Reproducing Locally

Each subdirectory includes its own `RESULTS.md`, verified JSON datasets, `.bristol` circuits, `.axiom` specifications, and `pytest` suite (`tests/`):

- **Pure-Python / Bristol functional & receipt schema tests** require Python `3.10+` and `pytest` (no solver required).
- **Live MPC execution tests** require `MP-SPDZ v0.4.4` on Linux / WSL2 (`yao-party.x`, `replicated-bin-party.x`, `replicated-ring-party.x`).
- **Zero-solver LRAT proof replay** verifies all `.lrat.json` receipts without any external SMT or SAT solver.

## Open-Science Grant & Roadmap (Manifund)

Development of WAN multi-host cloud benchmarks, multi-sequence batch screening pipelines, and open integration adapters for DNA synthesis biosecurity screening and virtual drug discovery is currently seeking open-science grant support on Manifund:

- **Manifund Project:** [Fast Private Sequence Alignment and Drug Screening with MPC](https://manifund.org/projects/fast-private-sequence-alignment-and-drug-screening-with-mpc)

## License

Apache License 2.0 — see [LICENSE](LICENSE).
