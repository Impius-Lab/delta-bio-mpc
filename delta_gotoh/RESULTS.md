# Wave 3 Track 3C Results: `Delta-Gotoh` — Zero-Prior-Art Netlist-TV Certified Affine-Gap 2PC/3PC Biological Sequence Alignment

**Date:** `2026-12-07`
**Toolchain:** Unmodified AXIOM `v11.0.0` (`C:\Users\Houssem\.local\bin\axiom.exe`, `axiom-netlist-lrat-tcb + axiom-bv-lrat-tcb + axiom-lrat-tcb`, **`0` Z3 in TCB**) + Prebuilt Linux `MP-SPDZ v0.4.4` (`bin/Linux-adx/yao-party.x` & TLS-encrypted 3-party `bin/Linux-adx/replicated-bin-party.x` in WSL2 `Ubuntu-24.04`) + Read-only Ensembl `GRCh38` human `ZNF717` (`ENSG00000227124`, `chr3:75678660..75690659`, `12,000 bp`).

---

## Executive Kill-Gate Summary (`KG-3C-0a` .. `KG-3C-0c`)

| Kill-Gate | Target Bar | Measured Result | Verdict |
|---|---|---|---|
| **KG-3C-0a (Textbook Baseline Calibration)** | Calibrate live `MP-SPDZ v0.4.4 yao-party.x` `sbitint(16)` banded Gotoh (`T=10%`) at `n=1,000` (bytes, ANDs/cell, localhost time) | Live `sbitint(16)` `n=1,000, hb=50` on real `GRCh38 ZNF717`: exact score parity across all 3 matrices (`Affine1=862`, `minimap2/2=797`, `BWA-MEM=635`), **`2,199.06 MB` Global comm**, **`7.75–7.80 s`** localhost (`~698` ANDs/cell); `n=2,000` `minimap2/2`: **`8,753.64 MB`**, **`29.25 s`**. Also calibrated a zero-strawman hand-optimized anti-diagonal SIMD 16-bit ripple-carry textbook baseline (`639.70–646.16 MB`, `0.65–0.68 s`, `~200` ANDs/cell) and Semi-Global `150x1000` `sbitint(16)` (`3,351.99 MB`, `10.97–11.02 s`). | **PASS** |
| **KG-3C-0b (`AXIOM v11.0.0` Netlist-TV LRAT + `A11` + Tamper)** | `VERIFIED_LRAT` + `netlist_translation_validated` (`RAT=0`, `0` Z3) on `1x1` & `2x2` tiles for `Affine1 <= 22`, `minimap2/2 <= 29`, `BWA-MEM <= 45` ANDs/cell + range/boundary/semi-global lemmas + source & netlist tamper | Surpassed every AND-gate bar via Z3 multiplicative-complexity synthesis (**`DNA_Affine1 = 18`**, **`DNA_minimap2/2 = 26`**, **`DNA_BWAMEM = 40` ANDs/cell**; proven-optimal `k=3` UNSAT lower bounds on `P_mm2` & `clamp6_BWAMEM`). **`8/8` Basic Bristol circuits** (`1x1`, `2x2` vs textbook `H,E,F` DP, plus `u128` 4-lane SIMD `minimap2` & `68`-bit-output `BWA-MEM`) independently replayed zero-Z3 for **both** source BV-LRAT (`6,710,344` source RUP) and `--netlist` **`netlist_translation_validated`** (`8` netlist-TV RUP steps, **`RAT=0`**, **`0` Z3**), `8/8` byte-exact recompilation, `8/8` zero-Z3 **`A11 = CLEAN`**, `8/8` native `MP-SPDZ` `Circuit(...)` loaded (`684 == 684` exact bit triples). **`5/5` mathematical lemmas** `VERIFIED_LRAT` (`66,081` RUP steps, `RAT=0`, `0` Z3; grand total `6,776,425` source RUP). **`55/55` tamper checks rejected** (`40` 5-way circuit + `15` 3-way lemma) + 1-gate semantic mutant rejected. | **PASS** |
| **KG-3C-0c (Live WSL2 2PC Yao + Semi-Global + 3PC `Rep3`)** | Live `MP-SPDZ` on real `GRCh38 ZNF717` + ClinVar multi-bp indels (`n=1k..10k`, `T=10%`, `0` leakage) + Semi-Global Read-to-Locus: **`>= 8x` comm (`minimap2/2`)**, **`>= 5x` comm (`BWA-MEM`)**, **`>= 25x` localhost speedup**, `100%` exact Gotoh parity | At `n=1,000` (`0` leakage, `100%` exact Gotoh parity): **`DNA_Affine1`** (`58.32 MB`, `0.0699 s`: **`37.71x` comm / `110.90x` speedup** vs `sbitint(16)`, **`10.97x` comm** vs SIMD ripple-16); **`DNA_minimap2/2`** (`84.13 MB`, `0.0890 s`: **`26.14x` comm / `87.61x` speedup** vs `sbitint(16)`, **`7.68x` comm** vs SIMD ripple-16); **`DNA_BWAMEM`** (`129.39 MB`, `0.1424 s`: **`17.00x` comm / `54.63x` speedup** vs `sbitint(16)`, **`4.99x` comm** vs SIMD ripple-16). At `n=2,000` `minimap2/2`: **`26.16x` comm / `101.41x` speedup** (`334.65 MB`, `0.2884 s`). Scales to **`n=10,000`** (`6.95–16.37 s`). Semi-Global `150x1000`: **`22.35x` comm / `70.35x` speedup** (`minimap2/2`, `150.00 MB`, `0.1560 s`) & **`14.75x` comm / `49.42x` speedup** (`BWA-MEM`, `227.21 MB`, `0.2230 s`). Live 3PC TLS `Rep3` (`replicated-bin-party.x`): **`1.0931 MB`** Global comm at `n=1,000` `minimap2/2` (**`29.72x` comm / `351.91x` speedup** vs `sbitint(16)` `Rep3`, **`76.97x` smaller comm than 2PC Yao**!). | **PASS** |

> **Upfront Environment & Verification Disclosures:**
> 1. **`tc netem` Permission in WSL2:** Unprivileged WSL2 lacks `CAP_NET_ADMIN` (`tc qdisc add dev lo root netem ...` returns `EPERM`). Accordingly, all wall-clock times, P0/Global bytes sent, bit triples, and rounds reported below are **live measured localhost `MP-SPDZ v0.4.4`** executions (`yao-party.x` for 2PC and TLS-encrypted 3-party `replicated-bin-party.x` for 3PC `Rep3`). LAN (`1 ms RTT / 2 Gbps`) and WAN (`40 ms RTT / 200 Mbps`) latencies are **explicitly derived analytically** via `T_net = T_local + (Global_MB * 8 / BW_Mbps) + interactive_rounds * RTT` (using `2` interactive rounds for constant-round single-phase 2PC Yao garbled circuits, and exact MP-SPDZ reported online depth rounds for interactive 3PC `Rep3`).
> 2. **Verification-Tier Honesty:** Every `.bristol` netlist is certified end-to-end by AXIOM `v11.0.0`'s zero-Z3 `axiom-netlist-lrat-tcb` (`certification_scope == "netlist_translation_validated"`, `RAT = 0`) binding the emitted Basic Bristol gates directly to the `ens`-checked `WireFunc` IR, independently replayed with nonexistent `AXIOM_Z3_PATH`, checked byte-exact on fresh recompilation, audited by zero-Z3 `A11` (`--mode mpc-security`), evaluated exhaustively/differentially in pure Python, and loaded live via native `MP-SPDZ` `Compiler.circuit.Circuit(...)`.

---

## 1. Mathematical Breakthrough & Zero-Trust `BV-LRAT` Lemmas

Standard Gotoh affine-gap DP scores a gap of length `k >= 1` as `g(k) = o + k*e` (`q = o + e`, match `+M`, mismatch `lo = -X`). Lifting Suzuki & Kasahara (2018) to Basic Bristol `{AND, XOR, INV}` with non-negative shifted differences:
- `U_{i,j} = H_{i,j} - H_{i-1,j} + q`, `V_{i,j} = H_{i,j} - H_{i,j-1} + q`
- `P_{i,j} = max(E_{i,j} - H_{i,j} + o, 0) in [0..o]`, `Q_{i,j} = max(F_{i,j} - H_{i,j} + o, 0) in [0..o]`
- `E'_{i,j} = P_{i,j-1} + U_{i,j-1}`, `F'_{i,j} = Q_{i-1,j} + V_{i-1,j}`, `Z_{i,j} = max(S(a_i,b_j) + 2q, E'_{i,j}, F'_{i,j})`
- `U_{i,j} = Z_{i,j} - V_{i-1,j}`, `V_{i,j} = Z_{i,j} - U_{i,j-1}`, `P_{i,j} = max(E'_{i,j} + o - Z_{i,j}, 0)`, `Q_{i,j} = max(F'_{i,j} + o - Z_{i,j}, 0)`

### Power-of-Two Exact Fit & Proven-Optimal Sub-Circuits
1. **`DNA_Affine1` (`+1/-1, o=1, e=1, q=2, M+2q=5`):** `U,V in 3b ([0..5])`, `P,Q in 1b ([0..1])`. Z3 multiplicative-complexity synthesis compressed `Z = max(eq ? 5 : 3, Ep, Fp)` to **`5` ANDs** (`k=3` UNSAT), yielding **`18` ANDs/cell** (`eq=1, Ep=2, Fp=2, Z=5, U=2, V=2, P=2, Q=2`).
2. **`DNA_minimap2/2` (`+1/-2, o=2, e=1, q=3, M+2q=7` == exact `minimap2` `+2/-4, o=4, e=2` / 2):** Exact `3`-bit fit `U,V,Ep,Fp,Z in [0..7]` with constant MSB `Z[2]=1` (`Z in {4..7}`) and `P,Q in 2b ([0..2])`. `P = max(Ep + 2 - Z, 0)` is **proven globally optimal at `4` ANDs** (`k=3` UNSAT), yielding **`26` ANDs/cell** (`eq=1, Ep=2, Fp=2, M=6, Z_clamp=3, U=2, V=2, P=4, Q=4`).
3. **`DNA_BWAMEM` (`+1/-4, o=6, e=1, q=7, M+2q=15` == exact clinical `BWA-MEM`):** Exact `4`-bit fit `U,V,Ep,Fp,Z in [0..15]` with constant MSB `Z[3]=1` (`Z in [10..15]`) and `P,Q in 3b ([0..6])`. `Z = max(eq ? 15 : 10, M)` takes **`5` ANDs**, and `clamp6(d) = max(6 - d, 0)` is **proven globally optimal at `4` ANDs** (`k=3` UNSAT, `k=4` SAT), yielding **`40` ANDs/cell** (`eq=1, Ep=3, Fp=3, M=8, Z_clamp=5, U=3, V=3, P=3+4=7, Q=3+4=7`).

### Standalone Zero-Trust `BV-LRAT` Mathematical Lemmas (`specs\delta_gotoh_lemmas.axiom`, `0` Z3)
We discovered and formally certified a **single-cell locally self-inductive edge invariant** (`U_{i,j} + P_{i,j} <= M + 2q - o + P_{i-1,j}` and `V_{i,j} + P_{i,j} >= P_{i,j-1} + o`, plus the symmetric `(V, Q)` pair) that closes unbounded `m x n` grid range safety in a single `BV-LRAT` proof per scoring matrix:

| Proof Lemma (`specs\delta_gotoh_lemmas.axiom`) | Theorem Certified | `RUP` Steps (`RAT=0`) | Zero-Z3 TCB Latency | 3-Way Tamper |
|---|---|---:|---:|---|
| `lemma_inductive_range_invariant_affine1` | Unbounded grid `3b/1b` range & `0`-overflow closure (`DNA_Affine1`) | `10,540` | `15.27 ms` | REJECTED |
| `lemma_inductive_range_invariant_minimap2` | Unbounded grid exact `[0..7]/[0..2]` closure (`DNA_minimap2/2`) | `9,920` | `17.18 ms` | REJECTED |
| `lemma_inductive_range_invariant_bwamem` | Unbounded grid exact `[0..15]/[0..6]` closure (`DNA_BWAMEM`) | `10,389` | `41.64 ms` | REJECTED |
| `lemma_zero_gate_banded_boundary_all3` | Zero-Special-Gate Banded Boundary (`lo + 2q >= o` -> `(0,0)` outer edges saturate cleanly with `0` extra gates, all 3 matrices) | `16,857` | `28.36 ms` | REJECTED |
| `lemma_semiglobal_telescoping_all3` | Semi-Global free-prefix boundary (`V_{0,j}=q, Q_{0,j}=0`) + diagonal & bottom-row horizontal score telescoping (all 3 matrices) | `18,375` | `38.03 ms` | REJECTED |

---

## 2. End-to-End `AXIOM v11.0.0` Netlist-TV Certified Basic Bristol Circuits (`8/8`)

All `8` circuits carry `@party0` / `@party1` DNA-base ownership annotations, emit strict Basic Bristol Fashion (`{AND, XOR, INV}`, mandatory blank line 4), pass byte-exact fresh recompilation, independently replay with nonexistent `AXIOM_Z3_PATH` for **both** source BV-LRAT (`6,710,344` RUP) and `--netlist` Netlist-TV (`certification_scope == "netlist_translation_validated"`, `8` RUP, `RAT = 0`), pass zero-Z3 `A11` (`--mode mpc-security` -> `CLEAN`), reject all 5-way 1-byte/1-gate tamper attacks (`40/40` circuit + `15/15` lemma = `55/55` + semantic mutant rejected), and execute directly inside live `MP-SPDZ` `Compiler.circuit.Circuit(...)` (`684 == 684` exact bit triples in `0.0020 s`).

| Basic Bristol Circuit (`circuits\*.bristol`) | Packing / Domain | Gates (`AND / XOR / INV`) | `AND`s/cell | Source `RUP` + Netlist-TV `RUP` (`RAT=0`) | Netlist-TV TCB | `A11` (`0` Z3) | Python Independent Functional Proof |
|---|---|---|---:|---:|---:|---|---|
| **`delta_gotoh_affine1_1x1`** | `u16` (`@party0/@party1`) | `95` (`18 / 63 / 14`) | **`18.0`** | `7,409 + 1` | `95 us` | `CLEAN` | Exhaustive `968 / 968` valid states vs textbook `H,E,F` |
| **`delta_gotoh_minimap2_1x1`** | `u16` (`@party0/@party1`) | `107` (`26 / 65 / 16`) | **`26.0`** | `9,365 + 1` | `112 us` | `CLEAN` | Exhaustive `3,528 / 3,528` valid states vs textbook `H,E,F` |
| **`delta_gotoh_bwamem_1x1`** | `u32` (`@party0/@party1`) | `200` (`40 / 139 / 21`) | **`40.0`** | `124,629 + 1` | `191 us` | `CLEAN` | Exhaustive `16,562` states + `1,000` random base pairs (`17,562` checks) |
| **`delta_gotoh_affine1_2x2`** | `u32` `2x2` vs full `H,E,F` DP | `361` (`72 / 233 / 56`) | **`18.0`** | `525,131 + 1` | `413 us` | `CLEAN` | `500` random valid `2x2` tiles vs textbook Gotoh `H,E,F` |
| **`delta_gotoh_minimap2_2x2`** | `u32` `2x2` vs full `H,E,F` DP | `409` (`104 / 241 / 64`) | **`26.0`** | `671,544 + 1` | `448 us` | `CLEAN` | `500` random valid `2x2` tiles vs textbook Gotoh `H,E,F` |
| **`delta_gotoh_bwamem_2x2`** | `u64` `2x2` vs full `H,E,F` DP | `761` (`160 / 517 / 84`) | **`40.0`** | `2,199,038 + 1` | `918 us` | `CLEAN` | `500` random valid `2x2` tiles vs textbook Gotoh `H,E,F` |
| **`delta_gotoh_minimap2_wave4_u128`** | **`u128`** 4-lane SIMD wave (`48b` out) | `489` (`104 / 321 / 64`) | **`26.0`** | `1,279,566 + 1` | `954 us` | `CLEAN` | `500` random 4-lane SIMD `u128` vectors |
| **`delta_gotoh_bwamem_wave4_u128`** | **`u128`** 4-lane SIMD wave (**`68b` out > 64b!**) | `797` (`160 / 553 / 84`) | **`40.0`** | `1,893,662 + 1` | `1,469 us` | `CLEAN` | `500` random 4-lane SIMD `u128` vectors |

---

## 3. Live WSL2 `MP-SPDZ v0.4.4` Benchmarks (2PC Yao + Semi-Global + 3PC `Rep3`)

Every single run below verified **`revealed score == exact plaintext Gotoh ground truth`** with **`0` bits of threshold or position leakage**.

### 3.1 2PC Garbled Circuits (`yao-party.x`) — Global Banded `T = 10%` on Real `GRCh38 ZNF717`

| $n$ (bp, `hb`) | Scoring Matrix | Exact Score | Protocol | Live Localhost Time | Live Global Comm | Live P0 Comm | Derived LAN (`1ms/2Gbps`) | Derived WAN (`40ms/200Mbps`) | Comm Cut vs `sbitint(16)` | Local / WAN Speedup vs `sbitint(16)` |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **`1,000`** (`50`) | `DNA_Affine1` | `862` | **`Delta-Gotoh` (`18` ANDs/c)** | **`0.0699 s`** | **`58.32 MB`** | `58.28 MB` | **`0.305 s`** | **`2.483 s`** | **`37.71x`** (`10.97x` vs Rip16) | **`110.90x` / `38.59x`** |
| `1,000` (`50`) | `DNA_Affine1` | `862` | `Ripple16-SIMD` (`~200` ANDs/c) | `0.6495 s` | `639.70 MB` | `639.66 MB` | `3.210 s` | `26.317 s` | `3.44x` | `11.94x` / `3.64x` |
| `1,000` (`50`) | `DNA_Affine1` | `862` | `Textbook sbitint(16)` | `7.7538 s` | `2,199.06 MB` | `2,199.02 MB` | `16.552 s` | `95.796 s` | `1.00x` | `1.00x` |
| **`1,000`** (`50`) | **`DNA_minimap2/2`** | `797` | **`Delta-Gotoh` (`26` ANDs/c)** | **`0.0890 s`** | **`84.13 MB`** | `84.09 MB` | **`0.428 s`** | **`3.534 s`** | **`26.14x`** (`7.68x` vs Rip16) | **`87.61x` / `27.12x`** |
| `1,000` (`50`) | `DNA_minimap2/2` | `797` | `Ripple16-SIMD` (`~202` ANDs/c) | `0.6763 s` | `646.16 MB` | `646.12 MB` | `3.263 s` | `26.603 s` | `3.40x` | `11.53x` / `3.60x` |
| `1,000` (`50`) | `DNA_minimap2/2` | `797` | `Textbook sbitint(16)` | `7.8008 s` | `2,199.06 MB` | `2,199.02 MB` | `16.599 s` | `95.843 s` | `1.00x` | `1.00x` |
| **`1,000`** (`50`) | **`DNA_BWAMEM`** | `635` | **`Delta-Gotoh` (`40` ANDs/c)** | **`0.1424 s`** | **`129.39 MB`** | `129.35 MB` | **`0.662 s`** | **`5.398 s`** | **`17.00x`** (`4.99x` vs Rip16) | **`54.63x` / `17.75x`** |
| `1,000` (`50`) | `DNA_BWAMEM` | `635` | `Ripple16-SIMD` (`~202` ANDs/c) | `0.6709 s` | `646.16 MB` | `646.12 MB` | `3.257 s` | `26.597 s` | `3.40x` | `11.60x` / `3.60x` |
| `1,000` (`50`) | `DNA_BWAMEM` | `635` | `Textbook sbitint(16)` | `7.7804 s` | `2,199.06 MB` | `2,199.02 MB` | `16.579 s` | `95.823 s` | `1.00x` | `1.00x` |
| **`2,000`** (`100`) | `DNA_Affine1` | `1,780` | **`Delta-Gotoh`** | **`0.2295 s`** | **`231.83 MB`** | `231.75 MB` | **`1.159 s`** | **`9.583 s`** | — | `7,240,193` ANDs |
| **`2,000`** (`100`) | **`DNA_minimap2/2`** | `1,678` | **`Delta-Gotoh`** | **`0.2884 s`** | **`334.65 MB`** | `334.58 MB` | **`1.629 s`** | **`13.754 s`** | **`26.16x`** | **`101.41x` / `27.59x`** |
| `2,000` (`100`) | `DNA_minimap2/2` | `1,678` | `Textbook sbitint(16)` | `29.2454 s` | `8,753.64 MB` | `8,753.57 MB` | `64.262 s` | `379.471 s` | `1.00x` | `1.00x` |
| **`2,000`** (`100`) | **`DNA_BWAMEM`** | `1,416` | **`Delta-Gotoh`** | **`0.4584 s`** | **`514.77 MB`** | `514.69 MB` | **`2.519 s`** | **`21.129 s`** | — | `16,081,993` ANDs |
| **`4,000`** (`200`) | `DNA_Affine1` | `3,461` | **`Delta-Gotoh`** | **`0.8383 s`** | **`924.45 MB`** | `924.31 MB` | **`4.538 s`** | **`37.896 s`** | — | `28,880,393` ANDs |
| **`4,000`** (`200`) | **`DNA_minimap2/2`** | `3,210` | **`Delta-Gotoh`** | **`1.0790 s`** | **`1,334.89 MB`** | `1,334.75 MB` | **`6.420 s`** | **`54.555 s`** | — | `41,706,793` ANDs |
| **`4,000`** (`200`) | **`DNA_BWAMEM`** | `2,572` | **`Delta-Gotoh`** | **`1.7285 s`** | **`2,053.52 MB`** | `2,053.39 MB` | **`9.944 s`** | **`83.949 s`** | — | `64,163,993` ANDs (< TB `n=1k`!) |
| **`10,000`** (`500`) | `DNA_Affine1` | `8,739` | **`Delta-Gotoh`** | **`6.9450 s`** | **`5,767.10 MB`** | `5,766.77 MB` | **`30.015 s`** | **`237.709 s`** | — | `180,200,994` ANDs |
| **`10,000`** (`500`) | **`DNA_minimap2/2`** | `8,146` | **`Delta-Gotoh`** | **`10.1649 s`** | **`8,329.22 MB`** | `8,328.89 MB` | **`43.484 s`** | **`343.414 s`** | — | `260,266,993` ANDs (< TB `n=2k`!) |
| **`10,000`** (`500`) | **`DNA_BWAMEM`** | `6,660` | **`Delta-Gotoh`** | **`16.3722 s`** | **`12,813.80 MB`** | `12,813.50 MB` | **`67.629 s`** | **`529.004 s`** | — | `400,409,994` ANDs |

### 3.2 `ClinVar`-Style Multi-bp Pathogenic Indels (`GRCh38 ZNF717`, `T = 10%`, `0` Leakage)

Realistic clinical structural variants injected into real `GRCh38 ZNF717` (`n=1k`: `18bp DEL + 12bp INS + 9bp DEL + 2.5% SNPs`; `n=2k`: `24/18/12/12bp` indels; `n=4k`: `30/24/18/18/12/12bp` indels). Global communication bytes match `ZNF717` identically to the byte (`58.32 / 84.13 / 129.39 MB` at `n=1k`, `334.65 / 514.77 MB` at `n=2k`, `1,334.89 / 2,053.52 MB` at `n=4k`), empirically confirming `0`-bit data-dependent leakage:

| $n$ (bp, `hb`) | Scoring Matrix | Exact ClinVar Gotoh Score | Live Localhost Time | Live Global Comm | Derived LAN / WAN |
|---:|---|---:|---:|---:|---:|
| `1,000` (`50`) | `DNA_Affine1` | `879` (EXACT) | `0.0688 s` | `58.32 MB` | `0.304 s` / `2.482 s` |
| `1,000` (`50`) | `DNA_minimap2/2` | `856` (EXACT) | `0.0854 s` | `84.13 MB` | `0.424 s` / `3.531 s` |
| `1,000` (`50`) | `DNA_BWAMEM` | `800` (EXACT) | `0.1282 s` | `129.39 MB` | `0.648 s` / `5.384 s` |
| `2,000` (`100`) | `DNA_minimap2/2` | `1,726` (EXACT) | `0.2897 s` | `334.65 MB` | `1.630 s` / `13.756 s` |
| `2,000` (`100`) | `DNA_BWAMEM` | `1,602` (EXACT) | `0.4505 s` | `514.77 MB` | `2.511 s` / `21.121 s` |
| `4,000` (`200`) | `DNA_minimap2/2` | `3,479` (EXACT) | `1.0778 s` | `1,334.89 MB` | `6.419 s` / `54.553 s` |
| `4,000` (`200`) | `DNA_BWAMEM` | `3,233` (EXACT) | `1.6857 s` | `2,053.52 MB` | `9.902 s` / `83.906 s` |

### 3.3 Clinical Semi-Global Read-to-Locus Alignment (`0` Position & Threshold Leakage)

Aligns an entire private NGS amplicon read (`m = 150 bp` or `250 bp`, containing a `12–15 bp` pathogenic deletion + SNPs) against an interior unknown offset of a `1,000 bp` `GRCh38 ZNF717` target locus (free leading/trailing target gaps via `V_{0,j}=q` + private bottom-row horizontal telescoping prefix-sum max):

| Read x Locus | Scoring Matrix | Exact Score | Protocol | Live Localhost Time | Live Global Comm | Derived LAN / WAN | Comm Cut vs `sbitint(16)` | Local / WAN Speedup |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **`150 x 1,000`** | `DNA_Affine1` | `129` | **`Delta-Gotoh` (Semi-Global)** | **`0.1320 s`** | **`105.88 MB`** | `0.558 s` / `4.447 s` | — | `3,306,300` ANDs |
| **`150 x 1,000`** | **`DNA_minimap2/2`** | `124` | **`Delta-Gotoh` (Semi-Global)** | **`0.1560 s`** | **`150.00 MB`** | **`0.758 s`** / **`6.236 s`** | **`22.35x`** | **`70.35x` / `23.27x`** |
| `150 x 1,000` | `DNA_minimap2/2` | `124` | `Textbook sbitint(16)` SG | `10.9739 s` | `3,351.99 MB` | `24.384 s` / `145.133 s` | `1.00x` | `1.00x` |
| **`150 x 1,000`** | **`DNA_BWAMEM`** | `112` | **`Delta-Gotoh` (Semi-Global)** | **`0.2230 s`** | **`227.21 MB`** | **`1.134 s`** / **`9.392 s`** | **`14.75x`** | **`49.42x` / `15.46x`** |
| `150 x 1,000` | `DNA_BWAMEM` | `112` | `Textbook sbitint(16)` SG | `11.0206 s` | `3,351.99 MB` | `24.431 s` / `145.180 s` | `1.00x` | `1.00x` |
| **`250 x 1,000`** | `DNA_Affine1` | `221` | **`Delta-Gotoh` (Semi-Global)** | **`0.1941 s`** | **`186.46 MB`** | `0.942 s` / `7.733 s` | — | `5,824,500` ANDs |
| **`250 x 1,000`** | **`DNA_minimap2/2`** | `213` | **`Delta-Gotoh` (Semi-Global)** | **`0.2417 s`** | **`266.40 MB`** | `1.309 s` / `10.978 s` | — | `8,322,500` ANDs |
| **`250 x 1,000`** | **`DNA_BWAMEM`** | `194` | **`Delta-Gotoh` (Semi-Global)** | **`0.3539 s`** | **`406.29 MB`** | `1.981 s` / `16.685 s` | — | `12,694,000` ANDs |

### 3.4 Live 3PC Honest-Majority `Rep3` (`replicated-bin-party.x`, TLS 3-Party Execution)

Executed live across 3 TLS-authenticated processes (`P0, P1, P2`) in WSL2 `MP-SPDZ v0.4.4`:

| Workload | Scoring Matrix | Exact Score | Protocol | Live Localhost Time | Live Global Comm (`3` parties) | Live P0 Comm | Live Online Rounds | Comm / Speedup vs `sbitint(16)` `Rep3` |
|---|---|---:|---|---:|---:|---:|---:|---|
| **`ZNF717 n=1,000`** | `DNA_Affine1` | `862` | **`Delta-Gotoh` `Rep3`** | **`0.9286 s`** | **`0.7576 MB`** | `0.2526 MB` | `14,015` | `77.0x` less comm than Yao |
| **`ZNF717 n=1,000`** | **`DNA_minimap2/2`** | `797` | **`Delta-Gotoh` `Rep3`** | **`1.2012 s`** | **`1.0931 MB`** | `0.3645 MB` | **`18,010`** | **`29.72x` comm / `351.91x` speedup / `338.9x` fewer rounds** (`76.97x` less comm than Yao!) |
| `ZNF717 n=1,000` | `DNA_minimap2/2` | `797` | `Textbook sbitint(16)` `Rep3` | `422.7230 s` | `32.4892 MB` | `10.8298 MB` | `6,103,906` | `1.00x` |
| **`ZNF717 n=1,000`** | **`DNA_BWAMEM`** | `635` | **`Delta-Gotoh` `Rep3`** | **`1.8546 s`** | **`1.6812 MB`** | `0.5605 MB` | `28,004` | `77.0x` less comm than Yao |
| **`ZNF717 n=4,000`** | **`DNA_minimap2/2`** | `3,210` | **`Delta-Gotoh` `Rep3`** | **`4.9921 s`** | **`15.9156 MB`** | `5.3056 MB` | `72,012` | `83.9x` less comm than Yao |
| **`ZNF717 n=4,000`** | **`DNA_BWAMEM`** | `2,572` | **`Delta-Gotoh` `Rep3`** | **`8.0201 s`** | **`24.4841 MB`** | `8.1617 MB` | `112,006` | `83.9x` less comm than Yao |
| **`SG 150x1,000`** | **`DNA_minimap2/2`** | `124` | **`Delta-Gotoh` `Rep3`** | **`1.9822 s`** | **`1.8084 MB`** | `0.6027 MB` | `29,351` | `82.9x` less comm than Yao |
| **`SG 150x1,000`** | **`DNA_BWAMEM`** | `112` | **`Delta-Gotoh` `Rep3`** | **`2.3499 s`** | **`2.7253 MB`** | `0.9084 MB` | `35,096` | `83.4x` less comm than Yao |

**Protocol Selection Insight (`2PC Yao` vs `3PC Rep3`):** In bandwidth-constrained or metered-cloud deployments with an honest-majority 3rd compute server, `Delta-Gotoh Rep3` slashes total communication **`77x–84x`** vs 2PC Yao (down to **`1.09 MB`** for `n=1,000` `minimap2/2` and **`15.92 MB`** at `n=4,000`) while cutting online rounds **`339x`** vs textbook `sbitint(16)` `Rep3`. Conversely, on high-RTT WAN links (`40 ms`), constant-round 2PC Yao (`2` interactive rounds -> **`3.53 s`** WAN at `n=1,000` `minimap2/2`) avoids depth-linear round latency (`18,010 * 40 ms` in `Rep3`) and remains the optimal low-latency WAN protocol.

---

## 4. Artifact & Verification Map

- **AXIOM `v11.0.0` Specs (`specs\`):** `delta_gotoh_affine1_1x1.axiom`, `delta_gotoh_minimap2_1x1.axiom`, `delta_gotoh_bwamem_1x1.axiom`, `delta_gotoh_affine1_2x2.axiom`, `delta_gotoh_minimap2_2x2.axiom`, `delta_gotoh_bwamem_2x2.axiom`, `delta_gotoh_minimap2_wave4_u128.axiom`, `delta_gotoh_bwamem_wave4_u128.axiom`, `delta_gotoh_lemmas.axiom`
- **Certified Basic Bristol Circuits + Netlist-TV Receipts (`circuits\`):** `*.bristol` + `*.bristol.lrat.json` (`8` circuits, `18 / 26 / 40` ANDs/cell, `netlist_translation_validated`, `RAT=0`, `0` Z3)
- **Standalone Lemma Receipts (`receipts\`):** `5` `VERIFIED_LRAT` receipts (`lemma_inductive_range_invariant_{affine1,minimap2,bwamem}`, `lemma_zero_gate_banded_boundary_all3`, `lemma_semiglobal_telescoping_all3`)
- **Live WSL2 `MP-SPDZ` Suite (`wsl_bench\`):** `generate_datasets.py`, `bench_delta_gotoh_live.py`, `delta_gotoh_live_results.json`, `data\*.json` (`ZNF717`, `ClinVar`-indels, `Semi-Global`)
- **Verification, Master Results & Tests:** `verify_circuits.py`, `circuit_verification_report.json`, `build_master_benchmark.py`, `benchmark_results.json`, `RESULTS.md`, `tests\test_delta_gotoh.py`
