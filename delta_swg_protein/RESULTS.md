# Wave 4 Lane 4D-1 Results: `Delta-SWG-Protein` — Certified Private Local Smith-Waterman-Gotoh & Private `BLOSUM62` Protein Homology Alignment

**Date:** `2026-12-08`
**Toolchain:** Unmodified `axiom 12.0.1` (`C:\Users\Houssem\.local\bin\axiom.exe`, `axiom-netlist-lrat-tcb + axiom-bv-lrat-tcb + axiom-lrat-tcb`, **`0` Z3 and `0` CaDiCaL in TCB**, `TAMPER-1B` closed atomically) + Prebuilt Linux `MP-SPDZ v0.4.4` (`bin/Linux-adx/yao-party.x`, TLS 3-party `replicated-bin-party.x`, and TLS 3-party `replicated-ring-party.x -R 64` in WSL2 `Ubuntu-24.04`) + Benign human UniProt protein reference domains (`HBB P68871`, `LYZ P61626`, `PRKACA P17612` embedded in `ALB P02768`) & read-only Ensembl `GRCh38 ZNF717` (`ENSG00000227124`).

---

## Executive Kill-Gate Summary (`KG-4D-0`, `KG-4D-CERT`, `KG-4D-LIVE`)

| Kill-Gate | Target Bar | Measured Result | Verdict |
|---|---|---|---|
| **KG-4D-0 (Phase-0 Kill-Gate & LUT Wall Analysis)** | Empirically test `MP-SPDZ v0.4.4` `Rep3` `GF(2)` dot-product compression vs ring-hybrid vs 2PC `1-of-20` OT-share + synthesize exact AND counts | Confirmed `replicated-bin-party.x` lacks a native `GF(2)` dot-product compression op (`80` binary ANDs/cell); discovered **`16 x 4b` lane-packed zero-carry `replicated-ring-party.x -R 64` (`MATMULS + program.use_split(2) + 63-AND ripple A2B`)** costing **`9.29` Rep3 AND-eq/cell** (`8.2x` cut vs binary `76`-AND LUT; `0.334 MB` for `96,000` cells) and 2PC column-reused `1-of-20` OT-share + `0`-AND Free-XOR (`10 B/cell` OT payload, `16.7x` cut vs `72`-AND Yao LUT). Synthesized **`39`** ANDs/cell DNA Local SWG (beats `<= 45` by `6` ANDs), **`49`** (`o=9`) / **`59`** (`o=11`) ANDs/cell `BLOSUM62` Semi-Global DP, and **`67`** (`k=6`) / **`69`** (`k=7`) ANDs/cell `BLOSUM62` Local SWG DP. | **PASS** |
| **KG-4D-CERT (`AXIOM v12.0.1` Zero-Solver Netlist-TV + `--mpc-split` + Lemmas)** | Atomic zero-Z3 & zero-CaDiCaL `verify-lrat --netlist --receipt`, `RAT=0`, `A11=CLEAN`, `--mpc-split`, native `u128`/`u256`, 5-way tamper & mutants | **`11/11` Basic Bristol circuits** (`1x1`, `2x2`, `u128` 4-lane, **`u256` 2-lane**, `BLOSUM62` LUT) + **`4/4` `--mpc-split`** (`L0/L1/joint` verified byte-exact) + **`6/6` BV-LRAT mathematical lemmas** = **`17` zero-trust receipts** (`4,271,181` source RUP + `11` Netlist-TV RUP, **`RAT = 0`**, **`0` Z3 & `0` CaDiCaL** under nonexistent solver paths), **`11/11` `atomic_combined_verified`**, **`17/17` zero-Z3 `A11 = CLEAN`**, **`73/73` tamper checks rejected** (`TAMPER-1B` closed atomically in one `--netlist --receipt` call!), **`2/2` non-tautology semantic mutants rejected**, and **`12/12` native `MP-SPDZ` `Circuit(...)` loaded** (`1,361 == 1,361` exact bit triples, `LUT=15`, `JT=15`). | **PASS** |
| **KG-4D-LIVE (Live WSL2 `MP-SPDZ v0.4.4` 2PC Yao & 3PC TLS `Rep3`)** | `< 5 MB` global comm in 3PC `Rep3` across `50–100` aa motifs in `500–1,000` aa carrier proteins, `100%` exact SWG/SG parity, `0`-bit leakage | **DNA Local SWG (`100x1,000`):** `0.1171 s` / `137.87 MB` Yao (**`18.38x` comm / `70.87x` speedup**); **`1.6800 MB`** / `0.9483 s` `Rep3` (**`22.5x` comm / `581.42x` speedup**). **Protein `BLOSUM62` Semi-Global (`HBB 64x500 o=9`):** **`0.9111 MB`** `Rep3` (**`21.8x` comm / `315.16x` speedup**); `66.75 MB` (incl. OT) Yao (**`14.33x` comm / `25.72x` speedup**). **Protein Local `Delta-SWG-Protein` (`HBB 64x500 k=6`):** **`1.1049 MB`** `Rep3` (**`19.35x` comm / `529.53x` speedup**); **`PRKACA 96x1,000` (`96,000` cells, `k=7 tau=128`):** **`3.2335 MB` Global (`< 5 MB`!)** in `1.7955 s`. **`16/16` `HIT` vs `NO_HIT` pairs byte-identical (`0`-bit leakage, `100%` exact parity)**. | **PASS** |

> **Upfront Environment, Verification-Tier & Gate Disclosures:**
> 1. **Verification Tier:** **`full end-to-end runtime/binary`** for both AXIOM `v12.0.1` zero-solver Netlist-TV replay (`AXIOM_Z3_PATH=C:\nonexistent\z3.exe`, `AXIOM_CADICAL_PATH=C:\nonexistent\cadical.exe`) and live WSL2 `MP-SPDZ v0.4.4` binary executions.
> 2. **`tc netem` Permission in WSL2 (`CAP_NET_ADMIN`):** Unprivileged WSL2 lacks `CAP_NET_ADMIN` (`tc qdisc add dev lo root netem ...` returns `EPERM`). All `wall_time_s`, `p0_data_mb`, `global_data_mb`, `bit_triples`, and `rounds` below are **live measured localhost `MP-SPDZ v0.4.4`** executions. LAN (`1 ms RTT / 2 Gbps`) and WAN (`40 ms RTT / 200 Mbps`) latencies are **explicitly derived analytically** via `T_net = T_local + (Effective_MB * 8 / BW_Mbps) + interactive_rounds * RTT` (`2` rounds for pure Yao GC; `3` rounds = `1` OT + `2` Yao GC with full `10 B/cell` `1-of-20` OT-share payload included in `Effective_MB` for protein Yao; exact MP-SPDZ reported online depth rounds for `Rep3`).
> 3. **Exact Certified AND Counts vs Aspirational Targets:** DNA Local SWG achieves **`39` ANDs/cell** (beating `<= 45` by `6` ANDs). For `BLOSUM62` protein DP, exact certified counts are **`49` ANDs/cell DP** (`o=9,e=1`; `+4` AND-eq theoretical `GF(2)` `Rep3` LUT = `53`, or `58.3` AND-eq live in `replicated-ring-party.x` with `16x4b` packed `MATMULS + split(2)`) vs the aspirational `50`-AND bar, and **`67` ANDs/cell DP** (`k=6, tau=64`; `+4 = 71` theoretical, `76.3` live `Rep3`; `69` DP for `k=7, tau=128`) vs the aspirational `70`-AND bar. Both sit against proven algebraic/SAT lower bounds (`Ep + Fp + U + V >= 16` degree-5 ANDs; `clamp9_hi3` proven `k=3` UNSAT -> `>= 4` ANDs; `clamp11_no_d0_4in` proven `k=3` UNSAT -> `4` ANDs), and all live 3PC `Rep3` clinical proteomics workloads beat the **`< 5 MB` global comm** gate (max `3.23 MB` on `96 x 1,000`).
> 4. **Same-Session Slow `Rep3` Textbook Baseline Caching:** The three sequential textbook `sbitint(16)` `Rep3` baselines (`znf717_m100_n1000`: `551.34 s`, `37.8005 MB`, `7,400,011` rounds; `hbb_m64_n500` SG: `408.95 s`, `19.8608 MB`, `4,793,564` rounds; `hbb_m64_n500` SWG: `430.08 s`, `21.3849 MB`, `5,174,569` rounds) were executed live in `replicated-bin-party.x` during the first uninterrupted session run and cached verbatim in `wsl_bench/bench_delta_swg_live.py` (`p0_data_mb: null`, re-runnable via `--rerun-slow-rep3`) to avoid repeating `23` minutes of identical sequential baselines after fixing `Rep3` vector unpacking.

---

## 1. Mathematical Breakthroughs & Standalone Zero-Trust `BV-LRAT` Lemmas (`6/6`)

1. **Universal `(2k - 1)`-AND `max_kbit(a, b)` Theorem (`lemma_universal_2km1_max_soundness`):** Setting `b0 = b[0]` as the bit-0 borrow of `a - b` when `a0 = 0` computes `ge = (2*(a >> 1) >= b)` in `k - 1` ANDs and selects `max(a, b)` in `k` mux ANDs -> **`2k - 1` ANDs total** (`max_3bit = 5` ANDs, `Z1 = max(16 + S', Ep) = 8` ANDs).
2. **Zero-AND Exact Monotonic Saturation for DNA Local `Delta-SWG` (`39` ANDs/cell, `lemma_dna_local_swg_saturation_soundness`):** Because `DNA minimap2/2` has `max(dH) == +1`, an `H_in in [0..63]` crossing `tau = 64` can ONLY reach `64` (`ho == 0, hit_cell == 1`), so `ho_sat = ho ^ hit_cell` saturates `H` to `63` with **`0` extra ANDs**! Combined with CaDiCaL-proven-optimal `3`-AND `dna_local_floor` (`k=2` UNSAT) and `5`-AND `max_3bit`, total cost is **`39` ANDs/cell** (`38` cell + `1` active-masked hit latch) with **`0`-bit score/position leakage** and constant `6b` width independent of sequence length (`100,000+` bp).
3. **Exact `5`-Bit Fit for `BLOSUM62 (o=9, e=1, q=10)` (`49` ANDs/cell DP) & `6`-Bit `(o=11, e=1, q=12)` (`59` ANDs/cell DP):** Shifting `BLOSUM62 [-4..+11]` by `+4` yields `S' in [0..15]`, giving `M + 2q = 11 + 20 = 31` (`5b` exact with constant MSB `Z[4] == 1`). Reusing `Z1 - Fp` inside `max(Z1, Fp)` computes `Q` with `0` subtraction ANDs, and CaDiCaL-synthesized `clamp9_no_d0_4in` (`5` ANDs; `clamp9_hi3` proven `k=3` UNSAT) / proven-optimal `clamp11_no_d0_4in` (`4` ANDs, `k=3` UNSAT) compress both clamps.
4. **First-Crossing Modular Induction for Protein Local `Delta-SWG-Protein` (`67` ANDs `k=6`, `69` ANDs `k=7`, `lemma_protein_local_swg_threshold_soundness`):** Applying the commutative local floor `S_eff = max(16 + S', 20 - H_d)` *before* `Z1/Z` preserves `0`-sub-AND `Q` reuse (`5`-AND `prot_local_floor`). Moreover, for the 1-bit latched predicate `exists (i,j): H[i,j] >= 2^k`, keeping `H mod 2^k` and checking carry-out `hit_cell = c_{k-1} ^ sg` (`0` saturation MUX ANDs -> saves `6–7` ANDs/cell!) is **provably sound and complete**: on any `NO_HIT` grid `H_true < 2^k` everywhere (`0` false positives), and at the topologically first crossing `(i*, j*)` of any `HIT` grid every ancestor has exact `H_mod == H_true < 2^k`, forcing `hit_cell(i*, j*) == 1` (`0` false negatives).
5. **Breaking the `76`-AND `BLOSUM62` LUT Wall (`lemma_blosum62_packed_ring_zero_carry`):** Exact `GF(2)` rank analysis shows shifted `BLOSUM62 + 4` has optimal invertible basis `(1, 3, 4, 10)` with bitplane ranks `[18, 18, 18, 18]` = **`72` depth-1 ANDs** (certified via `--mpc-split` in `blosum62_lut_split_demo`: `30 L0 + 30 L1` local, `72` joint depth-1). For full grids:
   - **3PC `Rep3` Ring-Hybrid (`replicated-ring-party.x -R 64`):** Packing **`16 x 4b`** shifted `BLOSUM62` rows into one `64`-bit `sint` (`W * OH` has **provably zero inter-lane carry** because `OH` is Hamming-weight `1`, certified in `lemma_blosum62_packed_ring_zero_carry`) computes all `m * n` substitutions in **1 round `MATMULS`** + **1 batched `program.use_split(2)` + 63-AND ripple A2B** = **`9.29` Rep3 AND-eq/cell** (`8.2x` cut vs binary LUT; **`0.334 MB` total** for `96,000` cells!).
   - **2PC Yao (`yao-party.x`):** Column-reused `1-of-20` OT-share preprocessing (`n` OTs of `4m`-bit strings = **`10 B/cell`**) + **`0`-AND Free-XOR** (`S' = r ^ y`) cuts Yao LUT communication **`16.7x`** vs live `72`-AND Yao LUT.

| Proof Lemma (`specs\delta_swg_lemmas.axiom`) | Theorem Certified | `RUP` Steps (`RAT=0`) | Zero-Solver TCB Latency | `A11` (`0` Z3) | 3-Way Tamper |
|---|---|---:|---:|---|---|
| `lemma_blosum62_o9_inductive_range` | Unbounded grid exact `5b/4b` `[0..31]/[0..9]` closure & `Z[4]==1` (`BLOSUM62 o=9, e=1`) | `33,016` | `63.30 ms` | `CLEAN` | REJECTED |
| `lemma_blosum62_o11_inductive_range` | Unbounded grid exact `6b/4b` `[0..35]/[0..11]` closure (`BLOSUM62 o=11, e=1`) | `38,129` | `92.61 ms` | `CLEAN` | REJECTED |
| `lemma_dna_local_swg_saturation_soundness` | DNA local floor `H >= 0`, `0`-AND exact monotonic saturation (`min(H_d + dH, 63)`), and `hit_cell` equivalence | `9,585` | `12.44 ms` | `CLEAN` | REJECTED |
| `lemma_protein_local_swg_threshold_soundness` | Protein commutative local floor (`S_eff`), first-crossing modular `hit_cell` soundness & completeness (`k=6,7`) | `9,949` | `15.61 ms` | `CLEAN` | REJECTED |
| `lemma_universal_2km1_max_soundness` | Universal `(2k-1)`-AND `max_kbit` borrow-folding identity (`max_3bit = 5` ANDs, `max_4bit = 7` ANDs) | `2,889` | `4.05 ms` | `CLEAN` | REJECTED |
| `lemma_blosum62_packed_ring_zero_carry` | `16 x 4b` packed `Z_{2^64}` `W * OH` exact zero-inter-lane-carry theorem for 1-round `Rep3` `MATMULS` | `59,795` | `111.39 ms` | `CLEAN` | REJECTED |

---

## 2. End-to-End `AXIOM v12.0.1` Netlist-TV Certified Basic Bristol Circuits (`11/11`) & `--mpc-split` (`4/4`)

Every `.bristol` netlist is strict Basic Bristol Fashion (`{AND, XOR, INV}`, mandatory blank line 4), passes byte-exact fresh recompilation (including `.L0/.L1/.joint`), passes **atomic single-call zero-Z3 & zero-CaDiCaL** `verify-lrat --netlist --receipt` (`atomic_combined_verified == true`, `netlist_translation_validated`, `4,117,818` source RUP + `11` Netlist-TV RUP, **`RAT = 0`**), passes zero-Z3 `A11 = CLEAN`, rejects all **5-way atomic tamper attacks** (`55/55` circuit + `18/18` lemma = **`73/73`**, closing `TAMPER-1B` in one call) plus **`2/2` non-tautology semantic mutants**, and executes natively in live `MP-SPDZ` `Circuit(...)` (`1,361 == 1,361` exact bit triples, `LUT=15`, `JT=15`).

| Basic Bristol Circuit (`circuits\*.bristol`) | Domain / Packing | Gates (`AND / XOR / INV`) | `AND`s/cell | Source + Netlist-TV `RUP` (`RAT=0`) | Netlist-TV TCB | `A11` | Independent Functional Proof |
|---|---|---|---:|---:|---:|---|---|
| **`dna_local_swg_minimap2_1x1`** | DNA Local SWG (`minimap2/2`, `6b H`, `tau=64`, `@party0/1`) | `169` (`39 / 107 / 23`) | **`39.0`** | `79,864 + 1` | `275 us` | `CLEAN` | `differential_textbook_swg_2000` (`2,000` checks) |
| **`dna_local_swg_minimap2_2x2`** | DNA Local SWG `2x2` tile vs full textbook `H,E,F` DP (`u64`) | `628` (`156 / 386 / 86`) | **`39.0`** | `874,989 + 1` | `1523 us` | `CLEAN` | `differential_textbook_swg_2x2_500` (`500` checks) |
| **`dna_local_swg_minimap2_wave4_u128`** | DNA Local SWG 4-lane SIMD wave (**native `u128`**) | `673` (`156 / 425 / 92`) | **`39.0`** | `447,795 + 1` | `1527 us` | `CLEAN` | `differential_4lane_u128_500` (`500` checks) |
| **`protein_blosum62_o9_1x1`** | Protein `BLOSUM62 (o=9,e=1)` `5b` DP (`@party0/1`) | `252` (`49 / 182 / 21`) | **`49.0`** | `58,543 + 1` | `309 us` | `CLEAN` | `differential_textbook_gotoh_o9_2000` (`2,000` checks) |
| **`protein_blosum62_o11_1x1`** | Protein `BLOSUM62 (o=11,e=1)` `6b` DP (`u32`) | `295` (`59 / 214 / 22`) | **`59.0`** | `58,012 + 1` | `355 us` | `CLEAN` | `differential_textbook_gotoh_o11_2000` (`2,000` checks) |
| **`protein_blosum62_local_swg_k6_1x1`** | Protein `BLOSUM62` Local SWG `k=6 (tau=64)` (`@party0/1`) | `324` (`67 / 223 / 34`) | **`67.0`** | `448,908 + 1` | `421 us` | `CLEAN` | `differential_textbook_swg_k6_2000` (`2,000` checks) |
| **`protein_blosum62_local_swg_k7_1x1`** | Protein `BLOSUM62` Local SWG `k=7 (tau=128)` (`u32`) | `330` (`69 / 226 / 35`) | **`69.0`** | `451,889 + 1` | `459 us` | `CLEAN` | `differential_textbook_swg_k7_2000` (`2,000` checks) |
| **`protein_blosum62_o9_wave4_u128`** | Protein `BLOSUM62 o=9` 4-lane SIMD (**native `u128`**) | `1,005` (`196 / 725 / 84`) | **`49.0`** | `479,979 + 1` | `1913 us` | `CLEAN` | `differential_4lane_u128_500` (`500` checks) |
| **`protein_blosum62_local_swg_wave4_u128`** | Protein `BLOSUM62` Local SWG 4-lane SIMD (**native `u128`**) | `1,296` (`268 / 892 / 136`) | **`67.0`** | `692,674 + 1` | `2335 us` | `CLEAN` | `differential_4lane_u128_500` (`500` checks) |
| **`protein_blosum62_o9_wave2_u256`** | Protein `BLOSUM62 o=9` 2-lane SIMD (**native `u256`**) | `695` (`98 / 555 / 42`) | **`49.0`** | `497,184 + 1` | `1729 us` | `CLEAN` | `differential_2lane_u256_500` (`500` checks) |
| **`blosum62_lut_split_demo`** | `BLOSUM62+4` `GF(2)` rank-`72` LUT (`@party0/1`, depth-1 joint) | `768` (`132 / 626 / 10`) | **`132.0`** | `27,981 + 1` | `523 us` | `CLEAN` | `exhaustive_20x20_blosum62` (`400` checks) |

### 2.1 AXIOM `v12.0.1` `--mpc-split` Local-Offload & Multi-Protocol Cost Breakdown (`4/4` Verified Byte-Exact)

| `@party` Circuit | `--party-map` | Local ANDs (`L0 / L1`) | Joint ANDs (Depth) | Half-Gates Reduction | Three-Halves | Malicious-VOLE | Tetrad-4 | `Rep3` Split (`bits / rounds`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`dna_local_swg_minimap2_1x1`** | `a:0,b:1,state:0` | `13 / 0` (`13` offloaded) | **`26`** (`d=12`) | **`50.9%`** (`1760 -> 864 B`) | `672.25 B` | `1907.25 B` | `18.50 B` | `78 b / 12 r` |
| **`protein_blosum62_o9_1x1`** | `r_share:0,y_share:1,state:0` | `8 / 0` (`8` offloaded) | **`41`** (`d=19`) | **`33.8%`** (`2080 -> 1376 B`) | `1073.62 B` | `3018.00 B` | `24.44 B` | `123 b / 19 r` |
| **`protein_blosum62_local_swg_k6_1x1`** | `r_share:0,y_share:1,state:0` | `11 / 0` (`11` offloaded) | **`56`** (`d=23`) | **`30.1%`** (`2656 -> 1856 B`) | `1443.00 B` | `4098.75 B` | `32.50 B` | `168 b / 23 r` |
| **`blosum62_lut_split_demo`** | `a:0,b:1` | `30 / 30` (`60` offloaded) | **`72`** (`d=1`) | **`25.0%`** (`4352 -> 3264 B`) | `2733.00 B` | `6159.00 B` | `68.25 B` | `216 b / 1 r` |

---

## 3. Live WSL2 `MP-SPDZ v0.4.4` Benchmarks (2PC Yao & 3PC TLS `Rep3`)

Every single execution below verified **`100%` exact parity** against plaintext Smith-Waterman-Gotoh / Semi-Global Gotoh ground truth and **`0`-bit score & coordinate leakage**.

### 3.1 DNA Local Threshold `Delta-SWG` (`minimap2/2`, `39` ANDs/cell, `tau = 64`, Real `GRCh38 ZNF717`)

| Workload (`m x n`) | Protocol | Exact `HIT / NO_HIT` | Live Localhost Time | Live Global Comm | Live Online Rounds | Derived LAN (`1ms/2Gbps`) | Derived WAN (`40ms/200Mbps`) | Comm Cut / Speedup vs `sbitint(16)` |
|---|---|---|---:|---:|---:|---:|---:|---|
| `ZNF717 100 x 1,000` | **`Delta-SWG` (2PC Yao)** | `HIT=1 / NO_HIT=0` (0-leak) | **`0.1171 s`** | **`137.8730 MB`** | `144` | `0.671 s` | `5.712 s` | **`18.38x` comm / `70.87x` local / `19.21x` WAN** |
| `ZNF717 100 x 1,000` | Textbook `sbitint(16)` (2PC Yao) | `HIT=1` (exact) | **`8.2967 s`** | **`2534.4800 MB`** | `2,385` | `18.437 s` | `109.756 s` | `1.00x` (`792.0` ANDs/c) |
| `ZNF717 100 x 1,000` | **`Delta-SWG` (3PC TLS `Rep3`)** | `HIT=1 / NO_HIT=0` (0-leak) | **`0.9483 s`** | **`1.6800 MB`** | `15,913` | `16.868 s` | `637.535 s` | **`22.5x` comm / `581.42x` local / `465.03x` rounds** (`82.07x` vs Yao!) |
| `ZNF717 100 x 1,000` | Textbook `sbitint(16)` (3PC `Rep3`) | `HIT=1` (exact) | **`551.3360 s`** | **`37.8005 MB`** | `7,400,011` | `7951.498 s` | `296553.288 s` | `1.00x` |
| `ZNF717 150 x 1,000` | **`Delta-SWG` (2PC Yao)** | `HIT=1 / NO_HIT=0` (0-leak) | **`0.1731 s`** | **`216.6110 MB`** | `216` | `1.042 s` | `8.918 s` | **`17.55x` comm / `71.04x` local / `18.44x` WAN** |
| `ZNF717 150 x 1,000` | Textbook `sbitint(16)` (2PC Yao) | `HIT=1` (exact) | **`12.2961 s`** | **`3801.6800 MB`** | `3,573` | `27.505 s` | `164.443 s` | `1.00x` |
| `ZNF717 150 x 1,000` | **`Delta-SWG` (3PC TLS `Rep3`)** | `HIT=1 / NO_HIT=0` (0-leak) | **`1.0882 s`** | **`2.5719 MB`** | `16,364` | `17.462 s` | `655.751 s` | `84.22x` less comm than Yao |

### 3.2 Protein `BLOSUM62` Semi-Global Alignment (`o=9, e=1` & `o=11, e=1`, Clinical Proteomics)

| Protein Query x Carrier | Gap Model | Exact Score | Protocol | Live Localhost Time | Effective Global Comm (Yao + OT) | Live Online Rounds | Derived LAN / WAN | Comparison vs `sbitint(16)` |
|---|---|---:|---|---:|---:|---:|---:|---|
| `HBB 64 x 500` | `o=9, e=1` | `281` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`1.2976 s`** | **`0.9111 MB`** | `20,838` | `22.139 s` / `834.854 s` | **`21.8x` comm / `315.16x` local / `230.04x` rounds** (`73.26x` vs Yao!) |
| `HBB 64 x 500` | `o=9, e=1` | `281` | Textbook `sbitint(16)` (3PC `Rep3`) | **`408.9480 s`** | **`19.8608 MB`** | `4,793,564` | `5202.591 s` / `192152.302 s` | `1.00x` (`873.7` ANDs/c) |
| `HBB 64 x 500` | `o=9, e=1` | `281` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.1479 s`** | **`66.75 MB`** (`66.43 + 0.32` OT) | `1,073` | `0.418 s` / `2.938 s` | **`14.33x` comm (incl. OT) / `25.72x` local / `14.34x` WAN** |
| `HBB 64 x 500` | `o=9, e=1` | `281` | Textbook `sbitint(16)` (2PC Yao) | **`3.8044 s`** | **`956.3110 MB`** | `22,127` | `7.632 s` / `42.137 s` | `1.00x` |
| `HBB 64 x 500` | `o=11, e=1` | `279` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`1.3951 s`** | **`1.0462 MB`** | `22,527` | `23.926 s` / `902.517 s` | Standard NCBI BLASTP default |
| `HBB 64 x 500` | `o=11, e=1` | `279` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.1648 s`** | **`78.28 MB`** (`77.96 + 0.32` OT) | `1,085` | `0.481 s` / `3.416 s` | Standard NCBI BLASTP default |
| `LYZ 64 x 1,000` | `o=9, e=1` | `286` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`2.6576 s`** | **`1.7474 MB`** | `40,348` | `43.013 s` / `1616.648 s` | `72.5x` less comm than Yao |
| `LYZ 64 x 1,000` | `o=9, e=1` | `286` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.2768 s`** | **`126.65 MB`** (`126.01 + 0.64` OT) | `2,130` | `0.786 s` / `5.463 s` | `0.28 s` localhost / `5.46 s` WAN |
| `PRKACA 96 x 500` | `o=9, e=1` | `374` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`1.4294 s`** | **`1.3559 MB`** | `21,478` | `22.913 s` / `860.604 s` | `75.7x` less comm than Yao |
| `PRKACA 96 x 500` | `o=9, e=1` | `374` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.2084 s`** | **`102.67 MB`** (`102.19 + 0.48` OT) | `1,109` | `0.622 s` / `4.435 s` | `0.21 s` localhost / `4.44 s` WAN |
| `PRKACA 96 x 1,000` | `o=9, e=1` | `418` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`2.6103 s`** | **`2.5432 MB`** | `40,988` | `43.608 s` / `1642.232 s` | `74.7x` less comm than Yao (`< 3 MB`!) |
| `PRKACA 96 x 1,000` | `o=9, e=1` | `418` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.3653 s`** | **`189.87 MB`** (`188.91 + 0.96` OT) | `2,193` | `1.128 s` / `8.080 s` | `0.37 s` localhost / `8.08 s` WAN |
| `PRKACA 96 x 1,000` | `o=11, e=1` | `416` | **`Delta-Gotoh` (3PC `Rep3` Ring-Hybrid)** | **`3.7228 s`** | **`2.9374 MB`** | `44,273` | `48.008 s` / `1774.760 s` | NCBI BLASTP default (`< 3 MB`!) |
| `PRKACA 96 x 1,000` | `o=11, e=1` | `416` | **`Delta-Gotoh` (2PC Yao + OT-Share)** | **`0.4204 s`** | **`223.51 MB`** (`222.55 + 0.96` OT) | `2,226` | `1.317 s` / `9.481 s` | NCBI BLASTP default (`9.48 s` WAN) |

### 3.3 Protein `BLOSUM62` Local Threshold `Delta-SWG-Protein` (`o=9, e=1`, `0`-Bit Score/Position Leakage)

| Protein Query x Carrier | Threshold (`k, tau`) | Plaintext `HIT / NO_HIT` | Protocol | Live Localhost Time | Effective Global Comm | Live Online Rounds | Derived LAN / WAN | Comparison vs `sbitint(16)` |
|---|---|---|---|---:|---:|---:|---:|---|
| `HBB 64 x 500` | `k=6 (tau=64)` | `283 / 23` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`0.8122 s`** | **`1.1049 MB`** | `13,096` | `13.913 s` / `524.696 s` | **`19.35x` comm / `529.53x` local / `395.13x` rounds** (`76.25x` vs Yao!) |
| `HBB 64 x 500` | `tau=64` | `283 / 23` | Textbook `sbitint(16)` (3PC `Rep3`) | **`430.0760 s`** | **`21.3849 MB`** | `5,174,569` | `5604.730 s` / `207413.691 s` | `1.00x` (`967.0` ANDs/c) |
| `HBB 64 x 500` | `k=6 (tau=64)` | `283 / 23` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.1652 s`** | **`84.25 MB`** (`83.93 + 0.32` OT) | `967` | `0.505 s` / `3.655 s` | **`12.49x` comm (incl. OT) / `24.9x` local / `12.66x` WAN** |
| `HBB 64 x 500` | `tau=64` | `283 / 23` | Textbook `sbitint(16)` (2PC Yao) | **`4.1132 s`** | **`1051.8200 MB`** | `22,217` | `8.322 s` / `46.266 s` | `1.00x` |
| `HBB 64 x 500` | `k=7 (tau=128)` | `283 / 23` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`0.8492 s`** | **`1.1319 MB`** | `13,536` | `14.390 s` / `542.335 s` | `< 1.15 MB` (`0`-leak) |
| `HBB 64 x 500` | `k=7 (tau=128)` | `283 / 23` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.1511 s`** | **`86.55 MB`** (`86.23 + 0.32` OT) | `967` | `0.500 s` / `3.733 s` | `0.15 s` local / `3.73 s` WAN |
| `LYZ 64 x 1,000` | `k=6 (tau=64)` | `286 / 32` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`1.9741 s`** | **`2.1047 MB`** | `25,106` | `27.088 s` / `1006.298 s` | `< 2.11 MB` (`75.7x` vs Yao) |
| `LYZ 64 x 1,000` | `k=6 (tau=64)` | `286 / 32` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.3036 s`** | **`159.32 MB`** (`158.68 + 0.64` OT) | `2,036` | `0.944 s` / `6.796 s` | `0.30 s` local / `6.80 s` WAN |
| `PRKACA 96 x 500` | `k=6 (tau=64)` | `377 / 38` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`0.8989 s`** | **`1.6959 MB`** | `13,609` | `14.515 s` / `545.327 s` | `< 1.70 MB` (`78.1x` vs Yao) |
| `PRKACA 96 x 500` | `k=6 (tau=64)` | `377 / 38` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.2060 s`** | **`132.51 MB`** (`132.03 + 0.48` OT) | `948` | `0.739 s` / `5.627 s` | `0.21 s` local / `5.63 s` WAN |
| `PRKACA 96 x 1,000` | `k=6 (tau=64)` | `418 / 38` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`1.7279 s`** | **`3.1546 MB`** | `25,619` | `27.360 s` / `1026.614 s` | **`< 3.16 MB` (`< 5 MB` gate!)**, `77.4x` vs Yao |
| `PRKACA 96 x 1,000` | `k=6 (tau=64)` | `418 / 38` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.4017 s`** | **`244.10 MB`** (`243.14 + 0.96` OT) | `2,056` | `1.381 s` / `10.286 s` | `0.40 s` local / `10.29 s` WAN |
| `PRKACA 96 x 1,000` | `k=7 (tau=128)` | `418 / 38` | **`Delta-SWG-Protein` (3PC `Rep3`)** | **`1.7955 s`** | **`3.2335 MB`** | `26,527` | `28.335 s` / `1063.005 s` | **`< 3.24 MB` (`< 5 MB` gate!)**, `77.6x` vs Yao |
| `PRKACA 96 x 1,000` | `k=7 (tau=128)` | `418 / 38` | **`Delta-SWG-Protein` (2PC Yao + OT)** | **`0.4027 s`** | **`250.83 MB`** (`249.87 + 0.96` OT) | `2,062` | `1.409 s` / `10.556 s` | `0.40 s` local / `10.56 s` WAN |

### 3.4 Empirical `0`-Bit Leakage Proof (`16/16` Byte-Identical `HIT` vs `NO_HIT` Transcripts)

All `16/16` local threshold workloads (both DNA `ZNF717` and all 4 clinical protein families in both `3PC Rep3` and `2PC Yao`, across `tau = 64` and `tau = 128`) revealed exact `HIT = 1` on homologous targets and `HIT = 0` on unrelated carrier sequences while transmitting **byte-identical `global_data_mb` and identical `rounds`** (revealing only the single final bit, `0` bits of score or motif coordinates):

| Workload | `HIT` Global MB | `NO_HIT` Global MB | `HIT` Rounds | `NO_HIT` Rounds | Byte-Identical |
|---|---:|---:|---:|---:|---|
| `dna_swg_znf717_m100_n1000_yao` | `137.873` | `137.873` | `144` | `144` | `TRUE` |
| `dna_swg_znf717_m100_n1000_rep3_bin` | `1.67996` | `1.67996` | `15,913` | `15,913` | `TRUE` |
| `dna_swg_znf717_m150_n1000_yao` | `216.611` | `216.611` | `216` | `216` | `TRUE` |
| `dna_swg_znf717_m150_n1000_rep3_bin` | `2.57193` | `2.57193` | `16,364` | `16,364` | `TRUE` |
| `prot_swg_hbb_m64_n500_k6_rep3` | `1.10489` | `1.10489` | `13,096` | `13,096` | `TRUE` |
| `prot_swg_hbb_m64_n500_k6_yao` | `83.9254` | `83.9254` | `967` | `967` | `TRUE` |
| `prot_swg_hbb_m64_n500_k7_rep3` | `1.13191` | `1.13191` | `13,536` | `13,536` | `TRUE` |
| `prot_swg_hbb_m64_n500_k7_yao` | `86.2314` | `86.2314` | `967` | `967` | `TRUE` |
| `prot_swg_lyz_m64_n1000_k6_rep3` | `2.10473` | `2.10473` | `25,106` | `25,106` | `TRUE` |
| `prot_swg_lyz_m64_n1000_k6_yao` | `158.678` | `158.678` | `2,036` | `2,036` | `TRUE` |
| `prot_swg_pka_m96_n500_k6_rep3` | `1.69585` | `1.69585` | `13,609` | `13,609` | `TRUE` |
| `prot_swg_pka_m96_n500_k6_yao` | `132.034` | `132.034` | `948` | `948` | `TRUE` |
| `prot_swg_pka_m96_n1000_k6_rep3` | `3.15464` | `3.15464` | `25,619` | `25,619` | `TRUE` |
| `prot_swg_pka_m96_n1000_k6_yao` | `243.138` | `243.138` | `2,056` | `2,056` | `TRUE` |
| `prot_swg_pka_m96_n1000_k7_rep3` | `3.23348` | `3.23348` | `26,527` | `26,527` | `TRUE` |
| `prot_swg_pka_m96_n1000_k7_yao` | `249.866` | `249.866` | `2,062` | `2,062` | `TRUE` |

**Protocol Selection Insight (`2PC Yao + OT-Share` vs `3PC Rep3 Ring-Hybrid`):**
- **Metered / Bandwidth-Constrained Cloud (`3PC Rep3` Ring-Hybrid):** Cuts total communication **`73x–84x`** vs 2PC Yao (down to **`1.10 MB`** on `HBB 64x500` and **`3.23 MB`** on `PRKACA 96x1,000` `k=7`) while speeding up local execution **`529.53x`** and cutting interactive rounds **`395.13x`** vs textbook `sbitint(16)` `Rep3`. Notably, `Delta-SWG-Protein` runs *faster* in 3PC `Rep3` than Semi-Global `Delta-Gotoh` (`0.81 s` vs `1.30 s` on `HBB`, `1.73 s` vs `2.61 s` on `PRKACA 96x1,000`) because the `log2(m)`-round 1-bit OR latch replaces the sequential `n`-step 16-bit bottom-row prefix-sum max!
- **High-RTT WAN (`40 ms`) / Strict 2-Party Setting (`2PC Yao + 1-of-20 OT-Share`):** Constant-round `2PC Yao` (`3` interactive rounds including OT preprocessing) completes `HBB 64x500` local SWG in **`3.655 s` WAN** (**`12.66x` faster** than textbook `sbitint(16)` Yao) and `PRKACA 96x1,000` in **`10.286 s` WAN**, avoiding `Rep3`'s depth-linear RTT penalty.

---

## 4. Artifact & Verification Map

- **AXIOM `v12.0.1` Specs (`specs\`):** `11` circuit `.axiom` specs + `delta_swg_lemmas.axiom` (`6` theorems), all pure UTF-8 LF.
- **Certified Basic Bristol Circuits & Netlist-TV Receipts (`circuits\`):** `11` `*.bristol` + `11` `*.bristol.lrat.json` + `4 x 3` `--mpc-split` (`*.L0.bristol`, `*.L1.bristol`, `*.joint.bristol`) + `mpc_split_summary.json`.
- **Standalone Mathematical Lemma Receipts (`receipts\`):** `6` `VERIFIED_LRAT` receipts (`RAT = 0`, zero Z3 / zero CaDiCaL).
- **Synthesis & Spec Generation (`scripts\`):** `synth_mc_*.py`, `verify_prototypes.py`, `generate_specs.py`, `compile_all.py`, `render_results_md.py`.
- **Live WSL2 `MP-SPDZ v0.4.4` Benchmark Suite (`wsl_bench\`):** `generate_datasets.py`, `data\*.json` (`6` datasets + `datasets_manifest.json`), `bench_delta_swg_live.py`, `delta_swg_live_results.json`.
- **Verification, Master Results & Automated Tests:** `verify_circuits.py`, `circuit_verification_report.json`, `build_master_benchmark.py`, `benchmark_results.json`, `RESULTS.md`, `tests\test_delta_swg.py`.
