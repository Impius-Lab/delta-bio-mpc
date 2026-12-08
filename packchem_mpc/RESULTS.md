# PackChem-MPC (`wave5a_packchem_mpc`): Private Pharmaceutical Virtual Drug Screening in 3PC `Rep3` + 2PC Yao + `AXIOM v12.1.0`

## Executive Summary

- **Verification Tier:** **Full end-to-end live runtime + zero-solver formal proof replay.** Every cryptographic protocol metric on localhost (`127.0.0.1`) was executed live in WSL2 `Ubuntu-24.04` `MP-SPDZ v0.4.4` (`replicated-ring-party.x -R 64`, `replicated-bin-party.x`, `yao-party.x`, 3-party TLS `P0`/`P1`/`P2`) feeding the exact `AXIOM v12.1.0` (`SHA-256` `30B7823ED053449374E683EE75FE39C1D14EDF0A5D92BBC49F826284832E1E2D`) certified Basic Bristol Fashion netlists. LAN/WAN wall-clock projections are explicitly derived analytically from live measured `(bytes, rounds)` because the standard WSL2 kernel rejects `tc netem` with `EPERM`.
- **Headline `100,000`-Compound `ECFP4-2048` Pre-Shared At-Rest Consortium Screening (`tau = 0.85`):** **`3.56 MB`** total global communication (`1.23 MB` P0) in **`83` rounds** and **`0.871 s`** localhost wall time, with **`100,000/100,000` bit-exact plaintext hit parity** across all `64` real FDA-approved drugs, all `16` knife-edge `0/1` boundary pairs, and `99,920` scaffold-derived library compounds.
  - **`43.9x`** leaner online communication than the zero-padding (`B = 64`) optimal Boolean Wallace/CSA `Rep3` baseline (`156.14 MB` online, `4,162` ANDs/compound; **`51.2x`** vs `181.99 MB` including binary DB upload).
  - **`5604.7x`** leaner than live `MP-SPDZ v0.4.4` 2PC Yao GRR3 (`48 B/AND`, `19930.18 MB` = `19.93 GB`) and **`3745.4x`** leaner than theoretical 2-row Half-Gates Yao (`32 B/AND`, `13318.40 MB` = `13.32 GB`).
  - **Exact Substructure (`Q subset L <=> c == a`) at `100,000` `ECFP4-2048` compounds:** **`1.54 MB`** in **`79` rounds** (`0.691 s`, `22.8` joint ANDs/compound).
  - **`MACCS-166` (8-lane `8`-bit full-64-bit packing) at `100,000` compounds (`tau = 0.85`):** **`2.52 MB`** in **`80` rounds** and **`0.054 s`** (`54 ms` live!).
- **Honest Fresh-Upload vs. Pre-Shared At-Rest Tradeoff (`Q >= 2` Crossover):** One-time secret-sharing upload of the packed 5-lane `sint` consortium matrix `W` (`2048 x 20,000` `64`-bit ring shares) costs **`327.68 MB`** vs. `25.88 MB` for packed binary `sbits` in CSA `Rep3`. For a single-shot fresh upload (`Q = 1`), CSA `Rep3` is leaner (`182.03 MB` vs. `331.24 MB`, while PackChem-MPC still beats Yao by `60.17x`). PackChem-MPC crosses over at **`Q >= 2`** queries (`Q = 2`: `334.79 MB` vs. `338.17 MB`; `Q = 3`: `338.35 MB` vs. `494.31 MB`, `1.46x`; `Q = 100`: `22.89x`) and converges to **`43.9x`** in pre-shared at-rest consortium deployments.
- **`AXIOM v12.1.0` Zero-Trust Certification (`5` Bristol Circuits + `7` `u128`/Algebraic Lemmas = `12` Receipts):** **`2,084,113`** source RUP steps + **`1,047,983`** netlist-TV RUP steps (**`0` RAT**), `100%` replayed with **`atomic_combined_verified == true`** under **nonexistent `AXIOM_Z3_PATH` and `AXIOM_CADICAL_PATH`**, `self_xor == 0` across all `20` monolithic/split netlists, `100%` byte-exact `--optimize --mpc-split` recompilation, **`A11`/`A11b` `CLEAN`** (`0` violations, zero Z3), **`46/46`** tamper checks rejected (strictly body-only mutations partitioned past `"{"`), and **`5/5`** non-tautology semantic mutants rejected.
- **Zero-Bit Side-Channel Leakage:** Live HIT vs. NO-HIT screening transcripts are byte-identical in both 3PC `Rep3` (`0.05231 MB`, `74` rounds for `8` hits vs. `0` hits) and 2PC Yao (`204.085 MB`, `247` rounds).

## 1. Division-Free Algebraic Linearization & Zero-Carry Packing

Given Party 0's private query fingerprint $Q \in \{0,1\}^D$ (local popcount $a = |Q|$) and Party 1's private library compound $L^{(j)} \in \{0,1\}^D$ (local popcount $b_j = |L^{(j)}|$), the intersection popcount $c_j = |Q \cap L^{(j)}| \in [0, D]$ is recovered via zero-carry lane packing inside $\mathbb{Z}_{2^{64}}$:

- **`ECFP4-2048` / `ECFP4-1024` (`5`-lane `12`-bit packing):** $c_r \le 2048 < 4096 = 2^{12}$, so packing $5$ compounds into $60 < 64$ bits ($W^{(g)}_k = \sum_{r=0}^4 L^{(5g+r)}_k 2^{12r}$) guarantees $P_g = \sum_{k=0}^{D-1} Q_k W^{(g)}_k \bmod 2^{64} = \sum_{r=0}^4 c_{5g+r} 2^{12r} < 2^{60}$ with provably **0 inter-lane carry bleed** even for adversarial all-ones $c_r = 2048$.
- **`MACCS-166` (`8`-lane `8`-bit packing):** $c_r \le 166 < 256 = 2^8$, so packing $8$ compounds into all $64$ bits ($100\%$ ring utilization) guarantees $P_g = \sum_{r=0}^7 c_{8g+r} 2^{8r} < 2^{64}$ with **0 inter-lane carry bleed** and **0 mod-$2^{64}$ wrap** even at $c_r = 166$.
- **Division-Free Rational Linearizations (`0` joint ANDs for local $|A|, |B|$ under `--mpc-split`):**
  - **Tanimoto** ($\tau = p/q \in \{0.5, 0.7, 0.75, 0.8, 0.85\}$): $\frac{c}{a+b-c} \ge \frac{p}{q} \iff (p+q)c \ge p(a+b)$.
  - **General Tversky** ($\alpha = \alpha_n/d, \beta = \beta_n/d, \tau = p/q$): $\frac{c}{c+\alpha(a-c)+\beta(b-c)} \ge \frac{p}{q} \iff (qd + p(\alpha_n + \beta_n - d))c \ge p(\alpha_n a + \beta_n b)$ — unifying Tanimoto ($\alpha=\beta=1$), Sørensen–Dice ($\alpha=\beta=1/2 \implies 40c \ge 17(a+b)$ at $\tau=0.85$), and Asymmetric Scaffold-Hopping Tversky ($\alpha=0.9, \beta=0.1, \tau=0.85 \implies 200c \ge 153a + 17b$).
  - **Exact Substructure** ($Q \subseteq L$): $c == a$ (`11.0` ANDs/compound via SIMD 12-bit NOR tree + `11.8` ANDs/compound ABY3 `A2B` = **`22.8` ANDs/compound**).

## 2. Phase-0 Kill-Gate (`KG-5A-0`) Verification

| Check | Packing | Compounds Tested | Max $c$ Verified | Mismatches / Carry Bleed | Live Global MB | Live Rounds |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| ECFP4-2048 (`5 x 12b`) Random+Adv | 5 lanes x 12b | 1,010 | 1003 | `0 / 0` | 3.3357 | 419 |
| ECFP4-2048 (`5 x 12b`) All-Ones | 5 lanes x 12b | 10 | 2048 | `0 / 0` | 0.0492 | 10 |
| ECFP4-1024 (`5 x 12b`) Random+Adv | 5 lanes x 12b | 1,010 | 517 | `0 / 0` | 1.6727 | 211 |
| ECFP4-1024 (`5 x 12b`) All-Ones | 5 lanes x 12b | 10 | 1024 | `0 / 0` | 0.0247 | 7 |
| MACCS-166 (`8 x 8b`) Random+Adv | 8 lanes x 8b | 1,016 | 88 | `0 / 0` | 0.1761 | 25 |
| MACCS-166 (`8 x 8b`) All-Ones | 8 lanes x 8b | 16 | 166 | `0 / 0` | 0.0041 | 4 |
| **End-to-End `ring -> split(2) -> AXIOM Bristol`** | 5-lane Tanimoto `0.85` | 20 knife-edge (`0/1`) | exact `T=187/220` | **`0` errors (`20/20`)** | 0.0829 | 83 |

## 3. `AXIOM v12.1.0` Certified Basic Bristol Circuits & `u128` Lemmas

All circuits compiled single-stage via `axiom.exe compile --target bristol --optimize --mpc-split --party-map ... --mpc-protocol three-halves --strict-ens --emit-lrat-receipt` (`axiom 12.1.0`, SHA-256 `30B7823ED053449374E683EE75FE39C1D14EDF0A5D92BBC49F826284832E1E2D`). Every receipt was replayed with **nonexistent `AXIOM_Z3_PATH` and `AXIOM_CADICAL_PATH`** (`atomic_combined_verified == true`, `RAT == 0`, `self_xor == 0`, `A11/A11b == CLEAN`).

| Circuit | Lanes | Mono AND | L0 / L1 Local AND | **Joint AND** | **Joint AND / Cmpd** | Depth | HG Red. % | `self_xor` | Src + Netlist RUP (`RAT=0`) | 5-Way Tamper | A11/A11b |
| :--- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: |
| `packchem_ecfp2048_5lane_tanimoto` | 5 | 426 | `12 / 60` | **354** | **70.8** | 66 | 12.96% | `0` | 206,949 + 278,465 | **5/5 REJ** | `CLEAN` |
| `packchem_ecfp2048_5lane_tversky` | 5 | 488 | `29 / 60` | **399** | **79.8** | 67 | 14.58% | `0` | 474,254 + 408,717 | **5/5 REJ** | `CLEAN` |
| `packchem_ecfp2048_5lane_dice` | 5 | 361 | `12 / 60` | **289** | **57.8** | 63 | 14.94% | `0` | 109,679 + 173,154 | **5/5 REJ** | `CLEAN` |
| `packchem_ecfp2048_5lane_substruct` | 5 | 114 | `0 / 0` | **114** | **22.8** | 62 | 1.37% | `0` | 4,351 + 7,861 | **5/5 REJ** | `CLEAN` |
| `packchem_maccs166_8lane_tanimoto` | 8 | 479 | `8 / 64` | **407** | **50.9** | 70 | 9.58% | `0` | 251,401 + 179,786 | **5/5 REJ** | `CLEAN` |

### Formal Mathematical Lemmas (`axiom_specs/packchem_lemmas.axiom`, Zero-Solver Replay)

| Lemma | RUP Steps | RAT | Zero-Solver Replay | 3-Way Tamper | A11/A11b |
| :--- | ---: | ---: | :---: | :---: | :---: |
| `lemma_5lane_12bit_zero_carry_isolation` | 7,062 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_8lane_8bit_zero_carry_isolation` | 11,222 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_aby3_a2b_mod64_equivalence` | 328 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_tanimoto_linearization_all5` | 87,140 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_general_tversky_linearization` | 172,649 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_tversky_dice_specializations` | 690,278 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |
| `lemma_exact_substructure_and_shift_add_equiv` | 68,800 | `0` | `VERIFIED_LRAT` | **3/3 REJ** | `CLEAN` |

- **Totals:** `5` circuits + `7` lemmas = **`12` zero-solver LRAT receipts** (`2,084,113` source RUP + `1,047,983` netlist-TV RUP, **`0` RAT**), **`46/46`** tamper rejections, **`5/5`** semantic mutants rejected, and **`20/20`** byte-exact `--optimize --mpc-split` recompilations.

## 4. Real FDA-Approved Drug Corpus (`64` Drugs + Scaled `1k` / `10k` / `100k` Libraries)

Constructed deterministically in pure Python stdlib (zero `.venv` installs) from **`64` real public FDA-approved small-molecule drug SMILES** across 7 therapeutic classes (NSAIDs, Statins, Kinase Inhibitors, Beta-Lactam/Fluoroquinolone Antibiotics, Cardiovascular, CNS/PPIs, Antivirals/PDE5/Antimalarials) using a full organic-subset SMILES graph parser, Rogers & Hahn circular Morgan radius-2 (`ECFP4-2048` mean popcount **`47.62`**, range `21..75`; `ECFP4-1024` mean **`46.89`**), and 166-key structural `MACCS-166` (mean **`61.08`**). Primary screening query: **`Amoxicillin`** (`ECFP4-2048` pop=`56`, `MACCS-166` pop=`77`).

| FDA Drug Pair | `ECFP4-2048` $(a, b, c)$ | `ECFP4-2048` Tanimoto | `MACCS-166` Tanimoto |
| :--- | :---: | ---: | ---: |
| Amoxicillin vs. Ampicillin | `(56, 54, 50)` | 0.8333 | 0.9481 |
| Diazepam vs. Temazepam | `(42, 44, 32)` | 0.5926 | 0.8596 |
| Oxazepam vs. Lorazepam | `(40, 42, 35)` | 0.7447 | 0.9153 |
| Sildenafil vs. Vardenafil | `(67, 68, 49)` | 0.5698 | 0.9892 |
| Chloroquine vs. Hydroxychloroquine | `(46, 52, 45)` | 0.8491 | 0.8750 |
| Caffeine vs. Theophylline | `(29, 28, 19)` | 0.5000 | 0.9074 |
| Gefitinib vs. Afatinib | `(60, 74, 40)` | 0.4255 | 0.8100 |
| Aspirin vs. Imatinib | `(29, 67, 8)` | 0.0909 | 0.1954 |

## 5. Live WSL2 `MP-SPDZ v0.4.4` Benchmark Results

### 5a. Native `MP-SPDZ` `Circuit(...)` Interop on All 10 `AXIOM v12.1.0` Bristol Files (5 Monolithic + 5 Split Frontiers)

- **2PC Yao (`yao-party.x`):** `10/10` exact parity, exact bit triples = **`3,431`** (`== 3,431`), `0.1143 MB`, `46` rounds, `0.0046 s`.
- **3PC TLS `Rep3` (`replicated-bin-party.x`):** `10/10` exact parity, exact bit triples = **`3,431`** (`== 3,431`), `0.0027 MB`, `669` rounds, `0.0459 s`.

### 5b. Live 3PC `Rep3` Pre-Shared At-Rest Consortium DB (`Persistence/Transactions-P{0,1,2}.data`, Single-SIMD `AXIOM .joint.bristol`)

| Workload | $N$ | Exact Verified | Joint AND/Cmpd | **At-Rest Online Global MB** | P0 MB | **Rounds** | Live Wall (s) | One-Time DB Upload MB |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ECFP4-2048` Tanimoto `0.85` | 1,000 | 1,000 (`hits=8`) | 70.8 | **0.05** (`0.0523`) | 0.03 | **74** | 0.018 | 3.28 |
| `ECFP4-2048` Tversky `(0.9, 0.1)` | 1,000 | 1,000 (`hits=17`) | 79.8 | **0.06** (`0.0557`) | 0.03 | **75** | 0.019 | 3.28 |
| `ECFP4-2048` Dice `0.85` | 1,000 | 1,000 (`hits=17`) | 57.8 | **0.05** (`0.0474`) | 0.03 | **71** | 0.018 | 3.28 |
| `ECFP4-2048` Substructure | 1,000 | 1,000 (`hits=2`) | 22.8 | **0.03** (`0.0322`) | 0.02 | **70** | 0.017 | 3.28 |
| `ECFP4-1024` Tanimoto `0.85` | 1,000 | 1,000 (`hits=6`) | 70.8 | **0.04** (`0.0441`) | 0.02 | **73** | 0.013 | 1.64 |
| `MACCS-166` Tanimoto `0.85` | 1,000 | 1,000 (`hits=11`) | 50.9 | **0.03** (`0.0270`) | 0.01 | **76** | 0.007 | 0.17 |
| `ECFP4-2048` Tanimoto `0.85` | 10,000 | 10,000 (`hits=8`) | 70.8 | **0.38** (`0.3768`) | 0.14 | **74** | 0.080 | 32.77 |
| `ECFP4-2048` Substructure | 10,000 | 10,000 (`hits=2`) | 22.8 | **0.17** (`0.1712`) | 0.08 | **70** | 0.082 | 32.77 |
| `MACCS-166` Tanimoto `0.85` | 10,000 | 10,000 (`hits=11`) | 50.9 | **0.26** (`0.2571`) | 0.09 | **76** | 0.012 | 1.66 |
| **`ECFP4-2048` Tanimoto `0.85` (100k)** | 100,000 | 100,000 (`hits=8`) | 70.8 | **3.56** (`3.5560`) | 1.23 | **83** | 0.871 | 327.68 |
| **`ECFP4-2048` Tversky `(0.9, 0.1)` (100k)** | 100,000 | 100,000 (`hits=17`) | 79.8 | **3.89** (`3.8940`) | 1.34 | **84** | 0.859 | 327.68 |
| **`ECFP4-2048` Dice `0.85` (100k)** | 100,000 | 100,000 (`hits=17`) | 57.8 | **3.07** (`3.0677`) | 1.06 | **80** | 0.792 | 327.68 |
| **`ECFP4-2048` Substructure (100k)** | 100,000 | 100,000 (`hits=2`) | 22.8 | **1.54** (`1.5406`) | 0.62 | **79** | 0.691 | 327.68 |
| **`MACCS-166` Tanimoto `0.85` (100k)** | 100,000 | 100,000 (`hits=11`) | 50.9 | **2.52** (`2.5164`) | 0.85 | **80** | 0.054 | 16.60 |

### 5c. All 5 Medicinal-Chemistry Tanimoto Thresholds (`ECFP4-2048`, $N = 1{,}000$ FDA + Knife-Edge `0/1` Pairs)

| Threshold $\tau = p/q$ | Linearized Form | Exact Verified | Knife-Edge (`c_exact -> 1` / `c_exact-1 -> 0`) | Hits | ANDs / Cmpd | Live 1k Online MB | Projected 100k At-Rest MB |
| :--- | :--- | ---: | :---: | ---: | ---: | ---: | ---: |
| $\tau = 0.50$ (`1/2`) | $3c \ge a + b$ | 1000/1000 | **PASS (`1 / 0`)** | 44 | 47.8 | 0.0432 | 2.69 |
| $\tau = 0.70$ (`7/10`) | $17c \ge 7(a + b)$ | 1000/1000 | **PASS (`1 / 0`)** | 21 | 52.8 | 0.0452 | 2.90 |
| $\tau = 0.75$ (`3/4`) | $7c \ge 3(a + b)$ | 1000/1000 | **PASS (`1 / 0`)** | 17 | 61.8 | 0.0484 | 3.22 |
| $\tau = 0.80$ (`4/5`) | $9c \ge 4(a + b)$ | 1000/1000 | **PASS (`1 / 0`)** | 13 | 51.8 | 0.0449 | 2.86 |
| $\tau = 0.85$ (`17/20`) | $37c \ge 17(a + b)$ | 1000/1000 | **PASS (`1 / 0`)** | 8 | 67.8 | 0.0511 | 3.48 |

### 5d. Head-to-Head vs. Zero-Padding (`B = 64`) Optimal Boolean CSA Baselines (Live `Rep3` & 2PC Yao)

The Boolean CSA baseline uses a provably optimal bit-sliced Wallace/CSA popcount tree (`2048` bitwise AND + `2047` CSA popcount = `4,095` ANDs, plus `67` threshold ANDs = `4,162` ANDs/compound for `ECFP4-2048`; `2,105` for `ECFP4-1024`; `374` for `MACCS-166`) packed at `B = 64` compounds per 64-bit word (`0%` padding inflation, hitting the exact `0.375 B/AND` `Rep3` floor = `156.14 MB / 100k` online!). Note that live `MP-SPDZ v0.4.4` `yao-party.x` implements 3-row GRR3 (`48 B/AND`), so we report **both** live GRR3 Yao and theoretical 2-row Half-Gates Yao (`32 B/AND`).

| Baseline Workload | Protocol | Live $N$ | ANDs / Cmpd | Live Global MB | Live Rounds | Live Wall (s) | Normalized 100k MB |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ecfp2048_1k` | 3PC `Rep3` (`replicated-bin-party.x`) | 1,024 | 4162.0 | 1.8640 | 341 | 0.027 | 182.03 |
| `ecfp2048_10k` | 3PC `Rep3` (`replicated-bin-party.x`) | 10,240 | 4162.0 | 18.6359 | 3,365 | 0.275 | 181.99 |
| `ecfp1024_1k` | 3PC `Rep3` (`replicated-bin-party.x`) | 1,024 | 2105.0 | 0.9427 | 325 | 0.024 | 92.06 |
| `maccs166_1k` | 3PC `Rep3` (`replicated-bin-party.x`) | 1,024 | 374.0 | 0.1677 | 277 | 0.020 | 16.38 |
| `maccs166_10k` | 3PC `Rep3` (`replicated-bin-party.x`) | 10,240 | 374.0 | 1.6757 | 2,725 | 0.176 | 16.36 |
| `ecfp2048_1k` | 2PC Yao GRR3 (`yao-party.x`) | 1,024 | 4162.0 | 204.0850 | 247 | 0.221 | 19930.18 |
| `ecfp1024_1k` | 2PC Yao GRR3 (`yao-party.x`) | 1,024 | 2105.0 | 103.1100 | 151 | 0.121 | 10069.34 |
| `maccs166_1k` | 2PC Yao GRR3 (`yao-party.x`) | 1,024 | 374.0 | 18.1590 | 103 | 0.030 | 1773.34 |
| `maccs166_10k` | 2PC Yao GRR3 (`yao-party.x`) | 10,240 | 374.0 | 181.5520 | 967 | 0.268 | 1772.97 |

### 5e. Honest Pre-Shared At-Rest vs. Fresh-Upload Multi-Query Crossover (`ECFP4-2048`, $N = 100{,}000$, $\tau = 0.85$)

- **Pre-Shared At-Rest Consortium DB (`Persistence/`):** PackChem-MPC **`3.56 MB`** vs. CSA `Rep3` online **`156.14 MB`** (**`43.9x`** reduction) vs. Live Yao GRR3 **`19930.18 MB`** (**`5604.7x`**) / Half-Gates Yao **`13318.40 MB`** (**`3745.4x`**).
- **Fresh-Upload Multi-Query Crossover (`Q >= 2`):** PackChem-MPC one-time upload = **`327.68 MB`** vs. CSA `Rep3` binary upload = **`25.88 MB`**. Crossover occurs at **`Q >= 2`** queries (and on `MACCS-166` 100k, PackChem-MPC `2.52 MB` online + `16.60 MB` upload vs. CSA `Rep3` `14.07 MB` online + `2.31 MB` upload crosses over at **`Q >= 2`**, `5.6x` at-rest vs. CSA `Rep3`, `704.7x` vs. Yao).

| Queries $Q$ | PackChem-MPC Fresh Total (MB) | CSA `Rep3` Fresh Total (MB) | CSA Yao GRR3 Total (MB) | PackChem vs. CSA `Rep3` | PackChem vs. Yao |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 331.24 | 182.03 | 19930.18 | **0.55x** | **60.17x** |
| 2 | 334.79 | 338.17 | 39860.36 | **1.01x** | **119.06x** |
| 3 | 338.35 | 494.31 | 59790.54 | **1.46x** | **176.71x** |
| 5 | 345.46 | 806.59 | 99650.90 | **2.33x** | **288.46x** |
| 10 | 363.24 | 1587.30 | 199301.80 | **4.37x** | **548.68x** |
| 50 | 505.48 | 7832.98 | 996509.00 | **15.50x** | **1971.42x** |
| 100 | 683.28 | 15640.08 | 1993018.00 | **22.89x** | **2916.85x** |

### 5f. Zero-Bit Leakage Verification & Analytical LAN/WAN Projections

| Leakage Check | Protocol | HIT Count vs. NO-HIT Count | HIT Global MB | NO-HIT Global MB | HIT Rounds | NO-HIT Rounds | Leakage |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | :---: |
| `packchem_rep3_ecfp2048_1k_tanimoto_085` | `rep3_ring` | `8 vs. 0` | 0.05231 | 0.05231 | 74 | 74 | **`0` bits (byte-identical)** |
| `csa_yao_ecfp2048_1024_tanimoto_085` | `yao` | `8 vs. 0` | 204.08500 | 204.08500 | 247 | 247 | **`0` bits (byte-identical)** |

> **Apples-to-Apples Analytical Network Latency Disclosure (WSL2 `tc netem EPERM`):** Standard WSL2 kernels forbid `tc qdisc netem` (`EPERM`). All bytes, rounds, and localhost wall times above are **live measured**; the LAN (`10 Gbps`, `0.2 ms` RTT) and WAN (`100 Mbps`, `40 ms` RTT) network times below are **analytical projections** using exact bottleneck-party unidirectional bytes ($\max(\text{P0}, \text{Global}/3)$ for `Rep3`; unidirectional P0 garbler stream for 2PC Yao) and apples-to-apples **vectorized/constant rounds** (avoiding sequential `B = 64` loop-round inflation from `@for_range(N // 64)`): $T_{\text{net}} = \text{rounds} \cdot \text{RTT} + \frac{\text{BottleneckMB}}{\text{BW}/8}$. Both **Bandwidth-Only** and **Total (`RTT + BW`)** latencies are reported explicitly.

| 100k Workload (Apples-to-Apples Analytical Projection) | Round Model | Global MB | Bottleneck MB | Rounds | LAN BW-Only | **LAN Total** | WAN BW-Only | **WAN Total** |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `packchem_rep3_ecfp2048_100k_tanimoto_085` | Live 10-chunk dot + 1-SIMD A2B/Bristol (83 rds) | 3.56 | 1.23 | 83 | 0.0010 s | **0.0176 s** | 0.0980 s | **3.4180 s** |
| `packchem_rep3_ecfp2048_100k_substruct` | Live 10-chunk dot + 1-SIMD A2B/Bristol (79 rds) | 1.54 | 0.62 | 79 | 0.0005 s | **0.0163 s** | 0.0500 s | **3.2100 s** |
| `packchem_rep3_maccs166_100k_tanimoto_085` | Live 5-chunk dot + 1-SIMD A2B/Bristol (80 rds) | 2.52 | 0.85 | 80 | 0.0007 s | **0.0167 s** | 0.0682 s | **3.2682 s** |
| `csa_rep3_ecfp2048_100k_1chunk_ideal` | Vectorized 1-chunk idealized (21 rds; unbounded RAM) | 156.14 | 52.05 | 21 | 0.0416 s | **0.0458 s** | 4.1638 s | **5.0038 s** |
| `csa_rep3_ecfp2048_100k_10chunk_matched` | Vectorized 10-chunk RAM-matched (210 rds; 10k cmpds/chunk) | 156.14 | 52.05 | 210 | 0.0416 s | **0.0836 s** | 4.1638 s | **12.5638 s** |
| `csa_yao_grr3_ecfp2048_100k_const_round` | Constant-round Yao GRR3 48 B/AND (15 rds; P0->P1 83.4% stream) | 19930.18 | 16621.39 | 15 | 13.2971 s | **13.3001 s** | 1329.7112 s | **1330.3112 s** |
| `csa_yao_halfgates_ecfp2048_100k_const_round` | Constant-round Yao Half-Gates 32 B/AND (15 rds; theoretical garbler stream) | 13318.40 | 13318.40 | 15 | 10.6547 s | **10.6577 s** | 1065.4720 s | **1066.0720 s** |

## 6. Reproducibility Commands

```powershell
# 1. Rebuild FDA-64 corpus & 1k binary libraries (pure stdlib, 0 .venv installs)
c:\Users\Houssem\Documents\research\axiom-science\.venv\Scripts\python.exe -B wave5a_packchem_mpc\scripts\build_drug_corpus.py
# 2. Verify all 5 AXIOM v12.1.0 Bristol circuits + 7 u128 lemmas (zero-solver replay + 5-way tamper + A11/A11b)
c:\Users\Houssem\Documents\research\axiom-science\.venv\Scripts\python.exe -B wave5a_packchem_mpc\scripts\compile_and_verify_axiom.py --verify-only
# 3. Re-run Phase-0 Kill-Gate & full live 1k/10k/100k WSL2 MP-SPDZ v0.4.4 benchmarks
wsl -d Ubuntu-24.04 -- bash -lc "python3 /mnt/c/Users/Houssem/Documents/research/axiom-science/wave5a_packchem_mpc/scripts/phase0_killgate.py /mnt/c/Users/Houssem/Documents/research/axiom-science/wave5a_packchem_mpc/circuits/packchem_ecfp2048_5lane_tanimoto.bristol"
wsl -d Ubuntu-24.04 -- bash -lc "python3 /mnt/c/Users/Houssem/Documents/research/axiom-science/wave5a_packchem_mpc/scripts/bench_packchem_live.py"
# 4. Regenerate RESULTS.md & run full pytest verification suite
c:\Users\Houssem\Documents\research\axiom-science\.venv\Scripts\python.exe -B wave5a_packchem_mpc\scripts\generate_results_md.py
c:\Users\Houssem\Documents\research\axiom-science\.venv\Scripts\python.exe -B -m pytest -v wave5a_packchem_mpc\tests\test_packchem_mpc.py
```
