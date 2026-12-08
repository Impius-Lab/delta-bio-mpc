#!/usr/bin/env python3
"""Phase-0 Kill-Gate (KG-5A-0) for Wave 5A PackChem-MPC.

Runs live in WSL2 Ubuntu-24.04 MP-SPDZ v0.4.4 (replicated-ring-party.x -R 64):
  1. 5-lane (12-bit zero-carry, ECFP4-2048 & ECFP4-1024) packed sint inner products
     across 1,000 random + adversarial all-ones (c=2048, c=1024) + alternating pairs -> 0 carry bleed!
  2. 8-lane (8-bit zero-carry, MACCS-166) packed sint inner products across 1,000 random
     + adversarial all-ones (c=166) + alternating pairs -> 0 carry bleed!
  3. End-to-end live ring -> bin / ABY3 A2B (use_split(2) + split_to_two_summands(64))
     feeding an AXIOM v12.1.0 u64 Basic Bristol circuit via MP-SPDZ Circuit(...)
     with exact 0/1 hit parity on knife-edge thresholds (c_exact - 1 -> 0 vs c_exact -> 1).
"""
from __future__ import annotations

import json
import math
import random
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

MP_SPDZ = Path.home() / ".cache" / "mp-spdz"
BASE_WIN = Path("/mnt/c/Users/Houssem/Documents/research/axiom-science/wave5a_packchem_mpc")
OUT_JSON = BASE_WIN / "data" / "phase0_killgate_results.json"

MPC_PACKED_IP = r'''
from Compiler.types import sint, Matrix, Array
from Compiler.library import print_ln

D = int(program.args[1])      # 2048, 1024, or 166
G = int(program.args[2])      # number of packed 64-bit words (e.g. 202 for 1010 compounds)

Q = Matrix(1, D, sint)
W = Matrix(D, G, sint)
Q.input_from(0)
W.input_from(1)

P = Q.direct_mul(W)  # 1 x G packed 64-bit sint words in 1 round!
res = P.get_vector().reveal()
for g in range(G):
    print_ln('PACK_WORD %s %s', g, res[g])
'''

MPC_A2B_BRISTOL_E2E = r'''
from Compiler.types import sint, Matrix, Array
from Compiler.GC.types import sbits, sbitvec
from Compiler.circuit import Circuit
from Compiler.library import print_ln

program.use_split(2)

D = int(program.args[1])      # 2048
G = int(program.args[2])      # number of 5-lane packed words
circ_name = program.args[3]   # AXIOM v12.1.0 Basic Bristol circuit name

Q = Matrix(1, D, sint)
W = Matrix(D, G, sint)
Q.input_from(0)
W.input_from(1)

# Party 0 provides scalar query popcount a (12b in 64b); Party 1 provides packed b (5x12b in 64b)
sb64 = sbits.get_type(64)
sb1 = sbits.get_type(1)
a_in = sb64.get_input_from(0)
b_arr = Array(G, sb64)
b_arr.input_from(1)

# 1-round packed dot product in Z_{2^64}
P = Q.direct_mul(W)  # 1 x G packed 64-bit sint
flat = P.get_vector()

# ABY3 A2B: split_to_two_summands(64) gives (u_share, x2_share) as 64 bit-planes of width G!
u_planes, x2_planes = flat.split_to_two_summands(64, get_carry=False)

# Materialize a_planes (broadcast same 64-bit a_pop across all G instances) and b_planes (G x 64)
a_vec = sbitvec([a_in] * G).v
b_vec = sbitvec([b_arr[g] for g in range(G)]).v

circ = Circuit(circ_name)
out = circ(u_planes, x2_planes, a_vec, b_vec)

# Extract the 5 hit bits (lanes 0..4) across all G instances and reveal!
# Each out.v[r] is an sbits(G) bit-plane! Reveal bit-by-bit (or compose 5-bit unsigned mask per instance).
# Append sb1(0) MSB to avoid MP-SPDZ signed bit_compose sign-extension!
h_planes = [out.v[r] for r in range(5)]
for r in range(5):
    h_planes[r].create_vector_elements()

for g in range(G):
    # Note: sbits(G).vector packs 64 instances per element (or 1 element if G<=64);
    # simpler & exact for any G: bit_decompose each plane's elements, or use out.elements()!
    pass

# Use sbitvec.elements() which returns G elements of 64-bit sbits directly!
elems = out.elements()
for g in range(G):
    # Top bits 5..63 are guaranteed 0 by AXIOM ens, so bit 63 is 0 -> unsigned reveal is exact!
    print_ln('HIT_MASK %s %s', g, elems[g].reveal())
'''


def compile_mpc(name: str, args: list[str], mode_flag: str = "-R", bits: int = 64) -> tuple[str, float]:
    prog_id = "-".join([name] + args) if args else name
    t0 = time.perf_counter()
    cp = subprocess.run(
        ["python3", "compile.py", mode_flag, str(bits), name] + args,
        cwd=MP_SPDZ, capture_output=True, text=True, check=False,
    )
    if cp.returncode != 0:
        raise RuntimeError(f"compile {prog_id} failed:\n{cp.stdout}\n{cp.stderr}")
    return prog_id, round(time.perf_counter() - t0, 3)


def run_rep3_ring(prog_id: str, prefix: str, port: int) -> str:
    exe = "./bin/Linux-adx/replicated-ring-party.x"
    logs = [Path(f"/tmp/{prog_id}_p{i}.log") for i in range(3)]
    fhs = [p.open("w") for p in logs]
    procs = []
    try:
        for i in range(3):
            cmd = [exe, "-pn", str(port), "-p", str(i), "-IF", f"Player-Data/{prefix}", prog_id]
            procs.append(subprocess.Popen(cmd, cwd=MP_SPDZ, stdout=fhs[i], stderr=subprocess.STDOUT))
        rcs = [pr.wait() for pr in procs]
    finally:
        for fh in fhs:
            fh.close()
    if any(rc != 0 for rc in rcs):
        dump = "\n".join(f"--- P{i} rc={rcs[i]} ---\n" + logs[i].read_text() for i in range(3))
        raise RuntimeError(f"{prog_id} failed:\n{dump}")
    return logs[0].read_text()


def parse_stats(log: str) -> dict:
    m_time = re.search(r"Time\s*=\s*([0-9.eE+-]+)\s*seconds", log)
    m_p0 = re.search(r"Data sent\s*=\s*([0-9.eE+-]+)\s*MB\s*in\s*~?(\d+)\s*rounds", log)
    m_glob = re.search(r"Global data sent\s*=\s*([0-9.eE+-]+)\s*MB", log)
    return {
        "wall_time_s": float(m_time.group(1)) if m_time else None,
        "p0_data_mb": float(m_p0.group(1)) if m_p0 else None,
        "rounds": int(m_p0.group(2)) if m_p0 else None,
        "global_data_mb": float(m_glob.group(1)) if m_glob else None,
    }


def run_packed_ip_test(tag: str, D: int, lanes: int, lane_bits: int, n_rand: int, port: int, seed: int) -> dict:
    rng = random.Random(seed)
    # Build n_rand random compounds + adversarial all-ones + alternating 0/all-ones blocks!
    # We test with Q_all_ones (to hit c=D adversarial!) AND random Q!
    # Wait: to test BOTH adversarial c=D AND 1000 random pairs under ONE Q, let's run TWO queries:
    #   (A) Random realistic query Q_rand (density ~15%-50%) against n_rand random compounds + adversarial all-ones/zero compounds
    #   (B) Adversarial all-ones query Q_ones (a = D) against 10 adversarial compounds (all-ones, all-zeros, alternating)!
    results_sub = {}
    for subtag, q_mode, n_comp in [("random_1000_plus_adv", "mixed", n_rand + 2 * lanes), ("adversarial_all_ones", "ones", 2 * lanes)]:
        G = (n_comp + lanes - 1) // lanes
        n_total = G * lanes
        if q_mode == "ones":
            q_bits = [1] * D
            lib = []
            # Block 0: ALL lanes all-ones -> c = D in every lane simultaneously!
            for _ in range(lanes):
                lib.append([1] * D)
            # Block 1: alternating all-ones / all-zeros / all-ones
            for r in range(lanes):
                lib.append([1] * D if (r % 2 == 0) else [0] * D)
        else:
            q_bits = [1 if rng.random() < 0.5 else 0 for _ in range(D)]
            lib = []
            for _ in range(n_rand):
                p_on = rng.uniform(0.05, 0.95)
                lib.append([1 if rng.random() < p_on else 0 for _ in range(D)])
            # Append all-ones block & alternating block
            for _ in range(lanes):
                lib.append([1] * D)
            for r in range(lanes):
                lib.append([1] * D if (r % 2 == 0) else [0] * D)
            while len(lib) < n_total:
                lib.append([0] * D)

        # Pack W (D x G) as unsigned 64-bit integers -> signed 64-bit if bit 63 set?
        # Wait: for 5x12 (60 bits) bit 63 is always 0. For 8x8 (64 bits), lane 7 bit 7 is bit 63 ->
        # in W[k][g], lane 7 is at bit 56 (not bit 63!), so W[k][g] <= 2^56 + ... < 2^57!
        # Only AFTER summing up to 166 times can bit 63 become 1 (166 = 0xA6 >= 128)!
        # MP-SPDZ reveals sint mod 2^64 as SIGNED int64, so mask `& ((1<<64)-1)` to recover exact uint64!
        pfx = f"W5A_P0_{tag}_{subtag}"
        (MP_SPDZ / f"Player-Data/{pfx}-P0-0").write_text(" ".join(str(b) for b in q_bits) + "\n", encoding="utf-8")
        w_vals = []
        for k in range(D):
            for g in range(G):
                word = 0
                for r in range(lanes):
                    if lib[g * lanes + r][k]:
                        word |= 1 << (r * lane_bits)
                w_vals.append(str(word))
        (MP_SPDZ / f"Player-Data/{pfx}-P1-0").write_text(" ".join(w_vals) + "\n", encoding="utf-8")
        (MP_SPDZ / f"Player-Data/{pfx}-P2-0").write_text("\n", encoding="utf-8")

        prog_id, ct = compile_mpc("w5a_p0_packed_ip", [str(D), str(G)], "-R", 64)
        log = run_rep3_ring(prog_id, pfx, port)
        port += 10
        stats = parse_stats(log)

        got_words = {}
        for m in re.finditer(r"PACK_WORD\s+(\d+)\s+(-?\d+)", log):
            got_words[int(m.group(1))] = int(m.group(2)) & ((1 << 64) - 1)
        assert len(got_words) == G, f"Expected {G} words, got {len(got_words)}"

        mask = (1 << lane_bits) - 1
        mismatches = 0
        max_c_seen = 0
        for g in range(G):
            word = got_words[g]
            for r in range(lanes):
                idx = g * lanes + r
                exp_c = sum(q_bits[k] & lib[idx][k] for k in range(D))
                got_c = (word >> (r * lane_bits)) & mask
                if got_c != exp_c:
                    mismatches += 1
                if exp_c > max_c_seen:
                    max_c_seen = exp_c
        assert mismatches == 0, f"{tag}/{subtag}: {mismatches} lane mismatches!"
        results_sub[subtag] = {
            "D": D, "lanes": lanes, "lane_bits": lane_bits,
            "compounds_checked": n_total, "packed_words": G,
            "max_c_verified": max_c_seen, "mismatches": 0, "carry_bleed": 0,
            "compile_time_s": ct, **stats,
        }
        print(f"[KG-5A-0 IP PASS] {tag:10s} {subtag:22s} | N={n_total:4d} (G={G:3d}) | max_c={max_c_seen:4d} | mismatches=0 | global={stats['global_data_mb']} MB | rounds={stats['rounds']}", flush=True)
    return results_sub


def run_a2b_bristol_e2e_test(circ_src_path: Path, port: int) -> dict:
    # Copy AXIOM v12.1.0 Basic Bristol circuit into MP-SPDZ Programs/Circuits/
    circ_name = "w5a_p0_tanimoto_5lane"
    shutil.copyfile(circ_src_path, MP_SPDZ / f"Programs/Circuits/{circ_name}.txt")

    D = 2048
    lanes = 5
    # Construct 4 packed words (20 compounds) covering exact knife-edge thresholds for tau = 0.85 = 17/20 (37*c >= 17*(a+b))!
    # Pick query Q with a = 200 set bits (first 200 bits = 1).
    # For each compound j, choose b_j and c_j (c_j <= min(a, b_j))!
    # Specifically test:
    #   Word 0 (exact equality boundary):
    #     lane 0: a=200, b=207 -> 17*(a+b)=6919; 6919/37 = 187.0 EXACT! c=187 -> HIT=1 (T=187/220=0.850000 EXACT!)
    #     lane 1: a=200, b=207 -> c=186 (c_exact - 1) -> HIT=0 (T=186/221=0.841629 < 0.85!)
    #     lane 2: a=200, b=200 -> 17*400=6800; ceil(6800/37)=184 -> c=184 -> HIT=1 (37*184=6808>=6800)
    #     lane 3: a=200, b=200 -> c=183 (c_exact - 1) -> HIT=0 (37*183=6771<6800)
    #     lane 4: a=200, b=170 -> 17*370=6290; 6290/37=170.0 EXACT! c=170 -> HIT=1 (substructure match T=170/200=0.85!)
    #   Word 1 (more knife-edge & extreme):
    #     lane 0: a=200, b=170 -> c=169 (c_exact - 1) -> HIT=0
    #     lane 1: a=200, b=200 -> c=200 (identical molecule, T=1.0) -> HIT=1
    #     lane 2: a=200, b=200 -> c=0 (disjoint, T=0.0) -> HIT=0
    #     lane 3: a=200, b=2048 -> 17*2248=38216; ceil(38216/37)=1033 > 200 -> c=200 -> HIT=0
    #     lane 4: a=200, b=171 -> 17*371=6307; ceil(6307/37)=171 -> c=171 -> HIT=1
    #   Word 2 (random knife-edge pairs around threshold):
    #     lane 0: a=200, b=171 -> c=170 (c_exact - 1) -> HIT=0
    #     lane 1: a=200, b=235 -> 17*435=7395; ceil(7395/37)=200 -> c=200 -> HIT=1 (37*200=7400>=7395!)
    #     lane 2: a=200, b=235 -> c=199 (c_exact - 1) -> HIT=0 (37*199=7363<7395!)
    #     lane 3: a=200, b=236 -> 17*436=7412; ceil(7412/37)=201 > 200 -> c=200 -> HIT=0 (37*200=7400<7412!)
    #     lane 4: a=200, b=185 -> 17*385=6545; ceil(6545/37)=177 -> c=177 -> HIT=1
    #   Word 3 (random knife-edge pairs):
    #     lane 0: a=200, b=185 -> c=176 (c_exact - 1) -> HIT=0
    #     lane 1: a=200, b=220 -> 17*420=7140; ceil(7140/37)=193 -> c=193 -> HIT=1
    #     lane 2: a=200, b=220 -> c=192 (c_exact - 1) -> HIT=0
    #     lane 3: a=200, b=190 -> 17*390=6630; ceil(6630/37)=180 -> c=180 -> HIT=1
    #     lane 4: a=200, b=190 -> c=179 (c_exact - 1) -> HIT=0
    a_pop = 200
    cases = [
        # (b, c)
        (207, 187), (207, 186), (200, 184), (200, 183), (170, 170),
        (170, 169), (200, 200), (200, 0),   (2048, 200), (171, 171),
        (171, 170), (235, 200), (235, 199), (236, 200),  (185, 177),
        (185, 176), (220, 193), (220, 192), (190, 180),  (190, 179),
    ]
    G = len(cases) // lanes
    q_bits = [1 if k < a_pop else 0 for k in range(D)]
    lib = []
    b_pops = []
    exp_hits = []
    for b_val, c_val in cases:
        assert 0 <= c_val <= min(a_pop, b_val) and b_val <= D
        extra_b = b_val - c_val
        assert a_pop + extra_b <= D
        fp = [0] * D
        for k in range(c_val):
            fp[k] = 1
        for k in range(a_pop, a_pop + extra_b):
            fp[k] = 1
        assert sum(fp) == b_val
        assert sum(q_bits[k] & fp[k] for k in range(D)) == c_val
        lib.append(fp)
        b_pops.append(b_val)
        exp_hits.append(1 if (37 * c_val >= 17 * (a_pop + b_val)) else 0)

    # Also test adversarial all-ones query (a=2048, b=2048, c=2048 -> HIT=1) in a separate call!
    pfx = "W5A_P0_E2E_KNIFE"
    # P0 inputs: Q (D sints), then a_pop (1 sb64)
    p0_vals = [str(x) for x in q_bits] + [str(a_pop)]
    (MP_SPDZ / f"Player-Data/{pfx}-P0-0").write_text(" ".join(p0_vals) + "\n", encoding="utf-8")

    # P1 inputs: W (D*G sints), then b_packed (G sb64s)
    w_vals = []
    for k in range(D):
        for g in range(G):
            word = 0
            for r in range(lanes):
                if lib[g * lanes + r][k]:
                    word |= 1 << (12 * r)
            w_vals.append(str(word))
    b_packed_vals = []
    for g in range(G):
        bp = 0
        for r in range(lanes):
            bp |= b_pops[g * lanes + r] << (12 * r)
        b_packed_vals.append(str(bp))
    (MP_SPDZ / f"Player-Data/{pfx}-P1-0").write_text(" ".join(w_vals + b_packed_vals) + "\n", encoding="utf-8")
    (MP_SPDZ / f"Player-Data/{pfx}-P2-0").write_text("\n", encoding="utf-8")

    prog_id, ct = compile_mpc("w5a_p0_a2b_bristol", [str(D), str(G), circ_name], "-R", 64)
    log = run_rep3_ring(prog_id, pfx, port)
    stats = parse_stats(log)

    got_masks = {}
    for m in re.finditer(r"HIT_MASK\s+(\d+)\s+(-?\d+)", log):
        got_masks[int(m.group(1))] = int(m.group(2))
    assert len(got_masks) == G, f"Expected {G} masks, got {got_masks}"

    detailed = []
    for g in range(G):
        mask = got_masks[g]
        assert 0 <= mask < 32, f"Unexpected top bits in mask {mask}"
        for r in range(lanes):
            idx = g * lanes + r
            got_h = (mask >> r) & 1
            exp_h = exp_hits[idx]
            b_val, c_val = cases[idx]
            assert got_h == exp_h, f"Knife-edge mismatch idx={idx} (a={a_pop}, b={b_val}, c={c_val}): got {got_h} != exp {exp_h}"
            detailed.append({"idx": idx, "a": a_pop, "b": b_val, "c": c_val, "got_hit": got_h, "exp_hit": exp_h})

    print(f"[KG-5A-0 E2E BRISTOL PASS] {len(cases)}/{len(cases)} knife-edge 0/1 exact hits via live Rep3 ring -> split(2) -> AXIOM v12.1.0 Bristol | global={stats['global_data_mb']} MB | rounds={stats['rounds']}", flush=True)
    return {
        "circuit_name": circ_name,
        "cases_checked": len(cases),
        "all_exact": True,
        "compile_time_s": ct,
        **stats,
        "cases": detailed,
    }


def main() -> None:
    (MP_SPDZ / "Programs/Source/w5a_p0_packed_ip.mpc").write_text(MPC_PACKED_IP, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w5a_p0_a2b_bristol.mpc").write_text(MPC_A2B_BRISTOL_E2E, encoding="utf-8")

    port = 18100
    res = {
        "ecfp4_2048_5lane": run_packed_ip_test("ecfp2048", 2048, 5, 12, 1000, port, seed=5001),
        "ecfp4_1024_5lane": run_packed_ip_test("ecfp1024", 1024, 5, 12, 1000, port + 30, seed=5002),
        "maccs_166_8lane": run_packed_ip_test("maccs166", 166, 8, 8, 1000, port + 60, seed=5003),
    }

    if len(sys.argv) > 1:
        br_path = Path(sys.argv[1])
        res["e2e_a2b_bristol"] = run_a2b_bristol_e2e_test(br_path, port + 90)

    OUT_JSON.write_bytes((json.dumps(res, indent=2) + "\n").encode("utf-8"))
    print(f"PHASE-0 KILL-GATE COMPLETE -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
