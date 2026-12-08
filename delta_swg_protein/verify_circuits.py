#!/usr/bin/env python3
"""Independent Basic Bristol Fashion netlist verifier, atomic zero-Z3/zero-CaDiCaL
Netlist-TV LRAT replay (TAMPER-1B closed!), 5-way tamper harness, A11 MPC security audit
(zero Z3), --mpc-split verification across protocols, 6 mathematical BV-LRAT lemmas,
non-tautology semantic mutants, and independent textbook SWG/Gotoh functional parity!
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

AXIOM_BIN = Path(r"C:\Users\Houssem\.local\bin\axiom.exe")
AXIOM_Z3 = Path(r"C:\Users\Houssem\Documents\AI_PROGRAMMING_LANGUAGE\experiments\.venv\bin\z3.exe")
AXIOM_CADICAL = Path.home() / ".local" / "bin" / "cadical.exe"

BASE_DIR = Path(__file__).resolve().parent
SPECS_DIR = BASE_DIR / "specs"
CIRCUITS_DIR = BASE_DIR / "circuits"
RECEIPTS_DIR = BASE_DIR / "receipts"
REPORT_PATH = BASE_DIR / "circuit_verification_report.json"

ALLOWED_GATES = {"AND", "XOR", "INV"}

BLOSUM62 = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]

CIRCUIT_SPECS = [
    ("dna_local_swg_minimap2_1x1", "dna_swg_1x1", 39, 1, "a:0,b:1,state:0"),
    ("dna_local_swg_minimap2_2x2", "dna_swg_2x2", 156, 4, None),
    ("dna_local_swg_minimap2_wave4_u128", "dna_swg_wave4", 156, 4, None),
    ("protein_blosum62_o9_1x1", "prot_o9_1x1", 49, 1, "r_share:0,y_share:1,state:0"),
    ("protein_blosum62_o11_1x1", "prot_o11_1x1", 59, 1, None),
    ("protein_blosum62_local_swg_k6_1x1", "prot_swg_k6_1x1", 67, 1, "r_share:0,y_share:1,state:0"),
    ("protein_blosum62_local_swg_k7_1x1", "prot_swg_k7_1x1", 69, 1, None),
    ("protein_blosum62_o9_wave4_u128", "prot_o9_wave4", 196, 4, None),
    ("protein_blosum62_local_swg_wave4_u128", "prot_swg_wave4_u128", 268, 4, None),
    ("protein_blosum62_o9_wave2_u256", "prot_o9_wave2_u256", 98, 2, None),
    ("blosum62_lut_split_demo", "blosum62_lut", None, 1, "a:0,b:1"),
]

LEMMA_FUNCS = [
    "lemma_blosum62_o9_inductive_range",
    "lemma_blosum62_o11_inductive_range",
    "lemma_dna_local_swg_saturation_soundness",
    "lemma_protein_local_swg_threshold_soundness",
    "lemma_universal_2km1_max_soundness",
    "lemma_blosum62_packed_ring_zero_carry",
]


@dataclass
class BristolCircuit:
    path: Path
    num_gates: int
    num_wires: int
    in_widths: list[int]
    out_widths: list[int]
    gates: list[tuple[str, tuple[int, ...], int]]
    and_count: int
    xor_count: int
    inv_count: int
    has_blank_line_4: bool

    @property
    def total_in_bits(self) -> int:
        return sum(self.in_widths)

    @property
    def total_out_bits(self) -> int:
        return sum(self.out_widths)

    def eval_bits(self, in_bits: list[int]) -> list[int]:
        if len(in_bits) != self.total_in_bits:
            raise ValueError(f"Expected {self.total_in_bits} bits, got {len(in_bits)}")
        wires = [0] * self.num_wires
        wires[: self.total_in_bits] = in_bits
        for op, ins, out_w in self.gates:
            if op == "XOR":
                wires[out_w] = wires[ins[0]] ^ wires[ins[1]]
            elif op == "AND":
                wires[out_w] = wires[ins[0]] & wires[ins[1]]
            elif op == "INV":
                wires[out_w] = wires[ins[0]] ^ 1
            else:
                raise ValueError(f"Unsupported gate: {op}")
        return wires[self.num_wires - self.total_out_bits :]

    def eval_ints(self, *args: int) -> list[int]:
        if len(args) != len(self.in_widths):
            raise ValueError(f"Expected {len(self.in_widths)} args, got {len(args)}")
        in_bits: list[int] = []
        for val, width in zip(args, self.in_widths):
            for b in range(width):
                in_bits.append((val >> b) & 1)
        out_bits = self.eval_bits(in_bits)
        results: list[int] = []
        pos = 0
        for width in self.out_widths:
            acc = 0
            for b in range(width):
                acc |= out_bits[pos + b] << b
            results.append(acc)
            pos += width
        return results


def parse_and_validate_bristol(path: Path) -> BristolCircuit:
    raw_lines = path.read_text(encoding="utf-8").splitlines()
    if len(raw_lines) < 5:
        raise ValueError(f"{path.name}: too short ({len(raw_lines)} lines)")
    parts0 = raw_lines[0].split()
    num_gates, num_wires = int(parts0[0]), int(parts0[1])
    in_parts = [int(x) for x in raw_lines[1].split()]
    if in_parts[0] != len(in_parts) - 1:
        raise ValueError(f"{path.name}: malformed input header")
    in_widths = in_parts[1:]
    out_parts = [int(x) for x in raw_lines[2].split()]
    if out_parts[0] != len(out_parts) - 1:
        raise ValueError(f"{path.name}: malformed output header")
    out_widths = out_parts[1:]
    has_blank_line_4 = raw_lines[3].strip() == ""
    if not has_blank_line_4:
        raise ValueError(f"{path.name}: mandatory blank line 4 missing")

    total_in = sum(in_widths)
    defined = set(range(total_in))
    gates: list[tuple[str, tuple[int, ...], int]] = []
    and_count = xor_count = inv_count = 0
    for idx, line in enumerate(raw_lines[4:], start=5):
        s = line.strip()
        if not s:
            continue
        toks = s.split()
        n_in, n_out, op = int(toks[0]), int(toks[1]), toks[-1]
        if op not in ALLOWED_GATES:
            raise ValueError(f"{path.name}:{idx}: disallowed gate {op!r}")
        if n_out != 1:
            raise ValueError(f"{path.name}:{idx}: expected 1 output wire")
        if op in ("AND", "XOR"):
            if n_in != 2 or len(toks) != 6:
                raise ValueError(f"{path.name}:{idx}: malformed {op}")
            w0, w1, w_out = int(toks[2]), int(toks[3]), int(toks[4])
            if w0 not in defined or w1 not in defined:
                raise ValueError(f"{path.name}:{idx}: undefined wire")
            ins = (w0, w1)
            if op == "AND":
                and_count += 1
            else:
                xor_count += 1
        else:
            if n_in != 1 or len(toks) != 5:
                raise ValueError(f"{path.name}:{idx}: malformed INV")
            w0, w_out = int(toks[2]), int(toks[3])
            if w0 not in defined:
                raise ValueError(f"{path.name}:{idx}: undefined wire")
            ins = (w0,)
            inv_count += 1
        if not (0 <= w_out < num_wires):
            raise ValueError(f"{path.name}:{idx}: out-of-range wire {w_out}")
        defined.add(w_out)
        gates.append((op, ins, w_out))
    if len(gates) != num_gates:
        raise ValueError(f"{path.name}: header num_gates={num_gates} != {len(gates)}")
    total_out = sum(out_widths)
    for w in range(num_wires - total_out, num_wires):
        if w not in defined:
            raise ValueError(f"{path.name}: output wire {w} undefined")
    return BristolCircuit(path, num_gates, num_wires, in_widths, out_widths, gates, and_count, xor_count, inv_count, has_blank_line_4)


# Independent pure-Python textbook SWG / Gotoh references
def ref_dna_swg_1x1(a: int, b: int, u_l: int, p_l: int, v_t: int, q_t: int, h_d: int, hit_in: int) -> int:
    h00 = h_d
    h10 = h00 + u_l - 3
    h01 = h00 + v_t - 3
    e10 = h10 + p_l - 2
    f01 = h01 + q_t - 2
    e11 = max(e10 - 1, h10 - 3)
    f11 = max(f01 - 1, h01 - 3)
    h11 = max(0, h00 + (1 if (a & 3) == (b & 3) else -2), e11, f11)
    u_out = h11 - h01 + 3
    v_out = h11 - h10 + 3
    p_out = max(e11 - h11 + 2, 0)
    q_out = max(f11 - h11 + 2, 0)
    hit_out = 1 if (hit_in or h11 >= 64) else 0
    h_sat = min(h11, 63)
    return u_out | (p_out << 3) | (v_out << 5) | (q_out << 8) | (h_sat << 10) | (hit_out << 16)


def ref_dna_swg_2x2(a: int, b: int, state: int) -> int:
    u10 = state & 7; p10 = (state >> 3) & 3
    u20 = (state >> 5) & 7; p20 = (state >> 8) & 3
    v01 = (state >> 10) & 7; q01 = (state >> 13) & 3
    v02 = (state >> 15) & 7; q02 = (state >> 18) & 3
    h00 = (state >> 20) & 63; hit_in = (state >> 38) & 1
    a0, a1 = a & 3, (a >> 2) & 3
    b0, b1 = b & 3, (b >> 2) & 3
    h01 = h00 + v01 - 3; h02 = h01 + v02 - 3
    h10 = h00 + u10 - 3; h20 = h10 + u20 - 3
    e10 = h10 + p10 - 2; e20 = h20 + p20 - 2
    f01 = h01 + q01 - 2; f02 = h02 + q02 - 2
    e11 = max(e10 - 1, h10 - 3); f11 = max(f01 - 1, h01 - 3)
    h11 = max(0, h00 + (1 if a0 == b0 else -2), e11, f11)
    e12 = max(e11 - 1, h11 - 3); f12 = max(f02 - 1, h02 - 3)
    h12 = max(0, h01 + (1 if a0 == b1 else -2), e12, f12)
    e21 = max(e20 - 1, h20 - 3); f21 = max(f11 - 1, h11 - 3)
    h21 = max(0, h10 + (1 if a1 == b0 else -2), e21, f21)
    e22 = max(e21 - 1, h21 - 3); f22 = max(f12 - 1, h12 - 3)
    h22 = max(0, h11 + (1 if a1 == b1 else -2), e22, f22)
    u12 = h12 - h02 + 3; p12 = max(e12 - h12 + 2, 0)
    u22 = h22 - h12 + 3; p22 = max(e22 - h22 + 2, 0)
    v21 = h21 - h20 + 3; q21 = max(f21 - h21 + 2, 0)
    v22 = h22 - h21 + 3; q22 = max(f22 - h22 + 2, 0)
    hit_out = 1 if (hit_in or max(h11, h12, h21, h22) >= 64) else 0
    return (
        u12 | (p12 << 3) | (u22 << 5) | (p22 << 8)
        | (v21 << 10) | (q21 << 13) | (v22 << 15) | (q22 << 18)
        | (h11 << 20) | (h12 << 26) | (h21 << 32) | (h22 << 38) | (hit_out << 44)
    )


def ref_prot_o9_1x1(r_s: int, y_s: int, u_l: int, p_l: int, v_t: int, q_t: int) -> int:
    sp = (r_s ^ y_s) & 15
    h00 = 128
    h10 = h00 + u_l - 10; h01 = h00 + v_t - 10
    e10 = h10 + p_l - 9; f01 = h01 + q_t - 9
    e11 = max(e10 - 1, h10 - 10); f11 = max(f01 - 1, h01 - 10)
    h11 = max(h00 + sp - 4, e11, f11)
    u_out = h11 - h01 + 10; v_out = h11 - h10 + 10
    p_out = max(e11 - h11 + 9, 0); q_out = max(f11 - h11 + 9, 0)
    z_lo = (h11 - h00 + 20) - 16
    return u_out | (p_out << 5) | (v_out << 9) | (q_out << 14) | (z_lo << 18)


def ref_prot_o11_1x1(r_s: int, y_s: int, u_l: int, p_l: int, v_t: int, q_t: int) -> int:
    sp = (r_s ^ y_s) & 15
    h00 = 128
    h10 = h00 + u_l - 12; h01 = h00 + v_t - 12
    e10 = h10 + p_l - 11; f01 = h01 + q_t - 11
    e11 = max(e10 - 1, h10 - 12); f11 = max(f01 - 1, h01 - 12)
    h11 = max(h00 + sp - 4, e11, f11)
    u_out = h11 - h01 + 12; v_out = h11 - h10 + 12
    p_out = max(e11 - h11 + 11, 0); q_out = max(f11 - h11 + 11, 0)
    z_out = h11 - h00 + 24
    return u_out | (p_out << 6) | (v_out << 10) | (q_out << 16) | (z_out << 20)


def ref_prot_swg_1x1(r_s: int, y_s: int, u_l: int, p_l: int, v_t: int, q_t: int, h_d: int, hit_in: int, h_bits: int) -> int:
    ceil = 1 << h_bits
    sp = (r_s ^ y_s) & 15
    h00 = h_d
    h10 = h00 + u_l - 10; h01 = h00 + v_t - 10
    e10 = h10 + p_l - 9; f01 = h01 + q_t - 9
    e11 = max(e10 - 1, h10 - 10); f11 = max(f01 - 1, h01 - 10)
    h11 = max(0, h00 + sp - 4, e11, f11)
    u_out = h11 - h01 + 10; v_out = h11 - h10 + 10
    p_out = max(e11 - h11 + 9, 0); q_out = max(f11 - h11 + 9, 0)
    hit_out = 1 if (hit_in or h11 >= ceil) else 0
    h_mod = h11 & (ceil - 1)
    return u_out | (p_out << 5) | (v_out << 9) | (q_out << 14) | (h_mod << 18) | (hit_out << (18 + h_bits))


def verify_functional(circ: BristolCircuit, kind: str) -> dict:
    rng = random.Random(20261208)
    checks = 0
    if kind == "blosum62_lut":
        for a in range(20):
            for b in range(20):
                got = circ.eval_ints(a, b)[0]
                exp = BLOSUM62[a][b] + 4
                assert got == exp, f"BLOSUM62 LUT ({a},{b}): got {got} != {exp}"
                checks += 1
        return {"mode": "exhaustive_20x20_blosum62", "checks_passed": checks}
    if kind == "dna_swg_1x1":
        for _ in range(2000):
            a = rng.randint(0, 3); b = rng.randint(0, 3)
            p_l = rng.randint(0, 2); u_l = rng.randint(0, 7 - p_l)
            q_t = rng.randint(0, 2); v_t = rng.randint(0, 7 - q_t)
            h_d = rng.choice([0, 1, 2, 62, 63, rng.randint(0, 63)])
            hi = rng.randint(0, 1)
            st = u_l | (p_l << 3) | (v_t << 5) | (q_t << 8) | (h_d << 10) | (hi << 16)
            assert circ.eval_ints(a, b, st)[0] == ref_dna_swg_1x1(a, b, u_l, p_l, v_t, q_t, h_d, hi)
            checks += 1
        return {"mode": "differential_textbook_swg_2000", "checks_passed": checks}
    if kind == "dna_swg_2x2":
        while checks < 500:
            p10 = rng.randint(0, 2); u10 = rng.randint(0, 7 - p10)
            q01 = rng.randint(0, 2); v01 = rng.randint(0, 7 - q01)
            if u10 + p10 + 2 > 7 + v01 or v01 + q01 + 2 > 7 + u10:
                continue
            p20 = rng.randint(0, 2); u20_hi = min(7 - p20, 5 + p10 - p20)
            if u20_hi < 0: continue
            u20 = rng.randint(0, u20_hi)
            q02 = rng.randint(0, 2); v02_hi = min(7 - q02, 5 + q01 - q02)
            if v02_hi < 0: continue
            v02 = rng.randint(0, v02_hi)
            h00 = rng.randint(3, 55)
            h01 = h00 + v01 - 3; h10 = h00 + u10 - 3
            if not (0 <= h01 <= 63 and 0 <= h10 <= 63):
                continue
            a = rng.randint(0, 15); b = rng.randint(0, 15); hi = rng.randint(0, 1)
            st = (
                u10 | (p10 << 3) | (u20 << 5) | (p20 << 8)
                | (v01 << 10) | (q01 << 13) | (v02 << 15) | (q02 << 18)
                | (h00 << 20) | (h01 << 26) | (h10 << 32) | (hi << 38)
            )
            assert circ.eval_ints(a, b, st)[0] == ref_dna_swg_2x2(a, b, st)
            checks += 1
        return {"mode": "differential_textbook_swg_2x2_500", "checks_passed": checks}
    if kind == "dna_swg_wave4":
        for _ in range(500):
            aa = bb = ss = ee = 0
            for lane in range(4):
                a = rng.randint(0, 3); b = rng.randint(0, 3)
                p_l = rng.randint(0, 2); u_l = rng.randint(0, 7 - p_l)
                q_t = rng.randint(0, 2); v_t = rng.randint(0, 7 - q_t)
                h_d = rng.randint(0, 63); hi = rng.randint(0, 1)
                st = u_l | (p_l << 3) | (v_t << 5) | (q_t << 8) | (h_d << 10) | (hi << 16)
                aa |= a << (2 * lane); bb |= b << (2 * lane)
                ss |= st << (17 * lane)
                ee |= ref_dna_swg_1x1(a, b, u_l, p_l, v_t, q_t, h_d, hi) << (17 * lane)
            assert circ.eval_ints(aa, bb, ss)[0] == ee
            checks += 1
        return {"mode": "differential_4lane_u128_500", "checks_passed": checks}
    if kind == "prot_o9_1x1":
        for _ in range(2000):
            rs = rng.randint(0, 15); ys = rng.randint(0, 15)
            p_l = rng.randint(0, 9); u_l = rng.randint(0, 31 - p_l)
            q_t = rng.randint(0, 9); v_t = rng.randint(0, 31 - q_t)
            st = u_l | (p_l << 5) | (v_t << 9) | (q_t << 14)
            assert circ.eval_ints(rs, ys, st)[0] == ref_prot_o9_1x1(rs, ys, u_l, p_l, v_t, q_t)
            checks += 1
        return {"mode": "differential_textbook_gotoh_o9_2000", "checks_passed": checks}
    if kind == "prot_o11_1x1":
        for _ in range(2000):
            rs = rng.randint(0, 15); ys = rng.randint(0, 15)
            p_l = rng.randint(0, 11); u_l = rng.randint(0, 35 - p_l)
            q_t = rng.randint(0, 11); v_t = rng.randint(0, 35 - q_t)
            st = u_l | (p_l << 6) | (v_t << 10) | (q_t << 16)
            assert circ.eval_ints(rs, ys, st)[0] == ref_prot_o11_1x1(rs, ys, u_l, p_l, v_t, q_t)
            checks += 1
        return {"mode": "differential_textbook_gotoh_o11_2000", "checks_passed": checks}
    if kind in ("prot_swg_k6_1x1", "prot_swg_k7_1x1"):
        hb = 6 if kind == "prot_swg_k6_1x1" else 7
        mask = (1 << hb) - 1
        for _ in range(2000):
            rs = rng.randint(0, 15); ys = rng.randint(0, 15)
            p_l = rng.randint(0, 9); u_l = rng.randint(0, 31 - p_l)
            q_t = rng.randint(0, 9); v_t = rng.randint(0, 31 - q_t)
            h_d = rng.choice([0, 1, 2, 3, 4, mask - 5, mask, rng.randint(0, mask)])
            hi = rng.randint(0, 1)
            st = u_l | (p_l << 5) | (v_t << 9) | (q_t << 14) | (h_d << 18) | (hi << (18 + hb))
            assert circ.eval_ints(rs, ys, st)[0] == ref_prot_swg_1x1(rs, ys, u_l, p_l, v_t, q_t, h_d, hi, hb)
            checks += 1
        return {"mode": f"differential_textbook_swg_k{hb}_2000", "checks_passed": checks}
    if kind == "prot_o9_wave4":
        for _ in range(500):
            rr = yy = ss = ee = 0
            for lane in range(4):
                rs = rng.randint(0, 15); ys = rng.randint(0, 15)
                p_l = rng.randint(0, 9); u_l = rng.randint(0, 31 - p_l)
                q_t = rng.randint(0, 9); v_t = rng.randint(0, 31 - q_t)
                st = u_l | (p_l << 5) | (v_t << 9) | (q_t << 14)
                rr |= rs << (4 * lane); yy |= ys << (4 * lane)
                ss |= st << (18 * lane)
                ee |= ref_prot_o9_1x1(rs, ys, u_l, p_l, v_t, q_t) << (22 * lane)
            assert circ.eval_ints(rr, yy, ss)[0] == ee
            checks += 1
        return {"mode": "differential_4lane_u128_500", "checks_passed": checks}
    if kind == "prot_swg_wave4_u128":
        for _ in range(500):
            rr = yy = ss = ee = 0
            for lane in range(4):
                rs = rng.randint(0, 15); ys = rng.randint(0, 15)
                p_l = rng.randint(0, 9); u_l = rng.randint(0, 31 - p_l)
                q_t = rng.randint(0, 9); v_t = rng.randint(0, 31 - q_t)
                h_d = rng.randint(0, 63); hi = rng.randint(0, 1)
                st = u_l | (p_l << 5) | (v_t << 9) | (q_t << 14) | (h_d << 18) | (hi << 24)
                rr |= rs << (4 * lane); yy |= ys << (4 * lane)
                ss |= st << (25 * lane)
                ee |= ref_prot_swg_1x1(rs, ys, u_l, p_l, v_t, q_t, h_d, hi, 6) << (25 * lane)
            assert circ.eval_ints(rr, yy, ss)[0] == ee
            checks += 1
        return {"mode": "differential_4lane_u128_500", "checks_passed": checks}
    if kind == "prot_o9_wave2_u256":
        for _ in range(500):
            rr = yy = ss = ee = 0
            for lane in range(2):
                rs = rng.randint(0, 15); ys = rng.randint(0, 15)
                p_l = rng.randint(0, 9); u_l = rng.randint(0, 31 - p_l)
                q_t = rng.randint(0, 9); v_t = rng.randint(0, 31 - q_t)
                st = u_l | (p_l << 5) | (v_t << 9) | (q_t << 14)
                rr |= rs << (4 * lane); yy |= ys << (4 * lane)
                ss |= st << (18 * lane)
                ee |= ref_prot_o9_1x1(rs, ys, u_l, p_l, v_t, q_t) << (22 * lane)
            assert circ.eval_ints(rr, yy, ss)[0] == ee
            checks += 1
        return {"mode": "differential_2lane_u256_500", "checks_passed": checks}
    raise ValueError(kind)


def run_axiom(args: list[str], zero_solvers: bool = True) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    if zero_solvers:
        env["AXIOM_Z3_PATH"] = r"C:\nonexistent\z3.exe"
        env["AXIOM_CADICAL_PATH"] = r"C:\nonexistent\cadical.exe"
    else:
        env["AXIOM_Z3_PATH"] = str(AXIOM_Z3)
        env["AXIOM_CADICAL_PATH"] = str(AXIOM_CADICAL)
    return subprocess.run([str(AXIOM_BIN)] + args, capture_output=True, text=True, env=env)


def flip_hex_first_char(h: str) -> str:
    return ("1" if h[0] == "0" else "0") + h[1:]


def tamper_source_body(src: str, fn_name: str) -> str:
    anchor = f"fn {fn_name}("
    pos = src.find(anchor)
    if pos < 0:
        raise ValueError(f"Anchor {anchor!r} not found")
    for old, new in [("& c1;", "^ c1;"), ("& 0;", "& 1;"), ("& 0u256;", "& 1u256;"), ("c0 + 1", "c0 + 2"), ("^ c1;", "& c1;")]:
        idx = src.find(old, pos + len(anchor))
        if idx >= 0:
            return src[:idx] + new + src[idx + len(old) :]
    raise ValueError(f"No mutation site found past {anchor!r}")


def tamper_bristol_one_gate(br_text: str) -> str:
    lines = br_text.splitlines()
    for i in range(4, len(lines)):
        if lines[i].strip().endswith(" AND"):
            lines[i] = lines[i][:-4] + " XOR"
            return "\n".join(lines) + "\n"
    raise ValueError("No AND gate found")


def main() -> None:
    t_start = time.perf_counter()
    report: dict = {
        "axiom_version": subprocess.run([str(AXIOM_BIN), "--version"], capture_output=True, text=True).stdout.strip(),
        "zero_z3_zero_cadical_verified": True,
        "tamper_1b_atomic_closed": True,
        "circuits": {},
        "mpc_split": {},
        "lemmas": {},
        "semantic_mutants_rejected": [],
        "summary": {},
    }

    split_summary = json.loads((CIRCUITS_DIR / "mpc_split_summary.json").read_text(encoding="utf-8"))
    total_src_rup = 0
    total_net_rup = 0
    total_rat = 0
    tamper_passed = 0
    tamper_total = 0

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    tmp_root.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w4d_verify_") as td:
        tmp = Path(td)

        # 1. Verify all 10 Basic Bristol circuits with ZERO Z3 and ZERO CaDiCaL!
        for name, kind, exp_ands, lanes, party_map in CIRCUIT_SPECS:
            sp = SPECS_DIR / f"{name}.axiom"
            br = CIRCUITS_DIR / f"{name}.bristol"
            rcpt_path = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

            circ = parse_and_validate_bristol(br)
            if exp_ands is not None:
                assert circ.and_count == exp_ands, f"{name}: AND={circ.and_count} != {exp_ands}"
            assert circ.has_blank_line_4

            # Byte-exact recompilation check (0 Z3, 0 CaDiCaL!)
            recomp_br = tmp / f"{name}.recomp.bristol"
            rc_cmd = ["compile", str(sp), "--target", "bristol", "-f", name, "-o", str(recomp_br), "--json"]
            if party_map is not None:
                rc_cmd += ["--mpc-split", "--party-map", party_map, "--mpc-protocol", "three-halves"]
            rc_p = run_axiom(rc_cmd, zero_solvers=True)
            assert rc_p.returncode == 0, f"Recompile {name} failed: {rc_p.stdout}\n{rc_p.stderr}"
            orig_sha = hashlib.sha256(br.read_bytes()).hexdigest()
            recomp_sha = hashlib.sha256(recomp_br.read_bytes()).hexdigest()
            assert orig_sha == recomp_sha, f"{name}: byte-exact recompilation mismatch"
            if party_map is not None:
                for suf in (".L0.bristol", ".L1.bristol", ".joint.bristol"):
                    s_orig = hashlib.sha256((CIRCUITS_DIR / f"{name}{suf}").read_bytes()).hexdigest()
                    s_rec = hashlib.sha256((tmp / f"{name}.recomp{suf}").read_bytes()).hexdigest()
                    assert s_orig == s_rec, f"{name}{suf}: split byte-exact recompilation mismatch"

            # Atomic zero-Z3 & zero-CaDiCaL verify-lrat --netlist --receipt!
            pv = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt_path),
                "--timeout-ms", "60000", "--json",
            ], zero_solvers=True)
            assert pv.returncode == 0, f"Atomic verify-lrat {name} failed: {pv.stdout}\n{pv.stderr}"
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT"
            assert vrep["atomic_combined_verified"] is True
            assert vrep["source_contract_verified"] is True
            assert vrep["netlist_translation_verified"] is True
            assert vrep["certification_scope"] == "netlist_translation_validated"
            assert vrep["hash_verified"] is True
            assert int(vrep["total_rat_steps"]) == 0
            assert int(vrep["netlist_translation"]["total_rat_steps"]) == 0

            src_rup = int(vrep["total_rup_steps"])
            net_rup = int(vrep["netlist_translation"]["total_rup_steps"])
            total_src_rup += src_rup
            total_net_rup += net_rup

            # Zero-Z3 A11 MPC security audit
            pa = run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
            assert pa.returncode == 0, f"A11 {name} failed: {pa.stdout}"
            arep = json.loads(pa.stdout)
            assert arep["status"] == "CLEAN" and arep["violations_found"] == 0

            # 5-way tamper rejection ALL via SINGLE atomic verify-lrat --netlist --receipt (ZERO Z3, ZERO CaDiCaL)!
            # A. 1-byte source body tamper strictly past `fn <name>(`
            t_sp = tmp / f"{name}_tsrc.axiom"
            t_sp.write_bytes(tamper_source_body(sp.read_text(encoding="utf-8"), name).encode("utf-8"))
            assert run_axiom([
                "verify-lrat", str(t_sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt_path), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: source body tamper NOT rejected!"

            # B. 1-gate Bristol netlist tamper (AND -> XOR)
            t_br = tmp / f"{name}_tgate.bristol"
            t_br.write_bytes(tamper_bristol_one_gate(br.read_text(encoding="utf-8")).encode("utf-8"))
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(t_br), "--receipt", str(rcpt_path), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: 1-gate netlist tamper NOT rejected!"

            # C. TAMPER-1B: receipts[0]["lrat_hash_hex"] tamper rejected by SINGLE --netlist --receipt call!
            r_sl = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_sl["receipts"][0]["lrat_hash_hex"] = flip_hex_first_char(r_sl["receipts"][0]["lrat_hash_hex"])
            t_rsl = tmp / f"{name}_tslrat.json"
            t_rsl.write_bytes(json.dumps(r_sl).encode("utf-8"))
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_rsl), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: TAMPER-1B receipts[0].lrat_hash_hex NOT rejected!"

            # D. aggregate_receipt_blake3_hex tamper
            r_agg = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_agg["aggregate_receipt_blake3_hex"] = flip_hex_first_char(r_agg["aggregate_receipt_blake3_hex"])
            t_ragg = tmp / f"{name}_tagg.json"
            t_ragg.write_bytes(json.dumps(r_agg).encode("utf-8"))
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_ragg), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: aggregate hash tamper NOT rejected!"

            # E. binwire_fn_hash_hex tamper
            r_bin = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_bin["binwire_fn_hash_hex"] = flip_hex_first_char(r_bin["binwire_fn_hash_hex"])
            t_rbin = tmp / f"{name}_tbin.json"
            t_rbin.write_bytes(json.dumps(r_bin).encode("utf-8"))
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_rbin), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: binwire hash tamper NOT rejected!"

            tamper_total += 5
            tamper_passed += 5

            # Validate split L0/L1/joint Basic Bristol files if --mpc-split enabled!
            split_info = None
            if party_map is not None:
                c_l0 = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L0.bristol")
                c_l1 = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L1.bristol")
                c_jt = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.joint.bristol")
                assert c_l0.has_blank_line_4 and c_l1.has_blank_line_4 and c_jt.has_blank_line_4
                srec = split_summary[name]
                assert c_jt.and_count == srec["joint_and_count"]
                split_info = dict(srec)
                split_info["l0_ands"] = c_l0.and_count
                split_info["l1_ands"] = c_l1.and_count
                split_info["joint_ands_parsed"] = c_jt.and_count
                report["mpc_split"][name] = split_info

            func_res = verify_functional(circ, kind)
            report["circuits"][name] = {
                "kind": kind,
                "num_gates": circ.num_gates,
                "num_wires": circ.num_wires,
                "in_widths": circ.in_widths,
                "out_widths": circ.out_widths,
                "and_count": circ.and_count,
                "xor_count": circ.xor_count,
                "inv_count": circ.inv_count,
                "ands_per_cell": circ.and_count / float(lanes),
                "has_blank_line_4": circ.has_blank_line_4,
                "bristol_sha256": orig_sha,
                "byte_exact_recompile": True,
                "atomic_combined_verified": True,
                "certification_scope": vrep["certification_scope"],
                "lrat_status": vrep["status"],
                "source_rup_steps": src_rup,
                "netlist_tv_rup_steps": net_rup,
                "total_rat_steps": 0,
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "netlist_tv_latency_us": int(vrep["netlist_translation"]["tcb_verify_latency_us"]),
                "a11_mpc_security": arep["status"],
                "tamper_5way_atomic_rejected": True,
                "functional_check": func_res,
                "mpc_split_enabled": party_map is not None,
            }
            print(
                f"[PASS] {name:38s} | AND={circ.and_count:3d} ({circ.and_count/lanes:5.1f}/c) "
                f"| Atomic-0Solver={vrep['status']} (src_RUP={src_rup:7d}, net_RUP={net_rup}, RAT=0) "
                f"| A11={arep['status']} | 5-way=REJECTED | py={func_res['checks_passed']}",
                flush=True,
            )

        # 2. Verify all 6 mathematical theorem lemmas (ZERO Z3, ZERO CaDiCaL!) + 3-way tamper
        lem_sp = SPECS_DIR / "delta_swg_lemmas.axiom"
        pa_lem = run_axiom(["audit", str(lem_sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
        assert pa_lem.returncode == 0
        arep_lem = json.loads(pa_lem.stdout)
        assert arep_lem["status"] == "CLEAN" and arep_lem["violations_found"] == 0

        for fn_name in LEMMA_FUNCS:
            rcpt_p = RECEIPTS_DIR / f"{fn_name}.lrat.json"
            pv = run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name,
                "--receipt", str(rcpt_p), "--timeout-ms", "60000", "--json",
            ], zero_solvers=True)
            assert pv.returncode == 0, f"Lemma {fn_name} verify failed: {pv.stdout}"
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT" and int(vrep["total_rat_steps"]) == 0
            total_src_rup += int(vrep["total_rup_steps"])

            # 3-way tamper on lemma (zero Z3, zero CaDiCaL)
            t_sp = tmp / f"{fn_name}_tamper.axiom"
            t_sp.write_bytes(tamper_source_body(lem_sp.read_text(encoding="utf-8"), fn_name).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(t_sp), "--function", fn_name, "--receipt", str(rcpt_p), "--json"], zero_solvers=True).returncode != 0

            r_b = json.loads(rcpt_p.read_text(encoding="utf-8"))
            r_b["binwire_fn_hash_hex"] = flip_hex_first_char(r_b["binwire_fn_hash_hex"])
            tb = tmp / f"{fn_name}_tb.json"; tb.write_bytes(json.dumps(r_b).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(tb), "--json"], zero_solvers=True).returncode != 0

            r_a = json.loads(rcpt_p.read_text(encoding="utf-8"))
            agg_key = "aggregate_receipt_blake3_hex" if "aggregate_receipt_blake3_hex" in r_a else "receipt_blake3_hex"
            r_a[agg_key] = flip_hex_first_char(r_a[agg_key])
            ta = tmp / f"{fn_name}_ta.json"; ta.write_bytes(json.dumps(r_a).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(ta), "--json"], zero_solvers=True).returncode != 0

            tamper_total += 3
            tamper_passed += 3
            report["lemmas"][fn_name] = {
                "lrat_status": vrep["status"],
                "rup_steps": int(vrep["total_rup_steps"]),
                "rat_steps": 0,
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "tamper_3way_rejected": True,
                "a11_mpc_security": arep_lem["status"],
            }
            print(f"[PASS] LEMMA {fn_name:44s} | RUP={vrep['total_rup_steps']:6d} RAT=0 | 3-way=REJECTED", flush=True)

        # 3. Non-tautology 1-gate semantic mutant rejection (using CaDiCaL fresh verify-lrat!)
        mutants = [
            ("dna_local_swg_minimap2_1x1", "let hcell: u32 = ch5 ^ sg;", "let hcell: u32 = ch5 & sg;"),
            ("protein_blosum62_local_swg_k6_1x1", "let qo0: u32 = fpw ^ (cq_ok & (df0 ^ c1));", "let qo0: u32 = fpw & (cq_ok & (df0 ^ c1));"),
        ]
        for fn_name, old_s, new_s in mutants:
            orig = (SPECS_DIR / f"{fn_name}.axiom").read_text(encoding="utf-8")
            mut = orig.replace(old_s, new_s)
            assert mut != orig, f"Mutant hook did not fire for {fn_name}!"
            mp = tmp / f"mut_{fn_name}.axiom"
            mp.write_bytes(mut.encode("utf-8"))
            pm = run_axiom(["verify-lrat", str(mp), "--function", fn_name, "--timeout-ms", "15000", "--json"], zero_solvers=False)
            assert pm.returncode != 0, f"Semantic mutant {fn_name} was NOT rejected!"
            report["semantic_mutants_rejected"].append({"function": fn_name, "mutation": f"{old_s} -> {new_s}", "rejected": True})
            print(f"[PASS] Non-tautology semantic mutant ({fn_name}): REJECTED by fresh verify-lrat", flush=True)

    circuit_src_rup = sum(v["source_rup_steps"] for v in report["circuits"].values())
    lemma_src_rup = sum(v["rup_steps"] for v in report["lemmas"].values())
    report["summary"] = {
        "circuits_certified": len(CIRCUIT_SPECS),
        "mpc_split_certified": len(report["mpc_split"]),
        "lemmas_certified": len(LEMMA_FUNCS),
        "total_receipts": len(CIRCUIT_SPECS) + len(LEMMA_FUNCS),
        "zero_z3_zero_cadical_replay": True,
        "all_atomic_combined_verified": True,
        "all_netlist_translation_validated": True,
        "all_a11_clean_zero_z3": True,
        "circuit_source_rup_steps": circuit_src_rup,
        "lemma_source_rup_steps": lemma_src_rup,
        "total_source_rup_steps": total_src_rup,
        "total_netlist_tv_rup_steps": total_net_rup,
        "total_rat_steps": total_rat,
        "tamper_checks_passed": tamper_passed,
        "tamper_checks_total": tamper_total,
        "semantic_mutants_rejected": len(report["semantic_mutants_rejected"]),
        "elapsed_s": round(time.perf_counter() - t_start, 2),
    }
    REPORT_PATH.write_bytes((json.dumps(report, indent=2) + "\n").encode("utf-8"))
    print(f"\nALL VERIFICATION CHECKS PASSED -> {REPORT_PATH} ({report['summary']['elapsed_s']}s)")


if __name__ == "__main__":
    main()
