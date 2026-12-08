#!/usr/bin/env python3
"""Independent Basic Bristol Fashion netlist verifier, Netlist-TV LRAT replay,
4-way tamper harness (source body, 1-gate netlist, binwire hash, aggregate hash),
A11 MPC security audit (zero-Z3), and exhaustive/differential Gotoh functional check.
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

CIRCUIT_SPECS = [
    ("delta_gotoh_affine1_1x1", "affine1", "1x1", 18),
    ("delta_gotoh_minimap2_1x1", "minimap2", "1x1", 26),
    ("delta_gotoh_bwamem_1x1", "bwamem", "1x1", 40),
    ("delta_gotoh_affine1_2x2", "affine1", "2x2", 72),
    ("delta_gotoh_minimap2_2x2", "minimap2", "2x2", 104),
    ("delta_gotoh_bwamem_2x2", "bwamem", "2x2", 160),
    ("delta_gotoh_minimap2_wave4_u128", "minimap2", "wave4_u128", 104),
    ("delta_gotoh_bwamem_wave4_u128", "bwamem", "wave4_u128", 160),
]

LEMMA_FUNCS = [
    "lemma_inductive_range_invariant_affine1",
    "lemma_inductive_range_invariant_minimap2",
    "lemma_inductive_range_invariant_bwamem",
    "lemma_zero_gate_banded_boundary_all3",
    "lemma_semiglobal_telescoping_all3",
]

MATRIX_PARAMS = {
    "affine1": (1, -1, 1, 1, 3, 1, 5, 3, 0),   # M, lo, o, e, w_u, w_p, max_u, sp_lo, z_shift
    "minimap2": (1, -2, 2, 1, 3, 2, 7, 4, 4),  # Z_lo = Z - 4
    "bwamem": (1, -4, 6, 1, 4, 3, 15, 10, 8),  # Z_lo = Z - 8
}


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
        raise ValueError(f"{path.name}: malformed input header: {raw_lines[1]}")
    in_widths = in_parts[1:]

    out_parts = [int(x) for x in raw_lines[2].split()]
    if out_parts[0] != len(out_parts) - 1:
        raise ValueError(f"{path.name}: malformed output header: {raw_lines[2]}")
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
            raise ValueError(f"{path.name}:{idx}: expected 1 output wire, got {n_out}")
        if op in ("AND", "XOR"):
            if n_in != 2 or len(toks) != 6:
                raise ValueError(f"{path.name}:{idx}: malformed {op} gate")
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
                raise ValueError(f"{path.name}:{idx}: malformed INV gate")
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

    return BristolCircuit(
        path=path,
        num_gates=num_gates,
        num_wires=num_wires,
        in_widths=in_widths,
        out_widths=out_widths,
        gates=gates,
        and_count=and_count,
        xor_count=xor_count,
        inv_count=inv_count,
        has_blank_line_4=has_blank_line_4,
    )


def ref_gotoh_1x1(matrix: str, a: int, b: int, u_l: int, p_l: int, v_t: int, q_t: int) -> int:
    M, lo, o, e, w_u, w_p, _, _, z_shift = MATRIX_PARAMS[matrix]
    q = o + e
    # Pure textbook Gotoh H, E, F starting from H[0,0] = 100
    h00 = 100
    h01 = h00 + v_t - q
    h10 = h00 + u_l - q
    e10 = h10 + p_l - o
    f01 = h01 + q_t - o
    e11 = max(e10 - e, h10 - q)
    f11 = max(f01 - e, h01 - q)
    h11 = max(h00 + (M if (a & 3) == (b & 3) else lo), e11, f11)
    u_out = h11 - h01 + q
    v_out = h11 - h10 + q
    p_out = max(e11 - h11 + o, 0)
    q_out = max(f11 - h11 + o, 0)
    z_out = (h11 - h00 + 2 * q) - z_shift
    w_ep = w_u + w_p
    return u_out | (p_out << w_u) | (v_out << w_ep) | (q_out << (w_ep + w_u)) | (z_out << (2 * w_ep))


def ref_gotoh_2x2(matrix: str, a: int, b: int, state: int) -> int:
    M, lo, o, e, w_u, w_p, _, _, z_shift = MATRIX_PARAMS[matrix]
    q = o + e
    w_ep = w_u + w_p
    mu = (1 << w_u) - 1
    mp = (1 << w_p) - 1
    u10 = state & mu
    p10 = (state >> w_u) & mp
    u20 = (state >> w_ep) & mu
    p20 = (state >> (w_ep + w_u)) & mp
    v01 = (state >> (2 * w_ep)) & mu
    q01 = (state >> (2 * w_ep + w_u)) & mp
    v02 = (state >> (3 * w_ep)) & mu
    q02 = (state >> (3 * w_ep + w_u)) & mp

    a0, a1 = a & 3, (a >> 2) & 3
    b0, b1 = b & 3, (b >> 2) & 3
    h00 = 200
    h01 = h00 + v01 - q
    h02 = h01 + v02 - q
    h10 = h00 + u10 - q
    h20 = h10 + u20 - q
    e10 = h10 + p10 - o
    e20 = h20 + p20 - o
    f01 = h01 + q01 - o
    f02 = h02 + q02 - o

    e11 = max(e10 - e, h10 - q)
    f11 = max(f01 - e, h01 - q)
    h11 = max(h00 + (M if a0 == b0 else lo), e11, f11)

    e12 = max(e11 - e, h11 - q)
    f12 = max(f02 - e, h02 - q)
    h12 = max(h01 + (M if a0 == b1 else lo), e12, f12)

    e21 = max(e20 - e, h20 - q)
    f21 = max(f11 - e, h11 - q)
    h21 = max(h10 + (M if a1 == b0 else lo), e21, f21)

    e22 = max(e21 - e, h21 - q)
    f22 = max(f12 - e, h12 - q)
    h22 = max(h11 + (M if a1 == b1 else lo), e22, f22)

    u12 = h12 - h02 + q
    p12 = max(e12 - h12 + o, 0)
    u22 = h22 - h12 + q
    p22 = max(e22 - h22 + o, 0)
    v21 = h21 - h20 + q
    q21 = max(f21 - h21 + o, 0)
    v22 = h22 - h21 + q
    q22 = max(f22 - h22 + o, 0)
    z11 = (h11 - h00 + 2 * q) - z_shift
    z22 = (h22 - h11 + 2 * q) - z_shift
    w_z = 3 if matrix in ("affine1", "bwamem") else 2
    return (
        u12
        | (p12 << w_u)
        | (u22 << w_ep)
        | (p22 << (w_ep + w_u))
        | (v21 << (2 * w_ep))
        | (q21 << (2 * w_ep + w_u))
        | (v22 << (3 * w_ep))
        | (q22 << (3 * w_ep + w_u))
        | (z11 << (4 * w_ep))
        | (z22 << (4 * w_ep + w_z))
    )


def verify_functional(circ: BristolCircuit, matrix: str, kind: str) -> dict:
    M, lo, o, e, w_u, w_p, max_u, _, _ = MATRIX_PARAMS[matrix]
    w_ep = w_u + w_p
    rng = random.Random(20261207)
    checks = 0
    if kind == "1x1":
        # Exhaustive over ALL valid (u_l, p_l, v_t, q_t) states x match/mismatch!
        for a, b in ((0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (1, 2), (2, 3), (3, 0)):
            if matrix == "bwamem" and (a, b) not in ((0, 0), (0, 1)):
                # Test all 16,562 (u,p,v,q) for both match & mismatch + 1,000 random base pairs
                continue
            for u_l in range(max_u + 1):
                for p_l in range(o + 1):
                    if u_l + p_l > max_u:
                        continue
                    for v_t in range(max_u + 1):
                        for q_t in range(o + 1):
                            if v_t + q_t > max_u:
                                continue
                            state = u_l | (p_l << w_u) | (v_t << w_ep) | (q_t << (w_ep + w_u))
                            got = circ.eval_ints(a, b, state)[0]
                            exp = ref_gotoh_1x1(matrix, a, b, u_l, p_l, v_t, q_t)
                            if got != exp:
                                raise AssertionError(f"{circ.path.name}: a={a} b={b} state={state} got={got} != exp={exp}")
                            checks += 1
        if matrix == "bwamem":
            for _ in range(1000):
                a = rng.randint(0, 3)
                b = rng.randint(0, 3)
                p_l = rng.randint(0, o); u_l = rng.randint(0, max_u - p_l)
                q_t = rng.randint(0, o); v_t = rng.randint(0, max_u - q_t)
                state = u_l | (p_l << w_u) | (v_t << w_ep) | (q_t << (w_ep + w_u))
                assert circ.eval_ints(a, b, state)[0] == ref_gotoh_1x1(matrix, a, b, u_l, p_l, v_t, q_t)
                checks += 1
        mode = "exhaustive" if matrix != "bwamem" else "exhaustive_state_space_plus_1k_bases"
    elif kind == "2x2":
        # Generate 500 valid 2x2 boundary states satisfying the inductive invariant!
        while checks < 500:
            p10 = rng.randint(0, o); u10 = rng.randint(0, max_u - p10)
            q01 = rng.randint(0, o); v01 = rng.randint(0, max_u - q01)
            if u10 + p10 + o > max_u + v01 or v01 + q01 + o > max_u + u10:
                continue
            p20 = rng.randint(0, o)
            u20_hi = min(max_u - p20, max_u - o + p10 - p20)
            if u20_hi < 0:
                continue
            u20 = rng.randint(0, u20_hi)
            q02 = rng.randint(0, o)
            v02_hi = min(max_u - q02, max_u - o + q01 - q02)
            if v02_hi < 0:
                continue
            v02 = rng.randint(0, v02_hi)
            a = rng.randint(0, 15)
            b = rng.randint(0, 15)
            state = (
                u10 | (p10 << w_u) | (u20 << w_ep) | (p20 << (w_ep + w_u))
                | (v01 << (2 * w_ep)) | (q01 << (2 * w_ep + w_u))
                | (v02 << (3 * w_ep)) | (q02 << (3 * w_ep + w_u))
            )
            got = circ.eval_ints(a, b, state)[0]
            exp = ref_gotoh_2x2(matrix, a, b, state)
            if got != exp:
                raise AssertionError(f"{circ.path.name}: mismatch got={got} != exp={exp}")
            checks += 1
        mode = "differential_textbook_gotoh_2x2_500"
    elif kind == "wave4_u128":
        lane_in_w = 2 * w_ep
        lane_out_w = 2 * w_ep + (2 if matrix == "minimap2" else 3)
        for _ in range(500):
            a_all = b_all = st_all = exp_all = 0
            for lane in range(4):
                al = rng.randint(0, 3); bl = rng.randint(0, 3)
                p_l = rng.randint(0, o); u_l = rng.randint(0, max_u - p_l)
                q_t = rng.randint(0, o); v_t = rng.randint(0, max_u - q_t)
                st_l = u_l | (p_l << w_u) | (v_t << w_ep) | (q_t << (w_ep + w_u))
                exp_l = ref_gotoh_1x1(matrix, al, bl, u_l, p_l, v_t, q_t)
                a_all |= al << (2 * lane)
                b_all |= bl << (2 * lane)
                st_all |= st_l << (lane_in_w * lane)
                exp_all |= exp_l << (lane_out_w * lane)
            got = circ.eval_ints(a_all, b_all, st_all)[0]
            if got != exp_all:
                raise AssertionError(f"{circ.path.name}: wave4 mismatch got={got} != exp={exp_all}")
            checks += 1
        mode = "differential_4lane_u128_500"
    else:
        raise ValueError(kind)
    return {"mode": mode, "checks_passed": checks}


def run_axiom(args: list[str], use_z3: bool = False) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["AXIOM_Z3_PATH"] = str(AXIOM_Z3) if use_z3 else r"C:\nonexistent\z3.exe"
    env["AXIOM_CADICAL_PATH"] = str(AXIOM_CADICAL)
    return subprocess.run([str(AXIOM_BIN)] + args, capture_output=True, text=True, env=env)


def flip_hex_first_char(h: str) -> str:
    return ("1" if h[0] == "0" else "0") + h[1:]


def tamper_source_body(src: str, fn_name: str) -> str:
    anchor = f"fn {fn_name}("
    pos = src.find(anchor)
    if pos < 0:
        raise ValueError(f"Function anchor {anchor!r} not found")
    # Find first 'let ' strictly past fn <name>(
    let_pos = src.find("let ", pos + len(anchor))
    if let_pos < 0:
        raise ValueError(f"No body 'let ' found past {anchor!r}")
    # Flip a character in the body (add a trailing comment or flip a constant inside body)
    # Specifically mutate a 1-byte token inside the function body so canonical BinWire hash changes!
    # Replace first " & 0;" -> " & 1;" or " + 1;" -> " + 2;" or insert "let _t: u32 = 0;"
    for old, new in [("& c1;", "^ c1;"), ("& 0;", "& 1;"), ("+ 1;", "+ 2;"), ("c0 + 1", "c0 + 2"), ("& 3;", "& 2;")]:
        idx = src.find(old, pos + len(anchor))
        if idx >= 0:
            return src[:idx] + new + src[idx + len(old) :]
    raise ValueError(f"Could not find body mutation site past {anchor!r}")


def tamper_bristol_one_gate(br_text: str) -> str:
    lines = br_text.splitlines()
    for i in range(4, len(lines)):
        if lines[i].strip().endswith(" AND"):
            lines[i] = lines[i][:-4] + " XOR"
            return "\n".join(lines) + "\n"
    raise ValueError("No AND gate found to tamper")


def main() -> None:
    t_start = time.perf_counter()
    report: dict = {
        "axiom_version": subprocess.run([str(AXIOM_BIN), "--version"], capture_output=True, text=True).stdout.strip(),
        "circuits": {},
        "lemmas": {},
        "semantic_mutant_rejected": False,
        "summary": {},
    }

    total_src_rup = 0
    total_net_rup = 0
    total_rat = 0
    tamper_passed = 0
    tamper_total = 0

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    tmp_root.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="dg_verify_") as td:
        tmp = Path(td)

        # 1. Verify all 8 Basic Bristol circuits
        for name, matrix, kind, exp_ands in CIRCUIT_SPECS:
            sp = SPECS_DIR / f"{name}.axiom"
            br = CIRCUITS_DIR / f"{name}.bristol"
            rcpt_path = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

            circ = parse_and_validate_bristol(br)
            assert circ.and_count == exp_ands, f"{name}: AND={circ.and_count} != {exp_ands}"
            assert circ.has_blank_line_4

            # Byte-exact recompilation parity
            recomp_br = tmp / f"{name}.recomp.bristol"
            rc_p = run_axiom(["compile", str(sp), "--target", "bristol", "-o", str(recomp_br), "--json"], use_z3=False)
            assert rc_p.returncode == 0, f"Recompile {name} failed: {rc_p.stdout}\n{rc_p.stderr}"
            orig_sha = hashlib.sha256(br.read_bytes()).hexdigest()
            recomp_sha = hashlib.sha256(recomp_br.read_bytes()).hexdigest()
            assert orig_sha == recomp_sha, f"{name}: recompilation hash mismatch"

            # Standalone verify-lrat (SOURCE BV-LRAT proof replay, ZERO Z3!)
            psrc = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--receipt", str(rcpt_path),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert psrc.returncode == 0, f"verify-lrat (source) {name} failed: {psrc.stdout}\n{psrc.stderr}"
            srep = json.loads(psrc.stdout)
            assert srep["status"] == "VERIFIED_LRAT"
            assert srep["total_rat_steps"] == 0
            assert srep["hash_verified"] is True

            # Standalone verify-lrat --netlist (NETLIST-TV proof replay, ZERO Z3!)
            pv = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt_path),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pv.returncode == 0, f"verify-lrat --netlist {name} failed: {pv.stdout}\n{pv.stderr}"
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT"
            assert vrep["certification_scope"] == "netlist_translation_validated"
            assert vrep["total_rat_steps"] == 0
            assert vrep["hash_verified"] is True

            src_rup = int(srep["total_rup_steps"])
            net_rup = int(vrep["total_rup_steps"])
            total_src_rup += src_rup
            total_net_rup += net_rup
            total_rat += int(srep["total_rat_steps"]) + int(vrep["total_rat_steps"])

            # A11 MPC security audit with ZERO Z3
            pa = run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], use_z3=False)
            assert pa.returncode == 0, f"A11 {name} failed: {pa.stdout}\n{pa.stderr}"
            arep = json.loads(pa.stdout)
            assert arep["status"] == "CLEAN" and arep["violations_found"] == 0

            # 5-way tamper rejection (zero Z3: source body, 1-gate netlist, binwire hash, aggregate hash, source lrat_hash_hex!)
            # A. 1-byte source body tamper strictly past `fn <name>(`
            tampered_sp = tmp / f"{name}_tamper_src.axiom"
            tampered_sp.write_bytes(tamper_source_body(sp.read_text(encoding="utf-8"), name).encode("utf-8"))
            pt_src = run_axiom([
                "verify-lrat", str(tampered_sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt_path),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pt_src.returncode != 0, f"{name}: source body tamper was NOT rejected!"

            # B. 1-gate Bristol netlist tamper (AND -> XOR)
            tampered_br = tmp / f"{name}_tamper_gate.bristol"
            tampered_br.write_bytes(tamper_bristol_one_gate(br.read_text(encoding="utf-8")).encode("utf-8"))
            pt_net = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(tampered_br), "--receipt", str(rcpt_path),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pt_net.returncode != 0, f"{name}: 1-gate netlist tamper was NOT rejected!"

            # C. binwire_fn_hash_hex tamper in receipt
            r_bin = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_bin["binwire_fn_hash_hex"] = flip_hex_first_char(r_bin["binwire_fn_hash_hex"])
            if "netlist_translation_receipt" in r_bin and "binwire_fn_hash_hex" in r_bin["netlist_translation_receipt"]:
                r_bin["netlist_translation_receipt"]["binwire_fn_hash_hex"] = flip_hex_first_char(
                    r_bin["netlist_translation_receipt"]["binwire_fn_hash_hex"]
                )
            t_rbin = tmp / f"{name}_tamper_binwire.json"
            t_rbin.write_bytes(json.dumps(r_bin).encode("utf-8"))
            pt_bin = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_rbin),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pt_bin.returncode != 0, f"{name}: binwire hash tamper was NOT rejected!"

            # D. aggregate_receipt_blake3_hex tamper in receipt
            r_agg = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_agg["aggregate_receipt_blake3_hex"] = flip_hex_first_char(r_agg["aggregate_receipt_blake3_hex"])
            if "netlist_translation_receipt" in r_agg and "aggregate_receipt_blake3_hex" in r_agg["netlist_translation_receipt"]:
                r_agg["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"] = flip_hex_first_char(
                    r_agg["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"]
                )
            t_ragg = tmp / f"{name}_tamper_agg.json"
            t_ragg.write_bytes(json.dumps(r_agg).encode("utf-8"))
            pt_agg = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_ragg),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pt_agg.returncode != 0, f"{name}: aggregate hash tamper was NOT rejected!"

            # E. top-level source receipts[0]["lrat_hash_hex"] tamper verified via non---netlist verify-lrat
            r_slrat = json.loads(rcpt_path.read_text(encoding="utf-8"))
            r_slrat["receipts"][0]["lrat_hash_hex"] = flip_hex_first_char(r_slrat["receipts"][0]["lrat_hash_hex"])
            t_rsl = tmp / f"{name}_tamper_srclrat.json"
            t_rsl.write_bytes(json.dumps(r_slrat).encode("utf-8"))
            pt_sl = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--receipt", str(t_rsl),
                "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pt_sl.returncode != 0, f"{name}: source lrat_hash_hex tamper was NOT rejected!"

            tamper_total += 5
            tamper_passed += 5

            # Independent functional check in pure Python
            func_res = verify_functional(circ, matrix, kind)

            report["circuits"][name] = {
                "matrix": matrix,
                "kind": kind,
                "num_gates": circ.num_gates,
                "num_wires": circ.num_wires,
                "in_widths": circ.in_widths,
                "out_widths": circ.out_widths,
                "and_count": circ.and_count,
                "xor_count": circ.xor_count,
                "inv_count": circ.inv_count,
                "ands_per_cell": circ.and_count if kind == "1x1" else circ.and_count / 4.0,
                "has_blank_line_4": circ.has_blank_line_4,
                "bristol_sha256": orig_sha,
                "byte_exact_recompile": True,
                "certification_scope": vrep["certification_scope"],
                "lrat_status": vrep["status"],
                "source_lrat_replayed": True,
                "source_rup_steps": src_rup,
                "netlist_tv_rup_steps": net_rup,
                "total_rat_steps": int(srep["total_rat_steps"]) + int(vrep["total_rat_steps"]),
                "obligations_certified": int(srep["obligations_certified"]),
                "source_tcb_verify_latency_us": int(srep["tcb_verify_latency_us"]),
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "a11_mpc_security": arep["status"],
                "tamper_5way_rejected": True,
                "functional_check": func_res,
            }
            print(
                f"[PASS] {name:31s} | AND={circ.and_count:3d} ({report['circuits'][name]['ands_per_cell']:4.1f}/c) "
                f"| Src+Netlist-TV={vrep['status']} (src_RUP={src_rup:7d}, net_RUP={net_rup}, RAT=0) "
                f"| A11={arep['status']} | 5-way tamper=REJECTED | py_checks={func_res['checks_passed']}",
                flush=True,
            )

        # 2. Verify all 5 mathematical theorem lemmas (zero Z3!) + 3-way tamper
        lem_sp = SPECS_DIR / "delta_gotoh_lemmas.axiom"
        pa_lem = run_axiom(["audit", str(lem_sp), "--mode", "mpc-security", "--json"], use_z3=False)
        assert pa_lem.returncode == 0
        arep_lem = json.loads(pa_lem.stdout)
        assert arep_lem["status"] == "CLEAN" and arep_lem["violations_found"] == 0

        for fn_name in LEMMA_FUNCS:
            rcpt_p = RECEIPTS_DIR / f"{fn_name}.lrat.json"
            pv = run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name,
                "--receipt", str(rcpt_p), "--timeout-ms", "60000", "--json",
            ], use_z3=False)
            assert pv.returncode == 0, f"Lemma {fn_name} verify failed: {pv.stdout}"
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT" and vrep["total_rat_steps"] == 0
            total_src_rup += int(vrep["total_rup_steps"])

            # 3-way tamper on lemma
            t_sp = tmp / f"{fn_name}_tamper.axiom"
            t_sp.write_bytes(tamper_source_body(lem_sp.read_text(encoding="utf-8"), fn_name).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(t_sp), "--function", fn_name, "--receipt", str(rcpt_p), "--json"], use_z3=False).returncode != 0

            r_b = json.loads(rcpt_p.read_text(encoding="utf-8"))
            r_b["binwire_fn_hash_hex"] = flip_hex_first_char(r_b["binwire_fn_hash_hex"])
            tb = tmp / f"{fn_name}_tb.json"; tb.write_bytes(json.dumps(r_b).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(tb), "--json"], use_z3=False).returncode != 0

            r_a = json.loads(rcpt_p.read_text(encoding="utf-8"))
            agg_key = "aggregate_receipt_blake3_hex" if "aggregate_receipt_blake3_hex" in r_a else "receipt_blake3_hex"
            r_a[agg_key] = flip_hex_first_char(r_a[agg_key])
            ta = tmp / f"{fn_name}_ta.json"; ta.write_bytes(json.dumps(r_a).encode("utf-8"))
            assert run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(ta), "--json"], use_z3=False).returncode != 0

            tamper_total += 3
            tamper_passed += 3

            report["lemmas"][fn_name] = {
                "lrat_status": vrep["status"],
                "rup_steps": int(vrep["total_rup_steps"]),
                "rat_steps": int(vrep["total_rat_steps"]),
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "tamper_3way_rejected": True,
                "a11_mpc_security": arep_lem["status"],
            }
            print(f"[PASS] LEMMA {fn_name:41s} | RUP={vrep['total_rup_steps']:6d} RAT=0 | 3-way tamper=REJECTED", flush=True)

        # 3. Non-tautology semantic mutant proof (fresh verify-lrat MUST reject 1-gate semantic bug!)
        mut_src = (SPECS_DIR / "delta_gotoh_minimap2_1x1.axiom").read_text(encoding="utf-8").replace(
            "let po0: u16 = sme ^ po1;", "let po0: u16 = sme & po1;"
        )
        assert "let po0: u16 = sme & po1;" in mut_src
        mut_sp = tmp / "mutant_minimap2_1x1.axiom"
        mut_sp.write_bytes(mut_src.encode("utf-8"))
        pm = run_axiom(["verify-lrat", str(mut_sp), "--function", "delta_gotoh_minimap2_1x1", "--timeout-ms", "15000", "--json"], use_z3=False)
        assert pm.returncode != 0, "Semantic mutant was NOT rejected by fresh verify-lrat!"
        report["semantic_mutant_rejected"] = True
        print("[PASS] Non-tautology semantic mutant (po0 = sme ^ po1 -> sme & po1): REJECTED by fresh verify-lrat", flush=True)

    circuit_src_rup = sum(v["source_rup_steps"] for v in report["circuits"].values())
    lemma_src_rup = sum(v["rup_steps"] for v in report["lemmas"].values())
    assert circuit_src_rup + lemma_src_rup == total_src_rup
    report["summary"] = {
        "circuits_certified": len(CIRCUIT_SPECS),
        "lemmas_certified": len(LEMMA_FUNCS),
        "total_receipts": len(CIRCUIT_SPECS) + len(LEMMA_FUNCS),
        "all_source_lrat_replayed": True,
        "all_netlist_translation_validated": True,
        "all_a11_clean_zero_z3": True,
        "circuit_source_rup_steps": circuit_src_rup,
        "lemma_source_rup_steps": lemma_src_rup,
        "total_source_rup_steps": total_src_rup,
        "total_netlist_tv_rup_steps": total_net_rup,
        "total_rat_steps": total_rat,
        "tamper_checks_passed": tamper_passed,
        "tamper_checks_total": tamper_total,
        "semantic_mutant_rejected": True,
        "elapsed_s": round(time.perf_counter() - t_start, 2),
    }
    REPORT_PATH.write_bytes((json.dumps(report, indent=2) + "\n").encode("utf-8"))
    print(f"\nALL VERIFICATION CHECKS PASSED -> {REPORT_PATH} ({report['summary']['elapsed_s']}s)")


if __name__ == "__main__":
    main()
