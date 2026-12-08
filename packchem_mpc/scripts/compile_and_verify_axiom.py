#!/usr/bin/env python3
"""Compile, certify, and independently verify all PackChem-MPC AXIOM v12.1.0
Basic Bristol Fashion circuits and u128 mathematical lemmas.

Checks enforced:
  1. Single-stage `axiom.exe compile --target bristol --optimize --mpc-split
     --party-map ... --mpc-protocol three-halves --strict-ens --emit-lrat-receipt`
     for all 5 circuits (5-lane Tanimoto, 5-lane Tversky, 5-lane Dice,
     5-lane Substructure, 8-lane MACCS-166 Tanimoto).
  2. Strict Basic Bristol validation: `{AND, XOR, INV}` only, mandatory blank line 4,
     enforced `self_xor == 0` on monolithic, `.L0`, `.L1`, and `.joint` netlists.
  3. Byte-exact recompilation under identical `--optimize --mpc-split --party-map
     --mpc-protocol` flags (`--optimize` e-graph saturation uses `AXIOM_Z3_PATH`), whereas all
     `verify-lrat --netlist --receipt` replays, tamper suites, and `A11`/`A11b` audits run with
     ZERO solvers (nonexistent `AXIOM_Z3_PATH` & `AXIOM_CADICAL_PATH`).
  4. Zero-solver atomic `verify-lrat --netlist --receipt` replay (`atomic_combined_verified == true`,
     `source_contract_verified == true`, `netlist_translation_verified == true`, `RAT == 0`)
     under nonexistent `AXIOM_Z3_PATH` and `AXIOM_CADICAL_PATH`.
  5. Zero-solver `A11` + `A11b` (`audit --mode mpc-security --json` -> `CLEAN`, `violations_found == 0`).
  6. 5-way tamper rejection on EVERY circuit (under zero solvers!):
     (a) body-only source mutation partitioned strictly past `{` of target `fn`,
     (b) 1-gate Bristol netlist flip (`AND -> XOR`),
     (c) `receipts[0].lrat_hash_hex` flip (`TAMPER-1B`),
     (d) `aggregate_receipt_blake3_hex` flip,
     (e) `binwire_fn_hash_hex` flip.
  7. 7 `u128` mathematical lemmas in `packchem_lemmas.axiom` certified via `verify-lrat`,
     persisted as UTF-8 LF receipts, replayed under zero solvers (`RAT == 0`), + 3-way tamper.
  8. Non-tautology 1-operator semantic mutant rejection (fresh CaDiCaL `verify-lrat` rejects rc != 0).
  9. Independent pure-Python Bristol evaluator checking 100% exact functional parity
     across adversarial boundary + random inputs on BOTH monolithic AND split (L0, L1 -> joint) netlists!
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

AXIOM_BIN = Path(r"C:\Users\Houssem\.local\bin\axiom.exe")
EXPECTED_AXIOM_SHA256 = "30B7823ED053449374E683EE75FE39C1D14EDF0A5D92BBC49F826284832E1E2D"
AXIOM_Z3 = Path(r"C:\Users\Houssem\Documents\AI_PROGRAMMING_LANGUAGE\experiments\.venv\bin\z3.exe")
AXIOM_CADICAL = Path.home() / ".local" / "bin" / "cadical.exe"

BASE_DIR = Path(__file__).resolve().parent.parent
SPECS_DIR = BASE_DIR / "axiom_specs"
CIRCUITS_DIR = BASE_DIR / "circuits"
RECEIPTS_DIR = BASE_DIR / "receipts"
REPORT_PATH = BASE_DIR / "data" / "axiom_verification_report.json"

ALLOWED_GATES = {"AND", "XOR", "INV"}

CIRCUIT_CONFIGS = [
    {
        "name": "packchem_ecfp2048_5lane_tanimoto",
        "kind": "tanimoto_5lane",
        "lanes": 5,
        "lane_bits": 12,
        "max_pop": 2048,
        "party_map": "u_share:0,x2_share:1,a_pop:0,b_packed:1",
        "mpc_protocol": "three-halves",
        "semantic_mutant": ("let lhs0 = (c0 << 5) + c5_0;", "let lhs0 = (c0 << 5) ^ c5_0;"),
    },
    {
        "name": "packchem_ecfp2048_5lane_tversky",
        "kind": "tversky_5lane",
        "lanes": 5,
        "lane_bits": 12,
        "max_pop": 2048,
        "party_map": "u_share:0,x2_share:1,a_pop:0,b_packed:1",
        "mpc_protocol": "three-halves",
        "semantic_mutant": ("let c25_0 = ((c0 << 4) + (c0 << 3)) + c0;", "let c25_0 = ((c0 << 4) + (c0 << 3)) ^ c0;"),
    },
    {
        "name": "packchem_ecfp2048_5lane_dice",
        "kind": "dice_5lane",
        "lanes": 5,
        "lane_bits": 12,
        "max_pop": 2048,
        "party_map": "u_share:0,x2_share:1,a_pop:0,b_packed:1",
        "mpc_protocol": "three-halves",
        "semantic_mutant": ("let lhs0 = ((c0 << 2) + c0) << 3;", "let lhs0 = ((c0 << 2) ^ c0) << 3;"),
    },
    {
        "name": "packchem_ecfp2048_5lane_substruct",
        "kind": "substruct_5lane",
        "lanes": 5,
        "lane_bits": 12,
        "max_pop": 2048,
        "party_map": "u_share:0,x2_share:1,a_pop:0",
        "mpc_protocol": "three-halves",
        "semantic_mutant": ("let m3 = (m2 & (m1 >> 8)) & 0x0001001001001001;", "let m3 = (m2 ^ (m1 >> 8)) & 0x0001001001001001;"),
    },
    {
        "name": "packchem_maccs166_8lane_tanimoto",
        "kind": "tanimoto_8lane",
        "lanes": 8,
        "lane_bits": 8,
        "max_pop": 166,
        "party_map": "u_share:0,x2_share:1,a_pop:0,b_packed:1",
        "mpc_protocol": "three-halves",
        "semantic_mutant": ("let lhs0 = (c0 << 5) + ((c0 << 2) + c0);", "let lhs0 = (c0 << 5) ^ ((c0 << 2) + c0);"),
    },
]

LEMMA_FUNCS = [
    "lemma_5lane_12bit_zero_carry_isolation",
    "lemma_8lane_8bit_zero_carry_isolation",
    "lemma_aby3_a2b_mod64_equivalence",
    "lemma_tanimoto_linearization_all5",
    "lemma_general_tversky_linearization",
    "lemma_tversky_dice_specializations",
    "lemma_exact_substructure_and_shift_add_equiv",
]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def write_lf_text(path: Path, text: str) -> None:
    path.write_bytes(text.replace("\r\n", "\n").encode("utf-8"))


def run_axiom(args: list[str], zero_solvers: bool) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    if zero_solvers:
        env["AXIOM_Z3_PATH"] = r"C:\__NONEXISTENT_ZERO_SOLVER__\z3.exe"
        env["AXIOM_CADICAL_PATH"] = r"C:\__NONEXISTENT_ZERO_SOLVER__\cadical.exe"
    else:
        env["AXIOM_Z3_PATH"] = str(AXIOM_Z3)
        env["AXIOM_CADICAL_PATH"] = str(AXIOM_CADICAL)
    return subprocess.run(
        [str(AXIOM_BIN)] + args,
        env=env, capture_output=True, text=True, check=False,
    )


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
    self_xor_count: int
    has_blank_line_4: bool

    @property
    def total_in_bits(self) -> int:
        return sum(self.in_widths)

    @property
    def total_out_bits(self) -> int:
        return sum(self.out_widths)

    def eval_bits(self, in_bits: list[int]) -> list[int]:
        if len(in_bits) != self.total_in_bits:
            raise ValueError(f"{self.path.name}: expected {self.total_in_bits} bits, got {len(in_bits)}")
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
            raise ValueError(f"{self.path.name}: expected {len(self.in_widths)} args, got {len(args)}")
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
    raw_bytes = path.read_bytes()
    assert b"\r\n" not in raw_bytes, f"{path.name}: CRLF detected (must be LF)"
    raw_lines = raw_bytes.decode("utf-8").splitlines()
    if len(raw_lines) < 5:
        raise ValueError(f"{path.name}: too short")
    num_gates, num_wires = map(int, raw_lines[0].split())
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
        raise ValueError(f"{path.name}: blank line 4 missing")

    total_in = sum(in_widths)
    defined = set(range(total_in))
    gates: list[tuple[str, tuple[int, ...], int]] = []
    and_count = xor_count = inv_count = self_xor_count = 0
    for idx, line in enumerate(raw_lines[4:], start=5):
        s = line.strip()
        if not s:
            continue
        toks = s.split()
        n_in, n_out, op = int(toks[0]), int(toks[1]), toks[-1]
        if op not in ALLOWED_GATES or n_out != 1:
            raise ValueError(f"{path.name}:{idx}: disallowed gate {toks}")
        if op in ("AND", "XOR"):
            if n_in != 2 or len(toks) != 6:
                raise ValueError(f"{path.name}:{idx}: malformed {op}")
            w0, w1, w_out = int(toks[2]), int(toks[3]), int(toks[4])
            if w0 not in defined or w1 not in defined:
                raise ValueError(f"{path.name}:{idx}: undefined input wire")
            ins = (w0, w1)
            if op == "AND":
                and_count += 1
            else:
                xor_count += 1
                if w0 == w1:
                    self_xor_count += 1
        else:
            if n_in != 1 or len(toks) != 5:
                raise ValueError(f"{path.name}:{idx}: malformed INV")
            w0, w_out = int(toks[2]), int(toks[3])
            if w0 not in defined:
                raise ValueError(f"{path.name}:{idx}: undefined INV wire")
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
        path, num_gates, num_wires, in_widths, out_widths, gates,
        and_count, xor_count, inv_count, self_xor_count, has_blank_line_4,
    )


def flip_hex_first_char(hex_str: str) -> str:
    return ("0" if hex_str[0].lower() != "0" else "1") + hex_str[1:]


def tamper_source_body_past_brace(src: str, fn_name: str) -> str:
    """Strictly partition past `{` of the target function's body so req/ens/comments are NEVER modified."""
    fn_idx = src.find(f"fn {fn_name}(")
    if fn_idx < 0:
        raise ValueError(f"Function fn {fn_name}( not found")
    # Locate the opening `{` of the function body (after all req/ens clauses, i.e., `{\n` or `ens ... {`)
    # Note: `ens` clauses themselves contain `then { 1 } else { 0 }`, so locate the body opener `{\n`!
    body_open = src.find("{\n", fn_idx)
    if body_open < 0:
        raise ValueError(f"Body opening '{{\\n' for {fn_name} not found")
    head = src[: body_open + 1]
    tail = src[body_open + 1 :]
    # Mutate strictly inside the target function's body (before any next `fn `)
    next_fn = tail.find("\nfn ")
    body = tail if next_fn < 0 else tail[:next_fn]
    rest = "" if next_fn < 0 else tail[next_fn:]

    candidates = [
        (" + ", " ^ "),
        (" & 0xFFF", " & 0xFFE"),
        (" & 0xFF", " & 0xFE"),
        (" << 1", " << 2"),
        (" == ", " != "),
        (" >= ", " > "),
    ]
    # Mutate strictly on a non-comment executable code line inside `body`!
    body_lines = body.splitlines(keepends=True)
    mutated_flag = False
    for old, new in candidates:
        for idx_l, ln in enumerate(body_lines):
            if ln.lstrip().startswith("//"):
                continue
            if old in ln:
                body_lines[idx_l] = ln.replace(old, new, 1)
                mutated_flag = True
                break
        if mutated_flag:
            break
    if not mutated_flag:
        raise ValueError(f"No executable body mutation site found for {fn_name}")
    mut_body = "".join(body_lines)
    mutated = head + mut_body + rest
    assert mutated != src
    assert mutated[: body_open + 1] == head, "Tamper escaped before function body brace!"
    return mutated


def tamper_bristol_one_gate(br_text: str) -> str:
    lines = br_text.splitlines()
    for i in range(4, len(lines)):
        if lines[i].strip().endswith(" AND"):
            lines[i] = lines[i][:-4] + " XOR"
            return "\n".join(lines) + "\n"
    raise ValueError("No AND gate found to tamper")


def ref_eval_circuit(kind: str, u_share: int, x2_share: int, a_pop: int, b_packed: int | None) -> int:
    p64 = (u_share + x2_share) & ((1 << 64) - 1)
    mask_out = 0
    if kind == "tanimoto_5lane":
        for r in range(5):
            c = (p64 >> (12 * r)) & 0xFFF
            b = (b_packed >> (12 * r)) & 0xFFF  # type: ignore[operator]
            if 37 * c >= 17 * (a_pop + b):
                mask_out |= 1 << r
    elif kind == "tversky_5lane":
        for r in range(5):
            c = (p64 >> (12 * r)) & 0xFFF
            b = (b_packed >> (12 * r)) & 0xFFF  # type: ignore[operator]
            if 200 * c >= 153 * a_pop + 17 * b:
                mask_out |= 1 << r
    elif kind == "dice_5lane":
        for r in range(5):
            c = (p64 >> (12 * r)) & 0xFFF
            b = (b_packed >> (12 * r)) & 0xFFF  # type: ignore[operator]
            if 40 * c >= 17 * (a_pop + b):
                mask_out |= 1 << r
    elif kind == "substruct_5lane":
        for r in range(5):
            c = (p64 >> (12 * r)) & 0xFFF
            if c == a_pop:
                mask_out |= 1 << r
    elif kind == "tanimoto_8lane":
        for r in range(8):
            c = (p64 >> (8 * r)) & 0xFF
            b = (b_packed >> (8 * r)) & 0xFF  # type: ignore[operator]
            if 37 * c >= 17 * (a_pop + b):
                mask_out |= 1 << r
    else:
        raise ValueError(kind)
    return mask_out


def verify_functional_mono_and_split(
    cfg: dict, mono: BristolCircuit, c_l0: BristolCircuit, c_l1: BristolCircuit, c_jt: BristolCircuit
) -> dict:
    rng = random.Random(20261208 + hash(cfg["name"]) % 10000)
    kind = cfg["kind"]
    lanes = cfg["lanes"]
    lane_bits = cfg["lane_bits"]
    max_pop = cfg["max_pop"]
    has_b = kind != "substruct_5lane"

    trials = []
    # Adversarial & knife-edge vectors
    # 1. All-ones c = max_pop, a = max_pop, b = max_pop (with wraparound u_share + x2_share >= 2^64!)
    p_all_max = sum(max_pop << (r * lane_bits) for r in range(lanes))
    u_wrap = (1 << 64) - 1234567
    x2_wrap = (p_all_max - u_wrap) & ((1 << 64) - 1)
    trials.append((u_wrap, x2_wrap, max_pop, p_all_max if has_b else None))
    # 2. All-zeros
    trials.append((0, 0, 0, 0 if has_b else None))
    # 3. Knife-edge exact threshold boundaries per lane!
    if kind in ("tanimoto_5lane", "tanimoto_8lane"):
        a_k = 100 if max_pop >= 200 else 100
        b_list = [100, 100, 118, 118, 85, 85, 166, 166][:lanes]
        c_list = []
        for idx, bv in enumerate(b_list):
            c_exact = (17 * (a_k + bv) + 36) // 37
            cv = c_exact if (idx % 2 == 0) else max(0, c_exact - 1)
            c_list.append(min(cv, min(a_k, bv)))
        p_k = sum(c_list[r] << (r * lane_bits) for r in range(lanes))
        b_k = sum(b_list[r] << (r * lane_bits) for r in range(lanes))
        u_k = rng.getrandbits(64)
        x2_k = (p_k - u_k) & ((1 << 64) - 1)
        trials.append((u_k, x2_k, a_k, b_k))
    elif kind == "tversky_5lane":
        a_k = 200
        b_list = [200, 200, 100, 100, 400]
        c_list = []
        for idx, bv in enumerate(b_list):
            c_exact = (153 * a_k + 17 * bv + 199) // 200
            cv = c_exact if (idx % 2 == 0) else max(0, c_exact - 1)
            c_list.append(min(cv, min(a_k, bv)))
        p_k = sum(c_list[r] << (r * lane_bits) for r in range(lanes))
        b_k = sum(b_list[r] << (r * lane_bits) for r in range(lanes))
        u_k = rng.getrandbits(64)
        x2_k = (p_k - u_k) & ((1 << 64) - 1)
        trials.append((u_k, x2_k, a_k, b_k))
    elif kind == "dice_5lane":
        a_k = 200
        b_list = [200, 200, 160, 160, 240]
        c_list = []
        for idx, bv in enumerate(b_list):
            c_exact = (17 * (a_k + bv) + 39) // 40
            cv = c_exact if (idx % 2 == 0) else max(0, c_exact - 1)
            c_list.append(min(cv, min(a_k, bv)))
        p_k = sum(c_list[r] << (r * lane_bits) for r in range(lanes))
        b_k = sum(b_list[r] << (r * lane_bits) for r in range(lanes))
        u_k = rng.getrandbits(64)
        x2_k = (p_k - u_k) & ((1 << 64) - 1)
        trials.append((u_k, x2_k, a_k, b_k))
    elif kind == "substruct_5lane":
        a_k = 317
        c_list = [317, 316, 0, 317, 318]
        p_k = sum(c_list[r] << (r * lane_bits) for r in range(lanes))
        u_k = rng.getrandbits(64)
        x2_k = (p_k - u_k) & ((1 << 64) - 1)
        trials.append((u_k, x2_k, a_k, None))

    # 200 randomized trials with full 64-bit ABY3 share wraparound
    for _ in range(200):
        a_v = rng.randint(1, max_pop)
        b_lanes = [rng.randint(1, max_pop) for _ in range(lanes)]
        c_lanes = [rng.randint(0, min(a_v, b_lanes[r])) for r in range(lanes)]
        p_v = sum(c_lanes[r] << (r * lane_bits) for r in range(lanes))
        b_v = sum(b_lanes[r] << (r * lane_bits) for r in range(lanes)) if has_b else None
        u_v = rng.getrandbits(64)
        x2_v = (p_v - u_v) & ((1 << 64) - 1)
        trials.append((u_v, x2_v, a_v, b_v))

    for u_v, x2_v, a_v, b_v in trials:
        exp = ref_eval_circuit(kind, u_v, x2_v, a_v, b_v)
        if has_b:
            got_mono = mono.eval_ints(u_v, x2_v, a_v, b_v)[0]  # type: ignore[arg-type]
            # Split evaluation: L0 takes (u_share, a_pop), L1 takes (x2_share, b_packed), joint takes (f0, f1)
            f0 = c_l0.eval_ints(u_v, a_v)[0]
            f1 = c_l1.eval_ints(x2_v, b_v)[0]  # type: ignore[arg-type]
            got_split = c_jt.eval_ints(f0, f1)[0]
        else:
            got_mono = mono.eval_ints(u_v, x2_v, a_v)[0]
            f0 = c_l0.eval_ints(u_v, a_v)[0]
            f1 = c_l1.eval_ints(x2_v)[0]
            got_split = c_jt.eval_ints(f0, f1)[0]
        assert got_mono == exp, f"{cfg['name']}: mono mismatch got={got_mono} exp={exp}"
        assert got_split == exp, f"{cfg['name']}: split mismatch got={got_split} exp={exp}"

    return {"trials_verified": len(trials), "mono_and_split_exact_parity": True}


def normalize_lf_file(path: Path) -> None:
    raw = path.read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    if lf != raw:
        path.write_bytes(lf)


def main() -> None:
    t_start = time.perf_counter()
    do_compile = "--verify-only" not in sys.argv
    force_recompile = "--force-recompile" in sys.argv

    # Verify exact pinned AXIOM v12.1.0 binary SHA-256
    actual_sha = sha256_file(AXIOM_BIN)
    assert actual_sha == EXPECTED_AXIOM_SHA256, f"AXIOM SHA-256 mismatch: {actual_sha} != {EXPECTED_AXIOM_SHA256}"
    ver_str = run_axiom(["--version"], zero_solvers=True).stdout.strip()
    assert "12.1.0" in ver_str, f"Expected AXIOM 12.1.0, got {ver_str}"

    CIRCUITS_DIR.mkdir(parents=True, exist_ok=True)
    RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)
    (BASE_DIR / "data").mkdir(parents=True, exist_ok=True)

    # Ensure all .axiom specs are UTF-8 LF
    for sp in SPECS_DIR.glob("*.axiom"):
        normalize_lf_file(sp)

    report: dict = {
        "axiom_version": ver_str,
        "axiom_sha256": actual_sha,
        "zero_z3_zero_cadical_verified": True,
        "tamper_1b_atomic_closed": True,
        "self_xor_enforced_zero": True,
        "circuits": {},
        "lemmas": {},
        "semantic_mutants_rejected": [],
        "summary": {},
    }

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    tmp_root.mkdir(parents=True, exist_ok=True)

    total_src_rup = 0
    total_net_rup = 0
    total_rat = 0
    tamper_passed = 0
    tamper_total = 0

    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w5a_axiom_") as td:
        tmp = Path(td)

        # === PART 1: Compile (optional) + Zero-Solver Verify ALL 5 Bristol Circuits ===
        for cfg in CIRCUIT_CONFIGS:
            name = cfg["name"]
            sp = SPECS_DIR / f"{name}.axiom"
            br = CIRCUITS_DIR / f"{name}.bristol"
            rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"
            meta_p = CIRCUITS_DIR / f"{name}.compile_meta.json"

            need_compile = do_compile and (
                force_recompile
                or not (br.exists() and rcpt.exists() and meta_p.exists())
                or sp.stat().st_mtime > br.stat().st_mtime
            )
            if need_compile:
                t0 = time.perf_counter()
                pc = run_axiom([
                    "compile", str(sp),
                    "--target", "bristol",
                    "--optimize",
                    "--mpc-split",
                    "--party-map", cfg["party_map"],
                    "--mpc-protocol", cfg["mpc_protocol"],
                    "--strict-ens",
                    "--emit-lrat-receipt",
                    "-o", str(br),
                    "--json",
                ], zero_solvers=False)
                if pc.returncode != 0:
                    raise RuntimeError(f"Compile {name} failed:\n{pc.stdout}\n{pc.stderr}")
                c_meta = json.loads(pc.stdout)
                c_meta["compile_wall_s"] = round(time.perf_counter() - t0, 3)
                # Normalize LF on generated Bristol & receipt files
                for suf in ("", ".L0.bristol", ".L1.bristol", ".joint.bristol", ".lrat.json"):
                    fp = CIRCUITS_DIR / f"{name}{'.bristol' if suf in ('', '.lrat.json') else ''}{suf}"
                    if fp.exists():
                        normalize_lf_file(fp)
                write_lf_text(meta_p, json.dumps(c_meta, indent=2) + "\n")
                print(f"[COMPILED] {name:38s} | {c_meta['compile_wall_s']:5.2f}s | status={c_meta['lrat_status']}", flush=True)
            else:
                c_meta = json.loads(meta_p.read_text(encoding="utf-8"))

            # Parse & strictly validate monolithic + L0 + L1 + joint Basic Bristol Fashion
            mono = parse_and_validate_bristol(br)
            c_l0 = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L0.bristol")
            c_l1 = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L1.bristol")
            c_jt = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.joint.bristol")
            assert mono.self_xor_count == 0, f"{name}: monolithic self_xor={mono.self_xor_count}"
            assert c_l0.self_xor_count == 0, f"{name}: L0 self_xor={c_l0.self_xor_count}"
            assert c_l1.self_xor_count == 0, f"{name}: L1 self_xor={c_l1.self_xor_count}"
            assert c_jt.self_xor_count == 0, f"{name}: joint self_xor={c_jt.self_xor_count}"

            # Byte-exact recompilation under IDENTICAL flags (--optimize --mpc-split --party-map --mpc-protocol)
            # Note: --optimize e-graph saturation requires AXIOM_Z3_PATH to verify rewrites, whereas
            # verify-lrat replay, 5-way tamper, and A11/A11b audit all run strictly with zero_solvers=True!
            recomp_br = tmp / f"{name}.recomp.bristol"
            rc_cmd = [
                "compile", str(sp), "--target", "bristol", "--optimize",
                "--mpc-split", "--party-map", cfg["party_map"],
                "--mpc-protocol", cfg["mpc_protocol"],
                "-o", str(recomp_br), "--json",
            ]
            pr = run_axiom(rc_cmd, zero_solvers=False)
            if pr.returncode != 0:
                raise RuntimeError(f"Byte-exact recompile {name} failed:\n{pr.stdout}\n{pr.stderr}")
            for suf in ("", ".L0.bristol", ".L1.bristol", ".joint.bristol"):
                orig_f = CIRCUITS_DIR / (f"{name}.bristol" if suf == "" else f"{name}{suf}")
                rec_f = tmp / (f"{name}.recomp.bristol" if suf == "" else f"{name}.recomp{suf}")
                assert orig_f.read_bytes().replace(b"\r\n", b"\n") == rec_f.read_bytes().replace(b"\r\n", b"\n"), \
                    f"{name}{suf}: byte-exact recompilation mismatch!"

            # Atomic zero-solver verify-lrat --netlist --receipt!
            pv = run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt),
                "--timeout-ms", "60000", "--json",
            ], zero_solvers=True)
            if pv.returncode != 0:
                raise RuntimeError(f"Zero-solver verify-lrat {name} failed:\n{pv.stdout}\n{pv.stderr}")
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

            # Zero-solver A11 + A11b MPC security audit
            pa = run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
            if pa.returncode != 0:
                raise RuntimeError(f"A11/A11b audit {name} failed:\n{pa.stdout}\n{pa.stderr}")
            arep = json.loads(pa.stdout)
            assert arep["status"] == "CLEAN" and int(arep["violations_found"]) == 0

            # 5-WAY TAMPER REJECTION (ALL under ZERO solvers!)
            # 1) Body-only source mutation partitioned strictly past `{`
            t_sp = tmp / f"{name}_t1_src.axiom"
            write_lf_text(t_sp, tamper_source_body_past_brace(sp.read_text(encoding="utf-8"), name))
            assert run_axiom([
                "verify-lrat", str(t_sp), "--function", name,
                "--netlist", str(br), "--receipt", str(rcpt), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: body-only source tamper NOT rejected"

            # 2) 1-gate Bristol netlist flip (AND -> XOR)
            t_br = tmp / f"{name}_t2_gate.bristol"
            write_lf_text(t_br, tamper_bristol_one_gate(br.read_text(encoding="utf-8")))
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(t_br), "--receipt", str(rcpt), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: 1-gate netlist tamper NOT rejected"

            # 3) receipts[0].lrat_hash_hex flip (TAMPER-1B)
            r_obj = json.loads(rcpt.read_text(encoding="utf-8"))
            r_obj["receipts"][0]["lrat_hash_hex"] = flip_hex_first_char(r_obj["receipts"][0]["lrat_hash_hex"])
            t_r3 = tmp / f"{name}_t3_lrat.json"
            write_lf_text(t_r3, json.dumps(r_obj) + "\n")
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_r3), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: receipts[0].lrat_hash_hex tamper NOT rejected"

            # 4) aggregate_receipt_blake3_hex flip
            r_obj = json.loads(rcpt.read_text(encoding="utf-8"))
            r_obj["aggregate_receipt_blake3_hex"] = flip_hex_first_char(r_obj["aggregate_receipt_blake3_hex"])
            t_r4 = tmp / f"{name}_t4_agg.json"
            write_lf_text(t_r4, json.dumps(r_obj) + "\n")
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_r4), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: aggregate_receipt_blake3_hex tamper NOT rejected"

            # 5) binwire_fn_hash_hex flip
            r_obj = json.loads(rcpt.read_text(encoding="utf-8"))
            r_obj["binwire_fn_hash_hex"] = flip_hex_first_char(r_obj["binwire_fn_hash_hex"])
            t_r5 = tmp / f"{name}_t5_binwire.json"
            write_lf_text(t_r5, json.dumps(r_obj) + "\n")
            assert run_axiom([
                "verify-lrat", str(sp), "--function", name,
                "--netlist", str(br), "--receipt", str(t_r5), "--json",
            ], zero_solvers=True).returncode != 0, f"{name}: binwire_fn_hash_hex tamper NOT rejected"

            tamper_total += 5
            tamper_passed += 5

            # Independent functional parity on monolithic AND split (L0, L1 -> joint)
            func_res = verify_functional_mono_and_split(cfg, mono, c_l0, c_l1, c_jt)

            # Semantic non-tautology mutant (fresh CaDiCaL must reject!)
            if do_compile:
                old_s, new_s = cfg["semantic_mutant"]
                src_text = sp.read_text(encoding="utf-8")
                head, sep, tail = src_text.partition("{\n")
                assert sep == "{\n" and old_s in tail, f"Mutant hook missing in {name}"
                mut_src = head + sep + tail.replace(old_s, new_s, 1)
                assert mut_src != src_text
                m_sp = tmp / f"mut_{name}.axiom"
                write_lf_text(m_sp, mut_src)
                pm = run_axiom(["verify-lrat", str(m_sp), "--function", name, "--timeout-ms", "15000", "--json"], zero_solvers=False)
                assert pm.returncode != 0, f"Semantic mutant for {name} was NOT rejected!"
                report["semantic_mutants_rejected"].append({
                    "function": name, "mutation": f"{old_s} -> {new_s}", "rejected": True,
                })

            ms = c_meta["mpc_split"]
            lanes = cfg["lanes"]
            report["circuits"][name] = {
                "kind": cfg["kind"],
                "lanes": lanes,
                "lane_bits": cfg["lane_bits"],
                "max_pop": cfg["max_pop"],
                "party_map": cfg["party_map"],
                "mpc_protocol": cfg["mpc_protocol"],
                "monolithic_gates": mono.num_gates,
                "monolithic_wires": mono.num_wires,
                "monolithic_and_count": mono.and_count,
                "monolithic_xor_count": mono.xor_count,
                "monolithic_inv_count": mono.inv_count,
                "l0_and_count": c_l0.and_count,
                "l1_and_count": c_l1.and_count,
                "joint_and_count": c_jt.and_count,
                "joint_xor_count": c_jt.xor_count,
                "joint_inv_count": c_jt.inv_count,
                "joint_and_depth": int(ms["report"]["joint_and_depth"]),
                "joint_ands_per_compound": round(c_jt.and_count / float(lanes), 3),
                "monolithic_ands_per_compound": round(mono.and_count / float(lanes), 3),
                "local_ands_offloaded": c_l0.and_count + c_l1.and_count,
                "half_gates_reduction_pct": round(float(ms["half_gates_reduction_pct"]), 4),
                "rep3_split_total_bits": int(ms["rep3_split"]["rep3_total_bits"]),
                "rep3_split_online_rounds": int(ms["rep3_split"]["rep3_online_rounds"]),
                "protocol_bytes": ms["protocol_bytes"],
                "self_xor_monolithic": mono.self_xor_count,
                "self_xor_l0": c_l0.self_xor_count,
                "self_xor_l1": c_l1.self_xor_count,
                "self_xor_joint": c_jt.self_xor_count,
                "has_blank_line_4": True,
                "bristol_sha256": sha256_file(br),
                "joint_bristol_sha256": sha256_file(CIRCUITS_DIR / f"{name}.joint.bristol"),
                "byte_exact_recompile": True,
                "atomic_combined_verified": True,
                "lrat_status": vrep["status"],
                "source_rup_steps": src_rup,
                "netlist_tv_rup_steps": net_rup,
                "total_rat_steps": 0,
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "netlist_tv_latency_us": int(vrep["netlist_translation"]["tcb_verify_latency_us"]),
                "a11_mpc_security": arep["status"],
                "tamper_5way_atomic_rejected": True,
                "functional_check": func_res,
            }
            print(
                f"[PASS] {name:38s} | monoAND={mono.and_count:3d} jointAND={c_jt.and_count:3d} ({c_jt.and_count/lanes:5.1f}/cmpd) "
                f"L0={c_l0.and_count:2d} L1={c_l1.and_count:2d} | self_xor=0 | RUP={src_rup}+{net_rup} RAT=0 | A11=CLEAN | 5-way=REJ",
                flush=True,
            )

        # === PART 2: Certify & Zero-Solver Verify ALL 7 u128 Lemmas ===
        lem_sp = SPECS_DIR / "packchem_lemmas.axiom"
        pa_lem = run_axiom(["audit", str(lem_sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
        assert pa_lem.returncode == 0
        arep_lem = json.loads(pa_lem.stdout)
        assert arep_lem["status"] == "CLEAN" and int(arep_lem["violations_found"]) == 0

        for fn_name in LEMMA_FUNCS:
            rcpt_p = RECEIPTS_DIR / f"{fn_name}.lrat.json"
            need_lem = do_compile and (
                force_recompile
                or not rcpt_p.exists()
                or lem_sp.stat().st_mtime > rcpt_p.stat().st_mtime
            )
            if need_lem:
                pl = run_axiom([
                    "verify-lrat", str(lem_sp), "--function", fn_name,
                    "--timeout-ms", "60000", "--json",
                ], zero_solvers=False)
                if pl.returncode != 0:
                    raise RuntimeError(f"Lemma {fn_name} certify failed:\n{pl.stdout}\n{pl.stderr}")
                write_lf_text(rcpt_p, json.dumps(json.loads(pl.stdout), indent=2) + "\n")

            # Zero-solver replay
            pv = run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name,
                "--receipt", str(rcpt_p), "--timeout-ms", "60000", "--json",
            ], zero_solvers=True)
            if pv.returncode != 0:
                raise RuntimeError(f"Lemma {fn_name} zero-solver replay failed:\n{pv.stdout}\n{pv.stderr}")
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT" and int(vrep["total_rat_steps"]) == 0
            rup = int(vrep["total_rup_steps"])
            total_src_rup += rup

            # 3-way tamper under zero solvers (body-only past `{`, binwire_fn_hash_hex, aggregate/receipt hash)
            t_sp = tmp / f"{fn_name}_tsrc.axiom"
            write_lf_text(t_sp, tamper_source_body_past_brace(lem_sp.read_text(encoding="utf-8"), fn_name))
            assert run_axiom([
                "verify-lrat", str(t_sp), "--function", fn_name, "--receipt", str(rcpt_p), "--json",
            ], zero_solvers=True).returncode != 0, f"Lemma {fn_name}: body tamper NOT rejected"

            r_b = json.loads(rcpt_p.read_text(encoding="utf-8"))
            r_b["binwire_fn_hash_hex"] = flip_hex_first_char(r_b["binwire_fn_hash_hex"])
            tb = tmp / f"{fn_name}_tb.json"
            write_lf_text(tb, json.dumps(r_b) + "\n")
            assert run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(tb), "--json",
            ], zero_solvers=True).returncode != 0, f"Lemma {fn_name}: binwire hash tamper NOT rejected"

            r_a = json.loads(rcpt_p.read_text(encoding="utf-8"))
            agg_key = "aggregate_receipt_blake3_hex" if "aggregate_receipt_blake3_hex" in r_a else "receipt_blake3_hex"
            r_a[agg_key] = flip_hex_first_char(r_a[agg_key])
            ta = tmp / f"{fn_name}_ta.json"
            write_lf_text(ta, json.dumps(r_a) + "\n")
            assert run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(ta), "--json",
            ], zero_solvers=True).returncode != 0, f"Lemma {fn_name}: receipt hash tamper NOT rejected"

            tamper_total += 3
            tamper_passed += 3
            report["lemmas"][fn_name] = {
                "lrat_status": vrep["status"],
                "rup_steps": rup,
                "rat_steps": 0,
                "tcb_verify_latency_us": int(vrep["tcb_verify_latency_us"]),
                "tamper_3way_rejected": True,
                "a11_mpc_security": arep_lem["status"],
            }
            print(f"[PASS] LEMMA {fn_name:44s} | RUP={rup:7d} RAT=0 | A11=CLEAN | 3-way=REJ", flush=True)

    circuit_src_rup = sum(v["source_rup_steps"] for v in report["circuits"].values())
    lemma_src_rup = sum(v["rup_steps"] for v in report["lemmas"].values())
    report["summary"] = {
        "circuits_certified": len(CIRCUIT_CONFIGS),
        "lemmas_certified": len(LEMMA_FUNCS),
        "total_receipts": len(CIRCUIT_CONFIGS) + len(LEMMA_FUNCS),
        "zero_z3_zero_cadical_replay": True,
        "all_atomic_combined_verified": True,
        "all_self_xor_zero": True,
        "all_byte_exact_recompiled": True,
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
    write_lf_text(REPORT_PATH, json.dumps(report, indent=2) + "\n")
    print(f"\nALL AXIOM v12.1.0 CERTIFICATIONS & ZERO-SOLVER VERIFICATIONS PASSED ({report['summary']['elapsed_s']}s) -> {REPORT_PATH}", flush=True)


if __name__ == "__main__":
    main()
