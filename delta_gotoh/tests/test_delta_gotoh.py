#!/usr/bin/env python3
"""Comprehensive pytest suite for Wave 3 Track 3C: Delta-Gotoh."""
from __future__ import annotations

import hashlib
import json
import os
import random
import subprocess
import tempfile
from pathlib import Path

import pytest

import sys

BASE_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE_DIR))

from verify_circuits import (  # noqa: E402
    AXIOM_BIN,
    AXIOM_CADICAL,
    CIRCUIT_SPECS,
    CIRCUITS_DIR,
    LEMMA_FUNCS,
    MATRIX_PARAMS,
    RECEIPTS_DIR,
    SPECS_DIR,
    flip_hex_first_char,
    parse_and_validate_bristol,
    ref_gotoh_1x1,
    ref_gotoh_2x2,
    run_axiom,
    tamper_bristol_one_gate,
    tamper_source_body,
)


def _gotoh_full_ref(seq_a: str, seq_b: str, M: int, lo: int, o: int, e: int, hb: int, semiglobal: bool = False) -> int:
    n, m = len(seq_a), len(seq_b)
    q = o + e
    NEG = -10**9
    H = [NEG] * (m + 1)
    F = [NEG] * (m + 1)
    H[0] = 0
    for j in range(1, min(m, hb) + 1):
        H[j] = 0 if semiglobal else -(o + j * e)
    for i in range(1, n + 1):
        Hc = [NEG] * (m + 1)
        Fc = [NEG] * (m + 1)
        if i <= hb:
            Hc[0] = -(o + i * e)
        E = NEG
        j_lo = max(1, i - hb)
        j_hi = min(m, i + hb)
        for j in range(j_lo, j_hi + 1):
            E = max(E - e, Hc[j - 1] - q) if (j - 1 >= i - hb) else NEG
            Fc[j] = max(F[j] - e, H[j] - q) if (j <= (i - 1) + hb) else NEG
            Hc[j] = max(H[j - 1] + (M if seq_a[i - 1] == seq_b[j - 1] else lo), E, Fc[j])
        H, F = Hc, Fc
    return max(H) if semiglobal else H[m]


def _delta_gotoh_grid_using_bristol(circ, matrix: str, seq_a: str, seq_b: str, hb: int, semiglobal: bool = False) -> int:
    """Execute full banded global or semi-global DP calling the compiled 1x1 Basic Bristol netlist cell-by-cell."""
    M, lo, o, e, w_u, w_p, _, _, z_shift = MATRIX_PARAMS[matrix]
    q = o + e
    w_ep = w_u + w_p
    mu = (1 << w_u) - 1
    mp = (1 << w_p) - 1
    mz = (1 << (3 if matrix in ("affine1", "bwamem") else 2)) - 1
    mp_base = {"A": 0, "C": 1, "G": 2, "T": 3}

    n, m = len(seq_a), len(seq_b)
    V_prev = [0] * (m + 1)
    Q_prev = [0] * (m + 1)
    for j in range(1, min(m, hb) + 1):
        V_prev[j] = q if semiglobal else (0 if j == 1 else o)

    diag_sum = 0
    for i in range(1, n + 1):
        j_lo = max(1, i - hb)
        j_hi = min(m, i + hb)
        u_l = (0 if i == 1 else o) if j_lo == 1 else 0
        p_l = 0
        V_cur = [0] * (m + 1)
        Q_cur = [0] * (m + 1)
        ab = mp_base[seq_a[i - 1]]
        for j in range(j_lo, j_hi + 1):
            v_t = V_prev[j] if j <= (i - 1) + hb else 0
            q_t = Q_prev[j] if j <= (i - 1) + hb else 0
            state = u_l | (p_l << w_u) | (v_t << w_ep) | (q_t << (w_ep + w_u))
            out = circ.eval_ints(ab, mp_base[seq_b[j - 1]], state)[0]
            u_new = out & mu
            p_new = (out >> w_u) & mp
            v_new = (out >> w_ep) & mu
            q_new = (out >> (w_ep + w_u)) & mp
            z_raw = (out >> (2 * w_ep)) & mz
            z_val = z_raw + z_shift
            if i == j:
                diag_sum += z_val - 2 * q
            u_l, p_l = u_new, p_new
            V_cur[j], Q_cur[j] = v_new, q_new
        V_prev, Q_prev = V_cur, Q_cur

    if not semiglobal:
        return diag_sum
    cur = -(o + n * e)
    best = cur
    for j in range(1, m + 1):
        cur += V_prev[j] - q
        if cur > best:
            best = cur
    return best


@pytest.mark.parametrize("name,matrix,kind,exp_ands", CIRCUIT_SPECS)
def test_bristol_structure_and_and_counts(name: str, matrix: str, kind: str, exp_ands: int) -> None:
    br = CIRCUITS_DIR / f"{name}.bristol"
    assert br.exists(), f"Missing {br}"
    raw = br.read_bytes()
    assert b"\r\n" not in raw, f"{br.name} must use pure LF endings"
    circ = parse_and_validate_bristol(br)
    assert circ.has_blank_line_4
    assert circ.and_count == exp_ands
    rep = json.loads((BASE_DIR / "circuit_verification_report.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(raw).hexdigest() == rep["circuits"][name]["bristol_sha256"]


@pytest.mark.parametrize("matrix,name", [
    ("affine1", "delta_gotoh_affine1_1x1"),
    ("minimap2", "delta_gotoh_minimap2_1x1"),
    ("bwamem", "delta_gotoh_bwamem_1x1"),
])
def test_bristol_1x1_full_grid_global_and_semiglobal_parity(matrix: str, name: str) -> None:
    """Fresh-seed differential test executing compiled Basic Bristol circuits across full banded global
    and semi-global Gotoh grids against independent textbook Gotoh H, E, F DP."""
    circ = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.bristol")
    M, lo, o, e = MATRIX_PARAMS[matrix][:4]
    rng = random.Random(9001 + len(matrix))
    for _ in range(8):
        seq_a = "".join(rng.choice("ACGT") for _ in range(24))
        seq_b = "".join(rng.choice("ACGT") for _ in range(24))
        assert _delta_gotoh_grid_using_bristol(circ, matrix, seq_a, seq_b, hb=5, semiglobal=False) == _gotoh_full_ref(seq_a, seq_b, M, lo, o, e, hb=5, semiglobal=False)
        read = "".join(rng.choice("ACGT") for _ in range(12))
        locus = "".join(rng.choice("ACGT") for _ in range(28))
        assert _delta_gotoh_grid_using_bristol(circ, matrix, read, locus, hb=28, semiglobal=True) == _gotoh_full_ref(read, locus, M, lo, o, e, hb=28, semiglobal=True)


@pytest.mark.parametrize("name,matrix", [
    ("delta_gotoh_affine1_2x2", "affine1"),
    ("delta_gotoh_minimap2_2x2", "minimap2"),
    ("delta_gotoh_bwamem_2x2", "bwamem"),
])
def test_bristol_2x2_fresh_seed_textbook_gotoh_parity(name: str, matrix: str) -> None:
    circ = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.bristol")
    M, lo, o, e, w_u, w_p, max_u, _, _ = MATRIX_PARAMS[matrix]
    w_ep = w_u + w_p
    rng = random.Random(77777 + len(name))
    checked = 0
    while checked < 80:
        p10 = rng.randint(0, o); u10 = rng.randint(0, max_u - p10)
        q01 = rng.randint(0, o); v01 = rng.randint(0, max_u - q01)
        if u10 + p10 + o > max_u + v01 or v01 + q01 + o > max_u + u10:
            continue
        p20 = rng.randint(0, o); u20_hi = min(max_u - p20, max_u - o + p10 - p20)
        q02 = rng.randint(0, o); v02_hi = min(max_u - q02, max_u - o + q01 - q02)
        if u20_hi < 0 or v02_hi < 0:
            continue
        u20 = rng.randint(0, u20_hi); v02 = rng.randint(0, v02_hi)
        a, b = rng.randint(0, 15), rng.randint(0, 15)
        state = (
            u10 | (p10 << w_u) | (u20 << w_ep) | (p20 << (w_ep + w_u))
            | (v01 << (2 * w_ep)) | (q01 << (2 * w_ep + w_u))
            | (v02 << (3 * w_ep)) | (q02 << (3 * w_ep + w_u))
        )
        assert circ.eval_ints(a, b, state)[0] == ref_gotoh_2x2(matrix, a, b, state)
        checked += 1


@pytest.mark.parametrize("name", [c[0] for c in CIRCUIT_SPECS])
def test_zero_z3_source_and_netlist_lrat_all8(name: str) -> None:
    """Replay BOTH source BV-LRAT (without --netlist) AND Netlist-TV (--netlist) with ZERO Z3 across all 8 circuits."""
    sp = SPECS_DIR / f"{name}.axiom"
    br = CIRCUITS_DIR / f"{name}.bristol"
    rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

    psrc = run_axiom(["verify-lrat", str(sp), "--function", name, "--receipt", str(rcpt), "--timeout-ms", "60000", "--json"], use_z3=False)
    assert psrc.returncode == 0, psrc.stdout + psrc.stderr
    srep = json.loads(psrc.stdout)
    assert srep["status"] == "VERIFIED_LRAT"
    assert srep["total_rat_steps"] == 0
    assert srep["hash_verified"] is True
    assert srep["total_rup_steps"] > 0

    pv = run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(rcpt), "--timeout-ms", "60000", "--json"], use_z3=False)
    assert pv.returncode == 0, pv.stdout + pv.stderr
    vrep = json.loads(pv.stdout)
    assert vrep["status"] == "VERIFIED_LRAT"
    assert vrep["certification_scope"] == "netlist_translation_validated"
    assert vrep["total_rat_steps"] == 0
    assert vrep["hash_verified"] is True


@pytest.mark.parametrize("name", [
    "delta_gotoh_affine1_1x1",
    "delta_gotoh_minimap2_1x1",
    "delta_gotoh_minimap2_2x2",
    "delta_gotoh_minimap2_wave4_u128",
])
def test_zero_z3_a11_and_5way_tamper(name: str) -> None:
    """Live zero-Z3 A11 + 5-way tamper (source body, 1-gate netlist, binwire, aggregate, source lrat_hash_hex)."""
    sp = SPECS_DIR / f"{name}.axiom"
    br = CIRCUITS_DIR / f"{name}.bristol"
    rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

    pa = run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], use_z3=False)
    assert pa.returncode == 0
    arep = json.loads(pa.stdout)
    assert arep["status"] == "CLEAN" and arep["violations_found"] == 0

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="dg_pytest_") as td:
        tmp = Path(td)
        # 1. Source body tamper strictly past `fn <name>(`
        tsp = tmp / "t.axiom"
        tsp.write_bytes(tamper_source_body(sp.read_text(encoding="utf-8"), name).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(tsp), "--function", name, "--netlist", str(br), "--receipt", str(rcpt), "--json"], use_z3=False).returncode != 0

        # 2. 1-gate Bristol netlist tamper (AND -> XOR)
        tbr = tmp / "t.bristol"
        tbr.write_bytes(tamper_bristol_one_gate(br.read_text(encoding="utf-8")).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(tbr), "--receipt", str(rcpt), "--json"], use_z3=False).returncode != 0

        # 3. binwire_fn_hash_hex tamper
        rb = json.loads(rcpt.read_text(encoding="utf-8"))
        rb["binwire_fn_hash_hex"] = flip_hex_first_char(rb["binwire_fn_hash_hex"])
        if "netlist_translation_receipt" in rb:
            rb["netlist_translation_receipt"]["binwire_fn_hash_hex"] = flip_hex_first_char(rb["netlist_translation_receipt"]["binwire_fn_hash_hex"])
        trb = tmp / "tb.json"; trb.write_bytes(json.dumps(rb).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(trb), "--json"], use_z3=False).returncode != 0

        # 4. aggregate_receipt_blake3_hex tamper
        ra = json.loads(rcpt.read_text(encoding="utf-8"))
        ra["aggregate_receipt_blake3_hex"] = flip_hex_first_char(ra["aggregate_receipt_blake3_hex"])
        if "netlist_translation_receipt" in ra:
            ra["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"] = flip_hex_first_char(ra["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"])
        tra = tmp / "ta.json"; tra.write_bytes(json.dumps(ra).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(tra), "--json"], use_z3=False).returncode != 0

        # 5. top-level source receipts[0]["lrat_hash_hex"] tamper (caught by non---netlist source BV-LRAT replay!)
        rs = json.loads(rcpt.read_text(encoding="utf-8"))
        rs["receipts"][0]["lrat_hash_hex"] = flip_hex_first_char(rs["receipts"][0]["lrat_hash_hex"])
        trs = tmp / "ts.json"; trs.write_bytes(json.dumps(rs).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--receipt", str(trs), "--json"], use_z3=False).returncode != 0


@pytest.mark.parametrize("fn_name", LEMMA_FUNCS)
def test_zero_z3_mathematical_lemmas(fn_name: str) -> None:
    lem_sp = SPECS_DIR / "delta_gotoh_lemmas.axiom"
    rcpt = RECEIPTS_DIR / f"{fn_name}.lrat.json"
    pv = run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(rcpt), "--timeout-ms", "60000", "--json"], use_z3=False)
    assert pv.returncode == 0, pv.stdout + pv.stderr
    vrep = json.loads(pv.stdout)
    assert vrep["status"] == "VERIFIED_LRAT" and vrep["total_rat_steps"] == 0


def test_master_benchmark_and_kill_gates() -> None:
    bm = json.loads((BASE_DIR / "benchmark_results.json").read_text(encoding="utf-8"))
    assert bm["kill_gates"]["KG-3C-0a"]["verdict"] == "PASS"
    assert bm["kill_gates"]["KG-3C-0b"]["verdict"] == "PASS"
    assert bm["kill_gates"]["KG-3C-0c"]["verdict"] == "PASS"
    assert bm["bristol_native_interop"]["exact_total_bit_triples"] == 684
    assert bm["bristol_native_interop"]["circuits_loaded"] == 8
    assert "CAP_NET_ADMIN" in bm["toolchain"]["network_measurement_disclosure"]

    # Check 100% exact Gotoh score parity and 0-bit leakage across ALL live 2PC Yao and 3PC Rep3 runs!
    for grp_name in ("baselines_yao", "delta_gotoh_yao", "rep3_3pc_live"):
        for sub_name, sub in bm[grp_name].items():
            for run_key, rec in sub.items():
                assert rec["score"] == rec["expected_score"], f"Score mismatch in {grp_name}.{sub_name}.{run_key}"
                assert rec["leakage_bits"] == 0, f"Nonzero leakage in {grp_name}.{sub_name}.{run_key}"
                assert rec["wall_time_s"] > 0 and rec["global_data_mb"] > 0

    ratios = bm["head_to_head_ratios"]
    assert ratios["n1000_minimap2_vs_sbitint16"]["comm_cut_x"] >= 8.0
    assert ratios["n1000_bwamem_vs_sbitint16"]["comm_cut_x"] >= 5.0
    assert ratios["n1000_minimap2_vs_sbitint16"]["localhost_speedup_x"] >= 25.0
    assert ratios["n1000_bwamem_vs_sbitint16"]["localhost_speedup_x"] >= 25.0
    assert ratios["semiglobal_150x1000_minimap2_vs_sbitint16"]["comm_cut_x"] >= 8.0
    assert ratios["semiglobal_150x1000_bwamem_vs_sbitint16"]["comm_cut_x"] >= 5.0
