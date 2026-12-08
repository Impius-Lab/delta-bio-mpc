#!/usr/bin/env python3
"""Comprehensive pytest suite for Wave 4 Lane 4D-1:
Certified Private Local Smith-Waterman-Gotoh & Private BLOSUM62 Protein Homology Alignment.
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import sys
import tempfile
from pathlib import Path

import pytest

BASE_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE_DIR))

from verify_circuits import (  # noqa: E402
    BLOSUM62,
    CIRCUIT_SPECS,
    CIRCUITS_DIR,
    LEMMA_FUNCS,
    RECEIPTS_DIR,
    SPECS_DIR,
    flip_hex_first_char,
    parse_and_validate_bristol,
    run_axiom,
    tamper_bristol_one_gate,
    tamper_source_body,
)

AA = "ARNDCQEGHILKMFPSTWYV"
DNA = "ACGT"
DNA_MAP = {"A": 0, "C": 1, "G": 2, "T": 3}


def _ref_dna_swg_grid(seq_a: str, seq_b: str) -> int:
    m, n = len(seq_a), len(seq_b)
    NEG = -10**9
    H = [0] * (n + 1)
    F = [NEG] * (n + 1)
    best = 0
    for i in range(1, m + 1):
        Hc = [0] * (n + 1)
        Fc = [NEG] * (n + 1)
        E = NEG
        for j in range(1, n + 1):
            E = max(E - 1, Hc[j - 1] - 3)
            Fc[j] = max(F[j] - 1, H[j] - 3)
            s = 1 if seq_a[i - 1] == seq_b[j - 1] else -2
            Hc[j] = max(0, H[j - 1] + s, E, Fc[j])
            if Hc[j] > best:
                best = Hc[j]
        H, F = Hc, Fc
    return best


def _bristol_dna_swg_grid(circ, seq_a: str, seq_b: str) -> int:
    m, n = len(seq_a), len(seq_b)
    V = [3] * (n + 1)
    Q = [0] * (n + 1)
    H_prev = [0] * (n + 1)
    hit = 0
    for i in range(1, m + 1):
        u_l, p_l = 3, 0
        Vc = [3] * (n + 1)
        Qc = [0] * (n + 1)
        Hc = [0] * (n + 1)
        ab = DNA_MAP[seq_a[i - 1]]
        for j in range(1, n + 1):
            st = u_l | (p_l << 3) | (V[j] << 5) | (Q[j] << 8) | (H_prev[j - 1] << 10) | (hit << 16)
            out = circ.eval_ints(ab, DNA_MAP[seq_b[j - 1]], st)[0]
            u_l = out & 7
            p_l = (out >> 3) & 3
            Vc[j] = (out >> 5) & 7
            Qc[j] = (out >> 8) & 3
            Hc[j] = (out >> 10) & 63
            hit = (out >> 16) & 1
        V, Q, H_prev = Vc, Qc, Hc
    return hit


def _ref_prot_sg_grid(a_idx: list[int], b_idx: list[int], o: int) -> int:
    m, n = len(a_idx), len(b_idx)
    q = o + 1
    NEG = -10**9
    H = [0] * (n + 1)
    F = [NEG] * (n + 1)
    for i in range(1, m + 1):
        Hc = [0] * (n + 1)
        Hc[0] = -(o + i)
        Fc = [NEG] * (n + 1)
        E = NEG
        row = BLOSUM62[a_idx[i - 1]]
        for j in range(1, n + 1):
            E = max(E - 1, Hc[j - 1] - q)
            Fc[j] = max(F[j] - 1, H[j] - q)
            Hc[j] = max(H[j - 1] + row[b_idx[j - 1]], E, Fc[j])
        H, F = Hc, Fc
    return max(H)


def _bristol_prot_sg_grid(circ, a_idx: list[int], b_idx: list[int], o: int, w_u: int, rng: random.Random) -> int:
    m, n = len(a_idx), len(b_idx)
    q = o + 1
    mu = (1 << w_u) - 1
    w_ep = w_u + 4
    V = [q] * (n + 1)
    Q = [0] * (n + 1)
    for i in range(1, m + 1):
        u_l = 0 if i == 1 else o
        p_l = 0
        Vc = [q] * (n + 1)
        Qc = [0] * (n + 1)
        row = BLOSUM62[a_idx[i - 1]]
        for j in range(1, n + 1):
            sp = row[b_idx[j - 1]] + 4
            r_s = rng.randint(0, 15)
            y_s = sp ^ r_s
            st = u_l | (p_l << w_u) | (V[j] << w_ep) | (Q[j] << (w_ep + w_u))
            out = circ.eval_ints(r_s, y_s, st)[0]
            u_l = out & mu
            p_l = (out >> w_u) & 15
            Vc[j] = (out >> w_ep) & mu
            Qc[j] = (out >> (w_ep + w_u)) & 15
        V, Q = Vc, Qc
    cur = -(o + m)
    best = cur
    for j in range(1, n + 1):
        cur += V[j] - q
        if cur > best:
            best = cur
    return best


def _ref_prot_swg_grid(a_idx: list[int], b_idx: list[int]) -> int:
    m, n = len(a_idx), len(b_idx)
    NEG = -10**9
    H = [0] * (n + 1)
    F = [NEG] * (n + 1)
    best = 0
    for i in range(1, m + 1):
        Hc = [0] * (n + 1)
        Fc = [NEG] * (n + 1)
        E = NEG
        row = BLOSUM62[a_idx[i - 1]]
        for j in range(1, n + 1):
            E = max(E - 1, Hc[j - 1] - 10)
            Fc[j] = max(F[j] - 1, H[j] - 10)
            Hc[j] = max(0, H[j - 1] + row[b_idx[j - 1]], E, Fc[j])
            if Hc[j] > best:
                best = Hc[j]
        H, F = Hc, Fc
    return best


def _bristol_prot_swg_grid(circ, a_idx: list[int], b_idx: list[int], h_bits: int, rng: random.Random) -> int:
    m, n = len(a_idx), len(b_idx)
    hm = (1 << h_bits) - 1
    V = [10] * (n + 1)
    Q = [0] * (n + 1)
    H_prev = [0] * (n + 1)
    hit = 0
    for i in range(1, m + 1):
        u_l, p_l = 10, 0
        Vc = [10] * (n + 1)
        Qc = [0] * (n + 1)
        Hc = [0] * (n + 1)
        row = BLOSUM62[a_idx[i - 1]]
        for j in range(1, n + 1):
            sp = row[b_idx[j - 1]] + 4
            r_s = rng.randint(0, 15)
            y_s = sp ^ r_s
            st = u_l | (p_l << 5) | (V[j] << 9) | (Q[j] << 14) | (H_prev[j - 1] << 18) | (hit << (18 + h_bits))
            out = circ.eval_ints(r_s, y_s, st)[0]
            u_l = out & 31
            p_l = (out >> 5) & 15
            Vc[j] = (out >> 9) & 31
            Qc[j] = (out >> 14) & 15
            Hc[j] = (out >> 18) & hm
            hit = (out >> (18 + h_bits)) & 1
        V, Q, H_prev = Vc, Qc, Hc
    return hit


def test_pure_utf8_lf_artifacts() -> None:
    checked = 0
    for pat in ("specs/*.axiom", "circuits/*.bristol", "circuits/*.lrat.json", "receipts/*.lrat.json", "*.md"):
        for p in BASE_DIR.glob(pat):
            raw = p.read_bytes()
            assert b"\r\n" not in raw, f"CRLF detected in {p}"
            raw.decode("utf-8")
            checked += 1
    assert checked >= 35


@pytest.mark.parametrize("name,kind,exp_ands,cells,party_map", CIRCUIT_SPECS)
def test_bristol_structure_and_sha256(name: str, kind: str, exp_ands: int | None, cells: int, party_map: str | None) -> None:
    br = CIRCUITS_DIR / f"{name}.bristol"
    assert br.exists(), f"Missing {br}"
    raw = br.read_bytes()
    assert b"\r\n" not in raw
    circ = parse_and_validate_bristol(br)
    assert circ.has_blank_line_4
    if exp_ands is not None:
        assert circ.and_count == exp_ands
    rep = json.loads((BASE_DIR / "circuit_verification_report.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(raw).hexdigest() == rep["circuits"][name]["bristol_sha256"]
    if party_map is not None:
        for suf in ("L0", "L1", "joint"):
            sp = CIRCUITS_DIR / f"{name}.{suf}.bristol"
            assert sp.exists(), f"Missing split netlist {sp}"
            sc = parse_and_validate_bristol(sp)
            assert sc.has_blank_line_4


def test_blosum62_split_l0_l1_joint_exhaustive_400() -> None:
    c_mono = parse_and_validate_bristol(CIRCUITS_DIR / "blosum62_lut_split_demo.bristol")
    c_l0 = parse_and_validate_bristol(CIRCUITS_DIR / "blosum62_lut_split_demo.L0.bristol")
    c_l1 = parse_and_validate_bristol(CIRCUITS_DIR / "blosum62_lut_split_demo.L1.bristol")
    c_jt = parse_and_validate_bristol(CIRCUITS_DIR / "blosum62_lut_split_demo.joint.bristol")
    assert c_l0.and_count == 30 and c_l1.and_count == 30 and c_jt.and_count == 72
    for a in range(20):
        l0_out = c_l0.eval_ints(a)[0]
        for b in range(20):
            l1_out = c_l1.eval_ints(b)[0]
            got_jt = c_jt.eval_ints(l0_out, l1_out)[0]
            got_mono = c_mono.eval_ints(a, b)[0]
            exp = BLOSUM62[a][b] + 4
            assert got_mono == exp and got_jt == exp


def test_bristol_full_grid_dna_local_swg_parity() -> None:
    circ = parse_and_validate_bristol(CIRCUITS_DIR / "dna_local_swg_minimap2_1x1.bristol")
    rng = random.Random(42001)
    # Test both NO_HIT (random short) and HIT (embedded >= 64 bp conserved homology)
    for trial in range(4):
        q = "".join(rng.choice(DNA) for _ in range(72))
        db_no = "".join(rng.choice(DNA) for _ in range(90))
        ref_no = _ref_dna_swg_grid(q, db_no)
        assert _bristol_dna_swg_grid(circ, q, db_no) == (1 if ref_no >= 64 else 0)
        # Construct definite HIT with 2-bp indel + SNPs
        db_hit = list(db_no)
        hom = q[:30] + q[32:70]
        db_hit[10 : 10 + len(hom)] = list(hom)
        db_hit_s = "".join(db_hit)
        ref_h = _ref_dna_swg_grid(q, db_hit_s)
        assert ref_h >= 64
        assert _bristol_dna_swg_grid(circ, q, db_hit_s) == 1


@pytest.mark.parametrize("name,o,w_u", [
    ("protein_blosum62_o9_1x1", 9, 5),
    ("protein_blosum62_o11_1x1", 11, 6),
])
def test_bristol_full_grid_protein_semiglobal_parity(name: str, o: int, w_u: int) -> None:
    circ = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.bristol")
    rng = random.Random(43001 + o)
    for _ in range(6):
        a = [rng.randint(0, 19) for _ in range(16)]
        b = [rng.randint(0, 19) for _ in range(32)]
        assert _bristol_prot_sg_grid(circ, a, b, o, w_u, rng) == _ref_prot_sg_grid(a, b, o)


@pytest.mark.parametrize("name,h_bits", [
    ("protein_blosum62_local_swg_k6_1x1", 6),
    ("protein_blosum62_local_swg_k7_1x1", 7),
])
def test_bristol_full_grid_protein_local_swg_parity(name: str, h_bits: int) -> None:
    circ = parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.bristol")
    rng = random.Random(44001 + h_bits)
    tau = 1 << h_bits
    for _ in range(4):
        a = [rng.randint(0, 19) for _ in range(32)]
        b_no = [rng.randint(0, 19) for _ in range(48)]
        ref_no = _ref_prot_swg_grid(a, b_no)
        assert _bristol_prot_swg_grid(circ, a, b_no, h_bits, rng) == (1 if ref_no >= tau else 0)
        b_hit = b_no[:]
        b_hit[8:38] = a[:30]
        ref_h = _ref_prot_swg_grid(a, b_hit)
        assert ref_h >= tau
        assert _bristol_prot_swg_grid(circ, a, b_hit, h_bits, rng) == 1


@pytest.mark.parametrize("name", [c[0] for c in CIRCUIT_SPECS])
def test_zero_z3_zero_cadical_atomic_netlist_lrat_all11(name: str) -> None:
    sp = SPECS_DIR / f"{name}.axiom"
    br = CIRCUITS_DIR / f"{name}.bristol"
    rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"
    pv = run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(rcpt), "--timeout-ms", "60000", "--json"], zero_solvers=True)
    assert pv.returncode == 0, pv.stdout + pv.stderr
    vrep = json.loads(pv.stdout)
    assert vrep["status"] == "VERIFIED_LRAT"
    assert vrep["certification_scope"] == "netlist_translation_validated"
    assert vrep["atomic_combined_verified"] is True
    assert vrep["total_rat_steps"] == 0
    assert vrep["hash_verified"] is True


@pytest.mark.parametrize("fn_name", LEMMA_FUNCS)
def test_zero_z3_zero_cadical_mathematical_lemmas_all6(fn_name: str) -> None:
    lem_sp = SPECS_DIR / "delta_swg_lemmas.axiom"
    rcpt = RECEIPTS_DIR / f"{fn_name}.lrat.json"
    pv = run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(rcpt), "--timeout-ms", "60000", "--json"], zero_solvers=True)
    assert pv.returncode == 0, pv.stdout + pv.stderr
    vrep = json.loads(pv.stdout)
    assert vrep["status"] == "VERIFIED_LRAT"
    assert vrep["total_rat_steps"] == 0
    assert vrep["hash_verified"] is True


@pytest.mark.parametrize("name", [
    "dna_local_swg_minimap2_1x1",
    "protein_blosum62_o9_1x1",
    "protein_blosum62_local_swg_k6_1x1",
    "protein_blosum62_o9_wave2_u256",
    "blosum62_lut_split_demo",
])
def test_zero_solver_a11_and_atomic_5way_tamper(name: str) -> None:
    sp = SPECS_DIR / f"{name}.axiom"
    br = CIRCUITS_DIR / f"{name}.bristol"
    rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

    pa = run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
    assert pa.returncode == 0
    arep = json.loads(pa.stdout)
    assert arep["status"] == "CLEAN" and arep["violations_found"] == 0

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w4d_pytest_") as td:
        tmp = Path(td)
        # 1. Source body past `fn`
        tsp = tmp / "t.axiom"
        tsp.write_bytes(tamper_source_body(sp.read_text(encoding="utf-8"), name).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(tsp), "--function", name, "--netlist", str(br), "--receipt", str(rcpt), "--json"], zero_solvers=True).returncode != 0

        # 2. 1-gate Bristol netlist AND -> XOR
        tbr = tmp / "t.bristol"
        tbr.write_bytes(tamper_bristol_one_gate(br.read_text(encoding="utf-8")).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(tbr), "--receipt", str(rcpt), "--json"], zero_solvers=True).returncode != 0

        # 3. binwire_fn_hash_hex
        rb = json.loads(rcpt.read_text(encoding="utf-8"))
        rb["binwire_fn_hash_hex"] = flip_hex_first_char(rb["binwire_fn_hash_hex"])
        if "netlist_translation_receipt" in rb:
            rb["netlist_translation_receipt"]["binwire_fn_hash_hex"] = flip_hex_first_char(rb["netlist_translation_receipt"]["binwire_fn_hash_hex"])
        trb = tmp / "tb.json"; trb.write_bytes(json.dumps(rb).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(trb), "--json"], zero_solvers=True).returncode != 0

        # 4. aggregate_receipt_blake3_hex
        ra = json.loads(rcpt.read_text(encoding="utf-8"))
        ra["aggregate_receipt_blake3_hex"] = flip_hex_first_char(ra["aggregate_receipt_blake3_hex"])
        if "netlist_translation_receipt" in ra:
            ra["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"] = flip_hex_first_char(ra["netlist_translation_receipt"]["aggregate_receipt_blake3_hex"])
        tra = tmp / "ta.json"; tra.write_bytes(json.dumps(ra).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(tra), "--json"], zero_solvers=True).returncode != 0

        # 5. TAMPER-1B atomic check: top-level receipts[0]["lrat_hash_hex"] caught WITH --netlist!
        rs = json.loads(rcpt.read_text(encoding="utf-8"))
        rs["receipts"][0]["lrat_hash_hex"] = flip_hex_first_char(rs["receipts"][0]["lrat_hash_hex"])
        trs = tmp / "ts.json"; trs.write_bytes(json.dumps(rs).encode("utf-8"))
        assert run_axiom(["verify-lrat", str(sp), "--function", name, "--netlist", str(br), "--receipt", str(trs), "--json"], zero_solvers=True).returncode != 0


def test_master_benchmark_live_parity_and_zero_leakage() -> None:
    bm = json.loads((BASE_DIR / "benchmark_results.json").read_text(encoding="utf-8"))
    assert bm["kill_gates"]["KG-4D-0"]["verdict"] == "PASS"
    assert bm["kill_gates"]["KG-4D-CERT"]["verdict"] == "PASS"
    assert bm["kill_gates"]["KG-4D-LIVE"]["verdict"] == "PASS"
    assert bm["bristol_native_interop"]["circuits_loaded"] == 12
    assert bm["bristol_native_interop"]["exact_total_bit_triples"] == 1361
    assert "CAP_NET_ADMIN" in bm["toolchain"]["network_measurement_disclosure"]

    # Zero-leakage byte-identical HIT vs NO_HIT checks across all DNA & Protein SWG protocols
    zl = bm["zero_leakage_checks"]
    assert len(zl) >= 16
    for chk in zl:
        assert chk["byte_identical"] is True
        assert chk["hit_global_mb"] == chk["nohit_global_mb"]
        assert chk["hit_rounds"] == chk["nohit_rounds"]

    # Exact score/hit parity across all live workloads
    for grp in ("textbook_sbitint16_yao", "textbook_sbitint16_rep3", "delta_swg_yao", "delta_swg_rep3"):
        for k, rec in bm["dna_local_swg"][grp].items():
            assert rec["hit"] == rec["expected_hit"], f"DNA SWG mismatch {grp}.{k}"
            assert rec["wall_time_s"] > 0 and rec["global_data_mb"] > 0

    for grp in ("delta_gotoh_rep3", "delta_gotoh_yao"):
        for k, rec in bm["protein_blosum62_semiglobal"][grp].items():
            assert rec["score"] == rec["expected_score"], f"Protein SG mismatch {grp}.{k}"
            assert rec["leakage_bits"] == 0

    for grp in ("delta_swg_rep3", "delta_swg_yao"):
        for k, rec in bm["protein_blosum62_local_swg"][grp].items():
            assert rec["hit"] == rec["expected_hit"], f"Protein SWG mismatch {grp}.{k}"
            assert rec["nohit_verified"] is True
            assert rec["leakage_bits"] == 0
            if grp == "delta_swg_rep3":
                assert rec["global_data_mb"] < 5.0, f"Rep3 SWG exceeded 5 MB target: {k} -> {rec['global_data_mb']}"

    # Verify RESULTS.md exists and contains key benchmark figures without drift
    res_md = (BASE_DIR / "RESULTS.md").read_text(encoding="utf-8")
    assert "CAP_NET_ADMIN" in res_md
    assert "1,361" in res_md
    assert "4,271,181" in res_md
