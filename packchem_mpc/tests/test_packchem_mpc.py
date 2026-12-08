#!/usr/bin/env python3
"""Comprehensive pytest Verification Suite for Wave 5A PackChem-MPC.

Covers:
  - Pinned AXIOM v12.1.0 SHA-256 & version
  - Strict Basic Bristol validation + enforced self_xor == 0 on all 20 netlists (5 x {mono, L0, L1, joint})
  - Zero-solver atomic `verify-lrat --netlist --receipt` replay (nonexistent Z3 & CaDiCaL)
  - Full 5-way tamper rejection on all 5 circuits (strictly body-only past `{`)
  - Byte-exact `--optimize --mpc-split` recompilation on all 20 netlists
  - Zero-Z3 A11/A11b `audit --mode mpc-security` CLEAN on all 6 `.axiom` files
  - Zero-solver replay + 3-way tamper on all 7 `u128` lemmas in `packchem_lemmas.axiom`
  - Pure-Python FDA-64 drug corpus & knife-edge 0/1 division-free linearization parity
  - Live WSL2 MP-SPDZ v0.4.4 Phase-0 Kill-Gate & 1k/10k/100k benchmark + 0-bit leakage integrity
  - Dynamic `Decimal.quantize(..., ROUND_HALF_UP)` JSON-to-`RESULTS.md` parity
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import pytest

BASE_DIR = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = BASE_DIR / "scripts"
SPECS_DIR = BASE_DIR / "axiom_specs"
CIRCUITS_DIR = BASE_DIR / "circuits"
RECEIPTS_DIR = BASE_DIR / "receipts"
DATA_DIR = BASE_DIR / "data"
RESULTS_MD = BASE_DIR / "RESULTS.md"

sys.path.insert(0, str(SCRIPTS_DIR))
import compile_and_verify_axiom as cva  # noqa: E402
import build_drug_corpus as bdc  # noqa: E402


def q_dec(val: float | int | str, places: str) -> str:
    return str(Decimal(str(val)).quantize(Decimal(places), rounding=ROUND_HALF_UP))


def test_axiom_binary_pinned_v1210() -> None:
    assert cva.AXIOM_BIN.exists(), f"Missing {cva.AXIOM_BIN}"
    assert cva.sha256_file(cva.AXIOM_BIN) == cva.EXPECTED_AXIOM_SHA256
    p = cva.run_axiom(["--version"], zero_solvers=True)
    assert p.returncode == 0
    assert "12.1.0" in p.stdout


@pytest.mark.parametrize("cfg", cva.CIRCUIT_CONFIGS, ids=[c["name"] for c in cva.CIRCUIT_CONFIGS])
def test_circuit_bristol_strict_zero_self_xor_and_functional_parity(cfg: dict) -> None:
    name = cfg["name"]
    mono = cva.parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.bristol")
    c_l0 = cva.parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L0.bristol")
    c_l1 = cva.parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.L1.bristol")
    c_jt = cva.parse_and_validate_bristol(CIRCUITS_DIR / f"{name}.joint.bristol")

    for circ in (mono, c_l0, c_l1, c_jt):
        assert circ.has_blank_line_4
        assert circ.self_xor_count == 0, f"{circ.path.name}: self_xor={circ.self_xor_count} != 0"

    func = cva.verify_functional_mono_and_split(cfg, mono, c_l0, c_l1, c_jt)
    assert func["mono_and_split_exact_parity"] is True
    assert func["trials_verified"] >= 200


@pytest.mark.parametrize("cfg", cva.CIRCUIT_CONFIGS, ids=[c["name"] for c in cva.CIRCUIT_CONFIGS])
def test_circuit_zero_solver_atomic_lrat_a11_and_5way_tamper(cfg: dict) -> None:
    name = cfg["name"]
    sp = SPECS_DIR / f"{name}.axiom"
    br = CIRCUITS_DIR / f"{name}.bristol"
    rcpt = CIRCUITS_DIR / f"{name}.bristol.lrat.json"

    # Pure LF receipts & specs
    for f in (sp, br, rcpt):
        assert b"\r\n" not in f.read_bytes(), f"{f.name} contains CRLF"

    # 1. Zero-solver atomic verify-lrat --netlist --receipt (nonexistent Z3 + CaDiCaL)
    pv = cva.run_axiom([
        "verify-lrat", str(sp), "--function", name,
        "--netlist", str(br), "--receipt", str(rcpt),
        "--timeout-ms", "60000", "--json",
    ], zero_solvers=True)
    assert pv.returncode == 0, f"{name} zero-solver replay failed: {pv.stdout}\n{pv.stderr}"
    vrep = json.loads(pv.stdout)
    assert vrep["status"] == "VERIFIED_LRAT"
    assert vrep["atomic_combined_verified"] is True
    assert vrep["source_contract_verified"] is True
    assert vrep["netlist_translation_verified"] is True
    assert vrep["hash_verified"] is True
    assert int(vrep["total_rat_steps"]) == 0
    assert int(vrep["netlist_translation"]["total_rat_steps"]) == 0

    # 2. Zero-solver A11 + A11b MPC security audit
    pa = cva.run_axiom(["audit", str(sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
    assert pa.returncode == 0
    arep = json.loads(pa.stdout)
    assert arep["status"] == "CLEAN" and int(arep["violations_found"]) == 0

    # 3. 5-way tamper rejection ALL under ZERO solvers!
    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w5a_tamp_") as td:
        tmp = Path(td)

        # (1) Body-only source mutation partitioned strictly past `{`
        orig_src = sp.read_text(encoding="utf-8")
        mut_src = cva.tamper_source_body_past_brace(orig_src, name)
        t_src = tmp / f"{name}_t1.axiom"
        cva.write_lf_text(t_src, mut_src)
        assert cva.run_axiom([
            "verify-lrat", str(t_src), "--function", name,
            "--netlist", str(br), "--receipt", str(rcpt), "--json",
        ], zero_solvers=True).returncode != 0

        # (2) 1-gate netlist flip (AND -> XOR)
        t_br = tmp / f"{name}_t2.bristol"
        cva.write_lf_text(t_br, cva.tamper_bristol_one_gate(br.read_text(encoding="utf-8")))
        assert cva.run_axiom([
            "verify-lrat", str(sp), "--function", name,
            "--netlist", str(t_br), "--receipt", str(rcpt), "--json",
        ], zero_solvers=True).returncode != 0

        # (3) receipts[0].lrat_hash_hex flip (TAMPER-1B)
        r3 = json.loads(rcpt.read_text(encoding="utf-8"))
        r3["receipts"][0]["lrat_hash_hex"] = cva.flip_hex_first_char(r3["receipts"][0]["lrat_hash_hex"])
        t_r3 = tmp / f"{name}_t3.json"
        cva.write_lf_text(t_r3, json.dumps(r3) + "\n")
        assert cva.run_axiom([
            "verify-lrat", str(sp), "--function", name,
            "--netlist", str(br), "--receipt", str(t_r3), "--json",
        ], zero_solvers=True).returncode != 0

        # (4) aggregate_receipt_blake3_hex flip
        r4 = json.loads(rcpt.read_text(encoding="utf-8"))
        r4["aggregate_receipt_blake3_hex"] = cva.flip_hex_first_char(r4["aggregate_receipt_blake3_hex"])
        t_r4 = tmp / f"{name}_t4.json"
        cva.write_lf_text(t_r4, json.dumps(r4) + "\n")
        assert cva.run_axiom([
            "verify-lrat", str(sp), "--function", name,
            "--netlist", str(br), "--receipt", str(t_r4), "--json",
        ], zero_solvers=True).returncode != 0

        # (5) binwire_fn_hash_hex flip
        r5 = json.loads(rcpt.read_text(encoding="utf-8"))
        r5["binwire_fn_hash_hex"] = cva.flip_hex_first_char(r5["binwire_fn_hash_hex"])
        t_r5 = tmp / f"{name}_t5.json"
        cva.write_lf_text(t_r5, json.dumps(r5) + "\n")
        assert cva.run_axiom([
            "verify-lrat", str(sp), "--function", name,
            "--netlist", str(br), "--receipt", str(t_r5), "--json",
        ], zero_solvers=True).returncode != 0


@pytest.mark.parametrize("cfg", cva.CIRCUIT_CONFIGS, ids=[c["name"] for c in cva.CIRCUIT_CONFIGS])
def test_mpc_split_byte_exact_recompilation(cfg: dict) -> None:
    name = cfg["name"]
    sp = SPECS_DIR / f"{name}.axiom"
    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w5a_recomp_") as td:
        tmp = Path(td)
        out_br = tmp / f"{name}.bristol"
        pr = cva.run_axiom([
            "compile", str(sp), "--target", "bristol", "--optimize",
            "--mpc-split", "--party-map", cfg["party_map"],
            "--mpc-protocol", cfg["mpc_protocol"],
            "-o", str(out_br), "--json",
        ], zero_solvers=False)
        assert pr.returncode == 0, f"Recompile {name} failed: {pr.stdout}\n{pr.stderr}"
        for suf in (".bristol", ".L0.bristol", ".L1.bristol", ".joint.bristol"):
            orig = (CIRCUITS_DIR / f"{name}{suf}").read_bytes().replace(b"\r\n", b"\n")
            rec = (tmp / f"{name}{suf}").read_bytes().replace(b"\r\n", b"\n")
            assert orig == rec, f"{name}{suf}: byte-exact recompilation mismatch"


def test_u128_lemmas_zero_solver_replay_a11_and_3way_tamper() -> None:
    lem_sp = SPECS_DIR / "packchem_lemmas.axiom"
    assert b"\r\n" not in lem_sp.read_bytes()

    pa = cva.run_axiom(["audit", str(lem_sp), "--mode", "mpc-security", "--json"], zero_solvers=True)
    assert pa.returncode == 0
    arep = json.loads(pa.stdout)
    assert arep["status"] == "CLEAN" and int(arep["violations_found"]) == 0

    tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
    with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="w5a_lem_") as td:
        tmp = Path(td)
        for fn_name in cva.LEMMA_FUNCS:
            rcpt_p = RECEIPTS_DIR / f"{fn_name}.lrat.json"
            assert b"\r\n" not in rcpt_p.read_bytes()
            pv = cva.run_axiom([
                "verify-lrat", str(lem_sp), "--function", fn_name,
                "--receipt", str(rcpt_p), "--timeout-ms", "60000", "--json",
            ], zero_solvers=True)
            assert pv.returncode == 0, f"Lemma {fn_name} failed: {pv.stdout}"
            vrep = json.loads(pv.stdout)
            assert vrep["status"] == "VERIFIED_LRAT" and int(vrep["total_rat_steps"]) == 0

            # 3-way tamper under zero solvers
            t_sp = tmp / f"{fn_name}_src.axiom"
            cva.write_lf_text(t_sp, cva.tamper_source_body_past_brace(lem_sp.read_text(encoding="utf-8"), fn_name))
            assert cva.run_axiom(["verify-lrat", str(t_sp), "--function", fn_name, "--receipt", str(rcpt_p), "--json"], zero_solvers=True).returncode != 0

            rb = json.loads(rcpt_p.read_text(encoding="utf-8"))
            rb["binwire_fn_hash_hex"] = cva.flip_hex_first_char(rb["binwire_fn_hash_hex"])
            tb = tmp / f"{fn_name}_b.json"; cva.write_lf_text(tb, json.dumps(rb) + "\n")
            assert cva.run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(tb), "--json"], zero_solvers=True).returncode != 0

            ra = json.loads(rcpt_p.read_text(encoding="utf-8"))
            agg_k = "aggregate_receipt_blake3_hex" if "aggregate_receipt_blake3_hex" in ra else "receipt_blake3_hex"
            ra[agg_k] = cva.flip_hex_first_char(ra[agg_k])
            ta = tmp / f"{fn_name}_a.json"; cva.write_lf_text(ta, json.dumps(ra) + "\n")
            assert cva.run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--receipt", str(ta), "--json"], zero_solvers=True).returncode != 0


def test_fda_drug_corpus_and_knife_edge_linearization() -> None:
    manifest = json.loads((DATA_DIR / "drug_corpus_manifest.json").read_text(encoding="utf-8"))
    assert manifest["num_real_fda_drugs"] == 64
    assert len(bdc.FDA_DRUGS) == 64

    # Re-verify SHA-256 of 1k libraries on disk
    for key, fname in [("ecfp2048", "lib_1k_ecfp2048.bin"), ("ecfp1024", "lib_1k_ecfp1024.bin"), ("maccs166", "lib_1k_maccs166.bin")]:
        got = hashlib.sha256((DATA_DIR / fname).read_bytes()).hexdigest()
        assert got == manifest["lib_1k_sha256"][key]

    # Verify knife-edge 0/1 boundaries algebraically
    for item in manifest["knife_edge_ecfp2048"]:
        a, b, ch, cm = item["a"], item["b"], item["c_hit"], item["c_miss"]
        assert ch == cm + 1
        m = item["metric"]
        if m == "substruct":
            assert ch == a and cm < a
        else:
            params = {
                "tanimoto_050": (1, 2, 1, 1, 1),
                "tanimoto_070": (7, 10, 1, 1, 1),
                "tanimoto_075": (3, 4, 1, 1, 1),
                "tanimoto_080": (4, 5, 1, 1, 1),
                "tanimoto_085": (17, 20, 1, 1, 1),
                "tversky_90_10_085": (17, 20, 9, 1, 10),
                "dice_085": (17, 20, 1, 1, 2),
            }[m]
            p, q, an, bn, d = params
            lhs_coeff = q * d + p * (an + bn - d)
            rhs = p * (an * a + bn * b)
            assert lhs_coeff * ch >= rhs
            assert lhs_coeff * cm < rhs


def test_live_mpspdz_phase0_and_benchmarks_integrity() -> None:
    p0 = json.loads((DATA_DIR / "phase0_killgate_results.json").read_text(encoding="utf-8"))
    for k in ("ecfp4_2048_5lane", "ecfp4_1024_5lane", "maccs_166_8lane"):
        assert p0[k]["random_1000_plus_adv"]["mismatches"] == 0
        assert p0[k]["random_1000_plus_adv"]["carry_bleed"] == 0
        assert p0[k]["adversarial_all_ones"]["mismatches"] == 0
        assert p0[k]["adversarial_all_ones"]["carry_bleed"] == 0
    assert p0["ecfp4_2048_5lane"]["adversarial_all_ones"]["max_c_verified"] == 2048
    assert p0["maccs_166_8lane"]["adversarial_all_ones"]["max_c_verified"] == 166
    assert p0["e2e_a2b_bristol"]["all_exact"] is True
    assert p0["e2e_a2b_bristol"]["cases_checked"] == 20

    live = json.loads((DATA_DIR / "packchem_live_results.json").read_text(encoding="utf-8"))
    # Interop on all 10 circuits in BOTH Yao & Rep3
    for proto in ("yao", "rep3_bin"):
        rec = live["bristol_native_interop"][proto]
        assert rec["circuits_loaded"] == 10
        assert rec["all_exact_match"] is True
        assert rec["exact_total_bit_triples"] == rec["expected_bit_triples"]

    # 100k live Rep3 exact parity across ECFP4-2048 & MACCS-166
    for wk, exp_n in [
        ("ecfp2048_100k_tanimoto_085", 100000),
        ("ecfp2048_100k_tversky_90_10", 100000),
        ("ecfp2048_100k_dice_085", 100000),
        ("ecfp2048_100k_substruct", 100000),
        ("maccs166_100k_tanimoto_085", 100000),
    ]:
        rec = live["at_rest_packchem_rep3"][wk]
        assert rec["N"] == exp_n
        assert rec["compounds_exact_verified"] == exp_n
        assert rec["all_exact_parity"] is True

    # All 5 Tanimoto thresholds verified on 1,000 compounds + knife-edge
    for tau_k in ("tau_050", "tau_070", "tau_075", "tau_080", "tau_085"):
        trec = live["multi_tau_ecfp2048_1k_rep3"][tau_k]
        assert trec["exact_verified"] == 1000
        assert trec["knife_edge_hit"] == 1 and trec["knife_edge_miss"] == 0

    # Zero-bit leakage checks in BOTH 3PC Rep3 & 2PC Yao
    zchecks = live["zero_leakage_checks"]
    assert len(zchecks) >= 2
    protos_checked = {z["protocol"] for z in zchecks}
    assert {"rep3_ring", "yao"}.issubset(protos_checked)
    for z in zchecks:
        assert z["byte_identical"] is True
        assert z["leakage_bits"] == 0
        assert z["hit_count"] > 0 and z["nohit_count"] == 0
        assert z["hit_global_mb"] == z["nohit_global_mb"]
        assert z["hit_rounds"] == z["nohit_rounds"]

    # Fresh-upload crossover honestly reported
    xo = live["fresh_upload_crossover"]["ecfp2048_100k"]
    assert xo["crossover_Q_star"] >= 2
    assert xo["at_rest_speedup_vs_csa_rep3_x"] > 30.0
    assert xo["at_rest_speedup_vs_yao_x"] > 3000.0


def test_results_md_dynamic_json_parity_decimal_quantize() -> None:
    raw = RESULTS_MD.read_bytes()
    assert b"\r\n" not in raw, "RESULTS.md contains CRLF (must be LF)"
    text = raw.decode("utf-8")

    ax = json.loads((DATA_DIR / "axiom_verification_report.json").read_text(encoding="utf-8"))
    live = json.loads((DATA_DIR / "packchem_live_results.json").read_text(encoding="utf-8"))
    man = json.loads((DATA_DIR / "drug_corpus_manifest.json").read_text(encoding="utf-8"))

    # Pin AXIOM summary & per-circuit numbers dynamically using Decimal.quantize(..., ROUND_HALF_UP)
    assert cva.EXPECTED_AXIOM_SHA256 in text
    assert f"{ax['summary']['total_source_rup_steps']:,}" in text
    assert f"{ax['summary']['total_netlist_tv_rup_steps']:,}" in text
    assert f"{ax['summary']['tamper_checks_passed']}/{ax['summary']['tamper_checks_total']}" in text

    for name, c in ax["circuits"].items():
        assert name in text
        assert str(c["monolithic_and_count"]) in text
        assert str(c["joint_and_count"]) in text
        assert q_dec(c["joint_ands_per_compound"], "0.1") in text
        assert q_dec(c["half_gates_reduction_pct"], "0.01") in text

    # Pin live 100k & 1k Rep3/Yao communication & speedup numbers dynamically!
    xo = live["fresh_upload_crossover"]["ecfp2048_100k"]
    assert q_dec(xo["packchem_at_rest_online_mb"], "0.01") in text
    assert q_dec(xo["packchem_db_upload_mb"], "0.01") in text
    assert q_dec(xo["csa_rep3_at_rest_online_mb"], "0.01") in text
    assert q_dec(xo["csa_yao_100k_mb"], "0.01") in text
    assert q_dec(xo["at_rest_speedup_vs_csa_rep3_x"], "0.1") in text
    assert q_dec(xo["at_rest_speedup_vs_yao_x"], "0.1") in text
    assert f"Q \\ge {xo['crossover_Q_star']}" in text or f"Q >= {xo['crossover_Q_star']}" in text

    for wk in (
        "ecfp2048_100k_tanimoto_085",
        "ecfp2048_100k_tversky_90_10",
        "ecfp2048_100k_dice_085",
        "ecfp2048_100k_substruct",
        "maccs166_100k_tanimoto_085",
    ):
        rec = live["at_rest_packchem_rep3"][wk]
        assert q_dec(rec["at_rest_online_global_mb"], "0.01") in text
        assert str(rec["at_rest_online_rounds"]) in text

    for tau_k in ("tau_050", "tau_070", "tau_075", "tau_080", "tau_085"):
        trec = live["multi_tau_ecfp2048_1k_rep3"][tau_k]
        assert q_dec(trec["at_rest_online_global_mb"], "0.0001") in text

    # Pin apples-to-apples analytical LAN/WAN projection entries (zero sequential-loop round inflation!)
    proj = live["analytical_lan_wan_projections"]
    for pk in (
        "packchem_rep3_ecfp2048_100k_tanimoto_085",
        "csa_rep3_ecfp2048_100k_1chunk_ideal",
        "csa_rep3_ecfp2048_100k_10chunk_matched",
        "csa_yao_grr3_ecfp2048_100k_const_round",
        "csa_yao_halfgates_ecfp2048_100k_const_round",
    ):
        assert pk in proj
        assert proj[pk]["source_rounds"] <= 250, f"Sequential-loop round inflation detected in {pk}: {proj[pk]['source_rounds']}"
        assert q_dec(proj[pk]["wan_100mbps_bw_only_s"], "0.0001") in text
        assert q_dec(proj[pk]["wan_100mbps_40ms_net_s"], "0.0001") in text

    # Pin real FDA drug corpus stats & analytical LAN/WAN disclaimer
    assert q_dec(man["fda_density_stats"]["ecfp4_2048_mean_pop"], "0.01") in text
    assert "tc netem" in text and "EPERM" in text
    assert "analytical" in text.lower()
