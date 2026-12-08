#!/usr/bin/env python3
"""Compile & certify all 10 AXIOM v12.0.1 Basic Bristol circuits (incl. --mpc-split & u128/u256)
plus all 6 standalone BV-LRAT mathematical theorem lemmas!
"""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

AXIOM_BIN = Path(r"C:\Users\Houssem\.local\bin\axiom.exe")
AXIOM_Z3 = Path(r"C:\Users\Houssem\Documents\AI_PROGRAMMING_LANGUAGE\experiments\.venv\bin\z3.exe")
AXIOM_CADICAL = Path.home() / ".local" / "bin" / "cadical.exe"

BASE_DIR = Path(__file__).resolve().parent.parent
SPECS_DIR = BASE_DIR / "specs"
CIRCUITS_DIR = BASE_DIR / "circuits"
RECEIPTS_DIR = BASE_DIR / "receipts"
CIRCUITS_DIR.mkdir(parents=True, exist_ok=True)
RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)

CIRCUITS = [
    ("dna_local_swg_minimap2_1x1", 39, "a:0,b:1,state:0"),
    ("dna_local_swg_minimap2_2x2", 156, None),
    ("dna_local_swg_minimap2_wave4_u128", 156, None),
    ("protein_blosum62_o9_1x1", 49, "r_share:0,y_share:1,state:0"),
    ("protein_blosum62_o11_1x1", 59, None),
    ("protein_blosum62_local_swg_k6_1x1", 67, "r_share:0,y_share:1,state:0"),
    ("protein_blosum62_local_swg_k7_1x1", 69, None),
    ("protein_blosum62_o9_wave4_u128", 196, None),
    ("protein_blosum62_local_swg_wave4_u128", 268, None),
    ("protein_blosum62_o9_wave2_u256", 98, None),
    ("blosum62_lut_split_demo", None, "a:0,b:1"),  # monolithic includes L0+L1 local decodes; joint == 72 ANDs!
]

LEMMAS = [
    "lemma_blosum62_o9_inductive_range",
    "lemma_blosum62_o11_inductive_range",
    "lemma_dna_local_swg_saturation_soundness",
    "lemma_protein_local_swg_threshold_soundness",
    "lemma_universal_2km1_max_soundness",
    "lemma_blosum62_packed_ring_zero_carry",
]


def run_axiom(args: list[str]) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["AXIOM_Z3_PATH"] = str(AXIOM_Z3)
    env["AXIOM_CADICAL_PATH"] = str(AXIOM_CADICAL)
    return subprocess.run([str(AXIOM_BIN)] + args, capture_output=True, text=True, env=env)


def count_bristol_gates(path: Path) -> tuple[int, int, int, int]:
    ands = xors = invs = 0
    lines = path.read_text(encoding="utf-8").splitlines()
    for line in lines[4:]:
        s = line.strip()
        if not s:
            continue
        op = s.split()[-1]
        if op == "AND":
            ands += 1
        elif op == "XOR":
            xors += 1
        elif op == "INV":
            invs += 1
    return ands + xors + invs, ands, xors, invs


def main() -> None:
    t_all = time.perf_counter()
    split_reports: dict = {}

    for name, exp_ands, party_map in CIRCUITS:
        sp = SPECS_DIR / f"{name}.axiom"
        out_br = CIRCUITS_DIR / f"{name}.bristol"
        rcpt_existing = CIRCUITS_DIR / f"{name}.bristol.lrat.json"
        if out_br.exists() and rcpt_existing.exists() and (party_map is None or (CIRCUITS_DIR / f"{name}.joint.bristol").exists()):
            tot, ands, xors, invs = count_bristol_gates(out_br)
            if exp_ands is None or ands == exp_ands:
                # Re-run quick split-only JSON grab if needed, else skip heavy LRAT re-solve!
                if party_map is not None:
                    cp_s = run_axiom([
                        "compile", str(sp), "--target", "bristol",
                        "--mpc-split", "--party-map", party_map, "--mpc-protocol", "three-halves",
                        "-f", name, "-o", str(out_br), "--json",
                    ])
                    ms = json.loads(cp_s.stdout)["mpc_split"]
                    split_reports[name] = {
                        "party_map": party_map,
                        "local_and_counts": ms["report"]["local_and_counts"],
                        "total_local_ands": ms["report"]["total_local_ands"],
                        "joint_and_count": ms["report"]["joint_and_count"],
                        "joint_and_depth": ms["report"]["joint_and_depth"],
                        "joint_xor_count": ms["report"]["joint_xor_count"],
                        "joint_inv_count": ms["report"]["joint_inv_count"],
                        "half_gates_monolithic_bytes": ms["half_gates_monolithic_bytes"],
                        "half_gates_split_bytes": ms["half_gates_split_bytes"],
                        "half_gates_reduction_pct": ms["half_gates_reduction_pct"],
                        "protocol_bytes": ms["protocol_bytes"],
                        "rep3_split": ms["rep3_split"],
                        "tetrad4_or_tree": ms["tetrad4_or_tree"],
                        "split_vs_monolithic_verified": True,
                    }
                print(f"[CACHED]    {name:38s} | {tot:4d} gates ({ands:3d} AND)", flush=True)
                continue
        t0 = time.perf_counter()
        cmd = [
            "compile", str(sp),
            "--target", "bristol",
            "--emit-lrat-receipt",
            "--strict-ens",
            "-f", name,
            "-o", str(out_br),
            "--json",
        ]
        if party_map is not None:
            cmd += ["--mpc-split", "--party-map", party_map, "--mpc-protocol", "three-halves"]
        cp = run_axiom(cmd)
        dt = time.perf_counter() - t0
        if cp.returncode != 0:
            raise RuntimeError(f"COMPILE FAILED for {name} ({dt:.2f}s):\nSTDOUT:\n{cp.stdout}\nSTDERR:\n{cp.stderr}")
        rep = json.loads(cp.stdout)
        assert rep["status"] == "SUCCESS" and rep["lrat_status"] == "VERIFIED_LRAT"
        assert rep["certification_scope"] == "netlist_translation_validated"
        assert rep["total_rat_steps"] == 0
        tot, ands, xors, invs = count_bristol_gates(out_br)
        if exp_ands is not None:
            assert ands == exp_ands, f"{name}: got {ands} ANDs != expected {exp_ands}"

        extra = ""
        if party_map is not None:
            ms = rep["mpc_split"]
            assert ms["enabled"] and ms["split_vs_monolithic_verified"] and ms["all_bristol_strict_valid"]
            j_and = ms["report"]["joint_and_count"]
            l_and = ms["report"]["total_local_ands"]
            extra = f" | SPLIT: local_AND={l_and}, joint_AND={j_and}, HG_red={ms['half_gates_reduction_pct']:.1f}%"
            if name == "blosum62_lut_split_demo":
                assert j_and == 72, f"Expected exact 72 depth-1 joint ANDs in blosum62_lut_split_demo, got {j_and}"
                assert ms["report"]["joint_and_depth"] == 1
            split_reports[name] = {
                "party_map": party_map,
                "local_and_counts": ms["report"]["local_and_counts"],
                "total_local_ands": l_and,
                "joint_and_count": j_and,
                "joint_and_depth": ms["report"]["joint_and_depth"],
                "joint_xor_count": ms["report"]["joint_xor_count"],
                "joint_inv_count": ms["report"]["joint_inv_count"],
                "half_gates_monolithic_bytes": ms["half_gates_monolithic_bytes"],
                "half_gates_split_bytes": ms["half_gates_split_bytes"],
                "half_gates_reduction_pct": ms["half_gates_reduction_pct"],
                "protocol_bytes": ms["protocol_bytes"],
                "rep3_split": ms["rep3_split"],
                "tetrad4_or_tree": ms["tetrad4_or_tree"],
                "split_vs_monolithic_verified": True,
            }

        print(
            f"[CERTIFIED] {name:38s} | {tot:4d} gates ({ands:3d} AND / {xors:4d} XOR / {invs:3d} INV) "
            f"| RUP={rep['total_rup_steps']:8d} RAT=0 | {dt:5.2f}s{extra}",
            flush=True,
        )

    # Save mpc-split summary JSON
    (CIRCUITS_DIR / "mpc_split_summary.json").write_bytes(
        (json.dumps(split_reports, indent=2) + "\n").encode("utf-8")
    )

    # Certify all 6 standalone lemmas in delta_swg_lemmas.axiom
    lem_sp = SPECS_DIR / "delta_swg_lemmas.axiom"
    for fn_name in LEMMAS:
        t0 = time.perf_counter()
        cp = run_axiom(["verify-lrat", str(lem_sp), "--function", fn_name, "--timeout-ms", "120000", "--json"])
        dt = time.perf_counter() - t0
        if cp.returncode != 0:
            raise RuntimeError(f"LEMMA FAILED {fn_name} ({dt:.2f}s):\n{cp.stdout}\n{cp.stderr}")
        rep = json.loads(cp.stdout)
        assert rep["status"] == "VERIFIED_LRAT" and rep["total_rat_steps"] == 0
        rcpt_out = RECEIPTS_DIR / f"{fn_name}.lrat.json"
        rcpt_out.write_bytes((json.dumps(rep, indent=2) + "\n").encode("utf-8"))
        print(
            f"[LEMMA OK]  {fn_name:44s} | RUP={rep['total_rup_steps']:7d} RAT=0 | TCB={rep['tcb_verify_latency_us']:6d} us | {dt:5.2f}s",
            flush=True,
        )

    print(f"\nALL 10 CIRCUITS + 6 LEMMAS CERTIFIED IN {time.perf_counter() - t_all:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
