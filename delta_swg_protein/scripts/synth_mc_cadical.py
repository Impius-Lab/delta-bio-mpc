#!/usr/bin/env python3
"""Exact multiplicative-complexity (minimum AND-gate) synthesizer using CaDiCaL SAT."""
from __future__ import annotations

import os
import subprocess
import tempfile
import time
from pathlib import Path

CADICAL = Path.home() / ".local" / "bin" / "cadical.exe"


class CnfBuilder:
    def __init__(self) -> None:
        self.nvars = 0
        self.clauses: list[tuple[int, ...]] = []

    def new_var(self) -> int:
        self.nvars += 1
        return self.nvars

    def add(self, *lits: int) -> None:
        self.clauses.append(lits)

    def add_and(self, a: int, b: int) -> int:
        v = self.new_var()
        self.add(-v, a)
        self.add(-v, b)
        self.add(v, -a, -b)
        return v

    def add_xor2(self, a: int, b: int) -> int:
        v = self.new_var()
        self.add(-v, -a, -b)
        self.add(-v, a, b)
        self.add(v, -a, b)
        self.add(v, a, -b)
        return v

    def add_xor_list(self, lits: list[int]) -> int:
        cur = lits[0]
        for x in lits[1:]:
            cur = self.add_xor2(cur, x)
        return cur

    def add_eq(self, a: int, b: int) -> None:
        self.add(-a, b)
        self.add(a, -b)

    def solve(self, timeout_s: float = 20.0) -> tuple[str, dict[int, bool]]:
        tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
        tmp_root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="mc_sat_") as td:
            cnf_p = Path(td) / "prob.cnf"
            lines = [f"p cnf {self.nvars} {len(self.clauses)}"]
            lines.extend(" ".join(str(x) for x in cl) + " 0" for cl in self.clauses)
            cnf_p.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            try:
                cp = subprocess.run(
                    [str(CADICAL), str(cnf_p)],
                    capture_output=True, text=True, timeout=timeout_s,
                )
            except subprocess.TimeoutExpired:
                return "TIMEOUT", {}
            if cp.returncode == 10:
                model: dict[int, bool] = {}
                for line in cp.stdout.splitlines():
                    if line.startswith("v "):
                        for tok in line[2:].split():
                            lit = int(tok)
                            if lit == 0:
                                break
                            model[abs(lit)] = lit > 0
                return "SAT", model
            if cp.returncode == 20:
                return "UNSAT", {}
            return f"UNKNOWN({cp.returncode})", {}


def synth_mc(name: str, n_in: int, n_out: int, tt_fn, k_list: list[int], timeout_s: float = 15.0):
    valid_xs = []
    outs = []
    for x in range(1 << n_in):
        y = tt_fn(x)
        if y is not None:
            valid_xs.append(x)
            outs.append(y)
    print(f"\n=== {name}: {n_in}b -> {n_out}b ({len(valid_xs)}/{1<<n_in} active inputs) ===", flush=True)
    for k in k_list:
        t0 = time.perf_counter()
        cb = CnfBuilder()
        L_c = [cb.new_var() for _ in range(k)]
        R_c = [cb.new_var() for _ in range(k)]
        L_x = [[cb.new_var() for _ in range(n_in)] for _ in range(k)]
        R_x = [[cb.new_var() for _ in range(n_in)] for _ in range(k)]
        L_g = [[cb.new_var() for _ in range(g)] for g in range(k)]
        R_g = [[cb.new_var() for _ in range(g)] for g in range(k)]

        O_c = [cb.new_var() for _ in range(n_out)]
        O_x = [[cb.new_var() for _ in range(n_in)] for _ in range(n_out)]
        O_g = [[cb.new_var() for _ in range(k)] for _ in range(n_out)]

        # Symmetry breaking: at least one non-const term in L[g] and R[g]
        for g in range(k):
            cb.add(*(L_x[g] + L_g[g]))
            cb.add(*(R_x[g] + R_g[g]))

        for x, y in zip(valid_xs, outs):
            xb = [(x >> i) & 1 for i in range(n_in)]
            g_vals: list[int] = []
            for g in range(k):
                l_terms = [L_c[g]] + [L_x[g][i] for i in range(n_in) if xb[i]]
                for j in range(g):
                    l_terms.append(cb.add_and(L_g[g][j], g_vals[j]))
                lv = cb.add_xor_list(l_terms)

                r_terms = [R_c[g]] + [R_x[g][i] for i in range(n_in) if xb[i]]
                for j in range(g):
                    r_terms.append(cb.add_and(R_g[g][j], g_vals[j]))
                rv = cb.add_xor_list(r_terms)

                g_vals.append(cb.add_and(lv, rv))

            for o in range(n_out):
                o_terms = [O_c[o]] + [O_x[o][i] for i in range(n_in) if xb[i]]
                for j in range(k):
                    o_terms.append(cb.add_and(O_g[o][j], g_vals[j]))
                ov = cb.add_xor_list(o_terms)
                cb.add(ov if ((y >> o) & 1) else -ov)

        res, model = cb.solve(timeout_s=timeout_s)
        dt = time.perf_counter() - t0
        print(f"  k={k}: {res} ({dt:.2f}s, vars={cb.nvars}, clauses={len(cb.clauses)})", flush=True)
        if res == "SAT":
            def fmt_aff(c_v, x_vs, g_vs):
                toks = []
                if model.get(c_v, False):
                    toks.append("1")
                for i, v in enumerate(x_vs):
                    if model.get(v, False):
                        toks.append(f"x{i}")
                for j, v in enumerate(g_vs):
                    if model.get(v, False):
                        toks.append(f"g{j}")
                return " ^ ".join(toks) if toks else "0"

            gates = []
            for g in range(k):
                ls = fmt_aff(L_c[g], L_x[g], L_g[g])
                rs = fmt_aff(R_c[g], R_x[g], R_g[g])
                print(f"    g{g} = ({ls}) & ({rs})", flush=True)
                gates.append((L_c[g], L_x[g], L_g[g], R_c[g], R_x[g], R_g[g]))
            for o in range(n_out):
                os_ = fmt_aff(O_c[o], O_x[o], O_g[o])
                print(f"    y{o} = {os_}", flush=True)
            # Exhaustive verify
            for x, y in zip(valid_xs, outs):
                xb = [(x >> i) & 1 for i in range(n_in)]
                gv = []
                for g in range(k):
                    lv = int(model.get(L_c[g], False))
                    for i in range(n_in):
                        if model.get(L_x[g][i], False):
                            lv ^= xb[i]
                    for j in range(g):
                        if model.get(L_g[g][j], False):
                            lv ^= gv[j]
                    rv = int(model.get(R_c[g], False))
                    for i in range(n_in):
                        if model.get(R_x[g][i], False):
                            rv ^= xb[i]
                    for j in range(g):
                        if model.get(R_g[g][j], False):
                            rv ^= gv[j]
                    gv.append(lv & rv)
                out_int = 0
                for o in range(n_out):
                    ov = int(model.get(O_c[o], False))
                    for i in range(n_in):
                        if model.get(O_x[o][i], False):
                            ov ^= xb[i]
                    for j in range(k):
                        if model.get(O_g[o][j], False):
                            ov ^= gv[j]
                    out_int |= ov << o
                assert out_int == y, f"Verify failed at x={x}: {out_int} != {y}"
            print(f"    [VERIFIED EXACT over {len(valid_xs)} inputs!]", flush=True)
            return k
    return None


if __name__ == "__main__":
    # 1. DNA minimap2 local floor (zr0, zr1, h0, hz) -> (z0, z1)
    synth_mc(
        "dna_local_floor", 4, 2,
        lambda x: max(4 + (x & 3), (6 - ((x >> 2) & 1)) if ((x >> 3) & 1) else 4) - 4,
        [2, 3], timeout_s=10,
    )
    # 2. DNA minimap2 combined Z_raw + local floor: (eq, m0, m1, m2, h0, hz) -> (z0, z1)
    synth_mc(
        "dna_z_comb", 6, 2,
        lambda x: max(7 if (x & 1) else 4, (x >> 1) & 7, (6 - ((x >> 4) & 1)) if ((x >> 5) & 1) else 4) - 4,
        [4, 5, 6], timeout_s=20,
    )
    # 3. clamp9_valid: (d0, d1, d2, d3, valid) -> valid ? max(9 - d, 0) : 0
    synth_mc(
        "clamp9_valid", 5, 4,
        lambda x: max(9 - (x & 15), 0) if ((x >> 4) & 1) else 0,
        [3, 4, 5, 6], timeout_s=20,
    )
    # 4. clamp9_win: (d0, d1, d2, d3, f4, lt2) -> f4&lt2 ? 9 : ((f4^lt2) ? max(9-d,0) : 0)
    def tt_c9w(x):
        d = x & 15; f4 = (x >> 4) & 1; lt2 = (x >> 5) & 1
        if f4 and lt2: return 9
        if not f4 and not lt2: return 0
        if not f4 and lt2 and d == 0: return None
        return max(9 - d, 0)
    synth_mc("clamp9_win", 6, 4, tt_c9w, [4, 5, 6], timeout_s=25)
    # 5. clamp11_valid: (d0, d1, d2, d3, valid) -> valid ? max(11 - d, 0) : 0
    synth_mc(
        "clamp11_valid", 5, 4,
        lambda x: max(11 - (x & 15), 0) if ((x >> 4) & 1) else 0,
        [3, 4, 5, 6], timeout_s=20,
    )
