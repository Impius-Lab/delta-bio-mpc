#!/usr/bin/env python3
"""Symmetry-broken CaDiCaL MC synthesis (L < R + lex gate order + fan-in constraints)."""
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

    def add_lex_lt(self, a: list[int], b: list[int]) -> None:
        """Enforce a < b lexicographically (MSB-first)."""
        assert len(a) == len(b)
        # eq_prev holds if all higher bits equal
        eq_prev = None
        disj = []
        for ai, bi in zip(a, b):
            if eq_prev is None:
                # If a0 > b0 -> forbidden: (-a0 | b0)
                self.add(-ai, bi)
                lt_i = self.add_and(-ai, bi)
                eq_i = self.add_xor2(ai, -bi)  # 1 iff ai == bi
            else:
                # eq_prev => (ai <= bi), i.e. (-eq_prev | -ai | bi)
                self.add(-eq_prev, -ai, bi)
                ai_lt_bi = self.add_and(-ai, bi)
                lt_i = self.add_and(eq_prev, ai_lt_bi)
                same = self.add_xor2(ai, -bi)
                eq_i = self.add_and(eq_prev, same)
            disj.append(lt_i)
            eq_prev = eq_i
        # Strict inequality: at least one position has a < b (so not all equal)
        self.add(-eq_prev)

    def solve(self, timeout_s: float = 25.0) -> tuple[str, dict[int, bool]]:
        tmp_root = Path(os.environ.get("LOCALAPPDATA", tempfile.gettempdir())) / "Temp"
        tmp_root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(tmp_root), prefix="mc_sym_") as td:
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


def synth_mc_sym(name: str, n_in: int, n_out: int, tt_fn, k_list: list[int], timeout_s: float = 25.0):
    valid_xs, outs = [], []
    for x in range(1 << n_in):
        y = tt_fn(x)
        if y is not None:
            valid_xs.append(x)
            outs.append(y)
    print(f"\n=== [SYM] {name}: {n_in}b -> {n_out}b ({len(valid_xs)}/{1<<n_in}) ===", flush=True)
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

        # Strong sound symmetry breaking:
        # 1. Non-trivial inputs: L and R each have at least one non-constant variable
        # 2. L[g] < R[g] lexicographically on non-constant vector (cannot be equal since x & x = x, and swap L<->R is symmetric!)
        for g in range(k):
            lvec = L_g[g][::-1] + L_x[g][::-1]
            rvec = R_g[g][::-1] + R_x[g][::-1]
            cb.add(*lvec)
            cb.add(*rvec)
            cb.add_lex_lt(lvec, rvec)
        # 3. Every gate g must be used at least once (either in a later gate or in an output)!
        for g in range(k):
            uses = [O_g[o][g] for o in range(n_out)]
            for h in range(g + 1, k):
                uses.append(L_g[h][g])
                uses.append(R_g[h][g])
            cb.add(*uses)
        # 4. If gate g+1 does NOT depend on gate g, enforce canonical ordering on (L, R) pair!
        #    Actually for independent gates g0, g1 where g1 doesn't use g0, we can enforce lex(g0) < lex(g1)
        #    Wait: only safe when neither uses a gate > g! Simpler: if g+1 doesn't use g AND uses no higher gate...
        #    For g=0,1: if g1 doesn't use g0 (L_g[1][0]=0 and R_g[1][0]=0), both only use x, so enforce L_x[0] < L_x[1] or equal!
        #    Even safer: skip cross-gate lex to guarantee 100% soundness, L<R + all-used already cuts 2^k * dead space!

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
                if model.get(c_v, False): toks.append("1")
                for i, v in enumerate(x_vs):
                    if model.get(v, False): toks.append(f"x{i}")
                for j, v in enumerate(g_vs):
                    if model.get(v, False): toks.append(f"g{j}")
                return " ^ ".join(toks) if toks else "0"
            for g in range(k):
                print(f"    g{g} = ({fmt_aff(L_c[g], L_x[g], L_g[g])}) & ({fmt_aff(R_c[g], R_x[g], R_g[g])})", flush=True)
            for o in range(n_out):
                print(f"    y{o} = {fmt_aff(O_c[o], O_x[o], O_g[o])}", flush=True)
            # Exhaustive verify
            for x, y in zip(valid_xs, outs):
                xb = [(x >> i) & 1 for i in range(n_in)]
                gv = []
                for g in range(k):
                    lv = int(model.get(L_c[g], False))
                    for i in range(n_in):
                        if model.get(L_x[g][i], False): lv ^= xb[i]
                    for j in range(g):
                        if model.get(L_g[g][j], False): lv ^= gv[j]
                    rv = int(model.get(R_c[g], False))
                    for i in range(n_in):
                        if model.get(R_x[g][i], False): rv ^= xb[i]
                    for j in range(g):
                        if model.get(R_g[g][j], False): rv ^= gv[j]
                    gv.append(lv & rv)
                out_int = 0
                for o in range(n_out):
                    ov = int(model.get(O_c[o], False))
                    for i in range(n_in):
                        if model.get(O_x[o][i], False): ov ^= xb[i]
                    for j in range(k):
                        if model.get(O_g[o][j], False): ov ^= gv[j]
                    out_int |= ov << o
                assert out_int == y
            print(f"    [VERIFIED EXACT over {len(valid_xs)} inputs!]", flush=True)
            return k
    return None


if __name__ == "__main__":
    # 1. clamp9_no_d0_4in at k=4!
    def tt_clamp9_no_d0(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1; valid = (x >> 3) & 1
        if not valid: return 0
        if d3 == 0: return (4 - (d1 + 2 * d2)) | (1 << 3)
        return (1 << 3) if (d1 == 0 and d2 == 0) else 0
    synth_mc_sym("clamp9_no_d0_4in", 4, 4, tt_clamp9_no_d0, [4], timeout_s=25)

    # 2. clamp9_4b (no valid) at k=4!
    synth_mc_sym("clamp9_4b", 4, 4, lambda d: max(9 - d, 0), [4], timeout_s=20)

    # 3. lo8_is8_to_p (12/16 active!) at k=4!
    def tt_lo8_is8_to_p(x):
        d1 = x & 1; d2 = (x >> 1) & 1; lo8 = (x >> 2) & 1; is8 = (x >> 3) & 1
        if lo8 and is8: return None
        if lo8: return (4 - (d1 + 2 * d2)) | (1 << 3)
        if is8: return (1 << 3) if (d1 == 0 and d2 == 0) else 0
        return 0
    synth_mc_sym("lo8_is8_to_p", 4, 4, tt_lo8_is8_to_p, [4], timeout_s=20)

    # 4. prot_local_floor at k=5!
    def tt_prot_floor(x):
        zr = x & 3; h = (x >> 2) & 3; act = (x >> 4) & 1
        return max(zr, 4 - h) if act else zr
    synth_mc_sym("prot_local_floor", 5, 3, tt_prot_floor, [5], timeout_s=20)
