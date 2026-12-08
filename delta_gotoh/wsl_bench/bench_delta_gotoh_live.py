#!/usr/bin/env python3
"""Live WSL2 MP-SPDZ v0.4.4 Benchmark Suite for Wave 3C Delta-Gotoh:
1. Native MP-SPDZ Circuit(...) interop check on all 8 AXIOM v11.0.0 Netlist-TV .bristol circuits
2. Baselines (live yao-party.x + live 3PC replicated-bin-party.x):
   - Native MP-SPDZ sbitint(16) Banded Global Gotoh (T=10%, n=1000, n=2000)
   - Hand-optimized SIMD Ripple-Carry 16-bit Textbook Banded Global Gotoh (T=10%, n=1000; zero strawman!)
   - Native MP-SPDZ sbitint(16) Semi-Global Read-to-Locus Gotoh (m=150 x n=1000)
3. Delta-Gotoh 2PC (yao-party.x, 18 / 26 / 40 ANDs/cell, 0 leakage, 100% exact Gotoh parity):
   - Real Ensembl GRCh38 ZNF717 Global Banded T=10% for n in {1000, 2000, 4000, 10000}
   - Realistic ClinVar-style multi-bp pathogenic indels on GRCh38 ZNF717 (n in {1000, 2000, 4000})
   - Clinical Semi-Global Read-to-Locus (m=150 x n=1000, m=250 x n=1000, 0 position/threshold leakage)
4. Delta-Gotoh 3PC Honest-Majority Rep3 (live TLS-encrypted replicated-bin-party.x, 3 parties!):
   - ZNF717 Global Banded T=10% (n=1000 all 3 matrices, n=4000 minimap2/2 & BWA-MEM)
   - Semi-Global Read-to-Locus (m=150 x n=1000 minimap2/2 & BWA-MEM)
   - Textbook sbitint(16) n=1000 Rep3 baseline for apples-to-apples 3PC comparison
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import time
from pathlib import Path

MP_SPDZ = Path.home() / ".cache" / "mp-spdz"
BASE_WIN = Path("/mnt/c/Users/Houssem/Documents/research/axiom-science/wave3c_delta_gotoh")
DATA_DIR = BASE_WIN / "wsl_bench" / "data"
CIRCUITS_WIN = BASE_WIN / "circuits"
OUT_JSON = BASE_WIN / "wsl_bench" / "delta_gotoh_live_results.json"

MP = {"A": 0, "C": 1, "G": 2, "T": 3}

# ============================================================================
# 1. Bit-sliced SIMD Delta-Gotoh cell library embedded in MP-SPDZ programs
#    EXACT match to our AXIOM v11.0.0 Netlist-TV certified 18 / 26 / 40 AND cells!
# ============================================================================
MPC_CELL_HELPERS = r'''
def cell_affine1(a0, a1, b0, b1, u, p, v, q, ones):
    # 18 ANDs/lane exact! u,v: 3 bits; p,q: 1 bit; returns u_o(3), p_o(1), v_o(3), q_o(1), z(3)
    eq = ((a0 ^ b0) ^ ones) & ((a1 ^ b1) ^ ones)  # 1
    u0, u1, u2 = u; pl0 = p[0]
    v0, v1, v2 = v; qt0 = q[0]
    e0 = u0 ^ pl0; ce0 = u0 & pl0                 # 2
    e1 = u1 ^ ce0; ce1 = u1 & ce0                 # 3
    e2 = u2 ^ ce1
    f0 = v0 ^ qt0; cf0 = v0 & qt0                 # 4
    f1 = v1 ^ cf0; cf1 = v1 & cf0                 # 5
    f2 = v2 ^ cf1
    # Z3-synthesized exact 5-AND Z = max(eq?5:3, Ep, Fp)
    g0 = (ones ^ e2) & (eq ^ e2)                                          # 6
    g1 = (ones ^ e0 ^ e1 ^ e2) & (ones ^ eq ^ e2 ^ g0)                    # 7
    g2 = (ones ^ f0 ^ g0) & (ones ^ eq ^ f0 ^ f2 ^ g0)                    # 8
    g3 = (ones ^ e0 ^ e1 ^ e2 ^ f2 ^ g1) & (ones ^ eq ^ e0 ^ e1 ^ f0 ^ g1 ^ g2)  # 9
    g4 = (eq ^ f2) & (e2 ^ f0)                                            # 10
    z0 = ones ^ eq ^ e2 ^ f2 ^ g0 ^ g3
    z2 = ones ^ e2 ^ f0 ^ g2 ^ g4
    z1 = ones ^ z2
    # U = Z - v (2 ANDs)
    uo0 = z0 ^ v0; bu0 = (z0 ^ ones) & v0                                 # 11
    uo1 = z1 ^ v1 ^ bu0; bu1 = bu0 ^ (((z1 ^ ones) ^ bu0) & (v1 ^ bu0))   # 12
    uo2 = z2 ^ v2 ^ bu1
    # V = Z - u (2 ANDs)
    vo0 = z0 ^ u0; bv0 = (z0 ^ ones) & u0                                 # 13
    vo1 = z1 ^ u1 ^ bv0; bv1 = bv0 ^ (((z1 ^ ones) ^ bv0) & (u1 ^ bv0))   # 14
    vo2 = z2 ^ u2 ^ bv1
    # P = (Z == Ep), Q = (Z == Fp) (2 + 2 = 4 ANDs)
    po0 = (((z0 ^ e0) ^ ones) & ((z1 ^ e1) ^ ones)) & ((z2 ^ e2) ^ ones)  # 15, 16
    qo0 = (((z0 ^ f0) ^ ones) & ((z1 ^ f1) ^ ones)) & ((z2 ^ f2) ^ ones)  # 17, 18
    return [uo0, uo1, uo2], [po0], [vo0, vo1, vo2], [qo0], [z0, z1, z2]

def cell_minimap2(a0, a1, b0, b1, u, p, v, q, ones):
    # 26 ANDs/lane exact! u,v: 3 bits; p,q: 2 bits; Z = 4 + z_lo (returns z_lo: 2 bits)
    eq = ((a0 ^ b0) ^ ones) & ((a1 ^ b1) ^ ones)                          # 1
    u0, u1, u2 = u; pl0, pl1 = p
    v0, v1, v2 = v; qt0, qt1 = q
    e0 = u0 ^ pl0; ce0 = u0 & pl0                                         # 2
    eac = u1 ^ ce0; e1 = eac ^ pl1; ce1 = ce0 ^ (eac & (pl1 ^ ce0))       # 3
    e2 = u2 ^ ce1
    f0 = v0 ^ qt0; cf0 = v0 & qt0                                         # 4
    fac = v1 ^ cf0; f1 = fac ^ qt1; cf1 = cf0 ^ (fac & (qt1 ^ cf0))       # 5
    f2 = v2 ^ cf1
    lt0 = (e0 ^ ones) & f0                                                # 6
    lt1 = lt0 ^ (((e1 ^ ones) ^ lt0) & (f1 ^ lt0))                        # 7
    lt2 = lt1 ^ (((e2 ^ ones) ^ lt1) & (f2 ^ lt1))                        # 8
    m0 = e0 ^ (lt2 & (e0 ^ f0))                                           # 9
    m1 = e1 ^ (lt2 & (e1 ^ f1))                                           # 10
    m2 = ((e2 ^ ones) & (f2 ^ ones)) ^ ones                               # 11
    k = (eq ^ ones) & m2                                                  # 12
    z0 = eq ^ (k & m0)                                                    # 13
    z1 = eq ^ (k & m1)                                                    # 14
    uo0 = z0 ^ v0; bu0 = (z0 ^ ones) & v0                                 # 15
    uo1 = z1 ^ v1 ^ bu0; bu1 = bu0 ^ (((z1 ^ ones) ^ bu0) & (v1 ^ bu0))   # 16
    uo2 = (v2 ^ bu1) ^ ones
    vo0 = z0 ^ u0; bv0 = (z0 ^ ones) & u0                                 # 17
    vo1 = z1 ^ u1 ^ bv0; bv1 = bv0 ^ (((z1 ^ ones) ^ bv0) & (u1 ^ bv0))   # 18
    vo2 = (u2 ^ bv1) ^ ones
    de0 = z0 ^ e0; bpe0 = (z0 ^ ones) & e0                                # 19
    de1 = z1 ^ e1 ^ bpe0; bpe1 = bpe0 ^ (((z1 ^ ones) ^ bpe0) & (e1 ^ bpe0))  # 20
    de2 = (e2 ^ bpe1) ^ ones
    sme = (de2 ^ ones) & (de1 ^ ones)                                     # 21
    po1 = sme & (de0 ^ ones); po0 = sme ^ po1                             # 22
    df0 = z0 ^ f0; bqf0 = (z0 ^ ones) & f0                                # 23
    df1 = z1 ^ f1 ^ bqf0; bqf1 = bqf0 ^ (((z1 ^ ones) ^ bqf0) & (f1 ^ bqf0))  # 24
    df2 = (f2 ^ bqf1) ^ ones
    smf = (df2 ^ ones) & (df1 ^ ones)                                     # 25
    qo1 = smf & (df0 ^ ones); qo0 = smf ^ qo1                             # 26
    return [uo0, uo1, uo2], [po0, po1], [vo0, vo1, vo2], [qo0, qo1], [z0, z1]

def clamp6_vec(d0, d1, d2, d3, ones):
    # Optimal 4-AND clamp6 (k=3 proven UNSAT!)
    g0 = (ones ^ d1) & (d0 ^ d1 ^ d3)
    g1 = (ones ^ d1 ^ d2 ^ g0) & (ones ^ d3)
    g2 = (d0 ^ g0) & (d1 ^ d3 ^ g0 ^ g1)
    g3 = (d3 ^ g0 ^ g1) & (ones ^ d0 ^ d3 ^ g1)
    return [d0 ^ g3, ones ^ d1 ^ g0 ^ g2, d1 ^ d3 ^ g0 ^ g1 ^ g2]

def cell_bwamem(a0, a1, b0, b1, u, p, v, q, ones):
    # 40 ANDs/lane exact! u,v: 4 bits; p,q: 3 bits; Z = 8 + z_lo (returns z_lo: 3 bits)
    eq = ((a0 ^ b0) ^ ones) & ((a1 ^ b1) ^ ones)                          # 1
    u0, u1, u2, u3 = u; pl0, pl1, pl2 = p
    v0, v1, v2, v3 = v; qt0, qt1, qt2 = q
    e0 = u0 ^ pl0; ce0 = u0 & pl0                                         # 2
    eac1 = u1 ^ ce0; e1 = eac1 ^ pl1; ce1 = ce0 ^ (eac1 & (pl1 ^ ce0))    # 3
    eac2 = u2 ^ ce1; e2 = eac2 ^ pl2; ce2 = ce1 ^ (eac2 & (pl2 ^ ce1))    # 4
    e3 = u3 ^ ce2
    f0 = v0 ^ qt0; cf0 = v0 & qt0                                         # 5
    fac1 = v1 ^ cf0; f1 = fac1 ^ qt1; cf1 = cf0 ^ (fac1 & (qt1 ^ cf0))    # 6
    fac2 = v2 ^ cf1; f2 = fac2 ^ qt2; cf2 = cf1 ^ (fac2 & (qt2 ^ cf1))    # 7
    f3 = v3 ^ cf2
    lt0 = (e0 ^ ones) & f0                                                # 8
    lt1 = lt0 ^ (((e1 ^ ones) ^ lt0) & (f1 ^ lt0))                        # 9
    lt2 = lt1 ^ (((e2 ^ ones) ^ lt1) & (f2 ^ lt1))                        # 10
    lt3 = lt2 ^ (((e3 ^ ones) ^ lt2) & (f3 ^ lt2))                        # 11
    m0 = e0 ^ (lt3 & (e0 ^ f0))                                           # 12
    m1 = e1 ^ (lt3 & (e1 ^ f1))                                           # 13
    m2 = e2 ^ (lt3 & (e2 ^ f2))                                           # 14
    m3 = ((e3 ^ ones) & (f3 ^ ones)) ^ ones                               # 15
    gn = (eq ^ ones) & m3                                                 # 16
    m2s = gn & m2; z2 = eq ^ m2s                                          # 17
    z1z = m2s & (m1 ^ ones); z1 = z1z ^ ones                              # 18
    gm1 = gn & m1; usem = z1z ^ gm1                                       # 19
    z0 = eq ^ (usem & m0)                                                 # 20
    uo0 = z0 ^ v0; bu0 = (z0 ^ ones) & v0                                 # 21
    uo1 = z1 ^ v1 ^ bu0; bu1 = bu0 ^ (((z1 ^ ones) ^ bu0) & (v1 ^ bu0))   # 22
    uo2 = z2 ^ v2 ^ bu1; bu2 = bu1 ^ (((z2 ^ ones) ^ bu1) & (v2 ^ bu1))   # 23
    uo3 = (v3 ^ bu2) ^ ones
    vo0 = z0 ^ u0; bv0 = (z0 ^ ones) & u0                                 # 24
    vo1 = z1 ^ u1 ^ bv0; bv1 = bv0 ^ (((z1 ^ ones) ^ bv0) & (u1 ^ bv0))   # 25
    vo2 = z2 ^ u2 ^ bv1; bv2 = bv1 ^ (((z2 ^ ones) ^ bv1) & (u2 ^ bv1))   # 26
    vo3 = (u3 ^ bv2) ^ ones
    de0 = z0 ^ e0; bpe0 = (z0 ^ ones) & e0                                # 27
    de1 = z1 ^ e1 ^ bpe0; bpe1 = bpe0 ^ (((z1 ^ ones) ^ bpe0) & (e1 ^ bpe0))  # 28
    de2 = z2 ^ e2 ^ bpe1; bpe2 = bpe1 ^ (((z2 ^ ones) ^ bpe1) & (e2 ^ bpe1))  # 29
    de3 = (e3 ^ bpe2) ^ ones
    po = clamp6_vec(de0, de1, de2, de3, ones)                             # 30..33
    df0 = z0 ^ f0; bqf0 = (z0 ^ ones) & f0                                # 34
    df1 = z1 ^ f1 ^ bqf0; bqf1 = bqf0 ^ (((z1 ^ ones) ^ bqf0) & (f1 ^ bqf0))  # 35
    df2 = z2 ^ f2 ^ bqf1; bqf2 = bqf1 ^ (((z2 ^ ones) ^ bqf1) & (f2 ^ bqf1))  # 36
    df3 = (f3 ^ bqf2) ^ ones
    qo = clamp6_vec(df0, df1, df2, df3, ones)                             # 37..40
    return [uo0, uo1, uo2, uo3], po, [vo0, vo1, vo2, vo3], qo, [z0, z1, z2]
'''

# ============================================================================
# 2. Banded Global Delta-Gotoh (anti-diagonal bit-parallel SIMD, 0 leakage!)
# ============================================================================
MPC_DG_BANDED = r'''
from Compiler.GC.types import sbits
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

''' + MPC_CELL_HELPERS + r'''

matrix = program.args[1]   # affine1 | minimap2 | bwamem
n = int(program.args[2])
w = int(program.args[3])   # even half-band (e.g. 50 for T=10% at n=1000)
h = w // 2
W = w + 1

CFG = {
    "affine1":  (3, 1, 3, 1, 2, 0, cell_affine1),   # w_u, w_p, w_z, o, q, z_shift, fn
    "minimap2": (3, 2, 2, 2, 3, 4, cell_minimap2),
    "bwamem":   (4, 3, 3, 6, 7, 8, cell_bwamem),
}
w_u, w_p, w_z, o_pen, q_pen, z_shift, cell_fn = CFG[matrix]

sb1 = sbits.get_type(1)
sbW = sbits.get_type(W)
sbw = sbits.get_type(w)
ones_W = sbW((1 << W) - 1)
ones_w = sbw((1 << w) - 1)
zero1 = sb1(0)
one1 = sb1(1)
sb50 = sbits.get_type(50)

def read_padded_bits(player):
    arr = Array(n + w, sb1)
    arr.assign_all(zero1)
    idx = 0
    for _ in range(n // 50):
        bits = sb50.get_input_from(player).bit_decompose(50)
        for j in range(50):
            arr[h + idx + j] = bits[j]
        idx += 50
    rem = n % 50
    if rem > 0:
        bits = sbits.get_type(rem).get_input_from(player).bit_decompose(rem)
        for j in range(rem):
            arr[h + idx + j] = bits[j]
    return arr

a0 = read_padded_bits(0)
a1 = read_padded_bits(0)
b0 = read_padded_bits(1)
b1 = read_padded_bits(1)

a0_win = MemValue(sbits.bit_compose([a0[l] for l in range(W)]))
a1_win = MemValue(sbits.bit_compose([a1[l] for l in range(W)]))
b0_win = MemValue(sbits.bit_compose([b0[2 * h - l] for l in range(W)]))
b1_win = MemValue(sbits.bit_compose([b1[2 * h - l] for l in range(W)]))

prev_u = [MemValue(sbw(0)) for _ in range(w_u)]
prev_p = [MemValue(sbw(0)) for _ in range(w_p)]
prev_v = [MemValue(sbw(0)) for _ in range(w_u)]
prev_q = [MemValue(sbw(0)) for _ in range(w_p)]

z_diag = [Array(n, sb1) for _ in range(w_z)]

def set_const_edge(lists, pos, val):
    for b in range(len(lists)):
        lists[b][pos] = one1 if ((val >> b) & 1) else zero1

def run_step(r, b_e_top=None, b_e_top_val=0, b_e_left=None, b_e_left_val=0,
             b_o_top=None, b_o_top_val=0, b_o_left=None, b_o_left_val=0, do_odd=True):
    pu_b = [list(prev_u[b].read().bit_decompose(w)) for b in range(w_u)]
    pp_b = [list(prev_p[b].read().bit_decompose(w)) for b in range(w_p)]
    pv_b = [list(prev_v[b].read().bit_decompose(w)) for b in range(w_u)]
    pq_b = [list(prev_q[b].read().bit_decompose(w)) for b in range(w_p)]

    # Left neighbor is lane l of prev odd; lane w is outside band -> (0, 0)
    u_l = [pu_b[b] + [zero1] for b in range(w_u)]
    p_l = [pp_b[b] + [zero1] for b in range(w_p)]
    # Top neighbor is lane l-1 of prev odd; lane 0 is outside band -> (0, 0)
    v_t = [[zero1] + pv_b[b] for b in range(w_u)]
    q_t = [[zero1] + pq_b[b] for b in range(w_p)]

    if b_e_top is not None:
        set_const_edge(v_t, b_e_top, b_e_top_val)
        set_const_edge(q_t, b_e_top, 0)
    if b_e_left is not None:
        set_const_edge(u_l, b_e_left, b_e_left_val)
        set_const_edge(p_l, b_e_left, 0)

    u_in = [sbits.bit_compose(u_l[b]) for b in range(w_u)]
    p_in = [sbits.bit_compose(p_l[b]) for b in range(w_p)]
    v_in = [sbits.bit_compose(v_t[b]) for b in range(w_u)]
    q_in = [sbits.bit_compose(q_t[b]) for b in range(w_p)]

    aw0 = a0_win.read(); aw1 = a1_win.read()
    bw0 = b0_win.read(); bw1 = b1_win.read()

    ue, pe, ve, qe, ze = cell_fn(aw0, aw1, bw0, bw1, u_in, p_in, v_in, q_in, ones_W)

    for b in range(w_z):
        z_diag[b][r] = ze[b].bit_decompose(W)[h]

    if do_odd:
        aw0_b = list(aw0.bit_decompose(W))
        aw1_b = list(aw1.bit_decompose(W))
        bw0_b = list(bw0.bit_decompose(W))
        bw1_b = list(bw1.bit_decompose(W))
        ue_b = [list(ue[b].bit_decompose(W)) for b in range(w_u)]
        pe_b = [list(pe[b].bit_decompose(W)) for b in range(w_p)]
        ve_b = [list(ve[b].bit_decompose(W)) for b in range(w_u)]
        qe_b = [list(qe[b].bit_decompose(W)) for b in range(w_p)]

        a0_o = sbits.bit_compose(aw0_b[1:])
        a1_o = sbits.bit_compose(aw1_b[1:])
        b0_o = sbits.bit_compose(bw0_b[:w])
        b1_o = sbits.bit_compose(bw1_b[:w])

        # Left neighbor of odd lane l is even lane l+1; top neighbor is even lane l
        u_ol = [ue_b[b][1:] for b in range(w_u)]
        p_ol = [pe_b[b][1:] for b in range(w_p)]
        v_ot = [ve_b[b][:w] for b in range(w_u)]
        q_ot = [qe_b[b][:w] for b in range(w_p)]

        if b_o_top is not None:
            set_const_edge(v_ot, b_o_top, b_o_top_val)
            set_const_edge(q_ot, b_o_top, 0)
        if b_o_left is not None:
            set_const_edge(u_ol, b_o_left, b_o_left_val)
            set_const_edge(p_ol, b_o_left, 0)

        uo_in = [sbits.bit_compose(u_ol[b]) for b in range(w_u)]
        po_in = [sbits.bit_compose(p_ol[b]) for b in range(w_p)]
        vo_in = [sbits.bit_compose(v_ot[b]) for b in range(w_u)]
        qo_in = [sbits.bit_compose(q_ot[b]) for b in range(w_p)]

        uo, po, vo, qo, _ = cell_fn(a0_o, a1_o, b0_o, b1_o, uo_in, po_in, vo_in, qo_in, ones_w)

        for b in range(w_u):
            prev_u[b].write(uo[b])
            prev_v[b].write(vo[b])
        for b in range(w_p):
            prev_p[b].write(po[b])
            prev_q[b].write(qo[b])

        nxt = r + 1 + 2 * h
        a0_win.write(sbits.bit_compose(aw0_b[1:] + [a0[nxt]]))
        a1_win.write(sbits.bit_compose(aw1_b[1:] + [a1[nxt]]))
        b0_win.write(sbits.bit_compose([b0[nxt]] + bw0_b[:w]))
        b1_win.write(sbits.bit_compose([b1[nxt]] + bw1_b[:w]))

# Phase 1: Ramp-up r = 0 .. h
for r in range(h + 1):
    ev_val = 0 if r == 0 else o_pen
    run_step(
        r,
        b_e_top=h - r, b_e_top_val=ev_val,
        b_e_left=h + r, b_e_left_val=ev_val,
        b_o_top=(h - 1 - r) if r < h else None, b_o_top_val=o_pen,
        b_o_left=(h + r) if r < h else None, b_o_left_val=o_pen,
        do_odd=(r < n - 1),
    )

# Phase 2: Interior hot loop r = h + 1 .. n - 2 (ZERO border masks!)
@for_range(h + 1, n - 1)
def _(r):
    run_step(r, do_odd=True)

# Final even step r = n - 1
if n - 1 > h:
    run_step(n - 1, do_odd=False)

# 1-AND-per-FA Wallace reduction of sum_{r=0}^{n-1} Z_lo[r] (0 integer adders in DP!)
def fa(x, y, z):
    ac = x ^ z
    bc = y ^ z
    return ac ^ y, z ^ (ac & bc)

def ha(x, y):
    return x ^ y, x & y

out_bits = (n * ((1 << w_z) - 1)).bit_length() + 1
cols = [[] for _ in range(out_bits)]
for b in range(w_z):
    for r in range(n):
        cols[b].append(z_diag[b][r])

res_bits = []
for bit_w in range(out_bits):
    col = cols[bit_w]
    carries = []
    while len(col) >= 3:
        x, y, z = col.pop(), col.pop(), col.pop()
        s, co = fa(x, y, z)
        col.append(s)
        carries.append(co)
    if len(col) == 2:
        x, y = col.pop(), col.pop()
        s, co = ha(x, y)
        col.append(s)
        carries.append(co)
    if carries and bit_w + 1 < out_bits:
        cols[bit_w + 1].extend(carries)
    res_bits.append(col[0] if col else zero1)

sum_zlo = sbits.bit_compose(res_bits)
offset = (z_shift - 2 * q_pen) * n
rev_sum = sum_zlo.reveal()
print_ln('DG_BANDED matrix=%s n=%s w=%s SUM_ZLO=%s OFFSET=%s', matrix, n, w, rev_sum, offset)
'''

# ============================================================================
# 3. Semi-Global Read-to-Locus Delta-Gotoh (m-lane SIMD anti-diagonal, 0 leakage!)
# ============================================================================
MPC_DG_SEMIGLOBAL = r'''
from Compiler.GC.types import sbits, sbitint
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

''' + MPC_CELL_HELPERS + r'''

matrix = program.args[1]   # affine1 | minimap2 | bwamem
m = int(program.args[2])   # read length (e.g. 150 or 250)
n = int(program.args[3])   # target locus length (e.g. 1000)

CFG = {
    "affine1":  (3, 1, 1, 2, cell_affine1),
    "minimap2": (3, 2, 2, 3, cell_minimap2),
    "bwamem":   (4, 3, 6, 7, cell_bwamem),
}
w_u, w_p, o_pen, q_pen, cell_fn = CFG[matrix]

sb1 = sbits.get_type(1)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero1 = sb1(0)
one1 = sb1(1)
sb50 = sbits.get_type(50)

def read_bits_len(player, length, pad_right=0):
    arr = Array(length + pad_right, sb1)
    arr.assign_all(zero1)
    idx = 0
    for _ in range(length // 50):
        bits = sb50.get_input_from(player).bit_decompose(50)
        for j in range(50):
            arr[idx + j] = bits[j]
        idx += 50
    rem = length % 50
    if rem > 0:
        bits = sbits.get_type(rem).get_input_from(player).bit_decompose(rem)
        for j in range(rem):
            arr[idx + j] = bits[j]
    return arr

a0 = read_bits_len(0, m, 0)
a1 = read_bits_len(0, m, 0)
b0 = read_bits_len(1, n, m)
b1 = read_bits_len(1, n, m)

a0_vec = sbits.bit_compose([a0[l] for l in range(m)])
a1_vec = sbits.bit_compose([a1[l] for l in range(m)])
b0_win = MemValue(sbm(0))
b1_win = MemValue(sbm(0))

prev_u = [MemValue(sbm(0)) for _ in range(w_u)]
prev_p = [MemValue(sbm(0)) for _ in range(w_p)]
prev_v = [MemValue(sbm(0)) for _ in range(w_u)]
prev_q = [MemValue(sbm(0)) for _ in range(w_p)]

# Store bottom-row horizontal differences V[m, 1..n] (each w_u bits)
v_bot = [Array(n, sb1) for _ in range(w_u)]

q_bits = [one1 if ((q_pen >> b) & 1) else zero1 for b in range(w_u)]

def step_wave(t, col0_lane=None, save_bot=False):
    bw0_b = list(b0_win.read().bit_decompose(m))
    bw1_b = list(b1_win.read().bit_decompose(m))
    nb0 = sbits.bit_compose([b0[t]] + bw0_b[:m - 1])
    nb1 = sbits.bit_compose([b1[t]] + bw1_b[:m - 1])
    b0_win.write(nb0)
    b1_win.write(nb1)

    # Top neighbor (i-1, j) is lane l-1 of prev_v/prev_q; lane 0 (i=1) ALWAYS gets Semi-Global V[0,j]=q, Q[0,j]=0!
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(w_u)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(w_p)]

    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(w_u)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(w_p)]
        cval = 0 if col0_lane == 0 else o_pen
        for b in range(w_u):
            ul_b[b][col0_lane] = one1 if ((cval >> b) & 1) else zero1
        for b in range(w_p):
            pl_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(w_u)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(w_p)]
    else:
        u_in = [prev_u[b].read() for b in range(w_u)]
        p_in = [prev_p[b].read() for b in range(w_p)]

    uo, po, vo, qo, _ = cell_fn(a0_vec, a1_vec, nb0, nb1, u_in, p_in, v_in, q_in, ones_m)
    for b in range(w_u):
        prev_u[b].write(uo[b])
        prev_v[b].write(vo[b])
    for b in range(w_p):
        prev_p[b].write(po[b])
        prev_q[b].write(qo[b])

    if save_bot:
        j_idx = t - (m - 1)
        for b in range(w_u):
            v_bot[b][j_idx] = vo[b].bit_decompose(m)[m - 1]

# Ramp-up t = 0 .. m - 1 (inject col 0 border at lane t; at t == m - 1 also save V[m, 1])
for t in range(m):
    step_wave(t, col0_lane=t, save_bot=(t == m - 1))

# Hot loop t = m .. n + m - 2 (ZERO border masks!)
@for_range(m, n + m - 1)
def _(t):
    step_wave(t, col0_lane=None, save_bot=True)

# Exact bottom-row horizontal telescoping prefix-sum max (0 position leakage!)
si16 = sbitint.get_type(16)
H_cur = MemValue(si16(-(o_pen + m)))
H_best = MemValue(si16(-(o_pen + m)))
si_q = si16(q_pen)

@for_range(n)
def _(j):
    # Explicit zero-extension to 16 bits (0 ANDs; avoids MP-SPDZ sign-extension quirk!)
    vj_bits = [v_bot[b][j] for b in range(w_u)] + [zero1] * (16 - w_u)
    vj = si16(sbits.bit_compose(vj_bits))
    nh = H_cur.read() + vj - si_q
    H_cur.write(nh)
    H_best.write(H_best.read().max(nh))

print_ln('DG_SEMIGLOBAL matrix=%s m=%s n=%s SCORE=%s', matrix, m, n, H_best.read().reveal())
'''

# ============================================================================
# 4. Ultra-Lean Hand-Optimized 16-bit Ripple-Carry SIMD Textbook Gotoh Baseline
#    (ZERO strawman! Bit-sliced anti-diagonal ripple-carry ~220 ANDs/cell!)
# ============================================================================
MPC_RIPPLE16_BANDED = r'''
from Compiler.GC.types import sbits
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

n = int(program.args[1])
w = int(program.args[2])   # even half-band (50)
M_sc = int(program.args[3])
X_sc = int(program.args[4])
o_sc = int(program.args[5])
e_sc = int(program.args[6])
q_sc = o_sc + e_sc

B = 16
h = w // 2
W = w + 1
sb1 = sbits.get_type(1)
sbW = sbits.get_type(W)
sbw = sbits.get_type(w)
ones_W = sbW((1 << W) - 1)
ones_w = sbw((1 << w) - 1)
zero1 = sb1(0)
one1 = sb1(1)
sb50 = sbits.get_type(50)

def read_padded_bits(player):
    arr = Array(n + w, sb1)
    arr.assign_all(zero1)
    idx = 0
    for _ in range(n // 50):
        bits = sb50.get_input_from(player).bit_decompose(50)
        for j in range(50):
            arr[h + idx + j] = bits[j]
        idx += 50
    rem = n % 50
    if rem > 0:
        bits = sbits.get_type(rem).get_input_from(player).bit_decompose(rem)
        for j in range(rem):
            arr[h + idx + j] = bits[j]
    return arr

a0 = read_padded_bits(0); a1 = read_padded_bits(0)
b0 = read_padded_bits(1); b1 = read_padded_bits(1)

def add_const(x, c_val, ones):
    # Ripple-carry add public signed B-bit constant (c_val & 0xFFFF) -> <= B-1 ANDs (and 0 for leading 0s!)
    c_u = c_val & ((1 << B) - 1)
    out = []
    carry = None
    for k in range(B):
        ck = (c_u >> k) & 1
        if carry is None:
            if ck == 0:
                out.append(x[k])
            else:
                out.append(x[k] ^ ones)
                carry = x[k]
        else:
            if ck == 0:
                out.append(x[k] ^ carry)
                if k < B - 1:
                    carry = x[k] & carry
            else:
                out.append(x[k] ^ carry ^ ones)
                if k < B - 1:
                    # maj(x[k], 1, carry) = x[k] | carry
                    carry = ((x[k] ^ ones) & (carry ^ ones)) ^ ones
    return out

def max_signed(x, y, ones):
    # Signed B-bit max(x, y): B ANDs for x < y + B ANDs for mux = 2B ANDs!
    # Signed x < y <=> unsigned (x ^ MSB) < (y ^ MSB)
    lt = (x[0] ^ ones) & y[0]
    for k in range(1, B):
        xk = (x[k] ^ ones) if k == B - 1 else x[k]
        yk = (y[k] ^ ones) if k == B - 1 else y[k]
        lt = lt ^ (((xk ^ ones) ^ lt) & (yk ^ lt))
    return [x[k] ^ (lt & (x[k] ^ y[k])) for k in range(B)]

def add_var(x, y, ones):
    out = [x[0] ^ y[0]]
    c = x[0] & y[0]
    for k in range(1, B):
        ac = x[k] ^ c
        out.append(ac ^ y[k])
        if k < B - 1:
            c = c ^ (ac & (y[k] ^ c))
    return out

def gotoh_ripple16_step(a0v, a1v, b0v, b1v, hd, hl, el, ht, ft, ones, zvec):
    # Textbook 16-bit Gotoh using minimal ripple-carry adders & comparators!
    eq = ((a0v ^ b0v) ^ ones) & ((a1v ^ b1v) ^ ones)  # 1 AND
    # s = eq ? M_sc : -X_sc (0 ANDs via linear map of eq for each bit!)
    m_u = M_sc & 0xFFFF
    x_u = (-X_sc) & 0xFFFF
    s_bits = []
    for k in range(B):
        mb = (m_u >> k) & 1; xb = (x_u >> k) & 1
        if mb == xb:
            s_bits.append(ones if mb else zvec)
        elif mb == 1:
            s_bits.append(eq)
        else:
            s_bits.append(eq ^ ones)
    diag = add_var(hd, s_bits, ones)                  # 15 ANDs
    e_cur = max_signed(add_const(el, -e_sc, ones), add_const(hl, -q_sc, ones), ones)  # ~15+15+32
    f_cur = max_signed(add_const(ft, -e_sc, ones), add_const(ht, -q_sc, ones), ones)  # ~15+15+32
    h_cur = max_signed(max_signed(diag, e_cur, ones), f_cur, ones)                    # 32+32
    return h_cur, e_cur, f_cur

# State across anti-diagonals: H_prev2 (diagonal), H_prev1, E_prev1, F_prev1!
NEG_U = (-16384) & 0xFFFF
def const_vec(val, sb_t, L):
    vu = val & 0xFFFF
    m_all = (1 << L) - 1
    return [MemValue(sb_t(m_all if ((vu >> k) & 1) else 0)) for k in range(B)]

# Track H_even_prev (W lanes from r-1 even = diag for r even!), H_odd_prev, E_odd_prev, F_odd_prev (w lanes from r-1 odd)
a0_win = MemValue(sbits.bit_compose([a0[l] for l in range(W)]))
a1_win = MemValue(sbits.bit_compose([a1[l] for l in range(W)]))
b0_win = MemValue(sbits.bit_compose([b0[2 * h - l] for l in range(W)]))
b1_win = MemValue(sbits.bit_compose([b1[2 * h - l] for l in range(W)]))

H_ep = const_vec(-16384, sbW, W)
H_op = const_vec(-16384, sbw, w)
E_op = const_vec(-16384, sbw, w)
F_op = const_vec(-16384, sbw, w)
zero_W = sbW(0); zero_w = sbw(0)

def set_b(lists, pos, val):
    vu = val & 0xFFFF
    for k in range(B):
        lists[k][pos] = one1 if ((vu >> k) & 1) else zero1

H_nn = [MemValue(sb1(0)) for _ in range(B)]

def run_step(r, b_e_top=None, b_e_left=None, b_o_top=None, b_o_left=None, do_odd=True):
    # Even step r (W lanes):
    #   diag (i-1,j-1) is lane l of H_ep (from r-1 even!)
    #   left (i,j-1) is lane l of H_op/E_op (lane w is NEG)
    #   top  (i-1,j) is lane l-1 of H_op/F_op (lane 0 is NEG)
    hd_l = [list(H_ep[k].read().bit_decompose(W)) for k in range(B)]
    hl_l = [list(H_op[k].read().bit_decompose(w)) + [one1 if ((NEG_U >> k) & 1) else zero1] for k in range(B)]
    el_l = [list(E_op[k].read().bit_decompose(w)) + [one1 if ((NEG_U >> k) & 1) else zero1] for k in range(B)]
    ht_l = [[one1 if ((NEG_U >> k) & 1) else zero1] + list(H_op[k].read().bit_decompose(w)) for k in range(B)]
    ft_l = [[one1 if ((NEG_U >> k) & 1) else zero1] + list(F_op[k].read().bit_decompose(w)) for k in range(B)]

    if b_e_top is not None:
        # i=1, j = 2*r + 1 -> diag=(0, 2r), top=(0, 2r+1)
        j_val = 2 * r + 1
        set_b(hd_l, b_e_top, 0 if r == 0 else -(o_sc + (j_val - 1) * e_sc))
        set_b(ht_l, b_e_top, -(o_sc + j_val * e_sc))
        set_b(ft_l, b_e_top, -16384)
    if b_e_left is not None:
        # j=1, i = 2*r + 1 -> diag=(2r, 0), left=(2r+1, 0)
        i_val = 2 * r + 1
        set_b(hd_l, b_e_left, 0 if r == 0 else -(o_sc + (i_val - 1) * e_sc))
        set_b(hl_l, b_e_left, -(o_sc + i_val * e_sc))
        set_b(el_l, b_e_left, -16384)

    aw0 = a0_win.read(); aw1 = a1_win.read(); bw0 = b0_win.read(); bw1 = b1_win.read()
    he, ee, fe = gotoh_ripple16_step(
        aw0, aw1, bw0, bw1,
        [sbits.bit_compose(hd_l[k]) for k in range(B)],
        [sbits.bit_compose(hl_l[k]) for k in range(B)],
        [sbits.bit_compose(el_l[k]) for k in range(B)],
        [sbits.bit_compose(ht_l[k]) for k in range(B)],
        [sbits.bit_compose(ft_l[k]) for k in range(B)],
        ones_W, zero_W,
    )
    for k in range(B):
        H_ep[k].write(he[k])

    if not do_odd:
        for k in range(B):
            H_nn[k].write(he[k].bit_decompose(W)[h])
        return

    # Odd step r (w lanes):
    #   diag (i-1,j-1) is lane l of H_op (from r-1 odd!)
    #   left (i,j-1) is lane l+1 of he/ee
    #   top  (i-1,j) is lane l of he/fe
    hd_o = [list(H_op[k].read().bit_decompose(w)) for k in range(B)]
    hl_o = [list(he[k].bit_decompose(W))[1:] for k in range(B)]
    el_o = [list(ee[k].bit_decompose(W))[1:] for k in range(B)]
    ht_o = [list(he[k].bit_decompose(W))[:w] for k in range(B)]
    ft_o = [list(fe[k].bit_decompose(W))[:w] for k in range(B)]

    if b_o_top is not None:
        j_val = 2 * r + 2
        set_b(hd_o, b_o_top, -(o_sc + (j_val - 1) * e_sc))
        set_b(ht_o, b_o_top, -(o_sc + j_val * e_sc))
        set_b(ft_o, b_o_top, -16384)
    if b_o_left is not None:
        i_val = 2 * r + 2
        set_b(hd_o, b_o_left, -(o_sc + (i_val - 1) * e_sc))
        set_b(hl_o, b_o_left, -(o_sc + i_val * e_sc))
        set_b(el_o, b_o_left, -16384)

    aw0_b = list(aw0.bit_decompose(W)); aw1_b = list(aw1.bit_decompose(W))
    bw0_b = list(bw0.bit_decompose(W)); bw1_b = list(bw1.bit_decompose(W))
    ho, eo, fo = gotoh_ripple16_step(
        sbits.bit_compose(aw0_b[1:]), sbits.bit_compose(aw1_b[1:]),
        sbits.bit_compose(bw0_b[:w]), sbits.bit_compose(bw1_b[:w]),
        [sbits.bit_compose(hd_o[k]) for k in range(B)],
        [sbits.bit_compose(hl_o[k]) for k in range(B)],
        [sbits.bit_compose(el_o[k]) for k in range(B)],
        [sbits.bit_compose(ht_o[k]) for k in range(B)],
        [sbits.bit_compose(ft_o[k]) for k in range(B)],
        ones_w, zero_w,
    )
    for k in range(B):
        H_op[k].write(ho[k]); E_op[k].write(eo[k]); F_op[k].write(fo[k])

    nxt = r + 1 + 2 * h
    a0_win.write(sbits.bit_compose(aw0_b[1:] + [a0[nxt]]))
    a1_win.write(sbits.bit_compose(aw1_b[1:] + [a1[nxt]]))
    b0_win.write(sbits.bit_compose([b0[nxt]] + bw0_b[:w]))
    b1_win.write(sbits.bit_compose([b1[nxt]] + bw1_b[:w]))

for r in range(h + 1):
    run_step(r, b_e_top=h - r, b_e_left=h + r,
             b_o_top=(h - 1 - r) if r < h else None,
             b_o_left=(h + r) if r < h else None,
             do_odd=(r < n - 1))

@for_range(h + 1, n - 1)
def _(r):
    run_step(r, do_odd=True)

if n - 1 > h:
    run_step(n - 1, do_odd=False)

from Compiler.GC.types import sbitint
sc_val = sbitint.get_type(16)(sbits.bit_compose([H_nn[k].read() for k in range(B)]))
print_ln('RIPPLE16_GOTOH n=%s w=%s SCORE=%s', n, w, sc_val.reveal())
'''

# ============================================================================
# 5. Native MP-SPDZ sbitint(16) Semi-Global Baseline (m x n)
# ============================================================================
MPC_TB_SEMIGLOBAL = r'''
from Compiler.GC.types import sbitint, sbits
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

m = int(program.args[1])
n = int(program.args[2])
M_sc = int(program.args[3])
X_sc = int(program.args[4])
o_sc = int(program.args[5])
e_sc = int(program.args[6])
q_sc = o_sc + e_sc

si = sbitint.get_type(16)
sb1 = sbits.get_type(1)
sb50 = sbits.get_type(50)
NEG = si(-16384)

def read_bases(player, length):
    a0 = Array(length, sb1); a1 = Array(length, sb1)
    for arr in (a0, a1):
        idx = 0
        for _ in range(length // 50):
            bs = sb50.get_input_from(player).bit_decompose(50)
            for j in range(50):
                arr[idx + j] = bs[j]
            idx += 50
        rem = length % 50
        if rem > 0:
            bs = sbits.get_type(rem).get_input_from(player).bit_decompose(rem)
            for j in range(rem):
                arr[idx + j] = bs[j]
    return a0, a1

a0, a1 = read_bases(0, m)
b0, b1 = read_bases(1, n)

H_prev = Array(n + 1, si); F_prev = Array(n + 1, si)
H_cur = Array(n + 1, si); F_cur = Array(n + 1, si)
H_prev.assign_all(si(0))
F_prev.assign_all(NEG)
si_M = si(M_sc); si_lo = si(-X_sc); si_e = si(e_sc); si_q = si(q_sc)

@for_range(1, m + 1)
def _(i):
    H_cur[0] = si(-o_sc - i * e_sc)
    E_run = MemValue(NEG)
    ai0 = a0[i - 1]; ai1 = a1[i - 1]
    @for_range(1, n + 1)
    def _(j):
        eq = ((ai0 ^ b0[j - 1]) ^ sb1(1)) & ((ai1 ^ b1[j - 1]) ^ sb1(1))
        s_val = eq.if_else(si_M, si_lo)
        h_diag = H_prev[j - 1] + s_val
        e_val = (E_run.read() - si_e).max(H_cur[j - 1] - si_q)
        E_run.write(e_val)
        f_val = (F_prev[j] - si_e).max(H_prev[j] - si_q)
        F_cur[j] = f_val
        H_cur[j] = h_diag.max(e_val).max(f_val)
    @for_range(n + 1)
    def _(j):
        H_prev[j] = H_cur[j]; F_prev[j] = F_cur[j]

best = MemValue(H_prev[0])
@for_range(1, n + 1)
def _(j):
    best.write(best.read().max(H_prev[j]))

print_ln('TB_SEMIGLOBAL m=%s n=%s SCORE=%s', m, n, best.read().reveal())
'''

# ============================================================================
# 6. Native MP-SPDZ Circuit(...) Interop Test for ALL 8 AXIOM v11.0.0 Bristol Circuits!
# ============================================================================
MPC_BRISTOL_INTEROP = r'''
from Compiler.circuit import Circuit
from Compiler.GC.types import sbits
from Compiler.library import print_ln

sb1 = sbits.get_type(1)

def run_circ(name, widths, vals, take_bits=None):
    c = Circuit(name)
    ins = [[sb1((v >> b) & 1) for b in range(w)] for w, v in zip(widths, vals)]
    out = c(*ins)
    bits = (out.v[:take_bits] + [sb1(0)]) if take_bits is not None else out.v
    return sbits.bit_compose(bits).reveal()

# Verify all 8 AXIOM v11.0.0 Netlist-TV circuits directly inside MP-SPDZ!
# 1x1 test inputs: a=1 (C), b=1 (C) match, u_l=3, p_l=1, v_t=2, q_t=1 -> state packed per matrix
r_a1 = run_circ('delta_gotoh_affine1_1x1', [16, 16, 16], [1, 1, 3 | (1 << 3) | (2 << 4) | (1 << 7)])
r_m1 = run_circ('delta_gotoh_minimap2_1x1', [16, 16, 16], [1, 1, 3 | (1 << 3) | (2 << 5) | (1 << 8)])
r_b1 = run_circ('delta_gotoh_bwamem_1x1', [32, 32, 32], [1, 1, 5 | (2 << 4) | (4 << 7) | (2 << 11)])

# 2x2 test inputs: a=0b0100 (A,C), b=0b0100 (A,C), u10=0,p10=0, u20=o,p20=0, v01=0,q01=0, v02=o,q02=0
r_a2 = run_circ('delta_gotoh_affine1_2x2', [32, 32, 32], [4, 4, (1 << 4) | (1 << 12)])
r_m2 = run_circ('delta_gotoh_minimap2_2x2', [32, 32, 32], [4, 4, (2 << 5) | (2 << 15)])
r_b2 = run_circ('delta_gotoh_bwamem_2x2', [64, 64, 64], [4, 4, (6 << 7) | (6 << 21)], take_bits=36)

# wave4_u128 test inputs: 4 lanes all identical to 1x1 test vector
st_m1 = 3 | (1 << 3) | (2 << 5) | (1 << 8)
st_m4 = st_m1 | (st_m1 << 10) | (st_m1 << 20) | (st_m1 << 30)
r_mw4 = run_circ('delta_gotoh_minimap2_wave4_u128', [128, 128, 128], [0x55, 0x55, st_m4], take_bits=12)

st_b1 = 5 | (2 << 4) | (4 << 7) | (2 << 11)
st_b4 = st_b1 | (st_b1 << 14) | (st_b1 << 28) | (st_b1 << 42)
r_bw4 = run_circ('delta_gotoh_bwamem_wave4_u128', [128, 128, 128], [0x55, 0x55, st_b4], take_bits=17)

print_ln('BRISTOL_INTEROP A1=%s M1=%s B1=%s A2=%s M2=%s B2=%s MW4_L0=%s BW4_L0=%s',
         r_a1, r_m1, r_b1, r_a2, r_m2, r_b2, r_mw4, r_bw4)
'''


def write_dna_inputs(seq_a: str, seq_b: str, prefix: str, three_party: bool = False) -> None:
    def encode(seq: str, path: Path) -> None:
        vals = []
        for bit_idx in (0, 1):
            for off in range(0, len(seq), 50):
                chunk = seq[off : off + 50]
                word = 0
                for j, ch in enumerate(chunk):
                    if (MP[ch] >> bit_idx) & 1:
                        word |= 1 << j
                vals.append(str(word))
        path.write_text(" ".join(vals) + "\n", encoding="utf-8")

    encode(seq_a, MP_SPDZ / f"Player-Data/{prefix}-P0-0")
    encode(seq_b, MP_SPDZ / f"Player-Data/{prefix}-P1-0")
    if three_party:
        (MP_SPDZ / f"Player-Data/{prefix}-P2-0").write_text("\n", encoding="utf-8")


def parse_mp_log(text: str) -> dict:
    m_time = re.search(r"Time\s*=\s*([0-9.eE+-]+)\s*seconds", text)
    m_p0 = re.search(r"Data sent\s*=\s*([0-9.eE+-]+)\s*MB\s*in\s*~?(\d+)\s*rounds", text)
    m_glob = re.search(r"Global data sent\s*=\s*([0-9.eE+-]+)\s*MB", text)
    m_score = re.search(r"SCORE=(-?\d+)", text)
    m_sum = re.search(r"SUM_ZLO=(\d+)\s+OFFSET=(-?\d+)", text)
    score = int(m_score.group(1)) if m_score else (int(m_sum.group(1)) + int(m_sum.group(2)) if m_sum else None)
    return {
        "score": score,
        "wall_time_s": float(m_time.group(1)) if m_time else None,
        "p0_data_mb": float(m_p0.group(1)) if m_p0 else None,
        "rounds": int(m_p0.group(2)) if m_p0 else None,
        "global_data_mb": float(m_glob.group(1)) if m_glob else None,
    }


def compile_mpc(mpc_name: str, args: list[str], bit_len: int = 64) -> tuple[str, float, int | None]:
    prog_id = "-".join([mpc_name] + args) if args else mpc_name
    t0 = time.perf_counter()
    cp = subprocess.run(
        ["python3", "compile.py", "-B", str(bit_len), mpc_name] + args,
        cwd=MP_SPDZ, capture_output=True, text=True, check=False,
    )
    if cp.returncode != 0:
        raise RuntimeError(f"compile {prog_id} failed:\n{cp.stdout}\n{cp.stderr}")
    ct = round(time.perf_counter() - t0, 3)
    m_tr = re.search(r"(\d+)\s+bit triples", cp.stdout + cp.stderr)
    tr = int(m_tr.group(1)) if m_tr else None
    return prog_id, ct, tr


def run_parties(prog_id: str, input_prefix: str, port: int, protocol: str = "yao") -> str:
    if protocol == "yao":
        exe = "./bin/Linux-adx/yao-party.x"
        n_parties = 2
    elif protocol == "rep3":
        exe = "./bin/Linux-adx/replicated-bin-party.x"
        n_parties = 3
    else:
        raise ValueError(protocol)
    logs = [Path(f"/tmp/{prog_id}_{protocol}_p{i}.log") for i in range(n_parties)]
    procs = []
    fhs = [p.open("w") for p in logs]
    try:
        for i in range(n_parties):
            cmd = [exe, "-pn", str(port), "-p", str(i)]
            if input_prefix:
                cmd += ["-IF", f"Player-Data/{input_prefix}"]
            cmd.append(prog_id)
            procs.append(subprocess.Popen(cmd, cwd=MP_SPDZ, stdout=fhs[i], stderr=subprocess.STDOUT))
        rcs = [pr.wait() for pr in procs]
    finally:
        for fh in fhs:
            fh.close()
    if any(rc != 0 for rc in rcs):
        dump = "\n".join(f"--- P{i} rc={rcs[i]} ---\n" + logs[i].read_text() for i in range(n_parties))
        raise RuntimeError(f"{prog_id} ({protocol}) failed:\n{dump}")
    return logs[0].read_text()


def main() -> None:
    # Stage MP-SPDZ sources
    (MP_SPDZ / "Programs/Source/dg_banded.mpc").write_text(MPC_DG_BANDED, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/dg_semiglobal.mpc").write_text(MPC_DG_SEMIGLOBAL, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/ripple16_gotoh.mpc").write_text(MPC_RIPPLE16_BANDED, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/tb_semiglobal.mpc").write_text(MPC_TB_SEMIGLOBAL, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/dg_bristol_interop.mpc").write_text(MPC_BRISTOL_INTEROP, encoding="utf-8")

    # Copy all 8 AXIOM v11.0.0 .bristol circuits into MP-SPDZ Circuits/ as *.txt for native Circuit(...) check
    for br in CIRCUITS_WIN.glob("*.bristol"):
        shutil.copyfile(br, MP_SPDZ / "Programs/Circuits" / f"{br.stem}.txt")

    results: dict = {
        "bristol_native_interop": {},
        "baselines_yao": {"textbook_sbitint16_banded": {}, "ripple16_simd_banded": {}, "textbook_sbitint16_semiglobal": {}},
        "delta_gotoh_yao": {"znf717_banded": {}, "clinvar_indels_banded": {}, "semiglobal_read_to_locus": {}},
        "rep3_3pc_live": {"textbook_sbitint16_banded": {}, "delta_gotoh_znf717_banded": {}, "delta_gotoh_semiglobal": {}},
    }
    port = 16400

    # --- 1. Native MP-SPDZ Circuit(...) interop across ALL 8 AXIOM Bristol files ---
    prog_id, ct, tr = compile_mpc("dg_bristol_interop", [], bit_len=64)
    out = run_parties(prog_id, "", port, "yao"); port += 10
    parsed = parse_mp_log(out)
    m_line = re.search(r"BRISTOL_INTEROP\s+([^\n]+)", out)
    # Expected total bit triples = 18 + 26 + 40 + 72 + 104 + 160 + 104 + 160 = 684!
    assert tr == 684, f"Expected exact 684 bit triples across 8 Bristol tiles, got {tr}"
    # Verify exact decoded values match Python textbook Gotoh!
    # A1: a=1,b=1(match,Sp=5), u=3,p=1(Ep=4), v=2,q=1(Fp=3) -> Z=5, U=3, V=2, P=0, Q=0 -> 3|(0<<3)|(2<<4)|(0<<7)|(5<<8) = 1315
    # M1: a=1,b=1(match,Sp=7), u=3,p=1(Ep=4), v=2,q=1(Fp=3) -> Z=7(zlo=3), U=5, V=4, P=0, Q=0 -> 5|(0<<3)|(4<<5)|(0<<8)|(3<<10) = 3205
    # B1: a=1,b=1(match,Sp=15), u=5,p=2(Ep=7), v=4,q=2(Fp=6) -> Z=15(zlo=7), U=11, V=10, P=0, Q=0 -> 11|(0<<4)|(10<<7)|(0<<11)|(7<<14) = 115979
    assert "A1=1315 M1=3205 B1=115979" in m_line.group(1), f"Interop 1x1 mismatch: {m_line.group(1)}"
    assert "MW4_L0=3205 BW4_L0=115979" in m_line.group(1), f"Interop u128 wave4 mismatch: {m_line.group(1)}"
    results["bristol_native_interop"] = {
        "circuits_loaded": 8,
        "exact_total_bit_triples": tr,
        "expected_bit_triples": 684,
        "output_line": m_line.group(1).strip(),
        "wall_time_s": parsed["wall_time_s"],
        "global_data_mb": parsed["global_data_mb"],
    }
    print(f"[INTEROP PASS] 8/8 AXIOM v11 Bristol tiles loaded in MP-SPDZ: triples={tr}==684 | {m_line.group(1).strip()} | {parsed['wall_time_s']:.4f}s", flush=True)

    # --- 2. Baselines (Live 2PC Yao) ---
    # 2a. Native MP-SPDZ sbitint(16) Banded Global Gotoh (n=1000 all 3 matrices + n=2000 minimap2/2)
    MAT_ARGS = {
        "DNA_Affine1":    ("affine1",  1, 1, 1, 1),
        "DNA_minimap2_2": ("minimap2", 1, 2, 2, 1),
        "DNA_BWAMEM":     ("bwamem",   1, 4, 6, 1),
    }
    for n in [1000, 2000]:
        d = json.loads((DATA_DIR / f"znf717_gotoh_n{n}.json").read_text())
        pfx = f"DGZ_{n}"
        write_dna_inputs(d["seq_a"], d["seq_b"], pfx, three_party=True)
        hb = d["half_band"]
        mats = ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"] if n == 1000 else ["DNA_minimap2_2"]
        for mname in mats:
            _, M, X, o, e = MAT_ARGS[mname]
            prog_id, ct, tr = compile_mpc("textbook_gotoh_banded", [str(n), str(hb), str(M), str(X), str(o), str(e), "16"], bit_len=16)
            out = run_parties(prog_id, pfx, port, "yao"); port += 10
            p = parse_mp_log(out)
            exp = d["gotoh_scores"][mname]
            assert p["score"] == exp, f"TB {mname} n={n}: got {p['score']} != {exp}"
            p.update({"compile_time_s": ct, "bit_triples": tr, "expected_score": exp, "length": n, "half_band": hb, "leakage_bits": 0})
            results["baselines_yao"]["textbook_sbitint16_banded"][f"{mname}_n{n}"] = p
            print(f"[TB sbitint16 YAO] {mname:14s} n={n:4d} hb={hb:3d}: SCORE={p['score']} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:.2f} MB | rounds={p['rounds']}", flush=True)

    # 2b. Hand-optimized SIMD Ripple-Carry 16-bit Textbook Banded Gotoh (n=1000, minimap2/2 & BWAMEM)
    d1k = json.loads((DATA_DIR / "znf717_gotoh_n1000.json").read_text())
    for mname in ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"]:
        _, M, X, o, e = MAT_ARGS[mname]
        prog_id, ct, tr = compile_mpc("ripple16_gotoh", ["1000", "50", str(M), str(X), str(o), str(e)], bit_len=64)
        out = run_parties(prog_id, "DGZ_1000", port, "yao"); port += 10
        p = parse_mp_log(out)
        exp = d1k["gotoh_scores"][mname]
        assert p["score"] == exp, f"RIPPLE16 {mname} n=1000: got {p['score']} != {exp}"
        p.update({"compile_time_s": ct, "bit_triples": tr, "expected_score": exp, "length": 1000, "half_band": 50, "leakage_bits": 0})
        results["baselines_yao"]["ripple16_simd_banded"][f"{mname}_n1000"] = p
        print(f"[RIPPLE16 SIMD YAO] {mname:14s} n=1000 hb= 50: SCORE={p['score']} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:.2f} MB | triples={tr} | rounds={p['rounds']}", flush=True)

    # 2c. Native MP-SPDZ sbitint(16) Semi-Global Read-to-Locus (m=150 x n=1000)
    dsg150 = json.loads((DATA_DIR / "semiglobal_m150_n1000.json").read_text())
    write_dna_inputs(dsg150["read_seq"], dsg150["locus_seq"], "DGSG_150_1000", three_party=True)
    for mname in ["DNA_minimap2_2", "DNA_BWAMEM"]:
        _, M, X, o, e = MAT_ARGS[mname]
        prog_id, ct, tr = compile_mpc("tb_semiglobal", ["150", "1000", str(M), str(X), str(o), str(e)], bit_len=16)
        out = run_parties(prog_id, "DGSG_150_1000", port, "yao"); port += 10
        p = parse_mp_log(out)
        exp = dsg150["gotoh_semiglobal_scores"][mname]
        assert p["score"] == exp, f"TB_SG {mname}: got {p['score']} != {exp}"
        p.update({"compile_time_s": ct, "bit_triples": tr, "expected_score": exp, "read_len": 150, "locus_len": 1000, "leakage_bits": 0})
        results["baselines_yao"]["textbook_sbitint16_semiglobal"][f"{mname}_m150_n1000"] = p
        print(f"[TB sbitint16 SG]  {mname:14s} 150x1000: SCORE={p['score']} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:.2f} MB | rounds={p['rounds']}", flush=True)

    # --- 3. Delta-Gotoh 2PC (yao-party.x): Real ZNF717 (n=1k, 2k, 4k, 10k) ---
    for n in [1000, 2000, 4000, 10000]:
        d = json.loads((DATA_DIR / f"znf717_gotoh_n{n}.json").read_text())
        pfx = f"DGZ_{n}"
        if n in (4000, 10000):
            write_dna_inputs(d["seq_a"], d["seq_b"], pfx, three_party=True)
        hb = d["half_band"]
        for mname in ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"]:
            mkey = MAT_ARGS[mname][0]
            prog_id, ct, tr = compile_mpc("dg_banded", [mkey, str(n), str(hb)], bit_len=64)
            out = run_parties(prog_id, pfx, port, "yao"); port += 10
            p = parse_mp_log(out)
            exp = d["gotoh_scores"][mname]
            assert p["score"] == exp, f"DG ZNF717 {mname} n={n}: got {p['score']} != {exp}"
            p.update({"compile_time_s": ct, "bit_triples": tr, "expected_score": exp, "length": n, "half_band": hb, "leakage_bits": 0})
            results["delta_gotoh_yao"]["znf717_banded"][f"{mname}_n{n}"] = p
            print(f"[DG ZNF717 YAO]    {mname:14s} n={n:5d} hb={hb:3d}: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.2f} MB | triples={tr} | rounds={p['rounds']}", flush=True)

    # --- 4. Delta-Gotoh 2PC (yao-party.x): ClinVar-style multi-bp pathogenic indels ---
    for n in [1000, 2000, 4000]:
        d = json.loads((DATA_DIR / f"clinvar_indels_n{n}.json").read_text())
        pfx = f"DGCV_{n}"
        write_dna_inputs(d["seq_a"], d["seq_b"], pfx, three_party=False)
        hb = d["half_band"]
        mats = ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"] if n == 1000 else ["DNA_minimap2_2", "DNA_BWAMEM"]
        for mname in mats:
            mkey = MAT_ARGS[mname][0]
            prog_id = f"dg_banded-{mkey}-{n}-{hb}"  # ALREADY COMPILED ABOVE!
            out = run_parties(prog_id, pfx, port, "yao"); port += 10
            p = parse_mp_log(out)
            exp = d["gotoh_scores"][mname]
            assert p["score"] == exp, f"DG ClinVar {mname} n={n}: got {p['score']} != {exp}"
            p.update({"expected_score": exp, "length": n, "half_band": hb, "leakage_bits": 0})
            results["delta_gotoh_yao"]["clinvar_indels_banded"][f"{mname}_n{n}"] = p
            print(f"[DG CLINVAR YAO]   {mname:14s} n={n:5d} hb={hb:3d}: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.2f} MB | rounds={p['rounds']}", flush=True)

    # --- 5. Delta-Gotoh 2PC (yao-party.x): Semi-Global Read-to-Locus (m=150 & m=250 vs n=1000) ---
    dsg250 = json.loads((DATA_DIR / "semiglobal_m250_n1000.json").read_text())
    write_dna_inputs(dsg250["read_seq"], dsg250["locus_seq"], "DGSG_250_1000", three_party=True)
    for tag, dsg, m_len, pfx in [("m150_n1000", dsg150, 150, "DGSG_150_1000"), ("m250_n1000", dsg250, 250, "DGSG_250_1000")]:
        for mname in ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"]:
            mkey = MAT_ARGS[mname][0]
            prog_id, ct, tr = compile_mpc("dg_semiglobal", [mkey, str(m_len), "1000"], bit_len=64)
            out = run_parties(prog_id, pfx, port, "yao"); port += 10
            p = parse_mp_log(out)
            exp = dsg["gotoh_semiglobal_scores"][mname]
            assert p["score"] == exp, f"DG SG {mname} {tag}: got {p['score']} != {exp}"
            p.update({"compile_time_s": ct, "bit_triples": tr, "expected_score": exp, "read_len": m_len, "locus_len": 1000, "leakage_bits": 0})
            results["delta_gotoh_yao"]["semiglobal_read_to_locus"][f"{mname}_{tag}"] = p
            print(f"[DG SEMIGLOBAL YAO]{mname:14s} {tag:9s}: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.2f} MB | triples={tr} | rounds={p['rounds']}", flush=True)

    # --- 6. Live 3PC Honest-Majority Rep3 (replicated-bin-party.x, TLS 3 parties!) ---
    # 6a. Textbook sbitint(16) n=1000 Rep3 (minimap2/2)
    out = run_parties("textbook_gotoh_banded-1000-50-1-2-2-1-16", "DGZ_1000", port, "rep3"); port += 10
    p = parse_mp_log(out)
    assert p["score"] == d1k["gotoh_scores"]["DNA_minimap2_2"]
    p.update({"expected_score": d1k["gotoh_scores"]["DNA_minimap2_2"], "length": 1000, "half_band": 50, "leakage_bits": 0})
    results["rep3_3pc_live"]["textbook_sbitint16_banded"]["DNA_minimap2_2_n1000"] = p
    print(f"[TB sbitint16 REP3] DNA_minimap2_2 n= 1000: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.4f} MB | rounds={p['rounds']}", flush=True)

    # 6b. Delta-Gotoh Banded ZNF717 Rep3 (n=1000 all 3 matrices + n=4000 minimap2/2 & BWAMEM)
    for n, mats in [(1000, ["DNA_Affine1", "DNA_minimap2_2", "DNA_BWAMEM"]), (4000, ["DNA_minimap2_2", "DNA_BWAMEM"])]:
        d = json.loads((DATA_DIR / f"znf717_gotoh_n{n}.json").read_text())
        hb = d["half_band"]
        for mname in mats:
            mkey = MAT_ARGS[mname][0]
            prog_id = f"dg_banded-{mkey}-{n}-{hb}"
            out = run_parties(prog_id, f"DGZ_{n}", port, "rep3"); port += 10
            p = parse_mp_log(out)
            exp = d["gotoh_scores"][mname]
            assert p["score"] == exp, f"REP3 DG {mname} n={n}: got {p['score']} != {exp}"
            p.update({"expected_score": exp, "length": n, "half_band": hb, "leakage_bits": 0})
            results["rep3_3pc_live"]["delta_gotoh_znf717_banded"][f"{mname}_n{n}"] = p
            print(f"[DG ZNF717 REP3]   {mname:14s} n={n:5d}: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.4f} MB | rounds={p['rounds']}", flush=True)

    # 6c. Delta-Gotoh Semi-Global Rep3 (m=150 x n=1000 minimap2/2 & BWAMEM)
    for mname in ["DNA_minimap2_2", "DNA_BWAMEM"]:
        mkey = MAT_ARGS[mname][0]
        prog_id = f"dg_semiglobal-{mkey}-150-1000"
        out = run_parties(prog_id, "DGSG_150_1000", port, "rep3"); port += 10
        p = parse_mp_log(out)
        exp = dsg150["gotoh_semiglobal_scores"][mname]
        assert p["score"] == exp, f"REP3 DG SG {mname}: got {p['score']} != {exp}"
        p.update({"expected_score": exp, "read_len": 150, "locus_len": 1000, "leakage_bits": 0})
        results["rep3_3pc_live"]["delta_gotoh_semiglobal"][f"{mname}_m150_n1000"] = p
        print(f"[DG SG REP3]       {mname:14s} 150x1000: SCORE={p['score']:4d} EXACT | time={p['wall_time_s']:.4f}s | Global={p['global_data_mb']:7.4f} MB | rounds={p['rounds']}", flush=True)

    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nALL LIVE WSL2 MP-SPDZ BENCHMARKS PASSED -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
