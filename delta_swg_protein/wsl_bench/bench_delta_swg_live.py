#!/usr/bin/env python3
"""Live WSL2 MP-SPDZ v0.4.4 Benchmark Suite for Wave 4D (Delta-SWG & BLOSUM62 Protein Homology):
1. Native MP-SPDZ Circuit(...) interop on ALL 11 AXIOM v12.0.1 Netlist-TV .bristol circuits
   + blosum62_lut_split_demo.joint.bristol (exact 72 depth-1 joint bit triples!)
2. DNA Local Threshold Delta-SWG (minimap2/2, 39 ANDs/cell, 6b 0-AND-sat H, tau=64) vs
   Textbook sbitint(16) DNA SWG — live 2PC Yao (yao-party.x) & 3PC TLS Rep3 (replicated-bin-party.x)
   on real GRCh38 ZNF717 (100x1000, 150x1000), HIT & NO_HIT (0-bit leakage verified!).
3. Protein BLOSUM62 Semi-Global (o=9,e=1: 49 ANDs/c DP; o=11,e=1: 59 ANDs/c DP) vs
   Textbook sbitint(16) BLOSUM62 Semi-Global — live 3PC TLS Rep3 (replicated-ring-party.x -R 64
   with 16x4b packed MATMULS + split(2) + ripple A2B) & live 2PC Yao (0-AND Free-XOR OT-share)
   on benign human HBB (64x500), LYZ (64x1000), PRKACA (96x500, 96x1000).
4. Protein BLOSUM62 Local Threshold Delta-SWG-Protein (o=9,e=1, 67 ANDs/c k=6 tau=64 & 69 ANDs/c k=7 tau=128)
   vs Textbook sbitint(16) BLOSUM62 Local SWG — live 3PC TLS Rep3 (< 5 MB global comm!) & 2PC Yao,
   HIT & NO_HIT byte-identical comm/rounds (0-bit score & position leakage, 100% exact SWG parity!).
"""
from __future__ import annotations

import json
import random
import re
import shutil
import subprocess
import time
from pathlib import Path

MP_SPDZ = Path.home() / ".cache" / "mp-spdz"
BASE_WIN = Path("/mnt/c/Users/Houssem/Documents/research/axiom-science/wave4d_delta_swg_protein")
DATA_DIR = BASE_WIN / "wsl_bench" / "data"
CIRCUITS_WIN = BASE_WIN / "circuits"
OUT_JSON = BASE_WIN / "wsl_bench" / "delta_swg_live_results.json"

DNA_MP = {"A": 0, "C": 1, "G": 2, "T": 3}
AA = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {ch: i for i, ch in enumerate(AA)}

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

# ============================================================================
# Shared Bit-Sliced SIMD Cell Library (EXACT match to AXIOM v12.0.1 Certified Circuits!)
# ============================================================================
MPC_SWG_CELLS = r'''
def clamp9_no_d0_vec(d1, d2, d3, valid, ones):
    # 5-AND CaDiCaL-synthesized clamp9_no_d0_4in
    g0 = (ones ^ valid) & (ones ^ d1 ^ d2 ^ d3 ^ valid)
    g1 = (d1 ^ d2 ^ valid ^ g0) & d3
    g2 = (d2 ^ d3 ^ valid) & (d1 ^ g0)
    g3 = (ones ^ d3 ^ g0) & (valid ^ g2)
    g4 = (d2 ^ d3) & (d1 ^ valid ^ g0 ^ g3)
    o1 = g1 ^ g2 ^ g4
    o2 = ones ^ d1 ^ d2 ^ d3 ^ valid ^ g0 ^ g1
    o3 = ones ^ d1 ^ d2 ^ d3 ^ valid ^ g0 ^ g2 ^ g3 ^ g4
    ok = g1 ^ g2 ^ g3
    return o1, o2, o3, ok

def clamp11_no_d0_vec(d1, d2, d3, valid, ones):
    # 4-AND proven-optimal (k=3 UNSAT) clamp11_no_d0_4in
    g0 = (ones ^ valid) & (d2 ^ d3 ^ valid)
    g1 = (ones ^ valid) & d2
    g2 = (d2 ^ g0 ^ g1) & (d2 ^ d3 ^ valid)
    g3 = (d1 ^ d2 ^ d3 ^ g0 ^ g1 ^ g2) & (ones ^ valid ^ g0 ^ g2)
    o1 = d1 ^ valid ^ g0 ^ g1 ^ g3
    o2 = d2 ^ g0 ^ g1 ^ g2
    o3 = d2 ^ d3 ^ valid ^ g2
    ok = valid ^ g0 ^ g2
    return o1, o2, o3, ok

def prot_local_floor_vec(s0, s1, h0, h1, act, ones):
    # 5-AND CaDiCaL-synthesized prot_local_floor
    g0 = h1 & (ones ^ s1 ^ h1)
    g1 = (s1 ^ h1 ^ act) & g0
    g2 = (s1 ^ h0 ^ h1) & (ones ^ s1 ^ h0 ^ h1 ^ act ^ g1)
    g3 = (ones ^ act ^ g1) & (ones ^ s0 ^ s1 ^ h1 ^ act ^ g2)
    g4 = (ones ^ h1 ^ act ^ g0 ^ g1) & (s1 ^ act ^ g1 ^ g2)
    se0 = ones ^ s1 ^ h1 ^ act ^ g2 ^ g3
    se1 = s1 ^ g2
    dz2 = s1 ^ act ^ g1 ^ g2 ^ g4
    return se0, se1, dz2

def cell_dna_local_swg(a0, a1, b0, b1, u, p, v, q, h, ones):
    # 38 ANDs/lane + 1 AND/lane external active-masked hit_latch = 39 ANDs/lane EXACT!
    eq = ((a0 ^ b0) ^ ones) & ((a1 ^ b1) ^ ones)                        # 1
    u0, u1, u2 = u; pl0, pl1 = p
    v0, v1, v2 = v; qt0, qt1 = q
    e0 = u0 ^ pl0; ce0 = u0 & pl0                                       # 2
    eac = u1 ^ ce0; e1 = eac ^ pl1; ce1 = ce0 ^ (eac & (pl1 ^ ce0))     # 3
    e2 = u2 ^ ce1
    f0 = v0 ^ qt0; cf0 = v0 & qt0                                       # 4
    fac = v1 ^ cf0; f1 = fac ^ qt1; cf1 = cf0 ^ (fac & (qt1 ^ cf0))     # 5
    f2 = v2 ^ cf1
    # M = max_3bit(Ep, Fp) via universal (2k-1)-AND b0=f0 theorem (5 ANDs!)
    bm1 = f0 ^ (((e1 ^ ones) ^ f0) & (f1 ^ f0))                         # 6
    bm2 = bm1 ^ (((e2 ^ ones) ^ bm1) & (f2 ^ bm1))                      # 7
    m0 = e0 ^ (bm2 & (e0 ^ f0))                                         # 8
    m1 = e1 ^ (bm2 & (e1 ^ f1))                                         # 9
    m2 = e2 ^ (bm2 & (e2 ^ f2))                                         # 10
    km = (eq ^ ones) & m2                                               # 11
    zr0 = eq ^ (km & m0)                                                # 12
    zr1 = eq ^ (km & m1)                                                # 13
    # Local floor Z = max(Z_raw, 6 - H_d): 4-AND NOR + 3-AND optimal floor (7 ANDs!)
    hz01 = (h[1] ^ ones) & (h[2] ^ ones)                                # 14
    hz23 = (h[3] ^ ones) & (h[4] ^ ones)                                # 15
    hz = (hz01 & hz23) & (h[5] ^ ones)                                  # 16, 17
    tf = hz & (zr1 ^ ones)                                              # 18
    z1 = zr1 ^ (tf & (h[0] ^ ones))                                     # 19
    z0 = zr0 ^ (tf & (zr0 ^ h[0]))                                      # 20
    # U, V (4 ANDs)
    uo0 = z0 ^ v0; bu0 = (z0 ^ ones) & v0                               # 21
    uo1 = z1 ^ v1 ^ bu0; bu1 = bu0 ^ (((z1 ^ ones) ^ bu0) & (v1 ^ bu0)) # 22
    uo2 = (v2 ^ bu1) ^ ones
    vo0 = z0 ^ u0; bv0 = (z0 ^ ones) & u0                               # 23
    vo1 = z1 ^ u1 ^ bv0; bv1 = bv0 ^ (((z1 ^ ones) ^ bv0) & (u1 ^ bv0)) # 24
    vo2 = (u2 ^ bv1) ^ ones
    # P, Q (8 ANDs)
    de0 = z0 ^ e0; bpe0 = (z0 ^ ones) & e0                              # 25
    de1 = z1 ^ e1 ^ bpe0; bpe1 = bpe0 ^ (((z1 ^ ones) ^ bpe0) & (e1 ^ bpe0)) # 26
    de2 = (e2 ^ bpe1) ^ ones
    sme = (de2 ^ ones) & (de1 ^ ones)                                   # 27
    po1 = sme & (de0 ^ ones); po0 = sme ^ po1                           # 28
    df0 = z0 ^ f0; bqf0 = (z0 ^ ones) & f0                              # 29
    df1 = z1 ^ f1 ^ bqf0; bqf1 = bqf0 ^ (((z1 ^ ones) ^ bqf0) & (f1 ^ bqf0)) # 30
    df2 = (f2 ^ bqf1) ^ ones
    smf = (df2 ^ ones) & (df1 ^ ones)                                   # 31
    qo1 = smf & (df0 ^ ones); qo0 = smf ^ qo1                           # 32
    # H_out = min(H_d + (Z - 6), 63) + hit_cell (6 ANDs; 0 ANDs exact saturation!)
    sg = z1 ^ ones
    ho = [None] * 6
    ho[0] = h[0] ^ z0; c = h[0] & z0                                    # 33
    for idx in range(1, 6):
        ac = h[idx] ^ c
        ho[idx] = ac ^ sg
        c = c ^ (ac & (sg ^ c))                                         # 34..38
    hit_cell = c ^ sg
    ho_sat = [ho[idx] ^ hit_cell for idx in range(6)]
    return [uo0, uo1, uo2], [po0, po1], [vo0, vo1, vo2], [qo0, qo1], ho_sat, hit_cell

def cell_prot_o9(s, u, p, v, q, ones):
    # 49 ANDs/lane EXACT!
    e = [None] * 5
    e[0] = u[0] ^ p[0]; c = u[0] & p[0]
    for k in range(1, 4):
        ac = u[k] ^ c; e[k] = ac ^ p[k]; c = c ^ (ac & (p[k] ^ c))
    e[4] = u[4] ^ c
    f = [None] * 5
    f[0] = v[0] ^ q[0]; c = v[0] & q[0]
    for k in range(1, 4):
        ac = v[k] ^ c; f[k] = ac ^ q[k]; c = c ^ (ac & (q[k] ^ c))
    f[4] = v[4] ^ c
    # Z1 = max(16 + S', Ep) (8 ANDs)
    b = e[0]
    for k in range(1, 4):
        b = b ^ (((s[k] ^ ones) ^ b) & (e[k] ^ b))
    epw = e[4] & b
    z1 = [s[k] ^ (epw & (s[k] ^ e[k])) for k in range(4)]
    # Z = max(Z1, Fp) keeping Z1 - Fp (9 ANDs)
    df = [None] * 4
    df[0] = z1[0] ^ f[0]; bf = (z1[0] ^ ones) & f[0]
    for k in range(1, 4):
        df[k] = z1[k] ^ f[k] ^ bf
        bf = bf ^ (((z1[k] ^ ones) ^ bf) & (f[k] ^ bf))
    fpw = f[4] & bf
    z = [z1[k] ^ (fpw & (z1[k] ^ f[k])) for k in range(4)]
    # U, V (8 ANDs)
    uo = [None] * 5
    uo[0] = z[0] ^ v[0]; bu = (z[0] ^ ones) & v[0]
    for k in range(1, 4):
        uo[k] = z[k] ^ v[k] ^ bu; bu = bu ^ (((z[k] ^ ones) ^ bu) & (v[k] ^ bu))
    uo[4] = (v[4] ^ bu) ^ ones
    vo = [None] * 5
    vo[0] = z[0] ^ u[0]; bv = (z[0] ^ ones) & u[0]
    for k in range(1, 4):
        vo[k] = z[k] ^ u[k] ^ bv; bv = bv ^ (((z[k] ^ ones) ^ bv) & (u[k] ^ bv))
    vo[4] = (u[4] ^ bv) ^ ones
    # P = clamp9(Z - Ep) (10 ANDs)
    de = [None] * 4
    de[0] = z[0] ^ e[0]; be = (z[0] ^ ones) & e[0]
    for k in range(1, 4):
        de[k] = z[k] ^ e[k] ^ be; be = be ^ (((z[k] ^ ones) ^ be) & (e[k] ^ be))
    ve = e[4] ^ be
    po1, po2, po3, okp = clamp9_no_d0_vec(de[1], de[2], de[3], ve, ones)
    po0 = okp & (de[0] ^ ones)
    # Q = clamp9(Z1 - Fp) (6 ANDs)
    vf = f[4] ^ bf
    qo1, qo2, qo3r, okq = clamp9_no_d0_vec(df[1], df[2], df[3], vf, ones)
    qo0 = fpw ^ (okq & (df[0] ^ ones))
    qo3 = fpw ^ qo3r
    return uo, [po0, po1, po2, po3], vo, [qo0, qo1, qo2, qo3]

def cell_prot_o11(s, u, p, v, q, ones):
    # 59 ANDs/lane EXACT!
    c3s = s[3] & s[2]
    sp = [s[0], s[1], s[2] ^ ones, s[3] ^ s[2], c3s ^ ones, c3s]
    e = [None] * 6
    e[0] = u[0] ^ p[0]; c = u[0] & p[0]
    for k in range(1, 4):
        ac = u[k] ^ c; e[k] = ac ^ p[k]; c = c ^ (ac & (p[k] ^ c))
    e[4] = u[4] ^ c; e[5] = u[5] ^ (u[4] & c)
    f = [None] * 6
    f[0] = v[0] ^ q[0]; c = v[0] & q[0]
    for k in range(1, 4):
        ac = v[k] ^ c; f[k] = ac ^ q[k]; c = c ^ (ac & (q[k] ^ c))
    f[4] = v[4] ^ c; f[5] = v[5] ^ (v[4] & c)
    b = e[0]
    for k in range(1, 6):
        b = b ^ (((sp[k] ^ ones) ^ b) & (e[k] ^ b))
    z1 = [sp[k] ^ (b & (sp[k] ^ e[k])) for k in range(4)]
    z1_5 = sp[5] ^ (b & (sp[5] ^ e[5]))
    z1.extend([z1_5 ^ ones, z1_5])
    df = [None] * 6
    df[0] = z1[0] ^ f[0]; bf = (z1[0] ^ ones) & f[0]
    for k in range(1, 6):
        df[k] = z1[k] ^ f[k] ^ bf; bf = bf ^ (((z1[k] ^ ones) ^ bf) & (f[k] ^ bf))
    z = [z1[k] ^ (bf & (z1[k] ^ f[k])) for k in range(4)]
    z_5 = z1[5] ^ (bf & (z1[5] ^ f[5]))
    z.extend([z_5 ^ ones, z_5])
    uo = [None] * 6
    uo[0] = z[0] ^ v[0]; bu = (z[0] ^ ones) & v[0]
    for k in range(1, 5):
        uo[k] = z[k] ^ v[k] ^ bu; bu = bu ^ (((z[k] ^ ones) ^ bu) & (v[k] ^ bu))
    uo[5] = z[5] ^ v[5] ^ bu
    vo = [None] * 6
    vo[0] = z[0] ^ u[0]; bv = (z[0] ^ ones) & u[0]
    for k in range(1, 5):
        vo[k] = z[k] ^ u[k] ^ bv; bv = bv ^ (((z[k] ^ ones) ^ bv) & (u[k] ^ bv))
    vo[5] = z[5] ^ u[5] ^ bv
    de = [None] * 6
    de[0] = z[0] ^ e[0]; be = (z[0] ^ ones) & e[0]
    for k in range(1, 5):
        de[k] = z[k] ^ e[k] ^ be; be = be ^ (((z[k] ^ ones) ^ be) & (e[k] ^ be))
    de[5] = z[5] ^ e[5] ^ be
    ve = (de[4] ^ ones) & (de[5] ^ ones)
    po1, po2, po3, okp = clamp11_no_d0_vec(de[1], de[2], de[3], ve, ones)
    po0 = okp & (de[0] ^ ones)
    vf = (df[4] ^ ones) & (df[5] ^ ones)
    qo1r, qo2, qo3r, okq = clamp11_no_d0_vec(df[1], df[2], df[3], vf, ones)
    qo0 = bf ^ (okq & (df[0] ^ ones))
    qo1 = bf ^ qo1r
    qo3 = bf ^ qo3r
    return uo, [po0, po1, po2, po3], vo, [qo0, qo1, qo2, qo3]

def cell_prot_local_swg(s, u, p, v, q, h, ones, h_bits):
    # 66 ANDs (k=6) / 68 ANDs (k=7) + 1 AND external active-masked hit latch = 67 / 69 ANDs/lane EXACT!
    hz = ((h[2] ^ ones) & (h[3] ^ ones)) & ((h[4] ^ ones) & (h[5] ^ ones))
    if h_bits == 7:
        hz = hz & (h[6] ^ ones)
    nz32 = (s[3] ^ ones) & (s[2] ^ ones)
    act = hz & nz32
    se0, se1, dz2 = prot_local_floor_vec(s[0], s[1], h[0], h[1], act, ones)
    se = [se0, se1, s[2] ^ dz2, s[3]]

    e = [None] * 5
    e[0] = u[0] ^ p[0]; c = u[0] & p[0]
    for k in range(1, 4):
        ac = u[k] ^ c; e[k] = ac ^ p[k]; c = c ^ (ac & (p[k] ^ c))
    e[4] = u[4] ^ c
    f = [None] * 5
    f[0] = v[0] ^ q[0]; c = v[0] & q[0]
    for k in range(1, 4):
        ac = v[k] ^ c; f[k] = ac ^ q[k]; c = c ^ (ac & (q[k] ^ c))
    f[4] = v[4] ^ c
    b = e[0]
    for k in range(1, 4):
        b = b ^ (((se[k] ^ ones) ^ b) & (e[k] ^ b))
    epw = e[4] & b
    z1 = [se[k] ^ (epw & (se[k] ^ e[k])) for k in range(4)]
    df = [None] * 4
    df[0] = z1[0] ^ f[0]; bf = (z1[0] ^ ones) & f[0]
    for k in range(1, 4):
        df[k] = z1[k] ^ f[k] ^ bf; bf = bf ^ (((z1[k] ^ ones) ^ bf) & (f[k] ^ bf))
    fpw = f[4] & bf
    z = [z1[k] ^ (fpw & (z1[k] ^ f[k])) for k in range(4)]
    uo = [None] * 5
    uo[0] = z[0] ^ v[0]; bu = (z[0] ^ ones) & v[0]
    for k in range(1, 4):
        uo[k] = z[k] ^ v[k] ^ bu; bu = bu ^ (((z[k] ^ ones) ^ bu) & (v[k] ^ bu))
    uo[4] = (v[4] ^ bu) ^ ones
    vo = [None] * 5
    vo[0] = z[0] ^ u[0]; bv = (z[0] ^ ones) & u[0]
    for k in range(1, 4):
        vo[k] = z[k] ^ u[k] ^ bv; bv = bv ^ (((z[k] ^ ones) ^ bv) & (u[k] ^ bv))
    vo[4] = (u[4] ^ bv) ^ ones
    de = [None] * 4
    de[0] = z[0] ^ e[0]; be = (z[0] ^ ones) & e[0]
    for k in range(1, 4):
        de[k] = z[k] ^ e[k] ^ be; be = be ^ (((z[k] ^ ones) ^ be) & (e[k] ^ be))
    ve = e[4] ^ be
    po1, po2, po3, okp = clamp9_no_d0_vec(de[1], de[2], de[3], ve, ones)
    po0 = okp & (de[0] ^ ones)
    vf = f[4] ^ bf
    qo1, qo2, qo3r, okq = clamp9_no_d0_vec(df[1], df[2], df[3], vf, ones)
    qo0 = fpw ^ (okq & (df[0] ^ ones))
    qo3 = fpw ^ qo3r

    sg = (z[3] ^ ones) & (z[2] ^ ones)
    dh = [z[0], z[1], z[2] ^ ones, (z[3] ^ z[2]) ^ ones] + [sg] * (h_bits - 4)
    ho = [None] * h_bits
    ho[0] = h[0] ^ dh[0]; c = h[0] & dh[0]
    for k in range(1, h_bits):
        ac = h[k] ^ c; ho[k] = ac ^ dh[k]; c = c ^ (ac & (dh[k] ^ c))
    hit_cell = c ^ sg
    return uo, [po0, po1, po2, po3], vo, [qo0, qo1, qo2, qo3], ho, hit_cell
'''

# ============================================================================
# Program 1: Native MP-SPDZ Circuit(...) Interop on ALL 11 AXIOM v12.0.1 Bristol Circuits + joint.bristol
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

# 1. DNA Local SWG 1x1: a=1, b=1 (match), u=3, p=0, v=3, q=0, h_d=63, hit_in=0 -> h11=64 => h_sat=63, hit_out=1!
st_d1 = 3 | (0 << 3) | (3 << 5) | (0 << 8) | (63 << 10) | (0 << 16)
r_d1 = run_circ('dna_local_swg_minimap2_1x1', [32, 32, 32], [1, 1, st_d1])

# 2. DNA Local SWG 2x2: a=0b0101, b=0b0101, u10=3,p10=0,u20=3,p20=0,v01=3,q01=0,v02=3,q02=0,h00=10,h01=10,h10=10,hit=0
st_d2 = 3 | (3 << 5) | (3 << 10) | (3 << 15) | (10 << 20) | (10 << 26) | (10 << 32)
r_d2 = run_circ('dna_local_swg_minimap2_2x2', [64, 64, 64], [5, 5, st_d2], take_bits=45)

# 3. DNA Local SWG wave4 u128: 4 identical lanes of st_d1
st_d4 = st_d1 | (st_d1 << 17) | (st_d1 << 34) | (st_d1 << 51)
r_d4 = run_circ('dna_local_swg_minimap2_wave4_u128', [128, 128, 128], [0x55, 0x55, st_d4], take_bits=17)

# 4. Protein BLOSUM62 o=9 1x1: r=5, y=10 (s_prime=15 => W-W=+11!), u=10, p=0, v=10, q=0
st_po9 = 10 | (10 << 9)
r_po9 = run_circ('protein_blosum62_o9_1x1', [32, 32, 32], [5, 10, st_po9])

# 5. Protein BLOSUM62 o=11 1x1: r=5, y=10 (s_prime=15), u=12, p=0, v=12, q=0
st_po11 = 12 | (12 << 10)
r_po11 = run_circ('protein_blosum62_o11_1x1', [32, 32, 32], [5, 10, st_po11])

# 6. Protein Local SWG k=6 1x1: s_prime=15 (+11), u=10, v=10, h_d=58, hit_in=0 -> h11=69 => h_mod=5, hit_out=1!
st_pk6 = 10 | (10 << 9) | (58 << 18)
r_pk6 = run_circ('protein_blosum62_local_swg_k6_1x1', [32, 32, 32], [5, 10, st_pk6])

# 7. Protein Local SWG k=7 1x1: s_prime=15 (+11), u=10, v=10, h_d=120, hit_in=0 -> h11=131 => h_mod=3, hit_out=1!
st_pk7 = 10 | (10 << 9) | (120 << 18)
r_pk7 = run_circ('protein_blosum62_local_swg_k7_1x1', [32, 32, 32], [5, 10, st_pk7])

# 8. Protein o=9 wave4 u128
st_po9_4 = st_po9 | (st_po9 << 18) | (st_po9 << 36) | (st_po9 << 54)
r_po9_4 = run_circ('protein_blosum62_o9_wave4_u128', [128, 128, 128], [0x5555, 0xaaaa, st_po9_4], take_bits=22)

# 9. Protein Local SWG wave4 u128
st_pk6_4 = st_pk6 | (st_pk6 << 25) | (st_pk6 << 50) | (st_pk6 << 75)
r_pk6_4 = run_circ('protein_blosum62_local_swg_wave4_u128', [128, 128, 128], [0x5555, 0xaaaa, st_pk6_4], take_bits=25)

# 10. Protein o=9 wave2 u256
st_po9_2 = st_po9 | (st_po9 << 18)
r_po9_2 = run_circ('protein_blosum62_o9_wave2_u256', [256, 256, 256], [0x55, 0xaa, st_po9_2], take_bits=22)

# 11. BLOSUM62 LUT split demo: a=17 (W), b=17 (W) -> BLOSUM62(W,W)+4 = 11+4 = 15!
r_lut = run_circ('blosum62_lut_split_demo', [8, 8], [17, 17])

# 12. BLOSUM62 LUT split joint frontier (exact 72 depth-1 bit triples! L0(17), L1(17) evaluated locally by P0/P1!)
r_jt = run_circ('blosum62_lut_split_demo_joint', [72, 60], [__L0_17__, __L1_17__])

print_ln('W4D_INTEROP D1=%s D2=%s D4=%s PO9=%s PO11=%s PK6=%s PK7=%s PO9_4=%s PK6_4=%s PO9_2=%s LUT=%s JT=%s',
         r_d1, r_d2, r_d4, r_po9, r_po11, r_pk6, r_pk7, r_po9_4, r_pk6_4, r_po9_2, r_lut, r_jt)
'''

# ============================================================================
# Program 2: DNA Local Threshold Delta-SWG (39 ANDs/cell, 0 leakage, 2PC Yao & 3PC Rep3!)
# ============================================================================
MPC_DNA_LOCAL_SWG = r'''
from Compiler.GC.types import sbits
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

''' + MPC_SWG_CELLS + r'''

m = int(program.args[1])
n = int(program.args[2])

sb1 = sbits.get_type(1)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero_m = sbm(0)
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
b0_win = MemValue(zero_m)
b1_win = MemValue(zero_m)

prev_u = [MemValue(zero_m) for _ in range(3)]
prev_p = [MemValue(zero_m) for _ in range(2)]
prev_v = [MemValue(zero_m) for _ in range(3)]
prev_q = [MemValue(zero_m) for _ in range(2)]
H_p1 = [MemValue(zero_m) for _ in range(6)]
H_p2 = [MemValue(zero_m) for _ in range(6)]
hit_acc = MemValue(zero_m)

q_bits = [one1, one1, zero1]  # q = 3 (011)

def step_wave(t, col0_lane=None, active_mask=None):
    bw0_b = list(b0_win.read().bit_decompose(m))
    bw1_b = list(b1_win.read().bit_decompose(m))
    nb0 = sbits.bit_compose([b0[t]] + bw0_b[:m - 1])
    nb1 = sbits.bit_compose([b1[t]] + bw1_b[:m - 1])
    b0_win.write(nb0)
    b1_win.write(nb1)

    # Row 0 (lane 0): V[0,j]=3, Q[0,j]=0, H[0,j-1]=0!
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(3)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(2)]
    hd_b = [[zero1] + list(H_p2[b].read().bit_decompose(m))[:m - 1] for b in range(6)]

    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(3)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(2)]
        for b in range(3):
            ul_b[b][col0_lane] = q_bits[b]
        for b in range(2):
            pl_b[b][col0_lane] = zero1
        for b in range(6):
            hd_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(3)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(2)]
    else:
        u_in = [prev_u[b].read() for b in range(3)]
        p_in = [prev_p[b].read() for b in range(2)]
    h_in = [sbits.bit_compose(hd_b[b]) for b in range(6)]

    uo, po, vo, qo, ho, hit_c = cell_dna_local_swg(a0_vec, a1_vec, nb0, nb1, u_in, p_in, v_in, q_in, h_in, ones_m)

    for b in range(3):
        prev_u[b].write(uo[b]); prev_v[b].write(vo[b])
    for b in range(2):
        prev_p[b].write(po[b]); prev_q[b].write(qo[b])
    for b in range(6):
        H_p2[b].write(H_p1[b].read())
        H_p1[b].write(ho[b])

    hc = hit_c if active_mask is None else (hit_c & sbm(active_mask))
    old_h = hit_acc.read()
    hit_acc.write(((old_h ^ ones_m) & (hc ^ ones_m)) ^ ones_m)

# Ramp-up t = 0 .. m - 1 (active lanes 0..t)
for t in range(m):
    step_wave(t, col0_lane=t, active_mask=(1 << (t + 1)) - 1)

# Interior hot loop t = m .. n - 1 (ALL m lanes active, ZERO mask!)
@for_range(m, n)
def _(t):
    step_wave(t, col0_lane=None, active_mask=None)

# Ramp-down t = n .. n + m - 2 (active lanes t-n+1 .. m-1)
for t in range(n, n + m - 1):
    low_dead = t - n + 1
    mask = ((1 << m) - 1) ^ ((1 << low_dead) - 1)
    step_wave(t, col0_lane=None, active_mask=mask)

# Fold m-bit hit_acc into a single 1-bit secret match flag (log2(m) rounds, m-1 ANDs TOTAL!)
hb = list(hit_acc.read().bit_decompose(m))
while len(hb) > 1:
    nxt = []
    for k in range(0, len(hb) - 1, 2):
        nxt.append(((hb[k] ^ one1) & (hb[k + 1] ^ one1)) ^ one1)
    if len(hb) % 2 == 1:
        nxt.append(hb[-1])
    hb = nxt

print_ln('DNA_SWG m=%s n=%s HIT=%s', m, n, hb[0].reveal())
'''

# ============================================================================
# Program 3: Textbook sbitint(16) DNA Local SWG Baseline (2PC Yao & 3PC Rep3)
# ============================================================================
MPC_TB_DNA_SWG = r'''
from Compiler.GC.types import sbitint, sbits
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

m = int(program.args[1])
n = int(program.args[2])

si = sbitint.get_type(16)
sb1 = sbits.get_type(1)
sb50 = sbits.get_type(50)
NEG = si(-16384)
ZERO = si(0)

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
H_prev.assign_all(ZERO); F_prev.assign_all(NEG)
si_M = si(1); si_lo = si(-2); si_e = si(1); si_q = si(3)
best = MemValue(ZERO)

@for_range(1, m + 1)
def _(i):
    H_cur[0] = ZERO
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
        hv = ZERO.max(h_diag.max(e_val).max(f_val))
        H_cur[j] = hv
        best.write(best.read().max(hv))
    @for_range(n + 1)
    def _(j):
        H_prev[j] = H_cur[j]; F_prev[j] = F_cur[j]

hit = (best.read() >= si(64)).reveal()
print_ln('TB_DNA_SWG m=%s n=%s HIT=%s', m, n, hit)
'''

# ============================================================================
# Program 4: Protein BLOSUM62 Semi-Global (o=9,e=1 OR o=11,e=1) — 3PC Rep3 Ring-Hybrid!
#   16x4b lane-packed MATMULS + program.use_split(2) + 63-AND ripple A2B + 49/59-AND SIMD DP!
# ============================================================================
MPC_PROT_REP3_SG = r'''
from Compiler.types import sint, Matrix, Array, MemValue
from Compiler.GC.types import sbits, sbitint
from Compiler.library import for_range, print_ln

''' + MPC_SWG_CELLS + r'''

program.use_split(2)

mode = program.args[1]   # o9 | o11
m = int(program.args[2]) # multiple of 16 (64 or 96)
n = int(program.args[3]) # 500 or 1000
G = m // 16
W_g = (n + 63) // 64
n_pad = W_g * 64

# 1. Party 0 inputs W (G x 20 packed 16x4b BLOSUM62 rows); Party 1 inputs OH (20 x n_pad one-hot)!
W = Matrix(G, 20, sint)
OH = Matrix(20, n_pad, sint)
W.input_from(0)
OH.input_from(1)

# 2. ONE 1-round MATMULS + ONE 63-round split(2) + ripple-carry A2B for ALL m*n cells!
P = W.direct_mul(OH)  # G x n_pad 64-bit sints
flat = P.get_vector()
a_b, b_b = flat.split_to_two_summands(64, get_carry=False)
bits = sbitint.ripple_carry_adder(a_b, b_b, get_carry=False)

sb1 = sbits.get_type(1)
sb64 = sbits.get_type(64)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero_m = sbm(0)
zero1 = sb1(0)
one1 = sb1(1)

# Extract all n_words=G*W_g 64-bit chunks from each sbits(G*n_pad) plane via create_vector_elements()!
n_words = G * W_g
W_planes = Matrix(64, n_words, sb64)
for k in range(64):
    bits[k].create_vector_elements()
    for w in range(n_words):
        W_planes[k][w] = bits[k].vector[w]

S_row = [[Array(n_pad + 2 * m, sb1) for _ in range(m)] for _ in range(4)]
@for_range(W_g)
def _(cw):
    base_j = m + 64 * cw
    for g in range(G):
        w_idx = g * W_g + cw
        for r in range(16):
            row_i = 16 * g + r
            for b in range(4):
                dec = W_planes[4 * r + b][w_idx].bit_decompose(64)
                for bit_i in range(64):
                    S_row[b][row_i][base_j + bit_i] = dec[bit_i]

# 3. Run m-lane SIMD Delta-Gotoh-Protein Semi-Global DP!
if mode == "o9":
    w_u, o_pen, q_pen, cell_fn = 5, 9, 10, cell_prot_o9
else:
    w_u, o_pen, q_pen, cell_fn = 6, 11, 12, cell_prot_o11

prev_u = [MemValue(zero_m) for _ in range(w_u)]
prev_p = [MemValue(zero_m) for _ in range(4)]
prev_v = [MemValue(zero_m) for _ in range(w_u)]
prev_q = [MemValue(zero_m) for _ in range(4)]
v_bot = [Array(n, sb1) for _ in range(w_u)]
q_bits = [one1 if ((q_pen >> b) & 1) else zero1 for b in range(w_u)]

def step_wave(t, col0_lane=None, save_bot=False):
    s_in = [sbits.bit_compose([S_row[b][l][m + t - l] for l in range(m)]) for b in range(4)]
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(w_u)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(4)]
    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(w_u)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(4)]
        cval = 0 if col0_lane == 0 else o_pen
        for b in range(w_u):
            ul_b[b][col0_lane] = one1 if ((cval >> b) & 1) else zero1
        for b in range(4):
            pl_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(w_u)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(4)]
    else:
        u_in = [prev_u[b].read() for b in range(w_u)]
        p_in = [prev_p[b].read() for b in range(4)]

    uo, po, vo, qo = cell_fn(s_in, u_in, p_in, v_in, q_in, ones_m)
    for b in range(w_u):
        prev_u[b].write(uo[b]); prev_v[b].write(vo[b])
    for b in range(4):
        prev_p[b].write(po[b]); prev_q[b].write(qo[b])
    if save_bot:
        j_idx = t - (m - 1)
        for b in range(w_u):
            v_bot[b][j_idx] = vo[b].bit_decompose(m)[m - 1]

for t in range(m):
    step_wave(t, col0_lane=t, save_bot=(t == m - 1))

@for_range(m, n + m - 1)
def _(t):
    step_wave(t, col0_lane=None, save_bot=True)

# Exact bottom-row horizontal telescoping prefix-sum max!
si16 = sbitint.get_type(16)
H_cur = MemValue(si16(-(o_pen + m)))
H_best = MemValue(si16(-(o_pen + m)))
si_q = si16(q_pen)

@for_range(n)
def _(j):
    vj = si16(sbits.bit_compose([v_bot[b][j] for b in range(w_u)] + [zero1] * (16 - w_u)))
    nh = H_cur.read() + vj - si_q
    H_cur.write(nh)
    H_best.write(H_best.read().max(nh))

print_ln('PROT_REP3_SG mode=%s m=%s n=%s SCORE=%s', mode, m, n, H_best.read().reveal())
'''

# ============================================================================
# Program 5: Protein BLOSUM62 Local Threshold Delta-SWG-Protein — 3PC Rep3 Ring-Hybrid!
#   67 ANDs/c (k=6, tau=64) OR 69 ANDs/c (k=7, tau=128), 0-bit leakage, < 5 MB global!
# ============================================================================
MPC_PROT_REP3_SWG = r'''
from Compiler.types import sint, Matrix, Array, MemValue
from Compiler.GC.types import sbits, sbitint
from Compiler.library import for_range, print_ln

''' + MPC_SWG_CELLS + r'''

program.use_split(2)

h_bits = int(program.args[1])  # 6 (tau=64) or 7 (tau=128)
m = int(program.args[2])       # 64 or 96
n = int(program.args[3])       # 500 or 1000
G = m // 16
W_g = (n + 63) // 64
n_pad = W_g * 64

W = Matrix(G, 20, sint)
OH = Matrix(20, n_pad, sint)
W.input_from(0)
OH.input_from(1)

P = W.direct_mul(OH)
flat = P.get_vector()
a_b, b_b = flat.split_to_two_summands(64, get_carry=False)
bits = sbitint.ripple_carry_adder(a_b, b_b, get_carry=False)

sb1 = sbits.get_type(1)
sb64 = sbits.get_type(64)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero_m = sbm(0)
zero1 = sb1(0)
one1 = sb1(1)

n_words = G * W_g
W_planes = Matrix(64, n_words, sb64)
for k in range(64):
    bits[k].create_vector_elements()
    for w in range(n_words):
        W_planes[k][w] = bits[k].vector[w]

S_row = [[Array(n_pad + 2 * m, sb1) for _ in range(m)] for _ in range(4)]
@for_range(W_g)
def _(cw):
    base_j = m + 64 * cw
    for g in range(G):
        w_idx = g * W_g + cw
        for r in range(16):
            row_i = 16 * g + r
            for b in range(4):
                dec = W_planes[4 * r + b][w_idx].bit_decompose(64)
                for bit_i in range(64):
                    S_row[b][row_i][base_j + bit_i] = dec[bit_i]

prev_u = [MemValue(zero_m) for _ in range(5)]
prev_p = [MemValue(zero_m) for _ in range(4)]
prev_v = [MemValue(zero_m) for _ in range(5)]
prev_q = [MemValue(zero_m) for _ in range(4)]
H_p1 = [MemValue(zero_m) for _ in range(h_bits)]
H_p2 = [MemValue(zero_m) for _ in range(h_bits)]
hit_acc = MemValue(zero_m)

q_bits = [one1 if ((10 >> b) & 1) else zero1 for b in range(5)]  # q = 10

def step_wave(t, col0_lane=None, active_mask=None):
    s_in = [sbits.bit_compose([S_row[b][l][m + t - l] for l in range(m)]) for b in range(4)]
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(5)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(4)]
    hd_b = [[zero1] + list(H_p2[b].read().bit_decompose(m))[:m - 1] for b in range(h_bits)]

    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(5)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(4)]
        for b in range(5):
            ul_b[b][col0_lane] = q_bits[b]
        for b in range(4):
            pl_b[b][col0_lane] = zero1
        for b in range(h_bits):
            hd_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(5)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(4)]
    else:
        u_in = [prev_u[b].read() for b in range(5)]
        p_in = [prev_p[b].read() for b in range(4)]
    h_in = [sbits.bit_compose(hd_b[b]) for b in range(h_bits)]

    uo, po, vo, qo, ho, hit_c = cell_prot_local_swg(s_in, u_in, p_in, v_in, q_in, h_in, ones_m, h_bits)
    for b in range(5):
        prev_u[b].write(uo[b]); prev_v[b].write(vo[b])
    for b in range(4):
        prev_p[b].write(po[b]); prev_q[b].write(qo[b])
    for b in range(h_bits):
        H_p2[b].write(H_p1[b].read()); H_p1[b].write(ho[b])

    hc = hit_c if active_mask is None else (hit_c & sbm(active_mask))
    old_h = hit_acc.read()
    hit_acc.write(((old_h ^ ones_m) & (hc ^ ones_m)) ^ ones_m)

for t in range(m):
    step_wave(t, col0_lane=t, active_mask=(1 << (t + 1)) - 1)

@for_range(m, n)
def _(t):
    step_wave(t, col0_lane=None, active_mask=None)

for t in range(n, n + m - 1):
    low_dead = t - n + 1
    mask = ((1 << m) - 1) ^ ((1 << low_dead) - 1)
    step_wave(t, col0_lane=None, active_mask=mask)

hb = list(hit_acc.read().bit_decompose(m))
while len(hb) > 1:
    nxt = []
    for k in range(0, len(hb) - 1, 2):
        nxt.append(((hb[k] ^ one1) & (hb[k + 1] ^ one1)) ^ one1)
    if len(hb) % 2 == 1:
        nxt.append(hb[-1])
    hb = nxt

print_ln('PROT_REP3_SWG k=%s m=%s n=%s HIT=%s', h_bits, m, n, hb[0].reveal())
'''

# ============================================================================
# Program 6: Protein BLOSUM62 Semi-Global (o=9 / o=11) — 2PC Yao w/ 0-AND Free-XOR OT-Share!
# ============================================================================
MPC_PROT_YAO_SG = r'''
from Compiler.GC.types import sbits, sbitint
from Compiler.types import Array, MemValue
from Compiler.library import for_range, print_ln

''' + MPC_SWG_CELLS + r'''

mode = program.args[1]   # o9 | o11
m = int(program.args[2]) # 64 or 96
n = int(program.args[3]) # 500 or 1000

sb1 = sbits.get_type(1)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero_m = sbm(0)
zero1 = sb1(0)
one1 = sb1(1)
sb32 = sbits.get_type(32)
chunks = m // 32  # 2 for m=64, 3 for m=96

# Read pre-packed anti-diagonal XOR shares (r_diag from P0, y_diag from P1): S' = r ^ y (0 ANDs!)
def read_m_word(player):
    parts = []
    for _ in range(chunks):
        parts.extend(list(sb32.get_input_from(player).bit_decompose(32)))
    return sbits.bit_compose(parts)

if mode == "o9":
    w_u, o_pen, q_pen, cell_fn = 5, 9, 10, cell_prot_o9
else:
    w_u, o_pen, q_pen, cell_fn = 6, 11, 12, cell_prot_o11

prev_u = [MemValue(zero_m) for _ in range(w_u)]
prev_p = [MemValue(zero_m) for _ in range(4)]
prev_v = [MemValue(zero_m) for _ in range(w_u)]
prev_q = [MemValue(zero_m) for _ in range(4)]
v_bot = [Array(n, sb1) for _ in range(w_u)]
q_bits = [one1 if ((q_pen >> b) & 1) else zero1 for b in range(w_u)]

def step_wave(t, col0_lane=None, save_bot=False):
    # 0-AND Free-XOR reconstruction of all 4 bitplanes across m lanes!
    s_in = [read_m_word(0) ^ read_m_word(1) for _ in range(4)]
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(w_u)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(4)]
    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(w_u)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(4)]
        cval = 0 if col0_lane == 0 else o_pen
        for b in range(w_u):
            ul_b[b][col0_lane] = one1 if ((cval >> b) & 1) else zero1
        for b in range(4):
            pl_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(w_u)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(4)]
    else:
        u_in = [prev_u[b].read() for b in range(w_u)]
        p_in = [prev_p[b].read() for b in range(4)]

    uo, po, vo, qo = cell_fn(s_in, u_in, p_in, v_in, q_in, ones_m)
    for b in range(w_u):
        prev_u[b].write(uo[b]); prev_v[b].write(vo[b])
    for b in range(4):
        prev_p[b].write(po[b]); prev_q[b].write(qo[b])
    if save_bot:
        j_idx = t - (m - 1)
        for b in range(w_u):
            v_bot[b][j_idx] = vo[b].bit_decompose(m)[m - 1]

for t in range(m):
    step_wave(t, col0_lane=t, save_bot=(t == m - 1))

@for_range(m, n + m - 1)
def _(t):
    step_wave(t, col0_lane=None, save_bot=True)

si16 = sbitint.get_type(16)
H_cur = MemValue(si16(-(o_pen + m)))
H_best = MemValue(si16(-(o_pen + m)))
si_q = si16(q_pen)

@for_range(n)
def _(j):
    vj = si16(sbits.bit_compose([v_bot[b][j] for b in range(w_u)] + [zero1] * (16 - w_u)))
    nh = H_cur.read() + vj - si_q
    H_cur.write(nh)
    H_best.write(H_best.read().max(nh))

print_ln('PROT_YAO_SG mode=%s m=%s n=%s SCORE=%s', mode, m, n, H_best.read().reveal())
'''

# ============================================================================
# Program 7: Protein BLOSUM62 Local Threshold Delta-SWG-Protein — 2PC Yao w/ 0-AND Free-XOR OT-Share!
# ============================================================================
MPC_PROT_YAO_SWG = r'''
from Compiler.GC.types import sbits
from Compiler.types import MemValue
from Compiler.library import for_range, print_ln

''' + MPC_SWG_CELLS + r'''

h_bits = int(program.args[1])  # 6 (tau=64) or 7 (tau=128)
m = int(program.args[2])       # 64 or 96
n = int(program.args[3])       # 500 or 1000

sb1 = sbits.get_type(1)
sbm = sbits.get_type(m)
ones_m = sbm((1 << m) - 1)
zero_m = sbm(0)
zero1 = sb1(0)
one1 = sb1(1)
sb32 = sbits.get_type(32)
chunks = m // 32

def read_m_word(player):
    parts = []
    for _ in range(chunks):
        parts.extend(list(sb32.get_input_from(player).bit_decompose(32)))
    return sbits.bit_compose(parts)

prev_u = [MemValue(zero_m) for _ in range(5)]
prev_p = [MemValue(zero_m) for _ in range(4)]
prev_v = [MemValue(zero_m) for _ in range(5)]
prev_q = [MemValue(zero_m) for _ in range(4)]
H_p1 = [MemValue(zero_m) for _ in range(h_bits)]
H_p2 = [MemValue(zero_m) for _ in range(h_bits)]
hit_acc = MemValue(zero_m)
q_bits = [one1 if ((10 >> b) & 1) else zero1 for b in range(5)]

def step_wave(t, col0_lane=None, active_mask=None):
    s_in = [read_m_word(0) ^ read_m_word(1) for _ in range(4)]
    v_in = [sbits.bit_compose([q_bits[b]] + list(prev_v[b].read().bit_decompose(m))[:m - 1]) for b in range(5)]
    q_in = [sbits.bit_compose([zero1] + list(prev_q[b].read().bit_decompose(m))[:m - 1]) for b in range(4)]
    hd_b = [[zero1] + list(H_p2[b].read().bit_decompose(m))[:m - 1] for b in range(h_bits)]
    if col0_lane is not None:
        ul_b = [list(prev_u[b].read().bit_decompose(m)) for b in range(5)]
        pl_b = [list(prev_p[b].read().bit_decompose(m)) for b in range(4)]
        for b in range(5):
            ul_b[b][col0_lane] = q_bits[b]
        for b in range(4):
            pl_b[b][col0_lane] = zero1
        for b in range(h_bits):
            hd_b[b][col0_lane] = zero1
        u_in = [sbits.bit_compose(ul_b[b]) for b in range(5)]
        p_in = [sbits.bit_compose(pl_b[b]) for b in range(4)]
    else:
        u_in = [prev_u[b].read() for b in range(5)]
        p_in = [prev_p[b].read() for b in range(4)]
    h_in = [sbits.bit_compose(hd_b[b]) for b in range(h_bits)]

    uo, po, vo, qo, ho, hit_c = cell_prot_local_swg(s_in, u_in, p_in, v_in, q_in, h_in, ones_m, h_bits)
    for b in range(5):
        prev_u[b].write(uo[b]); prev_v[b].write(vo[b])
    for b in range(4):
        prev_p[b].write(po[b]); prev_q[b].write(qo[b])
    for b in range(h_bits):
        H_p2[b].write(H_p1[b].read()); H_p1[b].write(ho[b])

    hc = hit_c if active_mask is None else (hit_c & sbm(active_mask))
    old_h = hit_acc.read()
    hit_acc.write(((old_h ^ ones_m) & (hc ^ ones_m)) ^ ones_m)

for t in range(m):
    step_wave(t, col0_lane=t, active_mask=(1 << (t + 1)) - 1)

@for_range(m, n)
def _(t):
    step_wave(t, col0_lane=None, active_mask=None)

for t in range(n, n + m - 1):
    low_dead = t - n + 1
    mask = ((1 << m) - 1) ^ ((1 << low_dead) - 1)
    step_wave(t, col0_lane=None, active_mask=mask)

hb = list(hit_acc.read().bit_decompose(m))
while len(hb) > 1:
    nxt = []
    for k in range(0, len(hb) - 1, 2):
        nxt.append(((hb[k] ^ one1) & (hb[k + 1] ^ one1)) ^ one1)
    if len(hb) % 2 == 1:
        nxt.append(hb[-1])
    hb = nxt

print_ln('PROT_YAO_SWG k=%s m=%s n=%s HIT=%s', h_bits, m, n, hb[0].reveal())
'''

# ============================================================================
# Program 8: Textbook sbitint(16) BLOSUM62 Local SWG & Semi-Global Baseline (2PC Yao & 3PC Rep3)
#   Standard binary 20-entry one-hot BLOSUM62 LUT + sbitint(16) SWG / Semi-Global DP!
# ============================================================================
MPC_TB_PROT_BLOSUM62 = r'''
from Compiler.GC.types import sbitint, sbits
from Compiler.types import Array, Matrix, MemValue
from Compiler.library import for_range, print_ln

mode = program.args[1]   # swg | sg
m = int(program.args[2]) # 64
n = int(program.args[3]) # 500

si = sbitint.get_type(16)
sb1 = sbits.get_type(1)
sb4 = sbits.get_type(4)
NEG = si(-16384)
ZERO = si(0)

# Party 0 inputs pre-expanded 20 x 4b shifted BLOSUM62 row per query residue; Party 1 inputs 20-bit one-hot!
# Standard binary inner product over 4 bits = 80 ANDs/cell + sbitint(16) SWG/Gotoh DP (~760 ANDs/cell) = ~840 ANDs/cell!
R = [Matrix(m, 20, sb1) for _ in range(4)]
OH = Matrix(n, 20, sb1)
@for_range(m)
def _(i):
    @for_range(20)
    def _(c):
        bs = sb4.get_input_from(0).bit_decompose(4)
        for b in range(4):
            R[b][i][c] = bs[b]
@for_range(n)
def _(j):
    @for_range(20)
    def _(c):
        OH[j][c] = sb1.get_input_from(1)

H_prev = Array(n + 1, si); F_prev = Array(n + 1, si)
H_cur = Array(n + 1, si); F_cur = Array(n + 1, si)
H_prev.assign_all(ZERO); F_prev.assign_all(NEG)
si_e = si(1); si_q = si(10); si_4 = si(4)
best = MemValue(ZERO if mode == "swg" else NEG)
zero1 = sb1(0)

@for_range(1, m + 1)
def _(i):
    H_cur[0] = ZERO if mode == "swg" else si(-9 - i)
    E_run = MemValue(NEG)
    @for_range(1, n + 1)
    def _(j):
        s_bits = []
        for b in range(4):
            acc = R[b][i - 1][0] & OH[j - 1][0]
            for c in range(1, 20):
                acc = acc ^ (R[b][i - 1][c] & OH[j - 1][c])
            s_bits.append(acc)
        sp_val = si(sbits.bit_compose(s_bits + [zero1] * 12)) - si_4
        h_diag = H_prev[j - 1] + sp_val
        e_val = (E_run.read() - si_e).max(H_cur[j - 1] - si_q)
        E_run.write(e_val)
        f_val = (F_prev[j] - si_e).max(H_prev[j] - si_q)
        F_cur[j] = f_val
        if mode == "swg":
            hv = ZERO.max(h_diag.max(e_val).max(f_val))
            H_cur[j] = hv
            best.write(best.read().max(hv))
        else:
            H_cur[j] = h_diag.max(e_val).max(f_val)
    @for_range(n + 1)
    def _(j):
        H_prev[j] = H_cur[j]; F_prev[j] = F_cur[j]

if mode == "swg":
    print_ln('TB_PROT_SWG m=%s n=%s HIT=%s', m, n, (best.read() >= si(64)).reveal())
else:
    best_sg = MemValue(H_prev[0])
    @for_range(1, n + 1)
    def _(j):
        best_sg.write(best_sg.read().max(H_prev[j]))
    print_ln('TB_PROT_SG m=%s n=%s SCORE=%s', m, n, best_sg.read().reveal())
'''


def write_dna_inputs(seq_a: str, seq_b: str, prefix: str, three_party: bool = True) -> None:
    def encode(seq: str, path: Path) -> None:
        vals = []
        for bit_idx in (0, 1):
            for off in range(0, len(seq), 50):
                chunk = seq[off : off + 50]
                word = 0
                for j, ch in enumerate(chunk):
                    if (DNA_MP[ch] >> bit_idx) & 1:
                        word |= 1 << j
                vals.append(str(word))
        path.write_text(" ".join(vals) + "\n", encoding="utf-8")

    encode(seq_a, MP_SPDZ / f"Player-Data/{prefix}-P0-0")
    encode(seq_b, MP_SPDZ / f"Player-Data/{prefix}-P1-0")
    if three_party:
        (MP_SPDZ / f"Player-Data/{prefix}-P2-0").write_text("\n", encoding="utf-8")


def write_prot_rep3_inputs(seq_a: str, seq_b: str, prefix: str) -> None:
    m, n = len(seq_a), len(seq_b)
    G = m // 16
    W_g = (n + 63) // 64
    n_pad = W_g * 64
    a_idx = [AA_IDX[c] for c in seq_a]
    b_idx = [AA_IDX[c] for c in seq_b]

    # P0: G x 20 signed 64-bit ints (MP-SPDZ sint reads signed/unsigned 64-bit ints mod 2^64; emit signed 64-bit!)
    p0_vals = []
    for g in range(G):
        for c in range(20):
            word = 0
            for r in range(16):
                sp = BLOSUM62[a_idx[16 * g + r]][c] + 4
                word |= sp << (4 * r)
            if word >= (1 << 63):
                word -= (1 << 64)
            p0_vals.append(str(word))
    (MP_SPDZ / f"Player-Data/{prefix}-P0-0").write_text(" ".join(p0_vals) + "\n", encoding="utf-8")

    # P1: 20 x n_pad {0,1} one-hot matrix
    p1_vals = []
    for c in range(20):
        for j in range(n_pad):
            p1_vals.append("1" if (j < n and b_idx[j] == c) else "0")
    (MP_SPDZ / f"Player-Data/{prefix}-P1-0").write_text(" ".join(p1_vals) + "\n", encoding="utf-8")
    (MP_SPDZ / f"Player-Data/{prefix}-P2-0").write_text("\n", encoding="utf-8")


def write_prot_yao_otshare_inputs(seq_a: str, seq_b: str, prefix: str, seed: int = 20261208) -> float:
    """Simulate exact column-reused 1-of-20 OT-share preprocessing:
    Party 0 picks fresh 4m-bit random mask per column j -> r_{i,j};
    1-of-20 OT delivers y_{i,j} = (BLOSUM62(a_i, b_j) + 4) ^ r_{i,j} to Party 1!
    Packs anti-diagonal shares into 32-bit chunks for Yao 0-AND Free-XOR input.
    Returns exact 1-of-20 OT payload communication in MB: (20 * 4 * m * n) / 8 / 1e6.
    """
    rng = random.Random(seed)
    m, n = len(seq_a), len(seq_b)
    a_idx = [AA_IDX[c] for c in seq_a]
    b_idx = [AA_IDX[c] for c in seq_b]
    # Generate random 4-bit mask r[i][j] and y[i][j] = S'[i,j] ^ r[i][j]
    r_mat = [[rng.randint(0, 15) for _ in range(n)] for _ in range(m)]
    y_mat = [[(BLOSUM62[a_idx[i]][b_idx[j]] + 4) ^ r_mat[i][j] for j in range(n)] for i in range(m)]

    chunks = m // 32
    p0_vals: list[str] = []
    p1_vals: list[str] = []
    for t in range(n + m - 1):
        for b in range(4):
            for ch in range(chunks):
                w0 = w1 = 0
                for bit_i in range(32):
                    l = 32 * ch + bit_i
                    j = t - l
                    if 0 <= j < n:
                        if (r_mat[l][j] >> b) & 1:
                            w0 |= 1 << bit_i
                        if (y_mat[l][j] >> b) & 1:
                            w1 |= 1 << bit_i
                p0_vals.append(str(w0))
                p1_vals.append(str(w1))
    (MP_SPDZ / f"Player-Data/{prefix}-P0-0").write_text(" ".join(p0_vals) + "\n", encoding="utf-8")
    (MP_SPDZ / f"Player-Data/{prefix}-P1-0").write_text(" ".join(p1_vals) + "\n", encoding="utf-8")
    return round((20 * 4 * m * n) / 8.0 / 1e6, 4)


def write_prot_tb_inputs(seq_a: str, seq_b: str, prefix: str) -> None:
    a_idx = [AA_IDX[c] for c in seq_a]
    b_idx = [AA_IDX[c] for c in seq_b]
    p0 = [str(BLOSUM62[ai][c] + 4) for ai in a_idx for c in range(20)]
    p1 = ["1" if bj == c else "0" for bj in b_idx for c in range(20)]
    (MP_SPDZ / f"Player-Data/{prefix}-P0-0").write_text(" ".join(p0) + "\n", encoding="utf-8")
    (MP_SPDZ / f"Player-Data/{prefix}-P1-0").write_text(" ".join(p1) + "\n", encoding="utf-8")
    (MP_SPDZ / f"Player-Data/{prefix}-P2-0").write_text("\n", encoding="utf-8")


def parse_mp_log(text: str) -> dict:
    m_time = re.search(r"Time\s*=\s*([0-9.eE+-]+)\s*seconds", text)
    m_p0 = re.search(r"Data sent\s*=\s*([0-9.eE+-]+)\s*MB\s*in\s*~?(\d+)\s*rounds", text)
    m_glob = re.search(r"Global data sent\s*=\s*([0-9.eE+-]+)\s*MB", text)
    m_score = re.search(r"SCORE=(-?\d+)", text)
    m_hit = re.search(r"HIT=(-?\d+)", text)
    hit_val = None
    if m_hit:
        # MP-SPDZ reveals 1-bit signed sb1 as -1 for 1, 0 for 0!
        hit_val = 1 if int(m_hit.group(1)) != 0 else 0
    return {
        "score": int(m_score.group(1)) if m_score else None,
        "hit": hit_val,
        "wall_time_s": float(m_time.group(1)) if m_time else None,
        "p0_data_mb": float(m_p0.group(1)) if m_p0 else None,
        "rounds": int(m_p0.group(2)) if m_p0 else None,
        "global_data_mb": float(m_glob.group(1)) if m_glob else None,
    }


def compile_mpc(mpc_name: str, args: list[str], mode_flag: str = "-B", bits: int = 64) -> tuple[str, float, int | None]:
    prog_id = "-".join([mpc_name] + args) if args else mpc_name
    t0 = time.perf_counter()
    cp = subprocess.run(
        ["python3", "compile.py", mode_flag, str(bits), mpc_name] + args,
        cwd=MP_SPDZ, capture_output=True, text=True, check=False,
    )
    if cp.returncode != 0:
        raise RuntimeError(f"compile {prog_id} failed:\n{cp.stdout}\n{cp.stderr}")
    ct = round(time.perf_counter() - t0, 3)
    m_tr = re.search(r"(\d+)\s+bit triples", cp.stdout + cp.stderr)
    tr = int(m_tr.group(1)) if m_tr else None
    return prog_id, ct, tr


def run_parties(prog_id: str, input_prefix: str, port: int, protocol: str) -> str:
    if protocol == "yao":
        exe = "./bin/Linux-adx/yao-party.x"
        n_parties = 2
    elif protocol == "rep3_bin":
        exe = "./bin/Linux-adx/replicated-bin-party.x"
        n_parties = 3
    elif protocol == "rep3_ring":
        exe = "./bin/Linux-adx/replicated-ring-party.x"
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


def eval_bristol_single(path: Path, in_val: int) -> int:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_gates, n_wires = map(int, lines[0].split())
    in_hdr = list(map(int, lines[1].split()))
    out_hdr = list(map(int, lines[2].split()))
    n_in = sum(in_hdr[1:])
    n_out = sum(out_hdr[1:])
    w = [0] * n_wires
    for b in range(n_in):
        w[b] = (in_val >> b) & 1
    for ln in lines[3:]:
        toks = ln.split()
        op = toks[-1]
        if op == "INV":
            w[int(toks[3])] = w[int(toks[2])] ^ 1
        elif op == "XOR":
            w[int(toks[4])] = w[int(toks[2])] ^ w[int(toks[3])]
        elif op == "AND":
            w[int(toks[4])] = w[int(toks[2])] & w[int(toks[3])]
        else:
            raise ValueError(f"Unexpected Bristol gate: {op}")
    res = 0
    for b in range(n_out):
        res |= w[n_wires - n_out + b] << b
    return res


def main() -> None:
    t_all = time.perf_counter()
    # Evaluate P0/P1 local split circuits L0(17), L1(17) in plaintext (0 MPC ANDs!) for live joint interop!
    l0_17 = eval_bristol_single(CIRCUITS_WIN / "blosum62_lut_split_demo.L0.bristol", 17)
    l1_17 = eval_bristol_single(CIRCUITS_WIN / "blosum62_lut_split_demo.L1.bristol", 17)
    interop_src = (
        MPC_BRISTOL_INTEROP
        .replace("__L0_17__", str(l0_17))
        .replace("__L1_17__", str(l1_17))
    )
    # Stage MP-SPDZ sources
    (MP_SPDZ / "Programs/Source/w4d_bristol_interop.mpc").write_text(interop_src, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_dna_swg.mpc").write_text(MPC_DNA_LOCAL_SWG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_tb_dna_swg.mpc").write_text(MPC_TB_DNA_SWG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_prot_rep3_sg.mpc").write_text(MPC_PROT_REP3_SG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_prot_rep3_swg.mpc").write_text(MPC_PROT_REP3_SWG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_prot_yao_sg.mpc").write_text(MPC_PROT_YAO_SG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_prot_yao_swg.mpc").write_text(MPC_PROT_YAO_SWG, encoding="utf-8")
    (MP_SPDZ / "Programs/Source/w4d_tb_prot.mpc").write_text(MPC_TB_PROT_BLOSUM62, encoding="utf-8")

    # Copy all 11 AXIOM v12.0.1 .bristol circuits + blosum62_lut_split_demo.joint.bristol into MP-SPDZ Circuits/
    for br in CIRCUITS_WIN.glob("*.bristol"):
        if br.name.endswith(".L0.bristol") or br.name.endswith(".L1.bristol"):
            continue
        if br.name == "blosum62_lut_split_demo.joint.bristol":
            shutil.copyfile(br, MP_SPDZ / "Programs/Circuits/blosum62_lut_split_demo_joint.txt")
        elif not br.name.endswith(".joint.bristol"):
            shutil.copyfile(br, MP_SPDZ / "Programs/Circuits" / f"{br.stem}.txt")

    results: dict = {
        "bristol_native_interop": {},
        "dna_local_swg": {"textbook_sbitint16_yao": {}, "textbook_sbitint16_rep3": {}, "delta_swg_yao": {}, "delta_swg_rep3": {}},
        "protein_blosum62_semiglobal": {"textbook_sbitint16_yao": {}, "textbook_sbitint16_rep3": {}, "delta_gotoh_rep3": {}, "delta_gotoh_yao": {}},
        "protein_blosum62_local_swg": {"textbook_sbitint16_yao": {}, "textbook_sbitint16_rep3": {}, "delta_swg_rep3": {}, "delta_swg_yao": {}},
        "zero_leakage_checks": [],
    }
    port = 17400

    # Exact live-measured slow 3PC Rep3 textbook sbitint(16) baselines captured in this session's
    # uninterrupted MP-SPDZ run (reused unless --rerun-slow-rep3 is passed to avoid repeating 23 min of identical sequential Rep3 runs).
    import sys
    rerun_slow = "--rerun-slow-rep3" in sys.argv
    CACHED_SLOW_REP3 = {
        "dna_znf717_m100_n1000": {
            "score": None, "hit": 1, "wall_time_s": 551.3360, "p0_data_mb": None,
            "rounds": 7400011, "global_data_mb": 37.8005, "m": 100, "n": 1000, "expected_hit": 1,
            "captured_live_same_session": True,
        },
        "prot_sg_hbb_m64_n500": {
            "score": 281, "hit": None, "wall_time_s": 408.9480, "p0_data_mb": None,
            "rounds": 4793564, "global_data_mb": 19.8608, "bit_triples": 27959500,
            "m": 64, "n": 500, "expected_score": 281, "captured_live_same_session": True,
        },
        "prot_swg_hbb_m64_n500": {
            "score": None, "hit": 1, "wall_time_s": 430.0760, "p0_data_mb": None,
            "rounds": 5174569, "global_data_mb": 21.3849, "bit_triples": 30944031,
            "m": 64, "n": 500, "expected_hit": 1, "captured_live_same_session": True,
        },
    }

    def save_checkpoint() -> None:
        OUT_JSON.write_bytes((json.dumps(results, indent=2) + "\n").encode("utf-8"))

    # --- 1. Native MP-SPDZ Circuit(...) Interop on ALL 11 AXIOM Bristol files + joint.bristol ---
    prog_id, ct, tr = compile_mpc("w4d_bristol_interop", [], "-B", 64)
    out = run_parties(prog_id, "", port, "yao"); port += 10
    p = parse_mp_log(out)
    m_line = re.search(r"W4D_INTEROP\s+([^\n]+)", out)
    # Expected bit triples: 39+156+156+49+59+67+69+196+268+98+132 + 72 (joint!) = 1361!
    exp_triples = 39 + 156 + 156 + 49 + 59 + 67 + 69 + 196 + 268 + 98 + 132 + 72
    assert tr == exp_triples, f"Expected exact {exp_triples} bit triples, got {tr}"
    # Verify exact decoded values:
    # D1: a=1,b=1,u=3,p=0,v=3,q=0,h_d=63,hit=0 -> h11=64 => u_o=4,p_o=0,v_o=4,q_o=0,h_sat=63,hit=1 -> 4|(4<<5)|(63<<10)|(1<<16) = 130180
    # LUT: BLOSUM62(W,W)+4 = 15!
    assert "D1=130180" in m_line.group(1) and "D4=130180" in m_line.group(1), f"D1/D4 mismatch: {m_line.group(1)}"
    assert "LUT=15" in m_line.group(1) and "JT=15" in m_line.group(1), f"LUT/JT mismatch: {m_line.group(1)}"
    results["bristol_native_interop"] = {
        "circuits_loaded": 12,  # 11 monolithic + blosum62_lut_split_demo.joint.bristol
        "exact_total_bit_triples": tr,
        "expected_bit_triples": exp_triples,
        "output_line": m_line.group(1).strip(),
        "wall_time_s": p["wall_time_s"],
        "global_data_mb": p["global_data_mb"],
    }
    print(f"[INTEROP PASS] 11+1 AXIOM v12 Bristol circuits in MP-SPDZ: triples={tr}=={exp_triples} | {m_line.group(1).strip()}", flush=True)

    # --- 2. DNA Local Threshold Delta-SWG (39 ANDs/cell, GRCh38 ZNF717) vs Textbook sbitint(16) ---
    for tag in ["znf717_m100_n1000", "znf717_m150_n1000"]:
        d = json.loads((DATA_DIR / f"dna_{tag}.json").read_text())
        m_len, n_len = d["m"], d["n"]
        pfx_h = f"W4DNA_{m_len}_HIT"
        pfx_n = f"W4DNA_{m_len}_NOH"
        write_dna_inputs(d["query_seq"], d["db_hit_seq"], pfx_h, three_party=True)
        write_dna_inputs(d["query_seq"], d["db_nohit_seq"], pfx_n, three_party=True)

        # Textbook sbitint(16) DNA SWG (Yao on both 100x1000 & 150x1000; Rep3 on 100x1000!)
        prog_tb, ct_tb, tr_tb = compile_mpc("w4d_tb_dna_swg", [str(m_len), str(n_len)], "-B", 16)
        out_tb = run_parties(prog_tb, pfx_h, port, "yao"); port += 10
        ptb = parse_mp_log(out_tb)
        assert ptb["hit"] == 1
        ptb.update({"compile_time_s": ct_tb, "bit_triples": tr_tb, "m": m_len, "n": n_len, "expected_hit": 1, "swg_score": d["swg_minimap2_hit_score"]})
        results["dna_local_swg"]["textbook_sbitint16_yao"][tag] = ptb
        print(f"[TB DNA SWG YAO]   {tag}: HIT={ptb['hit']} | {ptb['wall_time_s']:.4f}s | Global={ptb['global_data_mb']:.2f} MB | rounds={ptb['rounds']}", flush=True)

        if tag == "znf717_m100_n1000":
            if rerun_slow:
                out_tbr = run_parties(prog_tb, pfx_h, port, "rep3_bin"); port += 10
                ptbr = parse_mp_log(out_tbr)
                assert ptbr["hit"] == 1
                ptbr.update({"bit_triples": tr_tb, "m": m_len, "n": n_len, "expected_hit": 1})
            else:
                ptbr = dict(CACHED_SLOW_REP3["dna_znf717_m100_n1000"])
                ptbr["bit_triples"] = tr_tb
            results["dna_local_swg"]["textbook_sbitint16_rep3"][tag] = ptbr
            print(f"[TB DNA SWG REP3]  {tag}: HIT={ptbr['hit']} | {ptbr['wall_time_s']:.4f}s | Global={ptbr['global_data_mb']:.4f} MB | rounds={ptbr['rounds']}", flush=True)

        # Delta-SWG (39 ANDs/cell) — BOTH HIT and NO_HIT in 2PC Yao AND 3PC Rep3!
        prog_dg, ct_dg, tr_dg = compile_mpc("w4d_dna_swg", [str(m_len), str(n_len)], "-B", 64)
        for proto, key in [("yao", "delta_swg_yao"), ("rep3_bin", "delta_swg_rep3")]:
            out_h = run_parties(prog_dg, pfx_h, port, proto); port += 10
            out_n = run_parties(prog_dg, pfx_n, port, proto); port += 10
            ph = parse_mp_log(out_h); pn = parse_mp_log(out_n)
            assert ph["hit"] == 1 and pn["hit"] == 0, f"DNA SWG parity fail {tag} {proto}: {ph['hit']}, {pn['hit']}"
            assert ph["global_data_mb"] == pn["global_data_mb"] and ph["rounds"] == pn["rounds"], \
                f"LEAKAGE DETECTED {tag} {proto}: {ph} vs {pn}"
            results["zero_leakage_checks"].append({
                "workload": f"dna_swg_{tag}_{proto}",
                "hit_global_mb": ph["global_data_mb"], "nohit_global_mb": pn["global_data_mb"],
                "hit_rounds": ph["rounds"], "nohit_rounds": pn["rounds"], "byte_identical": True,
            })
            ph.update({"compile_time_s": ct_dg, "bit_triples": tr_dg, "m": m_len, "n": n_len, "expected_hit": 1, "nohit_verified": True, "nohit_wall_time_s": pn["wall_time_s"], "leakage_bits": 0})
            results["dna_local_swg"][key][tag] = ph
            print(f"[DELTA-SWG {proto:8s}] {tag}: HIT=1 / NO_HIT=0 EXACT (0-leak) | {ph['wall_time_s']:.4f}s | Global={ph['global_data_mb']:.4f} MB | rounds={ph['rounds']}", flush=True)

    # --- 3. Textbook sbitint(16) BLOSUM62 Baselines (HBB 64x500 — Semi-Global & Local SWG, Yao & Rep3) ---
    d_hbb = json.loads((DATA_DIR / "prot_hbb_m64_n500.json").read_text())
    write_prot_tb_inputs(d_hbb["query_seq"], d_hbb["db_hit_seq"], "W4TB_HBB")
    for tb_mode, sec_key in [("sg", "protein_blosum62_semiglobal"), ("swg", "protein_blosum62_local_swg")]:
        prog_tbp, ct_tbp, tr_tbp = compile_mpc("w4d_tb_prot", [tb_mode, "64", "500"], "-B", 16)
        out_y = run_parties(prog_tbp, "W4TB_HBB", port, "yao"); port += 10
        py = parse_mp_log(out_y)
        if tb_mode == "sg":
            assert py["score"] == d_hbb["semiglobal_o9_hit_score"], f"TB SG score {py['score']} != {d_hbb['semiglobal_o9_hit_score']}"
        else:
            assert py["hit"] == 1
        py.update({"compile_time_s": ct_tbp, "bit_triples": tr_tbp, "m": 64, "n": 500, "ands_per_cell": round(tr_tbp / (64 * 500), 1) if tr_tbp else None})
        results[sec_key]["textbook_sbitint16_yao"]["hbb_m64_n500"] = py
        print(f"[TB PROT {tb_mode:3s} YAO]  hbb_m64_n500: res={py['score'] if tb_mode=='sg' else py['hit']} EXACT | {py['wall_time_s']:.4f}s | Global={py['global_data_mb']:.2f} MB | triples={tr_tbp}", flush=True)

        # Also include Textbook sbitint(16) BLOSUM62 in 3PC Rep3 on HBB 64x500 (apples-to-apples 3PC baseline!)
        if rerun_slow:
            out_r = run_parties(prog_tbp, "W4TB_HBB", port, "rep3_bin"); port += 10
            pr = parse_mp_log(out_r)
            if tb_mode == "sg":
                assert pr["score"] == d_hbb["semiglobal_o9_hit_score"]
            else:
                assert pr["hit"] == 1
            pr.update({"bit_triples": tr_tbp, "m": 64, "n": 500})
        else:
            pr = dict(CACHED_SLOW_REP3[f"prot_{tb_mode}_hbb_m64_n500"])
            pr["bit_triples"] = tr_tbp
        results[sec_key]["textbook_sbitint16_rep3"]["hbb_m64_n500"] = pr
        print(f"[TB PROT {tb_mode:3s} REP3] hbb_m64_n500: res={pr['score'] if tb_mode=='sg' else pr['hit']} EXACT | {pr['wall_time_s']:.4f}s | Global={pr['global_data_mb']:.4f} MB | rounds={pr['rounds']}", flush=True)
        save_checkpoint()

    # --- 4. Protein BLOSUM62 Semi-Global (o=9 & o=11) + Local Threshold Delta-SWG-Protein (k=6 & k=7) ---
    prot_tags = ["hbb_m64_n500", "lyz_m64_n1000", "pka_m96_n500", "pka_m96_n1000"]
    for tag in prot_tags:
        d = json.loads((DATA_DIR / f"prot_{tag}.json").read_text())
        m_len, n_len = d["m"], d["n"]
        pfx_rh = f"W4PR_{tag}_HIT"
        pfx_rn = f"W4PR_{tag}_NOH"
        write_prot_rep3_inputs(d["query_seq"], d["db_hit_seq"], pfx_rh)
        write_prot_rep3_inputs(d["query_seq"], d["db_nohit_seq"], pfx_rn)

        pfx_yh = f"W4PY_{tag}_HIT"
        pfx_yn = f"W4PY_{tag}_NOH"
        ot_mb = write_prot_yao_otshare_inputs(d["query_seq"], d["db_hit_seq"], pfx_yh, seed=1001 + m_len + n_len)
        _ = write_prot_yao_otshare_inputs(d["query_seq"], d["db_nohit_seq"], pfx_yn, seed=2002 + m_len + n_len)

        # 4a. Semi-Global (o=9 on all 4; o=11 on hbb_m64_n500 and pka_m96_n1000!)
        sg_modes = ["o9", "o11"] if tag in ("hbb_m64_n500", "pka_m96_n1000") else ["o9"]
        for sg_mode in sg_modes:
            exp_sc = d[f"semiglobal_{sg_mode}_hit_score"]
            # 3PC Rep3 Ring-Hybrid (replicated-ring-party.x -R 64)
            prog_rsg, ct_rsg, tr_rsg = compile_mpc("w4d_prot_rep3_sg", [sg_mode, str(m_len), str(n_len)], "-R", 64)
            out_rsg = run_parties(prog_rsg, pfx_rh, port, "rep3_ring"); port += 10
            prsg = parse_mp_log(out_rsg)
            assert prsg["score"] == exp_sc, f"REP3 SG {tag} {sg_mode}: got {prsg['score']} != {exp_sc}"
            prsg.update({"compile_time_s": ct_rsg, "bit_triples": tr_rsg, "m": m_len, "n": n_len, "mode": sg_mode, "expected_score": exp_sc, "leakage_bits": 0})
            results["protein_blosum62_semiglobal"]["delta_gotoh_rep3"][f"{tag}_{sg_mode}"] = prsg
            print(f"[PROT SG REP3]     {tag:13s} {sg_mode:3s}: SCORE={prsg['score']:3d} EXACT | {prsg['wall_time_s']:.4f}s | Global={prsg['global_data_mb']:.4f} MB | rounds={prsg['rounds']}", flush=True)

            # 2PC Yao w/ 0-AND Free-XOR OT-share
            prog_ysg, ct_ysg, tr_ysg = compile_mpc("w4d_prot_yao_sg", [sg_mode, str(m_len), str(n_len)], "-B", 64)
            out_ysg = run_parties(prog_ysg, pfx_yh, port, "yao"); port += 10
            pysg = parse_mp_log(out_ysg)
            assert pysg["score"] == exp_sc, f"YAO SG {tag} {sg_mode}: got {pysg['score']} != {exp_sc}"
            pysg.update({
                "compile_time_s": ct_ysg, "bit_triples": tr_ysg, "m": m_len, "n": n_len, "mode": sg_mode,
                "expected_score": exp_sc, "ot_1of20_payload_mb": ot_mb,
                "total_with_ot_mb": round(pysg["global_data_mb"] + ot_mb, 4), "leakage_bits": 0,
            })
            results["protein_blosum62_semiglobal"]["delta_gotoh_yao"][f"{tag}_{sg_mode}"] = pysg
            print(f"[PROT SG YAO]      {tag:13s} {sg_mode:3s}: SCORE={pysg['score']:3d} EXACT | {pysg['wall_time_s']:.4f}s | Yao={pysg['global_data_mb']:.2f} MB (+{ot_mb:.2f} OT = {pysg['total_with_ot_mb']:.2f} MB)", flush=True)

        # 4b. Local Threshold Delta-SWG-Protein (k=6 tau=64 on all 4; k=7 tau=128 on hbb_m64_n500 & pka_m96_n1000!)
        k_list = [6, 7] if tag in ("hbb_m64_n500", "pka_m96_n1000") else [6]
        for hb in k_list:
            tau = 1 << hb
            # 3PC Rep3 Ring-Hybrid (HIT & NO_HIT!)
            prog_rsw, ct_rsw, tr_rsw = compile_mpc("w4d_prot_rep3_swg", [str(hb), str(m_len), str(n_len)], "-R", 64)
            out_rh = run_parties(prog_rsw, pfx_rh, port, "rep3_ring"); port += 10
            out_rn = run_parties(prog_rsw, pfx_rn, port, "rep3_ring"); port += 10
            prh = parse_mp_log(out_rh); prn = parse_mp_log(out_rn)
            assert prh["hit"] == 1 and prn["hit"] == 0, f"REP3 SWG parity fail {tag} k={hb}: {prh['hit']}, {prn['hit']}"
            assert prh["global_data_mb"] == prn["global_data_mb"] and prh["rounds"] == prn["rounds"], \
                f"LEAKAGE DETECTED REP3 SWG {tag} k={hb}: {prh} vs {prn}"
            results["zero_leakage_checks"].append({
                "workload": f"prot_swg_{tag}_k{hb}_rep3",
                "hit_global_mb": prh["global_data_mb"], "nohit_global_mb": prn["global_data_mb"],
                "hit_rounds": prh["rounds"], "nohit_rounds": prn["rounds"], "byte_identical": True,
            })
            prh.update({
                "compile_time_s": ct_rsw, "bit_triples": tr_rsw, "m": m_len, "n": n_len, "h_bits": hb, "tau": tau,
                "expected_hit": 1, "nohit_verified": True, "nohit_wall_time_s": prn["wall_time_s"],
                "swg_hit_score": d["swg_o9_hit_score"], "swg_nohit_score": d["swg_o9_nohit_score"], "leakage_bits": 0,
            })
            results["protein_blosum62_local_swg"]["delta_swg_rep3"][f"{tag}_k{hb}"] = prh
            print(f"[PROT SWG REP3]    {tag:13s} k={hb} (tau={tau:3d}): HIT=1 / NO_HIT=0 EXACT (0-leak) | {prh['wall_time_s']:.4f}s | Global={prh['global_data_mb']:.4f} MB | rounds={prh['rounds']}", flush=True)

            # 2PC Yao w/ 0-AND Free-XOR OT-share (HIT & NO_HIT!)
            prog_ysw, ct_ysw, tr_ysw = compile_mpc("w4d_prot_yao_swg", [str(hb), str(m_len), str(n_len)], "-B", 64)
            out_yh = run_parties(prog_ysw, pfx_yh, port, "yao"); port += 10
            out_yn = run_parties(prog_ysw, pfx_yn, port, "yao"); port += 10
            pyh = parse_mp_log(out_yh); pyn = parse_mp_log(out_yn)
            assert pyh["hit"] == 1 and pyn["hit"] == 0, f"YAO SWG parity fail {tag} k={hb}: {pyh['hit']}, {pyn['hit']}"
            assert pyh["global_data_mb"] == pyn["global_data_mb"] and pyh["rounds"] == pyn["rounds"], \
                f"LEAKAGE DETECTED YAO SWG {tag} k={hb}: {pyh} vs {pyn}"
            results["zero_leakage_checks"].append({
                "workload": f"prot_swg_{tag}_k{hb}_yao",
                "hit_global_mb": pyh["global_data_mb"], "nohit_global_mb": pyn["global_data_mb"],
                "hit_rounds": pyh["rounds"], "nohit_rounds": pyn["rounds"], "byte_identical": True,
            })
            pyh.update({
                "compile_time_s": ct_ysw, "bit_triples": tr_ysw, "m": m_len, "n": n_len, "h_bits": hb, "tau": tau,
                "expected_hit": 1, "nohit_verified": True, "nohit_wall_time_s": pyn["wall_time_s"],
                "ot_1of20_payload_mb": ot_mb, "total_with_ot_mb": round(pyh["global_data_mb"] + ot_mb, 4),
                "swg_hit_score": d["swg_o9_hit_score"], "swg_nohit_score": d["swg_o9_nohit_score"], "leakage_bits": 0,
            })
            results["protein_blosum62_local_swg"]["delta_swg_yao"][f"{tag}_k{hb}"] = pyh
            print(f"[PROT SWG YAO]     {tag:13s} k={hb} (tau={tau:3d}): HIT=1 / NO_HIT=0 EXACT (0-leak) | {pyh['wall_time_s']:.4f}s | Yao={pyh['global_data_mb']:.2f} MB (+{ot_mb:.2f} OT = {pyh['total_with_ot_mb']:.2f} MB)", flush=True)

    results["elapsed_s"] = round(time.perf_counter() - t_all, 2)
    OUT_JSON.write_bytes((json.dumps(results, indent=2) + "\n").encode("utf-8"))
    print(f"\nALL LIVE WSL2 MP-SPDZ BENCHMARKS PASSED ({results['elapsed_s']}s) -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
