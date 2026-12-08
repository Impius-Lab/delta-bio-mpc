#!/usr/bin/env python3
"""Additional CaDiCaL MC synthesis for Protein local floor & o=9/o=11 DP compression."""
from __future__ import annotations
from synth_mc_cadical import synth_mc

if __name__ == "__main__":
    # 1. Protein BLOSUM62 (o=9,e=1,q=10) local floor:
    #    Inputs: (zr0, zr1, h0, h1, act) where act = hi_zero & ~zr3 & ~zr2
    #    When act=0 -> output (z0=zr0, z1=zr1, z2=0) [note z2_out = zr2 ^ delta_z2!]
    #    When act=1 -> max(zr_lo (0..3), 4 - h_lo (1..4)) -> 3 bits (z0, z1, z2)
    def tt_prot_floor(x):
        zr = x & 3
        h = (x >> 2) & 3
        act = (x >> 4) & 1
        if not act:
            return zr
        return max(zr, 4 - h)

    synth_mc("prot_local_floor", 5, 3, tt_prot_floor, [3, 4, 5, 6], timeout_s=15)

    # 2. Check clamp9 WITHOUT valid (4b -> 4b: max(9 - d, 0) for d in 0..15)
    synth_mc("clamp9_4b", 4, 4, lambda d: max(9 - d, 0), [2, 3, 4], timeout_s=10)

    # 3. Check clamp11 WITHOUT valid (4b -> 4b: max(11 - d, 0) for d in 0..15)
    synth_mc("clamp11_4b", 4, 4, lambda d: max(11 - d, 0), [2, 3, 4], timeout_s=10)

    # 4. Check 2-bit max(a, b) exact MC
    synth_mc("max_2bit", 4, 2, lambda x: max(x & 3, (x >> 2) & 3), [2, 3, 4], timeout_s=10)

    # 5. Check clamp9_valid_opt: inputs (d0, d1, d2, d3, e4, b3) where
    #    Case (e4=1, b3=1) is IMPOSSIBLE for Z - Ep (since Z >= Ep => if e4=1 then z_lo >= e_lo => b3=0)!
    #    And (e4=0, b3=1, d=0) is IMPOSSIBLE (since b3=1 => z_lo < e_lo => d != 0)!
    #    Wait: with e4, b3, valid = e4 ^ b3, and when (e4=1, b3=1) -> DON'T CARE!
    def tt_clamp9_eb(x):
        d = x & 15
        e4 = (x >> 4) & 1
        b3 = (x >> 5) & 1
        if e4 == 1 and b3 == 1:
            return None  # impossible since Z >= Ep
        if e4 == 0 and b3 == 1 and d == 0:
            return None  # impossible since z_lo < e_lo => d >= 1
        valid = e4 ^ b3
        return max(9 - d, 0) if valid else 0

    synth_mc("clamp9_eb", 6, 4, tt_clamp9_eb, [4, 5], timeout_s=20)
