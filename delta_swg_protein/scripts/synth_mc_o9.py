#!/usr/bin/env python3
"""Laser-focused CaDiCaL synthesis to push BLOSUM62 (o=9,e=1) DP from 50 -> <= 46 ANDs!"""
from __future__ import annotations
from synth_mc_cadical import synth_mc

if __name__ == "__main__":
    # 1. z1_top_6in: (e4, s2, s3, e2, e3, b1) -> (ep_wins, z1_2, z1_3)
    #    Naive: b2 (1) + b3 (1) + ep_wins=e4&b3 (1) + z1_2 (1) + z1_3 (1) = 5 ANDs!
    #    If k=4 SAT -> saves 1 AND on Z1 (9 -> 8 ANDs)!
    def tt_z1_top(x):
        e4 = x & 1
        s_hi = (x >> 1) & 3
        e_hi = (x >> 3) & 3
        b1 = (x >> 5) & 1
        b3 = 1 if (s_hi - e_hi - b1) < 0 else 0
        ep_wins = e4 & b3
        z_hi = e_hi if ep_wins else s_hi
        return ep_wins | (z_hi << 1)
    synth_mc("z1_top_6in", 6, 3, tt_z1_top, [3, 4], timeout_s=20)

    # 2. clamp9_no_d0 with (e4, b3) DON'T CARE at (e4=1, b3=1) [valid for P = Z - Ep!]
    def tt_clamp9_p_dc(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1
        e4 = (x >> 3) & 1; b3 = (x >> 4) & 1
        if e4 == 1 and b3 == 1:
            return None  # impossible since Z >= Ep
        valid = e4 ^ b3
        if not valid:
            return 0
        if d3 == 0:
            return (4 - (d1 + 2 * d2)) | (1 << 3)
        return (1 << 3) if (d1 == 0 and d2 == 0) else 0
    synth_mc("clamp9_p_dc_5in", 5, 4, tt_clamp9_p_dc, [4], timeout_s=25)

    # 3. Check 3-bit max(a, b): 6b -> 3b (naive is 6 ANDs; is k=5 SAT?)
    synth_mc("max_3bit", 6, 3, lambda x: max(x & 7, (x >> 3) & 7), [5], timeout_s=20)

    # 4. Check half-carry fusion on P: can we compute (p0, p1, p2, p3) from (d0, d1, d2, d3, valid)
    #    where we ALREADY know d = Z - Ep, wait: what if we test clamp9_no_d0 WITHOUT ok_p0 (just p1,p2,p3)
    #    Wait: (d1, d2, d3, valid) -> (p1, p2, p3) [3 outputs instead of 4!]
    def tt_clamp9_3out(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1; valid = (x >> 3) & 1
        if not valid or d3 == 1:
            return 0
        return 4 - (d1 + 2 * d2)
    synth_mc("clamp9_hi3_4in", 4, 3, tt_clamp9_3out, [2, 3, 4], timeout_s=15)
