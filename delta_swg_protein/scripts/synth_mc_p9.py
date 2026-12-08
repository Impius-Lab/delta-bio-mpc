#!/usr/bin/env python3
"""Check (e4, z3, e3, b2) -> (lo8, is8_hi) and (lo8, is8_hi, d2, d1) -> (p1, p2, p3, ok_p0) in CaDiCaL!"""
from __future__ import annotations
from synth_mc_cadical import synth_mc

if __name__ == "__main__":
    # 1. (e4, z3, e3, b2) -> (lo8, is8_hi) where (e4=1, z3=0, e3=1, b2=0/1) and (e4=1, z3=0, e3=0, b2=1)
    #    and (e4=1, z3=1, e3=1, b2=1) are IMPOSSIBLE because Z >= Ep => when e4=1, z3 - e3 - b2 >= 0!
    def tt_e4_lo8(x):
        e4 = x & 1; z3 = (x >> 1) & 1; e3 = (x >> 2) & 1; b2 = (x >> 3) & 1
        diff = z3 - e3 - b2
        b3 = 1 if diff < 0 else 0
        d3 = diff & 1
        if e4 == 1 and b3 == 1:
            return None  # IMPOSSIBLE since Z >= Ep!
        valid = e4 ^ b3
        lo8 = 1 if (valid and d3 == 0) else 0
        is8_hi = 1 if (valid and d3 == 1) else 0
        return lo8 | (is8_hi << 1)
    synth_mc("e4_z3_e3_b2_to_lo8_is8", 4, 2, tt_e4_lo8, [1, 2], timeout_s=10)

    # 2. (d1, d2, lo8, is8_hi) -> (p1, p2, p3, ok_p0) with (lo8=1, is8_hi=1) DON'T CARE!
    def tt_lo8_is8_to_p(x):
        d1 = x & 1; d2 = (x >> 1) & 1; lo8 = (x >> 2) & 1; is8 = (x >> 3) & 1
        if lo8 == 1 and is8 == 1:
            return None  # mutually exclusive!
        if lo8 == 1:
            hi = 4 - (d1 + 2 * d2)
            return hi | (1 << 3)
        if is8 == 1:
            return (1 << 3) if (d1 == 0 and d2 == 0) else 0
        return 0
    synth_mc("lo8_is8_to_p", 4, 4, tt_lo8_is8_to_p, [2, 3, 4], timeout_s=15)

    # 3. Also check if we pass (d0, d1, d2, lo8, is8_hi) -> (p0, p1, p2, p3) directly!
    def tt_lo8_is8_full(x):
        d0 = x & 1; d1 = (x >> 1) & 1; d2 = (x >> 2) & 1
        lo8 = (x >> 3) & 1; is8 = (x >> 4) & 1
        if lo8 == 1 and is8 == 1:
            return None
        if lo8 == 1:
            return 9 - (d0 + 2 * d1 + 4 * d2)
        if is8 == 1:
            return 1 if (d0 == 0 and d1 == 0 and d2 == 0) else 0
        return 0
    synth_mc("lo8_is8_full_5in", 5, 4, tt_lo8_is8_full, [3, 4, 5], timeout_s=20)
