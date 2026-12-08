#!/usr/bin/env python3
"""Targeted CaDiCaL MC synthesis for borrow-in=1 clamp9_m1 & Z1/Z bit-3 fusion!"""
from __future__ import annotations
from synth_mc_cadical import synth_mc

if __name__ == "__main__":
    # 1. clamp9_m1_4b (no valid): d' in 0..15 -> max(8 - d', 0) (for d'=0..7 -> 8..1, d'=8..15 -> 0)
    synth_mc("clamp8_4b", 4, 4, lambda d: max(8 - d, 0), [2, 3, 4], timeout_s=10)

    # 2. clamp9_m1_valid: (d0, d1, d2, d3, lo8) -> lo8 ? (8 - (d & 7)) : 0!
    #    Wait: with lo8 already computed (1 AND: (f4 ^ b3') & (~d3')), we ONLY have 4 inputs (d0, d1, d2, lo8) -> 4 outputs!!
    synth_mc(
        "clamp8_gated_4in", 4, 4,
        lambda x: (8 - (x & 7)) if ((x >> 3) & 1) else 0,
        [2, 3, 4, 5], timeout_s=15,
    )

    # 3. For Z - Ep with borrow_in = 1 (b3' = (z_lo <= e_lo)):
    #    Inputs: (d0, d1, d2, d3, e4, b3') where Z >= Ep =>:
    #    - (e4=1, b3'=1): ONLY POSSIBLE when z_lo == e_lo (so d' = 15 = 1111) -> P = 9!!
    #    - (e4=1, b3'=0): z_lo > e_lo => d' in 0..14 -> max(8 - d', 0)
    #    - (e4=0, b3'=1): z_lo <= e_lo => d' = (16 + z_lo - e_lo - 1) in 0..15 -> max(8 - d', 0)
    #    - (e4=0, b3'=0): z_lo > e_lo => Z - Ep >= 17 => P = 0!
    #    Notice: let eq_flag = e4 & b3' (1 iff Z == Ep!), valid = e4 ^ b3', lo8 = valid & (~d3)!
    #    Then P = eq_flag ? 9 : (lo8 ? 8 - d[2:0] : 0) — EXACTLY THE SAME AS Q with fp_wins!!
    #    Check: when eq_flag = 1, lo8 = 0, so P = (eq_flag ? 9 : 0) ^ (lo8 ? 8 - d[2:0] : 0)!!
    #    That's just `lo8` (1 AND) + `eq_flag` (1 AND) + `clamp8_gated_4in` (?? ANDs)!!

    # 4. Z1 MSB fusion: inputs (e4, s3, e3, b2) -> (b3, ep_wins, z1_3)
    #    where b3 = borrow(s3 - e3 - b2), ep_wins = e4 & b3, z1_3 = s3 ^ (ep_wins & (s3 ^ e3))
    def tt_z1_msb(x):
        e4 = x & 1; s3 = (x >> 1) & 1; e3 = (x >> 2) & 1; b2 = (x >> 3) & 1
        b3 = 1 if (s3 - e3 - b2) < 0 else 0
        ep_wins = e4 & b3
        z1_3 = e3 if ep_wins else s3
        return b3 | (ep_wins << 1) | (z1_3 << 2)
    synth_mc("z1_msb_3out", 4, 3, tt_z1_msb, [1, 2, 3], timeout_s=10)

    # 5. Z1 MSB fusion WITHOUT outputting b3 (just ep_wins, z1_3) — for Z1 when we don't need b3!
    def tt_z1_msb_2out(x):
        e4 = x & 1; s3 = (x >> 1) & 1; e3 = (x >> 2) & 1; b2 = (x >> 3) & 1
        b3 = 1 if (s3 - e3 - b2) < 0 else 0
        ep_wins = e4 & b3
        z1_3 = e3 if ep_wins else s3
        return ep_wins | (z1_3 << 1)
    synth_mc("z1_msb_2out", 4, 2, tt_z1_msb_2out, [1, 2, 3], timeout_s=10)

    # 6. Also check Z1_m1 MSB (borrow_in = 1, b3' = (s3 - e3 - b2 < 0)): identical truth table!
    #    AND check clamp8_gated with d3 INCLUDED: (d0, d1, d2, d3, valid) -> valid ? max(8 - d, 0) : 0
    synth_mc(
        "clamp8_valid_5in", 5, 4,
        lambda x: max(8 - (x & 15), 0) if ((x >> 4) & 1) else 0,
        [3, 4, 5], timeout_s=15,
    )
