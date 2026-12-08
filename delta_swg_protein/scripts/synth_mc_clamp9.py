#!/usr/bin/env python3
"""Fast CaDiCaL MC synthesis for clamp9_4in (without d0!), max_3bit, and Z1_2bit."""
from __future__ import annotations
from synth_mc_cadical import synth_mc

if __name__ == "__main__":
    # 1. clamp9_no_d0: inputs (d1, d2, d3, valid) -> (p1, p2, p3, ok_p0)
    #    where for d = 2*d_hi + d0:
    #    if valid=0: (0, 0, 0, 0)
    #    if valid=1 and d3=0 (d_hi in 0..3): (p3,p2,p1) = (9 - 2*d_hi) >> 1 = 4 - d_hi, ok_p0 = 1!
    #      Check: d_hi=0 (d=0,1): 9,8 -> >>1 = 4 (100), ok_p0=1 (p0=~d0 -> 1,0 -> 9,8!)
    #             d_hi=1 (d=2,3): 7,6 -> >>1 = 3 (011), ok_p0=1 (p0=~d0 -> 1,0 -> 7,6!)
    #             d_hi=2 (d=4,5): 5,4 -> >>1 = 2 (010), ok_p0=1 (p0=~d0 -> 1,0 -> 5,4!)
    #             d_hi=3 (d=6,7): 3,2 -> >>1 = 1 (001), ok_p0=1 (p0=~d0 -> 1,0 -> 3,2!)
    #    if valid=1 and d3=1 and d2=0 and d1=0 (d=8,9): (p3,p2,p1)=(0,0,0), ok_p0=1 (p0=~d0 -> 1,0 -> 1,0!)
    #    if valid=1 and d3=1 and (d2|d1): (0,0,0,0)
    def tt_clamp9_no_d0(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1; valid = (x >> 3) & 1
        if not valid:
            return 0
        if d3 == 0:
            hi = 4 - (d1 + 2 * d2)  # in 1..4 -> 3 bits (p1, p2, p3)
            return hi | (1 << 3)    # bit 3 = ok_p0 = 1
        else:
            if d1 == 0 and d2 == 0:
                return 1 << 3       # p1=p2=p3=0, ok_p0=1
            return 0

    synth_mc("clamp9_no_d0_4in", 4, 4, tt_clamp9_no_d0, [2, 3, 4, 5], timeout_s=15)

    # 2. Same for clamp11_no_d0: inputs (d1, d2, d3, valid) -> (p1, p2, p3, ok_p0)
    #    d=0,1 -> 11,10 (5, ok=1); d=2,3 -> 9,8 (4, ok=1); d=4,5 -> 7,6 (3, ok=1);
    #    d=6,7 -> 5,4 (2, ok=1); d=8,9 -> 3,2 (1, ok=1); d=10,11 -> 1,0 (0, ok=1); d=12..15 -> 0 (0, ok=0)
    def tt_clamp11_no_d0(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1; valid = (x >> 3) & 1
        if not valid:
            return 0
        d_hi = d1 + 2 * d2 + 4 * d3  # 0..7
        if d_hi <= 5:
            hi = 5 - d_hi  # 0..5 -> 3 bits (p1, p2, p3)
            return hi | (1 << 3)
        return 0

    synth_mc("clamp11_no_d0_4in", 4, 4, tt_clamp11_no_d0, [2, 3, 4, 5], timeout_s=15)

    # 3. Also check Z1_2bit: inputs (s0, s1, e0, e1, e2) -> max(4 + s, 4*e2 + e) - 4 (2 bits)
    def tt_z1_2bit(x):
        s = x & 3; e = (x >> 2) & 7
        return max(4 + s, e) - 4
    synth_mc("z1_2bit_5in", 5, 2, tt_z1_2bit, [3, 4], timeout_s=15)

    # 4. Also check clamp9_no_d0 WITHOUT valid (3 inputs d1, d2, d3 -> 4 outputs p1,p2,p3,ok_p0):
    def tt_clamp9_3in(x):
        d1 = x & 1; d2 = (x >> 1) & 1; d3 = (x >> 2) & 1
        if d3 == 0:
            return (4 - (d1 + 2 * d2)) | (1 << 3)
        return (1 << 3) if (d1 == 0 and d2 == 0) else 0
    synth_mc("clamp9_no_d0_3in", 3, 4, tt_clamp9_3in, [1, 2, 3], timeout_s=10)
