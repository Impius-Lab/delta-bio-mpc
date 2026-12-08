#!/usr/bin/env python3
"""Generate and ground-truth-verify Wave 3C Delta-Gotoh genomic datasets:
1. Real Ensembl GRCh38 ZNF717 pairs (read-only from Wave 2A data) for n in {1000, 2000, 4000, 10000}
2. Realistic ClinVar-style multi-bp pathogenic indel pairs on real GRCh38 ZNF717 (n in {1000, 2000, 4000})
3. Clinical Semi-Global Read-to-Locus pairs on real GRCh38 ZNF717 (m=150 x n=1000, m=250 x n=1000)
"""
from __future__ import annotations

import json
import random
from pathlib import Path

WAVE2A_DATA = Path(r"c:\Users\Houssem\Documents\research\axiom-science\wave2a_mpc_genomics\wsl_bench\data")
OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MATRICES = {
    "DNA_Affine1":    (1, -1, 1, 1),  # M, lo, o, e
    "DNA_minimap2_2": (1, -2, 2, 1),
    "DNA_BWAMEM":     (1, -4, 6, 1),
}
BASES = "ACGT"


def gotoh_banded_global(seq_a: str, seq_b: str, M: int, lo: int, o: int, e: int, hb: int) -> int:
    n, m = len(seq_a), len(seq_b)
    q = o + e
    NEG = -10**9
    H = [NEG] * (m + 1)
    F = [NEG] * (m + 1)
    H[0] = 0
    for j in range(1, min(m, hb) + 1):
        H[j] = -(o + j * e)
    for i in range(1, n + 1):
        Hc = [NEG] * (m + 1)
        Fc = [NEG] * (m + 1)
        if i <= hb:
            Hc[0] = -(o + i * e)
        E = NEG
        ai = seq_a[i - 1]
        j_lo = max(1, i - hb)
        j_hi = min(m, i + hb)
        for j in range(j_lo, j_hi + 1):
            if j - 1 >= i - hb:
                e1 = E - e
                e2 = Hc[j - 1] - q
                E = e1 if e1 > e2 else e2
            else:
                E = NEG
            if j <= (i - 1) + hb:
                f1 = F[j] - e
                f2 = H[j] - q
                Fc[j] = f1 if f1 > f2 else f2
            else:
                Fc[j] = NEG
            d = H[j - 1] + (M if ai == seq_b[j - 1] else lo)
            h = d if d > E else E
            if Fc[j] > h:
                h = Fc[j]
            Hc[j] = h
        H, F = Hc, Fc
    return H[m]


def gotoh_semiglobal(read: str, locus: str, M: int, lo: int, o: int, e: int) -> tuple[int, int]:
    """Exact Semi-Global Gotoh: align all of `read` (m) to any substring of `locus` (n).
    Free leading and trailing gaps on `locus` (H[0, j] = 0, return max_j H[m, j])."""
    m, n = len(read), len(locus)
    q = o + e
    NEG = -10**9
    H = [0] * (n + 1)
    F = [NEG] * (n + 1)
    for i in range(1, m + 1):
        Hc = [NEG] * (n + 1)
        Fc = [NEG] * (n + 1)
        Hc[0] = -(o + i * e)
        E = NEG
        ai = read[i - 1]
        for j in range(1, n + 1):
            e1 = E - e
            e2 = Hc[j - 1] - q
            E = e1 if e1 > e2 else e2
            f1 = F[j] - e
            f2 = H[j] - q
            Fc[j] = f1 if f1 > f2 else f2
            d = H[j - 1] + (M if ai == locus[j - 1] else lo)
            h = d if d > E else E
            if Fc[j] > h:
                h = Fc[j]
            Hc[j] = h
        H, F = Hc, Fc
    best_j = max(range(n + 1), key=lambda j: H[j])
    return H[best_j], best_j


def mutate_base(b: str, rng: random.Random) -> str:
    return rng.choice([c for c in BASES if c != b])


def make_clinvar_indel_pair(ref_12k: str, n: int, events: list[tuple[int, str, int]], snp_rate: float, seed: int) -> tuple[str, str, list[dict]]:
    """Apply realistic ClinVar-style multi-bp deletions/insertions + SNPs to GRCh38 ZNF717."""
    rng = random.Random(seed)
    seq_a = ref_12k[:n]
    # Build seq_b starting from a slightly longer ref window so deletions keep exact length n
    buf = list(ref_12k[: n + 200])
    applied = []
    # Apply events in descending position order so offsets stay exact
    for pos, kind, length in sorted(events, key=lambda x: -x[0]):
        if kind == "DEL":
            deleted = "".join(buf[pos : pos + length])
            del buf[pos : pos + length]
            applied.append({"pos": pos, "type": "DEL", "len": length, "seq": deleted})
        elif kind == "INS":
            # Realistic tandem duplication / micro-insertion
            ins = "".join(buf[pos : pos + length]) if pos + length <= len(buf) else "".join(rng.choice(BASES) for _ in range(length))
            buf[pos:pos] = list(ins)
            applied.append({"pos": pos, "type": "INS_DUP", "len": length, "seq": ins})
    seq_b_list = buf[:n]
    snps = 0
    for idx in range(n):
        if rng.random() < snp_rate:
            seq_b_list[idx] = mutate_base(seq_b_list[idx], rng)
            snps += 1
    applied.append({"type": "SNPS", "count": snps})
    return seq_a, "".join(seq_b_list), applied


def main() -> None:
    ref_12k = (WAVE2A_DATA / "znf717_grch38_12kb.txt").read_text(encoding="utf-8").strip()
    assert len(ref_12k) >= 10000 and set(ref_12k) <= set(BASES)

    manifest: dict = {"znf717_global": {}, "clinvar_indels_global": {}, "semiglobal_read_to_locus": {}}

    # 1. ZNF717 real pairs (exact Wave 2A inputs + Gotoh ground truth on all 3 scoring matrices)
    for n in [1000, 2000, 4000, 10000]:
        src = json.loads((WAVE2A_DATA / f"znf717_pair_n{n}.json").read_text(encoding="utf-8"))
        hb = src["band_10pct_half_band"]
        scores = {}
        full_match = {}
        for mname, (M, lo, o, e) in MATRICES.items():
            sc_b = gotoh_banded_global(src["seq_a"], src["seq_b"], M, lo, o, e, hb)
            scores[mname] = sc_b
            if n == 1000:
                sc_f = gotoh_banded_global(src["seq_a"], src["seq_b"], M, lo, o, e, n)
                assert sc_b == sc_f, f"ZNF717 n=1000 {mname}: banded {sc_b} != full {sc_f}"
                full_match[mname] = True
        rec = {
            "dataset": f"znf717_n{n}",
            "source": src["source"],
            "length": n,
            "half_band": hb,
            "exact_edit_distance": src["exact_edit_distance"],
            "gotoh_scores": scores,
            "banded_equals_unbanded_n1000": full_match if n == 1000 else None,
            "seq_a": src["seq_a"],
            "seq_b": src["seq_b"],
        }
        (OUT_DIR / f"znf717_gotoh_n{n}.json").write_bytes((json.dumps(rec, indent=2) + "\n").encode("utf-8"))
        manifest["znf717_global"][str(n)] = {"half_band": hb, "gotoh_scores": scores}
        print(f"ZNF717 n={n:5d} (hb={hb:3d}): {scores}", flush=True)

    # 2. ClinVar-style multi-bp pathogenic indels on real GRCh38 ZNF717
    clinvar_specs = [
        (1000, 50, [(180, "DEL", 18), (520, "INS", 12), (760, "DEL", 9)], 0.025, 20261207),
        (2000, 100, [(240, "DEL", 24), (710, "INS", 18), (1250, "DEL", 12), (1680, "INS", 12)], 0.025, 20261208),
        (4000, 200, [(320, "DEL", 30), (980, "INS", 24), (1650, "DEL", 18), (2310, "INS", 18), (2940, "DEL", 12), (3510, "INS", 12)], 0.025, 20261209),
    ]
    for n, hb, events, snp_rate, seed in clinvar_specs:
        seq_a, seq_b, applied = make_clinvar_indel_pair(ref_12k, n, events, snp_rate, seed)
        scores = {}
        full_match = {}
        for mname, (M, lo, o, e) in MATRICES.items():
            sc_b = gotoh_banded_global(seq_a, seq_b, M, lo, o, e, hb)
            scores[mname] = sc_b
            if n == 1000:
                sc_f = gotoh_banded_global(seq_a, seq_b, M, lo, o, e, n)
                assert sc_b == sc_f, f"ClinVar n=1000 {mname}: banded {sc_b} != full {sc_f}"
                full_match[mname] = True
        rec = {
            "dataset": f"clinvar_indels_n{n}",
            "source": "Ensembl GRCh38 ZNF717 + deterministic ClinVar-style pathogenic multi-bp indels",
            "length": n,
            "half_band": hb,
            "events": applied,
            "gotoh_scores": scores,
            "banded_equals_unbanded_n1000": full_match if n == 1000 else None,
            "seq_a": seq_a,
            "seq_b": seq_b,
        }
        (OUT_DIR / f"clinvar_indels_n{n}.json").write_bytes((json.dumps(rec, indent=2) + "\n").encode("utf-8"))
        manifest["clinvar_indels_global"][str(n)] = {"half_band": hb, "gotoh_scores": scores, "events": applied}
        print(f"ClinVar-Indels n={n:5d} (hb={hb:3d}): {scores}", flush=True)

    # 3. Semi-Global Read-to-Locus pairs (m=150 x n=1000, m=250 x n=1000)
    locus_1k = ref_12k[:1000]
    sg_specs = [
        ("m150_n1000", 150, 380, 12, 4, 20261210),
        ("m250_n1000", 250, 410, 15, 7, 20261211),
    ]
    for tag, m_len, start_pos, del_len, n_snps, seed in sg_specs:
        rng = random.Random(seed)
        raw = list(locus_1k[start_pos : start_pos + m_len + del_len])
        del_at = m_len // 2
        del raw[del_at : del_at + del_len]
        assert len(raw) == m_len
        for idx in rng.sample(range(m_len), n_snps):
            raw[idx] = mutate_base(raw[idx], rng)
        read = "".join(raw)
        scores = {}
        best_ends = {}
        for mname, (M, lo, o, e) in MATRICES.items():
            sc, end_j = gotoh_semiglobal(read, locus_1k, M, lo, o, e)
            scores[mname] = sc
            best_ends[mname] = end_j
        rec = {
            "dataset": f"semiglobal_{tag}",
            "source": f"Ensembl GRCh38 ZNF717 1kb locus vs {m_len}bp read (offset={start_pos}, {del_len}bp DEL + {n_snps} SNPs)",
            "read_len": m_len,
            "locus_len": 1000,
            "true_start_offset": start_pos,
            "injected_del_len": del_len,
            "injected_snps": n_snps,
            "gotoh_semiglobal_scores": scores,
            "plaintext_best_end_j": best_ends,
            "read_seq": read,
            "locus_seq": locus_1k,
        }
        (OUT_DIR / f"semiglobal_{tag}.json").write_bytes((json.dumps(rec, indent=2) + "\n").encode("utf-8"))
        manifest["semiglobal_read_to_locus"][tag] = {"read_len": m_len, "locus_len": 1000, "scores": scores, "best_ends": best_ends}
        print(f"Semi-Global {tag}: scores={scores} best_ends={best_ends}", flush=True)

    (OUT_DIR / "datasets_manifest.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    print("Saved manifest ->", OUT_DIR / "datasets_manifest.json")


if __name__ == "__main__":
    main()
