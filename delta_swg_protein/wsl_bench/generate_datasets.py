#!/usr/bin/env python3
"""Generate standard benign human clinical proteomics (BLOSUM62) and DNA Local SWG datasets
with exact plaintext Smith-Waterman-Gotoh & Semi-Global Gotoh ground-truth scores and HIT/NO_HIT pairs.
"""
from __future__ import annotations

import json
import random
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "wsl_bench" / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

AA = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {ch: i for i, ch in enumerate(AA)}

# Standard NCBI BLASTP BLOSUM62 substitution matrix (20x20, exact range [-4..+11])
BLOSUM62 = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0], # A
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3], # R
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3], # N
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3], # D
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1], # C
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2], # Q
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2], # E
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3], # G
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3], # H
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3], # I
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1], # L
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2], # K
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1], # M
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1], # F
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2], # P
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2], # S
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0], # T
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3], # W
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1], # Y
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4], # V
]

# Standard benign canonical UniProt human protein reference sequences:
# 1. Human Hemoglobin subunit beta (HBB, UniProt P68871, 147 aa)
HUMAN_HBB = (
    "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPK"
    "VKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFG"
    "KEFTPPVQAAYQKVVAGVANALAHKYH"
)
# 2. Human Lysozyme C (LYZ, UniProt P61626, mature 130 aa + signal 18 aa = 148 aa)
HUMAN_LYZ = (
    "MKALIVLGLVLLSVTVQGKVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRA"
    "TNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRD"
    "PQGIRAWVAWRNRCQNRDVRQYVQGCGV"
)
# 3. Human cAMP-dependent protein kinase catalytic subunit alpha (PRKACA, UniProt P17612, catalytic core 140 aa)
HUMAN_PKA_CORE = (
    "DQFERIKTLGTGSFGRVMLVKHKETGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNF"
    "PFLVKLEFSFKDNSNLYMVMEYVPGGEMFSHLRRIGRFSEPHARFYAAQIVLTFEYLHSL"
    "DLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWTLCGTPEYLAPEIILSKGYNKAVD"
)
# 4. Human Serum Albumin background carrier sequence (ALB, UniProt P02768, 609 aa, benign plasma carrier)
HUMAN_ALB_CARRIER = (
    "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPF"
    "EDHVKLVNEVTEFAKTCVADESAENCDKSLHTLFGDKLCTVATLRETYGEMADCCAKQEP"
    "ERNECFLQHKDDNPNLPRLVRPEVDVMCTAFHDNEETFLKKYLYEIARRHPYFYAPELLF"
    "FAKRYKAAFTECCQAADKAACLLPKLDELRDEGKASSAKQRLKCASLQKFGERAFKAWAV"
    "ARLSQRFPKAEFAEVSKLVTDLTKVHTECCHGDLLECADDRADLAKYICENQDSISSKLK"
    "ECCEKPLLEKSHCIAEVENDEMPADLPSLAADFVESKDVCKNYAEAKDVFLGMFLYEYAR"
    "RHPDYSVVLLLRLAKTYETTLEKCCAAADPHECYAKVFDEFKPLVEEPQNLIKQNCELFE"
    "QLGEYKFQNALLVRYTKKVPQVSTPTLVEVSRNLGKVGSKCCKHPEAKRMPCAEDYLSVV"
    "LNQLCVLHEKTPVSDRVTKCCTESLVNRRPCFSALEVDETYVPKEFNAETFTFHADICTL"
    "SEKERQIKKQTALVELVKHKPKATKEQLKAVMDDFAAFVEKCCKADDKETCFAEEGKKLV"
    "AASQAALGL"
)

# Verify every residue is in the 20 standard amino acids
for _name, _s in [("HBB", HUMAN_HBB), ("LYZ", HUMAN_LYZ), ("PKA", HUMAN_PKA_CORE), ("ALB", HUMAN_ALB_CARRIER)]:
    assert all(ch in AA_IDX for ch in _s), f"Non-standard AA in {_name}"


def swg_protein(seq_a: str, seq_b: str, o: int = 9, e: int = 1) -> tuple[int, tuple[int, int]]:
    """Exact textbook Smith-Waterman-Gotoh local alignment over BLOSUM62."""
    m, n = len(seq_a), len(seq_b)
    q = o + e
    NEG = -10**9
    H_prev = [0] * (n + 1)
    F_prev = [NEG] * (n + 1)
    best = 0
    best_pos = (0, 0)
    a_idx = [AA_IDX[c] for c in seq_a]
    b_idx = [AA_IDX[c] for c in seq_b]
    for i in range(1, m + 1):
        row_s = BLOSUM62[a_idx[i - 1]]
        H_cur = [0] * (n + 1)
        F_cur = [NEG] * (n + 1)
        E_run = NEG
        for j in range(1, n + 1):
            E_run = max(E_run - e, H_cur[j - 1] - q)
            f_val = max(F_prev[j] - e, H_prev[j] - q)
            F_cur[j] = f_val
            h_val = max(0, H_prev[j - 1] + row_s[b_idx[j - 1]], E_run, f_val)
            H_cur[j] = h_val
            if h_val > best:
                best = h_val
                best_pos = (i, j)
        H_prev, F_prev = H_cur, F_cur
    return best, best_pos


def semiglobal_protein(seq_a: str, seq_b: str, o: int = 9, e: int = 1) -> tuple[int, int]:
    """Exact textbook Semi-Global Gotoh (free leading/trailing target gaps) over BLOSUM62."""
    m, n = len(seq_a), len(seq_b)
    q = o + e
    NEG = -10**9
    H_prev = [0] * (n + 1)
    F_prev = [NEG] * (n + 1)
    a_idx = [AA_IDX[c] for c in seq_a]
    b_idx = [AA_IDX[c] for c in seq_b]
    for i in range(1, m + 1):
        row_s = BLOSUM62[a_idx[i - 1]]
        H_cur = [0] * (n + 1)
        H_cur[0] = -(o + i * e)
        F_cur = [NEG] * (n + 1)
        E_run = NEG
        for j in range(1, n + 1):
            E_run = max(E_run - e, H_cur[j - 1] - q)
            f_val = max(F_prev[j] - e, H_prev[j] - q)
            F_cur[j] = f_val
            H_cur[j] = max(H_prev[j - 1] + row_s[b_idx[j - 1]], E_run, f_val)
        H_prev, F_prev = H_cur, F_cur
    best = max(H_prev)
    best_j = H_prev.index(best)
    return best, best_j


def swg_dna(seq_a: str, seq_b: str, M: int = 1, X: int = 2, o: int = 2, e: int = 1) -> tuple[int, tuple[int, int]]:
    """Exact textbook Smith-Waterman-Gotoh local alignment over DNA minimap2/2 (+1/-2, o=2, e=1)."""
    m, n = len(seq_a), len(seq_b)
    q = o + e
    NEG = -10**9
    H_prev = [0] * (n + 1)
    F_prev = [NEG] * (n + 1)
    best = 0
    best_pos = (0, 0)
    for i in range(1, m + 1):
        ai = seq_a[i - 1]
        H_cur = [0] * (n + 1)
        F_cur = [NEG] * (n + 1)
        E_run = NEG
        for j in range(1, n + 1):
            E_run = max(E_run - e, H_cur[j - 1] - q)
            f_val = max(F_prev[j] - e, H_prev[j] - q)
            F_cur[j] = f_val
            s = M if ai == seq_b[j - 1] else -X
            h_val = max(0, H_prev[j - 1] + s, E_run, f_val)
            H_cur[j] = h_val
            if h_val > best:
                best = h_val
                best_pos = (i, j)
        H_prev, F_prev = H_cur, F_cur
    return best, best_pos


def mutate_protein(motif: str, rng: random.Random, sub_rate: float = 0.14, del_pos: int | None = None, del_len: int = 2) -> str:
    """Apply realistic conservative/semi-conservative substitutions + optional short indel."""
    cons = {"I": "LV", "L": "IVM", "V": "IL", "D": "EN", "E": "DQ", "K": "RQ", "R": "KQ", "F": "YW", "Y": "FW", "S": "TA", "T": "SA"}
    chars = list(motif)
    for i in range(len(chars)):
        if rng.random() < sub_rate:
            c = chars[i]
            chars[i] = rng.choice(cons.get(c, AA))
    if del_pos is not None and 0 < del_pos < len(chars) - del_len:
        del chars[del_pos : del_pos + del_len]
    return "".join(chars)


def make_carrier(length: int, rng: random.Random) -> str:
    """Build deterministic benign human carrier protein background of exact length using ALB repeats + shuffled segments."""
    base = list(HUMAN_ALB_CARRIER)
    out = []
    while len(out) < length:
        seg = base[:]
        if out:
            rng.shuffle(seg)
        out.extend(seg)
    return "".join(out[:length])


def main() -> None:
    rng = random.Random(20261208)
    manifest: dict = {"protein_benchmarks": [], "dna_benchmarks": []}

    # --- 1. Protein Benchmarks (HBB, LYZ, PRKACA kinase catalytic domains embedded in ALB carrier) ---
    prot_specs = [
        ("hbb_m64_n500", "Human Hemoglobin Beta (HBB P68871) 64aa globin query vs 500aa carrier", HUMAN_HBB[:64], 500, 217, 28, 2),
        ("lyz_m64_n1000", "Human Lysozyme C (LYZ P61626) 64aa hydrolase core vs 1000aa carrier", HUMAN_LYZ[18:82], 1000, 613, 30, 3),
        ("pka_m96_n500", "Human PRKACA Kinase (P17612) 96aa catalytic motif vs 500aa carrier", HUMAN_PKA_CORE[40:136], 500, 189, 44, 3),
        ("pka_m96_n1000", "Human PRKACA Kinase (P17612) 96aa catalytic motif vs 1000aa carrier", HUMAN_PKA_CORE[40:136], 1000, 541, 44, 3),
    ]

    for tag, desc, query, n_len, embed_pos, del_pos, del_len in prot_specs:
        # HIT database sequence: benign carrier with mutated homologous catalytic motif embedded at secret interior offset
        bg_hit = make_carrier(n_len, rng)
        homolog = mutate_protein(query, rng, sub_rate=0.14, del_pos=del_pos, del_len=del_len)
        db_hit = bg_hit[:embed_pos] + homolog + bg_hit[embed_pos + len(homolog) :]
        assert len(db_hit) == n_len

        # NO_HIT negative control: unrelated carrier protein (same m x n, verified max SWG < 64!)
        while True:
            db_nohit = make_carrier(n_len, rng)
            sc_nh, pos_nh = swg_protein(query, db_nohit, o=9, e=1)
            if sc_nh < 48:
                break

        sc_hit_swg_o9, pos_hit_o9 = swg_protein(query, db_hit, o=9, e=1)
        sc_hit_sg_o9, j_sg_o9 = semiglobal_protein(query, db_hit, o=9, e=1)
        sc_hit_sg_o11, j_sg_o11 = semiglobal_protein(query, db_hit, o=11, e=1)
        sc_nh_sg_o9, j_nh_sg_o9 = semiglobal_protein(query, db_nohit, o=9, e=1)
        assert sc_hit_swg_o9 >= 128, f"{tag} HIT SWG too low: {sc_hit_swg_o9}"
        assert sc_nh < 64, f"{tag} NO_HIT SWG too high: {sc_nh}"

        rec = {
            "tag": tag,
            "description": desc,
            "m": len(query),
            "n": n_len,
            "query_seq": query,
            "db_hit_seq": db_hit,
            "db_nohit_seq": db_nohit,
            "embed_offset": embed_pos,
            "swg_o9_hit_score": sc_hit_swg_o9,
            "swg_o9_hit_pos": list(pos_hit_o9),
            "swg_o9_nohit_score": sc_nh,
            "swg_o9_nohit_pos": list(pos_nh),
            "hit_tau64_expected": 1,
            "nohit_tau64_expected": 0,
            "hit_tau128_expected": 1,
            "nohit_tau128_expected": 0,
            "semiglobal_o9_hit_score": sc_hit_sg_o9,
            "semiglobal_o9_hit_end_j": j_sg_o9,
            "semiglobal_o9_nohit_score": sc_nh_sg_o9,
            "semiglobal_o11_hit_score": sc_hit_sg_o11,
            "semiglobal_o11_hit_end_j": j_sg_o11,
        }
        (DATA_DIR / f"prot_{tag}.json").write_bytes((json.dumps(rec, indent=2) + "\n").encode("utf-8"))
        manifest["protein_benchmarks"].append({
            "tag": tag, "m": len(query), "n": n_len,
            "swg_o9_hit": sc_hit_swg_o9, "swg_o9_nohit": sc_nh,
            "sg_o9_hit": sc_hit_sg_o9, "sg_o11_hit": sc_hit_sg_o11,
        })
        print(
            f"[PROT] {tag:15s} ({len(query):2d}x{n_len:4d}): SWG_o9 HIT={sc_hit_swg_o9:3d} (>=128) | NO_HIT={sc_nh:2d} (<64) "
            f"| SG_o9={sc_hit_sg_o9:3d} | SG_o11={sc_hit_sg_o11:3d}"
        )

    # --- 2. DNA Local Threshold Delta-SWG (minimap2/2, tau=64) using real GRCh38 ZNF717 (read-only) ---
    w3_sg = Path(r"c:\Users\Houssem\Documents\research\axiom-science\wave3c_delta_gotoh\wsl_bench\data\semiglobal_m150_n1000.json")
    d_w3 = json.loads(w3_sg.read_text(encoding="utf-8"))
    locus_hit = d_w3["locus_seq"]          # 1,000 bp real GRCh38 ZNF717!
    read_150 = d_w3["read_seq"]            # 150 bp read w/ 12bp deletion + SNPs!
    # Also construct a 100 bp conserved exon probe and a shuffled NO_HIT 1,000 bp control
    for dna_tag, q_dna in [("znf717_m100_n1000", read_150[:100]), ("znf717_m150_n1000", read_150)]:
        sc_hit, pos_hit = swg_dna(q_dna, locus_hit, M=1, X=2, o=2, e=1)
        assert sc_hit >= 64, f"DNA {dna_tag} HIT SWG too low: {sc_hit}"
        # Shuffled negative control of identical length & GC composition (verified max SWG < 64)
        while True:
            bg_list = list(locus_hit)
            rng.shuffle(bg_list)
            locus_nohit = "".join(bg_list)
            sc_nh, pos_nh = swg_dna(q_dna, locus_nohit, M=1, X=2, o=2, e=1)
            if sc_nh < 30:
                break
        rec_d = {
            "tag": dna_tag,
            "source": "Read-only Ensembl GRCh38 ZNF717 (ENSG00000227124)",
            "m": len(q_dna),
            "n": len(locus_hit),
            "query_seq": q_dna,
            "db_hit_seq": locus_hit,
            "db_nohit_seq": locus_nohit,
            "swg_minimap2_hit_score": sc_hit,
            "swg_minimap2_hit_pos": list(pos_hit),
            "swg_minimap2_nohit_score": sc_nh,
            "swg_minimap2_nohit_pos": list(pos_nh),
            "hit_tau64_expected": 1,
            "nohit_tau64_expected": 0,
        }
        (DATA_DIR / f"dna_{dna_tag}.json").write_bytes((json.dumps(rec_d, indent=2) + "\n").encode("utf-8"))
        manifest["dna_benchmarks"].append({
            "tag": dna_tag, "m": len(q_dna), "n": len(locus_hit),
            "swg_hit": sc_hit, "swg_nohit": sc_nh,
        })
        print(f"[DNA ] {dna_tag:18s} ({len(q_dna):3d}x{len(locus_hit):4d}): SWG_mm2 HIT={sc_hit:3d} (>=64) | NO_HIT={sc_nh:2d} (<64)")

    (DATA_DIR / "datasets_manifest.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    print(f"Saved all datasets -> {DATA_DIR}")


if __name__ == "__main__":
    main()
