#!/usr/bin/env python3
"""Generate the deterministic test corpus for imafft.

Sequences are simulated by evolving a random root sequence down a random
binary tree with substitutions and indels.  Everything is seeded, so running
this script again reproduces the same files byte for byte.

Usage: python3 -I tools/gen_testdata.py tests/data
"""
import os
import random
import sys

AA = "ARNDCQEGHILKMFPSTWYV"
# Rough background frequencies (Robinson & Robinson), same order as AA.
AA_FREQ = [7.8, 5.1, 4.5, 5.4, 1.9, 4.2, 6.3, 7.4, 2.3, 5.3,
           9.1, 5.7, 2.2, 3.9, 5.2, 7.1, 5.9, 1.3, 3.2, 6.6]
NT = "ACGT"


def rand_seq(rng, alpha, freq, n):
    return rng.choices(alpha, weights=freq, k=n)


def mutate(rng, seq, alpha, freq, sub, indel, maxindel):
    out = []
    i = 0
    while i < len(seq):
        r = rng.random()
        if r < indel / 2:                      # deletion
            i += rng.randint(1, maxindel)
            continue
        if r < indel:                          # insertion before this site
            out.extend(rand_seq(rng, alpha, freq, rng.randint(1, maxindel)))
        c = seq[i]
        if rng.random() < sub:
            c = rng.choices(alpha, weights=freq, k=1)[0]
        out.append(c)
        i += 1
    if not out:
        out = rand_seq(rng, alpha, freq, 1)
    return out


def evolve(rng, nseq, length, alpha, freq, sub, indel, maxindel=4):
    """Evolve nseq leaves from one root along a random binary tree."""
    root = rand_seq(rng, alpha, freq, length)
    pool = [root]
    while len(pool) < nseq:
        k = rng.randrange(len(pool))
        parent = pool.pop(k)
        for _ in range(2):
            pool.append(mutate(rng, parent, alpha, freq,
                               sub * rng.uniform(0.5, 1.5), indel, maxindel))
    pool = pool[:nseq]
    rng.shuffle(pool)
    return ["".join(s) for s in pool]


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def write_fasta(path, seqs, prefix="seq", names=None, width=60):
    with open(path, "w") as f:
        for i, s in enumerate(seqs):
            name = names[i] if names else f"{prefix}{i + 1}"
            f.write(f">{name}\n")
            for j in range(0, len(s), width):
                f.write(s[j:j + width] + "\n")


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    nt_freq = [1, 1, 1, 1]

    def ds(name, seed, *a, **kw):
        rng = random.Random(seed)
        return evolve(rng, *a, **kw)

    # --- protein -----------------------------------------------------------
    write_fasta(f"{outdir}/p_tiny.fa", ds("p_tiny", 1, 3, 60, AA, AA_FREQ, 0.15, 0.03))
    write_fasta(f"{outdir}/p_small.fa", ds("p_small", 2, 10, 150, AA, AA_FREQ, 0.20, 0.03))
    write_fasta(f"{outdir}/p_med.fa", ds("p_med", 3, 60, 300, AA, AA_FREQ, 0.25, 0.02))
    write_fasta(f"{outdir}/p_large.fa", ds("p_large", 4, 250, 220, AA, AA_FREQ, 0.25, 0.02))
    write_fasta(f"{outdir}/p_long.fa", ds("p_long", 5, 8, 3000, AA, AA_FREQ, 0.20, 0.01, 8))
    write_fasta(f"{outdir}/p_diverged.fa", ds("p_diverged", 6, 20, 200, AA, AA_FREQ, 0.45, 0.04, 6))

    # Sequences sharing a core domain but with unrelated, long flanks
    # (the case E-INS-i / --genafpair is designed for).
    rng = random.Random(7)
    core = evolve(rng, 12, 120, AA, AA_FREQ, 0.25, 0.02)
    flanked = []
    for c in core:
        left = "".join(rand_seq(rng, AA, AA_FREQ, rng.randint(0, 150)))
        right = "".join(rand_seq(rng, AA, AA_FREQ, rng.randint(0, 150)))
        flanked.append(left + c + right)
    write_fasta(f"{outdir}/p_flanked.fa", flanked)

    # --- nucleotide --------------------------------------------------------
    write_fasta(f"{outdir}/d_small.fa", ds("d_small", 11, 12, 400, NT, nt_freq, 0.15, 0.02))
    write_fasta(f"{outdir}/d_med.fa", ds("d_med", 12, 50, 600, NT, nt_freq, 0.20, 0.02))
    write_fasta(f"{outdir}/d_long.fa", ds("d_long", 13, 6, 6000, NT, nt_freq, 0.10, 0.005, 10))

    # Some sequences reverse-complemented, for --adjustdirection.
    rng = random.Random(14)
    seqs = evolve(rng, 15, 500, NT, nt_freq, 0.12, 0.02)
    seqs = [revcomp(s) if i % 4 == 3 else s for i, s in enumerate(seqs)]
    write_fasta(f"{outdir}/d_revcomp.fa", seqs)

    # RNA alphabet (U instead of T), lower case.
    rna = [s.replace("T", "U").lower()
           for s in ds("rna", 15, 8, 200, NT, nt_freq, 0.15, 0.02)]
    write_fasta(f"{outdir}/r_lower.fa", rna)

    # --- --add / --addfragments -------------------------------------------
    rng = random.Random(21)
    fam = evolve(rng, 24, 250, AA, AA_FREQ, 0.20, 0.02)
    write_fasta(f"{outdir}/add_base_unaligned.fa", fam[:18], prefix="base")
    write_fasta(f"{outdir}/add_new.fa", fam[18:], prefix="new")
    frags = []
    for s in fam[18:]:
        a = rng.randint(0, len(s) // 2)
        frags.append(s[a:a + rng.randint(40, 90)])
    write_fasta(f"{outdir}/add_frags.fa", frags, prefix="frag")

    # --- edge cases --------------------------------------------------------
    write_fasta(f"{outdir}/e_single.fa", ["MKTAYIAKQRQISFVKSHFSRQ"])
    write_fasta(f"{outdir}/e_identical.fa", ["MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"] * 4)
    write_fasta(f"{outdir}/e_short.fa", ["MKV", "MKTV", "KV", "MKAV", "MRV"])
    # Ambiguity codes, mixed case, pre-existing gaps, odd header text.
    write_fasta(f"{outdir}/e_messy.fa",
                ["mktAYIAKQRXQISFVKSHFSRQLEERLG", "MKT-AYIAKQRQIS--FVKSHFBSRQLEERLG",
                 "MKTAYIAKQRQISFVKZHFSRQLEE", "MKTAYIAKQRQISFVKSHFSRQ*LEERLGLIEV"],
                names=["first seq with spaces", "second|pipe|id", "third", "fourth; semi"])
    write_fasta(f"{outdir}/e_dna_ambig.fa",
                ["ACGTNNACGTRYACGTACGTACGT", "ACGTACGTACGTACGWACGTACGT",
                 "ACGTACGTACGTACGTACGTACGTACG", "acgtacgtnnnnacgtacgt"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "tests/data")
