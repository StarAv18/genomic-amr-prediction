"""Lightweight worker module for fast multi-process k=21 canonical MinHash sketching.

Kept intentionally free of pandas/scipy/Biopython imports so Windows ProcessPoolExecutor
worker processes start in milliseconds with minimal memory footprint.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np


_BASE_LUT = np.full(256, 255, dtype=np.uint8)
for _ch, _val in [(b"A", 0), (b"a", 0), (b"C", 1), (b"c", 1), (b"G", 2), (b"g", 2), (b"T", 3), (b"t", 3)]:
    _BASE_LUT[ord(_ch)] = _val

_RC4_LUT = np.zeros(256, dtype=np.uint8)
for _x in range(256):
    _b0, _b1, _b2, _b3 = (_x >> 6) & 3, (_x >> 4) & 3, (_x >> 2) & 3, _x & 3
    _RC4_LUT[_x] = ((3 - _b3) << 6) | ((3 - _b2) << 4) | ((3 - _b1) << 2) | (3 - _b0)


def splitmix64(arr: np.ndarray) -> np.ndarray:
    """Bijective 64-bit SplitMix64 hash mixer for vectorized uint64 arrays."""
    with np.errstate(over="ignore"):
        h = arr.astype(np.uint64, copy=True)
        h ^= h >> np.uint64(30)
        h *= np.uint64(0xBF58476D1CE4E5B9)
        h ^= h >> np.uint64(27)
        h *= np.uint64(0x94D049BB133111EB)
        h ^= h >> np.uint64(31)
    return h


def hash_canonical_kmers_in_sequence(
    seq_str: str,
    k: int = 21,
    sketch_cap: int | None = None,
) -> np.ndarray:
    """Return sorted unique 64-bit hashes of canonical k-mers in a DNA string."""
    n = len(seq_str)
    if n < k:
        return np.empty(0, dtype=np.uint64)

    arr = _BASE_LUT[np.frombuffer(seq_str.encode("ascii", errors="ignore"), dtype=np.uint8)]
    is_b = arr < 4
    m = n - k + 1
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(is_b, out=cs[1:])
    valid = (cs[k:] - cs[:m]) == k
    if not np.any(valid):
        return np.empty(0, dtype=np.uint64)

    b = np.where(is_b, arr, 0)
    if k == 21:
        q = (
            (b[:-3].astype(np.uint8) << 6)
            | (b[1:-2].astype(np.uint8) << 4)
            | (b[2:-1].astype(np.uint8) << 2)
            | b[3:]
        )
        qrc = _RC4_LUT[q]
        with np.errstate(over="ignore"):
            fwd = (
                (q[:m].astype(np.uint64) << np.uint64(34))
                | (q[4 : m + 4].astype(np.uint64) << np.uint64(26))
                | (q[8 : m + 8].astype(np.uint64) << np.uint64(18))
                | (q[12 : m + 12].astype(np.uint64) << np.uint64(10))
                | (q[16 : m + 16].astype(np.uint64) << np.uint64(2))
                | b[20 : m + 20].astype(np.uint64)
            )
            rc = (
                (qrc[17 : m + 17].astype(np.uint64) << np.uint64(34))
                | (qrc[13 : m + 13].astype(np.uint64) << np.uint64(26))
                | (qrc[9 : m + 9].astype(np.uint64) << np.uint64(18))
                | (qrc[5 : m + 5].astype(np.uint64) << np.uint64(10))
                | (qrc[1 : m + 1].astype(np.uint64) << np.uint64(2))
                | (3 - b[:m]).astype(np.uint64)
            )
            h = splitmix64(np.minimum(fwd[valid], rc[valid]))
    else:
        fwd = np.zeros(m, dtype=np.uint64)
        rc = np.zeros(m, dtype=np.uint64)
        b_u64 = b.astype(np.uint64)
        with np.errstate(over="ignore"):
            for offset in range(k):
                bu = b_u64[offset : m + offset]
                fwd = (fwd << np.uint64(2)) | bu
                rc |= (np.uint64(3) - bu) << np.uint64(2 * offset)
            h = splitmix64(np.minimum(fwd[valid], rc[valid]))

    if sketch_cap is not None and h.size > sketch_cap * 10:
        sub = h[h < np.uint64(1 << 54)]
        uniq_sub = np.unique(sub)
        if uniq_sub.size >= sketch_cap:
            return uniq_sub[:sketch_cap]

    uniq = np.unique(h)
    return uniq[:sketch_cap] if sketch_cap is not None else uniq


def compute_minhash_sketch_for_fasta(
    fasta_path: str | Path,
    k: int = 21,
    sketch_size: int = 1000,
) -> np.ndarray:
    """Compute sorted bottom-s canonical k-mer MinHash sketch for a FASTA (.fna/.fna.gz)."""
    p = Path(fasta_path)
    opener = gzip.open if p.name.endswith(".gz") else open
    contig_mins: list[np.ndarray] = []

    with opener(p, "rt", encoding="utf-8") as handle:
        cur: list[str] = []
        for line in handle:
            if line.startswith(">"):
                if cur:
                    hashes = hash_canonical_kmers_in_sequence("".join(cur), k=k, sketch_cap=sketch_size)
                    if hashes.size > 0:
                        contig_mins.append(hashes)
                    cur.clear()
            else:
                cur.append(line.strip())
        if cur:
            hashes = hash_canonical_kmers_in_sequence("".join(cur), k=k, sketch_cap=sketch_size)
            if hashes.size > 0:
                contig_mins.append(hashes)

    if not contig_mins:
        return np.empty(0, dtype=np.uint64)

    merged = np.unique(np.concatenate(contig_mins))
    return merged[:sketch_size]
