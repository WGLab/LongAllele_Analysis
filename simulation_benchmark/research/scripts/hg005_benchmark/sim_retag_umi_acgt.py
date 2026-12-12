"""RETIRED for new simulation output (2026-08-29).

S5 now emits ACGT UMIs directly (simulation/s05_realize_reads.make_umi, base-4
over ACGT, injective, with decode_umi as its inverse), so there is nothing left
to rewrite. Rewriting tags after the fact fixed one path and left every other
path producing the same unusable UMIs -- including the simulation pipeline
itself, which is where it was needed.

Kept and still runnable for BAMs generated BEFORE that change, whose UB tags are
base-32. Do not point it at output from the current S5: the tags are already
bases, and decoding them under the old alphabet would not mean anything.

"""
#!/usr/bin/env python
"""Re-tag sim BAM: rewrite UB (UMI) tag from the base-32 molecule ID → ACGT string.

Root cause: sim UB tags are base-32 IDs (e.g. AAAA5DKRN3T6) carrying non-ACGT chars →
SCOTCH detect_poly does Seq(umi).reverse_complement() → Biopython 'Mixed RNA/DNA found'
crash. ACGT UMIs fix SCOTCH + any UMI-processing tool (老板 8-28).

ENCODING (xiaoxiong review 8-28): the sim's make_umi() is deliberately COLLISION-FREE
(base-32 of platform_ordinal*_SERIAL_SPACE + molecule serial, with a range assert —
Codex-③ SF4). A blake2b→16-char hash would throw that property away: 16 ACGT chars hold
only 32 bits, so 8M molecules per run collide ~7.5k times (0.094%, measured). Instead we
DECODE the original ID and re-encode it injectively:

    v = (platform_ordinal << 30) | molecule_serial     →  base-4 → 16 ACGT chars

which is collision-free for serial < 2^30 (1.07e9 ≫ the ~8e6 molecules per run), still
16 chars, still deterministic, and additionally REVERSIBLE (decode_acgt_umi recovers
platform + serial from a BAM record — handy for sim debugging). Anything that fails to
decode (unexpected alphabet / serial out of range) falls back to the blake2b hash and is
counted, so a malformed input can never silently masquerade as a valid molecule id.

CB, sequences and all other tags are untouched.
Usage: python sim_retag_umi_acgt.py <in.bam> <out.bam>   (then: samtools index <out.bam>)
"""
import sys, hashlib, pysam

B2A = "ACGT"
_B32 = "ABCDEFGHIJKLMNOPQRSTUVWXYZ234567"      # simulation.s05_realize_reads._B32


def refuse_if_already_acgt(umi):
    """Refuse a UMI that S5 already emitted as bases.

    Marking this script retired in its docstring is not a guard. A current
    16-base ACGT UMI is ALSO a valid base-32 string -- A, C, G and T are all in
    that alphabet -- so pointing this at new output would decode it under the
    wrong alphabet and rewrite a correct tag into a meaningless one, with
    nothing raising. The shapes are distinguishable: legacy tags are 12
    characters, current ones are 16 and contain only ACGT.
    """
    if len(umi) == 16 and set(umi) <= set("ACGT"):
        raise SystemExit(
            f"UB tag {umi!r} is already a 16-base ACGT UMI — this BAM came from "
            f"the current S5, which emits bases directly. Re-tagging it would "
            f"decode a correct tag under the retired base-32 alphabet and "
            f"replace it with a meaningless one. Nothing to do here.")
_B32_IDX = {c: i for i, c in enumerate(_B32)}
_SERIAL_SPACE = 10 ** 12                        # ._SERIAL_SPACE
_SERIAL_BITS = 30                               # 2^30 = 1.07e9 >> molecules per run
_NCHAR = 16


def _encode_acgt(v, nchar=_NCHAR):
    return "".join(B2A[(v >> (2 * i)) & 3] for i in range(nchar))


def umi_hash_acgt(u, nchar=_NCHAR):
    """Fallback for undecodable ids: deterministic but NOT collision-free."""
    bits = int.from_bytes(hashlib.blake2b(u.encode(), digest_size=8).digest(), 'big')
    return _encode_acgt(bits, nchar)


def umi_to_acgt(u):
    """(acgt_umi, decoded) — decoded=False means the hash fallback was used."""
    v = 0
    for ch in u:
        idx = _B32_IDX.get(ch)
        if idx is None:
            return umi_hash_acgt(u), False
        v = v * 32 + idx
    ordinal, serial = divmod(v, _SERIAL_SPACE)
    if serial >= (1 << _SERIAL_BITS) or ordinal >= 4:
        return umi_hash_acgt(u), False
    return _encode_acgt((ordinal << _SERIAL_BITS) | serial), True


def decode_acgt_umi(a):
    """Inverse of the injective branch → (platform_ordinal, molecule_serial)."""
    v = 0
    for i, ch in enumerate(a):
        v |= B2A.index(ch) << (2 * i)
    return v >> _SERIAL_BITS, v & ((1 << _SERIAL_BITS) - 1)


def main():
    inb, outb = sys.argv[1], sys.argv[2]
    n = changed = fallback = 0
    with pysam.AlignmentFile(inb, "rb") as fi:
        header = fi.header.to_dict()
        header.setdefault('PG', []).append({
            'ID': 'sim_retag_umi_acgt', 'PN': 'sim_retag_umi_acgt.py',
            'CL': ' '.join(sys.argv), 'DS': 'UB base32 molecule id -> injective ACGT'})
        with pysam.AlignmentFile(outb, "wb", header=header) as fo:
            for r in fi:
                n += 1
                try:
                    ub = str(r.get_tag("UB"))
                except KeyError:
                    fo.write(r)
                    continue
                refuse_if_already_acgt(ub)      # a guard, not a docstring
                acgt, ok = umi_to_acgt(ub)
                r.set_tag("UB", acgt, "Z")
                changed += 1
                fallback += (not ok)
                fo.write(r)
    print(f"  {inb}: {n} reads, {changed} UB re-tagged → ACGT "
          f"({fallback} hash-fallback)", file=sys.stderr)
    if fallback:
        print(f"  WARNING: {fallback} UB tags were not decodable molecule ids "
              f"(hashed, collisions possible)", file=sys.stderr)


if __name__ == "__main__":
    main()
