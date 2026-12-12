"""Hierarchical deterministic RNG (ROADMAP §0.4).

One master seed (config meta.master_seed = 42) → independent child streams addressed
by a stable string path, e.g. rng(cfg, "s4", "a30", "gene_block", "17").

Rules:
- Streams are keyed per (stage, run, block) — NEVER per platform (D13: platforms
  share one molecule world; platform enters only at engine realization, which has
  its own recorded engine seed).
- Same (master_seed, path) → byte-identical stream across sessions and machines
  (sha256-based entropy, no Python hash randomization involved).
"""

import hashlib

import numpy as np


def _path_entropy(path_parts):
    ent = []
    for part in path_parts:
        digest = hashlib.sha256(str(part).encode("utf-8")).digest()
        ent.append(int.from_bytes(digest[:8], "little"))
    return ent


def child_seed_sequence(master_seed, *path):
    """Stable SeedSequence for a string path under the master seed."""
    if not path:
        raise ValueError("path required — do not draw from the bare master seed")
    return np.random.SeedSequence(entropy=[int(master_seed)] + _path_entropy(path))


def child_rng(master_seed, *path):
    """np.random.Generator for a string path under the master seed."""
    return np.random.default_rng(child_seed_sequence(master_seed, *path))


def engine_seed(master_seed, *path):
    """31-bit integer seed for external engines (NanoSim/IsoSeqSim CLIs);
    recorded in provenance by the caller."""
    return int(child_seed_sequence(master_seed, *path).generate_state(1)[0] % (2**31 - 1))
