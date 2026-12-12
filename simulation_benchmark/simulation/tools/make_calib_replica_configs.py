"""Trap-calibration replica configs (option 甲 — whole-tree reseeding).

老板 2026-09-08 (verbatim):「我现在觉得我们定cutoff，是不是应该在陷阱数据设置
cutoff」+「和现在一样。astu那侧就让alpha=.5。…intrinsically就是balance」.
yuyu's ruling: three INDEPENDENT replicates per zero-effect recipe — the
whole tree reseeded (genes redrawn: replicate traps must be NEW genes), the
recipe untouched. His acceptance criterion, enforced forever by
test_calib_replica_configs.py: apart from meta.master_seed (+ the
ratification key the seed gate demands) — and, for the astu configs, the
astu_arm fingerprint block, which by I1's own semantics must point at the
REPLICA's manifest and cannot exist before that replica's s03 runs — the
replica configs are byte-level-content-equal to the current base configs.

    python -m simulation.tools.make_calib_replica_configs

Seeds (engineering, xiaoxiong+baizhantang per the order): s2=43 s3=44 s4=45,
same value for both trees of one replicate (they already share 42 today).
Output roots are CLI-level (e.g. natural_v1_s2/), not config content.
"""
import os
import re
import sys

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SIM_DIR = os.path.join(_REPO, "simulation")
SEEDS = {"s2": 43, "s3": 44, "s4": 45}
RATIFICATION = ("trap-calibration replicate (老板 2026-09-08 "
                "「在陷阱数据设置cutoff」; yuyu option-甲 ruling same day)")


def build_replica(base_text, seed, is_astu):
    out, n = re.subn(
        r"(\n\s*master_seed:\s*)42([^\n]*)",
        rf"\g<1>{seed}   # replicate seed — see seed_ratification"
        rf"\n  seed_ratification: \"{RATIFICATION}\"",
        base_text, count=1)
    if n != 1:
        raise SystemExit("⛔ master_seed: 42 line not found in base config")
    if is_astu:
        # I1: the astu tree must fingerprint the manifest it actually reuses —
        # the REPLICA's, which does not exist until its s03 runs. FILL_ME
        # refuses to run until baizhantang fills both (the ACTV pattern).
        out, n = re.subn(r"(\n\s*manifest_path:\s*)\S[^\n]*",
                         r"\g<1>FILL_ME_replica_manifest_path", out, count=1)
        if n != 1:
            raise SystemExit("⛔ astu_arm.manifest_path line not found")
        out, n = re.subn(r"(\n\s*manifest_md5:\s*)\S[^\n]*",
                         r"\g<1>FILL_ME_replica_manifest_md5", out, count=1)
        if n != 1:
            raise SystemExit("⛔ astu_arm.manifest_md5 line not found")
    return out


def main():
    for base_name, prefix, is_astu in (
            ("sim_config.yaml", "sim_config", False),
            ("sim_config_astu.yaml", "sim_config_astu", True)):
        base = open(os.path.join(SIM_DIR, base_name)).read()
        for tag, seed in SEEDS.items():
            path = os.path.join(SIM_DIR, f"{prefix}_{tag}.yaml")
            with open(path, "w") as f:
                f.write(build_replica(base, seed, is_astu))
            print(f"[calib] {path}: master_seed={seed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
