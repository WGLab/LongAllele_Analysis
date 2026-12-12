"""Reconstruct an engine_success.marker that our own bug prevented from being written.

    python3 simulation/tools/mark_engine_success.py --invdir <dir> [--apply]

WHY THIS EXISTS
--resume-raw trusts a raw engine directory when the invocation manifest matches
AND engine_success.marker is present; manifest-without-marker is refused as "the
engine run was interrupted or failed". Until 2026-08-30 the IsoSeqSim path wrote
that marker AFTER checking the output filename, and the filename we checked for
was one the engine never uses (it appends its own extension). So the check raised
on a name only we had got wrong, and three finished 25GB runs were left looking
interrupted. The refusal was correct given what it could see; what it could see
was wrong.

WHY NOT JUST DELETE THE MANIFEST
That makes the directory look "legacy" and slips past the check. It works, and it
is the wrong move: the manifest is the evidence that the inputs match this
request, so deleting it to get past a gate destroys the thing the gate is for.
Establish the fact the gate needs instead, and leave a record of having done so.

WHAT THIS REFUSES
Everything except the exact situation above. It does not take the operator's word
for completion: the engine's own log must show its completion line, the output
must exist and be non-empty, the manifest must be present, and the marker must be
absent. Any of those failing is a directory this tool has nothing to say about.
"""
import argparse
import getpass
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.s05_realize_reads import (  # noqa: E402
    _ENGINE_DONE, _INV_MANIFEST, _resolve_engine_fasta)

# (log file, the line that engine prints when it finishes, output resolver)
ENGINES = {
    "IsoSeqSim-bulk": ("isoseqsim.log", "Finish analysis",
                       lambda d: _resolve_engine_fasta(
                           os.path.join(d, "sim_reads.fa"))),
}


def evidence(invdir, engine="IsoSeqSim-bulk"):
    """Return (ok, findings). `findings` lists every condition and its verdict,
    so a refusal says which one failed rather than just 'no'."""
    log_name, done_line, resolve = ENGINES[engine]
    man = os.path.join(invdir, _INV_MANIFEST)
    marker = os.path.join(invdir, _ENGINE_DONE)
    log = os.path.join(invdir, log_name)
    out = resolve(invdir)
    found = []

    found.append((os.path.isfile(man), f"invocation manifest present ({man})"))
    found.append((not os.path.isfile(marker),
                  f"marker absent — nothing to repair if it is already there"))
    found.append((os.path.isfile(log), f"engine log present ({log_name})"))
    n_done = 0
    if os.path.isfile(log):
        with open(log, errors="replace") as fh:
            n_done = sum(1 for line in fh if done_line in line)
    found.append((n_done > 0,
                  f"engine log says it finished ({done_line!r} x{n_done})"))
    size = os.path.getsize(out) if out else 0
    found.append((size > 0,
                  f"output present and non-empty ({out or '<none>'}, "
                  f"{size / 1e9:.2f} GB)"))
    return all(ok for ok, _ in found), found


def repair(invdir, engine="IsoSeqSim-bulk"):
    """Write the marker, recording that it was reconstructed and on what."""
    _, done_line, resolve = ENGINES[engine]
    out = resolve(invdir)
    with open(os.path.join(invdir, _ENGINE_DONE), "w") as mk:
        mk.write(
            f"{engine}\n"
            f"# RECONSTRUCTED by simulation/tools/mark_engine_success.py\n"
            f"# The engine finished; our own output-name check raised before the\n"
            f"# marker was written (fixed 2026-08-30). Evidence at repair time:\n"
            f"#   engine log contains {done_line!r}\n"
            f"#   output {os.path.basename(out)} "
            f"{os.path.getsize(out)} bytes\n"
            f"# by {getpass.getuser()}\n")
    return os.path.join(invdir, _ENGINE_DONE)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--invdir", required=True)
    ap.add_argument("--engine", default="IsoSeqSim-bulk", choices=sorted(ENGINES))
    ap.add_argument("--apply", action="store_true",
                    help="without this nothing is written; the evidence is "
                         "printed and the exit code says whether it would")
    a = ap.parse_args(argv)
    ok, found = evidence(a.invdir, a.engine)
    for good, what in found:
        print(f"  [{'ok ' if good else 'NO '}] {what}")
    if not ok:
        print("\nrefusing: this is not the situation this tool repairs")
        return 1
    if not a.apply:
        print("\nwould write the marker; re-run with --apply")
        return 0
    print(f"\nwrote {repair(a.invdir, a.engine)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
