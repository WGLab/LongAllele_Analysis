"""The one-time repair for markers our own bug prevented from being written.

The gate this feeds is --resume-raw's trust rule, so the tool has to be at least
as suspicious as the gate: it establishes the fact the gate needs, and refuses
everything that is not the exact situation it was written for. Deleting the
manifest would also get past the gate, and would destroy the evidence the gate
exists to check -- these tests exist so the cheap wrong fix stays out.
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.s05_realize_reads import _ENGINE_DONE, _INV_MANIFEST  # noqa: E402
from simulation.tools.mark_engine_success import (  # noqa: E402
    evidence, repair)


def _dir(tmp, manifest=True, marker=False, log="Finish analysis\n",
         out="sim_reads.fa.fasta", content=">t\nACGT\n"):
    if manifest:
        open(os.path.join(tmp, _INV_MANIFEST), "w").write("{}")
    if marker:
        open(os.path.join(tmp, _ENGINE_DONE), "w").write("x\n")
    if log is not None:
        open(os.path.join(tmp, "isoseqsim.log"), "w").write(log)
    if out:
        open(os.path.join(tmp, out), "w").write(content)
    return tmp


def test_the_exact_situation_is_accepted():
    with tempfile.TemporaryDirectory() as tmp:
        ok, found = evidence(_dir(tmp))
        assert ok, found
        path = repair(tmp)
        body = open(path).read()
        assert "RECONSTRUCTED" in body and "Finish analysis" in body
        # the marker records WHY it exists; a later reader must not mistake it
        # for one the engine's own run produced
        assert "engine log contains" in body


def test_it_refuses_when_the_engine_did_not_say_it_finished():
    """The whole claim is 'the engine completed'. Without the engine's own line
    saying so, this tool would be taking the operator's word for it."""
    with tempfile.TemporaryDirectory() as tmp:
        ok, found = evidence(_dir(tmp, log="Traceback: killed\n"))
        assert not ok
        assert any("finished" in what for good, what in found if not good)


def test_it_refuses_a_truncated_or_missing_output():
    with tempfile.TemporaryDirectory() as tmp:
        ok, _ = evidence(_dir(tmp, content=""))
        assert not ok
    with tempfile.TemporaryDirectory() as tmp:
        ok, _ = evidence(_dir(tmp, out=None))
        assert not ok


def test_it_refuses_a_dir_with_no_manifest():
    """No manifest is the 'legacy raw' case, which resume already handles on its
    own terms. Writing a marker there would grant it a completion guarantee the
    evidence does not support."""
    with tempfile.TemporaryDirectory() as tmp:
        ok, _ = evidence(_dir(tmp, manifest=False))
        assert not ok


def test_it_refuses_when_the_marker_is_already_there():
    with tempfile.TemporaryDirectory() as tmp:
        ok, _ = evidence(_dir(tmp, marker=True))
        assert not ok


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn(); print(f"ok {name}")
