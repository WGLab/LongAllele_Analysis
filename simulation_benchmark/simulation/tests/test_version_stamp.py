"""The version ring must close, and must REFUSE when it does not.

掌柜 2026-09-02 asked for this one first, because it is one of the two things
snow marked "not passed, merely not blocked" — he cannot try it until the
symbols exist.

The tests he asked for, in his words: 「故意把代码的 `IMPLEMENTS_SPEC` 改错一位，
它必须退出。」 — plus the failure that motivated the third stamp: the SPEC
running ahead while nothing said so.
"""
import os

import pytest

from simulation.common import version_stamp as vs

CONTRACT = """# contract
```
VERSION: {contract}
IMPLEMENTS_DESIGN: {implements}
```
body
"""
DESIGN = """# 🔒 design (**{design}**)

**VERSION: {design}**
body
"""


def _docs(tmp_path, contract="v8", implements="v8", design="v8"):
    c = tmp_path / "contract.md"
    d = tmp_path / "design.md"
    c.write_text(CONTRACT.format(contract=contract, implements=implements),
                 encoding="utf-8")
    d.write_text(DESIGN.format(design=design), encoding="utf-8")
    return str(c), str(d)


def test_the_real_repo_ring_closes():
    """⛔ Not a tautology: it reads the two documents on disk and compares them
    with the constants in the code. It is the check that will actually run."""
    ok, rep = vs.check_version_ring()
    assert ok, rep["problems"]
    assert rep["design_VERSION"] and rep["contract_VERSION"]


def test_one_wrong_digit_in_the_code_stamp_refuses(tmp_path):
    """掌柜's own acceptance test, verbatim: change one digit, it must exit."""
    c, d = _docs(tmp_path)
    ok, rep = vs.check_version_ring(c, d, implements_spec="v9",
                                    implements_design="v8")
    assert not ok
    assert any("has not followed the contract" in p for p in rep["problems"])
    with pytest.raises(SystemExit) as e:
        vs.assert_version_ring(contract_path=c, design_path=d,
                               implements_spec="v9", implements_design="v8")
    assert e.value.code == 6


def test_the_spec_running_ahead_is_caught(tmp_path):
    """The failure that put the SPEC in the ring at all: it reached v7 while the
    contract sat at v5, two versions apart, and NOTHING said so, because the old
    gate compared only code against contract (snow 2026-09-02)."""
    c, d = _docs(tmp_path, contract="v5", implements="v5", design="v7")
    ok, rep = vs.check_version_ring(c, d, implements_spec="v5",
                                    implements_design="v5")
    assert not ok
    assert any("different design version" in p for p in rep["problems"])


def test_an_unreadable_stamp_is_a_failure_not_a_pass(tmp_path):
    """⛔ "I could not tell" must not be spelled the same way as "they match" —
    the gate is the only thing between an edited document and code that has not
    followed it."""
    c, d = _docs(tmp_path)
    os.remove(d)
    ok, rep = vs.check_version_ring(c, d)
    assert not ok
    assert any("could not read design VERSION" in p for p in rep["problems"])


def test_a_version_quoted_deep_in_the_file_is_not_the_stamp(tmp_path):
    """A changelog row naming an old version must not be mistaken for the
    document's own stamp — that would make the gate agree with history."""
    c, d = _docs(tmp_path, design="v8")
    with open(d, "a", encoding="utf-8") as fh:
        fh.write("\n" * 60 + "VERSION: v2\n")   # an old row, far below
    assert vs.read_stamp(d, "VERSION") == "v8"


def test_the_ring_prints_itself_on_success_too(tmp_path, capsys):
    """老板: 「跑起来打印出来」. A line that appears only on failure cannot answer
    "which version did that run implement?" afterwards."""
    import io
    c, d = _docs(tmp_path)
    buf = io.StringIO()
    vs.assert_version_ring(stream=buf, contract_path=c, design_path=d,
                           implements_spec="v8", implements_design="v8")
    assert "[version] design v8 | contract v8" in buf.getvalue()
