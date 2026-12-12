"""Version stamps — make a spec/contract/code divergence announce itself.

老板 2026-09-02 (verbatim): 「一个只能靠人记得去对的东西，早晚会错位。⇒ 让它错
位时【自己响】。」

Three documents have to agree before the ASTU arm may run, and the ring has to
close all the way round:

    ASTU_ARM_SPEC.md : VERSION            ==  contract : IMPLEMENTS_DESIGN
    contract         : VERSION            ==  code     : IMPLEMENTS_SPEC

⚠️ The second line alone is what the first version of this gate checked, and it
let the SPEC run to v7 while the contract sat at v5 — two versions apart, with
nothing saying so, because the SPEC was not in the ring at all (snow 2026-09-02).

    ⭐ A gate meant to stop two things diverging, wired to only one of them, is
      stopping something else.

The contract DECLARES which design version it implements rather than sharing one
number with it: the SPEC changes more often, and demanding one number would force
a stream of meaningless contract bumps (snow's preference, adopted).

⛔ The constants below are the single place the code states what it implements.
Nothing else may hard-code a version string.
"""

import os
import re

# What this checkout implements. Bump together with the documents, never alone.
IMPLEMENTS_SPEC = "v13"      # revision/specs/ASTU_ARM_IO_CONTRACT.md : VERSION
IMPLEMENTS_DESIGN = "v11"    # revision/design/ASTU_ARM_SPEC.md        : VERSION

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONTRACT_PATH = os.path.join(REPO_ROOT, "revision", "specs", "ASTU_ARM_IO_CONTRACT.md")
DESIGN_PATH = os.path.join(REPO_ROOT, "revision", "design", "ASTU_ARM_SPEC.md")

# The ACTV arm's own ring (same mechanism, its own three documents) — the
# ct_e entry gate closes THIS ring, ⛔ not the ASTU one: a gate wired to the
# wrong arm's documents is "stopping something else" (the header's lesson).
ACTV_IMPLEMENTS_SPEC = "v1-draft5"   # revision/specs/ACTV_SIM_IO_CONTRACT.md : VERSION
ACTV_IMPLEMENTS_DESIGN = "v1.1"      # revision/specs/ACTV_SIM_DESIGN.md      : VERSION
ACTV_CONTRACT_PATH = os.path.join(REPO_ROOT, "revision", "specs",
                                  "ACTV_SIM_IO_CONTRACT.md")
ACTV_DESIGN_PATH = os.path.join(REPO_ROOT, "revision", "specs",
                                "ACTV_SIM_DESIGN.md")

# `VERSION: v8` / `IMPLEMENTS_DESIGN: v8`, anywhere in the header, ** allowed
_KEY = r"^\**{key}\**\s*:\s*\**\s*(v[0-9A-Za-z.\-]+)"
_HEADER_LINES = 40


def read_stamp(path, key):
    """The `key: value` stamp from a document's header, or None.

    ⛔ Header only. A version string quoted deeper in the file — in a changelog
    row, or in prose about an older version — is not the document's own stamp,
    and matching it would make the gate agree with history instead of with the
    document.
    """
    if not os.path.exists(path):
        return None
    pat = re.compile(_KEY.format(key=re.escape(key)))
    with open(path, encoding="utf-8") as fh:
        for i, line in enumerate(fh):
            if i >= _HEADER_LINES:
                break
            m = pat.match(line.strip())
            if m:
                return m.group(1)
    return None


def check_version_ring(contract_path=None, design_path=None,
                       implements_spec=None, implements_design=None):
    """Return the four stamps and every disagreement between them.

    Returns (ok, report). ⛔ A stamp that cannot be READ counts as a
    disagreement, not as a pass: the whole point is that the gate is the only
    thing standing between an edited document and code that has not followed it,
    so "I could not tell" must never be spelled the same way as "they match".
    """
    contract_path = contract_path or CONTRACT_PATH
    design_path = design_path or DESIGN_PATH
    code_spec = implements_spec or IMPLEMENTS_SPEC
    code_design = implements_design or IMPLEMENTS_DESIGN

    doc_contract = read_stamp(contract_path, "VERSION")
    doc_contract_design = read_stamp(contract_path, "IMPLEMENTS_DESIGN")
    doc_design = read_stamp(design_path, "VERSION")

    problems = []
    for label, value, where in (
            ("contract VERSION", doc_contract, contract_path),
            ("contract IMPLEMENTS_DESIGN", doc_contract_design, contract_path),
            ("design VERSION", doc_design, design_path)):
        if value is None:
            problems.append(f"could not read {label} from {where}")
    if doc_design is not None and doc_contract_design is not None \
            and doc_design != doc_contract_design:
        problems.append(
            f"design VERSION {doc_design} != contract IMPLEMENTS_DESIGN "
            f"{doc_contract_design} — the contract was written against a "
            f"different design version than the one on disk")
    if doc_contract is not None and doc_contract != code_spec:
        problems.append(
            f"contract VERSION {doc_contract} != code IMPLEMENTS_SPEC "
            f"{code_spec} — the code has not followed the contract")
    # ⛔ Unconditional. The first version guarded this with
    # `code_design != code_spec` — but the two code constants are EQUAL in the
    # normal state, so the whole comparison was dead code: the constant added to
    # keep a third party in the ring did nothing precisely when everything
    # looked fine, which is when a divergence needs catching (snow 2026-09-02,
    # the fourth wiring he tried — the other three refused correctly).
    if doc_contract_design is not None and code_design != doc_contract_design:
        problems.append(
            f"code IMPLEMENTS_DESIGN {code_design} != contract "
            f"IMPLEMENTS_DESIGN {doc_contract_design}")

    return not problems, {
        "design_VERSION": doc_design,
        "contract_VERSION": doc_contract,
        "contract_IMPLEMENTS_DESIGN": doc_contract_design,
        "code_IMPLEMENTS_SPEC": code_spec,
        "code_IMPLEMENTS_DESIGN": code_design,
        "problems": problems,
    }


def assert_version_ring(stream=None, **kw):
    """Print the ring and exit non-zero if it does not close.

    Printed on every run, ⛔ not only on failure: 老板 asked for the stamp to be
    visible ("跑起来打印出来"), and a line that appears only when something is
    wrong cannot be used to answer "which version did that run implement?" after
    the fact.
    """
    import sys
    out = stream or sys.stderr
    ok, rep = check_version_ring(**kw)
    print(f"[version] design {rep['design_VERSION']} | contract "
          f"{rep['contract_VERSION']} (implements design "
          f"{rep['contract_IMPLEMENTS_DESIGN']}) | code implements "
          f"{rep['code_IMPLEMENTS_SPEC']}", file=out)
    if not ok:
        print("⛔ VERSION RING DOES NOT CLOSE — refusing to run:", file=out)
        for p in rep["problems"]:
            print(f"     - {p}", file=out)
        print("   Fix the stamps, ⛔ do not bypass. A run whose code and "
              "contract disagree produces artifacts nobody can attribute.",
              file=out)
        raise SystemExit(6)
    return rep
