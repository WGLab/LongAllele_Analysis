

def test_a_natural_arm_manifest_is_refused_not_graded():
    """Fourteen of these checks are F-vs-P comparisons. On a manifest whose only
    arm is R they compare an empty frame with an empty frame and report equal --
    fourteen greens having examined nothing. 老板 2026-08-30 named this exact
    trap when she asked for the knob: 一个永远不红的检查等于没有.

    Written as the tool refusing rather than the caller remembering not to call
    it: the caller who forgets is precisely the situation the check exists for.
    """
    import pandas as _pd
    import pytest as _pt
    from simulation.tools.check_paired_panels import check as _check
    nat = _pd.DataFrame({"panel": ["R", "R"], "gene_id": ["g1", "g2"]})
    with _pt.raises(ValueError, match="grades the PAIRED arms"):
        _check(nat)
    # and a manifest that MIXES arms is refused too -- that is a broken file,
    # not a mode
    mixed = _pd.DataFrame({"panel": ["F", "P", "R"],
                           "gene_id": ["g1", "g1", "g2"]})
    with _pt.raises(ValueError, match="grades the PAIRED arms"):
        _check(mixed)


def _natural_manifest():
    import json as _j
    import pandas as pd
    iso = _j.dumps([{"id": "t1", "covers_het_snv": 1, "p": 0.6},
                    {"id": "t2", "covers_het_snv": 0, "p": 0.4}])
    return pd.DataFrame([dict(
        gene_id="g1", panel="R", stratum_snv="1", stratum_depth="mid", K_g=2,
        isoform_set=iso, p_g=_j.dumps([0.6, 0.4]), assigned_e=0.0, s_g=1,
        delta_g=0.0, p_hapA=_j.dumps([0.6, 0.4]), p_hapB=_j.dumps([0.6, 0.4]),
        rho_g=0.02, t_assigned=float("nan"), v_g=_j.dumps([1.0, -0.3]),
        e_g_ph=0.0, k_star="t1", k_star_covers_het_snv=1,
        structural_unphasable_frac_A=0.4, structural_unphasable_frac_B=0.4,
        n_g_real=400.0, n_g_sim=None)])


def test_the_natural_arm_gets_the_checks_that_apply_and_names_the_ones_that_do_not():
    """A knob switched off takes its checks with it and nothing announces the
    loss (yuyu 2026-08-30). Before this, a natural manifest got ZERO acceptance
    checks and no line said so -- which reads as "there was nothing to check".

    The checks that survive are the ones about a row being internally
    consistent; what does not survive is every comparison BETWEEN the two arms.
    """
    from simulation.tools.check_paired_panels import check_natural, _PAIRED_ONLY
    results, diag = check_natural(_natural_manifest())
    ids = [cid for cid, _, _ in results]
    assert 14 in ids, "the defining identity applies to any arm and must run"
    assert "10'" in ids, ("10' recomputes the unphasable fractions from p_g/v/"
                          "delta and never touches t -- it is arm-agnostic and "
                          "was dropped once because its NAME sounded paired")
    assert all(ok for cid, ok, _ in results if ok is not None)
    # R1 without counts must be NOT EVALUATED, never a pass: the only thing it
    # could compare inside the manifest is another copy of the same variable
    assert dict((r[0], r[1]) for r in results)["R1"] is None
    # and the ones that cannot run are named, not merely absent
    assert set(diag["not_evaluated"]) == {str(k) for k in _PAIRED_ONLY}
    assert "10'" not in diag["not_evaluated"]
    assert 1 not in ids and 8 not in ids


def test_R1_needs_an_independent_source_to_be_able_to_fail():
    """s03 writes p_g and isoform_set[*].p from the same variable one line
    apart, so comparing them cannot fail: apply block_scale to R by accident and
    both copies carry the scaled vector, the sum is still 1, green. F9.6b, in my
    own tool (Codex 2026-08-30)."""
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()
    counts = {("g1", "t1"): 60.0, ("g1", "t2"): 40.0}
    assert dict((r[0], r[1]) for r in check_natural(m, counts)[0])["R1"] is True
    # the failure the manifest-internal version could not see: BOTH copies
    # scaled together, still summing to 1
    import json as _j
    m2 = _natural_manifest()
    m2.loc[0, "p_g"] = _j.dumps([0.8, 0.2])
    m2.loc[0, "isoform_set"] = _j.dumps(
        [{"id": "t1", "covers_het_snv": 1, "p": 0.8},
         {"id": "t2", "covers_het_snv": 0, "p": 0.2}])
    assert dict((r[0], r[1]) for r in check_natural(m2, counts)[0])["R1"] is False
    # a counts file from a different batch is refused, not tolerated
    import pytest
    with pytest.raises(ValueError, match="not the same batch"):
        check_natural(m, {("g1", "t1"): 60.0})


def test_the_null_must_equal_the_baseline_not_merely_itself():
    """Two identical but arbitrary vectors satisfy "no difference between
    haplotypes", and #14 sees a zero log ratio -- so a null run could carry a
    composition that is not the baseline at all and everything would pass."""
    import json as _j
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()                       # assigned_e == 0
    m.loc[0, "p_hapA"] = _j.dumps([0.3, 0.7])
    m.loc[0, "p_hapB"] = _j.dumps([0.3, 0.7])     # equal to each other, not to p_g
    res = dict((r[0], r[1]) for r in check_natural(m)[0])
    assert res[13] is False and res[14] is True   # 14 cannot see this


def test_e_g_ph_is_checked_per_row_not_by_counting_nans():
    """Equal totals pass a manifest that puts the NaN on the wrong gene."""
    import json as _j
    from simulation.tools.check_paired_panels import check_natural
    import pandas as pd
    a = _natural_manifest().iloc[0].to_dict()
    b = dict(a, gene_id="g2",
             isoform_set=_j.dumps([{"id": "t1", "covers_het_snv": 0, "p": 0.6},
                                   {"id": "t2", "covers_het_snv": 0, "p": 0.4}]))
    a["e_g_ph"] = float("nan")     # has a marker, but null
    b["e_g_ph"] = 0.25             # has none, but set
    m = pd.DataFrame([a, b])       # one NaN, one unphasable gene: totals match
    assert dict((r[0], r[1]) for r in check_natural(m)[0])[12] is False


def test_an_infinite_effect_is_not_a_null(monkeypatch):
    """inf is not NaN, so an isna() check would call it present and fine."""
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()
    m.loc[0, "e_g_ph"] = float("inf")
    assert dict((r[0], r[1]) for r in check_natural(m)[0])[12] is False


def test_corrupt_unphasable_fractions_are_caught_on_a_natural_manifest():
    """The check that was dropped. Nothing else here reads frac_A/B."""
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()
    m.loc[0, "structural_unphasable_frac_A"] = 0.9      #真值是 0.4
    assert dict((r[0], r[1]) for r in check_natural(m)[0])["10'"] is False


def test_the_natural_checks_catch_a_broken_natural_manifest():
    """Otherwise the previous test only proves they were called."""
    import json as _j
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()
    # p_g no longer the stored composition -- the one property this arm IS
    m.loc[0, "p_g"] = _j.dumps([0.5, 0.5])
    assert not dict((r[0], r[1]) for r in check_natural(m)[0])["R1"]
    m = _natural_manifest()
    m.loc[0, "p_hapB"] = _j.dumps([0.4, 0.6])     # identity broken, effect is 0
    res = dict((r[0], r[1]) for r in check_natural(m)[0])
    assert not res[14] and not res[13]
    m = _natural_manifest()
    m.loc[0, "v_g"] = _j.dumps([1.0, 1.0])        # degenerate direction
    assert not dict((r[0], r[1]) for r in check_natural(m)[0])[11]


def test_e_g_ph_null_is_checked_against_the_genes_it_is_null_for():
    """NaN is legitimate exactly where no expressed isoform carries a marker.
    Demanding non-null everywhere would fail on the genes this arm exists to
    include; ignoring it would let a NaN anywhere else pass unnoticed."""
    import json as _j
    from simulation.tools.check_paired_panels import check_natural
    m = _natural_manifest()
    m.loc[0, "e_g_ph"] = float("nan")             # but this gene HAS a marker
    assert not dict((r[0], r[1]) for r in check_natural(m)[0])[12]
    m = _natural_manifest()
    m.loc[0, "isoform_set"] = _j.dumps(
        [{"id": "t1", "covers_het_snv": 0, "p": 0.6},
         {"id": "t2", "covers_het_snv": 0, "p": 0.4}])
    m.loc[0, "e_g_ph"] = float("nan")             # now it is correct
    assert dict((r[0], r[1]) for r in check_natural(m)[0])[12]
