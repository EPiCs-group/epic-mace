"""Regression tests for RuSNS_H2_PPh3 pincer geometry generation."""

import numpy as np

from mace import Complex, ComplexFromLigands


LIGANDS = [
    "CC[S:1]CC[NH:2]CC[S:3]CC",
    "[P:4](c1ccccc1)(c1ccccc1)c1ccccc1",
    "[H-:5]",
    "[H-:5]",
]
CA = "[Ru+2]"
GEOM = "OH"


def _dist(conf, idx_a, idx_b):
    a = np.array(conf.GetAtomPosition(idx_a))
    b = np.array(conf.GetAtomPosition(idx_b))
    return float(np.linalg.norm(a - b))


def _donors_by_symbol(complex_obj):
    donors = {}
    for idx, num in complex_obj._DAs.items():
        symbol = complex_obj.mol.GetAtomWithIdx(idx).GetSymbol()
        donors.setdefault(symbol, []).append((idx, num))
    return donors


def _geometry_violations(complex_obj, conf_id):
    conf = complex_obj.mol3D.GetConformer(conf_id)
    donors = _donors_by_symbol(complex_obj)
    violations = []

    for idx, _ in donors["H"]:
        d = _dist(conf, complex_obj._idx_CA, idx)
        if d <= 1.3:
            violations.append(f"Ru-H {d:.2f} A")

    for idx, _ in donors["S"]:
        d = _dist(conf, complex_obj._idx_CA, idx)
        if d <= 1.8:
            violations.append(f"Ru-S {d:.2f} A")

    for idx, _ in donors["N"]:
        d = _dist(conf, complex_obj._idx_CA, idx)
        if not 1.8 < d < 2.5:
            violations.append(f"Ru-N {d:.2f} A")

    for idx, _ in donors["P"]:
        d = _dist(conf, complex_obj._idx_CA, idx)
        if not 2.1 < d < 2.7:
            violations.append(f"Ru-P {d:.2f} A")

    energy = complex_obj.GetConfEnergy(conf_id)
    if not np.isfinite(energy) or energy > 1_000_000.0:
        violations.append(f"energy {energy:.2f}")

    return violations


def test_ru_sns_pincer_stereomers_keep_adjacent_chelate_donors_cis():
    complex_obj = ComplexFromLigands(LIGANDS, CA, GEOM)
    stereomers = complex_obj.GetStereomers(
        regime="all",
        dropEnantiomers=True,
        merRule=True,
        minTransCycle=None,
    )

    assert stereomers
    for iso in stereomers:
        donors = _donors_by_symbol(iso)
        assert len(donors["S"]) == 2
        assert len(donors["N"]) == 1
        n_pos = donors["N"][0][1]
        s_positions = [num for _, num in donors["S"]]
        for s_pos in s_positions:
            assert s_pos in Complex._Nears[GEOM][n_pos], (
                "The SNS pincer has an N-S chelate pair placed trans: "
                f"N at OH position {n_pos}, S at OH position {s_pos}"
            )


def test_ru_sns_pincer_rejects_malformed_accepted_conformers():
    complex_obj = ComplexFromLigands(LIGANDS, CA, GEOM)
    stereomers = complex_obj.GetStereomers(
        regime="all",
        dropEnantiomers=True,
        merRule=True,
        minTransCycle=None,
    )

    accepted = 0
    malformed = []
    for iso_idx, iso in enumerate(stereomers):
        conf_id = iso.AddConformer(useRandomCoords=False, maxAttempts=20)
        if conf_id < 0:
            continue

        accepted += 1
        violations = _geometry_violations(iso, conf_id)
        if violations:
            malformed.append((iso_idx, violations))

    assert accepted > 0, "RuSNS regression should leave at least one accepted conformer"
    assert not malformed
