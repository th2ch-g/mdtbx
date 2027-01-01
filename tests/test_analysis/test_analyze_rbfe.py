import pytest

from mdtbx.analysis.analyze_rbfe import calculate


def test_rejects_the_same_leg_through_an_alias(tmp_path):
    from types import SimpleNamespace

    from mdtbx.analysis.analyze_rbfe import run

    leg = tmp_path / "bar.json"
    leg.write_text(
        '{"delta_g_kj_mol": 1, "uncertainty_kj_mol": 0.1, "temperature_k": 300}'
    )
    alias = tmp_path / "copy.json"
    alias.hardlink_to(leg)
    with pytest.raises(ValueError, match="different result files"):
        run(SimpleNamespace(complex=leg, solvent=alias))


def test_calculate_uses_complex_minus_solvent_and_ki_ratio():
    result = calculate(
        complex_delta_g=5.0,
        complex_uncertainty=0.6,
        solvent_delta_g=2.0,
        solvent_uncertainty=0.8,
        ki_a=0.32,
        ki_a_error=0.01,
        ki_b=1.3,
        ki_b_error=0.52,
        temperature=300.0,
    )

    assert result["calculated_delta_delta_g_kj_mol"] == pytest.approx(3.0)
    assert result["calculated_uncertainty_kj_mol"] == pytest.approx(1.0)
    assert result["experimental_delta_delta_g_kj_mol"] == pytest.approx(
        3.4966, abs=1e-4
    )
    assert result["experimental_uncertainty_kj_mol"] == pytest.approx(1.0008, abs=1e-4)


@pytest.mark.parametrize("requested", [300.0, None])
def test_legs_at_different_temperatures_are_rejected(tmp_path, requested):
    import json
    from types import SimpleNamespace

    from mdtbx.analysis.analyze_rbfe import run

    for name, temperature in (("complex", 300.0), ("solvent", 310.0)):
        (tmp_path / f"{name}.json").write_text(
            json.dumps(
                {
                    "delta_g_kj_mol": 1.0,
                    "uncertainty_kj_mol": 0.1,
                    "temperature_k": temperature,
                }
            )
        )
    args = SimpleNamespace(
        complex=tmp_path / "complex.json",
        solvent=tmp_path / "solvent.json",
        temperature=requested,
    )

    with pytest.raises(ValueError, match="solvent leg was run at 310"):
        run(args)
