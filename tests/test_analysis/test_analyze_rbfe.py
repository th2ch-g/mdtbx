import json
from types import SimpleNamespace

import pytest

from mdtbx.analysis.analyze_rbfe import calculate
from mdtbx.utils.fep import (
    begin_leg_analysis,
    record_window,
    write_leg_result,
    preparation_hashes,
)


def _save_leg(path, leg, data, same_tpr=False):
    base = path.parent / leg
    base.mkdir()
    windows = [{"index": i, "directory": f"lambda_{i:03d}"} for i in range(2)]
    manifest = dict(
        schema_version=1,
        prepared=True,
        mode=data["mode"],
        rbfe=data.get("rbfe"),
        deffnm="fep",
        windows=windows,
        run_id=leg,
    )
    for w in windows:
        directory = base / w["directory"]
        directory.mkdir()
        (directory / "fep.tpr").write_text(
            "same" if same_tpr else leg + str(w["index"])
        )
        for suffix in ("grompp.log", "edr", "cpt", "log", "mdrun.log", "xvg"):
            (directory / f"fep.{suffix}").write_text(suffix)
        w.update(preparation_hashes(directory / "fep.tpr"))
    (base / "fep_manifest.json").write_text(json.dumps(manifest))
    for w in windows:
        record_window(manifest, base / w["directory"], w["index"])
    write_leg_result(path, data, begin_leg_analysis(base, base, manifest, path))


@pytest.mark.parametrize(
    "damage",
    [
        "mode",
        "direction",
        "role",
        "hybrid",
        "topology",
        "missing",
        "xvg",
        "shared_tpr",
        "grompp",
        "receipt",
        "new_run",
        "result",
        "record",
        None,
    ],
)
def test_transformations_must_match(tmp_path, damage):
    from mdtbx.analysis.analyze_rbfe import run

    args = SimpleNamespace(
        complex=tmp_path / "a.json",
        solvent=tmp_path / "b.json",
        temperature=None,
        ligand_a="A",
        ligand_b="B",
        ki_a=1,
        ki_b=10,
        ki_a_error=0,
        ki_b_error=0,
        ki_unit="nM",
        output=tmp_path / "out.json",
    )
    for leg, path in (("complex", args.complex), ("solvent", args.solvent)):
        metadata = {
            "leg": leg,
            "ligand_a": "A",
            "ligand_b": "B",
            "hybrid_sha256": "hybrid",
            "topology_sha256": leg,
        }
        data = {
            "delta_g_kj_mol": 2 if leg == "complex" else 1,
            "uncertainty_kj_mol": 0.1,
            "mode": "transform",
            "rbfe": metadata,
            "temperature_k": 310,
            "partial": False,
        }
        if leg == "solvent":
            if damage == "mode":
                data["mode"] = "decouple"
            if damage == "direction":
                metadata.update(ligand_a="B", ligand_b="A")
            if damage == "role":
                metadata["leg"] = "complex"
            if damage == "hybrid":
                metadata["hybrid_sha256"] = "other"
            if damage == "topology":
                metadata["topology_sha256"] = "complex"
            if damage == "missing":
                del data["rbfe"]
        _save_leg(path, leg, data, damage == "shared_tpr")
    base = tmp_path / "complex"
    if damage == "grompp":
        (base / "lambda_000/fep.grompp.log").write_text("wrong log")
    if damage == "xvg":
        (base / "lambda_000/fep.xvg").write_text("changed")
    if damage == "receipt":
        (tmp_path / "a.json.verified").unlink()
    if damage == "new_run":
        path = base / "fep_manifest.json"
        path.write_text(json.dumps(json.loads(path.read_text()) | {"run_id": "other"}))
    if damage == "record":
        (base / "lambda_000/fep.run.json").write_text("{}")
    if damage == "result":
        args.complex.write_text(args.complex.read_text() + "\n")
    if damage:
        with pytest.raises(ValueError):
            run(args)
        assert not args.output.exists()
    else:
        assert run(args)["calculated_delta_delta_g_kj_mol"] == 1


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
