import pytest

from mdtbx.build import gaussian


def test_configure_gaussian_input_updates_resources_and_charge(tmp_path):
    input_path = tmp_path / "input.gjf"
    input_path.write_text("%oldchk\n%oldmem\n\nTitle\n\n0 1\nC 0.0 0.0 0.0\n")

    gaussian.configure_gaussian_input(
        input_path,
        checkpoint="job.chk",
        memory_gb=32,
        threads=8,
        route="#p hf/6-31g(d)",
        charge=-1,
        multiplicity=2,
    )

    text = input_path.read_text()
    assert text.startswith("%chk=job.chk\n%mem=32GB\n%nprocshared=8\n#p hf/6-31g(d)\n")
    assert "-1 2\n" in text


def test_configure_gaussian_input_fills_a_blank_title(tmp_path):
    input_path = tmp_path / "input.gjf"
    input_path.write_text("%old\n#old\n\n \n\n0 1\nC 0.0 0.0 0.0\n\n")

    gaussian.configure_gaussian_input(
        input_path,
        checkpoint="job.chk",
        memory_gb=8,
        threads=8,
        route="#p hf/6-31g(d)",
        charge=0,
        multiplicity=1,
    )

    assert "\n\nmdtbx\n\n0 1\n" in input_path.read_text()


def test_configure_gaussian_input_requires_charge_line(tmp_path):
    input_path = tmp_path / "input.gjf"
    input_path.write_text("%chk=old\n%mem=1GB\nC 0.0 0.0 0.0\n")

    with pytest.raises(ValueError, match="Charge and multiplicity"):
        gaussian.configure_gaussian_input(
            input_path,
            checkpoint="job.chk",
            memory_gb=32,
            threads=8,
            route="#p hf/6-31g(d)",
            charge=0,
            multiplicity=1,
        )


def test_convert_to_gaussian_input_uses_argv(monkeypatch, tmp_path):
    captured = {}

    def fake_run_cmd(command, **kwargs):
        captured["command"] = command
        kwargs["stdout"].write("generated\n")

    monkeypatch.setattr(gaussian, "run_cmd", fake_run_cmd)
    output = tmp_path / "output.gjf"

    gaussian.convert_to_gaussian_input(
        "input with spaces.mol2",
        "mol2",
        output,
    )

    assert captured["command"] == [
        "obabel",
        "-i",
        "mol2",
        "input with spaces.mol2",
        "-o",
        "gjf",
    ]
    assert output.read_text() == "generated\n"


def test_run_gaussian_uses_file_streams(monkeypatch, tmp_path):
    captured = {}
    input_path = tmp_path / "input.gjf"
    output_path = tmp_path / "output.log"
    input_path.write_bytes(b"input")

    def fake_run_cmd(command, **kwargs):
        captured["command"] = command
        captured["input"] = kwargs["stdin"].read()
        kwargs["stdout"].write(b"output")

    monkeypatch.setattr(gaussian, "run_cmd", fake_run_cmd)

    gaussian.run_gaussian("g16 -p", input_path, output_path)

    assert captured == {"command": ["g16", "-p"], "input": b"input"}
    assert output_path.read_bytes() == b"output"


def test_numeric_title_is_not_the_charge_line(tmp_path):
    from mdtbx.build.gaussian import configure_gaussian_input

    path = tmp_path / "numeric.gjf"
    path.write_text("!\n# route\n\n1 2\n\n0 1\nC 0.0 0.0 0.0\n\n")

    configure_gaussian_input(
        path,
        checkpoint="a.chk",
        memory_gb=1,
        threads=1,
        route="# HF",
        charge=-1,
        multiplicity=3,
    )

    assert path.read_text().endswith("\n1 2\n\n-1 3\nC 0.0 0.0 0.0\n\n")
