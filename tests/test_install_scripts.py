"""The installers must refuse bad input before they build or overwrite anything."""

import hashlib
import os
import subprocess
import tarfile
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1] / "install_scripts"
SHARED = {"common.sh", "gromacs_common.sh"}
SCRIPTS = sorted(path for path in ROOT.glob("*.sh") if path.name not in SHARED)


def run(script, *arguments, **environment):
    return subprocess.run(
        ["bash", str(script), *map(str, arguments)],
        capture_output=True,
        text=True,
        timeout=60,
        env={**os.environ, **environment},
    )


def test_every_installer_is_listed_in_the_skill():
    text = (ROOT.parent / "src/mdtbx/skills/md-install/SKILL.md").read_text()
    assert len(SCRIPTS) == 16
    for script in SCRIPTS:
        assert script.name in text


@pytest.mark.parametrize(
    "script",
    [path for path in SCRIPTS if path.stem != "avogadro"],
    ids=lambda path: path.stem,
)
def test_help_and_required_prefix(script, tmp_path):
    result = run(script, "--help")
    assert result.returncode == 0
    assert "--prefix" in result.stdout
    result = run(script, TMPDIR=str(tmp_path))
    assert result.returncode != 0
    assert "--prefix" in result.stderr + result.stdout
    assert not list(tmp_path.iterdir())


@pytest.fixture
def broken_source(tmp_path):
    """Options for a source archive whose configure script fails."""
    source = tmp_path / "source/fftw-broken"
    source.mkdir(parents=True)
    (source / "configure").write_text("#!/bin/sh\necho broken configure >&2\nexit 1\n")
    (source / "configure").chmod(0o755)
    archive = tmp_path / "source.tgz"
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(source, arcname=source.name)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    return ["--prefix", tmp_path / "prefix", "--archive", archive, "--sha256", digest]


@pytest.fixture
def compilers(tmp_path):
    """Provide the names of the compilers, which this test never runs."""
    folder = tmp_path / "bin"
    folder.mkdir()
    for name in ("make", "gcc", "gfortran", "mpicc"):
        (folder / name).write_text("#!/bin/sh\nexit 1\n")
        (folder / name).chmod(0o755)
    work = tmp_path / "work"
    work.mkdir()
    return {"PATH": f"{folder}:{os.environ['PATH']}", "TMPDIR": str(work)}


def test_existing_installation_is_not_touched(tmp_path, broken_source, compilers):
    prefix = tmp_path / "prefix"
    prefix.mkdir()
    (prefix / "keep").write_text("mine")
    result = run(ROOT / "fftw.sh", *broken_source, **compilers)
    assert result.returncode != 0
    assert "Refusing to install over existing files" in result.stderr
    assert [item.name for item in prefix.iterdir()] == ["keep"]
    assert (prefix / "keep").read_text() == "mine"


def test_wrong_checksum_stops_before_the_source_is_used(
    tmp_path, broken_source, compilers
):
    result = run(ROOT / "fftw.sh", *broken_source[:-1], "0" * 64, **compilers)
    assert result.returncode != 0
    assert "Checksum mismatch" in result.stderr
    assert "broken configure" not in result.stderr
    assert not (tmp_path / "prefix").exists()


def test_failed_build_shows_its_log_and_leaves_no_prefix(
    tmp_path, broken_source, compilers
):
    result = run(ROOT / "fftw.sh", *broken_source, **compilers)
    assert result.returncode != 0
    assert "broken configure" in result.stderr
    assert "Configure failed" in result.stderr
    assert not (tmp_path / "prefix").exists()


def test_an_empty_directory_of_the_user_survives_a_failure(
    tmp_path, broken_source, compilers
):
    (tmp_path / "prefix").mkdir()
    result = run(ROOT / "fftw.sh", *broken_source, **compilers)
    assert "Configure failed" in result.stderr
    assert list((tmp_path / "prefix").iterdir()) == []
    assert not (tmp_path / "prefix.mdtbx-lock").exists()


def test_a_prefix_through_a_link_is_the_directory_that_is_checked(
    tmp_path, broken_source, compilers
):
    (tmp_path / "far/inner").mkdir(parents=True)
    (tmp_path / "far/prod").mkdir()
    (tmp_path / "far/prod/keep").write_text("mine")
    (tmp_path / "link").symlink_to(tmp_path / "far/inner")
    options = ["--prefix", f"{tmp_path}/link/../prod", *broken_source[2:]]
    result = run(ROOT / "fftw.sh", *options, **compilers)
    assert "Refusing to install over existing files" in result.stderr
    assert (tmp_path / "far/prod/keep").read_text() == "mine"


def test_a_prefix_in_use_is_refused_and_left_alone(tmp_path, broken_source, compilers):
    (tmp_path / "prefix").mkdir()
    (tmp_path / "prefix.mdtbx-lock").mkdir()
    result = run(ROOT / "fftw.sh", *broken_source, **compilers)
    assert "Another installer uses" in result.stderr
    assert (tmp_path / "prefix").is_dir()
    assert (tmp_path / "prefix.mdtbx-lock").is_dir()


def test_a_relative_work_directory_is_used(broken_source, compilers):
    work = os.path.relpath(compilers["TMPDIR"])
    options = [*broken_source, "--work-dir", work]
    result = run(ROOT / "fftw.sh", *options, **compilers)
    assert "broken configure" in result.stderr


@pytest.mark.parametrize(
    "script, options, message",
    [
        ("gmx.sh", ["--", "-DCMAKE_INSTALL_PREFIX=/else"], "Set the install directory"),
        ("fftw.sh", ["--", "--prefix=/else"], "Set the install directory"),
        ("gmx.sh", ["--gpu", "cuda"], "--gpu must be"),
        ("gmx_mpi.sh", ["--gpu", "OFF", "--cufftmp", "."], "needs --gpu CUDA"),
        ("seqkit.sh", ["--", "--fast"], "do not apply"),
    ],
)
def test_options_that_would_be_ignored_or_unsafe_are_refused(
    tmp_path, script, options, message
):
    result = run(ROOT / script, "--prefix", tmp_path / "prefix", *options)
    assert result.returncode != 0
    assert message in result.stderr
    assert not (tmp_path / "prefix").exists()


def test_commit_source_refuses_archive_options(tmp_path, broken_source):
    result = run(ROOT / "USalign.sh", *broken_source)
    assert result.returncode != 0
    assert "do not apply" in result.stderr
    assert not (tmp_path / "prefix").exists()


@pytest.fixture
def homebrew(tmp_path):
    folder = tmp_path / "bin"
    folder.mkdir()
    log = tmp_path / "log"
    for program, body in {
        "uname": "echo $SYSTEM",
        "brew": f'echo "$@" > "{log}"',
    }.items():
        (folder / program).write_text(f"#!/bin/sh\n{body}\n")
        (folder / program).chmod(0o755)
    return f"{folder}:{os.environ['PATH']}", log


def test_avogadro_uses_homebrew_on_macos_only(homebrew):
    path, log = homebrew
    script = ROOT / "avogadro.sh"
    assert run(script, "--help").returncode == 0
    assert run(script, PATH=path, SYSTEM="Linux").returncode != 0
    assert not log.exists()
    assert run(script, PATH=path, SYSTEM="Darwin").returncode == 0
    assert log.read_text().split() == ["install", "--cask", "avogadro"]


def test_blender_uses_homebrew_and_saves_the_addon(tmp_path, homebrew):
    path, log = homebrew
    addon = tmp_path / "addon.zip"
    addon.write_bytes(b"addon")
    options = ["--prefix", tmp_path / "prefix", "--archive", addon, "--sha256"]
    options.append(hashlib.sha256(b"addon").hexdigest())
    script = ROOT / "blender.sh"
    result = run(script, *options, PATH=path, SYSTEM="Linux")
    assert result.returncode != 0
    assert not (tmp_path / "prefix").exists()
    result = run(script, *options, PATH=path, SYSTEM="Darwin")
    assert result.returncode == 0, result.stderr
    assert log.read_text().split() == ["install", "--cask", "blender"]
    assert [p.read_bytes() for p in (tmp_path / "prefix").glob("*.zip")] == [b"addon"]
