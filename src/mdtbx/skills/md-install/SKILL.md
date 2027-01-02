---
name: md-install
description: Build and verify GROMACS (GPU, MPI, PLUMED, CP2K), PLUMED, FFTW, DSSP, Open Babel, OpenCafeMol, HADDOCK, US-align, SeqKit, and other tools from the mdtbx install scripts. Use when a production GROMACS or another external program is missing, or a different version or build option is needed.
---

# Install external programs

In a source checkout, use `install_scripts/` four levels above the directory
printed by `mdtbx skill md-install --path`. With a wheel, run the examples from
the directory printed by the following command.

```bash
mdtbx cmd python -c 'import sysconfig, pathlib; print(pathlib.Path(sysconfig.get_path("data")) / "share/mdtbx")'
```

| purpose                                        | script                                                                                            |
| ---------------------------------------------- | ------------------------------------------------------------------------------------------------- |
| ordinary MD and standard FEP on one node       | `gmx.sh`                                                                                          |
| `-multidir`, replica exchange, several nodes   | `gmx_mpi.sh`                                                                                      |
| REST2, FEP/REST, PLUMED biases                 | `plumed.sh`, then `gmx_mpi_plumed.sh`                                                             |
| double precision, for a difficult minimization | `gmx.sh --gpu OFF --double`                                                                       |
| QM/MM                                          | `gmx_cp2k.sh` (needs an existing libcp2k)                                                         |
| libraries                                      | `fftw.sh`                                                                                         |
| structures, sequences, and docking             | `dssp.sh`, `obabel.sh`, `USalign.sh`, `seqkit.sh`, `termal.sh`, `haddock3.sh`, `haddock-tools.sh` |
| coarse-grained MD on OpenMM                    | `opencafemol.sh`                                                                                  |
| desktop programs on macOS                      | `avogadro.sh`, `blender.sh`                                                                       |

## Steps

1. Find out what is already installed and whether it is enough. Never replace
   or delete an existing installation; a new version gets its own directory.
2. Look at the nodes that will run the program, not the login node:
   `lscpu`, `nvidia-smi`, `module avail`. For different CPU types choose the
   lowest common `--simd`. AVX2_256 can be faster than AVX_512 with a GPU.
3. Show the user the script, version, `--prefix`, modules, and build options,
   and wait for approval.
4. Build on a compute node inside a scheduler job:

   ```bash
   install_scripts/gmx.sh --prefix DIR/gromacs-2025.1 \
       --module cmake/VERSION --module gcc/VERSION --module cuda/VERSION
   ```

   `--help` lists the options of each script. Everything after `--` goes to
   `cmake` or `configure`. The build runs in a temporary directory, and an
   existing non-empty prefix is refused.

5. Another version needs `--version` and `--sha256`. Take the checksum from
   the publisher, not from the file you just downloaded.
6. Verify, then report the prefix and the record it wrote,
   `PREFIX/mdtbx-install.txt`.

## Verification

The scripts run the tests of the package and compare version, GPU, SIMD, and
precision with the request. Keep them; `--skip-check` is recorded as skipped.
For GROMACS, also run a few thousand steps of a real system on a GPU node:

```bash
PREFIX/bin/gmx mdrun -s test.tpr -nsteps 5000 -nb gpu
```

The log must show the GPU and a plausible ns/day. For the PLUMED build add
`-plumed plumed.dat` and check that its output file is written.

Before accepting any patched binary for HREX, run the two-rank control in
a compute allocation. The PLUMED installer runs it during verification.
Use a shared working directory and supply the launcher if needed.

```bash
install_skill="$(mdtbx skill md-install --path)"
bash "$install_skill/scripts/check_hrex.sh" "$GMX_MPI" mpirun -np 2
```

All six proposals must be accepted. A locally tested 2024.3 build with
PLUMED 2.10.0 rejected all six despite a normal exit. Verify each build.
This control alone cannot establish that different Hamiltonians are correct.

## PLUMED

PLUMED can patch only the GROMACS versions it lists (`plumed patch -l`); for
2.10.0 these are 2022.5, 2023.5, 2024.3, and 2025.0. Pass the modulefile written
by `plumed.sh`, `PREFIX/lib/plumed/modulefile`, as the last `--module` of
`gmx_mpi_plumed.sh`, and load it again before every run. GROMACS 2025 has a
built-in PLUMED interface, but `-hrex` exists only in a patched build.

## If a build fails

The failed step prints the end of its log and the build directory is kept. Read
the first error. Delete that directory when finished; it is in `$TMPDIR`.

| symptom                             | cause                                                     |
| ----------------------------------- | --------------------------------------------------------- |
| `CXXABI` or `GLIBCXX` not found     | a library was built with a newer compiler than the module |
| Unsupported GPU architecture        | CUDA too old or too new for the source version            |
| illegal instruction on another node | `--simd` higher than that CPU supports                    |
| not enough slots in MPI tests       | Open MPI obeys the job's task count                       |

Record the build for `md-cite`; `md-run` takes the binary path.
