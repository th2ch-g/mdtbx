# mdtbx

Toolbox for MD simulation

[English documentation](https://th2ch-g.github.io/mdtbx/) |
[日本語ドキュメント](https://th2ch-g.github.io/mdtbx/ja/)

- Build system quickly
- Run conventional/enhanced MD simulation
- Analyze trajectory
- Calculate Free energy

<details> <summary> Supported Features </summary>

- Sampling

  - [x] cMD
  - [ ] Brownian Dynamics
  - [ ] Langevin Dynamics
  - [ ] Simulated Tempering
  - [ ] Simulated Annealing
  - [x] T-REMD
  - [ ] 2D-REMD
  - [x] REST
  - [x] REUS
  - [x] US
  - [x] FEP
  - [x] FEP/REST
  - [x] AWH
  - [ ] WT-Metadynamics
  - [ ] OPES
  - [ ] GaMD
  - [x] PaCS-MD
  - [ ] SMD
  - [ ] String method
  - [ ] Weighted Ensemble

- Free energy calculation

  - [ ] MMPBSA
  - [x] MBAR
  - [x] WHAM
  - [x] BAR
  - [x] ABFE
  - [x] RBFE
  - [ ] Zwanzig(FEP)
  - [ ] TI
  - [ ] Jarzynski Equality
  - [ ] ERmod

- Analysis

  - [x] trjconv/trjcat
  - [x] fit
  - [x] contactmap
  - [x] comdist
  - [x] comvec
  - [x] distmap
  - [x] mindist
  - [x] rmsd
  - [x] rmsf
  - [x] xyz
  - [x] PCA
  - [x] densmap
  - [x] tICA
  - [x] RISM/3D-RISM
  - [ ] Elastic Network Model
  - [ ] Normal Mode analysis
  - [ ] Relaxation Mode analysis
  - [ ] Go model
  - [x] PCA Vector visualization

- Kinetic analysis

  - [x] K-means clustering
  - [x] MSM
  - [ ] TRAM

- Performance

  - [x] Optimize mdrun performance with Optuna

- Build system
  - [x] Solution
  - [x] Membrane
  - [x] Modified Residue
  - [x] Make index group
  - [x] Partial Charge
  - [ ] Martini
  - [ ] QM/MM
  - [ ] AutoDock Vina

</details>

## Assumptions

- System build Tools: AMBER, PyMOL, OpenBabel
- Simulation Tools: Gromacs, AMBER, Gaussian16
- ForceField: ff14SB, TIP3P, GAFF2, Lipid21, GLYCAM06-j

## Install

```bash
# for pixi users
export PIXI_FROZEN=false
pixi install
pixi run pymolrc
ln -s $PWD/.pixi/envs/default/bin/mdtbx $BIN
ln -s $PWD/.pixi/envs/default/bin/pymol $BIN

# for docker users
docker build -t mdtbx .

# for developers
pre-commit install
```

The PyMOL plugin loader automatically registers `cuemol_style`,
`molstar_style`, `chimerax_style`, and `blender_style`. See the
[plugin guide](pymol-plugins/README.md) for commands and galleries.

## Update

```bash
export PIXI_FROZEN=false; pixi run update
```

## Usage

```bash
# for pixi users
pixi run mdtbx ...
pixi run gmx ... # equal to pixi run mdtbx cmd gmx ...

# for docker users
docker run -it --rm mdtbx mdtbx ...
docker run -it --rm mdtbx gmx ... # equal to docker run -it --rm mdtbx mdtbx cmd gmx ...
```

### Working with a coding agent

In a source checkout, `mdtbx cmd` uses the project's Pixi environment.
With a standalone wheel it uses the installed interpreter for `python`
and `python3`, and the current PATH for other programs. Supply the runtime
dependencies separately in that environment.

The skills are the entry point. They cover planning, preparation, simulation,
analysis, verification, and citations, and tell the agent which `mdtbx`
command, library, or template to use.

```bash
pixi run mdtbx skill                # list the skills
pixi run mdtbx skill md-setup       # print one
pixi run mdtbx skill install        # link them for Claude Code and Codex
```

| Skill         | Purpose                                                              |
| ------------- | -------------------------------------------------------------------- |
| `md-plan`     | Agree on conditions and analyses, recorded in `protocol.yaml`        |
| `md-setup`    | Structures, parameters, solution and membrane systems, MDP templates |
| `md-run`      | Minimization, equilibration, production, Slurm, restarts             |
| `md-analyze`  | Trajectory processing, observables, convergence, figures             |
| `md-fep`      | FEP, FEP/REST, RBFE, ABFE                                            |
| `md-enhanced` | T-REMD, REST2, umbrella sampling, REUS, AWH, PaCS-MD                 |
| `md-msm`      | tICA, clustering, Markov state models                                |
| `md-check`    | Compare the request with the system that was really built or run     |
| `md-cite`     | Papers to cite for the methods that were used                        |
| `md-install`  | Build GROMACS, PLUMED, and other programs from `install_scripts/`    |

Then ask for the work in plain words, for example "prepare protein.pdb in a
POPC membrane at 310 K". The agent stops and asks whenever the result differs
from the request.

### Commands

```bash
pixi run mdtbx --help
pixi run mdtbx --json build_solution -i protein.pdb -o solution   # result as JSON
```

The exit code is 0 for success, 2 for invalid input, 3 for a failed external
program or incomplete simulation, and 1 for anything unexpected.
Incomplete FEP runs return `"status": "incomplete"` with `--json`.
Use `--debug` to see the traceback.

### PyMOL AI commands

Inside the configured PyMOL session, `claude` and `codex` automatically apply
validated PyMOL code. Completed turns are shared between both backends and
retained only in memory for the current PyMOL session. Requests run one at a
time in submission order.

```text
PyMOL> claude color the ligand red
PyMOL> codex show it as sticks
PyMOL> ai_history
PyMOL> ai_status
PyMOL> ai_clear
```
