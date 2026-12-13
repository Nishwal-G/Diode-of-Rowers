# Diode_of_Rowers

This standalone repository is for the diode study. It includes the original C++ simulation files under `src/`, the six-bead search and analysis pipeline, the original diode trajectory tools and the Eigen headers. There is no parent repository, submodule or required external project path.

## New computer

Use Linux, macOS or a Linux environment in WSL2. You need Bash, Make, a C++17 compiler and Python 3.10 or newer with pip and venv. Python 3.12 is a good choice. The first run needs internet access to install Python dependencies unless the wheels are already available. Eigen 3.4.0 is included. No Git account is needed to run the software.

On a fresh Ubuntu 24.04 machine, install the basic tools once.

~~~bash
sudo apt update
sudo apt install -y build-essential python3 python3-venv python3-pip
~~~

On a Mac, install the Xcode Command Line Tools with `xcode-select --install` and install Python 3.12 from python.org if required. On a managed cluster use the site's compiler and Python modules. Run setup on a machine that can reach the Python package index, on a filesystem shared with the compute node.

Extract the ZIP. In Terminal, enter its top directory and run a small end-to-end check.

~~~bash
cd Diode_of_Rowers
bash start.sh smoke
~~~

The launcher creates .venv, installs dependencies, compiles both engines and runs the diode tests. Smoke runs all six reduced searches and checks the output tables. It writes results/smoke. It does not start the production study.

## Full study

~~~bash
bash start.sh full
~~~

This also works as the first command after extraction. It performs setup, diode tests, benchmark, calibration, six search batches, selection, all six device analyses, plotting, comparison and archiving. The default uses at most 48 available CPU workers. The number of chains stays at 48 per batch even on a smaller computer. To request 48 explicitly on an allocated 48-core node, use `bash start.sh full --workers 48`. The full run can be long. Use a persistent terminal or scheduler. If calibration finds no eligible common point the campaign stops with diagnostic files for review.

The output is results/full and results/full.tar.gz.

| Command | Purpose |
|---|---|
| bash start.sh setup | Create the local environment and build both engines |
| bash start.sh test | Check the event engine and full-trajectory simulation |
| bash start.sh smoke | Check the entire reduced pipeline |
| bash start.sh calibrate --workers 48 | Inspect the benchmark and forcing maps before search |
| bash start.sh full --workers 48 | Launch or resume production |
| bash start.sh status | Inspect production progress |
| bash start.sh status --smoke | Inspect the reduced run |

See [CAMPAIGN.md](CAMPAIGN.md) for individual stages, outputs, Slurm and restart advice. [METHODS.md](METHODS.md) explains the definitions and experimental design. If using run.sh directly, first run `source .venv/bin/activate`. Keep the root folder intact so both Makefiles can find the vendored headers.

## Which simulator runs?

Use `bash start.sh full` for the paper campaign. It uses the optimised event engine in `core/engine.cpp` and the loss defined in METHODS.md. It runs spacing, stroke-angle and planar designs under Oseen and Blake. The executable built from `src/Simulation.cpp`, `src/PhysicsEngine.cpp` and `src/main.cpp` is available for full trajectories. These original C++ files and their headers are unchanged. The test suite runs that executable with both drive directions and both mobility models. Changes to the equations in one implementation need to be checked in the other.

### Optional original diode tools

To work with older trajectories or reproduce the earlier directional-score protocol, use the original diode tools from the repository root after setup.

~~~bash
source .venv/bin/activate
python3 analysis/diode_characterisation.py --help
python3 analysis/disorder.py --help
python3 analysis/optimisation.py --help
~~~

These tools use src/rowers, templates/*.input and the original search JSON files. The old optimiser uses the original endpoint difference score and includes an unforced reference. Its default settings and input conventions differ from the paper campaign. The campaign is configured in config.json. Use separate output directories for these two protocols.

## Starting a new Git history

The ZIP contains the source tree with a .gitignore. It carries no Git history or remote. To start your own local repository, run these commands at the top level in a fresh directory outside an existing checkout.

~~~bash
git init -b main
git add .
git commit -m "Initial standalone diode pipeline"
git remote -v
~~~

The last command should print nothing. No remote is necessary. Source, settings and bundled Eigen headers can be checked in. Local environments, build products and output directories are ignored. The Eigen licensing notice is in [vendor/eigen3/README.md](vendor/eigen3/README.md).
