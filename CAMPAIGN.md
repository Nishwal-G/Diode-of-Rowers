# Diode_of_Rowers

A standalone campaign for the six-rower diode paper. Python manages the studies and draws the figures. A C++17 event engine handles the trajectories. The equations were adapted from the supplied Chains-of-Oscillators repository. No checkout, Eigen installation, separate simulator or archived run is needed.

## 1. Set up on a Mac or a Linux compute node

Use Python 3.10 or later, a C++17 compiler and a writable working directory. On clusters, load your site's Python and compiler modules first. Run from the extracted Diode_of_Rowers directory.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
bash start.sh test
bash run.sh all --smoke
~~~

The launcher builds both engines on first use. Set CXX to a compiler executable if needed. The tests cover the original mobility matrices, slip counting, noise drift, matched random streams, boundaries, decoder, objective and interrupted journal recovery.

**The smoke run is a software check only.** Its three short chains per batch use five proposals each, coarse integration, short readouts and a disabled sender filter. It exercises all six searches and all selected devices. To shorten this check it draws detailed plots for just the first finalist in the first batch, plus both reference maps and the all-device comparison. Look in results/smoke/comparison. Keep smoke and scientific data separate.

## 2. Check the drive and computer cost

~~~bash
bash run.sh benchmark
bash run.sh calibrate --workers 48
bash run.sh plots
~~~

Open results/full/benchmark/timings.csv. The search estimate is core-hours per mobility for its three batches, extrapolated from one starting array at the old drive. Divide by the number of efficient workers for a rough elapsed time. The longer thermal and message runs cost extra. Benchmark on your allocated machine. Inspect both dt values before investing in the full search.

Open results/full/calibration/figures, choices.csv and point.json. The star marks the selected drive and the cross the earlier comparison point. See METHODS.md before accepting an automatic choice. A large worst distance in choices.csv means one or both reference devices are far from the desired transition. To force a specific drive, copy config.json, set operating_point to [3.0, 5.41375] or your chosen pair, include that point in the grid, and use a separate output directory for every command.

~~~bash
cp config.json custom.json
# Edit custom.json, then run
bash run.sh all --config custom.json --out results/custom --workers 48
~~~

## 3. Run the complete production campaign

On one allocated 48-core node, within a persistent session or the job scheduler, use the following command. It also works directly after installation. Completed simulations from steps above are reused when their settings match.

~~~bash
set -o pipefail
bash run.sh all --workers 48 2>&1 | tee -a diode.log
~~~

For Slurm an example is included in submit.slurm. Adapt the account, partition and time limit to the cluster. Run one coordinator per results directory. Workers run native simulations in parallel on one machine. The 1,000 moves of a single chain are sequential because each depends on the last accepted layout. The 48 chains run concurrently. The next batch starts only after all chains in the previous batch finish.

| Order | Batch | Adjustable features of beads 1–4 |
|---|---|---|
| 1 | oseen_spacing | Horizontal positions |
| 2 | oseen_axes | Stroke angles on fixed centres |
| 3 | oseen_planar | Horizontal and vertical positions and angles |
| 4 | blake_spacing | Horizontal positions |
| 5 | blake_axes | Stroke angles on fixed centres |
| 6 | blake_planar | Horizontal and vertical positions and angles |

The full schedule has 288 chains and 288,000 proposals plus their initial states. It compares all chain winners and validates up to three distinct finalists per batch. Every selected device goes through the full set of experiments. Nothing here launches a job on a remote cluster.

### Progress and restarts

~~~bash
bash run.sh status
bash run.sh all --workers 48
~~~

Rerun exactly the same command after interruption. Each chain has an append-only journal. An incomplete last line is discarded and reproduced from the step seed. Analysis tables resume at complete chunks of 48 jobs. Stage markers skip completed simulations. Plot, comparison and archive commands regenerate their outputs. Changing worker count on the command line is allowed. A manifest rejects mixing source or configuration changes in a run. Choose a fresh --out path when changing the science. For reproducible restarts keep the compiler and standard library fixed. If moving to another machine delete core/engine.so before running. Do not run out of disk space mid-write.

### Individual stages

Run the following stages in order if you prefer to inspect each result. The all command already runs these in sequence after benchmark and calibrate.

~~~bash
bash run.sh search
bash run.sh trends
bash run.sh validate
bash run.sh maps
bash run.sh mechanism
bash run.sh noise
bash run.sh disorder
bash run.sh steps
bash run.sh messages
bash run.sh plots
bash run.sh report
bash run.sh pack
~~~

For a single family use e.g. bash run.sh all --batch blake_axes --out results/pilot. Use the same flags for follow-up commands. Calibration always considers both mobilities. The plots command also works immediately after calibration or after validation. It draws complete device pages once all six device stages are present. Report needs validation. Pack creates a sibling tar.gz containing the output directory. For the default campaign this is results/full.tar.gz.

## 4. Read the results

| Location under results/full | First question |
|---|---|
| calibration/figures | Is the clock captured at both ends and how close is the receiver to locking? |
| BATCH/figures/search.pdf | Did the searches converge, and did the winners generalise? |
| BATCH/figures/top_global.pdf, top_within.pdf, top_winners.pdf | Which distances, positions and axes recur? |
| BATCH/ranking.csv, finalists.json | Which chains passed the sender test and what are their exact geometries? |
| BATCH/rank1/figures/operating.pdf and operating_timing.pdf | Where does the device work and how does it fail? |
| BATCH/rank1/figures/mechanism.pdf | Does reflection reverse the effect and does it survive a change of mobility? |
| BATCH/rank1/figures/robustness.pdf | Do noise, slips or manufacturing errors limit operation? |
| BATCH/rank1/figures/steps.pdf | Does a deliberate timing change arrive, and how quickly? |
| BATCH/rank1/figures/messages.pdf | How often can each end recover continuous bits? |
| comparison/figures/layouts.pdf and comparison.pdf | How do the finalists compare side by side? |
| comparison/family_summary.csv, all_winners.csv | How typical are these results across independent searches? |
| comparison/devices.csv, widths.csv, overlap.csv | How wide are the operating regions and how much do they overlap? |

Replace BATCH with a table entry above. rank2 and rank3 use the same layout. Figures come as PNG and PDF. Raw CSVs retain repeated observations, invalid flags and paired seeds. A blank estimate means unavailable. For definitions, assumptions, limitations and suggested paper figures read METHODS.md.

## 5. Audit a completed six-batch run

~~~bash
python3 verify_results.py results/smoke
python3 verify_results.py results/full
~~~

Run the line for the profile you completed. This independently recalculates held-out losses and paired errors and checks proposal counts, ranking outputs and matched words. It checks data consistency only.
