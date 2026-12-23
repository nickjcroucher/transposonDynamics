# transposonDynamics

A discrete-time, individual-based model of transposon ecology inside a bacterial (or diploid) host population. Each generation, hosts reproduce in proportion to their fitness (Wright–Fisher), their transposons jump and copy, and genomes may recombine. The model records how transposon number, location and activity change over time.

Each host cell type has its own reference genome: haploid *Streptococcus pneumoniae* D39 (`GCA_000014365.2`) and diploid *Saccharomyces cerevisiae* S288C (`GCA_000146045.2`). Gene fitness comes from Tn-seq data.

The pipeline, from sequencing reads to maps across a batch of runs:

1. **Tn-seq reads → gene counts.** [TraDIS2counts](https://github.com/ph-u/TraDIS2counts) maps the reads and counts insertions per gene. The counts become a `locus_tag,count` table (`data/tnseq.csv`; for yeast SATAY data, `src_ind/satay_tnseq.sh` makes it).
2. **Gene counts → gene fitness.** `src/gFitness.r` writes `data/<ref>-gFitness.csv`, where `<ref>` is the accession on that organism's `ref genome` line of `input.csv` (e.g. `data/GCA_000014365-gFitness.csv`).
3. **Simulation.** `src/simulate.r` runs in the container, one run per `seed index,scenario number` line of `data/rerun.csv`. Each run reads its host's reference GFF and fitness table and writes `tPn--*.rda`, `ana--*.rda` and a log. Small batches: `sangerHPC.sh` (files in `data/` and `work/`). Large batches: `src_ind/run_batch.sh` (several batches in turn, split by run length and queue: `src_ind/christmasRun.sh`) → `tpnMassRun.nf` (one LSF job per run, `sim_run.sh`, on node-local disk; a run longer than the queue's limit is spread over several jobs) → `pack_runs.sh`, which packs finished runs into bundles of 2,000: a summary in `data/sum/` and a tar of every output in `data/arc/`.
4. **Batch maps.** `src_ind/ana_contour.sh` runs `ana_contour.r`, which reads the bundle summaries (or, for small batches, the `ana` files and logs) and writes contour maps to `res/`.

- [Quick start](#quick-start)
  - [Special batches](#special-batches-christmasrunsh)
- [How the model works](#how-the-model-works)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Batch analysis: contour maps](#batch-analysis-contour-maps)
- [Yeast Tn-seq data (SATAY)](#yeast-tn-seq-data-satay)
- [Best practice](#best-practice)
- [Repository layout](#repository-layout)
- [Changes that affect results](#changes-that-affect-results)

## Quick start

The model runs inside the Apptainer image built from this repository. The image holds the model scripts (`/src`) and the scenario tables (`/raw`); your project's `data/` folder is mounted into it as `/data` and receives the results. Pull the image into `src/`, make the gene-fitness table once (here `data/GCA_000014365-gFitness.csv` from D39 Tn-seq counts), then run from `src/`:

```bash
cd src
apptainer pull --force transposondynamics_latest.sif docker://ghcr.io/nickjcroucher/transposondynamics:latest
apptainer run --bind $PWD/../data:/data --pwd /src transposondynamics_latest.sif Rscript gFitness.r ../data/input.csv ../data/tnseq.csv
apptainer run --bind $PWD/../data:/data --pwd /src transposondynamics_latest.sif Rscript simulate.r ../data/input.csv ../raw/seed.csv 1 ../raw/scenario.csv.gz 513218
```

Paths in the `simulate.r` arguments are as seen inside the container: `../data` is your `data/` folder, `../raw` is the image's own copy of the tables.

| Argument | Meaning |
|---|---|
| 1 | Run parameters (`data/input.csv`) |
| 2 | Seed list, one integer per line, no header (`/raw/seed.csv` in the image) |
| 3 | Seed index: which line of the seed list to use |
| 4 | Scenario table (`/raw/scenario.csv.gz` in the image; read without unpacking) |
| 5 | Scenario number: the data row of the scenario table (header excluded) |

To run a batch, put one `seed index,scenario number` pair per line (no header) in `data/rerun.csv`. Then run `simMaster.sh` in the container with a line number of that file:

```bash
apptainer run --bind $PWD/../data:/data --pwd /src transposondynamics_latest.sif bash simMaster.sh ../data/input.csv ../raw/seed.csv ../raw/scenario.csv.gz 1
```

On the Sanger farm, `sangerHPC.sh` pulls the container image and submits one job array task per line of `data/rerun.csv` (`bsub < sangerHPC.sh`).

For large batches, use `src_ind/run_batch.sh`. It keeps the batch inside the team377f lustre file quota (5.3 million files, shared by the team), which hundreds of thousands of runs at 4 files each would exceed. It works in three steps:

1. **Quota check.** `lfs quota -g team377f`: the team's free files against the most the batch holds at once (about 20 per queued job).
2. **Simulations.** `tpnMassRun.nf` (Nextflow) submits one LSF job per run (`sim_run.sh`), at most 9,999 queued at once (`params.queueCap` in `src_ind/nextflow.config`). Each run works on its node's local disk, as runs take from minutes to about 4 days. When it ends it leaves one file on lustre, `data/stage/<batch>/<rep>_<sce>-<job>.tar`, with every output (`ana--*.rda`, `ana--*.pdf`, `tPn--*.rda`, the log `pj02-nf-<rep>_<sce>.log`) and the run's summary for `ana_contour.r`. Every `--every` seconds `run_batch.sh` calls `pack_runs.sh`. It merges staged runs into bundles of `--bundle` runs (2 files each: `data/arc/<batch>/bundle-*.tar`, `data/sum/<batch>/bundle-*.rds`), adds the finished runs to `data/sum/<batch>/done.csv`, and removes Nextflow's task folders of ended jobs. It then checks the quota: below `--floor` free files it warns, below `--stop` it stops Nextflow cleanly.
3. **Contour maps.** After the last run and the last bundle, `bsub -K < ana_contour.sh` maps this batch alone (`sums=data/sum/<batch>`, `rerun=` its run list, `tag=<batch>`). Batches share scenario numbers — the special batches are a subset of `data/rerun.csv` run on another gene fitness table — so one map covers one batch.

`<batch>` is the run list's name, e.g. `rerun`. A run without a completion line is retried (`--retries`, default 2), and every attempt is staged, so its log is kept. Runs that never finished are written to `data/<batch>_failed.csv` when the pipeline ends cleanly. Every path is absolute, and a job that cannot see the project folder fails and is retried.

**Restarts.** Run the same command again at any point (driver job ended, host rebooted, quota pause, Ctrl-C). It packs every staged result first, part bundle included, so a run that ended just before the stop counts as done before Nextflow reads the list. Runs in `done.csv` are skipped, and runs still held by a live LSF job (`data/stage/<batch>/claims/`) are not submitted again. So a restart never reruns a finished run or doubles a running one, even after Nextflow's task folders are gone. A finished batch goes straight to step 3. Only one coordinator runs at a time (lock file `work/.run_batch.lock`).

Usually `run_batch.sh` is left to LSF, as the driver job `run_batch.bsub` (basement queue, 30-day limit). Two hours before that limit LSF warns the job (`URG`): it stops submitting, leaves the running simulations to finish, and submits itself again, so a batch of any length carries on without anyone watching.

The warning is `URG` rather than `USR2` because LSF signals **every** process of the job, not just the script: Nextflow's Java crashes on an outside `USR2`, which is its own suspend signal. `URG` does nothing to a process that has not asked for it. For the same reason `run_batch.sh` shields what it starts (`tee`, Nextflow, `pack_runs.sh`, `bsub`) from `USR1`/`USR2`, so a pause reaches only the script — before that, a pause killed `tee` and then the script itself on its next log line.

```bash
cd src_ind && bsub < run_batch.bsub                      # whole batch, then ana_contour.sh
RB_ARGS="-- --rerun ../data/rerun_failed.csv" bsub < run_batch.bsub   # runs that did not finish, as a batch of their own
tail -f ../work/run_batch-$(date +%Y%m%d).log            # follow it
bkill -s USR1 -J pj02batch                               # pause: no new runs, running ones finish
bkill -J pj02batch                                       # stop everything
```

The same thing in the foreground, from `src_ind/` inside a `tmux` session on the head node (detach with Ctrl-b d; closing the window stops the batch):

```bash
tmux new -s pj02
cd src_ind
bash run_batch.sh                                        # whole batch, then ana_contour.sh
bash run_batch.sh -- --rerun ../data/rerun_failed.csv    # runs that did not finish, as a batch of their own
bash run_batch.sh -- --arc /nfs/<team volume>/pj02/arc   # bundle tars on NFS instead of lustre
```

`run_batch.sh` options: `--floor` (warn below this many free files, 50,000), `--stop` (stop Nextflow below this, 20,000), `--share` (largest share of the free files the batch may hold, 0.5), `--every` (seconds between packing rounds, 600), `--bundle` (runs per bundle, 2,000), `--lock-wait` (seconds to wait for another coordinator, 0; the driver job uses 7,200), `--no-contour`, `--contour-only`, and for a lane (see [Everything on the normal queue](#everything-on-the-normal-queue-priorunsh)) `--lane`, `--cap` (most jobs of this copy at once) and `--sp` (LSF priority of its jobs, 1-100, default 50). `tpnMassRun.nf` options go after `--`: `--rerun` (run list, default `data/rerun.csv`), `--batch`, `--stage`, `--sum`, `--arc` (folders), `--pull false` (keep the current container), `--queue` (default `week`), `--mem` (MB per run), `--retries`, `--budget` (minutes per job; above 0 a run too long for the queue's limit is spread over several jobs, see [Which queue](#which-queue-and-why-runs-are-chunked)), `--chunks` (the most jobs one run may take), `--exclude 'node-a node-b'` (hosts to avoid) and `--lsfExtra` (more `bsub` options for every job). The log is `work/run_batch[-<lane>]-<date>.log`. To look at one run, find its bundle tar in `data/arc/` and extract the run's own tar from it. `pack_runs.sh` can also be run by hand (see its header).

### Special batches (`christmasRun.sh`)

`src_ind/christmasRun.sh` runs every batch of the study one after another and maps each one. It is a coordinator on top of `run_batch.sh`, so only one batch ever holds lustre files and the quota rules above still apply.

```bash
tmux new -s pj02
cd src_ind
bash christmasRun.sh                              # everything, in the order below
bash christmasRun.sh --only xmas1 --only xmas2    # the two special batches only
bash christmasRun.sh --only evolving              # the 1000-generation batch only
bash christmasRun.sh --maps-only                  # remap what has been packed so far
```

`christmasRun.sh` holds the shell for as long as the batches run, hence `tmux`; closing the window stops them. The weekly maps are a separate LSF job and need no shell of their own:

```bash
cd src_ind && bsub < ana_weekly.sh
```

| Step | What it does |
|---|---|
| 0 prep | One LSF job: pull the container into `src/`, remake the measured fitness tables (`gFitness.r`), write the special tables (`gFitness_special.r`) and each special batch's settings file |
| 1 `xmas1` | Special batch on **flat** gene fitness: every gene of the reference GFF at fitness 1, so no gene is ever essential |
| 2 `xmas2` | Special batch on **full** gene fitness: no gene at 0 and no gene of the GFF missing — zeros and genes absent from the measured table take its smallest fitness above 0 (`gIn()` reads a missing gene as fitness 0, so leaving one out would make it essential after all) |
| 3 `main` | The parameter space apart from its all-evolving runs (`data/rerun-main.csv`), 200 generations each, on the measured tables |
| 4 `evolving` | The all-evolving runs (`data/rerun-evolving.csv`), 1000 generations each, chunked across several jobs |
| 5 `stragglers` | Whatever each batch gave up on (`data/<batch>_failed.csv`), once more on the long queue, where a chunk is worth days rather than hours, under the same batch name |
| 6 maps | One `ana_contour.sh` job per batch, each with its own `tag=` (8 GB for the two special batches, which are small; `ana_contour.sh`'s own 96 GB for the rest) |

Both special batches run the same 1,080 runs (`data/rerun-xmas.csv`) and differ only in their gene fitness table, so they are kept apart by batch name: `data/sum/xmas1/` and `data/sum/xmas2/`, mapped to `res/ana_contour--<date>-xmas1.*` and `...-xmas2.*`.

A batch runs on its own settings file, which is how it gets its own fitness table: `christmasRun.sh` copies `data/input.csv` to `data/input-xmas1.csv` and `data/input-xmas2.csv` with the `gene fitness` line pointing at `gFitness-flat.csv` or `gFitness-full.csv`, and passes it as `tpnMassRun.nf --input` (with `--fitness false`, which keeps the tables in `data/` as step 0 made them). `sim_run.sh` copies that file, the GFFs and every `*-gFitness*.csv` to the node, and `func.r` builds the table name from the `gene fitness` line and the cell type's accession.

The main batch runs for weeks, so it can be left to LSF instead of `tmux`: run the special batches here (`--only xmas1 --only xmas2 --no-maps`), submit the main one as its own driver job (`bsub < run_batch.bsub`), then map everything with `bash christmasRun.sh --maps-only`.

`christmasRun.sh` needs these in `data/`: `input.csv`, `tnseq.csv`, the GFFs, and the run lists `rerun-main.csv`, `rerun-evolving.csv` and `rerun-xmas.csv` from `setScenario.r`. Its log is `work/christmasRun-<date>.log`; each batch also keeps its own `work/run_batch-<date>.log`.

#### Which queue, and why runs are chunked

The two usable queues are very unlike each other (`bqueues -l normal week`):

| Queue | Run limit | Hosts | Jobs at once, cluster-wide |
|---|---|---|---|
| `normal` | 12 h | `standard_hosts`, ~15,000 slots | no cap |
| `week` | 7 d | `basement_hosts`, ~3,300 slots | 3,000 |

`week` is a far smaller machine than `normal` and is capped, so steps 1–4 run on `normal` (`--queue`) and `week` is kept for step 5 (`--long-queue`). The GPU queues cannot be used at all: `gpu-long` and `gpu-week` do not exist on farm22, and the farm's submission hook rejects a job sent to `gpu` or `gpu-basement` without a GPU request, which these runs have no use for.

A 200-generation run fits 12 h comfortably — of 5,639 measured runs, 99.5% finished inside it and the longest took 27.6 h — so step 3 needs nothing special. A 1000-generation run does not, so step 4 is chunked: `tpnMassRun.nf --budget` gives each job that many minutes, and when the budget runs out `simulate.r` stops at its next save and prints `simulation paused`. `sim_run.sh` leaves the state in `data/tPn--<rep>_<sce>.rda` and exits 67, which Nextflow answers by submitting the run again; the next job loads that state and carries on. Because `tpnSave()` keeps the generation reached and the random number state along with the records, a chunked run gives exactly what one uninterrupted run gives — `test_simulation.r` checks that. `--chunks` caps how many jobs one run may be spread over; a run that is still unfinished then goes to `data/<batch>_failed.csv` for step 5.

A run that LSF kills at the queue's run limit is not retried: `tpnMassRun.nf --limitExit '140'` (`SIGUSR2`, the exit code seen on farm22) sends it straight to `data/<batch>_failed.csv`, because another attempt on the same queue would be killed at the same point. Pass `--limitExit ''` to retry them like any other failure.

A run that LSF kills at its **memory** limit is given more instead: exit 130 (`SIGINT`, `--oomExit`) buys the next of `--memSteps`, 32 GB and then 64 GB, and only past the last step does the run go to `data/<batch>_failed.csv`. The kills are counted per run in `data/<batch>_oom.csv`, so a later pass or a new driver job starts such a run at the memory it had reached rather than back at `--mem`. Exit 130 was read as a run-limit kill until 22 Dec 2026, when the `xmas1` runs began dying at 8 GB after about three hours.

Step 5 is chunked too, with `--long-budget` just under `week`'s 7-day limit, so no run is long enough to defeat the pipeline: one that needs more than one go there simply takes another. For the very worst runs, `--long-queue basement` gives 30 days a chunk on the same hosts.

A paused run costs one lustre file and tens of MB until it finishes, which the quota check in `run_batch.sh` already allows for.

#### Everything on the normal queue (`prioRun.sh`)

When `week`, `basement` and `long` are all full — as on 21 Dec 2026 — nothing can be booked for days at a time, and the pipeline would simply wait. `src_ind/prioRun.sh` runs the batches that matter most on the `normal` queue alone: `xmas1`, then `xmas2`, then `evolving`, each to the end.

```bash
cd /lustre/scratch125/pam/teams/team377/ph17/pj02/src_ind && bsub < prioRun.sh
tail -f ../work/prioRun-$(date +%Y%m%d).log   # follow it      bjobs -J pj02prio   # what runs
bkill -s USR1 -J pj02prio                     # pause: running simulations finish; bsub < prioRun.sh carries on
```

Per batch it writes the runs not finished yet (the run list minus `data/sum/<batch>/done.csv`) to that batch's own list and gives them to `run_batch.sh` chunked, `--budget 600` of a 12 h job, so a run that outlasts the job saves and carries on in the next one. Stragglers get the same treatment rather than the long queue: each pass lists what is still unfinished and resumes it (`--budget 480`), and a run killed at the run limit is retried from its save instead of given up. A batch is abandoned only after two passes in a row finish no further run, and its remainder goes to `data/<batch>_unfinished.csv`. The job itself holds the 12 h limit the same way everything else here does: LSF warns it (`URG`) two hours before, `run_batch.sh` stops submitting and lets running simulations finish, and `prioRun.sh` submits itself again.

**Two batches side by side.** One copy of `run_batch.sh` cannot run two batches at once, and the queue was never the limit here — 9,999 jobs is the cap it sets itself. A **lane** is a second copy run beside the usual one, with its own lock, log, state, task folders (`nf-work-<lane>`) and LSF job names (`<lane>-SIM_(..)`), so neither touches the other's jobs; the two caps are shares of the 9,999, and `--sp` puts the lane below the default priority of 50 so the usual copy's jobs still start first. A lane claims its batches in `work/prioRun-owner-<batch>`, which any other copy obeys. The one rule is that the batches must not share run keys: a paused run's save is `data/tPn--<rep>_<sce>.rda` whatever the batch, so `xmas1` and `xmas2` cannot be lanes of each other, while `evolving` can run beside either.

```bash
PR_LANE=evolving PR_BATCH=evolving PR_CAP=9000 PR_SP=10 bsub -J pj02evo < prioRun.sh   # evolving beside the xmas batches
```

#### Weekly maps while the batch runs (`ana_weekly.sh`)

```bash
cd src_ind && bsub < ana_weekly.sh
```

`src_ind/ana_weekly.sh` maps the model space every Monday at 09:00 for as long as any batch is still running, so the picture so far can be reviewed without stopping anything. Each run books the next Monday first (`bsub -b`, so LSF holds one job as `PEND` until then), then submits one `ana_contour.sh` job per batch that has summaries by then (`christmasRun.sh --maps-only --no-wait`, so the maps run side by side and the weekly job itself is over in seconds). Once every batch is marked finished it submits one last round and books nothing more, so the chain ends with the final maps.

`bjobs -J pj02weekly` shows what is booked; `bkill -J pj02weekly` stops the weekly maps without touching anything already submitted. `AW_BATCH` sets which batches to watch.

### Minimal directory layout

The model runs inside the Apptainer image (`transposondynamics_latest.sif`, pulled from `ghcr.io/nickjcroucher/transposondynamics`). The image holds the model scripts (`/src`) and the scenario tables (`/raw`, built from this repository), so a simulation needs only the image and a `data/` folder, which is mounted into the container as `/data`. `ana_contour.r` runs outside the container, so it needs its own copy of the scenario tables in `raw/`; it checks them against the image's `/raw`, since scenario numbers mean nothing without the tables the runs used. The scripts find their files through paths relative to their own folder (`../data`, `../work`, `../res`, `../raw`), so these folders sit side by side under one project folder.

The two pipelines normally run one after the other in the same project folder: the simulations (`sangerHPC.sh`, or `run_batch.sh` for large batches), then the contour maps (`ana_contour.sh`; `run_batch.sh` submits it itself). Tags show which one uses each item: **[sim]** simulation, **[ana]** `ana_contour.sh`.

```text
project/
├── src/
│   ├── transposondynamics_latest.sif   [sim, ana] the model: scripts in /src, tables in /raw (sangerHPC.sh pulls it);
│   │                                              ana_contour.r checks raw/ against it (needs apptainer)
│   ├── sangerHPC.sh                    [sim] job-array submission: bsub < sangerHPC.sh
│   └── sangerHPC_child.sh              [sim] one array task
├── src_ind/
│   ├── christmasRun.sh                 [sim, ana] every batch in turn (special batches, then the main one) and a map per batch
│   ├── ana_weekly.sh                    [ana] LSF job: maps every batch each Monday 09:00 while the batches run
│   ├── run_batch.sh                    [sim, ana] large batches: quota check, tpnMassRun.nf + pack_runs.sh, then ana_contour.sh
│   ├── run_batch.bsub                  [sim, ana] LSF driver job for run_batch.sh: bsub < run_batch.bsub
│   ├── prioRun.sh                      [sim] LSF driver job: xmas1, xmas2 then evolving to the end, normal queue only
│   ├── tpnMassRun.nf, nextflow.config  [sim] Nextflow driver: one LSF job per run, at most 9,999 queued
│   ├── sim_run.sh, ana_condense.r      [sim] one run on node-local disk, staged as 1 file with its summary
│   ├── pack_runs.sh, ana_bundle.r      [sim] staged runs -> bundles (tar + merged summary), done.csv
│   ├── ana_read.r                      [sim, ana] reads a run's log and ana file (shared by ana_condense.r and ana_contour.r)
│   ├── ana_contour.sh                  [ana] bsub < ana_contour.sh
│   └── ana_contour.r                   [ana]
├── raw/                                [ana] from this repository, same version as the image (the simulations use the image's /raw)
│   ├── scenario.csv.gz                 (read as is; a plain scenario.csv is used only if the .gz is absent)
│   ├── template-tpn.csv
│   └── template-host.csv
├── data/                               [sim] mounted as /data
│   ├── input.csv                       [sim] run parameters
│   ├── tnseq.csv                       [sim] D39 Tn-seq counts; sangerHPC.sh / tpnMassRun.nf remake GCA_000014365-gFitness.csv from it
│   ├── GCA_000014365.gff               [sim] haploid reference genome (S. pneumoniae D39), from ref_genome_prep.sh
│   ├── GCA_000014365-gFitness.csv      [sim] haploid gene fitness
│   ├── GCA_000146045.gff               [sim] diploid reference genome (S. cerevisiae S288C), from ref_genome_prep.sh ... diploid
│   ├── GCA_000146045-gFitness.csv      [sim] diploid gene fitness, from SATAY counts (satay_fit.sh)
│   ├── rerun.csv                       [sim, ana] every run: "seed index,scenario number" per line; the runs to map
│   ├── rerun-main.csv                  [sim, ana] rerun.csv without its all-evolving runs: 200 generations each
│   ├── rerun-evolving.csv              [sim, ana] the runs of rerun.csv that run 1000 generations, a batch of their own
│   ├── rerun-xmas.csv                  [sim, ana] the special batches (christmasRun.sh)
│   ├── input-xmas1.csv, input-xmas2.csv  [sim] christmasRun.sh: data/input.csv with another gene fitness table
│   ├── GCA_000014365-gFitness-flat.csv   [sim] every gene at fitness 1 (gFitness_special.r)
│   ├── GCA_000014365-gFitness-full.csv   [sim] no gene at 0, no gene missing (gFitness_special.r)
│   ├── stage/<batch>/                  [sim] run_batch.sh: one file per ended run until packed; claims/ of running jobs
│   ├── sum/<batch>/bundle-*.rds        [sim → ana] run_batch.sh: one summary per bundle, read by ana_contour.r (sums=); done.csv
│   ├── arc/<batch>/bundle-*.tar        [sim] run_batch.sh: every output of every run of a bundle
│   └── ana--*.rda, tPn--*.rda          [sim → ana] sangerHPC.sh: written by each run; ana_contour.r reads the ana files (and a few
│                                                   tPn files for the table check when there is no image)
├── work/                               [sim → ana] job logs (sangerHPC.sh: ana_contour.r finds each run's "simulation completed" line here)
└── res/                                [ana] output, created by ana_contour.sh
```

Each run writes `tPn--<seed>_<scenario>.rda` (simulation record), `ana--<seed>_<scenario>.rda` (summary) and `ana--<seed>-<scenario>.pdf` (plots), and a log: in `data/` and `work/` with `sangerHPC.sh`, inside its bundle's tar with `run_batch.sh`.

### Requirements

- Apptainer (or Docker) to run the image `ghcr.io/nickjcroucher/transposondynamics`, which `env.yaml` and the `Dockerfile` build with R and every package the model needs. R itself is needed outside the image only for the analyses in `src_ind/` and the tests (`testthat` ≥ 3.0.0 and `withr`).
- Internet access: `func.r` and `func_analysis.r` source helper scripts (`eta.r`, `colour.r`) from GitHub at start-up.
- `data/<accession>.gff` for each cell type (`data/GCA_000014365.gff`, `data/GCA_000146045.gff`), made by `bash ref_genome_prep.sh [input.csv] [haploid|diploid]` (needs NCBI `datasets`). The model looks for GFFs only in `data/`, and exactly one may match each accession.
- `data/<ref>-gFitness.csv` per cell type (e.g. `data/GCA_000014365-gFitness.csv`), made by `gFitness.r` from Tn-seq counts (`data/tnseq.csv`). `<ref>` is that cell type's `ref genome` value up to its first `.`. A cell type without its table runs with every gene at fitness 1 (no essential genes), and the run log says so.
- The scenario tables (`raw/template-tpn.csv`, `raw/template-host.csv`, `raw/scenario.csv.gz`, made by `setScenario.r`) are built into the image; a change to them reaches the simulations only through a new image.

## How the model works

### Genome and population

- **Genome.** The GFF of the host's cell type gives the gene order. A genome of several chromosomes (yeast) is read as one circle, with the chromosomes joined end to end in file order. A gene annotated in several pieces (exons) spans its first to last base. Each gene owns the intergenic region in front of it, and the first gene's intergenic region spans the origin. Every host carries two chromosome copies, numbered 0 and 1. In a haploid these are sister copies of one replicating genome; in a diploid they are homologues.
- **Population.** The population size is constant (`host organism constant population size`, 1,000 by default).
- **Genotypes.** At the start, each host draws its genotype from a small pool of genome variants (`host genome variation`). Each variant carries a Poisson number of transposons (at least 1). They are placed at random but never in genes with fitness below 0.01.
- **Transposon traits.** Each transposon carries its own traits: size, jump rate, copy rate, how those rates are modified, and copy direction. It also carries a `valid` flag: a transposon that another insertion lands inside becomes invalid, and an invalid transposon can no longer jump or copy.

### One generation

```mermaid
flowchart TD
    S([Start]) --> I[Initial population]
    I --> R[Record generation]
    R --> P{Plot generation?}
    P -- yes --> PS[sim_summary.r]
    P -- no --> E{Last generation?}
    PS --> E
    E -- yes --> X([Final summary and export])
    E -- no --> F1

    subgraph REP [1. Reproduction]
        F1[Fitness per chromosome copy] --> F2[Penalise unrepaired breaks]
        F2 --> F3{Any fitness above 0?}
        F3 -- yes --> F4[Sample parents by fitness]
    end

    subgraph TPN [2. Transposon activity]
        T1[Set jump and copy rates] --> T2[Jump]
        T1 --> T3[Copy]
        T2 --> T4[Overlap check]
        T3 --> T4
        T4 --> T5{Any transposons left?}
    end

    subgraph REC [3. Recombination]
        C0{Recombination possible?} -- yes --> C1[Pick hotspot blocks]
        C1 --> C2[Choose one donor per block]
        C2 --> C3[Swap transposons in blocks]
    end

    F4 --> T1
    T5 -- yes --> C0
    C0 -- no --> H[Harmonise records]
    C3 --> H
    H --> NX([Next generation: back to Record generation])
    F3 -- no --> XH([Host population eliminated])
    T5 -- no --> XT([Transposons eliminated])
    XH --> X
    XT --> X
```

1. **Record.** Every generation is added to the in-memory records. Every `plotEvery` generations, and once at the end, the records are saved to `tPn--<seed>_<scenario>.rda` and `sim_summary.r` updates the plots.
2. **Reproduction (Wright–Fisher).**
   - Each chromosome copy's fitness is the product, over its transposons, of the fitness of the gene each one sits in (1 for an intergenic site), minus size × `transposonEffect`, with a floor of 0.
   - A copy with an unrepaired break from the last generation gets fitness 0. So does the whole host if both haploid sister copies were broken.
   - If every fitness is 0, the host population is eliminated and the run stops. This is tested both before and after the breaks are applied, since a round of breaks can take the last survivors with it.
   - Parents are sampled in proportion to fitness. A haploid offspring gets one sampled copy, duplicated; a diploid gets two.
3. **Transposon activity.**
   - Rates are set per transposon. `charlesworth` divides them by the host's transposon count, `evolving` multiplies them by heritable noise, and genotoxic generations can silence or boost jump rates.
   - Jumps are described in the next diagram.
   - Copying inserts a Poisson number of copies (at least 1) at random sites. A copy is kept only if its direction from the origin matches `copyDir`.
   - An insertion that lands inside another transposon makes that transposon invalid.
   - If no transposons are left, the run stops.
4. **Recombination** (only if `recom > 0`). Hosts with a recombination-machinery gene disrupted on both copies skip it. For the rest, the number of hotspot genes is Poisson, scaled by `recom` and genome size. Hotspots grow into blocks, each block takes its DNA from one donor, and the recipient's transposons in that DNA are swapped for the donor's. See [Recombination](#recombination).
5. **Harmonise.** Transposon records from all stages are merged and checked for overlaps, and the next generation starts.

### What happens when a transposon jumps

A jump cuts the transposon out of its site and leaves a gap there. What the gap is depends on the cell, because the model's two copies mean different things: in a prokaryote they are the two strands of one molecule and a transposon is single-stranded, so one jump nicks a strand; in a diploid they are homologous chromosomes from different genotypes and a transposon is double-stranded, so one jump breaks a chromosome. Either gap is repaired from the other copy with probability `homologousAutoRecom`, inherited as the parents' mean and open to evolving (`hAReomH1`). A *prokaryote* double-strand break is something else: both strands losing their element at the same site in one generation. This model gives prokaryotes no non-homologous end-joining, so that is always lethal.

```mermaid
flowchart TD
    J[Transposon jumps] --> N[Lands at a random site]
    J --> B{Gap repaired?}
    B -- yes --> H{Other copy has it at that site?}
    H -- yes --> K[Source site gets it back]
    H -- no --> E[Source site repaired clean]
    B -- no --> F[Gap recorded in tpnFail]
    F --> L1[That copy: fitness 0]
    F -. recombined over .-> R[Gap cleared]
    J --> D{Prokaryote: both strands lost it?}
    D -- yes --> L[Double-strand break, no NHEJ: host fitness 0]
```

- **Landing site.** The new site is uniform over both copies, so a transposon can move to the other copy.
- **Repair.** The gap is repaired with probability `homologousAutoRecom`, copying the matching stretch of the other copy. In a prokaryote that is the complementary strand, which carries the same element at the same position, so the source site always gets it back — the element ends up at both sites. In a diploid it is the homologous chromosome, which may carry nothing there, and then the site is repaired clean and the element is gone.
- **Unrepaired gap.** It is recorded in `tpnFail`, and that copy has fitness 0 in the next generation. If recombination that generation covers the broken gene, the gap is cleared.
- **Prokaryote double-strand break.** If both strands lose their element at the same site in one generation, the host's fitness is 0 in the next generation, repaired or not.

So a copy that loses its last transposon to an *unrepaired* gap cannot become a parent: it has fitness 0 that generation. A *repaired* gap costs nothing, so if the template held nothing at that site the copy is left transposon-free and goes on reproducing. Only a diploid reaches that state — a prokaryote repairs from the complementary strand, which always carries the element — which is why the transposon-presence checks in `simulate.r` apply to `recom = 0` runs only when the host is haploid or `homologousAutoRecom` is 0.

### Recombination

- **Who recombines.** A host recombines only if `recom > 0` and it still has at least one working copy of every recombination-machinery gene (`genes for recombination mechanism` in `input.csv`).
- **Hotspots and blocks.** Hotspot genes grow into contiguous blocks (`gRc.prob`, `gpSel`). Blocks can wrap past the last gene back to the first.
- **Donors.** Each block takes all of its DNA from one donor: another host and one of its copies for haploids, or the host's own other copy for diploids.
- **`asymmetricRecom`.** Which other host donates a block to a haploid recipient. With `FALSE`, every other host is equally likely. With `TRUE`, a host's chance falls linearly with the length it carries for that block (`w = sum(L) - L`, `gRc.donor` in `func.r`), so the longest copy — a block whose genes hold the most transposon DNA — is the least likely donor. A host whose copy of a block gene is broken (`tpnFail`) never donates it. Diploids recombine with their own second copy, so the parameter does not apply to them.
- **Exchange.** In each block, the recipient loses the transposons in the block's genes and in the intergenic regions between those genes. It gains the donor's transposons at the same positions, on the same recipient chromosome. If both recipient copies take the same donor segment, both receive the donor's transposons.
- **`recomH1`.** With `homeostatic`, the recombination rate rises with transposon load (genome size). With `switch`, it doesn't.

## Inputs

### `raw/input.csv`: run parameters (`Type,Value,Note`)

| Type | Meaning |
|---|---|
| `ref genome haploid`, `ref genome diploid` | Assembly accession per host cell type (`cell` in the host template); `data/` must hold one GFF whose file name contains it (up to its first `.`), and it tags that cell type's gene fitness table |
| `gene fitness` | Gene fitness table path, without the reference tag: `../data/gFitness.csv` means `../data/<ref>-gFitness.csv` for each cell type, as written by `gFitness.r`. Genes missing from the table get fitness 0; a missing table gives every gene fitness 1 |
| `genes for recombination mechanism haploid`, `... diploid` | `;`-separated locus tags per cell type |
| `essential gene scheme` | `strict` (fitness 0 only), `relaxed` (below 25th percentile set to 0), `core` (below median set to 0) |
| `host organism constant generation number` | Generations to simulate (200) |
| `evolving hypotheses generation number` | Generations instead of the line above when `jumpH1`, `copyH1` and `hAReomH1` are all `evolving` (1000): drift needs longer to show. Leave the line out and every run uses the constant number |
| `host organism constant population size` | Hosts per generation |
| `host genome variation` | Number of starting genome variants |
| `host genetic variation` | Allelic variation per gene (1–26), used to label genotypes |
| `transposon population size per genome mean` | Poisson mean of starting transposons per variant |
| `percentage transposon perturbation genotoxic` | % chance a transposon cannot jump in a genotoxic generation |
| `percentage chance transposon perturbation boost` | % chance its jump rate is multiplied in a genotoxic generation |
| `percentage amplitude transposon perturbation boost` | That jump-rate multiplier, in % |
| `full result` | `yes` keeps every generation in the output; otherwise 11 evenly spaced generations |

### Scenario tables (made by `setScenario.r`)

- **`raw/template-tpn.csv`** has one row per transposon type: `gene, location, generation, valid, uniqID, size, jumpRate, jumpH1, copyRate, copyH1, copyDir`. `jumpH1` and `copyH1` are `fixed`, `charlesworth` or `evolving`. `copyDir` is `both`, `terminus` or `origin`.
- **`raw/template-host.csv`** has one row per host type: `recom, recomH1, cell, essentialGeneMaxFitness, homologousAutoRecom, hAReomH1, transposonEffect, asymmetricRecom, genotoxic`. `essentialGeneMaxFitness` is the gene-fitness cut-off below which a gene counts as essential (no starting transposon lands in it). `asymmetricRecom` sets how a haploid recipient picks its donor (see [Recombination](#recombination)). `genotoxic` is the number of genotoxic events in a run.
- **`raw/scenario.csv`** has `transposon, host` columns: transposon `uniqID`s (`;`-separated for several) and a host-template row number. At 283 MB it is over GitHub's 100 MB file limit, so git tracks `raw/scenario.csv.gz` and ignores the plain file. `setScenario.r` writes both. `simulate.r` and `ana_contour.r` read the `.gz` directly (R unpacks it on the fly, as fast as the plain file), so the container holds only `/raw/scenario.csv.gz` and nothing needs unpacking after cloning. Given a plain `scenario.csv` path that does not exist, `simulate.r` uses the `.gz` beside it.

`func.r` picks the files ending in `-tpn.csv` and `-host.csv` from `raw/`, so keep exactly one of each there.

`setScenario.r` also writes the run lists, each a `seed index,scenario number` per line against the scenario table it has just written:

| Run list | Runs |
|---|---|
| `data/rerun.csv` | every run of the study: every jump and copy rate and hypothesis, every recombination rate, both cell types, `homologousAutoRecom` 0 / 0.5 / 1, both `asymmetricRecom` values, 10 replicates. `christmasRun.sh` runs it as the two batches below, not as one |
| `data/rerun-main.csv` | everything in `rerun.csv` except the all-evolving runs, 200 generations each: the batch that fits a 12 h queue as it is (1,321,920 runs) |
| `data/rerun-evolving.csv` | the runs of `rerun.csv` whose three hypotheses all evolve, which run for 1000 generations: a batch of its own, chunked across several jobs, and mapped on its own (77,760 runs) |
| `data/rerun-xmas.csv` | the special batches (see [Special batches](#special-batches-christmasrunsh)): no gene recombination across every jump and copy rate, all three hypotheses fixed, `homologousAutoRecom` 0, 0.5 and 1, haploid, everything else at its default |

Scenario numbers are positions in `raw/scenario.csv`, so **any change to the templates renumbers every scenario**: rerun `setScenario.r`, copy the new `data/rerun*.csv` and `raw/scenario.csv.gz` across, and treat earlier results as belonging to the old numbering.

### Transposon notation

Each host's transposons are stored as one string, with transposons separated by `;` and fields by `!`, in the column order of `template-tpn.csv`:

```
g0SPD_1279!430!0!TRUE!QDA!1000!1e-05!fixed!0!fixed!both
```

The first field is `g` (in a gene) or `i` (in the intergenic region in front of it), then the chromosome copy (`0` or `1`), then the locus tag. Next come the position inside that region, the generation the transposon last moved, and the remaining traits.

## Outputs

All outputs go to `data/`, named after the seed index and scenario number:

| File | Content |
|---|---|
| `tPn--<seed>_<scenario>.rda` | Records of every generation so far, saved every `plotEvery` generations and at the end: `rec.transposon` (transposon strings per host), `rec.offspring` (parent rows), `rec.host` (recombined genes as `gene index!donor host!donor copy`), `rec.tpnCount`, `rec.gRecom`, `rec.Fitness`, `rec.rate`, plus the final `sim.df` and genome templates `hOst` |
| `ana--<seed>-<scenario>.pdf` | Plots: genealogy, fitness and copy-number distributions, transposon age, and the fitness and recombination genes hit |
| `ana--<seed>_<scenario>.rda` | The data behind those plots, plus `rec.rate` |

`rec.rate` holds, per generation (row `g + 1`, as `rec.tpnCount`), the rates the population actually ran at rather than the ones the scenario names: `nTpn` (transposons alive), then five columns per rate — `jump*` and `copy*` over those transposons after the `jumpH1` / `copyH1` modifiers (Charlesworth's copy-number suppression, evolving drift) and any genotoxic multiplier, and `recom*` over the hosts, on the `recom` scale after the transposon genome-growth and machinery-disruption modifiers. The five are `Mean` and `SD` over every individual, `LogMean` and `LogSD` of `log10(rate)` over the individuals whose rate is above zero, and `Pos`, how many those were. `ana_contour.r` averages the logs when it draws on a log axis and needs the count to place the zero-rate individuals, so both pairs are kept. Generation 0 is `NA`: its rates are only set in the first cycle.

The console log ends with `simulation completed`, preceded by `Transposons eliminated: gen N` or `Host population eliminated: gen N` if the run stopped early.

## Batch analysis: contour maps

`src_ind/ana_contour.r` maps the outcome of every run listed in `data/rerun.csv` over every parameter of the transposon and host templates: `size`, `jumpRate`, `jumpH1`, `copyRate`, `copyH1`, `copyDir`, `recom`, `recomH1`, `cell`, `essentialGeneMaxFitness`, `homologousAutoRecom`, `hAReomH1`, `transposonEffect`, `asymmetricRecom`, `genotoxic`, and any column added to the host template later (older tables without a column still work). Values are means over finished replicates, and it can run while the batch is still going.

One map covers one run length: the one most of the batch shares. A longer run is read up to that generation, a shorter one is skipped, and every run's status is in `ana_contour--<date>_runs.csv`. So the all-evolving runs, which simulate 1000 generations instead of 200, appear in the main map over its first 200 generations and get a map of their own from `rerun=../data/rerun-evolving.csv`. `tag=` is added to the output names, so several batches can be mapped into `res/` on the same day; on farm22 these options go through `ANA_OPT` (see the header of `ana_contour.sh`).

The interactive page has three drop-down lists above the plot:

- **x** and **y:** the parameters on the horizontal and vertical axes.
- **z:** an optional third parameter. Leave it at "none (2D)" for a flat map, or pick a parameter for a 3D plot.
- **Every other parameter is held fixed** at the value set by its own control below the plot: a slider for numeric parameters, a drop-down list for categorical ones. The controls for the axis parameters are greyed out, and so are those for parameters with only one value in the batch.
- **A generation slider** chooses the time point.

What the plot shows:

| View | Share of transposon-free hosts | Total transposon count |
|---|---|---|
| 2D (z = none) | Heatmap, at 50% opacity | Contour lines at fixed levels, each piece labelled with its value |
| 3D (z chosen) | Marker colour | Marker size, and grey isosurfaces (3D contour lines) that a "surfaces" box switches off |

A **flip** box swaps the two columns, so the total takes the colour scale (and its colour bar) and the transposon-free share the contour lines or the marker size and isosurfaces. `flip=TRUE` starts the page that way and flips the PDF as well.

### The realised-rate trace

Both views carry pink (`#ff00ffff`) traces of the rates the runs actually ran at, from `rec.rate`. **One trace per scenario**, never several scenarios averaged together: each parameter combination on view keeps its own, holding only the average over its own replicates, so a trace sits beside the grid point its scenario was run at and shows where that scenario drifted to. Each has one point per generation up to the one on the slider, joined point to point (plot type `b`), so earlier generations stay on the plot as the slider moves. The coordinates are the mean realised rate on each axis, which is why the traces are drawn only while every axis holds one of the three rates `rec.rate` records: jump rate, copy rate or gene recombination rate. On any other axis they are hidden and the box beside the switch says so; a "rate trace" box switches them off.

Each point sits inside its 95% confidence region at alpha 0.3: an ellipse in 2D, an ellipsoid in 3D. Within a scenario the replicates are pooled over the individuals behind them (transposons for the jump and copy rate, hosts for the recombination rate), so the mean is weighted by those counts and the spread adds each replicate's own spread to the spread between replicates; the half-width is then `1.96 x sd / sqrt(n)` for that scenario alone.

**Averaged on the axis's own scale.** The rates get log axes, so the pooling is done on `log10(rate)` and the point is a *geometric* mean. Dot and region therefore mean the same thing as the axis they are drawn against: the region is symmetric about its point as you see it, and a point halfway between two ticks is halfway in orders of magnitude. It matters within a scenario too, because the individuals in one run do not share a rate — Charlesworth suppression divides each transposon's rate by the copy number of the host carrying it, so the spread is multiplicative, and an arithmetic mean of it would sit above the bulk of the transposons and carry a region that looks lopsided once drawn on the axis. Hovering a point gives the rate it stands for (10 to the power of the mean) with its interval, which is then uneven in rate units — that asymmetry is real and belongs in the readout, not in the picture. An individual whose realised rate is exactly 0 is placed on the axis's own zero mark, one step below the smallest positive value, exactly where the grid's `0` sits; `rec.rate` counts those separately (`...Pos`) so they are neither dropped nor fed to a logarithm. If a batch's rate grid is too narrow for a log axis, that axis stays linear and its mean is the plain arithmetic one — the rule is always "match the axis".

The trace needs runs whose `ana` file carries `rec.rate`; runs made before it was recorded simply have none, and the page then leaves the trace out. In the bundle summaries the rates are kept only every 5 generations, which is the generation slider's own default step, so `step=5` gets a point on every generation it can show and a smaller `step=` gets them only every 5th — the script says so on screen when that happens. The saving is on disk, not in memory (the matrix keeps its shape): measured on 201-generation runs, about 4.2 GB of summaries for the full 1,399,680-run batch against 6.0 GB at every generation. `rates=FALSE` leaves them out of the page altogether.

The total is shown on a linear scale by default (`logTotal=TRUE` switches to log10(total + 1)). Numeric parameters that span several orders of magnitude, such as the rates, get a log axis with 0 one step below the smallest positive value. A parameter can sit on one axis only: choosing one that's already on another axis swaps the two.

**Why contour lines are open segments:** each cell is one parameter combination, and the lines are drawn between cell centres. A line ends where it meets the outermost centres, so it stops half a cell short of the plot's edge, and it is cut wherever a cell has no finished runs. A line closes into a loop only when the total peaks or dips inside the grid. Over a grid of 6 rate values the total usually rises steadily in one direction, so most lines run from one side to another. Each piece carries its own value label.

Plotly can't draw a 3D surface through missing points. So when some x-y-z combinations have no finished runs yet, they're filled with the mean of their neighbours for the surfaces only, and the page says how many. The markers and hover values always show the real data.

On farm22 (normal queue, 4 cores, 96 GB; it reads the bundle summaries in `data/sum/`, `sums=../data/sum`), from `src_ind/`. `run_batch.sh` submits it itself after the simulations; by hand it maps the runs packed so far:

```bash
bsub < ana_contour.sh
```

**The map hands over rather than booking a week.** It runs on the normal queue, which gives 12 h on any standard host with no cap on how many jobs the farm takes; the week queue's 7 d come with the basement hosts and a 3000-job cap, which is kept for the simulation stragglers. A map that needs more than 12 h is not lost: LSF warns the job 20 min before the limit (`-wa URG -wt 20`), `ana_contour.sh` stops the map and submits itself again, and the new job carries on. `URG` for the same reason as the simulation driver, measured on 21 Dec 2026: R installs its own `USR1`/`USR2` handlers at startup and quits on either, whatever the shell that started it ignores, so a job warned by `USR2` would stop the map wherever it happened to be rather than where the script decides. R carries on through `URG`. What carries over is a checkpoint, `res/.ana_contour[-<tag>]_state.rds`, holding the summaries once read and averaged over replicates — the long part of the job — so the next one goes straight to drawing. It is deleted as soon as the maps are written, and ignored if the run list or the summaries have changed since, so a later map never quietly reuses a stale average.

The chain stops after `ANA_MAX` jobs (5 by default, `ANA_MAX=8 bsub < ana_contour.sh`) rather than resubmitting for ever. Hitting that limit means even reading the summaries does not fit in 12 h; map one batch at a time (`ANA_OPT="sums=../data/sum/<batch> rerun=../data/<list> tag=<batch>"`) or drop the rate trace with `rates=FALSE`. Follow a chain with `bjobs -J anaContour`, stop it with `bkill -J anaContour`. Note that `run_batch.sh` waits on the map with `bsub -K`, so a hand-over reads there as a finished map while the next job carries on by itself.

Or directly, with optional `key=value` settings:

```bash
cd src_ind
Rscript ana_contour.r step=10 cores=4
```

| Setting | Default | Meaning |
|---|---|---|
| `data` | `../data` | Folder with the `ana--<rep>_<scenario>.rda` files |
| `rerun` | `<data>/rerun.csv` | Runs in the batch |
| `raw` | `../raw` | `scenario.csv.gz` (or a plain `scenario.csv`) and the transposon and host templates; must be the same tables the simulations used (checked, see below) |
| `sif` | `../src/transposondynamics_latest.sif` | Container the simulations ran in; its `/raw` tables are compared with `raw` |
| `logs` | `../work` | Simulation logs, searched for each run's `simulation completed` line |
| `sums` | none (`ana_contour.sh`: `../data/sum`) | Folder of run summaries (`*.rds`, searched recursively): the bundles of `pack_runs.sh`; when set, runs are read from these instead of `data` and `logs` |
| `out` | `../res` | Output folder |
| `step` | `5` | Generation step of the generation slider in the interactive plot |
| `logTotal` | `FALSE` | Show the raw (linear) total; `TRUE` for log10(total + 1) |
| `flip` | `FALSE` | `TRUE` starts with the total on the colour scale and the transposon-free share on the contour lines or marker size |
| `rates` | `TRUE` | `FALSE` leaves the realised-rate trace out; its per-cell means and SDs are the bulkiest part of the page |
| `resume` | `TRUE` | Keep the checkpoint described above, so a job that runs out of time hands the plots to the next one. `FALSE` neither writes nor reads it |
| `cores` | `$LSB_DJOB_NUMPROC`, else 1 | Parallel workers for reading files |

Outputs, in `res/`:

| File | Content |
|---|---|
| `ana_contour--<date>.html` | The interactive plot described above, about 5 MB. plotly.js is embedded, so it opens offline in any browser and can be sent by email or Slack. Hover a cell or marker for its values and replicate counts. The camera button saves the current view as a PNG, with the generation and fixed parameters in its title. |
| `ana_contour--<date>.pdf` | Static lattice version: jump rate × copy rate, one panel per recombination rate, last generation, one page per combination of the other varying parameters. Each panel carries the rate trace for every generation, with its confidence regions |
| `ana_contour--<date>_cells.csv` | Every plotted value, with every template parameter per row |
| `ana_contour--<date>_runs.csv` | Every run's status, and why each skipped run was skipped |

**Scenario tables must match the simulations.** A scenario number is a row of `scenario.csv`, so it means different parameters in different versions of the tables. The farm jobs run `simulate.r` inside the container, which reads its own copy of `raw/`, while `ana_contour.r` runs outside it and reads `raw=`. If `raw=` holds older or newer tables, every run is silently labelled with the wrong parameters. On 11 Dec 2026 this put the `genotoxic = 0` batch `rerun-hap-evo.csv` on the page as `genotoxic` 1–3. The script stops with an error naming the fix when it finds a mismatch:

1. **Container check:** when `sif` exists and `apptainer` is on the `PATH`, it compares the three table files with the container's `/raw` copies (the scenario table by its unpacked content). `ana_contour.sh` puts farm22's `apptainer` on the `PATH`.
2. **Run-file check (no container):** it compares the transposon IDs recorded at generation 0 in up to 5 of the smallest readable `tPn--*.rda` files with what `scenario.csv` says. This can't see a change that touches only host parameters, and it checks nothing if none of the files are readable yet. A warning says so.
3. **Per-run check:** `ana` files from runs made since this change carry their scenario row (`sCene`, plus `tPn.0` and `host.0`). Every such run is compared with `scenario.csv`.

To fix a mismatch, copy `raw/template-tpn.csv`, `raw/template-host.csv` and `raw/scenario.csv.gz` from the repository into the folder `raw=` points at. No simulation needs re-running.

Which runs count:

- **How a run ended** comes from its farm log, because the `ana` file doesn't record it. A run counts only if it finished: its log has a `simulation completed` line and its `ana` file holds every generation up to that point. A run whose file holds every generation counts even without a log.
- **Skipped runs:** unfinished, missing or unreadable (half-written) files, and runs whose log disagrees with their file. LSF usually writes a job's `.o` log only when the job ends, so runs still on the farm are skipped. An eliminated run whose log was deleted is skipped too.
- **Host population eliminated at gen N:** generations N to the end are NA and are left out of the means.
- **Transposons eliminated at gen N:** generations N to the end have 0 transposons in every host.
- **Logged more than once:** the newest log wins.
- **Matching logs to runs:** logs are matched by content, not by file name. Every file under `logs` (subfolders included) is searched for the `simulation completed <replicate> - <scenario>` line that `simulate.r` prints at the end of each run. So farm `.o` files, local `.txt` logs and renamed files all work.
- **Old logs:** logs left over from an earlier batch with the same replicate and scenario numbers but different settings can be matched too. A log whose ending doesn't fit the `ana` file is rejected, but one that happens to fit is used. Before re-running scenarios with new settings, move the old logs out of `work/`, or point `logs=` at a folder holding only this batch's logs: `Rscript ana_contour.r logs=../work/batch2`.

**Runtime:** a full batch (6,480 runs × 201 generations) should take about 5–10 minutes on 4 cores, plus queue wait. Reading the `ana` files takes most of that (roughly 0.02–0.1 s each, depending on file-system load), and searching the logs most of the rest. The script needs the R packages `plotly`, `jsonlite` and `lattice`, and stops with an install hint if one is missing.

## Yeast Tn-seq data (SATAY)

To test the model on a eukaryote, `src_ind/` has two scripts for the SATAY *Saccharomyces cerevisiae* transposon libraries (Kornmann lab).

### Where the data are

| Source | Content | Used by |
|---|---|---|
| ENA `PRJEB14804` (ERP016475, ArrayExpress E-MTAB-4885) | Raw reads of Michel et al. 2017 ([eLife 6:e23570](https://doi.org/10.7554/eLife.23570)): 7 samples, 7 MiSeq runs, 8.8 GB | `satay_download.sh` |
| ENA `PRJEB35463` (ERP118510, "SATAY2.0") | Raw reads behind Michel et al. 2019 ([bioRxiv 866483](https://doi.org/10.1101/866483)): 14 samples, 28 runs, 10.3 GB | `satay_download.sh` |
| SGD `published_datasets/Michel_2017_PMID_28481201/` | Processed bigWig tracks of the 2017 paper (25 MB) | kept in `satay/sgd/` for cross-checks |
| SGD `sequence/S288C_reference/` | S288C reference genome (FASTA + GFF) | `satay_download.sh` |

Both ENA studies are mirrored in NCBI SRA. The Methods chapter ([doi:10.1007/978-1-0716-2257-5_20](https://doi.org/10.1007/978-1-0716-2257-5_20)) is a protocol with no data of its own. More SATAY studies are in ENA (search "SATAY"); add them with `STUDIES=`.

### 1. Download (`satay_download.sh`)

On farm22, from the project folder:

```bash
bash src_ind/satay_download.sh
```

It builds `satay/` (next to `src/`) as a [TraDIS2counts](https://github.com/ph-u/TraDIS2counts) project folder, then submits one `normal`-queue job per ENA run (at most 8 at once) and a check job that runs when they have all ended. Each run takes well under an hour. Running it again skips runs that are already done.

| Path | Content |
|---|---|
| `satay/reads/<sample>/<sample>_L<n>_R1.fastq.gz` | One folder per sample; each ENA run of the sample is one lane |
| `satay/assemblies/S288C.fasta` | S288C reference; contigs renamed `chrI`…`chrXVI`, `chrmt`, as in the SGD GFF |
| `satay/data/metadata.tsv` | TraDIS2counts sample sheet (strain `S288C`, group = study) |
| `satay/src/` | The TraDIS2counts pipeline, copied from GitHub |
| `satay/reference/` | SGD GFF (`S288C.gff`) and release (`release.txt`, e.g. `R64-5-1`) |
| `satay/manifest.tsv`, `satay/download_summary.tsv` | Every run with its sample, lane, URL, md5 and read count |

Things to know:

- **Tag.** SATAY reads start in yeast DNA next to the transposon end; they have no tag. TraDIS2counts keeps only reads that start with its tag (`GATTCATCAG`). So the script adds that tag, with top quality scores, to the start of every read, and the pipeline cuts it off again before mapping. Set `TAG=` (empty) to keep reads unchanged.
- **Checks.** Each file is checked against its ENA md5, and the number of reads written must equal the ENA read count.
- **Reference.** All samples, including the W303 ones, are mapped to S288C.
- **Settings** are environment variables (`STUDIES`, `RUNS`, `SATAY_DIR`, `TAG`, `KEEP_RAW`, `QUEUE`, `MAX_JOBS`, ...); see the script header.

Then run the pipeline. Pooling all samples of the strain would mix unrelated conditions, so turn it off:

```bash
cd satay/src
NF_EXTRA_ARGS="--pool_by_strain false" bsub < sangerHPC_TraDIS2counts.sh
```

### 2. Model inputs (`satay_tnseq.sh`)

When the pipeline has finished:

```bash
bash src_ind/satay_tnseq.sh                 # SGD genes, unique insertion sites per gene
bash src_ind/satay_tnseq.sh metric=reads    # reads instead of insertion sites
bash src_ind/satay_tnseq.sh annot=bakta     # the pipeline's own Bakta genes and gene counts
bash src_ind/satay_tnseq.sh nested=keep     # keep genes nested inside others (for the NCBI GFF)
```

For each sample it writes a pair of files to `data/` that share one stem, `SATAY_<sample>_<ref>`:

- `data/<stem>.csv`: `locus_tag,count`, the format of `data/tnseq.csv`
- `data/<stem>.gff`: the matching GFF

`satay/tnseq_index_<annot>.tsv` lists every stem with its gene and count totals. To use a sample, put its stem on the `ref genome <cell>` line of `raw/input.csv` (yeast: `ref genome diploid`) and make the fitness table from it:

```text
ref genome diploid,SATAY_Michel2017-WildType1_R64-5-1,SATAY Michel2017-WildType1 (sgd; ins)
```

```bash
cd src
Rscript gFitness.r ../raw/input.csv ../data/SATAY_Michel2017-WildType1_R64-5-1.csv
```

It writes `data/SATAY_Michel2017-WildType1_R64-5-1-gFitness.csv`, the table diploid hosts then read. `gFitness.r` picks the cell type whose GFF holds the counts' locus tags; add `diploid` as a third argument to name it.

**With the NCBI GFF instead (the current `input.csv`).** `ref genome diploid` is `GCA_000146045.2`, whose GFF (`data/GCA_000146045.gff`) uses the same systematic names as SGD and keeps the nested genes. Count with `nested=keep`, so every one of its genes gets its own count (a gene missing from the fitness table would count as essential), then make `data/GCA_000146045-gFitness.csv`:

```bash
bash src_ind/satay_tnseq.sh nested=keep out=work/satay_fit/counts
cd src
Rscript gFitness.r ../raw/input.csv ../work/satay_fit/counts/SATAY_Michel2017-WildType1_R64-5-1.csv diploid
```

On farm22, `bsub < src_ind/satay_fit.sh` does both in the container for Michel2017-WildType1 and remakes the D39 table from `data/tnseq.csv` as a check.

How the GFF is made:

- **Genes** are SGD genes, named by systematic name (for example `YAL001C`). Kept types: ORFs, pseudogenes, blocked reading frames, Ty genes and RNA genes. Change them with `types=`.
- **Counting (`annot=sgd`).** Insertions are counted from the pipeline's per-site tables. The last 10% of each gene is ignored, as in the pipeline (`trim5=`, `trim3=`).
- **One genome.** The model reads one circular genome. `gIn()` would join the chromosomes itself, but here the 16 nuclear chromosomes are joined end to end explicitly into one region named `S288C`, and gene positions are shifted to match. Each gene keeps its own chromosome and position in the `chrom`, `chrom_start` and `chrom_end` attributes. The mitochondrial genome is left out (`mito=yes` keeps it).
- **Nested genes are left out.** A gene that lies wholly inside another (for example Ty1 TYA inside TYA-TYB, or a dubious ORF inside a verified one) would make `gIn()` cut the outer gene short at the nested gene's start (to length 0 when both start at the same base; `gFitness.r` skips such genes). About 550 such SGD features are dropped and listed in `satay/tnseq_nested_dropped_<annot>.tsv`. Insertions in them still count for the outer gene.
- **Bakta (`annot=bakta`).** Bakta is a bacterial annotator, so its gene models for yeast are only approximate, and the locus tags are Bakta's (`S288C_00010`, ...).

## Best practice

### Running

- **Run from `src/`.** All paths are relative to it.
- **Give each run its own seed and scenario pair.** Outputs are named after the pair, so two runs with the same pair overwrite each other, including runs in other folders that share `data/`.
- **Keep `data/` out of git.** It is already ignored. Results, GFF and fitness files belong there, not in commits.
- **Check the end of every log.** A finished run prints `print(warnings())`. Treat any warning from `simulate.r` as a bug to investigate, not noise. Several real model errors first showed up only as R warnings.

### Plotting and saving interval, and runtime

Both intermediate outputs get more expensive as a run goes on:

- **Plots.** `sim_summary.r` re-plots every generation so far, so each call costs about 1.3 s × the generation number. Most of that is the fitness beeswarm (2 × population points per generation).
- **Saved records.** Each save re-compresses every generation recorded so far with xz. In a recombination run with thousands of transposons, one save took about 60 s at generation 49.

`simulate.r` therefore does both every `plotEvery` generations (default 5) and once more when the run ends. Intermediate plots and records are then at most `plotEvery - 1` generations old.

A save writes over the previous file in place, so reading `tPn--*.rda` while a save is in progress gives a truncated file (R reports an `lzma decoding` error). Copy the file between saves, or read it again a minute later.

Estimated runtime for 200 generations with 1,000 hosts:

| Scenario type | Plot every generation | Plot every 5 generations |
|---|---|---|
| No recombination (haploid) | ~7.8 h | ~1.9 h |
| `recom = 0.1`, haploid | ~10.4 h | ~4.5 h |
| `recom = 0.1`, diploid | ~9.8 h | ~3.9 h |

Runs whose three hypotheses all evolve simulate 1000 generations, and they cost far more than five times the figures above: the time a generation takes grows as transposons accumulate, so across 5,515 measured runs the second hundred generations took about 1.65 times the first. Extrapolating each run's own growth puts the median 1000-generation run near 13 h and the slowest well past a week, with the gene recombination rate deciding almost all of it (at `recom` ≤ 1e-4 most would fit 12 h; at `recom` 0.1 almost none fit even 48 h). They are 77,760 of the 1,399,680 runs of `data/rerun.csv`, which is why they are a batch of their own and chunked — see [Which queue](#which-queue-and-why-runs-are-chunked).

These estimates were made while records were still saved every generation. Saving on the `plotEvery` schedule shortens runs further, most of all for recombination scenarios, where saving made up most of each generation's non-plotting time.

Raise `plotEvery` for large batches where intermediate results don't matter. Replacing the fitness beeswarm with a cheaper plot (a boxplot, or a beeswarm of a sample of hosts) would cut each summary by about 96%.

### Reproducibility

- **What makes a run repeatable.** A run is fully set by the code version, `input.csv`, the seed index and the scenario number. Record the git commit with every batch of results.
- **Code changes alter results.** Any change to the order of random draws changes every later generation, even with the same seed. Don't mix results from different code versions in one analysis. See [Changes that affect results](#changes-that-affect-results).
- **Changing the run length.** When `genotoxic = 0`, lowering the generation count in a copy of `input.csv` reproduces the same early generations, which is a quick way to test a change. With genotoxic events this doesn't hold: their timing is spread over the run length.

### Debugging a run

- **Use a sandbox.** Copy `src/` to a scratch folder, symlink `raw/`, and give it its own `data/` holding only symlinks to the GFF and `<ref>-gFitness.csv`. Then nothing in the real `data/` gets overwritten.
- **Save the state on a warning or error.** Wrap the run so it saves everything at the first problem, then load that file and inspect the objects:

  ```r
  # wrap.r: Rscript wrap.r <the five simulate.r arguments>
  withCallingHandlers(source("simulate.r"),
    warning = function(w){ save.image("state_at_warning.rda"); message("gEn ", gEn, ": ", conditionMessage(w)) },
    error   = function(e){ save.image("state_at_error.rda");   message("gEn ", gEn, ": ", conditionMessage(e)) })
  ```

- **Built-in checks.** With `recom = 0`, `simulate.r` asserts that no transposon-free chromosome copy can still reproduce: `Transposon-free chromosome remains reproducible without recombination` when `homologousAutoRecom = 0`, and four `Transposon error ...` checks (reproduction step, transposon expansion step, end of transposon stage, recombination stage) whenever the host is haploid or `homologousAutoRecom = 0`. Outside those settings a diploid copy can legitimately be repaired clean and keep reproducing, so the checks stand down — see [What happens when a transposon jumps](#what-happens-when-a-transposon-jumps).

### Testing

`src/test_simulation.r` runs unit, input-data and end-to-end tests in a throwaway copy of the project. GitHub Actions runs it on every push and pull request to `main` (`.github/workflows/test-simulation.yml`).

```bash
cd src
Rscript test_simulation.r
```

Set `TPN_SKIP_INTEGRATION=true` to skip the end-to-end simulation runs.

### Credentials

Don't put access tokens in the git remote URL (`https://user:token@github.com/...`). Anyone who can read `.git/config` or `git remote -v` output can then use them. Use a credential helper (for example `gh auth setup-git`) or SSH instead.

## Repository layout

| Path | Content |
|---|---|
| `src/simulate.r` | The model (one run per call) |
| `src/func.r` | Model functions: input parsing, genome table, transposon notation, relocation, overlap checks, recombination hotspots |
| `src/sim_summary.r`, `src/func_analysis.r` | Per-run plots and summaries |
| `src/setScenario.r` | Builds the transposon and host templates, `scenario.csv` (+ `.gz`) and the run lists in `data/` |
| `src/gFitness.r`, `src/ref_genome_prep.sh` | Gene fitness from Tn-seq; reference GFF download |
| `src/gFitness_special.r` | The flat and full gene fitness tables of the special batches, from the measured one |
| `src/simMaster.sh`, `src/sangerHPC.sh`, `src/sangerHPC_child.sh` | Batch and LSF job-array runners (Apptainer) |
| `src/test_simulation.r` | Test suite |
| `src_ind/` | `christmasRun.sh` (every batch in turn, each with its own map), `run_batch.sh` + `run_batch.bsub` (large batches inside the file quota, as an LSF driver job), `tpnMassRun.nf` + `nextflow.config` (Nextflow LSF driver: one job per run, at most 9,999 queued), `sim_run.sh` / `ana_condense.r` (one run and its summary), `pack_runs.sh` / `ana_bundle.r` (bundles), `ana_read.r` (shared run reader), and analyses across runs and individuals, including `ana_contour.r` / `ana_contour.sh` (batch contour maps), and `satay_download.sh` / `satay_tnseq.sh` / `satay_fit.sh` (SATAY yeast data → diploid gene fitness) |
| `src_ind/p_f_fig_pipeline.r`, `src_ind/p_f_fig_pipeline_SI.r` | Publication figures of the TraDIS2counts pipeline and the model: main text (`res/fig_pipeline.{pdf,png}`) and Supplementary Information (`res/fig_pipeline_SI.{pdf,png}`). Run from `src_ind/`: `Rscript p_f_fig_pipeline.r [outDir]` |
| `src_ind/p_f_20260904_tpnEqm.r`, `src_ind/p_f_20260904_tpnEqm-comHist.r` | Recombination-machinery genes hit by transposons per generation, and how surviving and eliminated populations compare |
| `satay/` | SATAY reads and TraDIS2counts results (made by `satay_download.sh`; not in git) |
| `src_pfam/` | Transposase protein family analyses |
| `OOP_transposon_model.Rmd` | Model description notebook |
| `Dockerfile`, `env.yaml` | Container and conda environment |

Standalone scripts whose name starts with `p_f_` make figures. `.gitignore` ignores every name starting with `p_`, so add a new `p_f_` script with `git add -f`; once tracked, git follows its changes as usual.

## Changes that affect results

Results made with code before these commits differ from current results for the same seed and scenario:

| Commit | Change | Affected runs |
|---|---|---|
| `725fc14` | The unrepaired-break penalty now reads the chromosome copy correctly; before, only breaks on both haploid copies were penalised | All runs with jumps and `homologousAutoRecom < 1` |
| `60a9abc` | A donor segment recombined into both recipient copies now gives its transposons to both; before, one copy lost them (R warning *number of items to replace is not a multiple of replacement length*) | `recom > 0` |
| `1f94976` | Intergenic regions are exchanged only between genes of the same block | `recom > 0`, mainly diploid |
| `7c7923e` | One donor per block, including blocks that wrap past the last gene; the intergenic region across the origin is exchanged with them | `recom > 0` (one donor per block: haploid only) |
| `1c412f4` | Plots every 5 generations instead of every generation (no change to the simulated dynamics) | Runtime only |
| `f38052e` | `asymmetricRecom` added to the host template: scenario numbers are renumbered, and `TRUE` makes a longer segment less likely to be donated | All runs; the donor rule itself: haploid `recom > 0` |
| `f38052e` | 1000 generations instead of 200 when `jumpH1`, `copyH1` and `hAReomH1` all evolve | Those runs |
| `3f7af98` | A run can stop at a wall-clock budget and carry on in a later job (`TPN_BUDGET_MIN`); the saved state now carries the generation reached and the random number state, so a chunked run reproduces an uninterrupted one exactly | Runtime only, when `--budget` is used |
| `561f8bb` | The transposon-presence checks of a `recom = 0` run now also need the host to be haploid or `homologousAutoRecom` to be 0. An excision whose template holds nothing at that site is repaired clean, leaving that chromosome transposon-free and still reproducing with no fitness penalty, which the checks read as a bug and stopped the run. Only a diploid reaches that state: a prokaryote repairs from the complementary strand, which always carries the element | Diploid `recom = 0` with `homologousAutoRecom > 0`: those runs died part-way instead of finishing |
| `987753e` | The host population is now tested for elimination after the unrepaired gaps and double-strand breaks are charged to the fitnesses, not only before. A generation whose breaks killed the last survivors used to reach the Wright–Fisher draw with every weight 0 and stop the run with `NA in probability vector` | Haploid `jumpRate = 0.1` runs: those died part-way instead of recording `Host population eliminated` |
