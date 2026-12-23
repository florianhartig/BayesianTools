# #88 density estimator study

Simulation study comparing density estimators that turn a posterior sample into a prior (`createPriorDensity()`),
see `plan.md`. Files:

- `config.R`: design shared by runner and jobs (shapes, d, scenarios, estimator groups, time limits, seeds).
- `targets.R`: synthetic test posteriors (exact draws, exactly stationary AR(1) chains, normalised log densities).
- `estimators.R`: the candidate estimators.
- `run.R`: resumable runner; one R process per job (configuration x scenario x replicate x estimator group).
- `start-study.ps1`: starts or resumes the runner detached on Windows (see below).
- `mactest.R`, `mactest-compare.R`: checks before moving the run to another computer (usage in the file headers).
- `pilot.md`: pilot run results and what they change for the main run.
- `summary.csv` (committed, once the run is finished): summaries read by the report.

Not committed (`.gitignore`), regenerated as follows from this folder:

- `lib/`: the package version under study, `mkdir lib; R CMD INSTALL --no-docs -l lib ../../../BayesianTools`
  (commit recorded in the report).
- `results/`: raw results of `Rscript run.R [workers]` (workers default to `MACJOB_CORES` if set, else 6; one `.rds` per job in `results/<mode>/raw/`, `progress.txt`,
  `hourly.txt`, `driver.log`, `sessionInfo.txt` with, from the main run on, one entry per start: git commit (from `commit.txt` if present, else
  `git rev-parse`), md5 sums of the scripts and package versions). Seeds are fixed per job (`config.R`), so a rerun on
  the same computer gives identical results, also with another number of workers; between computers values differ by
  rounding, and by other random draws where rounding changes a discrete step (see `pilot.md`). Run time: see `pilot.md`. The true update per
  configuration and replicate is computed once and kept in `results/<mode>/truth/` (delete it, and `raw/`, when
  `targets.R` or `config.R` change).

## Running and crash safety

Windows: start or resume with `powershell -File start-study.ps1 [main|pilot] [workers]` (without arguments: resumes
the mode started last, unless it has finished; suitable for a scheduled task at logon). The runner starts detached
from the calling session at BelowNormal priority and starts a job only while the CPU load of the machine is below
80 %. Other systems: `Rscript run.R [workers] [pilot]` (sets its own priority to nice 10); restart the same command after
a crash.

Moving to another computer: copy the scripts and a source archive of the package, write the commit id into
`commit.txt`, install `lib/` there, run `mactest.R` (repro set) twice with different worker counts and once on the
old computer, compare with `mactest-compare.R`, then start `run.R`. The results of one run stay on one computer.

- One job = configuration x scenario x replicate x estimator group, in its own R process with a time limit (1 h, flows
  4 h); errors and time-outs are stored as results. A job process that dies without a result is retried once, and
  again at the next start.
- Each job writes one result file when it ends (temporary name, then renamed); a restart skips finished jobs.
- Flows save a checkpoint every 30 min (`results/<mode>/ckpt/`) and resume from it (Adam moments start anew, so a
  resumed flow is not bit-identical to an uninterrupted one); other jobs are not checkpointed.
- One runner per mode: lock file `runner.pid` (PID and process start time); a second start exits. Job processes of
  a killed runner are stopped at the next start (`jobs.pids`).
- `hourly.txt`: jobs done / total, failures, rate and ETA, once per hour; `progress.txt`: jobs done per configuration and scenario;
  `driver.log`: every job, with its peak memory (sampled every 5 s on Windows, else 2 s; a lower bound).
- Jobs start only while the sum of their memory estimates (`memEst()`, from measured peaks: flow at d = 500 up to 24.5 GB, estimate 25) stays within `memBudget` (38 GB); otherwise the next job that fits starts. Jobs with d >= 500 are queued first, largest first, so flows at d = 500 run one after another from the start.
