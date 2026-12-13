# FPE: Field–Projection Evolution for Tri-Objective UAV Deployment in Post-Disaster Edge Networks

Reference MATLAB implementation and experiment code for the manuscript

> **Field–Projection Evolution with Coverage-Boundary Flows for Tri-Objective UAV
> Deployment in Post-Disaster Edge Networks**
> Jeng-Shyang Pan, Jianzheng Yang, Qingyong Yang, Shu-Chuan Chu
> Submitted to *Applied Soft Computing* (Elsevier)

FPE places a two-tier post-disaster UAV–MEC network. The decision variable is the planar
position of every UAV, and task allocation is deterministic for a given placement. The
search exploits the geometry of the problem: the utility objective is piecewise constant
in the UAV coordinates because coverage is an indicator relation, whereas the flight term
of the energy objective is convex and points toward the depot. FPE therefore combines

1. a **residual coverage field** that supplies a zero-evaluation placement prior for the
   initial and reseeded populations;
2. a pair of **coverage-boundary projection flows** that move one platform along a ray to
   the largest feasible step — a gain flow toward uncovered priority mass, a contraction
   flow back toward the depot at preserved covered mass;
3. **Gannet-inspired jumps with Lévy flight**, the only operator that crosses the
   discontinuity surfaces of the coverage indicator;
4. an NSGA-II backbone (crossover, mutation, non-dominated sorting, bounded archive) and a
   **two-phase rule** that reads the emergency (MaxU) and sustained-support (knee)
   deployments from the same final archive without re-optimization.

One generation allocates 45% projection, 20% field seeding, 15% backbone variation, and
20% jumps, i.e. 54/24/18/24 of the 120 offspring. Every run consumes
`120 + 120 × 300 = 36,120` exact objective evaluations, identical for all algorithms.

## Repository layout

```
FPE/
  FPE_UAV.m                     FPE core: field, projection flows, jumps, selection
  calcMEC_Objectives.m          Four service paths, latency and energy model
  calcFitness.m                 Objective assembly (utility, latency, energy)
  scalarizeFitness.m            Scalarization used by the two scalar baselines
  updateParetoArchive3D.m       Bounded three-objective Pareto archive
  UserConnect_EnergyAware.m     Deterministic connection allocation
  UserOffloading_EnergyAware.m  Energy-aware offloading decision
  validateSolution.m            Constraint repair and feasibility check
  GenerateRRH.m                 RRH layout helper used by the map generator
  comparison_algorithms/        cSA, GOA, NSGA-II, MOEA/D, NSGA-III, KnEA
  experiments/
    experiment_context.m        Single source of truth for scenarios and parameters
    run_single.m                One (algorithm, map, run) -> one .mat result
    run_batch.m                 Task-pool driver (parallel, restartable)
    aggregate_scenario.m        HV/IGD/Spread, Wilcoxon tests, summary tables
    alg_category.m              Result sub-folder routing
    results_root.m              Result root (experiments/results_v4)
  generalization/               Load and spatial generalization suite
  sensitivity/                  Four-parameter sensitivity suite
  maps/                         Fixed scenario maps and parameter files
  performance_metrics/          HV, IGD, GD, Spread, Wilcoxon (self-contained)
```

## Requirements

- MATLAB R2021a or later (tested on R2023b).
- Parallel Computing Toolbox, used by `experiments/run_batch.m`; `run_single` alone runs
  without it.
- No other toolboxes. All indicators are implemented in `performance_metrics/`.

## Quick start

```matlab
addpath(genpath(pwd));

% One FPE run on the Medium scenario (writes one .mat under
% experiments/results_v4/runs/FPE/Map1_Medium/)
res = run_single('FPE', 'Map1_Medium', 1);

% One baseline run, same seed and budget
res = run_single('NSGA2', 'Map1_Medium', 1);

% Aggregate cached runs of a scenario: HV, IGD, Spread, Wilcoxon tests
aggregate_scenario('Map1_Medium');
```

`run_single` returns the exact archive, the MaxU and knee operating points with their
deployment positions, per-user metrics (success rate, priority-4 completion, connection
rate), the HV convergence curve, runtime, and the exact evaluation count. Results are
written to `experiments/results_v4/runs/<algorithm>/<map>/run_XX.mat`, which is not
tracked by git.

## Algorithms and tags

| Tag | Meaning |
| --- | --- |
| `FPE` | Proposed method |
| `FPE_noSeed` | Ablation: field seeding disabled (`f_seed = 0`) |
| `FPE_noFlow` | Ablation: projection flows disabled (`f_flow = 0`) |
| `FPE_noGOA` | Ablation: jumps disabled (`f_goa = 0`) |
| `FPE_SENS_<phase>_<setting>` | Sensitivity run over one parameter setting |
| `cSA`, `GOA` | Single-distribution scalar baselines |
| `NSGA2`, `MOEAD`, `NSGA3`, `KnEA` | Pareto-based multi-objective baselines |

## Reproducing the experiments

All runs are paired by seed: run `r` uses the MT19937 stream seeded with
`2026 + 200 r`, shared by every algorithm, so differences between methods are not
confounded by initialization or task draws. The main comparison and the ablation use 30
runs per setting, the generalization suite 15 runs, and the sensitivity suite 10 runs.

```matlab
% Main comparison and ablation (30 runs), three scales
run_batch({'FPE','cSA','GOA','NSGA2','MOEAD','NSGA3','KnEA'}, 'Map1_Small',  30, 3);
run_batch({'FPE','cSA','GOA','NSGA2','MOEAD','NSGA3','KnEA'}, 'Map1_Medium', 30, 3);
run_batch({'FPE','cSA','GOA','NSGA2','MOEAD','NSGA3','KnEA'}, 'Map1_Large',  30, 3);
run_batch({'FPE_noSeed','FPE_noFlow','FPE_noGOA'},           'Map1_Medium', 30, 3);

% Generalization: light/heavy load and four alternative layouts (15 runs)
run_generalization_suite(15);

% Sensitivity: four parameters, five settings each (10 runs)
run_sensitivity_suite('Map1_Medium', 10);

% Aggregation
aggregate_scenario('Map1_Small');
aggregate_scenario('Map1_Medium');
aggregate_scenario('Map1_Large');
```

`run_batch` skips runs whose `.mat` already exists, so an interrupted sweep can be
resumed. Reference fronts are rebuilt inside each experiment from the pooled fronts of
the first ten paired runs of every configuration in that experiment; they are never
shared across experiments, so IGD values are comparable only within one experiment.

## From results to the paper

| Paper item | Source |
| --- | --- |
| HV, IGD, Spread, mean ranks, Wilcoxon tests | `aggregate_scenario` output in `experiments/results_v4/aggregated/` |
| MaxU operating points, guarantee-level energy and latency | per-run archives and the aggregation above |
| Ablation (front quality and application metrics) | `FPE_noSeed`, `FPE_noFlow`, `FPE_noGOA` runs |
| Sensitivity of `f_seed`, `f_flow`, `f_goa`, `p_mut` | `run_sensitivity_suite` output |
| Generalization over load and layouts | `run_generalization_suite` output |

The raw per-run archives (one `.mat` per run) are not included in this repository
because of their size; they are regenerated by the commands above into
`experiments/results_v4/`, which git ignores. Plotting scripts are not part of this
release; every reported figure is a direct function of the regenerated archives.

## Citation

If you use this code, please cite the manuscript above. The bibliographic entry will be
updated once the article is accepted.

## Contact

Jianzheng Yang, Anhui Jianzhu University — yangjz1215@gmail.com
