# Uplink-Feasible and Energy-Aware Band Activation for Co-Sited 3.5/7.2 GHz 6G Networks

This repository contains the simulation code, pre-registered experiment configurations, validation records
and result summaries for the manuscript of the same title by Kyiewu Bernard (under review). Every number
reported in the manuscript comes from a `summary.json` file under [`results/`](results/). The `manifest.json`
next to it records the commit, configuration and input files that produced it.

## The research question

Adding a 7.2 GHz carrier to existing 3.5 GHz macro sites provides wider channels, but the additional radios
consume power whenever they are awake. Putting them to sleep when demand is low is an obvious way to recover
that energy, and published activation schemes usually decide when to do so from downlink capacity. The uplink
complicates the decision. A handset transmits at no more than 23 dBm, so a user whom the 7.2 GHz downlink serves
comfortably can lose usable uplink service when the capacity layer sleeps and its traffic returns to 3.5 GHz.

The study therefore asks under which traffic, interference and hardware conditions selective activation of the
7.2 GHz layer saves energy while the uplink and the downlink both meet their service targets, and where no
activation choice can meet them.

## What is modelled

- **Network.** A 19-site, 57-sector network on the ITU-R M.2412 hexagonal grid with a 200 m inter-site distance
  (500 m as a sensitivity in the radio analysis), anchored in the Munich scene distributed with Sionna RT. The
  central site sits at the scene's reference base station (27 m). Seventeen lattice points snap to rooftops and
  one becomes a ground mast, all at 25 m. Users are 935 outdoor positions and 5,756 floor-resolved indoor samples
  in the central site's cell.
- **Radio.** Geometry-conditioned 3GPP TR 38.901 UMa path loss with building penetration and shadow fading
  shared across carriers. Interference comes from the beams that neighbouring cells steer toward their own
  scheduled users, with an angular-spread weight calibrated to the beamforming deficit measured in ns-3
  link-level simulations.
- **Service.** An NR SINR-to-spectral-efficiency mapping calibrated against 5G-LENA link-level runs, and a
  load-coupled flow-level model solved as a fixed point for each carrier and direction. Users must reach
  16.7 Mbit/s in the downlink and 3.43 Mbit/s in the uplink, which are the ITU-R M.2410 dense-urban
  fifth-percentile spectral efficiencies scaled to a 100 MHz TDD carrier. An interval violates the service
  requirement when more than 5% of all users are in outage in either direction.
- **Power.** A measurement-anchored 3.5 GHz 64T64R model and a component-level FR3 model for the 7.2 GHz layer
  (50 dBm, 256 RF chains), both reproduced from their published sources. Three hardware-overhead scenarios
  (S0, S1, S2), the 3GPP TR 38.864 sleep states and explicit wake-up delays complete the model.
- **Control.** A causal model-predictive controller (MPC) picks one of eight sector-group activation patterns
  every 10 minutes, with a three-step horizon and uncertainty-adjusted traffic forecasts. The benchmarks are
  fixed policies (always-on, always-off, time-of-day), downlink-only and uplink-aware threshold rules,
  one-step exhaustive search, and three oracles with privileged knowledge of future traffic.

Why statistical path loss rather than ray tracing: Sionna RT 1.2.0 supports only first-order diffraction, and
beyond about 150 m every ray-tracing variant tried fell 15 to 60 dB below the TR 38.901 non-line-of-sight median,
or found no path at all (`results/phase2/e1a_propagation/`). Non-line-of-sight positions beyond 100 m make up about
96% of the open outdoor area at this site, so the scene supplies geometry (line-of-sight state, facades, indoor
depth, rooftop heights) and the propagation itself follows the standardized model. Sections 6 and 7 of
[`docs/PHASE_2_RADIO_PROTOCOL.md`](docs/PHASE_2_RADIO_PROTOCOL.md) record the evidence and the decision.

## Principal results

The controller parameters were tuned on one week of Telecom Italia Milan activity (4–10 November 2013,
25 squares) and then frozen. The evaluation used a later week (18–24 November 2013), 25 different squares and
100 independent radio realizations, with no retuning.

| Result (held-out evaluation) | Value |
|---|---|
| MPC energy saving relative to always-on operation, eight primary cases, reference power model (S0) | 4.76–10.38% |
| The same under the highest assumed hardware overhead (S2) | 18.92–42.20% |
| Primary scenarios within the 1% avoidable-violation budget | 42 of 42 |
| Excess avoidable violations of downlink-only over uplink-aware threshold control | 2.44–46.12 percentage points |
| Hardware-sensitivity scenarios that exceed the budget | 5 of 196 |

All five failures occur with 1,024 RF chains under S0 and the 10/90 uplink/downlink traffic mix, at traffic
multipliers from 1.5 to 3.5: controller settings tuned for the reference hardware do not carry over to that
configuration. A violation is avoidable when at least one activation pattern could have met the service
requirement in that interval; intervals that no pattern can serve are counted separately as unavoidable.

## How the experiments were conducted

Each stage was pre-registered. Its configuration file (`configs/`), code, unit tests, pass/fail gates and
numbered predictions were committed before the first measured run, and the results followed in a separate
commit. Runs that failed a gate were kept under their own file names
(for example `results/phase2/e1c_geometry/site_tx0_indoor_manifest_run1_C1d_failed.json`), and every change made
after a run is a dated amendment in the protocol. Predictions that did not hold are reported as failed. One
example is prediction P1 of the directional-interference stage (E1c.3), whose median clause failed.

The held-out test is the strictest case. Its four predictions (H1, H2, H4 and Q3) were committed in `b13903a`
before the held-out week entered any analysis, and the results were committed in `c695641`. All four held.

The protocols in [`docs/`](docs/) are the full record of decisions, amendments, errata and their reasons:

| Document | Contents |
|---|---|
| [`PHASE_2_RADIO_PROTOCOL.md`](docs/PHASE_2_RADIO_PROTOCOL.md) | Geometry, propagation, antenna regimes, area maps and interference (E1.1–E1.4, E1c) |
| [`E1_5_VALIDATION_PROTOCOL.md`](docs/E1_5_VALIDATION_PROTOCOL.md) | Link-level validation against ns-3/5G-LENA (E1.5.0–E1.5.5) |
| [`PHASE_3_ENERGY_PROTOCOL.md`](docs/PHASE_3_ENERGY_PROTOCOL.md) | Power models, traffic and resource layer, energy ledger, controllers, held-out test, figures (P3.0–P3.4, §10) |
| [`E1_PARAMETERS.md`](docs/E1_PARAMETERS.md) | Every radio parameter with its source, labelled as sourced, adapted or assumed |
| [`SETUP.md`](docs/SETUP.md), [`VERSION_LOCK.md`](docs/VERSION_LOCK.md) | Environment installation, pinned versions and simulator commits |

[`PHASE_1.md`](docs/PHASE_1.md) and [`RESEARCH_DESIGN.md`](docs/RESEARCH_DESIGN.md) are planning documents from
the start of the project. The protocols above supersede them, and they remain in the repository as part of the
record.

## From the manuscript to the code

| Manuscript | Stage | Scripts | Result records (`results/`) |
|---|---|---|---|
| §III.A network layout and users | E1.1, E1c, E1c.2 geometry | `e1_geometry.py`, `e1c_geometry_indoor.py`, `e1c2_geometry_sites.py` | `phase2/e1_geometry`, `phase2/e1c_geometry`, `phase2/e1c2_geometry` |
| §III.B propagation and antennas | E1.2–E1.4 | `cmwave/radio/`, `e1_propagation_3gpp.py`, `e1_link_budget.py`, `e1_antennas_o2i.py` | `phase2/e1_3gpp_propagation`, `phase2/e1_3_link_budget`, `phase2/e1_4_antennas_o2i` |
| §III.B–C beamforming deficit, NR rate mapping, multi-user thresholds | E1.5.0–E1.5.5 | `e1_5_*.py`, `ns3/scratch/cmwave/e15-link-validation.cc` | `phase2/e1_5_*` |
| §III.B directional interference; §V.A | E1c.2, E1c.3 | `e1c2_interference.py`, `e1c3_directional.py` | `phase2/e1c2_interference`, `phase2/e1c3_directional` |
| §III.C load-coupled uplink/downlink service | P3.2a, P3.2b | `p3_2a_coupled_feasibility.py`, `p3_2b_traffic_resources.py` | `phase3/p3_2a_coupled_feasibility`, `phase3/p3_2b_traffic_resources` |
| §III.D power and radio states; §V.B | P3.1, P3.2c | `p3_1_energy_models.py`, `p3_2c_energy_ledger.py` | `phase3/p3_1_energy_models`, `phase3/p3_2c_energy_ledger` |
| §IV controller, benchmarks, traffic, development tuning | P3.3 | `p3_3_controllers.py`, `p3_3_traces.py`, `p3_3_fetch_milan.py` | `phase3/p3_3_controllers` |
| §V.C–V.G held-out evaluation | P3.4 | `p3_4_heldout.py` | `phase3/p3_4_heldout` |

Figures 2 to 9 are built by two scripts in [`scripts/figures/`](scripts/figures/), which hash-check every input
before plotting and write vector PDF and 600 dpi PNG files, together with the plotted values as CSV, to
`paper/figures/`. Two companion verifiers (`verify_model_figures.py`, `verify_frozen_figures.py`) compare
the values drawn in each figure with an independent recomputation from the result records. Fig. 1 is a
conceptual illustration and is not generated from data.

| Manuscript figure | Builder | Output name |
|---|---|---|
| Fig. 2 | `model_figures.py` | `fig1_network_layout_w1` |
| Fig. 3 | `model_figures.py` | `fig2_interference_feasibility_w2` |
| Fig. 4 | `model_figures.py` | `fig3_power_energy_w4` |
| Fig. 5 | `frozen_figures.py` | `fig4_activation_w5` |
| Fig. 6 | `frozen_figures.py` | `fig5_heldout_savings_w6` |
| Fig. 7 | `frozen_figures.py` | `fig6_dl_only_w7` |
| Fig. 8 | `frozen_figures.py` | `fig7_capacity_boundary_w3w8` |
| Fig. 9 | `frozen_figures.py` | `fig8_comparison_robustness_w9` |

## Result records

Each stage folder under `results/phase2/` and `results/phase3/` holds three files:

- `summary.json`: every reported quantity, with Monte-Carlo standard errors or bootstrap intervals where the
  protocol requires them;
- `validation.json`: the outcome of each pre-registered gate and the scoring of each prediction;
- `manifest.json`: the commit at run time (`git_head_at_run`), the Python, NumPy and SciPy versions, and SHA-256
  hashes of the configuration, every input and every output.

Commit messages were edited on 8 December 2026, which changed every commit identifier but no file. The
manifests and protocols cite the original identifiers; [`docs/COMMIT_MAP.md`](docs/COMMIT_MAP.md) gives the
current one for each, and each pair has identical file contents.

Per-realization arrays (`raw/` subfolders, about 430 MB in total) are not under version control. The manifests
record their hashes, and the scripts regenerate them. `results/verification/` holds the build and
regression logs of the simulator environment.

## Reproducing the study

**Environment.** The study ran on WSL2 with Ubuntu 22.04 and Python 3.12.16, on a laptop CPU without a GPU.
[`env/setup_python_env.sh`](env/setup_python_env.sh) creates the virtual environment from
[`env/requirements.txt`](env/requirements.txt); the exact resolved versions are in
[`env/requirements-lock.txt`](env/requirements-lock.txt). The main pipeline (E1c.2 onward and all of Phase 3) uses
only NumPy, SciPy, pandas and Matplotlib, because the geometry it needs is committed under `results/phase2/`.
Sionna RT 1.2.0 is required only to rebuild that geometry from the Munich scene. ns-3.48 with 5G-LENA v5.1 is
required only for the link-level validation stages E1.5.x and must include the ns-3 patch described below.
[`docs/SETUP.md`](docs/SETUP.md) gives the installation steps.

**Unit tests.** From the repository root:

```bash
python -m pytest -q tests
```

A fresh clone passes all 233 tests in about 20 seconds.

**Re-running an experiment.** The stages run in this order:

```
E1c.2 → E1c.3 → P3.1 → P3.2a → P3.2b → P3.2c → P3.3 → P3.4 → figures
```

Each stage reads the outputs of the stages before it, including their `raw/` arrays, and checks their hashes
against the upstream manifests. To reproduce a result exactly, check out the commit recorded in
its manifest (current identifier in [`docs/COMMIT_MAP.md`](docs/COMMIT_MAP.md)) and run the script with its
default paths. For example, the held-out test ran on the commit recorded as `e55fd3a`, now `b13903a`:

```bash
git checkout b13903ad14ef29e4051d6ea5595a222d889cb84e
python scripts/p3_4_heldout.py --git-head b13903ad14ef29e4051d6ea5595a222d889cb84e
```

The Phase 3 scripts from P3.2a onward also accept `--smoke-realizations N`, a short code-path test. A smoke run
is marked as failed by design, must write to a different `--outdir` and never prints result values. Recorded
wall times on the original laptop were about 46 minutes for E1c.3, 2.8 hours for P3.3 and 3.1 hours for P3.4.

Two stages need material that this repository does not redistribute:

- **P3.1** checks the SHA-256 hash of each source from which it reproduces a power model: 3GPP TR 38.864
  V18.1.0, the two Peschiera et al. papers and the authors' published code, Golard et al. (PIMRC 2024) and the
  Nokia 7–15 GHz white paper. Citations and hashes are in
  [`configs/p3/p3_1_energy_models.json`](configs/p3/p3_1_energy_models.json); the files are passed with
  `--source KEY=PATH`.
- **P3.3 and P3.4** read 14 daily files of the Milan dataset (about 4.9 GB). The download script verifies each
  file against the Dataverse size and MD5 checksum and stores it read-only in `external/milan_telecom/`. The
  dataset's guestbook requires an e-mail address, which the script reads from an environment variable and never
  stores in the repository:

  ```bash
  MILAN_GUESTBOOK_EMAIL=<your address> python scripts/p3_3_fetch_milan.py
  ```

## Simulator defects found during validation

ns-3.48 applies antenna field patterns incorrectly on reversed-direction 3GPP channels, which breaks channel
reciprocity with directional antennas and therefore affects the uplink. The upstream fix (ns-3 merge request
!2929) came after the release; its regression test fails on unmodified ns-3.48 by 17.2 dB. The fix is backported
in [`env/patches/`](env/patches/0001-spectrum-backport-ns-3-MR-2929-fa33c33cf-to-ns-3.48.patch), after which all
26 cases of the 3GPP channel test pass; the logs are in `results/verification/`. Two further
5G-LENA v5.1 issues that affected the link-level validation, a receive-side beamforming mismatch in direct-path
beamforming and a link-adaptation test performed on a one-symbol transport block, are documented in
[`docs/upstream/`](docs/upstream/), with the workarounds used in this study described in
[`docs/E1_5_VALIDATION_PROTOCOL.md`](docs/E1_5_VALIDATION_PROTOCOL.md).

## Scope and limitations

The conclusions hold for the modelled system, not for 7.2 GHz networks in general. Propagation is statistical and
geometry-conditioned rather than fully resolved multipath. The 7.2 GHz power model is component-derived, and S1
and S2 are assumed overheads, not measurements of commercial equipment. The traffic is 2013 activity records
(call detail records, not throughput) with modelled uplink/downlink ratios of 10/90 and 26/74, and the held-out
period is a single week. The controller acts on three coordinated sector groups, scored at a representative site,
rather than on all 57 sectors independently. Test squares are normalized with their own development-week
activity, so the evaluation separates time and radio realizations but does not claim full spatial independence.
Section VI of the manuscript discusses each of these points.

## Data and software credits

- Traffic: Telecom Italia, "Telecommunications – SMS, Call, Internet – MI", Harvard Dataverse, version 1.3,
  doi:[10.7910/DVN/EGZHFV](https://doi.org/10.7910/DVN/EGZHFV), released under the Open Database License 1.0;
  described in G. Barlacchi et al., *Scientific Data* 2, 150055 (2015).
- Scene and ray tracing: Sionna RT 1.2.0 (NVIDIA) and its Munich scene.
- Network simulation: ns-3.48 and 5G-LENA v5.1 (CTTC); commit hashes in [`docs/VERSION_LOCK.md`](docs/VERSION_LOCK.md).
- Standards and models: 3GPP TR 38.901 V19.5.0 and TR 38.864 V18.1.0; ITU-R M.2412-0 and M.2410-0;
  ETSI ES 202 706-1 V1.7.1; the base-station power models of Peschiera et al. (IEEE ICASSP 2026; IEEE
  Transactions on Communications, 2026) and Golard et al. (IEEE PIMRC 2024).

## Citation

If you use this code or its results, please cite the manuscript:

```bibtex
@unpublished{bernard2026bandactivation,
  author = {Kyiewu Bernard},
  title  = {Uplink-Feasible and Energy-Aware Band Activation for Co-Sited 3.5/7.2 {GHz} {6G} Networks},
  note   = {Manuscript under review},
  year   = {2026}
}
```
