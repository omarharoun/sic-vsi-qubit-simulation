# Silicon vacancy qubits in 4H silicon carbide: a simulation study

This repository collects a master's thesis simulation study on silicon vacancy
(V_Si, mainly the V2 centre) spin qubits in 4H silicon carbide. It asks a
practical question: what would it take to fabricate these qubits at scale,
and to run them as nodes of a fault tolerant, photonically linked processor?

The work has three parts.

1. **Fabrication model** (`sic_implant_anneal_sim/`). A Python model that links
   4H-SiC processing (ion implantation, annealing, laser writing, lithographic
   placement, microdisk resonators) to V_Si spin coherence, calibrated against
   published measurements wherever possible. Every literature value is logged
   in `sources.md`, and the audit write ups in that folder record what was
   checked against the original papers.
2. **Architecture and error correction studies** (`thesis_validated_results/`).
   Twenty seven Jupyter notebooks with the JSON results and figures they
   produce: logical CNOT timing, nuclear spin memory channels, register
   capacity and yield, decoder comparisons, magic state resources, a noisy
   optical link model and a two cell laboratory plan. `documents/` holds the
   architecture decision brief.
3. **Spin echo model extension** (`reconstruction_draft_2026-10-17/`). A room
   temperature V_Si Hahn echo model with tests, an inference and
   identifiability study, a joint modulation fit and a hyperfine parameter
   provenance audit.

## Main findings

Every number below is a model output. The fabrication model is calibrated
against one study (Kasper et al. 2020) and is reliable only inside that
study's range, so each finding says how far it can be trusted.

* **There is a dose ceiling for implanting V2 centres with heavy ions.** To
  keep the ensemble T2 above half its pristine value, the model caps the
  180 keV Al dose near 2.3e11 cm⁻². This is the number to rely on: the defect
  density it implies (about 2e14 cm⁻³) lies inside the range the coherence
  model was fitted to (up to 3e14 cm⁻³). Its value spans 64× across the parameter sweep,
  and it inherits the transfer of a proton calibration to Al ions, so treat it
  as the starting point for a dose series rather than a recipe.
* **At device-style doses the anneal cannot repair the damage, though the
  numbers there are extrapolations.** In the model, repairing heavy-ion damage
  needs annealing near 1500 °C. V2 is known to survive 500 °C, and 600 °C for 30
  minutes (Babin et al. 2022), so 500 °C is a lower bound on its ceiling, not
  a proven limit; the gap to 1500 °C is large either way. At 1e14 cm⁻² the
  model predicts T2 far below pristine, but that dose sits about 1000× beyond
  the calibrated defect density, so the absolute T2 values there are not
  predictions.
* **A design rule for ensembles.** With emitter yield included, the optimum
  coherence for an ensemble figure of merit is T2* = T2_pristine (1 − aβ),
  which moves by only ±1.7 µs across the parameter sweep while the dose that
  reaches it moves 69×. It applies to ensemble sensing, not to single-centre
  network nodes.
* **Electron irradiation looks about 11× less damaging per emitter** than ion
  implantation (11.3× at the central values). The electron coefficient is
  measured, but the ion coefficient is fitted here from proton data and is
  uncertain by roughly −35% to +55%, so the ratio carries that uncertainty.
* **Laser writing is deterministic in position, not in number.** Single pulse
  yields in SiC sit under the Poisson ceiling of about 37%, so scalable
  creation needs feedback.
* **Mature node lithography can work** if the photonic layer is a whispering
  gallery microdisk rather than a photonic crystal cavity, given radial
  placement of about 90 nm. The model under-predicts its one measured
  placement reference (54 nm measured against 28 nm modelled), so this
  budget is optimistic.
* **The error-correction simulations show no suppression with distance.** In
  every 500-trial study, X-basis logical failures rise from distance 3 to
  distance 5 or 7:
  * `drounds500`: 41 → 95 of 500. The pre-registered interval for the
    difference, +1.2 to +20.2 percentage points, excludes zero.
  * `reordered500`: 35 → 69 of 500 (Fisher exact p ≈ 6e-4, a test added after
    the study, not pre-registered).
  * `timed_scaling500`: 15 → 25 → 37 of 500 for d = 3, 5, 7 (Fisher exact
    p ≈ 2.5e-3 for d = 3 against 7, also added after the study).

  Z-basis failures show no significant change in the first two studies and
  fall in the third (11 → 6 → 3 of 500, not significant). Two features of the setup limit what these
  runs can say:
  * the fixed 16-link schedule makes each round longer as the code grows. At
    300 Hz the full d-round schedule takes about 1.1 s at d = 3 and 3.7 s at d = 5,
    so a round takes about twice as long at d = 5. Data qubits then dephase
    more per round at larger distance, which works against any suppression;
  * the noise settings are far better than published V2 values (for example
    an assumed 1 s electron T2, where measured V2 values are 0.2 to 0.8 ms
    with a Hahn echo and 2.5 to 3.6 ms with dynamical decoupling, and Bell-pair
    infidelity 1e-4 where no two-node V2 entanglement has been reported).

  A December 2026 rebuild of the lost simulation code
  (`thesis_validated_results/rebuild_2026_12/`, new code, not the original)
  reran these studies. X-basis failures rise with distance in every rerun
  (for example 44 → 107 of 500 for the d-round circuit), so the finding above
  holds. Three side results change:
  * Z-basis failures almost vanish in the rebuild (0 or 1 of 500), so the
    Z-basis numbers above are not reproduced. The original model probably had
    a bit-flip noise source that its saved files do not describe.
  * In notebook 20, the coded d = 5 X-basis CNOT is no longer better than the
    duration-matched bare CNOT (inconclusive on the rebuilt timing, worse on
    the saved timing).
  * The rebuilt schedule is about twice as fast as the original and gives the
    same duration with or without reordering, so the speed-up from
    reordering measurements in notebook 21 cannot be tested.

  `thesis_validated_results/REPRODUCIBILITY.md` compares every rerun count
  with the saved one.

  A rerun with a fixed round time and literature noise is the next step.

Each folder's own README and audit files give the full numbers, assumptions
and limitations.

## Running it

Python 3.9 or newer.

```bash
pip install -r requirements.txt

# fabrication model
cd sic_implant_anneal_sim
python run_optimization.py          # plots land in outputs/
python calibrate_coherence.py       # reproduces the coherence fit
python -m pytest test_link_protocol.py

# spin echo model
cd ../reconstruction_draft_2026-10-17/rt_vsi_echo_model
python -m pytest

# reproducibility checks for notebooks 11-21
cd ../../thesis_validated_results/reproducibility
python run_all.py                   # add --full for the distance-5 search
python -m pytest -q

# December 2026 rebuild (new code); the full rerun takes hours
cd ../rebuild_2026_12
python -m pytest -q test_rebuild.py
python compare.py                   # tables from the saved rerun results
```

The notebooks in `thesis_validated_results/notebooks/` read their inputs from
`../data/`.

## Known gaps

* Some results in `thesis_validated_results/` and the script
  `distributed_boundary_trigger_frame_check.py` were generated with a separate
  working code base (`sic_takeover`, called "the baseline code" in the audit notes) that is not part of this
  repository. Their JSON outputs are included, but those runs cannot be
  reproduced from this repository alone.
* About 38 generating scripts for the architecture results, and the `.stim`
  circuits and detector error models, are in that separate code base. Notebooks
  02-04, 06-11 and 16-22 only display saved JSON. Notebook 15 runs again on
  small rebuilt stand-ins for its missing modules.
* For notebooks 11 to 21, `thesis_validated_results/reproducibility/` recomputes
  every interval, difference bound and p-value from the saved counts, and all
  match exactly. It also rebuilds the logical-level checks of notebooks 12 to 17,
  which match the saved values, and confirms the minimum undetected weights 3 and
  5 on an independent standard circuit. This is a reconstruction, not the
  original code. The original Monte Carlo failure counts (for example 41/500
  and 95/500) cannot be regenerated without the original compiler, scheduler
  and decoder. `thesis_validated_results/rebuild_2026_12/` is a new compiler,
  scheduler, sampler and decoder that reruns those studies; its counts are new
  results, not the original ones.
  `thesis_validated_results/REPRODUCIBILITY.md` lists what does and does not
  reproduce for each notebook, with old and new results side by side.
* `thesis_validated_results/` is "validated" in a narrow sense: Clifford
  algebra, minimum-weight bounds, statistics and file hashes were checked. The
  physics and noise parameters were not validated against experiment.
* The implantation profile is an analytic approximation, not a SRIM/TRIM run,
  and the He and H stopping is not reliable. The annealing constants fit one
  rate at one temperature each, so extrapolating them in temperature is not
  meaningful. The limitations sections in `sic_implant_anneal_sim/README.md`
  spell these out.
* The 500-trial error-correction studies cannot resolve logical error rates
  below about 1e-2.

## License

Code is released under the MIT License (see `LICENSE`).
