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

* **Implantation and annealing do not overlap.** Repairing heavy ion implant
  damage needs annealing above roughly 1500 °C, while V_Si does not survive
  much above 500 to 600 °C. In a 4000 sample Monte Carlo over every weakly
  constrained parameter, no sample reached half the pristine T2. The problem
  becomes a dose ceiling (near 2.3e11 cm⁻² for 180 keV Al) rather than an
  anneal recipe.
* **A design rule that survives the uncertainty.** With emitter yield included,
  the optimum coherence is T2* = T2_pristine (1 − aβ), which moves by only
  ±1.7 µs across the parameter sweep while the dose that reaches it moves 69×.
* **Electron irradiation is 11.3× less damaging per emitter** than ion
  implantation, a ratio of two measured coefficients.
* **Laser writing is deterministic in position, not in number.** Single pulse
  yields in SiC sit under the Poisson ceiling of about 37%, so scalable
  creation needs feedback.
* **Mature node lithography can work** if the photonic layer is a whispering
  gallery microdisk rather than a photonic crystal cavity, given radial
  placement of about 90 nm.
* **Error correction results are reported honestly.** In a 500 trial study,
  distance 3 and distance 5 failure rates overlap within their comparison
  intervals, so these simulations do not yet show suppression with distance.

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
```

The notebooks in `thesis_validated_results/notebooks/` read their inputs from
`../data/`.

## Known gaps

* Some results in `thesis_validated_results/` and the script
  `distributed_boundary_trigger_frame_check.py` were generated with a separate
  working code base (`sic_takeover`, called "the baseline code" in the audit notes) that is not part of this
  repository. Their JSON outputs are included, but those runs cannot be
  reproduced from this repository alone.
* The implantation profile is an analytic approximation, not a SRIM/TRIM run,
  and several annealing constants are order of magnitude estimates. The
  limitations sections in `sic_implant_anneal_sim/README.md` spell these out.

## License

Code is released under the MIT License (see `LICENSE`).
