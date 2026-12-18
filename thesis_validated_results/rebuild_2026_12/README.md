# December 2026 rebuild of the lost simulation code

**This folder is new code written in December 2026. It is not the original
simulation code.** The original compiler, scheduler, noisy sampler and decoder
(the `sic_takeover` workspace) are not in this repository. This rebuild was
written from what the saved notebooks, frozen JSON files and audit notes
describe, then used to rerun the distance studies of notebooks 11, 20 and 21,
the structure checks of notebook 19, a simplified version of notebook 18, and
to make notebook 15 run again. Nothing here was adjusted to reproduce the
saved counts; where the rebuild differs from the saved results, the difference
is reported in `../REPRODUCIBILITY.md`.

## What is rebuilt

| File | What it does |
|---|---|
| `register.py` | Reads the saved register (`../data/scalable_register_layout.json`), so the rebuild uses exactly the original cells, roles, checks, gate order, logical operators and transversal pairs. |
| `timing.py` | The documented parameters: 300 Hz links, nuclear T2 10 s, electron buffer T2 1 s, electron CX 0.1 ms, readout 1 ms, reset 10 µs, nuclear H and feedforward 0, primitive and cell-local optical Pauli probability 1e-4, at most 16 simultaneous links; mean waits (H_k / rate for k links), marginal buffer ages and layer-lumped nuclear dephasing. |
| `compiler.py` | Flagged extraction rounds in the saved gate order (6 CNOTs per weight-4 check, 4 per weight-2), the transversal logical CNOT, final readout, detectors and observables; a greedy layer scheduler; and the Stim circuit with a Bell-assisted remote CNOT for every two-nucleus gate. |
| `decoder.py` | Minimum-weight decoding as an integer program over the detector error model (SciPy HiGHS), weights log((1-p)/p). A non-optimal solve counts as unknown, never as a success. |
| `studies.py` | Reruns the three saved distance studies with their shot counts (500 per case) and seed bases (959000, 991000, 993000). |
| `bare.py` | The duration-matched unencoded remote CNOT, error computed exactly. |
| `structure.py` | Notebook 19 and 21 structure: remote CNOTs, detectors, signature groups, ambiguity, durations. |
| `joint_timing.py` | A simplified notebook 18 study (see below). |
| `compare.py` | Old-versus-new tables with Fisher exact tests, Bonferroni-corrected. |
| `notebook15_compat/` | Small stand-ins for the three `sic_takeover` modules notebook 15 imports. |
| `test_rebuild.py` | Tests (`python -m pytest -q test_rebuild.py`). |

## Choices that are not documented

- **Remote CNOT gadget.** Ideal Bell pair between the two cells' electrons,
  then two-qubit depolarizing noise on the pair, one marginal buffer phase on
  the control side (as `explicit_memory_ablations.json` describes), a
  cell-local optical depolarizing channel on both nuclei, noisy local
  electron-nuclear CNOTs, electron readout, feedforward and a Pauli channel on
  the correction targets.
- **Nuclear measurement and reset** are lumped as one reset, CX and readout
  interval each (1.11 ms) with a single readout flip.
- **Scheduling** puts every operation into the earliest layer of its own kind
  (reset, Hadamard, remote CNOT, measurement). This turns out to be much
  faster than the original schedule: 0.155 s against 0.485 s for the
  distance-3 fixed-round circuit, and 0.519 s against 1.12 s for the
  distance-3 d-round circuit. The original's critical path held about 337
  electron readouts at distance 3 (`scalable_drounds_local_budget.json`);
  this one holds 57 layers.
- **Legacy versus revised measurement order** makes no difference in this
  scheduler, because it already lets independent measurements move early.
- **Failure** means either of the two terminal logical bits is misdecoded, as
  in the saved analysis plans.
- **Seeds** are the saved seed base plus the case index. The saved circuits'
  hashes cannot match, because the circuits are rebuilt.

Because the schedule is faster, every study is run twice: once on the rebuilt
schedule ("native") and once with the nuclear dephasing stretched to the saved
duration of that case ("matched"). Only the dephasing time changes in the
matched variant; gates, link waits and buffer ages stay as rebuilt.

## Running it

```
pip install stim scipy numpy
python studies.py run --workers 4   # resumable, several hours on 4 cores
python studies.py summarize
python structure.py
python joint_timing.py 4
python compare.py                   # writes results/comparison.md
python -m pytest -q test_rebuild.py
```

## A correction made during the run

The first run put the buffer phase on both electrons of every Bell pair. While
it was running I found that `explicit_memory_ablations.json` describes one
"marginal buffer phase on remote control" per remote CNOT, and that
`scalable_complete_operation.json` lists a Pauli channel on correction
targets. I changed the rebuild to follow both, set the partial results aside
and reran every case from the start. Only the second run is reported.

## What the rerun shows

The side-by-side tables are in `../REPRODUCIBILITY.md` and
`results/comparison.md`. In short:

- The rebuilt circuits have exactly the saved structure: the same remote CNOT
  and detector counts, and the same number of error mechanisms with no
  ambiguous signatures, at d = 3, 5 and 7.
- X-basis failures rise with distance in every rerun, on both the rebuilt and
  the matched timing. No study shows suppression with distance.
- Z-basis failures almost vanish in the rebuild (0 or 1 per 500 against the
  saved 3 to 49). In this rebuild every timing noise source ends up as a phase
  error, which cannot flip a Z-basis result; the original evidently had a
  bit-flip-type source that its saved files do not describe.
- The duration-matched bare CNOT reproduces the saved X-basis errors (10.4%
  and 28.4% against 10.50% and 28.44%), but not the Z-basis one (0.11%
  against 0.20%).
