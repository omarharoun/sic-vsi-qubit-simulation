# Reproducibility of notebooks 11 to 21

The error-correction results in notebooks 11 to 21 were generated with a separate
working code base (`sic_takeover`): a physical compiler for the SiC register, a
timing scheduler, noisy circuit sampling and a MILP decoder. That code is not in
this repository and is not available. The notebooks display its saved outputs
in `data/`.

The `reproducibility/` folder, added in December 2026, checks as much of those
results as possible without the original code. **It is a reconstruction. None of
it is the original code**, and nothing here regenerates the Monte Carlo failure
counts.

Each result falls into one of four groups:

* **Recomputed from frozen counts:** the statistics are recalculated from the
  saved counts and coefficients and compared with the saved values.
* **Independent exact calculation:** the same quantity is calculated by a
  different method.
* **Logical-level reconstruction:** the procedure is rebuilt on a reconstructed
  rotated surface-code layout (`reproducibility/layout.py`). Stabilizer
  measurements are ideal, and the physical compilation step is missing.
* **Not reproduced:** the result needs the original circuits, compiler,
  scheduler or decoder.

## How to run

```bash
pip install -r requirements.txt
cd thesis_validated_results/reproducibility
python run_all.py            # about 5 s; writes reproducibility_report.json
python run_all.py --full     # adds the distance-5 search, about 75 s
python -m pytest -q          # 33 tests; RUN_SLOW=1 adds the distance-5 test
```

## Results by notebook

| Notebook | Reproduced here | Not reproduced |
|---|---|---|
| 11 timed distance results | All 12 Bonferroni exact intervals and all 6 difference bounds recomputed from the counts. The match is exact (difference 0). | The counts themselves: 11, 15, 6, 25, 3 and 37 failures per 500. |
| 12 Hadamard and recovery | Logical-level reconstruction. Ideal transversal H and CNOT algebra holds at d = 3, 5 and 7 for every orientation pair. Pairing mixed-orientation patches as if aligned fails, as expected. All 1,632 incoming single-Pauli trajectories (54 per case at d=3, 150 at d=5, 16 cases) are restored, and decoding with the wrong (unchanged) orientation is detected. | The flagged physical circuits; the counterexample in `documents/scalable_H_counterexample.txt`; the 3,600 mechanism checks; the 182 residual classes; the optical pair counts (73/233/481, 81/257/529). |
| 13 magic-state baseline | Independent exact calculation. Weight counts come from the MacWilliams identity rather than enumeration. All 12 rows of acceptance, output error and raw-state cost match. | Nothing; this notebook was already self-contained. |
| 14 injection and correlated inputs | Independent exact calculation. All 5 burst-mixture rows and the injection formula p + q/2 − pq match. | Nothing; this notebook was already self-contained. |
| 15 encoded S readout check | Logical-level reconstruction following the notebook's own source, with the same seeds and the same lookup decoder. Trials (40/104/200), corrected failures (0), uncorrected failures (12/20/28), readout syndromes (8/22/44) and the CNOT count (9/25/49) all match. | Compilation into physical nuclear and electron operations. The notebook itself still cannot run, because it imports `qec_reference` and two other missing modules. |
| 16 S recovery rounds | Logical-level reconstruction of the product-Y projection audit at d = 3, 5 and 7. Uniform check bits (8/24/48), relation sign (+1), checks in the relation (4/12/24) and undetectable Z locations (9/25/49) all match. | The one-round failure and two-round fix: the 3/5/7 conflict groups, the 498 trajectories and the counterexample file. Also the S-injection timing table. All of these need the flagged physical circuits. |
| 17 Y-resource factory | Independent exact calculation. Accepted weight counts are 1, 7, 7, 1, and the 4 rows with perfect supporting operations match for acceptance and output error. | The supporting-fault coefficient of about 8q, the break-even values and the 200,000-shot check. These depend on the original factory circuit and where its noise was placed. |
| 18 joint timing decoder | The 4 Bonferroni intervals and the exact paired p = 0.625 (3 improved, 1 worsened) are recomputed, and the counts are consistent. | The 128 and 130 failures out of 2,000, and the timing-aware decoder. |
| 19 distance schedule and fault bounds | Recomputed from saved coefficients: duration = A / link rate + B at 300 and 3000 Hz, consistent with the distance schedule, and no finite link rate brings d=5 down to the d=3 duration. An **independent standard circuit** (two rotated patches, one preparation round plus d rounds, transversal CNOT, d rounds, readout, a fault after every operation) has minimum undetected logical weight exactly 3 at d=3 and 5 at d=5 in both bases. At d=5 every one of about 35.9 million pairs was checked. This agrees with the notebook's claim, but it is a different circuit (112 vs 224 detectors at d=3). | The original circuits (569 and 2841 remote CNOTs), their 74.8 million pair audit, the d=7 witness, and the A and B coefficients themselves. |
| 20 distance-dependent timed results | All 8 intervals, the X-basis difference bound of +1.19 to +20.16 points, the Z bound, and the 4 coded-minus-bare bounds are recomputed exactly. The "not established" verdict follows from the bounds. | The counts 34, 41, 49 and 95 per 500, and the bare-CNOT errors (0.203%, 10.50%, 28.44%), which come from the original timing model. |
| 21 measurement-order schedule | All 8 intervals, both difference bounds and the 4 coded-minus-bare bounds recomputed exactly. The fractional schedule reductions are also recomputed. | The scheduler and its durations (1.12 → 0.95 s, 3.66 → 2.71 s); the counts 30, 35, 32 and 69 per 500. |

The post-hoc Fisher p-values quoted in the top-level README are recomputed too:
about 5.8e-4 for X at d=3 against d=5 in the reordered study, and about 2.5e-3
for X at d=3 against d=7 in the fixed-round study.

## What this means for the headline claims

Every statistic the README and the notebooks draw from these studies follows
exactly from the saved counts. No headline claim changes. The counts themselves
cannot be regenerated without the original code, so the error-correction
findings still rest on the saved outputs of that code. Fully reproducing them
would mean rebuilding the physical compiler, timing model and decoder and
running new studies. The numbers from such a rebuild would not be expected to
match the saved counts exactly.
