# Reproducibility of notebooks 11 to 21

The error-correction results in notebooks 11 to 21 were generated with a separate
working code base (`sic_takeover`): a physical compiler for the SiC register, a
timing scheduler, noisy circuit sampling and a MILP decoder. That code is not in
this repository and is not available. The notebooks display its saved outputs
in `data/`.

The `reproducibility/` folder, added in December 2026, checks as much of those
results as possible without the original code. **It is a reconstruction. None of
it is the original code.**

The `rebuild_2026_12/` folder, also added in December 2026, goes further: it is
a **new** compiler, scheduler, noisy sampler and decoder written from what the
notebooks and saved files describe, and it reruns the Monte Carlo studies. Its
counts are new results from rebuilt code, not regenerated original counts. The
section [December 2026 rebuild and rerun](#december-2026-rebuild-and-rerun)
compares every rerun result with the saved one.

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
| 15 encoded S readout check | Logical-level reconstruction following the notebook's own source, with the same seeds and the same lookup decoder. Trials (40/104/200), corrected failures (0), uncorrected failures (12/20/28), readout syndromes (8/22/44) and the CNOT count (9/25/49) all match. | Nothing left. The notebook now runs end to end on small rebuilt stand-ins for its three missing modules (`rebuild_2026_12/notebook15_compat/`), including compilation into electron-mediated remote CNOTs and readout, and its output equals the saved rows exactly. |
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
exactly from the saved counts. The original counts cannot be regenerated
without the original code, so a rebuild was written and the studies rerun
(next section). The headline claim, that these simulations show no
suppression with distance, holds in every rerun.


## December 2026 rebuild and rerun

**Everything in this section comes from new code written in December 2026
(`rebuild_2026_12/`), not from the original `sic_takeover` code.** The rebuild
uses the saved register file directly and the documented parameters (300 Hz
links, nuclear T2 10 s, buffer T2 1 s, primitive and optical Pauli
probability 1e-4, 16 links, mean waits and marginal buffer phases). Choices the
saved files do not document are listed in `rebuild_2026_12/README.md`. Nothing
was adjusted to match the saved counts.

Two differences shape every comparison below:

1. **The rebuilt schedule is shorter.** The circuits have exactly the saved
   structure (same remote CNOTs, detectors and error mechanisms), but the
   rebuilt scheduler packs them into fewer layers, for example 0.52 s against
   1.12 s for the distance-3 d-round circuit. Each study was therefore run
   twice: on the rebuilt schedule ("native") and with nuclear dephasing
   stretched to the saved duration of each case ("matched").
2. **Z-basis failures almost vanish.** In the rebuild every timing noise
   source becomes a phase error, which cannot flip a Z-basis result, and the
   remaining bit-flip noise (1e-4 per location) rarely defeats the code. The
   saved Z-basis counts (3 to 49 per 500) must come from a bit-flip-type
   source in the original model that its saved files do not describe. Every
   Z-basis comparison below differs for that reason.

Each rebuilt count is tested against the saved count with a two-sided Fisher
exact test, with the 0.05 level split over the cases of that study
(Bonferroni). Rebuilt intervals use the saved analysis exactly: Clopper–Pearson
intervals for known failures and unresolved solves, Bonferroni over all of
them, and conservative difference bounds. The MILP decoder resolved every shot
optimally, so there are no unknown outcomes.

### Old against new, notebook by notebook

| Notebook | Saved result | Rebuild result | Different? | Headline changes? |
|---|---|---|---|---|
| 11 timed distance (fixed rounds) | X failures 15, 25, 37 of 500 at d = 3, 5, 7; Z 11, 6, 3; every difference interval includes 0 | Native: X 6, 10, 22; Z 0, 0, 0; every interval includes 0. Matched: X 25, 41, 152; Z 0, 0, 0; X intervals for 5 to 7 and 3 to 7 lie above 0 | Z at d=3 in both variants (p = 0.0009) and X at d=7 matched (p ≈ 3e-21); the rest not significant | No. X still rises with distance; on matched timing the rise becomes significant, which strengthens the "no suppression" finding. The Z decrease cannot be checked because the rebuild has no Z failures |
| 12 Hadamard and recovery | Logical algebra and 1,632 trajectories restored | Same, from the logical-level reconstruction above | No | No. The flagged physical audit was not rerun |
| 13 magic-state baseline | 12 rows | Same 12 rows | No | No |
| 14 injection and correlated inputs | 5 rows and formula | Same | No | No |
| 15 encoded S readout | 40/104/200 trials, 12/20/28 uncorrected, 0 corrected, 8/22/44 syndromes, 9/25/49 remote CNOTs | The notebook itself now runs on the rebuild and gives exactly the same rows | No | No |
| 16 S recovery rounds | Projection audit rows | Same, logical level | No | No. The one-round counterexample was not rerun |
| 17 Y-resource factory | Weight counts and 4 perfect-support rows | Same | No | No |
| 18 joint timing decoder | 128 vs 130 of 2,000 (conditioned vs mean decoder), 3 improved, 1 worsened, p = 0.625 | Simplified study (d=3 X, fixed rounds, no follow-up): 25 vs 27 of 2,000, 2 improved, 0 worsened, p = 0.5 | Not like for like, so no test | No. In both, conditioning on the actual timing makes no significant difference |
| 19 distance schedule and fault bounds | 569/2841/7969 remote CNOTs, 224/1056/2880 detectors, 0 ambiguous groups, durations 1.12/3.66/9.83 s | Same CNOTs, detectors and mechanism counts, 0 ambiguous groups; durations 0.52/2.23/6.20 s | Durations only | No. The distance-3 argument (no weight 1 or 2 undetected error) holds because no signature is ambiguous |
| 20 d-round timed results | X 41 → 95, interval +1.2 to +20.2 points (above 0); Z 34, 49; coded d=5 X better than its bare reference | Native: X 44 → 107, interval +2.6 to +22.3; matched: X 78 → 200, interval +12.4 to +35.9; Z 1, 0 in both | Z in both variants; X in matched only | No for distance scaling: the X rise is reproduced. Yes for the coded-against-bare comparison: the coded d=5 X result is no longer better than the bare CNOT (inconclusive native, worse matched), coded d=3 X becomes worse than bare (saved: inconclusive), and coded Z is no longer worse than bare (inconclusive, because the rebuild has almost no Z failures) |
| 21 measurement order | X 35 → 69, interval −2.0 to +15.4 (includes 0); Z 30, 32; durations 1.12 → 0.95 s and 3.66 → 2.71 s | Native: X 36 → 103, interval +3.8 to +22.7; matched: X 52 → 128, interval +4.6 to +25.4; Z 1, 0. The rebuilt scheduler gives the same duration for both orders | Z in both variants; d=5 X in both | No for the main question (no suppression in either basis). The X rise is now significant on the conservative bounds, where the saved study only had the post-hoc Fisher p ≈ 6e-4. The saved coded-against-bare results (coded Z worse, coded d=5 X better) both become inconclusive. The saved schedule reduction from reordering cannot be tested, since the rebuilt scheduler has nothing to reorder |

The native d-round circuit is the same for notebooks 20 and 21 in the
rebuild, so their native runs are two independent samples of one circuit with
different seeds: 44 and 36 X failures at d=3, 107 and 103 at d=5. They agree.

### Detailed tables

#### Notebook 11: timed_scaling500 (fixed rounds), rebuild native timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0083 (0.05 split over 6 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 0.155 s | 11/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.00092 | yes |
| 5 | Z | 0.423 s | 6/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.031 | no |
| 7 | Z | 0.863 s | 3/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.25 | no |
| 3 | X | 0.155 s | 15/500 | 6/500 (0 unknown) | [0.3, 4.6]% | 0.075 | no |
| 5 | X | 0.423 s | 25/500 | 10/500 (0 unknown) | [0.7, 5.8]% | 0.015 | no |
| 7 | X | 0.863 s | 37/500 | 22/500 (0 unknown) | [2.2, 8.9]% | 0.059 | no |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-5.8, 3.8]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| Z | 5 to 7 | [-4.5, 3.4]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| Z | 3 to 7 | [-6.0, 2.9]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| X | 3 to 5 | [-4.5, 8.4]% | [-3.9, 5.5]% | inconclusive (includes 0) |
| X | 5 to 7 | [-5.2, 10.0]% | [-3.5, 8.3]% | inconclusive (includes 0) |
| X | 3 to 7 | [-2.7, 11.3]% | [-2.4, 8.7]% | inconclusive (includes 0) |

#### Notebook 11: timed_scaling500 (fixed rounds), rebuild matched timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0083 (0.05 split over 6 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 0.485 s | 11/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.00092 | yes |
| 5 | Z | 1.010 s | 6/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.031 | no |
| 7 | Z | 1.985 s | 3/500 | 0/500 (0 unknown) | [0.0, 2.5]% | 0.25 | no |
| 3 | X | 0.484 s | 15/500 | 25/500 (0 unknown) | [2.6, 9.7]% | 0.15 | no |
| 5 | X | 1.009 s | 25/500 | 41/500 (0 unknown) | [5.1, 13.5]% | 0.055 | no |
| 7 | X | 1.984 s | 37/500 | 152/500 (0 unknown) | [24.7, 37.8]% | 2.8e-21 | yes |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-5.8, 3.8]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| Z | 5 to 7 | [-4.5, 3.4]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| Z | 3 to 7 | [-6.0, 2.9]% | [-2.5, 2.5]% | inconclusive (includes 0) |
| X | 3 to 5 | [-4.5, 8.4]% | [-4.6, 10.9]% | inconclusive (includes 0) |
| X | 5 to 7 | [-5.2, 10.0]% | [11.1, 32.7]% | higher (interval above 0) |
| X | 3 to 7 | [-2.7, 11.3]% | [15.0, 35.2]% | higher (interval above 0) |

#### Notebook 20: drounds500 (d rounds, legacy order), rebuild native timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0125 (0.05 split over 4 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 0.519 s | 34/500 | 1/500 (0 unknown) | [0.0, 2.7]% | 1.2e-09 | yes |
| 5 | Z | 2.226 s | 49/500 | 0/500 (0 unknown) | [0.0, 2.3]% | 1e-15 | yes |
| 3 | X | 0.519 s | 41/500 | 44/500 (0 unknown) | [5.7, 14.0]% | 0.82 | no |
| 5 | X | 2.226 s | 95/500 | 107/500 (0 unknown) | [16.6, 28.0]% | 0.39 | no |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-5.1, 11.0]% | [-2.7, 2.3]% | inconclusive (includes 0) |
| X | 3 to 5 | [1.2, 20.2]% | [2.6, 22.3]% | higher (interval above 0) |

| d | basis | saved bare | rebuild bare | saved coded minus bare | rebuild coded minus bare | rebuild verdict |
|---|---|---|---|---|---|---|
| 3 | Z | 0.2% | 0.1% | [3.9, 11.4]% | [-0.1, 2.6]% | coded inconclusive (includes 0) |
| 5 | Z | 0.2% | 0.1% | [6.3, 14.9]% | [-0.1, 2.2]% | coded inconclusive (includes 0) |
| 3 | X | 10.5% | 5.1% | [-5.3, 2.8]% | [0.6, 8.8]% | coded worse (interval above 0) |
| 5 | X | 28.4% | 19.1% | [-14.0, -3.1]% | [-2.5, 8.9]% | coded inconclusive (includes 0) |

#### Notebook 20: drounds500 (d rounds, legacy order), rebuild matched timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0125 (0.05 split over 4 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 1.122 s | 34/500 | 1/500 (0 unknown) | [0.0, 2.7]% | 1.2e-09 | yes |
| 5 | Z | 3.662 s | 49/500 | 0/500 (0 unknown) | [0.0, 2.3]% | 1e-15 | yes |
| 3 | X | 1.121 s | 41/500 | 78/500 (0 unknown) | [11.4, 21.6]% | 0.0004 | yes |
| 5 | X | 3.661 s | 95/500 | 200/500 (0 unknown) | [34.0, 47.3]% | 3.6e-13 | yes |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-5.1, 11.0]% | [-2.7, 2.3]% | inconclusive (includes 0) |
| X | 3 to 5 | [1.2, 20.2]% | [12.4, 35.9]% | higher (interval above 0) |

| d | basis | saved bare | rebuild bare | saved coded minus bare | rebuild coded minus bare | rebuild verdict |
|---|---|---|---|---|---|---|
| 3 | Z | 0.2% | 0.1% | [3.9, 11.4]% | [-0.1, 2.6]% | coded inconclusive (includes 0) |
| 5 | Z | 0.2% | 0.1% | [6.3, 14.9]% | [-0.1, 2.2]% | coded inconclusive (includes 0) |
| 3 | X | 10.5% | 10.4% | [-5.3, 2.8]% | [1.0, 11.2]% | coded worse (interval above 0) |
| 5 | X | 28.4% | 28.4% | [-14.0, -3.1]% | [5.7, 18.9]% | coded worse (interval above 0) |

#### Notebook 21: reordered500 (d rounds, revised order), rebuild native timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0125 (0.05 split over 4 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 0.519 s | 30/500 | 1/500 (0 unknown) | [0.0, 2.7]% | 2e-08 | yes |
| 5 | Z | 2.226 s | 32/500 | 0/500 (0 unknown) | [0.0, 2.3]% | 2.8e-10 | yes |
| 3 | X | 0.519 s | 35/500 | 36/500 (0 unknown) | [4.4, 12.1]% | 1 | no |
| 5 | X | 2.226 s | 69/500 | 103/500 (0 unknown) | [15.9, 27.1]% | 0.0056 | yes |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-6.9, 7.7]% | [-2.7, 2.3]% | inconclusive (includes 0) |
| X | 3 to 5 | [-2.0, 15.4]% | [3.8, 22.7]% | higher (interval above 0) |

| d | basis | saved bare | rebuild bare | saved coded minus bare | rebuild coded minus bare | rebuild verdict |
|---|---|---|---|---|---|---|
| 3 | Z | 0.2% | 0.1% | [3.3, 10.4]% | [-0.1, 2.6]% | coded inconclusive (includes 0) |
| 5 | Z | 0.2% | 0.1% | [3.6, 10.9]% | [-0.1, 2.2]% | coded inconclusive (includes 0) |
| 3 | X | 9.0% | 5.1% | [-4.8, 2.8]% | [-0.7, 7.0]% | coded inconclusive (includes 0) |
| 5 | X | 22.5% | 19.1% | [-12.6, -2.8]% | [-3.2, 8.0]% | coded inconclusive (includes 0) |

#### Notebook 21: reordered500 (d rounds, revised order), rebuild matched timing

Cases differ from the saved count when the two-sided Fisher exact p is below 0.0125 (0.05 split over 4 cases).

| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |
|---|---|---|---|---|---|---|---|
| 3 | Z | 0.950 s | 30/500 | 1/500 (0 unknown) | [0.0, 2.7]% | 2e-08 | yes |
| 5 | Z | 2.709 s | 32/500 | 0/500 (0 unknown) | [0.0, 2.3]% | 2.8e-10 | yes |
| 3 | X | 0.950 s | 35/500 | 52/500 (0 unknown) | [7.0, 15.8]% | 0.072 | no |
| 5 | X | 2.709 s | 69/500 | 128/500 (0 unknown) | [20.4, 32.4]% | 3.5e-06 | yes |

| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |
|---|---|---|---|---|
| Z | 3 to 5 | [-6.9, 7.7]% | [-2.7, 2.3]% | inconclusive (includes 0) |
| X | 3 to 5 | [-2.0, 15.4]% | [4.6, 25.4]% | higher (interval above 0) |

| d | basis | saved bare | rebuild bare | saved coded minus bare | rebuild coded minus bare | rebuild verdict |
|---|---|---|---|---|---|---|
| 3 | Z | 0.2% | 0.1% | [3.3, 10.4]% | [-0.1, 2.6]% | coded inconclusive (includes 0) |
| 5 | Z | 0.2% | 0.1% | [3.6, 10.9]% | [-0.1, 2.2]% | coded inconclusive (includes 0) |
| 3 | X | 9.0% | 9.0% | [-4.8, 2.8]% | [-2.0, 6.8]% | coded inconclusive (includes 0) |
| 5 | X | 22.5% | 22.4% | [-12.6, -2.8]% | [-2.0, 10.0]% | coded inconclusive (includes 0) |

#### Notebook 19 and 21: d-round schedule structure

| d | basis | remote CX saved / rebuild | detectors saved / rebuild | signature groups saved / rebuild | ambiguous saved / rebuild | legacy duration saved / rebuild | revised duration saved / rebuild |
|---|---|---|---|---|---|---|---|
| 3 | Z | 569 / 569 | 224 / 224 | 1564 / 1563 | 0 / 0 | 1.122 / 0.519 s | 0.950 / 0.519 s |
| 3 | X | 569 / 569 | 224 / 224 | 1568 / 1567 | 0 / 0 | 1.121 / 0.519 s | 0.950 / 0.519 s |
| 5 | Z | 2841 / 2841 | 1056 / 1056 | 8648 / 8647 | 0 / 0 | 3.662 / 2.226 s | 2.709 / 2.226 s |
| 5 | X | 2841 / 2841 | 1056 / 1056 | 8652 / 8651 | 0 / 0 | 3.661 / 2.226 s | 2.709 / 2.226 s |
| 7 | Z | 7969 / 7969 | 2880 / 2880 | 25276 / 25275 | 0 / 0 | 9.830 / 6.203 s | not saved / 6.203 s |
| 7 | X | 7969 / 7969 | 2880 / 2880 | 25280 / 25279 | 0 / 0 | 9.828 / 6.203 s | not saved / 6.203 s |

The saved signature-group counts include the empty signature, so they are one more than the rebuild's count of non-empty groups; the rebuilt detector error models have exactly the saved number of mechanisms.

#### Notebook 18: mean-timing versus timing-conditioned decoder (simplified rebuild, not like for like)

| quantity | saved (40-cell adaptive instrument) | rebuild (d=3 X, fixed rounds, no follow-up) |
|---|---|---|
| conditioned decoder failures | 128/2000 | 25/2000 [0.7, 2.3]% |
| mean-model decoder failures | 130/2000 | 27/2000 [0.8, 2.4]% |
| improved / worsened by conditioning | 3 / 1 | 2 / 0 |
| paired exact p | 0.625 | 0.5 |

