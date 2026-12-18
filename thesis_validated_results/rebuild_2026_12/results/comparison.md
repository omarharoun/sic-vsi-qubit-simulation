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

