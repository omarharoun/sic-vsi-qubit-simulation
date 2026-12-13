# Joint modulation fit summary

**DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS; NO HARDWARE CLAIMS**

## Design
- seed 20261018; truth T2=80.0 us, A=0.3, f=0.5 MHz
- trials requested 40, used 40, reduced=False
- runtime 5.42s (cap 60.0s)
- criterion: |bias| <= max(2% of truth, 2*std/sqrt(N)) and boundary<=0.05 (diagnostic only)

## Diagnostics of identifiability
- `alias_safe_sigma0.02` (pts=1001, alias_control=False): sample mod factor at true f min=0.7 max=1 std=0.1061; coarse ties at min (median)=1
- `alias_safe_sigma0.10` (pts=1001, alias_control=False): sample mod factor at true f min=0.7 max=1 std=0.1061; coarse ties at min (median)=1
- `alias_control_sigma0.02` (pts=101, alias_control=True): sample mod factor at true f min=1 max=1 std=0; coarse ties at min (median)=47
- `alias_control_sigma0.10` (pts=101, alias_control=True): sample mod factor at true f min=1 max=1 std=0; coarse ties at min (median)=2

## Results

| case | model | param | mean | bias | std | rel std | 2.5% | 97.5% | bnd | diagnostic |
|---|---|---|---|---|---|---|---|---|---|---|
| alias_safe_sigma0.02 | joint | T2 | 79.97 | -0.03 | 0.1950673782 | 0.002438342228 | 79.4 | 80.205 | 0 | diagnostic_consistent |
| alias_safe_sigma0.02 | joint | A | 0.3 | 0 | 0 | 0 | 0.3 | 0.3 | 0 | diagnostic_consistent |
| alias_safe_sigma0.02 | joint | f | 0.5 | 0 | 0 | 0 | 0.5 | 0.5 | 0 | diagnostic_consistent |
| alias_safe_sigma0.02 | envelope_only | T2 | 66.805 | -13.195 | 0.1600480697 | 0.002000600871 | 66.4 | 67.005 | 0 | diagnostic_check |
| alias_safe_sigma0.02 | oracle | T2 | 79.97 | -0.03 | 0.1950673782 | 0.002438342228 | 79.4 | 80.205 | 0 | diagnostic_consistent |
| alias_safe_sigma0.10 | joint | T2 | 80.08 | 0.08 | 1.262313708 | 0.01577892135 | 77.395 | 82.22 | 0 | diagnostic_consistent |
| alias_safe_sigma0.10 | joint | A | 0.3015 | 0.0015 | 0.01311683201 | 0.04372277338 | 0.28 | 0.32 | 0 | diagnostic_consistent |
| alias_safe_sigma0.10 | joint | f | 0.5 | 0 | 0.0002264554068 | 0.0004529108137 | 0.499975 | 0.500025 | 0 | diagnostic_consistent |
| alias_safe_sigma0.10 | envelope_only | T2 | 66.83 | -13.17 | 0.7706806848 | 0.00963350856 | 65.595 | 68.405 | 0 | diagnostic_check |
| alias_safe_sigma0.10 | oracle | T2 | 80.01 | 0.01 | 0.9984089908 | 0.01248011238 | 78.195 | 82.005 | 0 | diagnostic_consistent |
| alias_control_sigma0.02 | joint | T2 | 80.645 | 0.645 | 0.7558150635 | 0.009447688294 | 79.2 | 81.805 | 0 | diagnostic_consistent |
| alias_control_sigma0.02 | joint | A | 0.0155 | -0.2845 | 0.008458041235 | 0.02819347078 | 0 | 0.02 | 0.225 | diagnostic_check |
| alias_control_sigma0.02 | joint | f | 0.334175 | -0.165825 | 0.03286248543 | 0.06572497086 | 0.3 | 0.4 | 0.275 | diagnostic_check |
| alias_control_sigma0.02 | envelope_only | T2 | 79.95 | -0.05 | 0.5795665932 | 0.007244582414 | 79 | 80.805 | 0 | diagnostic_consistent |
| alias_control_sigma0.02 | oracle | T2 | 79.95 | -0.05 | 0.5795665932 | 0.007244582414 | 79 | 80.805 | 0 | diagnostic_consistent |
| alias_control_sigma0.10 | joint | T2 | 83.435 | 3.435 | 3.250526585 | 0.04063158231 | 78.16 | 89.855 | 0 | diagnostic_check |
| alias_control_sigma0.10 | joint | A | 0.077 | -0.223 | 0.04653093815 | 0.1551031272 | 0 | 0.2 | 0.05 | diagnostic_check |
| alias_control_sigma0.10 | joint | f | 0.44445 | -0.05555 | 0.109081468 | 0.2181629361 | 0.3 | 0.68215 | 0.05 | diagnostic_check |
| alias_control_sigma0.10 | envelope_only | T2 | 79.9 | -0.1 | 2.812426637 | 0.03515533297 | 73.99 | 84.425 | 0 | diagnostic_consistent |
| alias_control_sigma0.10 | oracle | T2 | 79.9 | -0.1 | 2.812426637 | 0.03515533297 | 73.99 | 84.425 | 0 | diagnostic_consistent |

> Transparency note -- zero empirical A/f spreads (grid quantization). The zero empirical standard deviations for A and f in the alias_safe_sigma0.02 joint row (A std = 0, f std = 0) mean all 40 fitted estimates landed at the same discrete local-refinement grid values at the reported precision (A step 0.02, f step 0.001 MHz), so the spread is quantized to zero. This is grid quantization and must not be interpreted as zero physical/parameter uncertainty. It is one reason to treat the reported empirical Monte Carlo spreads as grid-limited (bounded below by the refinement steps).

## Notes
- DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS; NO HARDWARE CLAIMS.
- Toy additive i.i.d. Gaussian noise; no experimental data.
- oracle holds A,f at truth (optimistic ceiling, not achievable inference).
- alias_control: A and f are NOT identifiable; fitted values are meaningless.
- The zero empirical A/f spreads in alias_safe_sigma0.02 joint rows are grid quantization (all fitted estimates share discrete local-refinement grid values), not zero physical/parameter uncertainty; the reported Monte Carlo spreads are therefore grid-limited.
