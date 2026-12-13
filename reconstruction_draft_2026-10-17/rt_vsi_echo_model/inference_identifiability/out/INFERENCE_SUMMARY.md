# Inference-identifiability summary

**DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS**

## Pre-declared criterion
- reliable iff |relative bias| <= 0.1, relative std <= 0.1, boundary fraction <= 0.05
- seed 20261017, 200 trials, truth T2=80.0 us, A=0.3, f=0.5 MHz

## Results

| case | pre | sigma | pts | assumption | bias (us) | rel bias | rel std | RMSE | 2.5% | 97.5% | out>10% | bnd | decision |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full_range_sigma0.02 | Y | 0.02 | 101 | envelope_only | -0.0195 | -0.00024375 | 0.006614019178 | 0.5281571736 | 78.9975 | 80.9025 | 0 | 0 | reliable |
| full_range_sigma0.02 | Y | 0.02 | 101 | known_modulation | -0.0195 | -0.00024375 | 0.006614019178 | 0.5281571736 | 78.9975 | 80.9025 | 0 | 0 | reliable |
| full_range_sigma0.10 | Y | 0.1 | 101 | envelope_only | -0.1095 | -0.00136875 | 0.03402020477 | 2.717011226 | 74.8 | 85.62 | 0 | 0 | reliable |
| full_range_sigma0.10 | Y | 0.1 | 101 | known_modulation | -0.1095 | -0.00136875 | 0.03402020477 | 2.717011226 | 74.8 | 85.62 | 0 | 0 | reliable |
| weak_observability_sigma0.10 | Y | 0.1 | 21 | envelope_only | 0.0175 | 0.00021875 | 0.1189772315 | 9.494369384 | 65.6975 | 99.02 | 0.395 | 0 | unreliable |
| weak_observability_sigma0.10 | Y | 0.1 | 21 | known_modulation | 0.0175 | 0.00021875 | 0.1189772315 | 9.494369384 | 65.6975 | 99.02 | 0.395 | 0 | unreliable |
| diag_resolved_full_sigma0.02 | n | 0.02 | 2001 | envelope_only | -13.1785 | -0.16473125 | 0.001439076315 | 13.17900034 | 66.6 | 67 | 1 | 0 | unreliable |
| diag_resolved_full_sigma0.02 | n | 0.02 | 2001 | known_modulation | -0.0015 | -1.875e-05 | 0.001787543706 | 0.1426534262 | 79.7 | 80.3 | 0 | 0 | reliable |
| diag_resolved_full_sigma0.10 | n | 0.1 | 2001 | envelope_only | -13.1665 | -0.16458125 | 0.007166230546 | 13.17891308 | 65.7 | 67.9 | 1 | 0 | unreliable |
| diag_resolved_full_sigma0.10 | n | 0.1 | 2001 | known_modulation | 0.0235 | 0.00029375 | 0.008796964326 | 0.7023887812 | 78.7 | 81.3025 | 0 | 0 | reliable |

## Notes
- DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS.
- Toy additive independent Gaussian noise; no experimental data.
- known_modulation uses the ORACLE A=0.30, f=0.5 (not achievable inference).
- Main 2 us design aliases the 0.5 MHz modulation (factor == 1 at samples).
