# Scenario metadata

**DRAFT / ILLUSTRATIVE / UNFITTED SCENARIOS -- NOT HARDWARE CALIBRATION**

## Disclaimers
- DRAFT / ILLUSTRATIVE / UNFITTED SCENARIO -- NOT HARDWARE CALIBRATION.
- No fit, no digitized data, no confidence intervals, no calibrated modulation.
- tau is the inter-pulse delay (echo at 2 tau); T2 is defined against tau.
- Ensemble V2 anchor (Carter 2015): RT echo T2 < 10 us at low field, ~80 us at 68 mT.
- Single V2 (Widmann 2015): T1 = 500 us; T2 inconclusive; ~160 us lower bound;
- ~1 ms is an upper-limit estimate from T1 and is NOT a measured T2.
- Widmann (single centres) is NOT used as an ensemble curve point. Do not extrapolate beyond measured fields.

## Grid
- tau: 0.0 to 200.0 us (2001 points)
- fields (mT): [0.0, 17.0, 34.0, 51.0, 68.0]
- stretch: 1.0 (pure exponential limit)

## Field scenario (illustrative, unfitted)
- field_ref_mt: 68.0
- t2_at_ref_us: 80.0
- t2_at_low_field_us: 8.0 (scenario choice BELOW the Carter '<10 us at low field' bound; not a measurement)
- shape: straight interpolation between endpoints; clamped; NOT a fit

## Scenarios
- `modulation_off`: A=0.0, f by field (MHz)={'0': 0.0, '17': 0.0, '34': 0.0, '51': 0.0, '68': 0.0}, tau_mod=None -- pure exponential envelope; modulation disabled (A = 0)
- `modulation_on`: A=0.3, f by field (MHz)={'0': 0.0, '17': 0.143905, '34': 0.28781, '51': 0.431715, '68': 0.57562}, tau_mod=None -- illustrative undamped modulation at the 29Si Larmor frequency (A = 0.3, f = |gamma_29Si| B)
- `modulation_on_damped`: A=0.3, f by field (MHz)={'0': 0.0, '17': 0.143905, '34': 0.28781, '51': 0.431715, '68': 0.57562}, tau_mod=100.0 -- illustrative damped modulation at the 29Si Larmor frequency (A = 0.3, f = |gamma_29Si| B, tau_mod = 100 us; relaxes to 1 - A/2)

## Provenance
- S. G. Carter et al., Phys. Rev. B 92, 161202(R) (2015) -- DOI 10.1103/PhysRevB.92.161202 -- https://arxiv.org/abs/1506.05641
  - system: room-temperature ENSEMBLE of V2 silicon vacancies (V_Si, k site) in 4H-SiC
  - measured: spin-echo T2 below 10 us at low field, rising to ~80 us at 68 mT over a field sweep; the echo envelope is modulated and the modulation is attributed to nuclear spins and described by a model. Time axis: inter-pulse delay tau; whether the exponential T2 fit uses tau or 2 tau is not stated
- M. Widmann et al., Nature Materials 14, 164-168 (2015) -- DOI 10.1038/nmat4145 -- https://arxiv.org/abs/1407.0180
  - system: room-temperature SINGLE V2 silicon vacancies (V_Si) in 4H-SiC
  - measured: T1 = 500 us; the Hahn-echo trace is too modulated for a conclusive T2; a revival near 160 us is only a LOWER BOUND; ~1 ms is only an UPPER-LIMIT estimate derived from T1
