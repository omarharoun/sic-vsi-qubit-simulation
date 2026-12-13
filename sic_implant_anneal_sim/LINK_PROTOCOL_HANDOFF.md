# Link-protocol handoff (checkpoint 3, 30 Sep 2026)

Status: the Barrett-Kok (BK) conditional model now exists, is validated
against analytical limits, and has been run for V2 microdisk nodes.

**The resource Monte Carlo (`node_budget.py`) has NOT been switched to the
protocol model.** Section 4 lists the detector, spin and collection-topology
assumptions that such a switch would import. Read it first. The baseline code's folder
(`.../sic_takeover`) was read only and never modified.

## 0. Commands

    cd sic_implant_anneal_sim
    PYTHONPATH=. python test_link_protocol.py   # 13 analytical-limit / cross-method tests
    PYTHONPATH=. python run_link_protocol.py    # -> outputs/link_protocol.{png,json}, stdout report
    PYTHONPATH=. python run_node_budget.py      # corrected budget, proxy only (relabelled)
    PYTHONPATH=. python run_microdisk_mode.py   # mode solve; asymptotic check now 3.2e-03

Needs only numpy and matplotlib. `np.trapezoid` needs numpy >= 2.0.

## 1. Done in this checkpoint

1. `link_protocol.py`. The two-round BK conditional state is integrated
   numerically (2-D Gauss-Legendre) over the detection windows. It includes:
   - unequal lifetimes;
   - Markovian pure dephasing g_A, g_B;
   - quasi-static Gaussian detuning N(D0, sigma^2), with a round-to-round
     correlation rho = exp(-(T_sep/tau_c)^2) (Morioka's Gaussian form);
   - a window [t_start, t_stop] and an optional coincidence gate |t1 - t2| <= tau_g;
   - an event-by-event phase correction D_hat with timing-jitter factor
     exp(-D_hat^2 s_j^2).

   The baseline code's closed gated form is kept as `closed_form_gated`. The error
   branches, attempt time, and waiting-time memory model are in the same
   module.
2. `test_link_protocol.py`, all passing:
   - ideal F = 1;
   - G_B = 2 G_A gives C = 8/9 and F = 17/18;
   - identical dephasing gives C = [G/(G+2g)]^2;
   - large detuning gives F -> 1/2;
   - a tiny window gives F -> 1 and A -> 0;
   - numerical results equal the closed form (finite and unlimited windows);
   - rho = 1 matches the 1-D quasi-static integral and Monte Carlo over D;
   - rho = 0 matches the product form and Monte Carlo, and is worse than rho = 1;
   - a coincidence gate raises F and lowers acceptance monotonically;
   - a known-D correction restores the D = 0 value, with the jitter factor exact;
   - error branches, including zero collection giving zero success;
   - waiting time n_q ~ 3/p;
   - microdisk V_TW / V_SW = 2.00, with F_max recomputed from V_SW.
3. `run_link_protocol.py`: brackets, error budget, gate trade-off, levers,
   proxy comparison, and a four-panel figure.
4. The baseline code's accepted corrections applied to my copies:
   - `node_budget.py` and `microdisk_mode.py` copied from the baseline code's versions,
     which are my files plus the fixes;
   - `run_node_budget.py` patched: FT-grade tier removed, logical accounting
     removed, proxy relabelled, zero-success reported as not estimable with
     the rule-of-three bound, ten-pair memory marked superseded, and axis
     labels made explicitly "proxy".

   The rerun reproduces the baseline code: base p_usable **0.1635**, **900 / 7,000**
   disks for 100 / 1,000 nodes. The conservative case has 0 of 20,000 usable,
   so it is not estimable (p < 1.5e-4 at 95%).
5. `sources.md`:
   - items 32-36 added (Nagy 2019 and Morioka 2020, both **V1**; BK and
     Metz-Barrett, **not read**; the Lukin excess linewidth);
   - scope caveat on the 13.3% threshold;
   - new open items 11-14;
   - the unverifiable 270 nm / 60 nm SRIM figure withdrawn. **The baseline code's copy of
     `run_node_budget.py` still uses it**; do not reuse that section.

## 2. Model as implemented

Detections at t1 and t2 in rounds 1 and 2:

    P1 = G_A G_B exp(-G_A t1 - G_B t2),   P2 = G_A G_B exp(-G_B t1 - G_A t2)
    <c> = sqrt(P1 P2) exp(-(g_A+g_B)(t1+t2)) exp(-sigma^2 (t1^2 + t2^2 - 2 rho t1 t2)/2)
          cos((D0 - D_hat)(t1 - t2)) exp(-D_hat^2 s_j^2)
    C = int_W <c> / int_W (P1+P2)/2,     F_photonic = (1 + C)/2
    F = w (1 + C exp(-sigma_phi^2/2))/2 + (1 - w)/4,   w = prod_k (1 - eps_k)^2
    p = eta_A eta_B A / 2 / (1 - b)^2,   R = p / T_att
    T_att = t_init + 2 (t_exc + t_window) + t_pi + t_latency
    n_q = ceil(ln(1-q)/ln(1-p)),  T_mem >= n_q T_att / (-ln(1 - eps_mem))

Units: rates in s^-1; detunings and sigma in rad/s. Markovian FWHM is
(G + 2g)/2pi.

Error branches, each squared over two nodes or two rounds:
- initialisation;
- microwave pi pulse, plus echo-protected spin dephasing (2.4e-11, negligible);
- A1/A2 selectivity;
- two-photon emission;
- ISC-mediated false herald;
- background fraction b per round from SNR and dark counts.

**Each branch is replaced by a maximally mixed state (F = 1/4).** This
depolarising approximation is stated in the code; real branches give
specific wrong states.

## 3. Results (from `outputs/link_protocol_run.txt`)

Node pairs:
- **Lukin 2023 pair (M):** tau = 4.2 / 3.5 ns; excess linewidth over the
  lifetime limit 16.4 / 17.9 MHz (M).
- **Base-design pair (P):** Purcell factor 21.8 / 13.6, so tau = 5.07 / 6.39 ns
  and beta = 0.551 / 0.434.

Photonic fidelity, window 1 ns to 3 tau_long:

| excess-linewidth reading | Lukin pair | base pair |
|---|---|---|
| all Markovian (worst) | 0.715 | 0.664 |
| all slow, frozen over the attempt | 0.980 | 0.957 |
| slow, tau_c = 1 us (rho 0.995-0.996) | 0.980 | 0.956 |
| slow, tau_c = 0.1 us (rho 0.61-0.67) | 0.968 | 0.933 |

Lifetime mismatch costs <= 0.003 in every case.

Full conditional fidelity, base-design pair, one collected direction:

| error set | slow, frozen | all Markovian |
|---|---|---|
| optimistic | 0.920 | 0.643 |
| base | 0.814 | 0.581 |
| conservative | 0.658 | 0.490 |

The conservative Markovian case falls below the entanglement bound of 0.5.

Base success, rate and memory:
- p = 2.1e-4 per attempt.
- R = **2.6 Hz** with the measured 80 us initialisation (V1), 20.7 Hz with a
  speculative 10 us.
- 95th-percentile wait 1.14 s (14,207 attempts).
- Memory needed to hold one link while making the next at 1% error: **113 s**.
- Allowed nuclear-memory dephasing per attempt: <= 7.1e-7.

Error budget: fidelity gained by removing one term, base errors, slow reading:
- background SNR 28: +0.041
- initialisation 97%: +0.035
- excess linewidth: +0.025
- two-photon emission: +0.023
- pi pulse: +0.012
- ISC: +0.012
- selectivity: +0.006
- lifetime mismatch: +0.002
- phase noise: +0.002

Under the Markovian reading the excess linewidth alone costs +0.258.

Coincidence gate, slow reading: tau_g = 2 ns raises F_photonic to 0.998 and
F to 0.848, but cuts acceptance from 0.643 to 0.206 (0.84 Hz). The rest of
the budget caps F near 0.85.

Single-change levers, starting from base, slow reading, one direction, 80 us:

| change | effect on F | rate | memory requirement |
|---|---|---|---|
| initialisation 97% -> 99.5% | +0.030 | x1 | x1 |
| SNR 28 -> 100 | +0.029 | x0.95 (fewer false heralds) | x1 |
| lifetime-limited lines | +0.025 | x1 | x1 |
| initialisation time 80 -> 10 us (S) | 0 | x7.9 | /7.9 |
| fibre coupling 24% -> 50% (A) | 0 | x4.3 | /4.3 |
| collect both directions | 0 | x4.0 | /4.0 |
| both optics levers | 0 | 45.7 Hz | 6.5 s |
| all three rate levers | 0 | 359 Hz | 0.83 s, per-attempt eps <= 1.2e-5 |

The unknown Markovian-vs-slow split, which is not a change, shifts F by
**-0.233**.

Proxy comparison: the proxy's median 1.2 kHz rests on four choices.
- An assumed 0.3 MHz attempt rate. The measured 80 us initialisation allows
  12.5 kHz, i.e. 0.042x.
- A speculative 50% fibre coupling as the base value; measured is 24%.
- No directional factor.
- No window acceptance.

**The proxy rates (and its 10-pair memory) are superseded.**

## 4. Assumptions that a resource-estimate switch would import

These must be accepted, replaced or bracketed before `node_budget.py` is
rewired.

| quantity | value(s) | status |
|---|---|---|
| spin initialisation error, time | 3%, 80 us | M, V1 bulk (Nagy 2019); V2-in-cavity unknown |
| background SNR per round | 28 (base), 10 / 100 | M, V1 bulk setup (Morioka 2020); cavity case unknown |
| dark counts | 10 Hz per SNSPD, 2 detectors | A (negligible: 3.6e-7 per 18 ns window) |
| detector efficiency, jitter | 0.9, 50 ps | A |
| microwave pi-pulse error | 1% (0.2-2%) | A |
| A1/A2 selectivity error per round | 0.5% (0.1-2%) | A; trades against two-photon error through pulse length |
| two-photon emission per round | 2% (0.5-5%) | A; ~1 ns pulse vs 4-6 ns Purcell lifetime |
| ISC false herald per round | 1% (0.3-3%) | A; emission is ISC-limited (Nagy), branching not sourced |
| interferometer phase between rounds | 0.1 rad (0.05-0.2) | A |
| residual lock offset | 5 MHz static | A |
| laser-rejection window start | 1 ns | A |
| timing: pi, latency, excitation | 50 ns, 100 ns, 1 ns | A |
| **collection topology** | one of two bus directions (x0.5) **or** both / unidirectional (x1) | A; explicit switch; both values reported |
| fibre coupling | 24% (M, Lukin: "up to", incl. setup losses); 50% (A) | M/A |
| routing, filter | 0.8, 0.9 | A |
| electron T2 | Hahn 0.49-0.85 ms, DD 3.6 ms | M |
| nuclear memory robustness | none | missing evidence |

The 24% figure is waveguide to fibre. It does not include the split between
the cavity's two bus directions, so the topology switch multiplies it
separately.

## 5. Which experimental change most improves feasibility

- **Fidelity: a measurement, not a device change.** Determine how much of the
  17-18 MHz excess V2 linewidth in microdisks is homogeneous and how much is
  slow. The split moves F by 0.23, while every single engineering lever moves
  it by <= 0.03. The measurement is time-resolved two-photon interference
  from one Purcell-enhanced V2 at ns vs us photon delays, plus the
  spectral-diffusion correlation time. That is Morioka's V1 method, applied
  to V2 in a microdisk. If the excess is slow, the next fidelity terms are
  background, initialisation and two-photon emission, which are comparable
  in size.
- **Rate and memory: per-node collection efficiency.** It enters squared.
  Collecting both bus directions (or a unidirectional coupler) together with
  a better fibre coupler gives x17 in rate. Faster initialisation (S) gives
  x7.9.
- **Even with all three levers, an electron-only link store is two orders
  short** (0.83 s needed vs 3.6 ms DD). Holding links therefore requires a
  nuclear memory with per-attempt dephasing <= ~1e-5. This is a speculative
  requirement with no SiC data verified here.

## 6. Do not claim

- No fault tolerance, threshold crossing, or logical-qubit counts from
  either the proxy or this model: no distillation or network code is
  modelled.
- The quoted F is the raw conditional fidelity of one heralded pair.
- V1 measurements (Nagy, Morioka) are not V2 measurements.
- The slow reading of the excess linewidth is plausible but unmeasured for
  V2 in thin films.

## 7. Ranked next steps

1. Check the BK equations against Barrett & Kok 2005 and Metz & Barrett 2008
   (full text), and against the Bernien 2013 SI.
2. Rewire `node_budget.link_metrics` to `link_protocol`, per node pair
   (lifetime and excess from the node Monte Carlo), after deciding the
   section 4 assumptions. Report both topologies and both linewidth readings.
3. Find primary V2 data for spin-initialisation fidelity and time, and for
   ISC branching.
4. Find nuclear-memory robustness data (Kalb 2018 for NV as a template; SiC
   ²⁹Si/¹³C if any).
5. Write `NODE_BUDGET.md` (mine) and save `PROCESS_FLOW.md`. Update
   `SUMMARY.md` and `THESIS_PLAN.md`: remove FT and logical inferences,
   correct the "1/e cap" and "monolithic ruled out" wording, and replace the
   proxy rate with the protocol range.
