# Sources and calibration provenance

This file documents which numbers in the model are anchored to a real,
findable published source, versus which are order-of-magnitude, literature-
informed estimates chosen to reproduce correct qualitative behavior. Always
re-verify any of these against the primary source before citing them in a
formal application document — the model as built here cannot
guarantee live database access or perfect transcription accuracy.

## Real, directly-cited data points

1. **Projected range calibration (100 keV Al → Rp ≈ 120 nm in 4H-SiC)**
   Linnarsson, M.; Vines, L.; Hallén, A. "Al Implantation in SiC: Where Will
   the Ions Come to Rest?" *Solid State Phenomena*, 2023, 343, 57-64.
   DOI: 10.4028/p-nxe4cz
   Also: University of Oslo repository record,
   https://duo.uio.no/handle/10852/109909
   Used directly in `implantation.py` to set the `A` constant in the
   projected-range power law. This paper also reports that channeling can
   extend penetration up to ~45x the random projected range along certain
   crystal directions — noted as an explicit limitation in the code, not
   modeled.

2. **General ion-implantation damage picture in SiC (Se/Sn dependence,
   amorphization, thermal-spike annealing during implantation)**
   ScienceDirect entries on "Computer simulation of ion implantation into
   crystalline targets" and related SiC irradiation-damage literature
   (search results, September 2026) — used qualitatively to justify that
   damage accumulation and in-situ annealing depend on stopping-power ratios
   and thermal spikes; not used for a specific numeric constant.

3. **Ionization-induced annealing of pre-existing defects in SiC**
   Weber, W. J. et al., published work summarized in PMC article
   https://pmc.ncbi.nlm.nih.gov/articles/PMC4557342/ (see also
   ResearchGate record, "Ionization-induced annealing of pre-existing defects
   in silicon carbide"). Used qualitatively: recovery differs between Si and
   C sublattices and depends on direction/defect type — supports the
   modeling choice of a multi-stage (not single-exponential) recovery
   picture, though the two-stage model here is a simplification of this
   more detailed picture.

4. **Ion implantation effects in silicon carbide — annealing temperature
   thresholds** ScienceDirect record on "Ion implantation effects in silicon
   carbide" (search results) reporting that: implantation at ≈500°C or above
   avoids full amorphization up to 17 dpa; recovery of sub-amorphous damage
   is "fairly complete by 1000°C"; full epitaxial regrowth after
   amorphization requires much higher temperatures (~1500°C) and occurs
   abruptly. Used to sanity-check the qualitative shape of the two-stage
   recovery model (stage 1 substantially complete well below 1000°C; stage 2
   requiring much higher temperatures) — see `annealing.py` calibration
   notes.

5. **Real-world SiC dopant activation annealing recipes (context, not a
   direct numeric fit)** Multiple sources found in the September 2026 search
   session describe real Al-implant post-implantation annealing at 1700°C
   for 30 minutes as a standard high-temperature activation anneal condition
   for 4H-SiC (e.g. the ETH Zürich research-collection PDF on Al implantation
   defect studies, and the JOSDC-style device literature on Al implantation
   and post-annealing effects in n-type 4H-SiC). This supports using
   1500-1700°C as the realistic "high-temperature anneal" regime explored in
   `run_optimization.py`'s candidate conditions and optimization map, rather
   than an arbitrary temperature range.

6. **Suspended 4H-SiC membrane platform for defect-qubit integration**
   A. H. Xie, A. M. Day, J. R. Dietz, C. Jin, C. Zhang, E. Mann, Z. Xu,
   M. Loncar, E. L. Hu. "A Suspended 4H-Silicon Carbide Membrane Platform for
   Defect Integration into Quantum Devices." *Nano Letters* **25**(43),
   15637-15642 (2025). DOI: 10.1021/acs.nanolett.5c04169
   Preprint: arXiv:2508.10814

   **CORRECTION — read before citing.** An earlier version of this file
   attributed a specific sentence to this paper ("often compromise device
   performance and yield due to material damage from high-energy ion
   implantation... or reduced emitter spin coherence resulting from a highly
   doped material stack") and recommended using it as the headline motivating
   citation. The paper is real, the bibliographic details above are verified
   against CrossRef, and it is genuinely on-topic — but **that quotation could
   not be verified.** It does not appear in the abstract of either the journal
   version or the arXiv preprint, both of which describe a fabrication route
   for suspended thin films, photonic crystal cavities and acoustic cavities.
   The sentence may well be in the introduction, but the journal version is
   paywalled and the preprint full text was not retrievable, so it remains
   unchecked. Do not put that quotation in an application document until you
   have read it in the paper yourself.

   In any case it is no longer the best citation for this point. For the
   specific claim that implantation damage degrades SiC qubit coherence,
   **source #7 below is far stronger**: it measures that relationship directly
   rather than asserting it in passing. Cite #6 for the platform and
   fabrication motivation, and #7 for the damage→coherence link.

7. **Spin coherence versus irradiation dose, and versus anneal temperature,
   for V_Si in 4H-SiC — THE COHERENCE CALIBRATION ANCHOR**
   C. Kasper, D. Klenkert, Z. Shang, D. Simin, A. Gottscholl, A. Sperlich,
   H. Kraus, C. Schneider, S. Zhou, M. Trupke, W. Kada, T. Ohshima,
   V. Dyakonov, G. V. Astakhov. "Influence of Irradiation on Defect Spin
   Coherence in Silicon Carbide." *Physical Review Applied* **13**, 044054
   (2020). DOI: 10.1103/PhysRevApplied.13.044054
   Open access preprint: arXiv:1908.06829
   This is the paper the earlier versions of this file said was needed and
   had not been found. It supplies four things used directly:
     - T1 = 300 µs, and the result that T1 is essentially INDEPENDENT of
       irradiation up to an emitter density of ~7e15 cm⁻³, being set by
       intrinsic two-phonon Raman relaxation. This is why the model no longer
       puts the damage penalty on T1.
     - T2 pristine limit of 48 µs, and the functional form (their Eq. 1)
       1/T2 = 1/T2_pristine + κ·N_defect.
     - Their fitted κ values: 0.8e-11 s⁻¹cm³ for electron irradiation,
       3.8e-11 and 25.2e-11 s⁻¹cm³ for neutron irradiation.
     - Two proton-irradiation points (2e11 cm⁻² → N_V = 3e13 cm⁻³,
       T2 = 22 ± 5 µs), from which `calibrate_coherence.py` fits
       κ_ion = 9.06e-11 s⁻¹cm³. The two central values give 9.9e-11 and
       8.2e-11, agreeing to 19%, but within its error bar the 42 ± 20 µs point
       allows κ from about −1.6e-10 to 8.2e-10 and so carries little
       information. κ rests mainly on the 22 ± 5 µs point (roughly −35% to +55%). The
       1e14 cm⁻² point comes from a different study cited by Kasper et al.
       (their ref. [50]), and both points are protons, not Al.
     - Measurement conditions: room temperature, 15 mT. Room-temperature T2
       of V_Si varies several-fold with field (Carter et al. 2015), so the
       pristine T2 and κ belong to that field.
   The same paper is also the source for the V_Si thermal ceiling in
   `annealing.py`: their annealing study is limited to 500 °C, and they note
   that V_Si can be eliminated at higher temperatures without measuring where.
   500 °C is therefore a lower bound on the ceiling, not a destruction
   temperature; V2 survives 600 °C / 30 min (Babin 2022, item below).

8. **Emitter-yield scaling — the second fit from source #7**
   The same Kasper et al. paper supplies the dose→emitter-density side of the
   optimization, fitted in `emitter_yield.py`:
     - Proton series: 2e11 cm⁻² → N_V = 3e13 cm⁻³, and 1e14 cm⁻² → 3e14 cm⁻³.
       A 500× fluence increase buying only 10× the emitters gives a power-law
       exponent a = 0.37 for emitter density versus damage.
     - Their Fig. 6d: annealing over 100-500 °C raises emitter density by
       roughly 4× (figure-read, so low confidence on the factor).
   **Caveat on `a`:** both emitter densities are quoted to one significant
   figure, so the exponent is poorly determined — plausibly 0.30 to 0.45. It is
   nonetheless the most important single parameter in the model now, because
   the design rule T2*/T2_pristine = 1 − a·β depends on it and on nothing else.
   Refitting `a` against a proper dose series is the highest-value measurement
   available for this project.

9. **Supporting Information for source #6** (`nl5c04169_si_001.pdf`, 6 pages)
   Obtained and read. Useful for two things, and honestly not for a third:
     - **Confirms the target defect is V_Si.** Their phononic resonator targets
       a bandgap near 380 MHz to couple to acoustic transitions in the V_Si⁻
       ground state at low field. The platform is built around exactly the
       defect this model is calibrated for.
     - **Gives the device flow's thermal ceiling:** ZEP520a resist buckled at a
       180 °C bake and the working recipe uses 115 °C, so patterned devices
       cannot survive an anneal. This is what forces the anneal-before-
       patterning ordering discussed in `OPTIMIZATION.md` §8.
     - **Contains no implantation, annealing, or coherence parameters.** It is a
       lithography and cavity-design document (resist pre-treatments, O₂ plasma
       powers, Tidy3D/COMSOL design, room-temperature PL and cavity-reflection
       setups). Nothing in it enters the physics model, and it does **not**
       resolve the unverified quotation in #6 — that sentence, if it exists, is
       in the main text, which remains paywalled.
   Also surfaced a lead worth following: Dietz, Jiang, Day, Bhave, Hu,
   "Spin-acoustic control of silicon vacancies in 4H silicon carbide",
   *Nature Electronics* **6**, 739-745 (2023) — same group, same defect, and
   likely to carry V_Si coherence data.

10. **Divacancy formation anneal — the divacancy thermal window**
   A. L. Falk, B. B. Buckley, G. Calusine, W. F. Koehl, V. V. Dobrovitski,
   A. Politi, C. A. Zorman, P. X.-L. Feng, D. D. Awschalom. "Polytype control
   of spin qubits in silicon carbide." *Nature Communications* **4**, 1819
   (2013). DOI: 10.1038/ncomms2854
   They create divacancies by carbon-ion implantation followed by annealing
   "at 900 C for 30 min in Ar, a process designed to allow vacancies to diffuse
   and aggregate into pairs and vacancy complexes", and use 750 C / 30 min in Ar
   for their other samples.
   **This corrected a mislabelling in an earlier version of this project.** The
   900 C figure had been recorded as a divacancy *ceiling*; it is a *formation*
   temperature. That makes 900 C a demonstrated-survivable temperature and
   therefore a conservative LOWER BOUND on the ceiling, which remains unsourced.
   Used in `annealing.py` for both `DEFECT_ANNEAL_FLOOR_C["divacancy"]` (750 C,
   sourced) and the lower-bound ceiling.
   Consequence worth noting: the divacancy formation floor lies above the V_Si
   ceiling, so the two defects cannot coexist through one process flow.

11. **Electron-irradiation creation route — from source #7**
   Fitted in `creation_routes.py` from the electron series of the same Kasper
   paper, all values read directly from it:
     - kappa_electron = 0.8e-11 s^-1 cm^3 with T2_pristine = 48 us (their fit;
       a second wafer fitted the same kappa with T2_pristine = 100 us).
     - kappa_neutron = 3.8e-11 and 25.2e-11 s^-1 cm^3 (their fits).
     - Electron emitter yield: Phi_e = 1e17 cm^-2 -> N_V = 3.9e14 cm^-3, and a
       reported maximum N_V = 1e16 cm^-3 at Phi_e = 4e18 cm^-2, giving a yield
       exponent of 0.879 - near-linear, versus 0.37 for the saturating ion case.
     - Their neutron series peaks at N_V = 2e16 cm^-3 (Phi_n = 6.7e17 cm^-2) and
       "dramatically drops down for the higher neutron fluence": emitters are
       destroyed at heavy damage, so both yield models here are invalid above
       roughly that density.
   The headline number, electron irradiation being 11.3x less damaging per
   created emitter than ion implantation, divides a measured electron
   coefficient by the ion coefficient fitted in this project from proton
   data, so it inherits that fit's uncertainty (roughly −35% to +55%).
   The paper also explicitly licenses the ion extension used in this project:
   "Eq. 1 can still be used for ion irradiation though the parameter kappa
   should depend on the ion type and energy as well as on the depth from the
   irradiated surface."

12. **Checked and found NOT usable**
   J. R. Dietz, B. Jiang, A. M. Day, S. A. Bhave, E. L. Hu. "Spin-acoustic
   control of silicon vacancies in 4H silicon carbide." *Nature Electronics*
   **6**, 739-745 (2023). DOI: 10.1038/s41928-023-01029-4
   Fetched and searched as a candidate second anchor for the coherence link
   (same group and same defect as source #6's platform). It studies naturally
   occurring V_Si under acoustic driving and contains no dose series and no
   coherence-versus-irradiation data. Recorded here so the next reader does not
   repeat the search. The coherence calibration therefore still rests on a
   single paper, which remains a real single-source dependency.

13. **CMOS thermal budgets — UNVERIFIED, and deliberately non-load-bearing**
   Used in `cmos_budget.py`. The ceilings are standard semiconductor-process
   engineering values taken from my own general knowledge, NOT transcribed from
   a primary source:
     - back end of line (Cu/low-k interconnect): 400-450 C, midpoint 425 C
     - sequential / monolithic 3D top-tier processing: 500 C
     - front-end rapid thermal anneal: ~1000 C for tens of seconds
     - front-end spike anneal: ~1050 C for of order a second
   The papers where the sequential-3D constraint is established:
     P. Batude et al., "3DVLSI with CoolCube process: An alternative path to
     scaling", Symp. VLSI Technology (2015). DOI: 10.1109/vlsit.2015.7223698
     M. Vinet et al., "Monolithic 3D integration: A powerful alternative to
     classical 2D scaling", IEEE S3S (2014). DOI: 10.1109/s3s.2014.7028194
     "Thermal effects in 3D sequential technology", IEDM (2017).
     DOI: 10.1109/iedm.2017.8268348
   All three DOIs resolve and were confirmed real via CrossRef. All three are
   IEEE conference papers and all three are paywalled, so the specific figures
   above could NOT be checked against them. Verify before quoting in an
   application document, exactly as for the unverified quotation in item 6.
   **Why this is acceptable here:** the SiC damage-repair anneal needs
   ~1600 C, which is 550 C above the most permissive ceiling above (1050 C)
   and 1100 C above the 500 C sequential-3D budget. Every
   verdict in `cmos_budget.py` is unchanged by any plausible revision of these
   numbers (425 vs 450, 1000 vs 1100). The one finding that does depend on a
   specific value - that V_Si's 500 C ceiling coincides with the sequential-3D
   budget - is flagged as a coincidence of two approximate numbers rather than
   a precise result.

14. **Femtosecond laser writing of single V_Si in bulk 4H-SiC**
   Y.-C. Chen, P. S. Salter, M. Niethammer, M. Widmann, F. Kaiser, R. Nagy,
   N. Morioka, C. Babin, J. Erlekampf, P. Berwian, M. J. Booth, J. Wrachtrup.
   "Laser writing of scalable single color centers in silicon carbide."
   *Nano Letters* **19**, 2377-2383 (2019). DOI: 10.1021/acs.nanolett.8b05070
   Read in full (Oxford ORA accepted manuscript). Used in `laser_writing.py`:
   790 nm / 250 fs single pulses at 20 um depth; Poisson mean 0.88 +/- 0.08 at
   10.7 nJ; 6 of 20 sites (30%) an optically stable single V_Si; mean count
   ~ E^(15.5 +/- 1.2); mean lateral displacement 80 +/- 9 nm (Rayleigh fit);
   axial creation FWHM 364 nm is their MODEL estimate, not a measurement.
   Directly states the yield "is found to be limited by Poissonian statistics"
   and that feedback is hard "without introducing significant additional
   lattice damage". Sites above 10.7 nJ photobleached or blinked, attributed to
   other laser-generated defects nearby.

15. **Diamond benchmark: laser writing with feedback**
   Y.-C. Chen et al. "Laser writing of individual nitrogen-vacancy defects in
   diamond with near-unity yield." *Optica* **6**, 662 (2019).
   DOI: 10.1364/optica.6.000662. Read in full (arXiv:1807.04028).
   24 of 25 sites single NV (96%); ~50 nm lateral accuracy; Hahn-echo T2 up to
   170 us. Works because NV formation has a separate, monitorable vacancy
   DIFFUSION step. Used only as a benchmark - it is not a SiC result.

16. **UV nanosecond laser writing into photonic crystal cavities**
   A. M. Day, J. R. Dietz, M. Sutula, M. Yeh, E. L. Hu. "Laser writing of spin
   defects in nanophotonic cavities." *Nature Materials* **22**, 696-702
   (2023). DOI: 10.1038/s41563-023-01544-x
   Journal version paywalled; read as preprint arXiv:2210.00177v2, whose title
   was "*Deterministic* Laser Writing of Spin Defects in Nanophotonic Cavities"
   - the published title dropped "Deterministic". Used: 337.1 nm, ~4 ns, 0.6 NA;
   0.4-0.9 uJ single-pulse window; cavities 200 nm thick, Q 2000-5500; V_Si
   emission within "a diffraction limited spot"; Table I lifetimes (single vs
   2-3 pulses) as the measure of collateral damage. Caveats: single-photon
   statistics were "inhibited by the presence of surface defects", so
   single-emitter claims are indirect; the quoted mode volume "~100 nm^3" is
   evidently a unit error and is NOT used anywhere.

17. **Coherent laser-written V2 centres**
   L. J. Feije, G. M. Timmer, Y. Hu, R. Karababa, G. L. van de Stolpe,
   T. Martens, S. J. H. Loenen, T. B. A. Durant, A. Das, A. M. Day, E. L. Hu,
   T. H. Taminiau. "Laser-induced creation of coherent V2 centers in bulk-grown
   silicon carbide." *Nano Letters* **26**, 9143-9150 (2026).
   DOI: 10.1021/acs.nanolett.6c01807. Read in full (PMC).
   337 nm, 3 ns, 0.7 NA into 1.2 um nanopillars; one bright V2 in ~23% of
   pillars at 0.18 uJ and ~33% at 0.24 uJ (vs ~6% unexposed); amorphization
   threshold 0.28 uJ; Hahn-echo T2 = 0.49(2) ms, T2(DD) = 3.6(3) ms,
   "consistent with dephasing by the nuclear-spin bath"; linewidths and
   spectral diffusion comparable to natural V2. Summarizes laser-writing
   spatial precision as "typically on the order of 100-200 nm".
   **This closes the question of whether laser writing damages coherence**:
   in this study it does not measurably.

18. **Single V_Si cryogenic coherence**
   R. Nagy et al. "High-fidelity spin and optical control of single
   silicon-vacancy centres in silicon carbide." *Nature Communications* **10**,
   1954 (2019). DOI: 10.1038/s41467-019-09873-9. Read in full.
   Hahn-echo T2 = 0.85 +/- 0.12 ms; 5.5 ns excited-state lifetime; coupling to
   single nuclear spins with ~1 kHz resolution.

19. **V2 optical constants and waveguide integration**
   C. Babin et al. "Fabrication and nanophotonic waveguide integration of
   silicon carbide colour centres with preserved spin-optical coherence."
   *Nature Materials* **21**, 67 (2022). DOI: 10.1038/s41563-021-01148-3.
   Read in full (arXiv:2109.04737). V2 ZPL 917 nm, Debye-Waller factor 8-9%,
   bulk Hahn-echo T2 = 0.84 +/- 0.03 ms, near-lifetime-limited linewidths,
   unchanged in triangular waveguides. **Dipole discrepancy - RESOLVED
   (27 Sep 2026):** it models waveguide coupling with a "horizontally polarised
   dipole", whereas items 14 and 16 describe the V2 dipole as along the c-axis.
   Both are right: Babin's waveguides were made on a-plane 4H-SiC ("a 28 um
   thick 4H-28Si12C ... layer ... grown by CVD on an a-plane n-type 4H-SiC
   wafer", chosen so "the V2 centre dipole is parallel to the top surface"),
   where the c-axis lies in the surface. In c-cut material the same dipole is
   vertical and couples to TM modes (item 24). Consequence recorded in
   `qubit_performance.py` section C: the nanobeam model's optimal-orientation
   assumption corresponds to an a-plane (or TM-mode) cavity.

20. **Assumptions in `qubit_performance.py` (not sourced)**
   Nanobeam effective index 2.2 (sets the 208 nm standing-wave period; swept
   2.0-2.5), beam width 1.6a, Gaussian mode envelope of 3 periods, slab
   evanescent length 61 nm, and the maximum Purcell factor (reported for 20 and
   200). Replace with a real cavity design before quoting absolute couplings;
   the *ratios* reported (coupling relative to a perfectly placed emitter) are
   insensitive to all but the period, whose effect is shown explicitly.

21. **Masked He+ implantation - the measured lithographic reference point**
   From source #19 (Babin et al. 2022), read in full. Used in
   `lithographic_placement.py`: 200 nm PMMA mask with 100 nm diameter holes by
   electron-beam lithography; He+ at 6 keV, 1e11 cm^-2; anneal 600 C / 30 min
   in Ar; Poisson mean 0.67 +/- 0.06 V2 per spot; conversion 8.5 +/- 0.8% per
   ion; lateral spread 54 nm (one standard deviation), "mainly determined by
   the implantation mask hole size"; V2 depth 30-40 nm from their Synopsys
   Sentaurus Monte Carlo (a simulation, not a measurement).
   Two consequences for this project:
     - **V_Si thermal ceiling is conservative.** V2 survives 600 C / 30 min, so
       the 500 C value from Kasper et al. is a lower bound, not a destruction
       temperature. The window-non-overlap conclusion is unaffected (repair
       still needs ~1500 C).
     - **Stopping-model failure at low energy.** `stopping.py` gives
       Rp(6 keV He) = 72 nm, so a damage peak near 57 nm, against Babin's
       30-40 nm. It reproduces the 100 keV Al anchor and the 1.7 MeV proton
       range but overestimates low-energy light-ion depth ~1.5-2x. Treat it as
       unvalidated below ~20 keV for H/He.

22. **Semiconductor-fab capability figures (web sources, not papers)**
   - Node names are commercial labels, not dimensions; a "7 nm" process has
     ~60 nm gate pitch and ~40 nm metal pitch (Wikipedia, "7 nm process" and
     "2 nm process", citing IRDS).
   - EUV overlay: ASML NXE:3400B dedicated-chuck 1.4 nm and matched-machine
     2 nm; NXE:3400C 1.5 nm; NXE:3800E < 1.1 nm (asml.com product pages;
     SemiWiki report). Contact holes to 17 nm half-pitch (NXE platform
     overview, ResearchGate record).
   - SiC device production on 150 mm, transitioning to 200 mm; SiC and GaN
     power devices use mature nodes, while EUV-class lines are 300 mm silicon
     (SemiEngineering, "Demand Picks Up For 200mm"; Wevolver).
   - **Mature-node tools (added 27 Sep 2026, used in `scaling.py`).** i-line:
     ASML TWINSCAN XT:400L, 0.65 NA 365 nm lens, production resolution 350 nm
     (standard), 280 nm (annular illumination), 220 nm (annular + high-
     resolution option); overlay <= 20 nm with TOP-2 (improved from 35 nm);
     XT:400M reaches 20 nm across the full wafer (asml.com XT:400L and
     XT:400M product pages). KrF: ASML TWINSCAN XT:860M, volume production
     below 110 nm resolution, overlay <= 12 nm single-machine and <= 14 nm
     matched-machine (asml.com XT:860M page). ASML's first TWINSCAN KrF system
     targeted the 130 nm node (asml.com, "TWINSCAN: 20 years").
     CORRECTION: an earlier session note gave KrF overlay as 7.5/6 nm; that
     figure belongs to a different model and is not used.
     Overlay is read as a |mean|+3 sigma specification (industry convention,
     not verified here); it is a minor term either way.
   Used only to frame what fab lithography could contribute. The EUV 1.5 nm
   overlay is not load-bearing (placement is dominated by straggle and aperture
   size). The mature-node RESOLUTIONS are load-bearing for one claim only:
   which photonic structures a SiC fab can print (nanobeam no; microdisk yes).

23. **Lead not yet resolved:** "High-Yield Deterministic Focused Ion Beam
   Implantation of Quantum Defects Enabled by In Situ Photoluminescence
   Feedback", Advanced Science 10, 2300190 (2023) - cited in the reference
   list of source #17. DOI not yet looked up. Relevant because ion-by-ion
   delivery with PL feedback is the route that beats the Poisson ceiling in
   `run_litho_analysis.py`.

24. **V_Si in SiC-on-insulator microdisks - the measured whispering-gallery
    reference** (used in `qubit_performance.py` section C)
   D. M. Lukin et al. "Two-Emitter Multimode Cavity Quantum Electrodynamics in
   Thin-Film Silicon Carbide Photonics." *Phys. Rev. X* **13**, 011005 (2023).
   DOI: 10.1103/PhysRevX.13.011005. Read in full (open access).
   Loaded Q = 1.3e5; simulated TM00 mode volume 128 (lambda/n)^3; theoretical
   maximum Purcell factor 77 (reproduced here: (3/4pi^2) Q/V = 77.2); measured
   Purcell factors 30 and 39 from lifetimes of 4.2 and 3.5 ns against 11.3 ns
   in bulk; single-emitter cooperativity up to 0.8; off-resonant linewidths
   37.8 and 38.6 MHz; SiC film thinned to 450-620 nm. The TM modes "optimally
   align with the dipole moment of the VSi in a c-cut wafer". The authors
   attribute their result partly to "the less stringent emitter positioning
   requirements of the microdisks" - the qualitative claim that
   `run_scaling_analysis.py` quantifies. The emitters were NOT deliberately
   placed. NOT given in the text read: disk radius and radial mode profile, so
   the radial half-width (250 nm, swept 150-350 nm) is an assumption.
   Related, closed access, not read: Lukin et al., "4H-silicon-carbide-on-
   insulator for integrated quantum and nonlinear photonics", *Nat. Photon.*
   (2020), DOI 10.1038/s41566-019-0556-6 - the platform paper; would supply
   ring/disk dimensions and intrinsic Q.

25. **V2 Stark tuning** (used in `scaling.py`)
   - Linear Stark coefficient for fields parallel to c: 3.7 GHz/(MV/m), as
     quoted by T. Steidl et al., "Single V2 defect in 4H silicon carbide
     Schottky diode at low temperature", arXiv:2410.09021 (2024), from earlier
     work. SECONDARY citation - check against the primary paper before quoting
     in the thesis. Steidl also reports line narrowing to ~40 MHz under
     reverse bias.
   - Fields up to 0.5 MV/cm (50 MV/m) applied to SiC colour centres with
     transparent epitaxial graphene electrodes; ensemble Stark shifts of 1 meV
     (V1, axial field) and 3 meV splitting (V1', basal field): M. Ruehl et al.,
     "Stark Tuning of the Silicon Vacancy in Silicon Carbide", *Nano Lett.*
     (2020), DOI 10.1021/acs.nanolett.9b04419 (abstract only).
   - 55 GHz Stark shift of the V1' line in Schottky diodes: npj Quantum
     Information 5, 111 (2019), DOI 10.1038/s41534-019-0227-y (abstract only).
   The 99%-coverage field of 6.5 MV/m in `run_scaling_analysis.py` is a linear
   extrapolation of the 3.7 GHz/(MV/m) coefficient; no single V2 has been
   shown tuned over +/-24 GHz in the sources read.

26. **V2 inhomogeneous distribution** (used in `scaling.py`)
   From source #16 (Feije et al. 2026): "A Gaussian fit yields an fwhm of the
   inhomogeneous distribution of 22(1) GHz" for V2 in nanopillars; the
   laser-induced V2 follow the same distribution as the natural ones.

27. **Primary Stark source, verified 28 Sep 2026** (supersedes the secondary
    3.7 GHz/(MV/m) in item 25)
   D. M. Lukin et al., "Spectrally reconfigurable quantum emitters enabled by
   optimized fast modulation", *npj Quantum Information* **6**, 80 (2020),
   DOI 10.1038/s41534-020-00310-0. Read in full. Static Stark shift
   **3.65 +/- 0.09 GHz/(MV/m)** with the field along c (gold electrodes on an
   a-cut surface), dipole 0.72 +/- 0.02 D, "in disagreement with the
   theoretical prediction of 0.2 Debye"; an ensemble study estimated 0.18 D.
   The local field comes from electrostatic simulation plus the Lorentz
   local-field approximation, "assuming the defect position is accurate within
   1 um^3". The static tuning (200 GHz range) is shown for the **h-VSi (V1)**,
   not V2; no increase in charge conversion under bias. Consequence: for V2
   with fields along c, the coefficient is bracketed 0.9-3.65 GHz/(MV/m), not
   known. Steidl et al. (item 25) attribute 3.7 GHz/(MV/m) to V2; the primary
   paper's static number is for V1.
   Steidl et al. 2024 (arXiv:2410.09021, read in full) measure V2 with the
   field **perpendicular** to c: purely quadratic, **0.047 +/- 0.006
   GHz/(MV/m)^2** (bias sweep -150 V to +30 V), reverse-bias line narrowing
   170 -> 40 MHz (best: Fourier limit ~14 MHz), almost no hysteresis, DD
   coherence unchanged between 0 V and -30 V, and discrete jumps from a nearby
   switching charge trap.

28. **Microdisk device details from Lukin et al. 2023 (arXiv:2202.04845, read in full)**
   20 um epilayer, N = 2e13 cm^-3, on an n-type (0001) 4H-SiC substrate;
   **2 MeV electron irradiation, 1e13 cm^-2**, to create V_Si; bonded to Si
   with flowable oxide (FOx-16) and annealed 550 C / 2 h ("to strengthen the
   bond and activate VSi defects"); e-beam lithography (JEOL 6300-FS, ZEP520A),
   Ti/Al/Ti hard mask, SF6 RIE; **undercut with HF + XeF2 to suspend the disk**;
   waveguide wraps the disk (pulley); strongly undercoupled (no transmission
   dip), so Q_int ~ Q_loaded = 1.3e5; waveguide-to-fiber efficiency up to 24%
   including setup losses; 4.3 K; resonances tuned by argon gas condensation;
   one of two emitters selectively ionized by strong resonant excitation;
   on-resonance lifetimes 4.2 / 3.5 ns (bulk 11.3 ns), single-scan linewidths
   54.3 / 63.4 MHz on resonance. Disk diameter NOT stated: measured here from
   the Fig. 1(a) SEM scale bar as 24.9 +/- 0.3 um (R = 12.4 um).

29. **He ranges in SiC**
   - 14 keV He in **3C**-SiC: "14 keV which corresponds to 95 nm projected
     range" (arXiv:2405.02035). **Verified 28 Sep 2026 against the full text.**
     A simulation quoted by the authors, for 3C-SiC, not a measurement.
   - A 50 keV SRIM figure (Rp 270 nm, dRp 60 nm) attributed earlier to a
     J. Nucl. Mater. 2007 article is **UNVERIFIED**: its source text is not
     retrievable from stored evidence. It is withdrawn and no longer used.
   Use: only to state that mid-film V2 in a 450-620 nm disk (225-310 nm deep)
   needs He well above 14 keV, i.e. well beyond Babin's 6 keV. The actual
   energy and straggle need a SRIM run (open item 9). `stopping.py` gives
   678 nm at 50 keV and 187 nm at 14 keV; against the verified 95 nm at
   14 keV it is ~2x too deep, confirming it is unusable for He here.

30. **V2 spectral stability vs membrane thickness**
   J. Heiler et al., "Spectral stability of V2 centres in sub-micron 4H-SiC
   membranes", *npj Quantum Materials* **9**, 34 (2024), DOI
   10.1038/s41535-024-00644-4. Read in full. Close-to-lifetime-limited lines
   with almost no spectral wandering down to ~0.7 um; slow wandering below;
   116-187 MHz at 0.25 um; <100 MHz at 0.65 um, "comparable with" waveguides
   and ~500 nm disks; lifetime limits 26 MHz (A1) and 14 MHz (A2).

31. **Distributed fault-tolerance threshold**
   N. H. Nickerson, J. F. Fitzsimons, S. C. Benjamin, "Freely Scalable Quantum
   Technologies Using Cells of 5-to-50 Qubits with Very Lossy and Noisy
   Photonic Links", *Phys. Rev. X* **4**, 041041 (2014), DOI
   10.1103/PhysRevX.4.041041 (abstract read). Surface-code protocol with a
   **network noise threshold of 13.3%**; 2 MHz attempts with 98% photon loss
   give kHz clock speeds; simulations used local gates "of a fidelity already
   achieved in ion trap devices".
   **Scope (30 Sep 2026):** the 13.3% threshold belongs to that protocol and
   noise model only. It is NOT used to label nodes. The earlier "FT-grade"
   tier and logical-qubit counts were withdrawn; `node_budget.png` now shows
   0.867 only as an illustrative proxy reference.

32. **Spin-selective optical cycling and initialisation - measured on V1, not V2**
   R. Nagy et al., *Nat. Commun.* **10**, 1954 (2019), DOI
   10.1038/s41467-019-09873-9. Read in full.
   - Assigns A1/A2 as spin-conserving transitions, near transform-limited at
     low excitation power.
   - Spin initialisation fidelity up to 97% after ~80 us of optical pumping.
   - 1 us A2 readout pulse; photon emission rate limited by intersystem
     crossing (ISC) to a metastable manifold.
   Use in `link_protocol.py`: eps_init = 0.03 and t_init = 80 us, tagged
   M(V1). That these carry over to V2 in a Purcell-enhanced microdisk is an
   assumption.

33. **Two-photon interference and spectral-diffusion timescale - V1, bulk**
   N. Morioka et al., arXiv:2001.02455 (published in *Nat. Commun.* 2020; the
   DOI tried earlier was wrong, so cite by arXiv until confirmed). Read in full.
   - V1, ~6 ns lifetime.
   - HOM model with a Gaussian spectral-diffusion correlation
     gamma(dt) = Gamma0' [1 - exp(-(dt/tau_c)^2)] + 2 gamma'.
   - Spectral diffusion attributed to laser-induced ionisation on
     microsecond timescales (tau_c >> ns photon separation).
   - Gated raw visibility 0.85 +/- 0.04 (t_start 3.5 ns, 4 ns window, 5 K).
   - Signal-to-noise 28 caps the visibility at ~0.87.
   - Metastable lifetime ~100 ns; 56 ps pulses make two-photon emission
     negligible.
   Use: the SNR = 28 background anchor, M(V1, bulk setup); the Gaussian
   round-to-round correlation form; qualitative support for a "slow"
   interpretation of the excess linewidth. V1 differs from V2 and bulk from
   thin film, so the split for V2 microdisks remains unmeasured (open item 11).

34. **Barrett-Kok protocol**
   S. D. Barrett and P. Kok, *Phys. Rev. A* **71**, 060310(R) (2005).
   **Not read in full by me** (abstract checked by the baseline code). The protocol
   structure used in `link_protocol.py` (two rounds, spin flip, one click per
   round, success eta_A eta_B / 2) is standard. The conditional-state
   equations were derived independently and validated by
   `test_link_protocol.py`, not transcribed. Read the paper before citing
   specific equations.

35. **Frequency mismatch and detector time resolution**
   J. Metz and S. D. Barrett, *Phys. Rev. A* **77**, 042323 (2008).
   **Not read; title and scope to be verified.** Cited as the reference for a
   time-resolved treatment of mismatched photons in BK-type schemes.

36. **Excess linewidth in the Lukin 2023 microdisks** (item 28, same paper)
   On-resonance linewidths are 54.3 / 63.4 MHz vs lifetime limits 37.9 / 45.5 MHz
   (4.2 / 3.5 ns), i.e. 16.4 / 17.9 MHz excess. The paper describes this as
   17 (18) MHz of spectral diffusion beyond the transform limit. Scanned
   linewidths cannot tell homogeneous from slow broadening. `link_protocol.py`
   therefore carries both readings; they span conditional fidelity 0.58-0.81
   at base errors.

## Literature-informed but NOT directly numerically sourced

These constants were chosen to reproduce the correct qualitative behavior
described in sources above, but are not transcribed from a single specific
number in a paper. If asked in an interview, describe these honestly as
"literature-informed estimates calibrated to reproduce known qualitative
trends," not as measured values:

- Damage profile Gaussian broadening factor and peak-depth offset
  (`damage_broadening=1.6`, `damage_Rp = 0.8 * Rp` in `implantation.py`)
- Two-stage annealing activation energies (1.4 eV, 3.2 eV) and attempt
  frequencies in `annealing.py` — chosen to reproduce the qualitative
  temperature windows described in source #4, not fit to a specific
  isochronal annealing dataset. Note these were tuned against behavior in the
  1000-1700 °C range; the model's predictions at 500 °C, which is where the
  V_Si-safe process window now sits, are an extrapolation below the range they
  were calibrated on. **This is now the weakest part of the annealing side.**
- `PARAMAGNETIC_YIELD_PER_DISPLACEMENT` in `coherence_link.py` — the factor
  converting the implantation model's dpa into the defect density that Eq. (1)
  of source #7 expects. Derived in `calibrate_coherence.py` by requiring the
  model to reproduce the measured emitter density at Kasper et al.'s 1.7 MeV
  proton anchor, but that derivation assumes a proton range taken from range
  tables and uniform damage along a track that is really Bragg-peaked. Good to
  an order of magnitude, no better. **This is now the weakest link in the
  damage→coherence chain**, replacing `DAMAGE_RATE_SCALE_HZ_PER_DPA`.
- `KAPPA_T1_S1_CM3` — read off the trend in Fig. 5(a) of source #7 rather than
  from a tabulated fit. Lower confidence than the T2 constants.
- `DEFECT_ANNEAL_CEILING_C["divacancy"] = 900` in `annealing.py` — a
  placeholder. The V_Si entry is sourced (source #7); the divacancy entry is
  not, and is flagged in-code.

## Constants that were REMOVED as part of the calibration

- `dpa_per_dose_scale` (formerly in `implantation.py`) — a free knob tuned so
  that 180 keV Al / 1e14 cm⁻² landed at ~0.2 dpa peak. Removed: it made peak
  dpa linear in energy while the damage profile width grew as Rp ~ E^0.66, so
  depth-integrated displacements scaled as E^1.66, i.e. faster than the energy
  available to produce them. Replaced by a Lindhard/NRT displacement
  calculation, which is bounded by the damage energy by construction and needs
  no tuning. The same implant now comes out at 0.044 dpa peak, and implies an
  amorphization dose of 6.8e14 cm⁻², which is a more plausible figure than the
  ~1.4e14 cm⁻² the old knob implied.
- `DAMAGE_RATE_SCALE_HZ_PER_DPA` (formerly in `coherence_link.py`) — the
  placeholder linear damage→1/T1 constant. Removed for two reasons. Its value
  (5.0e2 s⁻¹ per dpa) disagreed with its own docstring's stated intent by a
  factor of ~2000, and the docstring's intent was itself ~700x too small
  against the fitted value. More fundamentally, source #7 shows T1 is the wrong
  observable: damage degrades T2 continuously from the lowest doses while
  leaving T1 flat until the crystal is heavily damaged.

## Status of the calibration task

The open item that earlier versions of this file described — find a real
T1-or-T2-versus-dose dataset for a 4H-SiC defect and fit the coherence link to
it — is **done**. Source #7 supplied it, and the fit is reproducible by running
`calibrate_coherence.py`. The model now has one properly calibrated
quantitative anchor, plus a measured functional form that turned out to differ
structurally from the placeholder it replaced.

## Items closed in the September 2026 sessions

Reassessed after the September 2026 work session, which closed three of the
four items previously listed here.

**DONE — V2 dipole-orientation discrepancy** (27 Sep 2026). Resolved by
substrate cut: a-plane (Babin, dipole in-plane) versus c-cut (Lukin, dipole
vertical, TM modes). See items 19 and 24.

**DONE — stage-1 annealing kinetics refitted** (was item 1). Fitted to Kasper
et al.'s 100-500 C isochronal series; see the `annealing.py` calibration block.
Two things came out of it: the old parameters removed 21x too little damage at
500 C, and more importantly the old stage-1 fraction (0.60) was structurally too
small to fit the data at any prefactor, which needs f1 > 0.641. Stage 2 remains
unfitted.

**DONE — projected ranges from a real stopping calculation** (was item 3). See
`stopping.py`: ZBL nuclear plus Lindhard-Scharff/Bethe electronic stopping,
Varelas-Biersack interpolated, integrated for path length, converted to
projected range with a nuclear-share-weighted Lindhard detour factor, and
normalized to the measured 100 keV Al anchor. The old power law underestimated
180 keV H by 7.6x and He by 6.8x; those species are now usable. A useful
by-product: the 1.7 MeV proton range that the coherence calibration depends on
is now computed as 27.5 um rather than borrowed from range tables as 27 um,
retiring one of the two uncertainties in the paramagnetic yield.

**PARTLY DONE — divacancy thermal window** (was item 2). The formation floor is
now sourced (750-900 C, source #10) and the ceiling has a sourced lower bound of
900 C. The ceiling's actual value is still unknown and is the one number that
would decide whether implantation is viable for the divacancy.

## Remaining open items, in order of value

1. **The divacancy ceiling.** The single most decision-relevant unknown left.
   If it is above ~1500 C the damage-repair and defect-survival windows overlap
   for the divacancy and implantation becomes viable for it; if not, the same
   negative result as V_Si applies and the low-damage creation route is the only
   option for both defects.
2. **Depth dependence of the damage-to-emitter conversion.** Now the sole
   remaining weak link in the absolute numbers. The proton anchor treats damage
   as uniform along the track when it is Bragg-peaked, and the confocal volume
   samples only part of it. This is a geometric argument, not a missing
   measurement, so it is fixable with the stopping model already in hand:
   compute the depth-resolved damage profile along the proton track and
   re-derive the yield from the sampled region rather than the track average.
3. **A second, independent coherence anchor.** Everything in
   `coherence_link.py`, `emitter_yield.py` and `creation_routes.py` traces to
   one paper. Source #12 was checked and does not supply one. A genuinely
   independent T2-versus-dose dataset for V_Si or the divacancy would convert
   the biggest structural risk in the model into a cross-check.
4. **Refit the yield exponent `a`.** It is fitted from two points whose emitter
   densities are quoted to one significant figure, and it is the only parameter
   the invariant design rule depends on. A proper dose series would tighten the
   one conclusion that currently has no error bar worth the name.
5. **Stage-2 annealing kinetics.** Still back-solved against qualitative
   high-temperature windows. Lower priority than it looks: the refit of stage 1
   barely moved the high-temperature predictions, and the window-non-overlap
   conclusion survives the full parameter sweep, so stage 2 is not load-bearing
   for any current claim.
6. **Emitter destruction at high damage.** Both yield models are monotonic, but
   source #11 shows emitter density peaks and then falls. The optima of interest
   sit two orders of magnitude below the turnover, so this bounds the model's
   validity rather than affecting present results.

Open items for the mature-node scaling analysis (`run_scaling_analysis.py`),
in order of value:

7. **Radial mode profile of a real SiC microdisk/microring.** The 250 nm
   radial half-width is an Airy-asymptotic estimate; the conclusion (microdisk
   tolerates 1.8-4.2x more placement error) spans the swept 150-350 nm range.
   A mode solve of the Lukin geometry, or its dimensions from the 2020 Nature
   Photonics platform paper (item 24, closed access), would pin it.
8. **Primary source for the V2 Stark coefficient** (item 25). The tuning-field
   numbers rest on a coefficient quoted second-hand.
9. **Implant depth for thick films.** The optimum found for 500 nm films is
   ~200 nm deep - roughly 5x Babin's 30-40 nm He depth, so a higher energy
   (and more collateral damage per ion) than any measured masked-implant data
   point. Lateral straggle is the assumed 0.35 x depth ratio. Needs SRIM for He
   at 20-60 keV (already on the pending list for low-energy validation).
10. **Bus-gap printability.** The 200-300 nm coupling gap is a typical design
    range, not a specific SiC device; an actual i-line-printable coupler design
    (and its coupling efficiency) is needed before claiming a fully mature-node
    photonic layer.

Status of items 7-9 (30 Sep 2026):
- Item 7 is closed by `microdisk_mode.py` (Gaussian-equivalent w = 385 nm).
- Item 8 is partly closed by item 27 (primary V1 value). A primary V2 value
  with the field along c is still missing.
- Item 9 has no verified 4H-SiC He range yet; see item 29.

Open items for the link model (`link_protocol.py`), in order of value:

11. **Homogeneous vs slow split of the V2 excess linewidth in microdisks.**
    This dominates the fidelity estimate: 0.81 if slow and frozen over an
    attempt, 0.58 if all Markovian, at base errors. Measure time-resolved
    two-photon interference at ns vs us photon delays on the same V2, plus
    the spectral-diffusion correlation time.
12. **V2 spin initialisation fidelity and time in a Purcell-enhanced device.**
    Only V1 bulk data exist here (97% after 80 us). The 80 us step sets the
    attempt rate at 12.5 kHz, 0.042x the 0.3 MHz the node-budget proxy assumed.
13. **Background SNR for pulsed resonant excitation in a cavity.** The V1
    bulk SNR of 28 is the largest single term in the slow-linewidth error
    budget (0.041 in fidelity).
14. **Per-attempt dephasing of a nuclear-spin memory next to V2.** Holding one
    link while generating the next needs ~0.8-113 s of memory. The range runs
    from all levers applied to the base design; electron T2(DD) is 3.6 ms, so
    a nuclear memory is needed. No SiC per-attempt robustness data have been
    verified here.
