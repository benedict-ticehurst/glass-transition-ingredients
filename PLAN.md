# Project 06: plan for the next phases (written 2026-11-23, after Phase 36)

Where things stand:
- In this model no film of 5σ or thicker is resolved above bulk Tg, and annealing leaves no lasting shift, even at N = 1000 (Phases 37–39). Below 4σ on ε 1.3, films are above bulk by energy and by motion, through the adsorbed layer, which on ε 1.3 is frozen (Phases 40–41). Reversible single bonds remember an anneal by 1/(k_on + k_off), but the layer density follows only at dense coverage (Phase 42).
- The free-surface effect is a gradient. By energy it reaches ≈ 3σ, by motion ≈ 5σ.
- The adsorbed layer is +0.02 by energy and ≈ +0.05 by motion.

The open threads below are the ingredients this model still lacks, plus two loose ends. They are listed in run order.

## Track A: long, entangled chains (N = 1000): Phases 37–40
**Why:** this is the leading explanation for experiments that show annealing-dependent or above-bulk Tg (e.g. Napolitano's irreversibly adsorbed layers). A long chain pinned at many points might keep annealed contacts after a reheat, where N = 50 and N = 200 (Phase 19, ≈ 2.5 N_e) lost them. N = 1000 is ≈ 12–15 entanglement lengths.

**The obstacle is equilibration.** The reptation time of N = 1000 is ~10⁷–10⁸τ, far beyond plain MD. Phase 19's N = 200 was already only partly relaxed after 60000τ. The standard fix is MD plus Monte Carlo double-bridging bond swaps (Auhl et al. 2003), which LAMMPS provides as `fix bond/swap`.
- The swaps need molecule IDs that mark each bead's position along its chain, mirrored (1, 2, …, 500, 500, …, 1).
- With the usual one-ID-per-chain convention, the swaps silently turn chains into rings and fragments. The Phase 37 smoke test caught this.

| phase | what | decides |
|---|---|---|
| **37** (done) | 4 independent N = 1000 melts (64 chains, 64000 beads) equilibrated 40000τ with swaps; validation of chain statistics against the N = 100 melt; fixed-area bulk Tg (volume + energy) vs Phase 29's N = 50 | is the method sound; what is the bulk reference for long chains? → bulk Tg +0.005, density +0.36 %; large scales relaxed, n 15–50 still 3–10 % swollen (V2, V3 fail) |
| **38** (done) | N = 1000 films, h ≈ 5σ in a 60 × 60σ² box (18 chains/film, Ree ≈ 40σ), free and rough ε 0.78, built and swap-equilibrated in the film geometry (walls), 8 films each cooled both ways; energy Tg and layer profile vs Phase 32's N = 50 films in the same 60σ box | does chain length change film Tg or the substrate effect? → no: energy Tg −0.002 / −0.003, substrate effect +0.001; long-chain films scatter 2–4× less |
| **39** (done) | Annealing at N = 1000: hold at 0.52 (≈ 0.05 above Tg) for 10⁴τ on rough ε 0.78, then reheat to 0.80 and recool (Phases 14–15, 19 protocol); adsorbed amount, bead/chain residence, energy Tg; 8 Phase 38 films + 8 N = 50 controls (Phase 32 films, same geometry). ε 1.3 dropped to keep it ≈ 9 h; add it if 0.78 shows survival | does annealed adsorption survive a reheat when chains are long (the hypothesis Phase 19 rejected at N = 200)? → no: −1 % kept at N = 1000; chains stay anchored but beads turn over as at N = 50 |
| (40b) | (not run: neither 38 nor 39 showed an effect) the Phase 35–36 dynamic layer profile at N = 1000 | where in the film the effect sits |

Cost: Phase 37 ≈ 15 h (measured: four 4-rank melts together run at ≈ 86 steps/s each, not the 220 of a lone smoke test). Phase 38 ≈ 7 h (8 films × 18000 beads, 40000τ of swap MD on 2 ranks each, then 16 coolings); it is set up and smoke-tested, and launches when Phase 37 frees the cores. Phase 39 ≈ 1 day.

## Track B: films thinner than 4σ: Phase 40 (done)
3σ films always dewet on the bare crystal, and 4σ films often do in a large box (Phases 26, 32). A Tg there needs a protocol that keeps the film continuous. Options:
- stronger adsorption (ε 1.3, which Phase 31 showed lifts 5σ films to bulk);
- a shorter T = 1 relax;
- relaxing above Tg but well below T = 1.

The question is whether the trend "the crystal recovers the free-surface drop" survives below 4σ, or reverses (Phase 26 suggests the free surface wins).

**Set up as Phase 40** (`phase40-thin3/`, ≈ 1.5 h): ε 1.3 keeps 3σ and 3.8σ films continuous (smoke test). Free-standing films this thin rupture at T = 1, so there is no free reference; the test is supported film vs bulk and vs 5σ, plus the paired ε 1.3 − 0.78 gain at 3.8σ.

**Result:** the film rises *above* bulk by energy (+0.021 at 3.4σ, +0.039 at 2.7σ), meeting the above-bulk rule. The adsorbed layer (+0.07–0.09) becomes ½–⅔ of the film. Pair energy is not resolved above bulk. Free films rupture 16/16.

**Phase 41 (done, 3.0 h): confirmed.** 60σ box with fresh films +0.045 / +0.018; ε 2.0 = ε 1.3; slower cooling widens the 2.7σ excess (+0.028, unexpected). By τα the bottom bead layer is frozen on ε 1.3 (≥ +0.12), the rest −0.007 / −0.016, the whole film +0.09 / +0.06 by composition. P1, P3, P6 pass, P4 by bound; P2, P5 fail.

## Track C: directional, saturating bonds: one or two phases
Real P2VP–silica contacts are hydrogen bonds: one per site, with a finite lifetime, breaking and re-forming. Isotropic LJ sites (Phase 20) and permanent grafts (Phase 22) are the two limits already tested. The middle case is reversible single bonds: `fix bond/create` with at most one bond per site plus `fix bond/break`, with a tunable lifetime. The test is whether bond lifetime, rather than strength, controls whether an annealed layer persists.

**Mechanics solved (2026-11-24, `phase42-hbond/smoke/`):**
- `fix bond/break` doesn't update `fix bond/create`'s bond count, and the count is only rebuilt on the fix's first run. So with `maxbond 1` each site bonds once and never again (smoke: 256 created, 256 broken, then 0 for 95000 steps).
- Fix: re-create `fix bond/create` every chunk (500 steps, 2.5τ) with a new seed. This gives steady reversible bonding (≈ 160/256 bound, lifetime ≈ 4τ at p_off 0.02 per 20 steps, T 0.6), +13 % run time. Within a chunk a site whose bond broke waits ≤ 2.5τ to rebond.
- Saturation verified from the bond list: `iparam 1 3 jparam 1 1` gives at most 1 bond per site and 1 per bead (the bead count evidently excludes backbone bonds). With `jparam 3 1` beads took up to 3.
- Lifetime is set by p_off (`bond/break` with Rmax 0, so every bond is a candidate), binding by p_on. This is a kinetic model (fixed rates, no detailed balance), to be stated as such.
- **Phase 42 (done, 5.5 h):** bond kinetics match the first-order model in every arm with no fit; memory set by 1/(k_on + k_off) (K1 5400τ 64 % = K5 21600τ 65 %; at equal lifetime K1 keeps +0.045/σ² more). Beads don't follow bonds: K1 21600τ keeps 87 % of extra bonds and 4 % of extra first-layer beads; only K5 21600τ (densest coverage) keeps 37 %. No Tg change (K1 1600τ −0.017 traced to high refs). P1–P4 pass; P5, P6 fail.
- **Set up as Phase 42** (`phase42-hbond/`): harmonic/shift site bond (−0.78 at 1.12σ), create within 1.2σ, break only beyond 1.12σ (breaking at any distance crashed at T = 1). Lifetime calibrated. A kinetic model says survival is set by the bond population's relaxation time 1/(k_on + k_off), not by lifetime or strength alone. Arms: plain LJ, K1 at 1600/5400/21600τ, K5 at 5400/21600τ, each annealed and not; 8 seeds.

## Track D: loose ends (analysis only, no runs)
- ~~**Weak-rough Voronoi anomaly**~~ **(done, Track D1, 2026-11-23):** a sliding half-density reference (0.24σ on cooling), not gap cells. In substrate-fixed bins it is +0.005 ± 0.023. 3/3 predictions pass (README, Track D1).
- **EXECUTIVE_SUMMARY.md** (project root) still describes project 06 at Phase 13. It needs your go-ahead to update.

## Track E: one step beyond the literature (planned 2026-11-24, after the literature check)
The literature check (2026-11-24) found our observable and adsorbed-layer results largely anticipated by Zhang, Douglas & Starr (JCP 2017, PNAS 2018), Baljon et al., and a 2024 *Polymer* paper on two transitions. The annealing and reversible-bond results look new. Each phase below takes one published claim and tests the step it leaves open. Costs are scaled from Phases 40–42. Predictions are written in the README before each launch, as usual.

### Phase 43: rate dependence of adsorbed thin films (replicates our one unconfirmed result)
- **Literature:** Fakhraai & Forrest (2005) and Glor & Fakhraai showed in experiments that the thin-film Tg shift depends on cooling rate: a free-surface reduction grows at slow rates and vanishes at fast ones (corrected 2026-11-24; this line first had it reversed). Nobody has mapped the rate dependence of a film that sits *above* bulk because of an adsorbed layer.
- **Our hook:** Phase 41 B found the 2.7σ ε 1.3 film's excess over bulk grows at slower cooling (+0.028 [+0.011, +0.045]). That was one comparison, not pre-declared.
- **Design:**
  - Films: h3 and h4 on ε 1.3, and h6 on ε 1.3 and free (the sign control); 12 seeds (Phase 40 / 31 films).
  - Rates: q = 3e-3, 1e-3 (exists), 3e-4 (exists for h3/h4), 1e-4.
  - Bulk at the same rates (Phases 29–30 melts; 1e-4 new, 8 melts).
  - Energy Tg (total and polymer-only), plus the layer's bead fraction at each rate.
- **Decides:** does film − bulk widen with slower cooling for adsorbed films and narrow for free ones (opposite signs)? Is the adsorbed layer less fragile than bulk, i.e. does the slow layer keep packing while the bulk falls out of equilibrium?
- **Cost:** ≈ 6 h (q 1e-4 is 8000τ per cooling, ≈ 1 h on 1 thread). Cheap, and it settles a loose end first.

### Phase 44: thermodynamic vs dynamic Tg vs substrate strength (the Zhang–Douglas–Starr test)
- **Literature:** in their films, height and energy Tg *fall* with thinning at any attraction, while dynamic Tg *rises* once ε_ps > ε_pp. They attribute the split to a bound layer that "cloaks" the substrate.
- **Our hook:** our total-energy Tg rises above bulk below 4σ on ε 1.3, while our polymer-only energy doesn't. That suggests the split is about *which energy* is measured, not thermo vs dynamics. Their paper may not include the polymer–substrate term; check this in the full text first.
- **Design:**
  - Grid: ε_ps 0.5, 0.78, 1.0, 1.3, 2.0 × h3, h4, h6, h10, 12 seeds. Existing combinations are reused (0.78 / 1.3 / 2.0 at h4–h6 from Phases 27, 31, 40, 41). New: ε 0.5 and 1.0 everywhere, h10 everywhere, h3 at 0.78 only where continuous.
  - Per cooling: Tg from total energy, polymer–polymer pair energy, polymer–substrate energy, bonded energy, and height.
  - τα (Phase 41 D schedule) for the whole film, S1 and the rest, at h4 and h6 for all ε, 6 seeds.
- **Decides:**
  1. Is "thermodynamic Tg above bulk" carried entirely by the substrate term?
  2. Where does dynamic whole-film Tg cross bulk as a function of ε_ps/ε_pp (they say ≈ 1)?
  3. Is the rest of the film cloaked: is its τα independent of ε above some value, as Phase 31's saturation at ε 1.3 hints?
- **Cost:** ≈ 12 h (≈ 150 new coolings + ≈ 280 τα runs).

- **Phase 44 (done, 6.8 h, 6/8):** at h ≥ 5σ ZDS reproduces (U_int Tg falls on thinning at every ε; dynamic crossover between ε 1.0 and 1.3; at 5σ dynamic up while U_int down). Below ≈ 4σ on ε ≥ 1.3, removing the substrate term halves the rise but leaves +0.016 / +0.029 (E1 fails). No cloaking at 5σ (D2 fails: 'rest' rises 0.035 over ε 1.0–2.0).

### Phase 45: desorption on heating and its rate dependence (a simulation analogue of Monnier & Napolitano 2020)
- **Literature:**
  - Experiments see an adsorbed melt layer desorb only well above Tg, and only with fast-scanning calorimetry.
  - Nieto Simavilla et al. (2017) find adsorption thermally activated, with a local, non-cooperative activation energy.
  - Our Phases 15, 19 and 39 lose the annealed layer by 0.80 at q = 1e-3. Nobody has asked whether that is the same process at a different time scale.
- **Design:**
  - Annealed films (4000τ at 0.52; Phase 39 protocol) on ε 0.78, 1.3 and 2.0, 8 seeds each.
  - Each film is reheated from 0.2 to 1.2 at q = 1e-2, 3e-3, 1e-3 and 3e-4, with n1(T) and bead residence recorded every 0.01.
  - Desorption temperature T_d = where half the annealed excess is gone. A Kissinger plot (ln q/T_d² vs 1/T_d) gives an activation energy.
  - Cross-check: isothermal residence times at 0.55–0.90 (Arrhenius or VFT fit).
- **Decides:**
  - Is loss of the annealed layer one thermally activated process whose T_d shifts with heating rate, as in the experiments?
  - Extrapolated to lab rates (a stated, crude τ ↔ time mapping), would a KG layer on ε 2.0 look "irreversible" on a lab time scale?
  - If yes, the experimental irreversibility needs no new physics, just time. If no, it needs specific bonds (Track C).
- **Cost:** ≈ 8 h (24 anneals + 96 heating runs).

- **Phase 45 (done, 5.3 h, 6/7):** T_d 0.805 → 0.553 (ε 0.78) from q 1e-2 to 3e-4; Kissinger E_a 4.95 vs residence 4.41 (one process); ε 1.0 T_d higher at every rate; ε 2.0 residence censored (> 1000τ below T 1.1), so B2 is not measurable. Answer to "decides": loss is one activated process; nothing makes a plain LJ layer irreversible.

### Phase 46: thermally activated reversible bonds (conditional on Phase 42)
- **Literature:** reversible "sticky" models exist for bulk networks and vitrimers (Hoy–Fredrickson and later work), but not for substrate bonds in films. Phase 42 uses T-independent rates, which is a deliberate simplification.
- **Design:**
  - Rates with detailed balance: k_on = ν e^(−E_b/T) and k_off = ν e^(−(E_b + D)/T), so strength D and barrier E_b are set separately.
  - Arms: 2 × D, 2 × E_b, chosen with `kinetics42.py` extended to T-dependent rates.
  - Plus the case Phase 42 can't make: bonds that are reversible at the reheat temperature but frozen at the anneal temperature, so annealing memory should depend on T_r relative to the bonds' own freezing.
  - Run at h6 (annealing survival, Phase 42 protocol) and h3 (does a long-lived bond layer push the above-bulk thin film further?).
- **Decides:** does the 1/(k_on + k_off) rule from Phase 42 survive realistic, temperature-dependent kinetics? Can bond chemistry alone produce lab-like annealing memory and a lasting Tg change?
- **Run only if** Phase 42 shows beads following bonds (its P5). If bonds keep but beads don't, the question is moot.
- **Phase 42 outcome:** P5 failed overall, but the densest-coverage arm (K5 21600τ) kept 37 % of its bead excess. So Phase 46 is downgraded to optional: run it, if at all, only at high coverage (K ≥ 5, long lifetimes), with a first check that coverage, not kept bond excess, is what holds beads.
- **Cost:** ≈ 6 h.

### Phase 47: end-grafted chains under the film (graft length, the missing variable)
- **Literature:** experiments on polystyrene films over grafted polystyrene show a Tg shift from −5 K (short grafts) to +20 K (long grafts). A 2005 bead–spring simulation saw only a slight rise and said so. Our Phase 22 grafted single beads. *[Correction 2026-11-26: these literature figures were written from memory and are not supported by the papers found on checking. Lee et al., Macromolecules 51, 4451 (2018) report a non-monotonic film Tg with grafting density; Huang & Roth, ACS Macro Lett. 7, 269 (2018) and Merrill, Li & Roth, ACS Macro Lett. 12, 1 (2023) report local Tg +45–50 K next to tethered PS, independent of graft length. The 2005 simulation could not be identified.]*
- **Design:**
  - Brushes of N_g = 5, 20, 50 and 200 at σ_g = 0.05 and 0.2 chains/σ² under an N = 50 film (h6 above the brush); 12 seeds.
  - Control: the same brush frozen in place (immobile, Phase 23 style), separating anchoring from brush–melt interpenetration.
  - Energy Tg (total and polymer-only), τα by region, and brush–film interpenetration width.
- **Decides:** does graft *length* (interpenetration and entanglement with the film) do what graft *permanence* didn't (Phase 22)? That would reconcile the experimental +20 K with the simulation "slight rise".
- **Setup:** a brush builder plus equilibration, ≈ 1 day of work; runs ≈ 8 h. Most setup, so last.
- **As built (2026-11-25):** constant grafted mass instead of the σ_g × N_g grid. N_g 200 at σ_g 0.2 would be 36000 brush beads, 6× the film, and would confound length with amount. N_g 10/20/50/100 at σ_g·N_g = 2 (dry 2.4σ). Anchors fixed at hollows; frozen arm = brush frozen in its T = 1 LJ melt. Energy Tg only; τα follows only if G1 passes.
- **Outcome (2026-11-25):** 3/5 (G3, G4 failed; see README). τα not run: G1 passed by only +0.014. A natural follow-up, not planned: the frozen brush is the first frozen structure that raises film Tg, so a frozen-obstacle density scan (random frozen beads at matched density, no chains) would test whether chain connectivity matters at all.

## Track F: from the report review (2026-11-26)
The review of the technical report found that the composition picture had no quantitative test, that the ZDS comparison never measured the ZDS mechanism (strings), and that every strong-adsorption result used one rough crystal.
- **Phase 48 (done, analysis only, 1/9):** layer-transfer composition model and strings. Layers don't transfer on ε ≤ 1.3 (the free surface weakens a nearby bound layer); strings at matched height carry the substrate's reach (one ln τα–L*/T line, r 0.95).
- **Phase 49 (done, 4/7):** smooth 9-3 walls calibrated to ε 0.78/1.3/2.0 by E_ad per area. The above-bulk thin film needs roughness (smooth thin films stay below bulk); the substrate's reach does not (third layer slows ×3.1 vs ×3.5; same string line). Strong smooth walls partly order the first layer.
- **Phase 50 (done, 5/7):** films at experimental thickness (16/32/64σ) on rough ε 1.3 at q 1e-3 and 1e-4. All at bulk within 0.002; interface effects confined to 4–6 monolayers; the two interfaces' rate responses cancel. ≤ 5 K expected at 18–80 nm at simulation rates.
- Not planned: a second lattice spacing, other LJ cutoffs (listed as limitations), and a grafting-density scan at fixed graft length (the experimental design; Phase 47 varied both together).

## Order
1. Phase 37 (done) → Phase 38 (done) → Phase 39 (done): Track A closed, with Track D done in the gaps.
2. Track B (Phase 40, done) → Phase 41 (done: confirmed; box, rate, ε 2.0, motion) → Track C: Phase 42 (done: bonds remember, the layer mostly doesn't).
   - Then the speed-up checks (user-approved 2026-11-24): neighbour skin and sampling interval benchmark, dt = 0.01 validation against bulk and film Tg, a CUDA LAMMPS build in a separate conda env (`md-gpu`) with several films sharing the GPU. Adopt only what passes.
   - **Done:** dt 0.01 validated (Tg −0.002, film − bulk −0.0002; absolute PE/V +0.1–0.4 %, so never mix dt); sampling every 50 steps; skin 0.5. ≈ 1.77× throughput. GPU (conda KOKKOS-CUDA, double precision) not adopted: one film ≈ one CPU core, and sharing the GPU time-slices.
3. Track E: Phase 43 (done, 6/6: opposite rate signatures; h3 +0.023 per decade, free −0.008) → Phase 44 (done, 6/8: ZDS holds at h ≥ 5σ; the thinner rise is half substrate term, half real; no cloaking) → Phase 45 (done, 6/7: one activated desorption; Kissinger E_a 4.95 ≈ residence 4.41; B2 not measurable) → 46 (skipped, agreed with user 2026-11-25: optional, Phase 42 P5 failed) → Phase 47 (done, 3/5: mobile brushes barely move Tg, +0.014 from N_g 10 to 100; a frozen brush raises the film's own Tg +0.02–0.035; above bulk only by total PE). Track E complete.
4. Final write-up (done 2026-11-26): RESULTS final summary and figure list (Phases 40–47 via the paper figures), `synthesis_late.py` regenerated with the N = 1000 films, paper Fig. 5 with brush rows, executive summary rewritten (approved by the user).
