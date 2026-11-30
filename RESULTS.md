# Glass transition of thin polymer films on adsorbing substrates: a coarse-grained MD study

Results of project 06: 50 phases (Phase 46 skipped; Phase 48 analysis only) and ≈ 3730 LAMMPS runs, 2026-11-10 to 2026-11-27.

Full details:
- `README.md`: per-phase protocols, tables, pre-registered predictions and the lab notebook;
- `OVERVIEW.md`: the story phase by phase.

Figures:
- `phase18-synthesis/figures/summary.png` covers **Phases 3–17** (thickness Tg and the 1τ local probes); regenerate with `python phase18-synthesis/synthesis.py`.
- `phase18-synthesis/figures/summary_late.png` covers **Phases 28–38**: whole-film Tg by thickness vs energy, the energy layer profile, and the dynamic (τα = 100τ) layer profile at 17σ and 5σ. It is built from those phases' saved outputs by `python phase18-synthesis/synthesis_late.py`.
- **Phases 40–47** are summarised by the paper figures (`report/draft/figures/`, regenerate with `python report/draft/make_figures.py`): fig2 thickness × ε (energy Tg, total and polymer-only), fig3 dynamics by region, fig4 cooling rate, fig5 every intervention at 5–8σ in one forest plot plus annealing memory, fig6 desorption, fig7 brushes. The draft itself is `report/draft/draft.pdf`; the full technical report is `report/report.pdf`.
- Some early values in the first figure were later revised: thickness "at bulk" (results 5, 15), and the size of the local Tg, which depends on the probe (result 3).

![summary, Phases 3–17](phase18-synthesis/figures/summary.png)

![summary, Phases 28–38](phase18-synthesis/figures/summary_late.png)

## Summary
- **Free-standing films** of a Kremer–Grest polymer show the familiar Tg reduction: −0.055 at 5–7σ (by thickness; ≈ 40 K if scaled to polystyrene by the Tg ratio alone, an order-of-magnitude illustration: simulated cooling is ~10¹⁰ K/s and film shifts are rate-dependent), shrinking with thickness. The cause is a mobile free-surface layer that widens on cooling.
- **On an atomically rough, adsorbing substrate,** the layer next to the substrate becomes slow:
  - up to > 18× bulk relaxation time;
  - a local Tg above the film interior whose size depends on the probe: +0.02 to +0.07 by the 1τ Debye–Waller and Voronoi probes (saturating at strong adsorption), +0.016 to +0.026 by energy and ≈ +0.05 by the α-relaxation at ε_ps 0.78 (results 21–23). The 1τ probes understate interface effects (result 11);
  - permanent: 97 % of beads stay put near Tg at ε_ps = 2.0.
- **This slow layer brings supported films much closer to bulk Tg** than free films at 5–8σ, for any adsorption strength tested (at 17σ free and supported films are both within ≈ 0.01 of bulk by thickness, so there is little to recover). No film of 5σ or thicker is resolved above bulk (below 4σ on ε 1.3 one is, by energy; Phase 40). By film thickness they look at bulk (−0.009 ± 0.014 at 5σ with 48 seeds, but −0.021 to +0.004 depending on the fit method, a systematic band of ≈ ±0.015); by potential energy, measured in the same runs, they stay resolvably below bulk (−0.012 at 17σ to −0.039 at 5σ; Phase 28).
- **Annealing above Tg** grows the adsorbed layer only where adsorption is weak, and that growth is lost on reheating. Where adsorption is strong enough for the growth to persist, the layer is already full.
- **Longer chains (N = 200 and N = 1000, up to ≈ 12–15 entanglement lengths) change none of this:** same film Tg, same layer, and annealed growth is still lost on reheating. At N = 1000 (bond-swap equilibrated, ≈ 12–15 entanglement lengths) bulk Tg is only +0.005 above N = 50 (Phase 37), and 5σ film Tg and the substrate effect are unchanged within ≈ ±0.005 (Phase 38). At N = 1000 annealed contacts are still lost on reheating (Phase 39): long chains stay anchored, but their contacting beads turn over as fast as short chains'.
- **A few very strong, specific sites** (1 in 8 substrate atoms, 4–8× stickier) stiffen the substrate layer further, but annealing still gives no lasting effect. A hint that the thinnest films (≈ 5σ) sit above bulk on these substrates did not survive 30 seeds: +0.003 ± 0.009.
- **Permanent chemical grafting** (one bond per site, up to ≈ 3 per chain) finally gives a layer that annealing grows (+65 %) and reheating cannot undo, but it changes the 5σ film Tg by less than ±0.02.
- **Even an ideal immobile layer** (everything within 1.35–4σ of the substrate frozen in its liquid structure) leaves the film above it at the control Tg (≤ +0.013, not resolved).
- **Interfaces slow the structural relaxation over 4–5σ near Tg,** next to a frozen polymer layer and next to the crystal alike. That length grows on cooling, worth a local Tg rise of ≈ +0.04 within 3σ. A 1τ rattle probe sees only ≈ 1σ, so it understates interface effects. Film Tg is nonetheless unchanged by a frozen layer (≤ 0.01). An additive model (the layer thins the mobile film, so the free surface gains as much as the wall) was tested in Phases 25–26 and rejected, so this null is not explained: the mapping from local τα to film Tg is not additive.
- **Adding a frozen layer under an unthinned 5σ film** (rather than converting part of it) raises its Tg by only +0.005 ± 0.008 (95 % ≤ +0.021). The film sits at bulk, not above it. The α reach is real but worth ≤ 0.02 in film Tg.
- **Thinner (3.8σ) on the frozen layer, the film falls below bulk** (−0.015 to −0.028, resolved), so the predicted gain does not grow with thinning. On the bare crystal, films below ≈ 4σ dewet (3σ always; 4σ in 6 of 48 films at 30σ and 5 of 12 in a 4× larger box, Phase 32).
- **A shape-blind Tg (potential energy) is 3–6× more precise in thin films** and suggests a small frozen-layer gain at 3.8σ (+0.008 [+0.001, +0.014]: one of ≈ 10 comparisons, lower bound near 0, and the two arms differ in interface chemistry). It was replicated at 5σ in independent films (+0.0095, Phase 28). But it puts both 3.8σ films ≈ 0.045 below bulk where thickness had the crystal-supported one at bulk, so the "at bulk" results, measured by thickness only, need a second observable.
- **That second observable, applied from 17σ to 5σ (Phase 28), puts every film on the standard (ε 0.78) substrate below bulk.** The relative results hold under both observables: free films drop most, the substrate recovers about two thirds of that drop, and a frozen polymer layer beats the bare crystal by ≈ 0.01 (replicated at 5σ). Absolute film − bulk shifts depend on the observable, with energy ≈ 2× thickness for free films. The supported films' energy deficit sits in the outer 3σ under the free surface.
- **Stronger adsorption does help 5σ films by energy** (Phase 31, 30 seeds): ε_ps 1.3–2.0 adds +0.035 and brings them to bulk Tg, not above. The gain sits in the adsorbed layer (+0.06–0.07 within 2σ). Thickness, and the 6-seed Phase 17 test, missed it.
- **The 30σ box doesn't bias film Tg** (Phase 32): 5σ films and the substrate effect are unchanged within ≤ 0.001 by energy in a 60 × 60σ² box. It does understate dewetting: 4σ films on the ε 0.78 crystal break up far more often in the bigger box.
- **The energy shortfall is a free-surface gradient** (Phase 33, confirmed on fresh films in Phase 34): material 1–3σ below a free surface freezes 0.04–0.10 below bulk, the same on free and thick supported films, and the outer 1σ shows no energy transition. Supported interiors are at bulk, and the layer touching the crystal is +0.016 to +0.026.
- **By motion, the free surface reaches ≈ 5σ** (Phase 35, τα = 100τ by layer): the outer 1σ never freezes (τα ≈ 5τ at 0.40), and the layers freeze −0.07 (1–2σ) to −0.01 (4–5σ) below the interior, the same in free and supported 17σ films. The layer touching the crystal freezes ≥ +0.05 above the interior by motion, twice its energy shift.
- **A 5σ free-standing film is mobile throughout** (Phase 36): by motion its centre arrests 0.08 below a thick film's interior and the whole film ≈ 0.11 below, its two surfaces reinforcing each other. On the crystal, a 5σ film arrests ≈ 0.07 higher (0.04 below the thick interior); its free-surface side is unchanged from a thick film's, and its adsorbed layer is +0.046.
- **Below 4σ, a strongly adsorbing crystal lifts the film above bulk by energy** (Phase 40, ε 1.3): +0.02 at 3.4σ, +0.04 at 2.7σ. This is a composition effect: the adsorbed layer (+0.07–0.09) becomes half to two thirds of the film. Polymer-only energy is not resolved above bulk. Phase 41 confirms it (60σ box, ε 2.0, slower cooling) and shows it by motion: the bead layer on the crystal is frozen, the polymer above it is at or below bulk.
- **Cooling rate pulls adsorbed and free films in opposite directions** (Phase 43): per decade slower, a 2.7σ film on ε 1.3 moves +0.023 further above bulk, while a free 5σ film moves −0.008 further below. At the slowest rate the thin film is above bulk even by polymer-only energy.
- **Grafted brushes** (Phase 47, constant grafted mass): a mobile brush moves 5σ film Tg (total PE) by < 0.01 at any graft length (N_g 10–100; ≤ 0.018 by U_f, none resolved upward); N_g 100 − N_g 10 = +0.014. (An earlier version compared this with an experimental −5 K to +20 K trend; that figure was unverified and is withdrawn — experiments show no simple graft-length trend, see report Sec. 6.3.) Freezing the brush, so its chains act as fixed obstacles inside the film, raises the film's own Tg by +0.02–0.035, yet no arm is above bulk by internal energy.
- **The composition effect holds only in a limit, and the substrate's reach travels by strings** (Phase 48, analysis only, 1/9): layers measured in 5σ films over-predict 2.7–3.4σ films by 0.02–0.04 on ε ≤ 1.3, because a nearby free surface weakens the bound layer itself (B1/B2 freeze 0.01–0.07 lower). It works on ε 2.0 and at slow cooling, and the thin films' rise with slower cooling (Phase 43) is that layer recovering. Post hoc, at matched height, strings above the bound layer lengthen with ε and one ln τα–L*/T line fits every ε and T (r 0.95): the substrate's reach is carried by cooperative motion, and nothing is cloaked. Chain anchoring adds little at matched height.
- **The above-bulk thin film needs a rough surface, but roughness is not why cloaking fails** (Phase 49, 4/7): on smooth walls of the same adsorption energy, energy Tg falls with thinning at every strength (2.7σ: −0.067 and −0.009 vs +0.041 and +0.056 on the matching crystals), so the bound share alone does not lift a film. Yet the polymer two to three layers up slows about as much with smooth-wall strength (×3.1) as with crystal strength (×3.5), on nearly the same string line. Strong smooth walls give a slow but partly ordered first layer.
- **At the thicknesses of the experiments the films sit at bulk** (Phase 50, 5/7): 16, 32 and 64σ films on the ε 1.3 crystal are within 0.002 of bulk at q 1e-3 and 1e-4, and the 64σ interior is bulk. The crystal raises the first three monolayers (+0.10, +0.06, +0.03) and the free surface lowers monolayers 3–6; both effects are gone by 4–6 monolayers, and their rate responses cancel. Scaled to 18–80 nm this is ≤ 5 K at simulation rates.
- **Losing an annealed layer is activated desorption** (Phase 45): the annealed excess disappears at a T_d that drops from 0.81 to 0.55 as heating slows from 1e-2 to 3e-4, with a Kissinger activation energy (4.95ε at ε 0.78, 5.6ε at ε 1.0) matching the Arrhenius energy of single-bead residence in the first layer (4.4ε). Annealing memory is a race between heating rate and residence time.
- **The Zhang–Douglas–Starr picture holds at 5σ and thicker** (Phase 44): by energy, with or without the polymer–substrate term, Tg falls with thinning on every substrate (ε 0.5–2.0), while by motion a 5σ film crosses above the thick interior between ε 1.0 and 1.3. Below ≈ 4σ on ε ≥ 1.3 the energy Tg rises above bulk. About half of that rise is the substrate energy term; the other half is in the polymer's own energy (+0.016 at ε 1.3, +0.029 at ε 2.0 vs 8σ). No "cloaking": the polymer above the first layer of a 5σ film slows steadily with ε.
- **Reversible single bonds** (one per site, one per bead; Phase 42) follow simple two-state kinetics: how much of an anneal they remember is set by the bond population's relaxation time 1/(k_on + k_off), so a stronger bond of the same lifetime forgets faster. But bond memory is not layer memory: the extra first-layer beads relax on reheating even when 87 % of the extra bonds survive, except at the densest bond coverage. No arm moves Tg.
- So in this model, at 5σ and thicker, neither adsorption strength, annealing, chain length (up to N = 1000), specific sites, reversible or irreversible single bonds, a thick frozen layer (converted from the film or added beneath it, at 5σ or 3.8σ) nor tethered chains up to N_g = 100, mobile or frozen, produces a film Tg above bulk by the polymer's own energy, or a lasting annealing shift. What does lift a film above bulk is composition: below ≈ 4σ on a crystal stickier than the polymer itself, the bound layer becomes most of the film. That layer is weakened by the nearby free surface unless adsorption is saturated or cooling is slow (Phase 48), and the effect needs films of a few σ, far thinner than the tens of nanometres at which experiments report Tg above bulk; films that thick were measured directly and sit at bulk (Phase 50). It also needs a rough surface: on smooth walls of the same adsorption energy, thin films stay below bulk (Phase 49).

## Model and methods
- **Polymer:** Kremer–Grest bead–spring chains, N = 50 (unentangled; N = 200 in result 7); LJ attraction cut at 2.5σ; FENE bonds; LJ units throughout.
- **Films:** h ≈ 3.8–17σ, lateral area fixed at 30 × 30σ² (60 × 60σ² in Phase 32).
- **Substrates:**
  - a smooth 9-3 wall;
  - a frozen FCC(100) crystal (rough), with polymer–substrate attraction ε_ps = 0.235–2.0;
  - the weak and moderate rough strengths were calibrated to the same adsorption energy as the smooth walls.
- **Cooling:** linear, q = 1e-3 τ⁻¹ unless stated (3e-4 and 1e-2 in the rate tests).
- **Tg:**
  - a two-line hinge fit of film thickness (or a local observable) vs T for T ≤ 0.8 (Phases 2–26);
  - the same hinge on potential energy from Phase 27 on, 3–6× more precise in thin films;
  - from Phase 35, a dynamic Tg: where the layer's α-relaxation time reaches 100τ.
- **Fit-method systematic:** a hinge is a poor model of a curved transition, and bulk Tg itself moves by 0.025 between reasonable fit choices. Absolute film − bulk shifts by thickness carry a method band of ≈ ±0.015, beyond the statistical interval; relative shifts (film vs free film, substrate A vs B) are robust to it. From Phase 28 on, an absolute shift counts only if five fit recipes agree on its sign.
- **Reference:** bulk Tg is measured under the **same fixed lateral area**. The usual isotropic bulk Tg (0.441) would have created a false "thick films above bulk" result. Three versions were used:
  - Phases 3–20: 0.466 ± 0.004 (6 velocity seeds from one melt);
  - Phases 21–28: 0.4628 ± 0.0019 (18 velocity seeds from the same melt);
  - from Phase 29: 16 independent melts, 0.4589 ± 0.0012 by volume and 0.4292 ± 0.0009 by energy (result 16; re-referencing moves earlier shifts by ≤ 0.004).
- **Local Tg** in 0.5σ bins, from two independent per-bead probes:
  - Voronoi volume;
  - the Debye–Waller factor ⟨u²⟩ over 1τ, which kinks ≈ 0.045 above the dilatometric Tg everywhere and so is used only for differences.
- **Statistics:** 6 independent seeds per condition in Phases 3–20 (3 in some early tests); 12–48 from Phase 21 on (30 for the 5σ substrate comparisons, 48 in Phases 25–27); comparisons paired by seed where possible. From Phase 11 on, predictions and pass criteria were written before the data. With ≈ 5 graded predictions per phase and no multiple-comparison correction, single results at the edge of a 95 % interval should be read with care.

## Results
1. **Free surfaces lower Tg** (fig. a, c).
   - Free-standing films lie below bulk at every thickness: −0.055 at 5–7σ, −0.040 at 8σ, −0.014 at 17σ.
   - The free-surface layer relaxes 3× faster than bulk at T = 0.60 and 40× faster at 0.47.
   - Its width grows from 1.5σ to 4.7σ on cooling.
   - Cooling-rate dependence of the film effect was suggestive but not resolved.
2. **Smooth walls make fast layers; rough, sticky walls make slow ones** (fig. b).
   - Next to a flat 9-3 wall, beads slide, and the interfacial layer is faster than bulk at all strengths. A weak wall acts like a second free surface.
   - On the rough crystal at matched adsorption energy, the layer is slow at ε_ps = 0.78 (1.8× bulk at 0.60, > 18× at 0.47) and fast at 0.235.
3. **The slow layer's local Tg is modest** (fig. c, d).
   - Measured directly, it is +0.02 (Debye–Waller) to +0.04 (Voronoi) above the interior at ε_ps = 0.78, and ≈ +0.07 at 1.3–2.0.
   - It saturates once the first layer is full.
   - At the weak rough substrate (0.235), Phase 13's apparent +0.16 by Voronoi was an artefact of a reference surface that slid 0.24σ on cooling. In slices fixed to the substrate the layer is at the interior Tg (+0.005 ± 0.023 Voronoi, −0.004 ± 0.014 DWF; Track D1).
   - These are 1τ probes, which understate interface effects (result 11). By the α-relaxation the layer at the ε 0.78 crystal is ≈ +0.05 (results 22–23), by energy +0.016 to +0.026 (result 21).
   - An earlier estimate of +0.13 to +0.15, from the thickness of slabs holding equal numbers of beads, replicated across 9 seeds. It was nonetheless an artefact: the slab thickness tracks packing in the layered interface, not volume. It was caught by cross-checking against the layer's relaxation time and by the per-bead probes.
4. **The adsorbed layer runs on two clocks.**
   - Segmental motion stays in equilibrium to ≈ 0.5.
   - The *filling* of the first layer is much slower: it falls out of equilibrium near 0.62 at q = 1e-3 and depends strongly on rate. Cooled 10× faster, it never keeps up.
5. **Supported films sit at bulk Tg by thickness** (fig. a; revised by result 15: not by energy).
   - On any rough substrate with ε_ps ≥ 0.78, film − bulk point estimates are within ≈ 0.01 from 17σ down to 5σ. The resolution behind that varies:
     - ε 0.78 at 5σ (48 seeds): −0.009 ± 0.014; at 17σ (6 seeds): −0.007 ± 0.012;
     - ε 0.78 at 8σ (6 seeds): −0.002 ± 0.025;
     - ε 1.3–2.0 at 5–8σ (6 seeds): ± 0.04–0.05, the size of the whole free-surface effect (redone with 30 seeds in Phase 31, result 18);
     - plus the fit-method band of ≈ ±0.015 (Methods). At 5σ the sign depends on the fit method (−0.021 to +0.004).
   - At 17σ free films are also within ≈ 0.01 of bulk (−0.010 ± 0.008), so the substrate has little to recover there.
   - Free films of the same thickness are 0.04–0.055 lower.
   - Stronger adsorption gives no measurable film-level gain *by thickness* (with 30 seeds: +0.011 ± 0.025 at ε 2.0). By energy it does: +0.035 (result 18).
   - No film is resolved above bulk. The highest estimates are +0.007 ± 0.010 (sites ε 3) and +0.003 ± 0.009 (sites ε 6) with 30 seeds (result 8); with a T ≤ 0.9 hinge the ε 6 film reaches +0.020 ± 0.011, so "not above bulk" holds only within the fit-method band.
6. **Annealing cannot shift Tg in this model** (fig. e, f).
   - Holding at 0.52 (≈ 0.05 above Tg) for 4000τ grows the ε_ps = 0.78 layer by 3 %. This leaves it denser and stiffer in the glass, but the growth is lost after a brief reheat (0 % kept after 0.80).
   - Stronger adsorption makes the layer permanent (bead residence 0.64 → 0.97; 75 % of growth kept at ε_ps = 2.0), but ordinary cooling then already fills it, and annealing adds only 0.1 %.
   - Room to grow and permanence exclude each other here.
7. **Longer chains don't change the picture** (Phase 19: N = 200 at h = 20, 6 seeds).
   - Film Tg relative to its own bulk: −0.009 (free), −0.005 (ε 0.78), −0.001 (ε 2.0), against −0.014 / −0.010 / −0.001 at N = 50.
   - The substrate-layer local Tg at ε 2.0 is +0.074 (N = 50: +0.067).
   - Chains stay adsorbed slightly more (0.98 vs 0.96 at ε 0.78), but first-layer beads swap at the same rate (0.66 vs 0.64 retained).
   - Annealing still grows the ε 0.78 layer (+0.023 beads/σ²), and a reheat to 0.80 still erases it.
   - Caveat: the largest chain scales (n > 100) were not fully relaxed in the 60000τ equilibration; the local quantities above relax far faster.
8. **Specific strong sites stiffen the layer, but annealing still leaves no trace** (Phase 20: 64 of 512 top-layer atoms with ε_site 3 or 6, on the ε 0.78 substrate).
   - The substrate-layer local Tg is +0.025 above the plain substrate (paired, 5–6/6 seeds), and first-layer beads stay longer (0.64 → 0.83 retained after 4000τ at 0.52).
   - The sites fill in the melt, so annealing adds only weak background contacts (+0.019), and the 0.80 reheat erases them.
   - At h ≈ 5σ, 6 seeds hinted at a film Tg +0.017 above bulk. Phase 21 tested this with 30 seeds per substrate, 18 bulk seeds, and a pre-declared rule:
     - ε_site 6: +0.003 ± 0.009, 95 % [−0.014, +0.021]; pooled curve +0.000 [−0.012, +0.012];
     - ε_site 3: +0.007 ± 0.010;
     - plain substrate: −0.004 ± 0.009;
     - free-standing: −0.050 ± 0.007.
   - So the hint was noise: the 24 new seeds average −0.001. The sites don't measurably beat the plain substrate at film level either (+0.008 ± 0.011).

9. **Irreversible grafting removes the trade-off, but Tg still doesn't move** (Phase 22: 30 seeds of 5σ films; 256 or 64 sites, each forming one permanent bond to a bead).
   - With every site grafted, the film Tg is unchanged from the plain substrate: −0.003 ± 0.013 (256 sites), −0.004 ± 0.012 (64 sites).
   - With slow, thermally activated grafting, an anneal at 0.52 raises grafting from 31 % to 51 % of the sites, and a reheat to 0.80 keeps it all. After that reheat the annealed film's Tg equals the un-annealed one's (+0.000 ± 0.010), and its substrate layer is only marginally stiffer (+0.008 ± 0.007).
   - Fitting Tg straight through the anneal gave a spurious −0.026 in the substrate layer: the anneal leaves a step in the cooling curve. Only the reheat measures the annealed glass correctly.

10. **A thick frozen layer doesn't help either** (Phase 23: 8σ films on the rough substrate, 12 seeds; every bead below d = 1.35, 2.5 or 4σ frozen after the melt relax).
   - The mobile film's Tg relative to the same film with nothing frozen: +0.007 ± 0.012, +0.000 ± 0.009 and +0.013 ± 0.010. At d = 4σ it is +0.001 relative to bulk.
   - Next to the frozen layer, bead rattling is ≈ 40 % smaller at every temperature: a tighter cage, but no shift in where it freezes. Only the 1–3 % of beads lodged in the frozen surface are strongly slowed.

11. **The interface reaches 4–5σ in the α-relaxation, not ≈ 1σ** (Phase 24: 16.5σ films held at T = 0.47–0.70, 6 seeds; height-resolved self-intermediate scattering at q = 7.1).
   - Next to a 4σ frozen layer, τα is 13× the interior value 1.25σ away and 1.5× at 4σ (T = 0.47).
   - The decay length grows on cooling: 0.53, 0.78, 1.04, 1.30 and 1.48σ at T = 0.70, 0.60, 0.55, 0.50 and 0.47.
   - The bare crystal does nearly the same: a 4–5σ reach near Tg, ≈ 3–4× weaker at 0.75σ. That layer is still aging (τα doubles in 1000τ at ≤ 0.50), so its numbers are lower bounds.
   - In the same runs, the 1τ rattle (Debye–Waller) probe differs from the interior by > 1.2× only within ≈ 1σ.
   - Mapped onto the interior's τα(T) curve, the slowing is a local Tg rise of +0.040 [+0.038, +0.043] averaged over the first 3σ next to the frozen layer (+0.030 next to the crystal).
   - A crude additive model (post hoc) offered an explanation for why Phase 23 saw no film-Tg rise; Phases 25–26 later rejected it (result 13), so Phase 23's null remains unexplained. Freezing 4σ adds this slow wall but halves the mobile film, so the fast surface layer takes up twice the share: predicted +0.001 ± 0.008, measured +0.013 ± 0.010. At equal mobile thickness the model predicts +0.018 ± 0.007 for a 5σ film, tested in result 12.

12. **Adding a frozen layer without thinning the film gains at most ≈ +0.02** (Phase 25: 48 films of h = 9.5 with exactly their lowest 2650 beads frozen, leaving 4600 mobile beads, the mass of a 5σ film; vs 48 plain 5σ films and 18 bulk seeds).
   - Mobile thickness matches the controls within 0.5 %. The frozen cut sits at 3.92 ± 0.02σ.
   - Film Tg on the frozen layer − on the plain crystal: +0.005 ± 0.008, 95 % [−0.011, +0.021] (pooled curves +0.002 [−0.012, +0.018]). Relative to bulk: −0.004 [−0.015, +0.007].
   - The predicted +0.018 is not excluded (1.6σ), but neither is zero. The additive model misses Phase 23 low and Phase 25 high by ≈ 1.5σ each, so it carries no more information than the data.
   - Seed-to-seed scatter is only slightly smaller on the frozen layer (sd ratio 0.81 [0.61, 1.08]).

13. **Thinner, the free surface wins even on a frozen layer** (Phase 26: 3050 mobile beads, ≈ 3.8σ, on 4200 frozen beads, vs the same mass on the plain crystal; 48 vs 48 seeds).
   - Film Tg on the frozen layer − bulk: −0.015 [−0.031, −0.000] per seed and −0.028 [−0.038, −0.010] pooled. It is resolved below bulk, and −0.011 [−0.029, +0.006] relative to the 5σ film on the same layer.
   - The additive model's gain (+0.018 at 5σ, +0.022 at 3.8σ) is rejected against Phases 25–26 jointly (χ² 16.8, 2 dof, p < 0.001). Joint under − plain: −0.004 [−0.018, +0.010].
   - On the bare ε 0.78 crystal, 3σ films always dewet and 6 of 48 4σ films did. The surviving 3.8σ films have unusually broad, ragged cooling curves (per-seed sd 0.087; per-seed +0.020 vs pooled 0.000 relative to bulk), so their Tg and the under − plain difference (−0.036 per seed) are not reliable. The frozen polymer layer keeps the same mass continuous in 48 of 48 seeds.

14. **Thickness and energy disagree about thin films** (Phase 27: the Phase 26 coolings and 18 bulk seeds rerun bit for bit, with snapshots and potential energy per bead).
   - No film that stayed continuous ever opened a hole (0 of 90). The substrate layer (23 → 32 % of the beads within 1σ of the crystal on cooling) fills alike in all seeds.
   - The ragged thickness Tg of the 3.8σ plain films is partly low signal-to-noise (hinge SNR 13, vs 20 at 5σ and 38 in bulk), plus extra scatter on the bare crystal that remains unexplained.
   - Energy Tg per seed has sd 0.014–0.016, against 0.05–0.09 for thickness. With it, film on frozen layer − on crystal = **+0.008 [+0.001, +0.014]**, a third of the additive model's value. On its own this is only suggestive: it is one of ≈ 10 comparisons in the phase, the pooled interval touches 0 ([+0.000, +0.016]), and the two arms differ in interface chemistry (mobile beads touch ε = 1 frozen polymer in one, the ε 0.78 crystal in the other), which changes the energy curve for reasons other than Tg. Phase 28 replicated the sign and size at 5σ in independent films (+0.0095 [+0.005, +0.014], result 15).
   - Energy film − bulk: −0.049 (crystal) and −0.042 (frozen layer), both tightly resolved. Thickness pooled: 0.000 and −0.028.
   - In bulk, energy Tg is 0.032 below volume Tg (0.431 vs 0.463), so only same-observable shifts compare. A film's energy also weights its surface beads differently from its thickness.

15. **By energy, no film reaches bulk Tg; relative effects are robust** (Phase 28: 180 bit-for-bit reruns of free and rough ε 0.78 films at 17σ/8σ/5σ, Phase 25's 5σ frozen-layer films and 18 bulk seeds, with PE per bead, a pair-energy split and PE in 1σ slabs; 150/150 reproduced exactly).
   - Film − bulk, energy (thickness): rough −0.012 (−0.009) at 17σ, −0.020 (−0.011) at 8σ, −0.039 (−0.009) at 5σ; free −0.029 (−0.014), −0.061 (−0.034), −0.106 (−0.050). Energy per-seed sd 0.005–0.012.
   - Fit-method sign rule (5 fitting recipes must agree): every energy shift is below bulk under all five; the thickness shift of the 5σ supported film is not (−0.021 to +0.004), so thickness left it unresolved rather than "at bulk".
   - Substrate effect rough − free, energy (thickness): +0.068 (+0.048) at 5σ, +0.040 (+0.022) at 8σ, +0.017 (+0.005) at 17σ.
   - Frozen layer − crystal at 5σ, energy: +0.0095 [+0.005, +0.014]. This replicates Phase 27's +0.008 in independent films.
   - The polymer–substrate energy is not the cause: pair-only PE gives the same or larger deficits.
   - For supported 17σ films the energy deficit is in the outer 3σ under the free surface (−0.049) with the interior near bulk (−0.008); post hoc, since the pre-declared single-slab statistic was confounded by film contraction.
   - Film interiors also sit slightly below bulk by energy (−0.008 supported, −0.020 free), which could be a long surface reach or a bias in the single-melt bulk reference.

16. **The bulk reference is sound** (Phase 29: 16 independent N = 50 melts built with the Phase 1 protocol, 2 fixed-area coolings each).
   - New − old bulk Tg: volume −0.0039 [−0.0086, +0.0007], energy −0.0018 [−0.0047, +0.0011]; all five fit methods give the same sign. New reference: 0.4589 ± 0.0012 (volume), 0.4292 ± 0.0009 (energy).
   - No melt-to-melt variance (ANOVA p 0.42 / 0.59); the single-melt scatter was not an underestimate.
   - Re-referenced, Phase 28's shifts move toward zero by ≤ 0.004; every energy shift stays resolved below bulk. The supported 17σ film's interior is at bulk by energy (−0.003).

17. **The 5σ results survive 3.3× slower cooling** (Phase 30: rough ε 0.78 and free h6 films, seeds 7–30, and the 16 Phase 29 bulk melts at q = 3e-4, paired with their q = 1e-3 runs).
   - Bulk Tg: −0.006 (volume), −0.004 (energy), both resolved.
   - Free − bulk by energy: −0.104 → −0.112 (change −0.008 [−0.013, −0.003]); by thickness −0.048 → −0.052.
   - Rough − free by energy: +0.068 → +0.074 (change +0.006 [−0.003, +0.014]); the substrate effect is rate-stable.
   - Rough − bulk by energy: −0.036 → −0.038, all five fit methods below 0. By thickness: +0.000 → −0.014, unresolved.

18. **Stronger adsorption lifts 5σ films to bulk Tg by energy, through the adsorbed layer** (Phase 31: h6 films at ε_ps 1.3 and 2.0, 30 seeds each, paired by seed with ε 0.78; 12/12 reruns of Phase 17 bit-identical).
   - Gain over ε 0.78, total energy: +0.035 [+0.030, +0.040] (ε 1.3), +0.037 [+0.028, +0.045] (ε 2.0). Polymer–polymer energy: +0.023 / +0.034. Thickness: −0.003 / +0.011, half-width 0.025.
   - Film − bulk by total energy: −0.002 (ε 1.3), +0.000 ± 0.007 (ε 2.0); by polymer–polymer energy −0.021 / −0.011. No film is above bulk.
   - Post hoc, by 1σ slab: the adsorbed region (first 2σ, ≈ ⅓ of the beads) gains +0.06–0.07 in energy Tg; the film body gains −0.002 (ε 1.3) and +0.017 (ε 2.0).

19. **Box size doesn't change film Tg; it does change 4σ stability** (Phase 32: new 60 × 60σ² films, h6 rough ε 0.78 and free, seeds 1–8; h4 rough, seeds 1–12; compared with the 30σ films of Phases 27–28).
   - Tg(60) − Tg(30) by energy: h6 rough +0.001 [−0.005, +0.007], h6 free +0.000 [−0.004, +0.004], continuous h4 −0.004 [−0.011, +0.003]. By thickness: −0.002 ± 0.019 (rough), +0.002 ± 0.056 (free).
   - Substrate effect (rough − free) by energy: +0.068 vs +0.067, change +0.001 [−0.006, +0.008]. Per-run energy sd ratio 60/30: 0.56 (rough), 0.48 (free), as expected for 4× the beads.
   - 4σ films dewet in 5 of 12 at 60σ vs 6 of 48 at 30σ (Fisher p = 0.033).

20. **The energy deficit is a ≈ 3σ free-surface gradient** (Phase 33: 90 bit-for-bit reruns of Phase 28's free and rough ε 0.78 films at 17σ/8σ/5σ with per-bead z and PE; layers by bead count; post hoc pooled-curve fits, bootstrap 95 %).
   - Layers 1–2σ and 2–3σ below a free surface: −0.04 to −0.09 vs bulk in every free and rough film. Rough − free at the same depth is within the intervals at 17σ and 8σ (−0.023 to +0.009), and +0.04 at 5σ.
   - The outermost 1σ shows no energy kink (slope step 0.1–0.3 × bulk), so it has no energy Tg in 0.3–0.7.
   - Interiors: rough 17σ −0.003 [−0.011, +0.005], rough 8σ −0.005; free 17σ −0.012 [−0.018, −0.009], free 8σ −0.033. At matched depth (3–8.5σ below the free surface) rough films are also −0.011, so the free interior's deficit is a depth effect. Layer next to the crystal: +0.025 to +0.037 (resolved); the next layer is at bulk except at 5σ.
   - The pre-declared per-run statistics failed (2 of 7 predictions pass): the outer layer can't be fitted, inner layers are too noisy per run, and tracked beads labelled at T = 0.80 carry a selection artefact.

21. **The layer profile replicates on fresh films** (Phase 34: 12 new 17σ films and 24 unused 5σ films, rough ε 0.78 and free; Phase 33's pooled method pre-declared; 7 of 8 predictions pass).
   - 1–3σ below the free surface: −0.049 to −0.103. Outer 1σ: slope step 0.02–0.34 × bulk. Rough 17σ interior −0.002 [−0.008, +0.004].
   - Rough − free at 17σ: −0.008 / −0.009 (intervals include 0). Matched depth 3–8.5σ: +0.000 [−0.010, +0.009]. At 5σ: +0.054 / +0.037 (resolved).
   - The layer touching the crystal (failed prediction at 5σ): +0.019 (17σ), +0.007 (5σ). Phases 33 + 34 combined: +0.026 [+0.009, +0.038] and +0.016 [+0.001, +0.027]. The second layer differs between the two run sets by more than the bootstrap allows.

22. **Dynamic local Tg: the surface reaches ≈ 5σ by motion** (Phase 35: 54 isothermal runs, 17σ films seeds 1–6, free and rough ε 0.78, T 0.40–0.53; in-plane Fs by bead-count layer; dynamic Tg where τα = 100τ; 4 of 6 predictions pass, the 2 failures because the 1–2σ layer crosses below the 0.40 grid floor).
   - Interiors 0.456 [0.455, 0.457] (free) / 0.459 [0.456, 0.461] (rough), matching Phase 24's VFT (≈ 0.46).
   - Outer 1σ: τα ≈ 5τ at 0.40, so it never arrests on the grid; this is why it has no energy kink.
   - Shift vs interior: 1–2σ ≈ −0.066 (post hoc extrapolation), 2–3σ −0.037 / −0.039, 3–4σ −0.019 / −0.023, 4–5σ −0.008 / −0.013 (free / rough). Energy (Phase 34) was −0.05 to −0.07 at 1–3σ and ≈ bulk beyond 3σ.
   - Rough − free within 0.003 at every depth.
   - Crystal side: S1 +0.053 [+0.050, +0.057], S2 +0.018. S1 τα still grows by 1.5–1.8× between the two time origins, so +0.053 is a lower bound.

23. **Dynamic local Tg in 5σ films** (Phase 36: 132 isothermal runs on 12 films per type, free and rough ε 0.78, T 0.37–0.53, plus 12 runs at 17σ, T 0.37; 7 predictions, 4 pass outright, 2 pass by a below-grid bound, 1 fails narrowly).
   - 17σ 1–2σ layer, measured at 0.37: −0.067 (free) / −0.068 (rough), confirming Phase 35's extrapolated −0.066.
   - Free 5σ: centre −0.081 [−0.083, −0.080]; 1–2σ and whole film below 0.37 (post hoc extrapolation 0.362 and 0.348, i.e. −0.094 and −0.108 vs the 17σ interior). The 1–2σ layer is ≈ 0.03 faster than in a 17σ film.
   - Rough 5σ: whole film 0.420 (−0.039), 1–2σ 0.391 (= 17σ), centre −0.032, S2 −0.001 (17σ: +0.018), S1 +0.046 (17σ: +0.053).
   - Rough − free at 5σ: > +0.021 at 1–2σ and > +0.050 for the whole film (extrapolated +0.029 / +0.072).
24. **N = 1000 bulk melts: Tg +0.005 over N = 50** (Phase 37: 4 independent melts of 64 × 1000 beads, 40000τ of MD with double-bridging bond swaps, 2 fixed-area coolings each, vs Phase 29's 16 N = 50 melts; 3 of 4 predictions pass).
   - Swaps: 78 accepted per chain; topology intact in all 36 snapshots. MSID flat at ≈ 1.84 from n ≈ 40 to 1000.
   - Not fully validated: MSID at n 15–50 is 3–10 % above the N = 100 melt and was still falling ≈ 0.5 % per 5000τ (pre-declared V2 and V3 fail; part of the gap at n > 50 is the short reference's chain ends).
   - Bulk Tg N1000 − N50: volume +0.0051 [−0.0001, +0.0103], energy +0.0052 [+0.0004, +0.0100], all 5 fit methods positive; density at 0.79 +0.36 %. Consistent with Flory–Fox.
25. **N = 1000 films: no change in 5σ film Tg** (Phase 38: 8 N = 1000 films of 18 chains, 60σ box, swap-equilibrated between walls for 40000τ, each cooled free and on rough ε 0.78, vs Phase 32's N = 50 films; 5 of 6 predictions pass).
   - Energy Tg N1000 − N50: rough −0.0019 [−0.0077, +0.0039], free −0.0033 [−0.0066, +0.0001]; all methods ≤ 0. Thickness n.s.
   - Substrate effect (rough − free, energy) +0.0695 vs +0.0681: change +0.0014 [−0.0039, +0.0070].
   - Not pre-declared: per-film sd 2–4× smaller at N = 1000; film − bulk at matched N ≈ 0.007 larger (≈ 2 SE).
   - Equilibration: mid-range MSID 11 % above the N = 50 films (V2 fails), stationary within noise.
26. **Long chains don't keep annealed adsorption** (Phase 39: 8 N = 1000 films (Phase 38) and 8 N = 50 films (Phase 32), rough ε 0.78, held 10⁴τ at 0.52 during cooling, then cycled 0.2 → 0.80 → 0.2, vs unannealed copies; 4 of 5 predictions pass, the main hypothesis fails as forecast).
   - Annealed excess in the first layer at 0.47: +0.028 ± 0.002 (N1000), +0.030 ± 0.004 (N50), 8/8 each; after the cycle −0.000 / −0.001 (−1 % / −4 % kept).
   - Over 10⁴τ at 0.52 every N1000 chain stays in contact (N50: 0.95), but half the layer's beads are replaced at both lengths (0.52 vs 0.50 remain).
   - Recool energy Tg ann − ref: N1000 −0.000 ± 0.003; N50 −0.006 ± 0.002 (not pre-declared, unexplained).
27. **Below 4σ on ε 1.3, films rise above bulk by energy** (Phase 40: 24 new 2.7σ films and 24 Phase 26 3.4σ films on rough ε_ps 1.3, 30σ box, vs Phase 31's 5σ films and Phase 29 bulk; 8 + 8 free-standing films as a rupture check; 3 of 7 predictions pass, the 4 failures all in the same direction).
   - Energy Tg − bulk: 3.4σ +0.021 [+0.012, +0.031], 2.7σ +0.039 [+0.029, +0.048]; pooled the same; all 5 methods > 0. Both meet the Phase 21 above-bulk rule.
   - Pair energy (polymer only): −0.006 and +0.010, not resolved. Thickness: +0.008 and +0.025 (2.7σ: pooled lower bound 0.000).
   - Paired ε 1.3 − ε 0.78 at 3.4σ: +0.070 (21/21), twice the 5σ gain.
   - Post hoc regions: adsorbed layer +0.07–0.09 at every thickness; its share of the film rises from ⅓ (5σ) to ½ (3.4σ) and ⅔ (2.7σ); the rest of the 3.4σ film is −0.09.
   - Free-standing films at 2.7–3.4σ rupture at T = 1 (16/16).
28. **The above-bulk thin films are robust; by motion the adsorbed bead layer is frozen and the rest is at bulk** (Phase 41: 16 fresh films in a 60σ box, 24 slow coolings at q 3e-4, 48 ε 2.0 coolings, 72 isothermal τα runs; 3 of 6 predictions pass, a 4th by bound).
   - 60σ box, fresh builds (8 each, all continuous): energy Tg − bulk 2.7σ +0.045 [+0.036, +0.055], 3.4σ +0.018 [+0.010, +0.026]; L60 − L30 +0.007 and −0.003.
   - ε 2.0 − ε 1.3, paired: +0.002 at both thicknesses (the layer is saturated).
   - q 3e-4: bulk −0.004, films +0.024 (2.7σ) and +0.004 (3.4σ), so film − bulk becomes +0.061 and +0.029. The 2.7σ widening (+0.028 [+0.011, +0.045]) is unexpected and not replicated.
   - Dynamic Tg (τα = 100τ, bead-count regions, vs the 17σ interior 0.459): the bottom bead layer is above the 0.58 grid ceiling (Fs(500τ) ≈ 0.55 at 0.58), ≥ +0.12; the rest −0.007 [−0.014, −0.001] (2.7σ) and −0.016 [−0.020, −0.013] (3.4σ); the whole film +0.094 and +0.056, set by the frozen 30–40 % share.

29. **Reversible bonds remember an anneal by their relaxation time, but the layer doesn't follow** (Phase 42: 6σ films on rough ε 0.78 with 256 sites, one bond per site and per bead, T-independent on/off rates; plain LJ and 5 bonded arms (K = p_on/p_off 1 or 5, lifetime 1600–21600τ), annealed 4000τ at 0.52 or not, then cycled 0.2 → 0.80 → 0.2; 8 seeds, 96 runs; 4 of 6 predictions pass).
   - Bond excess at 0.47 before and after the reheat matches a first-order kinetic model in every arm with no fitted parameter (within 0.005 per σ², kept fraction within 3 points where there is an excess).
   - Memory is set by 1/(k_on + k_off): K1 at 5400τ and K5 at 21600τ keep 64 % and 65 %; at the same 5400τ lifetime K1 keeps +0.045 per σ² more bonds than K5 (8/8).
   - First-layer beads: annealing adds +0.022 (LJ) to +0.047 per σ² in every arm (8/8), but after the reheat only K5 21600τ keeps a resolved part (37 % [27, 47]); K1 21600τ keeps 87 % of its extra bonds and 4 % of its extra beads.
   - Recool energy Tg ann − ref within ±0.004 in 5 arms; K1 1600τ −0.017 ± 0.006, traced to its reference runs (0.401 vs 0.389–0.395 elsewhere).

30. **Adsorbed and free interfaces have opposite rate signatures** (Phase 43: 2.7/3.4/5σ films on rough ε 1.3, 5σ free films and 12 bulk melts, 12 seeds each, q 3e-3 → 1e-4, all at dt 0.01; 240 runs; 6 of 6 predictions pass).
   - Per decade slower cooling, film − bulk energy Tg changes by +0.023 [+0.009, +0.035] (2.7σ), +0.020 (3.4σ), −0.002 (5σ supported) and −0.008 [−0.014, −0.003] (5σ free); bulk Tg −0.0095 per decade.
   - At q 1e-4 the 2.7σ film is +0.070 above bulk, and by polymer-only pair energy +0.034 [+0.022, +0.046] (post hoc; at 1e-3 it is +0.006, unresolved).
   - The thin films' own Tg rises on slower cooling. There is no PE jump and no epitaxial registry. The polymer–substrate energy deepens by 5 % at 0.2, so the layer keeps binding after the bulk has fallen out of equilibrium. The film's transition is broad, so no lab-rate number is extrapolated.

31. **The ZDS thermodynamic/dynamic split reproduces at h ≥ 5σ; the thinner rise is half substrate term** (Phase 44: films 2.7–8σ on rough ε 0.5 / 0.78 / 1.0 / 1.3 / 2.0, 12 seeds each, q 1e-3, dt 0.01, plus free 8σ; τα of 5σ films on each ε, 6 seeds × 7 T, dt 0.005; 390 runs; 6 of 8 predictions pass).
   - Energy Tg, thinnest continuous film − 8σ, by total PE / by U_int (= PE − E_ps/2, the substrate term removed): ε 0.5 −0.021 / −0.021; 0.78 −0.023 / −0.028; 1.0 −0.008 / −0.025; 1.3 +0.044 / +0.016 [+0.002, +0.030]; 2.0 +0.058 / +0.029 [+0.009, +0.048]. Polymer-pair energy agrees with U_int within 0.004.
   - At 5σ − 8σ, U_int falls at every ε (−0.021 at ε 0.5 to −0.005 at 2.0, post hoc): U_int vs thickness is non-monotonic on sticky crystals, falling to 5σ and rising below ≈ 4σ.
   - Dynamic Tg of 5σ films (τα = 100τ) − 17σ interior: whole film < −0.06 / −0.038 / −0.017 / +0.010 / +0.055 for ε 0.5 → 2.0. Beads above the first bead/σ²: < −0.06, −0.054, −0.040, −0.024, −0.005 (no cloaking; span 0.035 over ε 1.0–2.0 against ≤ 0.010 predicted).
   - At 5σ on ε 1.3 and 2.0 the dynamic Tg is above the interior while U_int is below bulk, as ZDS found.
   - Dewetting limits: 2.7σ and 3.4σ dewet on ε 0.5, 2.7σ on ε 0.78, and 2.7σ in 6 of 12 films on ε 1.0.

32. **The annealed excess is lost by one thermally activated desorption process** (Phase 45: 5σ films on rough ε 0.78 and 1.0, 16 seeds, annealed 4000τ at 0.52 or not, heated 0.2 → 1.2 at q 1e-2 / 3e-3 / 1e-3 / 3e-4; first-layer residence at T 0.7–1.2 on ε 0.78 / 1.3 / 2.0, 4 seeds; 136 runs; 6 of 7 predictions pass).
   - Annealed excess +0.026 (ε 0.78) and +0.041 (ε 1.0) beads/σ², 16/16 positive.
   - T_d (ε 0.78): 0.805, 0.684, 0.622, 0.553 at q 1e-2 → 3e-4 (shift +0.252 [+0.208, +0.297]); ε 1.0 higher by 0.08–0.12 at every rate.
   - Kissinger E_a 4.95 [4.05, 5.91] (ε 0.78), 5.56 [5.16, 5.99] (ε 1.0); residence Arrhenius E_a 4.41 (ε 0.78), 5.17 (ε 1.3); ratio 1.12 at ε 0.78.
   - ε 2.0 residence exceeds 1000τ below T 1.1, so its E_a is not measurable as pre-declared (2-point post hoc 8.3).
   - Post hoc: the excess grows by 20–35 % on heating before it drops.

33. **Graft length barely moves film Tg; only a frozen, interpenetrating brush raises it, and not above bulk by internal energy** (Phase 47: N = 50 film, h6 amount, over end-tethered brushes N_g 10 / 20 / 50 / 100 at constant grafted mass σ_g·N_g = 2, rough ε 0.78 crystal, brush mobile or frozen in its T = 1 melt, plus no-brush control; 12 seeds, q 1e-3, dt 0.01; 48 equilibrations + 108 coolings; 3 of 5 predictions pass).
   - Overlap of brush and film rises 0.46 → 0.70 → 0.98 → 1.00 with N_g; the short dense brush lifts the film off the crystal (0.09 vs 0.70 contacting beads/σ²).
   - Mobile brushes vs control (film PE): −0.007, −0.002, −0.002, +0.007, none resolved; N_g 100 − N_g 10 = +0.014 [+0.004, +0.025] (comparison with an experimental graft-length trend withdrawn 2026-11-26: unverified). By U_f the short brush lowers Tg (−0.015 [−0.028, −0.002]).
   - Frozen − mobile, paired: +0.023 to +0.050 by film PE (G3 failed), and +0.018 to +0.035 by film-internal U_f, resolved at every N_g. So, unlike a frozen flat layer (Phase 23), frozen chains inside the film slow it.
   - Frozen N_g 100 is above bulk by PE (+0.021 [+0.005, +0.038], G4 failed), but not by U_f (−0.008 [−0.025, +0.009]) or E_ff: the "above bulk" is the film–brush interaction term, as in Phase 44.
   - Control reproduces Phase 44's h6 ε 0.78 to +0.0000.

34. **Thick-film layers do not transfer to thin films; strings carry the substrate's reach** (Phase 48: analysis only, Phases 43–44 slab files and dumps; 1 of 9 predictions pass).
   - Layer-transfer model (B1, B2, T1, T2 from 5σ films at the same ε and q, bulk interior): 5σ in-sample +0.007 to +0.013 (A1 failed). 3.4σ: +0.024, +0.037, +0.022, −0.003 (ε 0.78, 1.0, 1.3, 2.0). 2.7σ: +0.032, +0.022, −0.009 (ε 1.0, 1.3, 2.0). MAE 0.021 vs 0.025 for a thickness-independent shift (A3 failed). Rate slope: model ≈ 0 vs measured +0.024 per decade (A5 failed).
   - Post hoc, layer by layer: in 2.7–3.4σ films on ε ≤ 1.3, B1 freezes 0.01–0.03 and B2 0.03–0.07 lower than in 5σ films; not on ε 2.0. At 2.7σ on ε 1.3, B2 goes from −0.049 (q 3e-3) to +0.019 (1e-4), and the model error from +0.027 to −0.001.
   - Strings, as registered ("rest" above S1): dominated by surface beads; L* nearly ε-independent (B1 failed). Overall r(ln τα, L*/T) = 0.86 (B2 passed); t*/τα 0.07–2.6 (B3 failed).
   - Post hoc, by height band: in S3 at T 0.46, L* 1.30 → 1.52 and τα 12 → 416τ from ε 0.5 to 2.0. S2 + S3 over all ε and T: ln τα = A + 4.9 L*/T, r 0.95, no ε-ordered residual. The top band follows a flat relation of its own.
   - Post hoc, connectivity: beads on S1-anchored chains look 2–20× slower than free-chain beads, but only 0.85–1.7× at matched height.

35. **Smooth strongly attractive walls: no above-bulk thin film, but the same reach** (Phase 49: 9-3 walls ε_w 2.0 / 3.70 / 6.36 calibrated to rough ε 0.78 / 1.3 / 2.0 by E_ad per area at T = 1, within 1 %; h3/h4/h6 × 12 seeds, q 1e-3, dt 0.01; h6 τα and strings by band, 6 seeds × 2 origins, T 0.40–0.58; 244 runs; 4 of 7 predictions pass).
   - Energy Tg − bulk (total PE), smooth vs rough. 5σ: −0.060 / −0.036, −0.038 / +0.000, −0.015 / −0.004. 3.4σ: −0.097 / −0.046, −0.058 / +0.016, −0.000 / +0.035. 2.7σ: dewets (ε_w 2.0, 12/12), −0.067 / +0.041, −0.009 / +0.056. By U_int the smooth 2.7σ films are −0.074 and −0.023.
   - S3 τα at T 0.46: 18.3, 79.5, 244.5τ (smooth) vs 31.7, 118.9, 416.1τ (rough). Ratio across the two strongest: 3.1 vs 3.5 (Q3 failed). Smooth S2 + S3 relative to the rough string line: mean residual −0.24, mean |res| 0.52 (Q4 failed narrowly).
   - First layer: fast on ε_w 2.0 (2.0τ at T 0.52), slow on 3.70 (13τ), arrested above 0.52 on 6.36 (Q2 failed). In-plane order ψ6 0.56 / 0.61 / 0.69 (smooth) vs 0.43 / 0.32 / 0.25 (rough): the strong smooth walls partly order the first layer.
   - Post hoc, Phase 48 layer-transfer model on smooth walls: over-predicts by +0.025 to +0.046 (0.00 for 3.4σ on 6.36).

36. **Films at experimental thickness sit at bulk** (Phase 50: rough ε 1.3; 16 / 32 / 64σ glass films, 12 / 8 / 6 films, h40 and h80 newly built; q 1e-3 and 1e-4, dt 0.01; whole-film energy Tg and 900-bead monolayer bands from each interface against the 64σ interior; 78 runs; 5 of 7 predictions pass).
   - Film − bulk (total PE): 16σ −0.002 / +0.002, 32σ −0.001 / +0.000, 64σ −0.001 / −0.001 (q 1e-3 / 1e-4); by U_int −0.001 to −0.004. 64σ interior − bulk +0.000 / −0.001. On slow cooling the rise is +0.072 at 2.6σ, +0.009 at 5–8σ, +0.002 at 16σ, 0 beyond.
   - Crystal side vs interior: +0.09 to +0.13, +0.05 to +0.08, +0.02 to +0.04 in monolayers 1–3; within 0.012 from the fourth on. Free side: −0.02 to −0.09 in monolayer 3, up to −0.03 in 4–6, within 0.007 beyond (outer two monolayers have no clean energy hinge). P3 failed at −0.011 vs ±0.010 (below the interior, not above). P4 failed because its 0.010 tolerance was below the band noise: crystal-side bands agree within their CIs (0.011–0.016), free-side bands are too noisy (0.024–0.042).
   - Per decade slower: crystal monolayers 1–3 +0.033 [+0.015, +0.055] (64σ), free monolayers 1–3 −0.015 / −0.034; whole 64σ film +0.000 [−0.004, +0.006].
   - Δ = a + J/n over 8–64σ: a −0.001; J ≈ 0 (q 1e-3), +0.075 [+0.023, +0.110] monolayers (q 1e-4, set by the 8σ film, so an upper estimate). At 18 / 40 / 80 nm with σ = 1 nm: +3.1 / +1.4 / +0.7 K; σ = 1.5 nm, 18 nm: +4.7 K.

## Interpretation and limits
- **The free-surface effect is reproduced in a very simple model.** A sticky, rough substrate creates a real slow layer that *compensates* for the free surface but does not *overcompensate*.
- **Reports of Tg above bulk** (e.g. P2VP on silica) and of annealing-dependent Tg in supported films likely need ingredients absent here:
  - very long, well-entangled chains whose adsorption keeps adding contacts over hours: tested up to N = 1000 here (Phases 37–39), with no effect, because bead contacts turn over regardless of chain length; contacts that are themselves long-lived (Phase 22's grafts) are what keeps an annealed layer, and reversible single bonds keep it only at dense coverage (Phase 42);
  - a substrate influence strong enough to beat the free surface: here immobile surfaces slow the α-relaxation over 4–5σ near Tg (Phase 24), yet a frozen layer changes film Tg by ≤ 0.01–0.02 whether it replaces part of the film (Phase 23) or is added beneath it (Phase 25). The slowing is real but barely reaches film Tg, and the additive mapping from local τα to film Tg fails (Phases 25–26), so why it doesn't is unexplained;
  - possibly directional interactions such as hydrogen bonding (LJ sites, single grafts and reversible single bonds with T-independent rates were tested here; the last remember an anneal in their bond count but mostly not in the layer's density);
  - or simply very thin films on a strongly adsorbing substrate, measured as a whole: below 4σ on ε 1.3 the adsorbed layer dominates and whole-film energy Tg is above bulk (Phase 40); by motion that layer is frozen while the polymer above it is at bulk (Phase 41).
- **Limits of this study:**
  - short chains for most results (N = 50; N = 200 at one thickness; N = 1000 for bulk and 5σ films, with mid-range chain statistics not fully equilibrated);
  - one cooling rate for most results (the 5σ results checked at a 3.3× slower rate in Phase 30);
  - an idealised frozen crystal substrate;
  - a 30 × 30σ² cross-section for most results (Tg checked at 60σ in Phase 32; dewetting is box-size dependent);
  - film-Tg resolution ≈ ±0.01 statistically (5σ films need ≈ 30 seeds for that: a single 5σ film's thickness Tg scatters by ±0.05), plus a fit-method band of ≈ ±0.015 on absolute thickness shifts;
  - local and film Tg values depend on the observable (thickness, energy, 1τ probes, α-relaxation), so only same-observable comparisons are quantitative.

## Method lessons
- Measure the reference the same way as the sample.
- Use ≥ 6 seeds before trusting a difference of 0.01–0.02: two early 3-seed effects vanished, and a 6-seed hint for 5σ films vanished at 30 seeds.
- Write the pass criteria before the data.
- Cross-check an observable with an independent one: a replicated result can still be misread.
- Look at the raw curves before trusting a fit near a discontinuity. An anneal leaves exactly such a step (Phase 22: a precise −0.026 that was pure artefact).
- A heat–cool cycle for Tg must reach well above Tg (≥ 0.8 here).
- Measure Tg with two observables. For thin films the thickness hinge is noisy (SNR ≈ 13 at 3.8σ) and the energy hinge is 3–6× tighter, but they disagree about the shift from bulk (Phase 27).
- Check that a thin film is still a film. 3σ KG films dewet on the bare crystal during the T = 1 relax, and a thickness-from-variance h(T) keeps producing a "Tg" anyway (Phase 26).
- Pre-declare how a value censored outside the grid is graded (as a bound). Phase 36's script printed FAIL for two predictions that the bounds satisfy, and grading them by the bound was a judgment made after the data.
- Check that the reference surface of an interface-relative layer is stationary in T before fitting the layer's Tg. At a weakly held, filling-in layer the half-density surface slides 0.24σ on cooling, and the layer window inherits a kink (Track D1: +0.16 → +0.005 in substrate-fixed bins).
- When pre-registering a crossing temperature, put the grid floor well below the most extreme expected value. Phase 35's 0.40 floor was just above the 1–2σ crossing, so two predictions could not be completed.
- Probe the relaxation that actually freezes. A 1τ Debye–Waller probe saw a ≈ 1σ interface. The α-relaxation in the same runs showed 4–5σ (Phase 24).
- Validate long-chain equilibration against a reference that is itself long. A short-chain melt's internal distances sag near n ≈ N because of its ends, so a fixed tolerance over n up to N_ref fails for the wrong reason; and a per-melt stationarity limit must exceed the per-melt noise (≈ 7 % at n ≥ 300 for 64 chains) (Phase 37).
- Separate chain anchoring from bead contact. "Chains stay adsorbed" (1.000 at N = 1000) and "the layer keeps its beads" (0.52) are different claims, and only the second decides whether an annealed layer survives (Phase 39).
- A film-average single-hinge Tg is not the bead-weighted mean of its regions' Tgs. It is pulled towards the region that freezes earliest and most sharply (Phases 31, 40: by +0.02–0.035), so "above bulk" for a layered film has to be read alongside region-resolved values.
- Replicate post hoc sub-region results on fresh runs. The bootstrap over one set of runs understated the set-to-set spread of 900-bead layer Tg (Phase 34: ±0.04 between sets).
- Before fitting a Tg to a sub-region, check that its curve has a slope step at all (Phase 33: the outer 1σ has 0.1–0.3 × bulk's, so the hinge returns grid edges). Fit sub-regions on pooled curves; per-run fits of ≈ 1000-bead layers scatter by ±0.05–0.1.
- Don't label beads by their position in a single snapshot and then follow them through the fit range: the selected beads are atypical and relax back, which mimics a transition at the label temperature (Phase 33).
- Don't define a layer by fixed spatial slabs in a film that contracts on cooling. Beads cross slab boundaries, so the slab's content changes with T and its "Tg" is a staircase artefact (Phase 28). Use count-weighted regions with a stable bead fraction, or tracked beads.
- Grade a whole-film dynamic Tg with the region make-up in mind. A pooled Fs of a film with a frozen fraction f crosses 1/e only when the mobile part has decayed well below it, so a 30 % frozen layer alone lifts the whole-film τα crossing by ≈ 0.06 (Phase 41). And a rule for values censored *above* the grid is needed as much as one below (Phases 36, 41).
- Track the quantity the hypothesis is about, not a proxy that should move with it. Phase 42's bond count kept 87 % of an annealed excess while the first-layer bead density kept 4 %: extra bonds formed on beads already in the layer.
- Size a pre-registered tolerance to the expected paired SE. Phase 42's ±0.010 Tg band at n = 8 (pair SD 0.015, 95 % half-width ≈ 0.013) failed on one arm whose reference set ran high.
- A larger timestep can leave Tg unchanged and still shift absolute levels. dt 0.01 vs 0.005 moved energy Tg by −0.002 (bulk and film) but raised PE and volume by 0.1–0.4 % at every T. From Phase 43 on (dt 0.01) only same-dt data are compared.
- When a film's Tg moves the "wrong" way with a control variable (here, up on slower cooling), check the raw curves for ordering before reading it as a glass-transition shift. Phase 43: no PE jump and no registry, but a broad transition whose hinge location follows a layer that keeps binding.
- Decompose an energy observable before comparing it with a study that may define it differently. Phase 44's "is it the substrate term?" split the answer in half, and a single total-PE comparison would have missed both halves.
- Match a literature comparison to the literature's range first, then extend. ZDS stop at 5σ; our disagreement with them lies entirely below that (Phase 44).
- Pre-declare what happens to a grade when a censored point removes an input, and make the script print it. Phase 45's grading block skipped silently because one of three activation energies was censored.
- Grade "above bulk" with the interaction term removed whenever a film shares an interface with something that changes between arms. Phase 47's G4 failed on film PE, where half the frozen-arm rise is film–brush pair energy, and passes on U_f. Phase 44 taught the same thing for the substrate; the primary observable should have been U_f from then on.

- Select "most mobile" particles within narrow height bands. A region-wide selection picks out its most mobile sub-region (here the free surface), so string lengths measured that way describe the surface, not the region (Phase 48).
- Check literature numbers against the papers before comparing with them. A graft-length trend quoted from memory (−5 to +20 K) did not survive checking (2026-11-26).
## Next steps (not started)
- **Thin films below 4σ on the bare crystal** (on ε 1.3 done in Phases 40–41): they are unstable at large size (Phases 26, 32). A plain-substrate Tg there needs a dewetting-resistant protocol (stronger adsorption or a shorter T = 1 relax), and a look at why the survivors' cooling curves are ragged.
- **Directional interactions** (hydrogen-bond-like), closer to P2VP on silica; isotropic sites (Phase 20), single grafts (Phase 22) and reversible single bonds with T-independent rates (Phase 42) are done. Next would be thermally activated rates at high coverage (PLAN, Phase 46).
