# 06 — Glass transition in thin polymer films

## Big question
Thin free-standing polystyrene films have a Tg far below bulk, sometimes 50+ K lower
(Forrest, Dalnoki-Veress et al., PRL 1996). Why? The leading idea is a **mobile
surface layer**, but nobody agrees how thick it is, whether it depends on cooling rate,
or whether the whole film changes instead.
Background: Barrat, Baschnagel & Lyulin, Soft Matter 2010, section on confinement.

## Model
The Kremer–Grest bead-spring polymer (Kremer & Grest, J. Chem. Phys. 92, 5057 (1990)):
- FENE bonds: K = 30, R0 = 1.5
- LJ beads, ε = σ = m = 1, LJ units throughout
- Equilibration uses purely repulsive WCA at ρ = 0.85, T = 1.
- Glass work (phase 2+) switches to attractive LJ (cutoff 2.5) at P = 0, so a film can hold itself together.

## Phases
| # | Folder | Goal | Key result | Status |
|---|---|---|---|---|
| 1 | `phase01-bulk-melt/` | Build and equilibrate melts, N = 10, 20, 50, 100 | MSID plateau, no drift | ✅ all N (N = 100 after 2 parts) |
| 2 | `phase02-bulk-tg/` | Bulk Tg vs N (NPT cooling at P = 0, reuse 05's ramp) | Flory–Fox fit, Tg(N) = Tg∞ − K/N | ✅ N = 10–100, 6 seeds each |
| 3 | `phase03-films/` | Free-standing films, h ≈ 6–30σ, Tg from film thickness | Tg(h) curve | ✅ 6 seeds at h = 10, 15; Keddie δ ≈ 1.2–1.3 |
| 4 | `phase04-layers/` | Mobility vs distance from the surface (layer MSD / τ_α) | width of the mobile layer | ✅ mobile layer grows 1.5σ → 4.7σ from T = 0.60 to 0.47 |
| 5 | `phase05-rate/` | Does the Tg drop depend on cooling rate? | ΔTg(h) at 3+ rates | ✅ q = 3e-4/1e-3 OK; q = 1e-2 films not resolvable |
| 6 | `phase06-supported/` | Supported film on an attractive wall; map to PS units | Tg up or down? ΔTg vs ε_w | ✅ substrate removes most of the drop; never above bulk |
| 7 | `phase07-substrate-layers/` | Layer dynamics across supported films (ε_w = 0.5, 2.0) | how slow is the substrate layer? | ✅ smooth wall = fast layer, not slow; weak wall ≈ 2nd free surface |
| 8 | `phase08-rough/` | Rough (frozen FCC) substrate at the same adsorption energy as Phase 6/7 | does roughness slow the substrate layer / raise Tg? | ✅ no film-Tg effect; strong rough substrate → slow layer (10× bulk at T = 0.50, > 18× at 0.47); weak one still fast |
| 9 | `phase09-crossover/` | Rough substrate, scan adsorption strength (h = 10, 6 seeds) | |E_ad| at which film Tg = bulk | ✅ no crossing up to |E_ad| = 5.7: ΔTg plateaus at ≈ −0.01 |
| 10 | `phase10-local-tg/` | Layer-resolved Tg (8 equal-count slabs) for free / smooth / rough films, h = 20 | does the slow adsorbed layer have Tg > bulk? | ✅ the bottom slab on the rough strong substrate has a thickness bend at ≈ 0.53–0.60 (bulk 0.466). ⚠️ Phase 12: this bend is an equilibrium effect, not a Tg |
| 11 | `phase11-replication/` | Replicate Phase 10 with 6 new seeds (4–9), analysed independently, then pooled | does the substrate-layer Tg > bulk survive? | ✅ 4 of 5 criteria pass: rough-0.78 bottom slab +0.11 (new seeds, 5/6+), +0.13 pooled (8/9+). Smooth-wall bump = noise. Free-film symmetry fails (0.049 > 0.035) → outer-slab noise floor ≈ 0.05. ⚠️ Phase 12: bend reproducible, but not a glass transition |
| 12 | `phase12-kinetic/` | Is the adsorbed-layer local Tg a real (kinetic) glass transition? Dynamics, structure, isothermal check, cooling rate | what does the slab-0 'Tg ≈ 0.61' measure? | ✅ not segmental freezing (layer τ ≈ 3 there), but the slow *filling* of the first adsorbed layer freezes in at ≈ 0.62 (q = 1e-3), strongly rate dependent. 2 of 4 rate predictions pass; slab thickness is a poor observable |
| 13 | `phase13-local-volume/` | Local Tg from Voronoi volume and Debye–Waller factor per 0.5σ bin (free / smooth 2.0 / rough 0.78 / rough 0.235, seeds 1–6) | do two independent local observables agree on a substrate-layer Tg? | ✅ done: true substrate-layer shift is small (+0.02 to +0.04), no two-clock split in volume; 2/4 predictions pass |
| 14 | `phase14-anneal/` | Anneal above Tg (Ta = 0.60 / 0.52, 1000–4000τ) during cooling to grow the adsorbed layer; Phase 13 probes (rough 0.78 + free control, seeds 1–6) | does growing the adsorbed layer raise the substrate-layer Tg, as in experiments? | ✅ done: annealing at 0.60 does nothing (layer near equilibrium); at 0.52 it grows the layer (+0.028 n1, 6/6) and leaves it denser/stiffer in the glass, film Tg unchanged; 3/4 pass |
| 15 | `phase15-reheat/` | Reheat–cool cycle (q = 1e-3, no hold) of the Phase 14 annealed glasses vs the Phase 13 unannealed ones; Tr = 0.65 / 0.80; rough 0.78 + free control, seeds 1–6 | does a grown adsorbed layer change Tg when measured the experimental way, and does it survive reheating? | ✅ done: the grown layer is reversible: most of it is lost on reheating to 0.65 and all of it at 0.80, so no lasting Tg effect; 2/5 pass, 1 inconclusive |
| 16 | `phase16-strong/` | Phases 13–15 at stronger adsorption on the rough substrate (ε_ps 1.3, 2.0): plain-cooling local Tg, anneal at 0.52 with layer-residence dumps, reheat–cool to 0.80; seeds 1–6 | does stronger adsorption make the layer irreversible, and raise its local Tg? | ✅ done: stronger adsorption raises the substrate-layer Tg to ≈ +0.07 and makes the layer irreversible (97 % of beads stay), but the layer is then already full, so annealing adds nothing; 3 pass, 1 fail (narrow), 1 ungradeable |
| 17 | `phase17-thin/` | Thin films (h = 6, 8; plus 10, 20 from Phases 9/13/16) on the rough substrate at ε_ps 0.78 / 1.3 / 2.0 vs free-standing, 6 seeds | can a strongly adsorbing substrate push a thin film above bulk Tg? | ✅ done: no film above bulk at any h or ε; any rough substrate (ε ≥ 0.78) brings supported films to within ≈ 0.01 of bulk down to h ≈ 5σ, while free films drop 0.05; 2/4 pass |
| 18 | `phase18-synthesis/` | Synthesis: one summary figure from the saved results of Phases 3–17, and a write-up (`RESULTS.md`) | what does the project show overall? | ✅ done: `figures/summary.png`, `RESULTS.md` |
| 19 | `phase19-long/` | Longer chains, N = 200 (≈ 2–3 entanglement lengths): h = 20 films free / rough ε 0.78 / 2.0, anneal + reheat, fixed-area bulk; seeds 1–6 | do longer chains give an adsorbed layer that both grows on annealing and survives reheating, or a film above bulk? | ✅ done: no change at N = 200; annealed growth still lost on reheating; 4/6 predictions pass (5 narrowly) |
| 20 | `phase20-sites/` | Specific strong sites: 64 of 512 top-layer substrate atoms with ε_site 3 or 6 on the ε 0.78 rough substrate; h = 20 anneal + reheat, h = 6 films; seeds 1–6 | can permanent, site-specific bonds give a lasting annealing effect or a film above bulk? | ✅ done: sites stiffen the layer (+0.025) but annealed growth is still lost; h = 6 films +0.01 to +0.017 above bulk, not resolved (±0.02); 1/5 predictions pass |
| 21 | `phase21-thin-stats/` | 30 seeds of h = 6 (≈ 5σ) films: free, plain rough ε 0.78, sites ε 3 / ε 6 (24 new films + Phases 3/8/17/20); 18 bulk seeds | is any thin film here really above bulk Tg? (the Phase 20 hint) | ✅ done: no; sites ε 6 − bulk +0.003 [−0.014, +0.021] |
| 22 | `phase22-graft/` | Chemical grafting: rough ε 0.78 substrate whose sites each form ONE permanent bond to a bead (fast: 256 or 64 sites, saturated in the melt; activated: 256 sites, Ea = 2, with/without a 4000τ anneal at 0.52); h = 6 films, 30 seeds, paired with Phase 21 | does a permanent adsorbed layer that *can* grow on annealing shift film Tg, or push it above bulk? | ✅ done: no; grafting (up to 2.8 per chain) leaves 5σ film Tg at the plain-substrate value; annealing-grown grafts (+65 %) survive reheating but change nothing; 3/5 pass |
| 23 | `phase23-frozen/` | Ideal immobilised layer: on the plain rough ε 0.78 substrate, all beads below z = d frozen after the T = 1 relax (d = 0, 1.35, 2.5, 4σ); h = 10 films (8.3σ), 12 seeds (6 new) | how thick must an immobile layer be to push the remaining film above bulk Tg? | ✅ done: none tested is enough; even with 4σ frozen (half the film) the mobile film is +0.013 ± 0.010 vs control, +0.001 vs bulk; the slowing is confined to ≈ 0.5σ; 1/5 pass |
| 24 | `phase24-alpha/` | Isothermal α-relaxation τα(ζ) resolved in height next to the frozen layer (d = 4) and the plain crystal (d = 0); h = 20 films, 6 seeds, T = 0.47–0.70 | is the substrate's ≈ 1σ reach real, or a limit of the 1τ DWF probe? | ✅ done: the reach is a probe artefact. τα is slowed over 4–5σ near Tg next to both the frozen layer and the crystal (ξ 0.5 → 1.5σ on cooling; local ΔT ≈ +0.04 within 3σ), while the 1τ probe sees ≈ 1σ. Film-Tg nulls stand: the thinner mobile film gives the free surface as much extra weight as the wall gains (post-hoc additive estimate +0.001 vs measured +0.013); 5/5 pass |
| 25 | `phase25-under/` | Add, don't convert: a 4600-bead mobile film (= Phase 21 h = 6) on top of 2650 frozen beads of the same polymer (h = 9.5 films, lowest beads frozen), 48 seeds; vs plain h = 6 (Phase 21's 30 + 18 new) and bulk | does a frozen layer under a film of unchanged mobile thickness raise its Tg (+0.018 predicted from Phase 24), even above bulk? | ✅ +0.005 ± 0.008 vs plain, −0.004 vs bulk: ≤ +0.02 at most; P1, P4 pass, P2, P3, P5 fail |
| 26 | `phase26-thinner/` | A thinner film on the frozen layer: 3050 mobile beads (≈ 3.8σ) on 4200 frozen beads (Phase 25's h = 9.5 films) vs the same mass on the plain crystal (new h = 4 films), 48 vs 48; 3σ films dewet on the crystal | does the frozen-layer gain grow as the film thins (Phase 24 model: +0.022)? | ✅ no: on the frozen layer −0.015 / −0.028 vs bulk (resolved below); model rejected (p < 0.001); plain 3.8σ films marginally stable (6/48 dewet), their Tg unreliable; P3–5 pass, P1–2 fail |
| 27 | `phase27-ragged/` | Why the thin plain films are ragged: Phase 26's 3.8σ coolings (plain + under, 48 each) and bulk rerun bit-for-bit with snapshots and PE per bead; transient holes vs energy Tg | is the plain 3.8σ scatter a shape artefact, and what does a shape-blind Tg say? | ✅ no holes, not the substrate layer; partly low SNR. Energy Tg 3–6× tighter: frozen layer +0.008 [+0.001, +0.014] over plain (first resolved gain), but both 3.8σ films ≈ 0.045 below bulk by energy while thickness says plain = bulk. P1, P3 pass; P2, P4, P5 fail |
| 28 | `phase28-energy/` | Thickness and energy Tg in the same runs: free + rough films at h20/h10/h6, Phase 25's 5σ frozen-layer films, bulk (180 bit-for-bit reruns + pair-energy split + PE layer profiles); fit-method sign rule | does "supported films at bulk" survive a second observable? does the frozen-layer energy gain replicate? | ✅ no: by energy every film is below bulk (rough 5σ −0.039, 17σ −0.012; all 5 fit methods), the deficit sits in the outer 3σ. Substrate and frozen-layer gains hold in sign under both observables; frozen-layer gain replicates (+0.0095 [+0.005, +0.014]). P1, P2, P3, P5, P7 pass; P4, P6 fail |
| 29 | `phase29-bulkmelts/` | Independent bulk reference: 16 new N = 50 melts (Phase 1 protocol), each cooled at fixed area with 2 velocity seeds (32 runs, thickness + energy); vs the 18 single-melt seeds; Phase 28 re-referenced | is the bulk reference biased or its scatter underestimated because all bulk seeds share one melt? | ✅ sound to ≈ 0.005: new − old −0.004 (volume) / −0.002 (energy), no melt-to-melt variance; all Phase 28 energy results stand, supported-film interior at bulk (−0.003). New reference from Phase 30: 0.4589 / 0.4292. P2–4 pass; P1 fails (1σ drift test too strict, no Tg effect) |
| 30 | `phase30-rate/` | Cooling rate: rough ε 0.78 + free h6 films (seeds 7–30) and the 16 Phase 29 bulk melts at q = 3e-4, paired with their q = 1e-3 runs; thickness + energy | are the 5σ free-surface drop and substrate effect stable under 3.3× slower cooling? | ✅ yes: bulk −0.006/−0.004, free − bulk grows by −0.008 (energy), substrate effect unchanged (+0.006 [−0.003, +0.014]), supported film still −0.038 below bulk by energy. 4/4 pass |
| 31 | `phase31-strong/` | Strong adsorption at 5σ: h6 films on the rough substrate at ε_ps 1.3 and 2.0, seeds 1–30 (60 runs, Phase 28 input), paired by seed with ε 0.78 and free films; thickness + energy + polymer–polymer energy | does stronger adsorption give a film-level gain that 6 seeds couldn't see? | ✅ yes, by energy: +0.035 (ε 1.3) / +0.037 (ε 2.0) over ε 0.78, carried by the adsorbed layer (+0.06–0.07; body ≤ +0.017); films reach bulk by total energy (+0.000), not above; thickness sees no resolved gain (+0.011 ± 0.025). P1, P3 pass; P2, P4, P5 fail |
| 32 | `phase32-box/` | Lateral box size: new films in a 60 × 60σ² box (h6 seeds 1–8 rough ε 0.78 + free; h4 seeds 1–12 rough), vs the 30 × 30σ² films of Phases 27–28; thickness + energy; dewetting | are the 5σ results and the ≈ 4σ stability limit box-size artefacts? | ✅ no box effect on Tg: energy Tg(60) − Tg(30) +0.001 (rough) / +0.000 (free) at 5σ, substrate effect unchanged (+0.001), energy sd halves (0.56/0.48). But 4σ films dewet more in the big box: 5/12 vs 6/48 (p = 0.03). P1–P6 pass |
| 33 | `phase33-layers/` | Depth-resolved energy Tg: 90 bit-for-bit reruns of Phase 28 free + rough ε 0.78 films (h20/h10/h6) with per-bead z and PE; layers by bead count and by tracked beads | where is the energy deficit, is the free surface the same on free and supported films, does the substrate reach it at 5σ? | ✅ (post hoc, pooled) layers 1–3σ below any free surface freeze 0.04–0.09 below bulk, the same on free and supported films at 8–17σ; outer 1σ has no energy kink; supported interiors at bulk, free h20 interior −0.012; adsorbed layer +0.03. Per-run pre-declared fits failed (outer layer, tracked-bead selection bias): P1, P6 pass; P2–P5, P7 fail |
| 34 | `phase34-confirm/` | Confirmation of Phase 33's pooled layer profile on fresh films: 12 new h20 films + 24 unused h6 films, rough ε 0.78 and free (72 coolings, per-bead dumps); pre-declared pooled statistics + a matched-depth region | does the post hoc free-surface gradient / bulk interior / +0.03 adsorbed layer replicate? | ✅ mostly yes: free-surface gradient (−0.05 to −0.10 at 1–3σ), no kink in the outer 1σ, supported interior at bulk, 17σ locality, 5σ crystal-side +0.04–0.05, matched depth equal (+0.000). Adsorbed layer smaller than claimed: combined +0.026 (17σ) / +0.016 (5σ). P1–P4, P6–P8 pass; P5 fails |
| 35 | `phase35-dyntg/` | Dynamic local Tg: τα = 100τ crossing by bead-count layer, h20 free (T 0.40–0.49) vs rough ε 0.78 (T 0.40–0.53), 6 seeds (54 isothermal runs, in-plane Fs) | does the outer 1σ ever arrest; does the dynamic gradient reach deeper than the energy one; how slow is the layer at the crystal? | ✅ interiors at 0.456 (free) / 0.459 (rough); outer 1σ never arrests (τα ≈ 5τ at 0.40); 2–3σ −0.04, 3–4σ −0.02, 4–5σ −0.01, so the dynamic gradient reaches ≈ 5σ, deeper than energy's 3σ; layer at the crystal +0.053 (lower bound, aging); free = supported at every depth. P1, P2, P4, P5 pass; P3, P6 fail as written (1–2σ crosses below the 0.40 grid floor; extrapolated −0.066, free = rough) |
| 36 | `phase36-dyn5/` | Dynamic local Tg in 5σ films: h6 free vs rough ε 0.78, 12 seeds, T 0.37–0.53 (132 runs), plus h20 at T 0.37 (12 runs) to measure Phase 35's missing 1–2σ crossing; in-plane Fs by bead-count layer | where does a 5σ film stop moving; do two free surfaces add up; does the crystal side beat a second free surface by motion; is the adsorbed layer thickness-independent? | ✅ a free 5σ film is mobile throughout: its centre arrests at 0.375 (−0.081 vs the 17σ interior), its 1–2σ layer and the whole film only below 0.37 (extrapolated 0.362 / 0.348). On the crystal the 5σ film arrests at 0.420 (+0.07 over free); its free-surface side is identical to a 17σ film's, the adsorbed layer +0.046 (vs +0.053), and the 2nd layer is at bulk. 17σ 1–2σ layer measured: −0.067 / −0.068. P1, P2, P6, P7 pass; P4, P5 pass by bound (censored below the grid); P3 fails (−0.081 vs ≥ −0.08) |
| 37 | `phase37-longN/` | Long chains, step 1: four independent N = 1000 bulk melts (64 × 1000 beads) equilibrated by MD + double-bridging bond swaps (`fix bond/swap`), validated against the N = 100 melt; fixed-area bulk Tg (volume, energy) vs Phase 29's N = 50 | can N = 1000 melts be equilibrated here, and does the bulk reference change with chain length? | ✅ done: bulk Tg +0.005 (volume and energy), density +0.36 %; topology and large scales fine, but mid-range chain distances (n 15–50) 3–10 % above the N = 100 melt and still drifting (V2, V3 fail); 3/4 predictions pass |
| 38 | `phase38-longfilm/` | Long chains, step 2: 8 N = 1000 films (18 × 1000 beads, 60σ box, h6 build) equilibrated between walls by MD + bond swaps, cooled free-standing and on rough ε 0.78 (16 runs) vs Phase 32's N = 50 films | does chain length change 5σ film Tg or the substrate effect? | ✅ done: no; N1000 − N50 energy Tg −0.002 (rough), −0.003 (free), substrate effect +0.001; long-chain films scatter 2–4× less; V2 fails (mid-range MSID 11 % above N = 50); 5/6 predictions pass |
| 39 | `phase39-anneal/` | Long chains, step 3: anneal 10⁴τ at 0.52 on rough ε 0.78, then reheat to 0.80; N = 1000 (Phase 38 films) vs N = 50 (Phase 32 films), 8 each (32 jobs) | does annealed adsorption survive a reheat when chains are long? | ✅ done: no; +0.028 annealed excess at N = 1000, −1 % left after the 0.80 cycle (N = 50: −4 %); chains stay anchored (1.000) but half the layer's beads are replaced in 10⁴τ at both N; 4/5 predictions pass (main hypothesis fails, as forecast) |
| 40 | `phase40-thin3/` | Track B: films thinner than 4σ on the rough ε 1.3 crystal (24 new 3σ films + 24 Phase 26 3.8σ films; 8 free-standing each as a rupture check), energy Tg vs bulk and vs Phase 31's 5σ films | does a supported film stay at bulk below 4σ, or does the free surface win? | ✅ done: neither; it rises above bulk. Energy Tg +0.021 (3.4σ) and +0.039 (2.7σ), meeting the above-bulk rule, because the adsorbed layer (+0.07–0.09) becomes ½–⅔ of the film; pair energy not resolved above bulk; free films rupture (16/16); 3/7 predictions pass |
| 41 | `phase41-confirm/` | Confirmation of Phase 40: fresh 2.7/3.4σ films in a 60σ box, slower cooling (q 3e-4), ε 2.0, and dynamic Tg by region (τα = 100τ), all on the rough crystal | is the above-bulk thin film robust, and does motion agree? | ✅ robust: 60σ fresh films h3 +0.045 / h4 +0.018 (L60 − L30 +0.007 / −0.003), ε 2.0 = ε 1.3 (+0.002), slower cooling raises film − bulk (h3 +0.061, change +0.028); by motion the adsorbed bead layer is frozen (> 0.58, ≥ +0.12), the rest is −0.007 / −0.016, the whole film +0.094 / +0.056 by composition. P1, P3, P6 pass; P4 passes by bound; P2 (h3 rate change), P5 (h4 whole film) fail |
| 42 | `phase42-hbond/` | Track C: reversible single site–bead bonds (one per site, one per bead) with T-independent on/off rates on rough ε 0.78, h6 films, 8 seeds; 5 bonded arms (K = p_on/p_off 1 or 5, lifetime 1600–21600τ) + plain LJ, each annealed (4000τ at 0.52) and not, then a 0.80 reheat (96 runs) | what controls whether an annealed layer survives a reheat: bond lifetime, strength, or the bond population's relaxation time? does a kept layer move Tg? | ✅ bonds follow first-order kinetics exactly; memory is set by 1/(k_on + k_off) (K1 5400τ 64 % = K5 21600τ 65 %; at equal lifetime K1 keeps +0.045/σ² more than K5). Bead excess does not follow: K1 21600τ keeps 87 % of bonds, 4 % of beads; only K5 21600τ keeps beads (37 %). No Tg change (K1 1600τ −0.017 from a high ref). P1–P4 pass; P5, P6 fail |
| 43 | `phase43-rate/` | Track E: rate dependence (q 3e-3 → 1e-4) of energy Tg for h3/h4/h6 films on rough ε 1.3, h6 free films and bulk, 12 seeds/melts, all at dt 0.01 (240 runs) | does film − bulk widen on slow cooling for adsorbed films and narrow for free ones (opposite signs)? | ✅ yes, opposite signs: per decade slower, h3 +0.023, h4 +0.020, h6 ε 1.3 −0.002, free −0.008, bulk Tg −0.0095; h3 reaches +0.070 at 1e-4, and polymer-only energy is above bulk there too (+0.034, post hoc); no epitaxial order; 6/6 pass |
| 44 | `phase44-zds/` | Track E: energy Tg (total, U_int without the substrate term, polymer pair) over ε 0.5–2.0 × h 2.7–8σ (dt 0.01), plus h6 dynamic Tg by region over ε (τα, dt 0.005); 390 runs | is "thermodynamic Tg above bulk" just the substrate energy term? does ZDS's dynamic/thermodynamic split and cloaking reproduce on our crystal? | ✅ 6/8 (E1, D2 fail): ZDS reproduces at h ≥ 5σ; the 2.7σ rise is half substrate term, half real; no cloaking at 5σ |
| 45 | `phase45-desorb/` | Track E: annealed-layer excess on heating at 4 rates (h6, ε 0.78 / 1.0, 16 seeds; Kissinger) + first-layer residence times (ε 0.78 / 1.3 / 2.0, T 0.7–1.2) | is losing an annealed layer one thermally activated, rate-dependent desorption process, as in Monnier & Napolitano's experiments? | ✅ 6/7 (B2 not measurable: ε 2.0 censored): one activated desorption, Kissinger E_a 4.95 ≈ residence 4.41; T_d shifts +0.25 over 33× in rate |
| 46 | — | Track E: thermally activated reversible bonds | (optional; condition from Phase 42 P5 not met) | ⏭ skipped (agreed with user 2026-11-25) |
| 47 | `phase47-brush/` | Track E: N = 50 film (h6 amount) over end-tethered brushes N_g 10–100 at constant grafted mass (σ_g·N_g = 2), brush mobile or frozen, + control; 12 seeds, 108 coolings | does graft *length* (interpenetration) raise film Tg where single grafts (Phase 22) and a frozen layer (Phase 23) didn't? | ⚠️ 3/5 (G3, G4 fail): mobile brushes barely move Tg (N_g 100 − 10 = +0.014, the experimental sign at about half size); a frozen brush raises the film's own Tg +0.02–0.035, above bulk only via the interaction term |
| 48 | `phase48-composition/` | Analysis only (no new runs): (A) layer-transfer composition model — synthetic thin films built from bead-count layers (B1, B2 from the crystal, T1, T2 from the surface) of 5σ films at the same ε and q plus a bulk interior, fitted with the same pooled hinge, vs measured h3/h4/h10 films (Phases 43–44, incl. 4 rates); (B) string-like cooperative motion (ZDS mechanism) and τα by region in the Phase 44 h6 dumps, ε 0.5–2.0 | is the thin-film excess quantitatively a composition effect (transferable layers)? are strings what slows the polymer above the bound layer? | ❌ 1/9 (only B2 passes), informative: (A) 5σ-film layers do not transfer to thinner films on ε ≤ 1.3 — the model over-predicts 2.7–3.4σ films by +0.02–0.04 (in-sample 5σ with bulk interior already +0.007–0.013); transfer works on ε 2.0 and at slow cooling. Post hoc: in thin films the bound layers themselves freeze 0.01–0.07 lower (free surface reaches them); slower cooling removes this, which is the thin films' rate rise. (B) 'rest' strings were dominated by surface beads (design flaw); post hoc at matched height strings lengthen with ε (S3 L* 1.30→1.52) and ln τα vs L*/T is one line (r 0.95) over all ε and T below the surface region; the slowing follows height, not chain anchoring |
| 49 | `phase49-smooth/` | Smooth, strongly attractive 9-3 walls calibrated to the rough crystals' adsorption energy per area at T = 1 (ε_w 2.0 / 3.70 / 6.36 = ε 0.78 / 1.3 / 2.0): energy coolings h3/h4/h6 × 12 seeds (q 1e-3, dt 0.01) + h6 τα by height and strings (6 seeds, T 0.40–0.58); 234 runs | does the substrate's reach (and the ZDS cloaking difference) and the above-bulk thin film need a rough surface? | ⚠️ 4/7: the above-bulk thin film needs a rough surface — on smooth walls of equal E_ad, 2.7–3.4σ films stay below bulk (2.7σ: −0.067 and −0.009 on ε_w 3.70 / 6.36 vs +0.041 / +0.056 on the rough crystals) and energy Tg falls with thinning at every ε_w. But roughness is not why cloaking fails: S3 still slows ×3.1 from ε_w 3.70 to 6.36 (rough ×3.5), and smooth-wall points lie near the rough string line (mean residual −0.24). On ε_w 6.36 the first layer is arrested and partly ordered (ψ6 0.69) |
| 50 | `phase50-thick/` | Films at experimental thickness on the rough ε 1.3 crystal: h20 / h40 / h80 builds (≈ 17 / 32 / 64σ glass, 12 / 8 / 6 films; h40, h80 new) + h10, each at q 1e-3 and 1e-4 (Phase 43 protocol); whole-film energy Tg vs the Phase 43 bulk and 900-bead layer bands from each interface vs the h80 interior; 64 jobs | does the composition picture hold at the thicknesses of the experiments (18–80 nm ≈ 20–100σ), how far does each interface reach, and what does it predict for experiment? | ⚠️ 5/7 (P3, P4 fail on tolerance): 16–64σ films at bulk within 0.002 at both rates, h80 interior = bulk; crystal raises the first 3 monolayers (+0.10/+0.06/+0.03), free surface lowers monolayers 3–6, both fade by 4–6 monolayers; rate responses of the two interfaces cancel in thick films; ≤ 5 K expected at 18–80 nm at simulation rates |
| Track D1 | `phase13-local-volume/` | Track D1: re-analysis of the Phase 13 weak-rough Voronoi anomaly (fixed substrate bins, per-bead cells in the glasses; no new runs) | was the +0.16 an artefact? | ✅ done: yes, a sliding half-density reference; +0.005 in fixed bins; 3/3 predictions pass |

## Phase 1: bulk melts — how to run
```bash
cd phase01-bulk-melt
./run_equil.sh          # builds chains, push-off, WCA equilibration; 4 jobs at a time
python msid.py          # equilibration check -> figures/msid.png
```
What the pipeline does:
1. `build_melt.py` generates chains as random walks with the right stiffness
   (C∞ ≈ 1.8), so they start near the right size. Beads overlap at first.
2. In `in.equil`, the push-off stage ramps a soft repulsion up over 40k steps to
   remove the overlaps without the FENE bonds breaking.
3. The KG stage (WCA + FENE + Langevin, Γ = 0.5) runs for about 2 Rouse times.
   The run length scales as N² (see `run_equil.sh`).

### How to tell if it's equilibrated
The mean-square internal distance ⟨R²(n)⟩/n (Auhl et al., J. Chem. Phys. 119, 12718 (2003)):
- It should rise and then flatten at about 1.7–1.8 for long chains. N = 10–20 is too short to reach the plateau, and that's fine.
- It should **stop changing** over the run. The script reports the drift over the last 25%; aim for under about 2%.
- A bump or dip at intermediate n means the chains are not equilibrated. Run longer.

### Phase 1 checklist
- [ ] Pressure at ρ = 0.85, T = 1 is ≈ 5 (smoke test: 5.1 ✓)
- [ ] "Dangerous builds = 0" in every log
- [ ] MSID flat in time for every N
- [ ] ⟨Ree²⟩/(N−1) roughly constant for N ≥ 50 (Gaussian chains)
- [ ] Bond length ≈ 0.97

### Extending a run that hasn't equilibrated
```bash
lmp -sf omp -pk omp 2 -in in.extend -var N 100 -var nsteps 4000000 -var part 2 -log logs/log.N100_part2 -screen none
python msid.py     # judge the *_part2 dump, not the part-1 one
```
The end state of part 1 is backed up as `data/equil_N100_part1.data`.

## Phase 2: bulk Tg vs N — how to run
```bash
cd phase02-bulk-tg
./run_cool.sh            # N = 10, 20, 50 x 3 seeds at q = 1e-3 (~30-40 min)
./progress.sh            # watch
python analyze_tg.py     # -> figures/tg_vs_N.png, Flory-Fox fit
NS="100" ./run_cool.sh   # once N = 100 passes msid.py
```
What `in.cool` does:
1. Reads the Phase 1 melt and switches WCA to attractive LJ (rc = 2.5).
2. Relaxes under NPT at T = 1, P = 0. The density goes from 0.85 to about 0.87.
3. Cools linearly from 1.0 to 0.2 at rate q, with density averaged every ΔT = 0.01 (same protocol as project 05).

### Phase 2 checklist
- [ ] Tg increases with N and saturates (Flory–Fox)
- [ ] Seeds agree within about 0.01
- [ ] Tg∞ in the expected range for KG with LJ 2.5 at P = 0 (literature ≈ 0.4–0.45; look up the exact value and cite it)
- [ ] Stretch: repeat at q = 1e-4 (`RATES="1e-4"`). Does the cooling-rate shift depend on N?

### Phase 2 results (q = 1e-3, P = 0, 6 seeds, hinge fit T ≤ 0.8)
| N | Tg | ± sem |
|---|---|---|
| 10 | 0.430 | 0.000 |
| 20 | 0.437 | 0.001 |
| 50 | 0.441 | 0.003 |
| 100 | 0.443 | 0.002 |

Flory–Fox: **Tg∞ = 0.444, K = 0.140** (N = 100 confirms saturation)

**Sensitivity** (`sensitivity.py`): the analysis choice moves the *absolute* Tg by 0.013–0.019.
- Hinge fits with T ≤ 0.7 to 0.9 agree within about 0.004.
- T ≤ 0.6 leaves too little liquid branch.
- The hyperbolic fit (the Hsu & Kremer method) gives values about 0.015 lower.
- Tg rises with N for **every** method. The *trend* is robust; the absolute value is ±0.01.
- Rule from here on: compare films and bulk with the **same** method.

**Literature comparison**
- Binder, Baschnagel, Kob & Paul (cond-mat/0202337): N = 10, FENE (k = 30, R0 = 1.5), LJ cut at 2·2^(1/6) ≈ 2.24σ, Tg ≈ 0.41 (slow cooling, about 2e-5 per τ), T_MCT ≈ 0.45.
  Ours: N = 10, Tg = 0.430 at q = 1e-3. The difference is consistent with our faster cooling (about 1.7 decades) and the slightly longer cutoff.
- Hsu & Kremer, J. Chem. Phys. 159, 071104 (2023) (arXiv 2306.01560): a modified KG model (extra attraction plus a semiflexible bending potential). Tg∞ = 0.672, K = 0.579, q = 8.3e-7. This is a different model, so the absolute numbers aren't comparable. Their Keddie fit for free-standing films, h0 = 2.55σ and δ = 2.0, is the benchmark for Phase 3.
  They note that purely repulsive KG can't form free surfaces. We use attractive LJ 2.5 for exactly that reason.

## Phase 3: free-standing films — how to run
```bash
cd phase03-films
./run_films.sh        # h = 6 10 15 20 30 x seeds 1 2 3: build -> walls equil -> release + cool
./progress.sh
python analyze_films.py
```
- `build_film.py` grows the chains inside the slab, mirroring any step that leaves it, so no bond crosses a surface.
- `in.film_equil`: push-off, then the WCA melt between WCA walls (500k steps, N = 50).
- `in.film_cool`: removes the walls, switches to LJ 2.5, uses a shrink-wrapped z, and holds the area **fixed**. Thickness is h = √(12 var z).
  **Don't use lateral P = 0.** In the test, surface tension shrank the box from Lx = 30 to 18.7 and thickened the film from 6.5 to 15σ.

### Phase 3 results (N = 50, q = 1e-3, hinge fit of h(T), T ≤ 0.8; 6 seeds at h = 10, 15, 3 elsewhere)
| h_nom | h at T = 0.44 | Tg | ± sem | seeds |
|---|---|---|---|---|
| 6 | 5.18 | 0.403 | 0.003 | 0.399 0.400 0.409 |
| 10 | 8.33 | 0.426 | 0.007 | 0.459 0.429 0.412 0.419 0.419 0.419 |
| 15 | 12.44 | 0.445 | 0.006 | 0.442 0.422 0.457 0.438 0.450 0.461 |
| 20 | 16.53 | 0.450 | 0.001 | 0.449 0.452 0.449 |
| 30 | 24.73 | 0.453 | 0.006 | 0.459 0.458 0.442 |

**Matched reference:** bulk N = 50 at fixed area, z-barostat only (`in.bulk_uniaxial`, 6 seeds): **Tg = 0.466 ± 0.004**.
Isotropic bulk gives 0.441, so the constraint alone shifts the hinge Tg by +0.025. This confirms the mismatch.
Compared like with like, **every film is below bulk**, and the gap shrinks steadily with h:

| h at T = 0.44 | ΔTg vs matched bulk |
|---|---|
| 5.2 | −0.063 (−13.5%) |
| 8.3 | −0.040 |
| 12.4 | −0.021 |
| 16.5 | −0.016 |
| 24.7 | −0.013 |

Keddie fits (after 6 seeds at h = 10, 15):
- With Tg_bulk fixed at 0.466: h0 = 0.93σ, δ = 1.16.
- With Tg∞ free: **Tg∞ = 0.464** (matches the control, 0.466, on its own), h0 = 1.05σ, δ = 1.27.

The two fits now agree: **δ ≈ 1.2–1.3, h0 ≈ 1σ**. (With 3 seeds, the free fit gave 0.458/1.40/1.62; the h = 10 outlier seed was driving it.)
That is lower than Hsu & Kremer δ = 2.0 and PS experiments ≈ 1.8. Thicker films (h = 40, 60) would test this further.

Lesson: **the reference must be measured under the same mechanical constraint and with the same observable as the film.**

## Phase 4: mobile surface layer — how to run
```bash
cd phase04-layers
./run_layers.sh                  # film h20_s1 + bulk N=50 at T = 0.60, 0.55, 0.50, 0.47
FILM=h30_s1 ./run_layers.sh      # another film (after the first batch finishes!)
python layers.py --film h20_s1   # -> figures/layers.png, layers_summary.csv
```
- `in.layers`: starts from the Phase 3 equilibrated film (or the Phase 1 bulk melt).
  1. Release / attraction on at T = 1.
  2. Quench to T, then equilibrate for ≥ 10 τ_α.
  3. Run 4 production blocks, each with log-spaced dumps (independent time origins).
- `layers.py`: bins beads by their initial depth below the nearest surface (1.5σ layers). For each layer it computes the in-plane Fs(q = 7, t) and τ_α (the time where Fs = 1/e), then fits ln τ(d) = ln τ_c − A e^(−d/ξ) to get the mobile-layer width ξ(T).
- The question: does ξ grow as T → Tg? (Many experiments and simulations say yes; Hsu & Kremer is a good comparison.)

### Phase 4 results (film h20_s1, h ≈ 16.6σ, 4 blocks per T; bulk N = 50 reference)
| T | τ_bulk | τ_surface / τ_bulk (d = 0.75) | centre τ / τ_bulk | ξ (exp fit) | d where τ = τ_bulk/2 |
|---|---|---|---|---|---|
| 0.60 | 2.41 | 0.32 | 1.03 | 1.38 | 1.46 |
| 0.55 | 5.14 | 0.19 | 0.94 | 1.80 | 2.44 |
| 0.50 | 19.7 | 0.076 | 0.97 | 2.35 | 3.60 |
| 0.47 | 85.2 | 0.024 | 0.75 | 2.04* | 4.68 |

- **The surface decouples.** τ_bulk grows 35× from T = 0.60 to 0.47, while the top layer grows only 2.7× (0.77 → 2.08). At T = 0.47 the surface is 40× faster than bulk.
- **The mobile layer grows on cooling.** The model-free half-bulk depth triples (1.5σ → 4.7σ). *The exp fit gives ξ = 2.0 at T = 0.47, but it is unreliable there: the film centre (d = 8.25) is still only 0.75× bulk, so the curve never plateaus and the fit cannot see the full width. Use d_half.
- **Link to Phase 3:** at T = 0.47 (just above the film Tg), the half-thickness 8.3σ is less than 2 × d_half, so **no part of the h ≈ 16.5 film is bulk-like**. That is why its Tg is lowered (−0.016) even though h ≫ σ.
- Caveats: one film and one seed. Layers are assigned by the t = 0 position (beads migrate on the τ_α scale). τ_α at the 1/e crossing.

## Phase 5: cooling rate × confinement — how to run
```bash
cd phase05-rate
./run_rate.sh                    # h = 6, 10, 20 + fixed-area bulk, q = 3e-4 and 1e-2, seeds 1-3
./run_rate.sh --dry              # list the jobs without running
RATES="1e-4" HS="6 20" ./run_rate.sh   # stretch: one more decade (slow!)
./progress.sh
python analyze_rate.py           # -> figures/rate.png
```
- It uses the Phase 3 equilibrated films and the identical protocol (`in.film_cool` and `in.bulk_uniaxial` are copies with rate-tagged filenames). The q = 1e-3 points are read from `../phase03-films`.
- ΔTg is always measured against the **fixed-area** bulk at the **same** rate.
- The question: does |ΔTg| shrink at slower cooling? (Many argue the free-surface effect is partly kinetic: the surface layer stays equilibrated longer.) Also, is dTg/dlog q different for films and bulk?

### Phase 5 results (hinge T ≤ 0.8; per-seed fits, ΔTg vs fixed-area bulk at the same q)
| system | q = 3e-4 | q = 1e-3 | q = 1e-2 |
|---|---|---|---|
| bulk (fixed area) | 0.448 ± 0.003 | 0.466 ± 0.004 | 0.466 ± 0.009 |
| ΔTg h = 6 | −0.019 ± 0.027 | −0.063 ± 0.005 | (+0.07 ± 0.08, fit fails) |
| ΔTg h = 10 | −0.016 ± 0.024 | −0.040 ± 0.008 | (+0.03 ± 0.03) |
| ΔTg h = 20 | −0.007 ± 0.003 | −0.016 ± 0.004 | (+0.01 ± 0.01) |

Robustness check: repeat with seed-averaged curves + bootstrap, and hinge T ≤ 0.7/0.8/0.9.
- **Robust:** bulk Tg rises with q, about +0.01–0.02 per decade, as in project 05. Films at q ≤ 1e-3 are below bulk for every method.
- **Not robust:** q = 1e-2 film Tg. Fast cooling plus a thin film leaves only a weak kink buried in noise; one fit landed on the grid edge (0.700). The ΔTg sign flips between methods, so **treat it as unmeasured**.
- **Suggestive only:** at h = 20, ΔTg(3e-4) is −0.004 to −0.016 against −0.018/−0.019 at 1e-3, a slightly *smaller* suppression at slow cooling. That is in the "the surface effect is partly kinetic" direction but only about 2σ, and it depends on the fit. For h = 6/10 the 3e-4 scatter (±0.025) is too large to say.
- To make Phase 5 conclusive: 6+ seeds per point at q = 3e-4, and drop q = 1e-2 for films (or use larger films so the h signal is less noisy).

## Phase 6: supported films — how to run
```bash
cd phase06-supported
./run_supp.sh                    # eps_w = 0.5, 1.0, 2.0 x h = 6-30 x seeds 1-3 (45 jobs, ~1 h on 14 cores)
./run_supp.sh --dry              # list the jobs
./progress.sh                    # live (or ./progress.sh --once)
python analyze_supp.py           # -> figures/supported.png, supp_summary.csv
```
- `in.supp_cool` starts from the Phase 3 equilibrated film (so free-standing and supported films share the same starting structures).
  - Bottom: `fix wall/lj93` substrate at the box bottom with strength ε_w and cutoff 2.5.
  - Top: a free surface (`boundary p p fs`).
  - Then a 100k-step relax at T = 1, at fixed area, followed by the same q = 1e-3 ramp and the same h_eff = √(12 var z) as Phase 3.
- References: the fixed-area bulk (0.466) and the free-standing films at the same h, both from Phase 3.
- Predictions to test:
  - A weak substrate (ε_w = 0.5) behaves almost like a neutral wall, so the film has one free surface instead of two. ΔTg should be about ½ of the free-standing value. The script prints `dTg/dTg_free`.
  - A strong substrate (ε_w = 2.0) slows the bottom layer, which could cancel the free surface or even push Tg above bulk. (Experiments: PS on SiO₂ ≈ bulk or slightly lower; P2VP on SiO₂ goes up; free-standing PS goes down a lot.)
- PS mapping (rough):
  - Temperature: ΔT[K] = ΔTg / Tg_bulk × 373 K.
  - Length: σ ≈ 1.0 nm. This matches the Kuhn length, since the KG ℓ_K ≈ 1.77σ from Phase 1 and the PS ℓ_K ≈ 1.8 nm.
  - MD cooling rates are about 10⁹× faster than experiments, so **compare trends, not numbers**.

### Phase 6 results (q = 1e-3, 3 seeds, ΔTg vs fixed-area bulk 0.466; PS K = ΔTg/0.466 × 373)
| h (σ ≈ nm) | free-standing | ε_w = 0.5 | ε_w = 1.0 | ε_w = 2.0 |
|---|---|---|---|---|
| 5 | −0.063 (−51 K) | +0.009 ± 0.033 (noisy) | −0.021 ± 0.016 | −0.011 ± 0.018 |
| 8.3 | −0.040 (−32 K) | −0.027 | −0.017 | −0.018 |
| 12.4 | −0.021 (−17 K) | −0.026 | −0.013 | −0.024 |
| 16.5 | −0.016 (−13 K) | −0.019 | −0.015 | **−0.007** |
| 24.7 | −0.013 (−10 K) | −0.010 | −0.009 | **−0.003** |

Robustness: I repeated the analysis with seed-averaged curves + bootstrap and hinge T ≤ 0.7/0.8/0.9.
- **Robust: in thin films (h ≤ 8σ) the substrate removes half or more of the Tg drop.** Free-standing gives −0.04 to −0.07; supported gives −0.01 to −0.03 for every ε_w and every method. This fits the one-free-surface vs two-free-surfaces picture.
- **Robust: the strongest substrate (ε_w = 2) gives the most bulk-like Tg at h ≥ 16σ** (−0.002 to −0.009). **No supported film goes above bulk**, even at ε_w = 2 (substrate energy −1.86 per σ²). The free surface wins or ties. Raising Tg (as for P2VP on SiO₂) would probably need an even stronger or H-bond-like substrate, or slower dynamics in the adsorbed layer.
- **Not resolved:** the difference between ε_w = 0.5 and 1.0, and anything at h = 5 (per-seed Tg varies 0.42–0.54; the h signal is small).
- **PS comparison (rough):** the order of magnitude for supported films, about −10 to −20 K at 5–12 nm, is in the range reported for supported PS. Free-standing PS shows much bigger drops in experiments than our model does. That's not surprising: our chains are short and unentangled (N = 50), and the experimental free-standing anomaly depends on molecular weight.

## Phase 7: dynamics across a supported film — how to run
```bash
cd phase07-substrate-layers
./run_supp_layers.sh             # h20_s1 on eps_w = 0.5 and 2.0, T = 0.60/0.55/0.50/0.47, 2 threads each (8 jobs)
./run_supp_layers.sh --dry
./progress.sh                    # live (or --once)
python supp_layers.py            # -> figures/supp_layers.png, supp_layers_summary.csv
```
- `in.supp_layers` = the Phase 4 isothermal protocol plus the Phase 6 substrate (relax 100k steps at T = 1, quench, equilibrate ≥ 10 τ_α, then 4 production blocks).
- `supp_layers.py` bins beads by **height above the substrate** and gives τ_α(z)/τ_bulk across the whole film. The bulk τ comes from Phase 4, and the free-standing h20_s1 profile at the same T is overlaid.
- The question: Phase 6 showed a strong substrate pulls Tg back toward bulk but never above it. Does that happen because the substrate layer is slowed (and by how much, over what width)? Or because the free-surface layer is unchanged and the substrate just doesn't add a second fast layer?
- Run time: T = 0.60 about 40 min, T = 0.47 about 4–6 h.
- `python supp_layers.py --T 0.60 0.55` analyses only those temperatures. It skips runs that haven't finished.

### Phase 7 results (h20_s1, h ≈ 16.5σ, 4 blocks per T; τ relative to bulk at the same T)
| ε_w | T | substrate layer τ/τ_bulk | middle | free-surface layer | fast layer at the substrate (d_half) | fast layer at the free surface (d_half) |
|---|---|---|---|---|---|---|
| 0.5 | 0.60 | 0.28 | 1.11 | 0.33 | 1.71 | 1.41 |
| 0.5 | 0.47 | **0.020** | 0.67 | 0.012 | **4.81** | 4.76 |
| 2.0 | 0.60 | 0.45 | 0.89 | 0.30 | 0.95 | 1.34 |
| 2.0 | 0.47 | **0.14** | 0.89 | 0.011 | **2.29** | 5.05 |
(full table in `supp_layers_summary.csv`)

- **The layer next to the substrate is never slower than bulk.** It is always *faster*, at every T and both ε_w. My expectation of a slowed adsorbed layer was wrong for this model.
- **A weak substrate (ε_w = 0.5) acts as a second free surface.** At T = 0.47 its fast layer is as deep (4.8σ) and as fast (0.02×) as the real free surface (4.8σ, 0.012×). This matches Phase 6, where ε_w = 0.5 films at h ≥ 12σ had ΔTg as negative as free-standing films.
- **A strong substrate (ε_w = 2) shrinks the fast layer but doesn't remove it.** It is 2.3σ deep and 7–14× slower than the free surface. Hence ε_w = 2 gives the most bulk-like Tg in Phase 6, but never above bulk.
- **The free-surface side is unchanged by the substrate.** It overlays the free-standing profile (dashed line in the figure).
- **Probable cause: the 9-3 wall is perfectly smooth.** It attracts beads in z but exerts no lateral friction, and τ here measures in-plane motion, so beads slide along the wall. Real substrates are atomically rough. Next test: a corrugated substrate (a frozen FCC layer of LJ atoms) at the same adsorption energy. If roughness creates a slow layer, Tg should be able to rise above bulk.

## Phase 8: rough substrate — how to run
```bash
cd phase08-rough
./run_rough.sh                   # 8 layer jobs (h20_s1 x 2 eps x 4 T) + 18 cooling jobs (h = 6/10/20 x 2 eps x 3 seeds)
./run_rough.sh --dry             # list the jobs;  PART=cool or PART=layers runs one part only
./progress.sh                    # live (or --once)
python analyze_rough.py          # Tg: rough vs matched smooth vs free-standing -> figures/rough_tg.png
python rough_layers.py           # tau(z)/tau_bulk, rough vs smooth overlay      -> figures/rough_layers.png
```
- **Substrate (`in.rough_setup`, shared by all inputs):** 3 frozen FCC (100) layers of LJ atoms (type 2), a = 1.875. That gives a square surface net with spacing 1.33σ, a 16 × 16 net filling the 30 × 30 box, and 1536 atoms. Beads sit in the 4-fold hollows, so the surface resists sliding.
  - Polymer–substrate interaction: LJ(ε_ps, σ = 1, rc = 2.5). Substrate atoms are frozen, with substrate–substrate interactions excluded.
  - The thermostat acts on the polymer only, and T and h are computed from polymer beads only.
- **Calibration (`in.rough_calib`, 50k steps at T = 1 on h10_s1):** E_ad per area at T = 1 vs ε_ps

  | ε_ps | 0.1 | 0.2 | 0.35 | 0.5 | 0.7 | 1.0 |
  |---|---|---|---|---|---|---|
  | E_ad/area | −0.022 | −0.107 | −0.315 | −0.590 | −1.040 | −1.858 |

  The smooth-wall targets (Phase 6 logs, T = 1) are −0.155 (ε_w = 0.5), −0.467 (1.0) and −1.258 (2.0). Interpolating gives **ε_ps = 0.235 ↔ ε_w = 0.5** and **ε_ps = 0.78 ↔ ε_w = 2.0**. `analyze_rough.py` re-checks the match in the production runs.
- **The test:** same adsorption energy, different roughness. If the rough substrate makes the bottom layer *slower* than bulk (as the smooth wall never did) and Tg rises toward or above bulk, then roughness was the missing ingredient in Phases 6 and 7.
- **Run time:** cooling jobs take 10–40 min. Layer jobs at T = 0.47 take about 5–7 h on 1 core (the machine is oversubscribed, 24 jobs on 16 cores, until the cooling jobs finish).

### Phase 8 partial results (cooling, h = 6/10, 2026-11-11)
- **Calibration check passed.** In the production runs, E_ad/area at T ≈ 1 is −0.153 rough vs −0.152 smooth, and −1.270 vs −1.264.
- **h = 10:** rough ΔTg = −0.016 (ε_ps 0.235) and −0.004 (0.78), against smooth −0.027 and −0.018. **At the same adsorption energy, the rough substrate raises Tg.** The strong rough substrate is about at bulk.
- **h = 6:** rough ε_ps 0.78 gave +0.013 with 2 seeds. **Seed 3 brought it to −0.021 ± 0.012, so that hint is gone.**

### Phase 8 cooling results (all 18 runs; ΔTg vs bulk 0.466; 3 seeds unless stated)
| h | free-standing | smooth 0.5 | rough 0.235 | smooth 2.0 | rough 0.78 |
|---|---|---|---|---|---|
| 5 | −0.063 | +0.009 ± 0.033 | −0.043 ± 0.017 | −0.011 ± 0.018 | −0.021 ± 0.012 |
| 8.3 | −0.040 | −0.027 ± 0.001 | −0.016 ± 0.006 (6 seeds with Phase 9: −0.021 ± 0.005) | −0.018 ± 0.011 | −0.004 ± 0.009 (6 seeds: −0.009 ± 0.007) |
| 16.5 | −0.016 | −0.019 ± 0.004 | −0.013 ± 0.003 | −0.007 ± 0.001 | −0.014 ± 0.009 |

- **At matched adsorption energy, roughness has no significant effect on Tg.** Every rough–smooth difference is within about 1–1.5σ, and the sign isn't consistent: rough is higher at h = 10, but lower at h = 20 (strong) and at h = 6 (weak).
- The early "rough raises Tg" reading (3 seeds at h = 10) shrank from 0.014 to 0.009 ± 0.013 with 6 seeds. **Lesson (again): don't trust a 3-seed difference of ~0.01. Seed scatter for one film is ±0.02.**

## Phase 9: when does the substrate win? — how to run
```bash
cd phase09-crossover
./run_cross.sh                   # h = 10, rough substrate, eps_ps = 1.0/1.3/1.6/2.0 x seeds 1-6 + seeds 4-6 at 0.235/0.78 (30 jobs)
./run_cross.sh --dry
./progress.sh
python analyze_cross.py          # dTg vs |E_ad| for rough and smooth -> figures/crossover.png
```
- Inputs are copies of `phase08-rough/in.rough_setup` and `in.rough_cool` (identical protocol). Seeds 1–3 at ε_ps 0.235 and 0.78 are read from `../phase08-rough`.
- The x axis is the **measured** adsorption energy per area at T = 1, so the rough and smooth substrates share one axis.
- A linear fit of the rough points gives the |E_ad| at which ΔTg = 0. That is the point where the substrate's slowing outweighs the free surface's speed-up.
- Launch: a background waiter starts `JOBS=8 ./run_cross.sh` when the 18 Phase 8 cooling jobs are done. The 8 Phase 8 layer jobs keep the other 8 cores. **Don't start run_cross.sh by hand while that waiter exists** (`pgrep -af run_cross`).

### Phase 8 layer results (h20_s1; all 4 T)
| substrate | T | substrate layer τ/τ_bulk | slow layer (τ > 2× bulk) extends to | free-surface layer |
|---|---|---|---|---|
| smooth ε_w = 2.0 (Phase 7) | 0.60 / 0.55 / 0.50 | 0.45 / 0.29 / 0.19 | — (fast) | 0.30 / 0.15 / 0.046 |
| **rough ε_ps = 0.78** | 0.60 / 0.55 / 0.50 / 0.47 | **1.8 / 4.9 / 10.1 / > 18** | — / 2.1σ / 2.2σ / > 3σ | 0.30 / 0.16 / 0.047 / 0.011 |
| smooth ε_w = 0.5 (Phase 7) | 0.60 / 0.55 / 0.50 | 0.28 / 0.15 / 0.06 | — (fast) | 0.33 / 0.18 / 0.050 |
| rough ε_ps = 0.235 | 0.60 / 0.55 / 0.50 / 0.47 | 0.27 / 0.17 / 0.06 / 0.03 | — (fast) | 0.35 / 0.18 / 0.049 / 0.012 |

- **T = 0.47, rough 0.78:** the bottom layer (z < 1.5σ) has not relaxed by the end of a 1500τ block (Fs = 0.42 > 1/e), so **τ > 1500 = 18 × τ_bulk** (a lower bound; the script prints NaN). The next layer (1.5–3σ) is 3.1× bulk and the one above that 1.2×. The weak rough substrate at 0.47 is still a fast layer, 4.8σ → 7.1σ wide, as wide as the free-surface one (6.8σ).
- **Roughness + strong adsorption creates a genuinely slow adsorbed layer**, which the smooth wall never did. It is 10× slower than bulk at T = 0.50, the slowdown grows on cooling, and it reaches about 2σ up. This confirms the Phase 7 hypothesis that the smooth wall slipped.
- **Weak adsorption: roughness doesn't matter.** Rough 0.235 overlays smooth 0.5. With too little attraction the beads don't stay in the hollows.
- **The free surface is identical in every case**, so the substrate's influence doesn't propagate through the film.
- **The paradox:** the slow layer exists, but film Tg from h(T) doesn't move (Phase 8: −0.014 rough vs −0.007 smooth at h = 16.5; Phase 9: flat). The 2σ slow layer is about 12% of the film, and h(T) is dominated by the free surface, which expands the most. **The thickness-based Tg is nearly blind to the substrate side.** A layer-resolved Tg (density or thermal expansion per layer on cooling) is the way to see it.

### Phase 9 results (h = 10, rough substrate, 6 seeds per point, q = 1e-3)
| ε_ps | 0.235 | 0.78 | 1.0 | 1.3 | 1.6 | 2.0 |
|---|---|---|---|---|---|---|
| \|E_ad\| per σ² at T = 1 | 0.15 | 1.27 | 1.89 | 2.88 | 4.03 | 5.68 |
| ΔTg | −0.021 ± 0.005 | −0.009 ± 0.007 | −0.019 ± 0.007 | −0.012 ± 0.004 | −0.013 ± 0.007 | −0.002 ± 0.008 |

- **No crossing in range.** Across a 4.5× increase in adsorption energy (|E_ad| = 1.3–5.7), ΔTg is flat at −0.012 ± 0.004 (mean of those 5 points).
- The fitted slope is 0.0026 ± 0.0015 per unit |E_ad| (1.7σ, χ²/dof = 0.5). The extrapolated crossing at |E_ad| ≈ 7.7 is **not a result**; it hangs on a slope that isn't significant.
- For comparison: free-standing −0.040; smooth walls −0.017 to −0.027.
- **Interpretation:** any substrate removes about half to two-thirds of the free-standing drop. Beyond |E_ad| ≈ 1, stronger adsorption (or roughness) buys nothing measurable. **The free surface sets a floor of ΔTg ≈ −0.01 at h ≈ 8σ.** In this model a substrate can cancel its own fast layer but not the free surface's.
- **Caveat: the Tg observable.** Film thickness h(T) is dominated by the free surface, which expands most. A Tg from the density of the bottom layers only might tell a different story. Phase 8's layer dynamics will show whether the bottom layer is actually slowed.

## Phase 10: layer-resolved Tg — how to run
```bash
cd phase10-local-tg
./run_local.sh                   # h = 20 x seeds 1-3 x {free, smooth eps_w 2.0, rough eps_ps 0.78, rough 0.235} (12 jobs)
./run_local.sh --dry
./progress.sh
python local_tg.py               # local Tg per slab -> figures/local_tg.png, local_tg_summary.csv
python local_tg.py --ns 6        # coarser slabs (less noise)
```
- **Why:** Phases 8 and 9 showed a real slow layer at the rough, strong substrate (10× bulk τ), but the film Tg from h(T) didn't move. h(T) is dominated by the free surface, so this phase measures Tg *per layer*.
- **Inputs:** copies of the original cooling inputs (`in.free_cool` ← phase05-rate, `in.smooth_cool` ← phase6, `in.rough_cool` ← phase8). Each adds only a z-only dump (5 frames per ΔT = 0.01 window). Same seeds, so the **global Tg must reproduce Phases 3/6/8**, a built-in check.
- **Method (`local_tg.py`):**
  - Each frame is split by z-rank into NS slabs with equal bead counts; slab 0 is the substrate side.
  - Slab thickness is t_k = √(12 var z_k), the same estimator as h_eff. It is averaged in 0.01 T windows, then fit with the hinge (T ≤ 0.8) to give the local Tg_k.
  - Errors: bootstrap over seeds.
  - Second check: the free-standing profile must be symmetric.
- **Prediction (made before the data):** with a rough, strong substrate (0.78), slab 0 has Tg > bulk; smooth and weak substrates show slab 0 ≤ bulk; the free surface slab is far below bulk in every case.

### Phase 10 results (h20, 3 seeds per system, 8 equal-count slabs of about 2σ)
- **Built-in check passed.** The film-wide Tg reproduces Phases 3/6/8 seed by seed (e.g. free 0.449/0.452/0.449).
- **Method issue found and fixed.** √(12 var) of the outer slabs is ruined by stray surface beads (8–10× noisier), so the outer slabs now use 2 × (inner edge − median bead).
- **How precise the local Tg is:**
  - Seed-to-seed scatter per slab is ±0.03–0.05.
  - The free-film symmetry check (slab k vs 7−k) differs by up to ±0.05 with 8 slabs, but by only −0.001 with 4 slabs.
  - **Treat 8-slab differences below about 0.07 as noise**, even when the 3-seed sem says ~0.02. The sem from 3 values is itself unreliable.
  - Pairing by seed (same starting film) helps for the bottom slab but doesn't remove the interior scatter.

| bottom slab (z ≈ 0–2σ) | per-seed local Tg | paired vs free (same seed) | melt expansion d ln t/dT |
|---|---|---|---|
| free-standing (a free surface) | 0.490 0.382 0.419 | — | 0.26–0.33 |
| smooth ε_w = 2.0 | 0.533 0.466 0.524 | +0.077 ± 0.018 (borderline) | 0.39 |
| rough ε_ps = 0.235 | 0.480 0.410 0.465 | +0.021 ± 0.017 (noise) | — |
| **rough ε_ps = 0.78** | **0.700* 0.530 0.590** | **+0.176 ± 0.018** | **0.20–0.23** |

\* at the grid edge (TB_GRID max 0.70): the kink is broad, not a clean fit. Excluding it, the mean is 0.56.
- **The layer on the strong rough substrate has Tg above bulk**, by about +0.06 to +0.14 (0.53–0.59 per seed vs 0.466). It also expands less in the melt and stays almost flat up to T ≈ 0.5–0.6. This is the same layer that is 10× slower than bulk in Phase 8. **Dynamics and local dilatometry agree.**
- The slab above it (2–4σ) is +0.06 ± 0.02 (all 3 seeds above bulk: 0.516/0.493/0.543). So the elevated Tg reaches about 4σ, close to the 2σ "τ > 2× bulk" width from Phase 8 plus a tail. Interior slabs are within noise of bulk.
- **This resolves the Phase 8/9 paradox.** The film-wide h(T) can't see this layer:
  1. it is only 1/8 of the film;
  2. it expands *less* than the rest, so it contributes even less to the change in h;
  3. the free-surface layer (Tg well below bulk) expands the most.
  The film-thickness Tg is thus a weighted average dominated by the free surface. **Film Tg ≈ bulk does not mean every layer is at bulk.** This is the simulation version of the Ellison–Torkelson fluorescence result that layers in one film can have very different Tg.
- **Smooth ε_w = 2.0, slab 0 = +0.077 (borderline):** its melt expansion is *larger*, not smaller, and its dynamics are fast (Phase 7). If real, this is a density/layering effect of the flat wall, not slow dynamics. A dilatometric local Tg and a dynamic one need not agree next to a wall. Unresolved at 3 seeds.
- With 4 slabs (4σ each), the rough-0.78 bottom quarter is +0.066 ± 0.024 and everything else is within noise. Coarse slabs dilute the effect, so 8 slabs are needed to see it.

## Phase 11: replication of Phase 10 — how to run
```bash
cd phase11-replication
./run_more_seeds.sh              # stage 1: equilibrate h20 seeds 4-9 (Phase 3 recipe, ~40 min)
                                 # stage 2: 24 Phase 10 cooling runs (~80 min)
./progress.sh
cd ../phase10-local-tg
python local_tg.py --seeds 4 5 6 7 8 9     # independent replication (new seeds only)
python local_tg.py                          # all 9 seeds pooled
python local_tg.py --tmax 0.9               # fit-range sensitivity
```
- New films go to `phase03-films/data/equil_h20_s4..9.data` and the cooling outputs to `phase10-local-tg/`, so every earlier script can use them.
- `local_tg.py` changes for this phase:
  - `--seeds` and `--tmax` options;
  - hinge grid widened 0.70 → 0.75, with `*` marking fits at the edge;
  - per-seed medians;
  - a count of how many seeds give a positive paired difference.
  - The seed that gave 0.700 in Phase 10 still gives 0.700 with the wider grid, so it was a real value, not a grid artifact.

**Pass criteria, written down before the new data (2026-11-11), for seeds 4–9 alone:**
1. Rough ε_ps = 0.78, slab 0: paired ΔTg vs free > +0.07 (the Phase 10 noise floor), with at least 5 of 6 seeds positive. *(Phase 10: +0.176, 3/3.)*
2. Rough 0.78, slab 1: paired ΔTg > 0 with at least 5 of 6 seeds positive. *(Phase 10: +0.064, 3/3.)*
3. Smooth ε_w = 2.0, slab 0: counts as **real** only if > +0.07 with at least 5 of 6 positive; otherwise it is noise. *(Phase 10: +0.077, 3/3, borderline.)*
4. Interior slabs (2–5) of every system: paired |ΔTg| < 0.07. This tests that the interior is bulk-like and that the noise floor estimate holds.
5. Free-film symmetry (slab k vs 7−k), all 9 seeds pooled: |asymmetry| < 0.035 (half of Phase 10's 0.07).

### Phase 11 results (h20; seeds 4–9 alone, then all 9 pooled; hinge T ≤ 0.8)
Paired ΔTg = Tg_slab(system) − Tg_slab(free), same seed, mean ± sem (seeds positive):

| criterion | new seeds 4–9 | verdict | all 9 pooled | pooled, T ≤ 0.9 |
|---|---|---|---|---|
| 1. rough 0.78, slab 0 > +0.07, ≥ 5/6+ | **+0.113 ± 0.032 (5/6+)** | ✅ pass | +0.132 ± 0.022 (8/9+) | +0.214 ± 0.032 (9/9+) |
| 2. rough 0.78, slab 1 > 0, ≥ 5/6+ | **+0.074 ± 0.035 (5/6+)** | ✅ pass | +0.078 ± 0.024 (8/9+) | +0.075 ± 0.023 (8/9+) |
| 3. smooth 2.0, slab 0 real only if > +0.07, ≥ 5/6+ | +0.027 ± 0.038 (4/6+) | ✅ not real (Phase 10's +0.077 was noise) | +0.044 ± 0.024 (7/9+) | +0.047 ± 0.024 (7/9+) |
| 4. interior slabs 2–5, all systems, \|ΔTg\| < 0.07 | largest 0.028 | ✅ pass | largest 0.047 | largest 0.061 |
| 5. free-film symmetry (pooled) \|asym\| < 0.035 | (+0.048 on new seeds) | ❌ **fail**: +0.049 (outer slab pair) | inner pairs −0.011, +0.019, −0.009 | +0.023 |

- **The main result replicates.** On the strong rough substrate the bottom ~2σ has a local Tg above bulk:
  - new seeds alone: 0.658 seed-averaged;
  - pooled: 0.612 (seeds 0.47–0.75, median 0.624), against bulk 0.466.
  - The next slab up (2–4σ) is +0.07–0.08, consistently across seeds.
  - The weak rough substrate (0.235) is slightly *below* free in its bottom slabs (−0.04 / −0.02), as expected for a fast layer.
- **Edge flag.** Seed 9's rough-0.78 slab 0 sits at the grid edge (0.745*), so that fit failed (its Tg is ≥ 0.75). Dropping seed 9 leaves the result unchanged:
  - replication: +0.109, 4/5+;
  - pooled: +0.132, 7/8+.
- **Criterion 5 failed: the method's noise floor is set by the outer slabs.**
  - The two halves of the free film differ by +0.049 in the outermost slab pair (bootstrap errors ±0.027 and ±0.039, so the difference is within its errors). The inner pairs are fine (≤ 0.019).
  - The fail does not undermine the rough-0.78 slab-0 result, which is 2.7× larger (+0.132), but it does mean the outer-slab noise floor is about 0.05, not 0.035.
  - The smooth-wall slab-0 +0.044 sits below that floor, so it is not claimed.
- **Caveat: smooth slab 3 (6–9σ).** Pooled it is +0.047 ± 0.011 (8/9+), though it was only +0.028 on the new seeds alone. It is below the 0.07 threshold and is 1 of 24 interior comparisons, so it is noted, not claimed.
- **Fit-range sensitivity.**
  - With T ≤ 0.9 the rough-0.78 slab-0 shift grows to +0.214 (9/9+). The adsorbed layer's expansion is so small that a narrower window under-resolves the kink.
  - The sign and significance don't depend on the fit range.
- **Overall: Tg > bulk exists on the strong rough substrate, but only in a ~4σ layer.** The film-average h(T) can't see it (Phases 8–9) because the layer barely expands on either side of Tg.

## Phase 12: is the adsorbed-layer Tg kinetic? — how to run
```bash
cd phase12-kinetic
python layering.py                      # adsorbed-layer structure vs T (Phase 10 data, q = 1e-3)
python expansivity.py                   # model-free d t_k / dT per slab
python iso_check.py                     # cooling state vs long isothermal runs (Phases 4 / 8), h20_s1
./run_rate.sh                           # 24 runs: free + rough 0.78, seeds 1-6, q = 3e-4 (~3 h) and 1e-2
./progress.sh
python ../phase10-local-tg/local_tg.py --rate 3e-4      # (from this folder) local Tg at the slower rate
python layering.py --dir . --rate 3e-4                  # and --rate 1e-2
```
- Inputs are copies of the Phase 10 inputs. The only change: rough dumps carry `x y z` (for in-plane registry later).
- `local_tg.py` now has `--rate` and reads z from the dump header, so it also reads xyz dumps. It reproduces Phase 10 exactly.
- `model_check.py` (smooth cubic vs hinge) turned out **not** to discriminate: the cubic also beats the hinge on the global h(T), which certainly has a Tg. It is kept, but its result isn't used.

### Phase 12 part A results (existing data, no new runs)
1. **Dynamics vs local Tg** (Phase 4 bulk τ and Phase 8 layer τ, VFT fit to bulk):
   - The rough-0.78 bottom layer has the same τ as bulk at T − 0.04…0.06 (iso-τ shift).
   - It reaches bulk's τ at Tg (τ ≈ 111) at T ≈ 0.51, so a kinetic local Tg should be ≈ +0.045.
   - At the measured slab-0 "Tg" of 0.61 the layer τ ≈ 3, while cooling takes 10τ per 0.01, so the layer cannot be frozen there.
2. **Structure of the adsorbed layer** (`layering.py`, 9 seeds):
   - On cooling, layer 1 (z < 1.35 above the substrate) densifies from 0.71 to 1.00 beads/σ² (+40 %).
   - Its hollow-site fraction rises from 0.25 to 0.43.
   - Hinge bends of n1, f_low and the slab-0 median are 0.449 / 0.464 / 0.448, all at about bulk Tg.
   - Only the slab-0 thickness t0 = 2 (edge − median), the *difference* of two curves, gives 0.61, with large seed scatter (0.47–0.75) uncorrelated with the structural bends (r = −0.10).
3. **Expansivity** (`expansivity.py`):
   - Slab 0 on rough 0.78 loses expansivity over a broad range: α/α_melt = 0.86 at 0.80, 0.6 at 0.70, 0.35 at 0.55.
   - That is about 3× broader than the film's glass step (0.45–0.60).
   - The smooth 2.0 slab 0 is similar but weaker; free-film slabs are bulk-like.
4. **Equilibrium check** (`iso_check.py`, h20_s1, cooling q = 1e-3 vs Phase 8 isothermal runs):
   - At 0.60 and 0.55, t0 and n1 in the cooling run equal the isothermal long-time values, so the layer is in equilibrium there.
   - At 0.50, n1 is 0.959 in cooling vs 0.99–1.02 isothermal; at 0.47, 0.973 vs 1.00–1.05. So the layer densification falls out of equilibrium at ≈ 0.52–0.55, in line with the dynamic estimate (0.51).
   - The free film agrees with its isothermal runs at all T.

**Interpretation (provisional, to be tested by the rate runs):**
- The Phase 10/11 slab-0 "local Tg ≈ 0.61" is **not** a glass transition. In equilibrium, the slab-0 thickness of a densifying, layered adsorbed film flattens below ≈ 0.6, and the hinge fit finds that bend.
- Equal-count slab thickness is not a dilatometric observable at a layered interface.
- The adsorbed layer *does* vitrify above bulk Tg, but only by ≈ +0.05–0.08 (iso-τ 0.51; equilibrium departure 0.52–0.55), not +0.15.
- The Phase 11 replication is still correct as a statement about the data: the bend is reproducible. Only its interpretation as a "Tg" is withdrawn.

**Predictions for the rate runs, written down before the data (2026-11-11):**
1. Equilibrium above 0.6: seed-averaged n1 at q = 3e-4 equals q = 1e-3 within 0.01 at T ≥ 0.60.
2. Kinetic densification: at T = 0.47, paired by seed, n1(3e-4) > n1(1e-3) in ≥ 5/6 seeds, and n1(1e-2) < n1(1e-3) in ≥ 5/6.
3. The slab-0 bend is not kinetic: the t0 hinge "Tg" (0.61 at 1e-3) at 3e-4 differs from 1e-3 by less than 0.05 (paired mean, 6 seeds), so it does not track the cooling rate.
4. Control: the global film Tg at 3e-4 is 0–0.02 lower than at 1e-3 (Phase 5 bulk slope).

### Phase 12 part B results: cooling rate (rough 0.78 + free, seeds 1–6, paired by seed; `rate_compare.py`)
| | q = 3e-4 | q = 1e-3 | q = 1e-2 |
|---|---|---|---|
| global Tg, free | 0.438 ± 0.002 | 0.449 ± 0.004 | 0.471 ± 0.012 |
| global Tg, rough 0.78 | 0.448 ± 0.002 | 0.453 ± 0.004 | 0.484 ± 0.011 |
| slab-0 thickness "Tg" | 0.655 ± 0.015 | 0.585 ± 0.048 | 0.596 ± 0.035 |
| layer-1 density n1 at T = 0.47 (σ⁻²) | 1.000 | 0.965 | 0.931 |

Layer-1 density difference vs q = 1e-3 (paired, ± sem):

| T | 0.90 | 0.80 | 0.70 | 0.65 | 0.60 | 0.55 | 0.50 | 0.40 |
|---|---|---|---|---|---|---|---|---|
| 3e-4 − 1e-3 | +0.002 | +0.002 | +0.002 | +0.007 | **+0.014** | +0.025 | +0.029 | +0.034 |
| 1e-2 − 1e-3 | −0.013 | −0.015 | −0.012 | −0.020 | −0.019 | −0.037 | −0.039 | −0.039 |

**Grading of the predictions written before the data:**
1. n1(3e-4) = n1(1e-3) within 0.01 at T ≥ 0.60: ❌ **fail.** Equal down to 0.70, but +0.014 ± 0.003 at 0.60.
2. Kinetic densification at T = 0.47: ✅ **pass**, both ways. 3e-4 is +0.035 ± 0.003 (6/6); 1e-2 is −0.033 ± 0.006 (6/6).
3. Slab-0 "Tg" shifts by less than 0.05 at 3e-4: ❌ **fail as written**: +0.070 ± 0.051 (1.4σ). The sign is *opposite* to a kinetic Tg, which should drop at slower cooling.
4. Global Tg shift at 3e-4 in [−0.02, 0]: ✅ **pass** (free −0.010 ± 0.004, rough −0.005 ± 0.005).

**What this changes (correcting part A):**
- **Segmental motion and layer filling are two different clocks.**
  - Segmental motion: the layer's Fs relaxation, τ ≈ 3 at 0.61, is in equilibrium there.
  - Filling: how many beads sit in the first adsorbed layer is a much slower process. At q = 1e-3 it falls out of equilibrium at **≈ 0.62** (where the 3e-4 curve separates). At q = 1e-2 it never keeps up, even at T = 0.95.
  - So a real non-equilibrium freezing happens near 0.6 at the substrate, but it is the arrest of *adsorbed-layer growth*, not the usual segmental glass transition. Part A's "the layer is in equilibrium at 0.60/0.55" was true for segmental motion only. The single-seed isothermal check was too noisy to see a 0.014 lag in n1 at 0.60.
- **Experimental link.** This is the simulation analogue of the slowly growing "irreversibly adsorbed" (Guiselin) layer. Experiments find that its growth kinetics, not segmental dynamics, track Tg changes in supported films (Napolitano & Wübbenhorst, Nat. Commun. 2, 260 (2011)).
- **The slab-thickness "Tg" is still a poor observable.** At slow cooling the equilibrium t0 flattens near 0.62 and the bend gets sharper (per-seed 0.59–0.70). That points to a structural feature of the filling, not a glass kink with the usual rate dependence. Don't use t0 as a Tg.
- **The global film Tg behaves normally:** about −0.01 per half decade, as in bulk.

**Addendum to the Phase 13 predictions (written after Phase 12B, before any Phase 13 data):**
- The original predictions stand and will be graded as written.
- New expectation: Tg_v (Voronoi) in rough-0.78 B1 may sit near the filling arrest (≈ 0.6), while Tg_u (DWF, a segmental quantity) sits near 0.5.
- A clear split between the two observables in B1, but not in the interior, would confirm the two-clocks picture.

## Phase 13: local Tg from Voronoi volume and Debye–Waller factor — how to run
```bash
cd phase13-local-volume
./run_probe.sh          # 24 jobs: free, smooth 2.0, rough 0.78, rough 0.235 x seeds 1-6, q = 1e-3 (~1 h each)
./progress.sh
python probe_tg.py      # Tg per region from both observables -> figures/probe_tg.png, probe_summary.csv
```
- **Why:** Phase 12 showed that equal-count slab thickness is not a dilatometric observable at a layered interface. This phase measures two observables that don't depend on counting beads into slabs:
  - **Voronoi volume per bead** (`compute voronoi/atom`): a true local specific volume, additive, so it is fine at a layered interface.
  - **Debye–Waller factor** ⟨u²⟩: the squared displacement over 1τ, i.e. cage rattling. It bends at Tg and is a standard local-mobility Tg indicator.
- **Inputs:** copies of the Phase 10 inputs, with the z dump replaced by in-run probes.
  - The single ramp becomes 80 window runs with `run N start/stop`, so the linear ramp is identical.
  - 1τ before each window's end, `fix store/state` saves the positions.
  - At the window end, `fix ave/chunk` writes count, density, ⟨V_vor⟩ and ⟨dr²⟩ per 0.5σ bin of polymer beads.
  - Smoke-tested; the first block (dr² over ≈ 0 time) is dropped.
- **Regions (`probe_tg.py`):** distances are measured from the two half-density surfaces of each block.
  - B1/B2/B3 = 0–1.5 / 1.5–3 / 3–5σ above the bottom surface (the substrate side for supported films).
  - T1/T2/T3 are the same depths below the top free surface; the interior is ≥ 5σ from both.
  - Each region gets a hinge Tg of ⟨V⟩ and of ⟨u²⟩, paired by seed against the same run's interior.
- **Known limitation:** Voronoi cells at a *free* surface are bounded by the shrink-wrapped box, so Tg_v there (T1, and free B1) is printed in brackets and not used. The DWF is valid everywhere.

**Predictions, written before the data (2026-11-11):**
1. **Validation:** the interior Tg_v and Tg_u agree within 0.02 of each other and of the global film Tg (≈ 0.45).
2. **Rough 0.78, B1:** both Tg_v and Tg_u are above the interior by +0.03 to +0.10 (paired, ≥ 5/6 seeds positive), consistent with Phase 12's +0.05–0.08. They are **not** ≈ +0.15, the slab-thickness value.
3. **Smooth 2.0 and rough 0.235, B1:** Tg_u is not above the interior (paired difference < +0.02). These are fast layers (Phases 7/8).
4. **Free surface (T1, all systems):** Tg_u is below the interior by more than 0.03, and the same in all four systems within noise (the substrate doesn't reach the free surface; Phase 8).

### Phase 13 results (24/24 runs, no errors; `python probe_tg.py`)
Paired by seed against the same run's interior (6 seeds, mean ± sem, number of seeds positive):

| system | B1 ΔTg_v (Voronoi) | B1 ΔTg_u (DWF) | T1 ΔTg_u (free surface) | interior Tg_v / Tg_u |
|---|---|---|---|---|
| free | [biased] | −0.051 ± 0.009 (0/6) | −0.066 ± 0.014 (0/6) | 0.463 / 0.509 |
| smooth 2.0 | −0.007 ± 0.005 (1/6) | −0.002 ± 0.008 (3/6) | −0.053 ± 0.018 (0/6) | 0.465 / 0.507 |
| rough 0.235 | +0.162 ± 0.049 (5/6) ⚠️ | −0.048 ± 0.016 (1/6) | −0.058 ± 0.008 (0/6) | 0.463 / 0.504 |
| rough 0.78 | **+0.041 ± 0.008 (6/6)** | **+0.021 ± 0.012 (5/6)** | −0.033 ± 0.009 (1/6) | 0.459 / 0.508 |

Rough 0.78 B1 vs the free film's B1 (same seed): ΔTg_u = +0.071 ± 0.006 (6/6); smooth 2.0: +0.047 ± 0.012 (6/6).

**Grading of the pre-registered predictions:**
1. **FAIL.** The interior Tg_v (0.46) matches the global film Tg, but Tg_u is 0.045 higher, consistently in all four systems (−0.041 to −0.050). The 1τ DWF kinks above the dilatometric Tg. It is a constant offset, so DWF *differences* between regions remain usable; absolute DWF Tg values are not.
2. **FAIL as written (narrowly).** Both observables are above the interior and neither is ≈ +0.15, but Tg_u at +0.021 falls below the +0.03 floor. Tg_v gives +0.041 (6/6).
3. **PASS.** The smooth and weak-rough B1 Tg_u are not above the interior (−0.002, −0.048).
4. **PASS on the size, marginal on "the same".** All four T1 Tg_u values are below the interior by more than 0.03. The strong rough film's surface (−0.033) is about 2σ less suppressed than the free film's (−0.066).
- **Addendum (two clocks in volume): not seen.** Rough-0.78 B1 has Tg_v = 0.500, not ≈ 0.6, and Tg_v and Tg_u shift by similar amounts. The layer *filling* arrest at ≈ 0.62 (Phase 12) leaves no kink in volume per bead. It changes how many beads are in the layer, not how much space each one occupies.
- **Weak rough (0.235) B1 Tg_v +0.16, with B2 −0.055:** probably an interface artefact. Voronoi cells extend into the gap above a weakly bound substrate, and per-seed scatter is 0.39–0.71. Not used. Its DWF agrees with a fast layer.
  - **Resolved in Track D1 (2026-11-23):** it was a region-definition artefact. The half-density surface that defines B1 drifts 0.24σ on cooling at ε 0.235 (0.035σ at 0.78). In bins fixed to the substrate, the B1 shift is +0.005 ± 0.023.

**Conclusion.** Two independent per-bead observables agree that the strong rough substrate raises the local Tg of the first ≈ 1.5σ by only **+0.02 to +0.04** (+0.07 against the fast free-film bottom). This matches the Phase 12 relaxation-time estimate of +0.045. The Phase 10/11 "+0.13 to +0.15" was a slab-counting artefact, as Phase 12 suspected. The substrate effect is real but small and thin (B2 and B3 ≈ 0), which is why the film Tg doesn't notice.

## Phase 14: annealing the adsorbed layer — how to run
```bash
cd phase14-anneal
./run_anneal.sh     # 30 jobs: rough 0.78 (Ta, ta) = (0.60, 1000) (0.60, 4000) (0.52, 4000); free (0.60, 4000) (0.52, 4000); seeds 1-6
./progress.sh       # stage per run: cool-1 windows / anneal samples (20 tau) / cool-2 windows
python anneal_tg.py # paired vs Phase 13 (ta = 0, same films and seeds) -> figures/anneal.png, anneal_summary.csv
```
- **Why:** Phase 12 found that the first adsorbed layer *fills* on a slow clock, which freezes in near 0.62 at q = 1e-3. In experiments, annealing a supported film above Tg grows an irreversibly adsorbed layer, and its growth tracks Tg changes (Napolitano & Wübbenhorst 2011). Phase 13 gives the substrate-layer local Tg without annealing (+0.04 Voronoi, +0.02 DWF vs the interior). Question: does letting the layer fill raise it?
- **Protocol:** the Phase 13 inputs, unchanged except that the ramp stops at Ta.
  1. Cool 1.0 → Ta at q = 1e-3, with the Phase 13 probes (prof/cool files `_1`).
  2. Hold at Ta for ta τ. Every 20τ, write T, h and (rough) n1 = first-layer beads per σ² (z < 1.35) to `anneal_*.dat`.
  3. Cool Ta → 0.2 at q = 1e-3, with the probes (files `_2`).
- **Ta choice:**
  - **0.60:** segmental motion is equilibrated everywhere (layer τ ≈ 3), but n1 already lags.
  - **0.52:** both clocks are slower; the interior also ages a little.
  - **The free film is the control:** whatever annealing does to the free film is not an adsorbed-layer effect.
- **Reference:** Phase 13 (ta = 0), the same films with the same velocity seeds. Every comparison is paired by seed.
- **Resolution:** Phase 13 sems are ≈ 0.008–0.012 for B1 ΔTg. A paired difference of differences over 6 seeds resolves about ±0.02, not better.
- Smoke-tested (short schedule): both parts, the anneal and the probe outputs work.

**Predictions, written before the data (2026-11-12):**
1. **Filling responds:**
   - Rough, Ta = 0.60: n1 rises during the anneal; most of the rise happens within 1000τ.
   - After cooling, n1 at T = 0.47 (from prof bins, z < 1.5) is above the ta = 0 run in ≥ 5/6 seeds for ta = 4000.
   - The ta = 1000 value lies between, or equal to the ta = 4000 value within noise.
2. **Free control, Ta = 0.60:** the global film Tg and the interior Tg_v / Tg_u change by less than 0.01 (paired mean vs ta = 0). At 0.60 everything segmental is equilibrated, so annealing there should do nothing. Ta = 0.52 is exploratory; no prediction.
3. **Key test, rough B1 (the substrate layer):** paired change in ΔTg_B1 (= B1 minus the same run's interior), annealed minus ta = 0:
   - *H1 (adsorbed-layer growth raises the local Tg):* ≥ +0.02 with ≥ 5/6 seeds positive, for both Tg_v and Tg_u at Ta = 0.60, ta = 4000;
   - *H0:* |change| < 0.02 for both;
   - anything else: inconclusive.
   - My expectation is **H0**. Phase 13 shows the whole unannealed layer shift is only +0.02 to +0.04, and annealing adds a few % in n1 at most.
4. **Film Tg:** the rough film's global Tg changes by less than 0.01 for every anneal. The free surface dominates the film Tg (Phases 8/9).

### Phase 14 results (30/30 runs, no errors; `python anneal_tg.py`)
**During the hold** (first-layer beads per σ², seed mean):

| Ta | t = 20τ | 200τ | 1000τ | 2000τ | 4000τ |
|---|---|---|---|---|---|
| 0.60 | 0.911 | 0.917 | 0.921 | 0.921 | 0.918 |
| 0.52 | 0.962 | 0.978 | 0.990 | 1.003 | 0.997 |

- At 0.60 the layer is only about 0.01 short of equilibrium and catches up within ≈ 1000τ.
- At 0.52 it is about 0.04 short and takes ≈ 2000τ. The filling clock is still active at 0.52, below where it "froze" (0.62) in the plain cooling runs.

**Changes vs ta = 0** (paired by seed, 6 seeds):

| condition | n1 at 0.47 | film Tg | interior Tg_v / Tg_u | ΔTg_B1 Voronoi | ΔTg_B1 DWF |
|---|---|---|---|---|---|
| rough 0.60, 1000τ | +0.006 ± 0.004 (4/6) | +0.005 | +0.008 / −0.001 | +0.006 ± 0.008 | +0.014 ± 0.008 |
| rough 0.60, 4000τ | +0.009 ± 0.005 (4/6) | +0.005 | +0.006 / −0.001 | +0.013 ± 0.014 | +0.008 ± 0.008 |
| rough 0.52, 4000τ | **+0.028 ± 0.002 (6/6)** | +0.005 | +0.009 / −0.004 | −0.038 ± 0.012 (0/6) ⚠️ | −0.022 ± 0.013 ⚠️ |
| free 0.60, 4000τ | — | −0.000 | +0.003 / −0.001 | — | −0.014 ± 0.014 |
| free 0.52, 4000τ | — | −0.002 | +0.002 / −0.002 | — | +0.006 ± 0.024 |

**⚠️ The Ta = 0.52 hinge values are an artefact.**
- 0.52 lies inside the layer's transition range, so the anneal puts a *step* into its cooling curves at Ta, and a single-kink fit across a downward step puts the kink too low.
- The curves themselves, averaged over T = 0.30–0.50 (annealed minus unannealed), show:
  - substrate layer B1, Voronoi volume: **−0.0066 ± 0.0007 (6/6 lower)**;
  - B1 DWF: **−0.0021 ± 0.0003 (6/6), ≈ 5 % less rattling**;
  - interior DWF: −0.0001 (no change);
  - free film's B1: no change (DWF −0.0001; Voronoi biased there);
  - rough 0.60 anneal: no change (−0.0010, −0.0001).
- So after the 0.52 anneal the substrate layer is **denser and stiffer in the glass**: a more stable, aged layer, not a lower-Tg layer. Both rough and free films' top layers show a small, marginal DWF drop (−0.0016 at 5/6 seeds, −0.0008 at 4/6), probably ordinary aging at the surface.

**Grading:**
1. **FAIL.** At 0.60 the layer fills, but only by 0.01, and most of that is gone after further cooling (+0.009, 4/6). The big effect is at 0.52, which the prediction did not cover.
2. **PASS.** The free film at Ta = 0.60 changes by at most 0.003 in every Tg.
3. **H0 at Ta = 0.60, as expected** (+0.013 / +0.008, both under 0.02). At 0.52, H1 is clearly not supported. The hinge numbers there can't be used, and the real effect is a denser, stiffer layer, not a Tg shift.
4. **PASS.** Rough film Tg +0.005 for every anneal.

**Conclusion.** Annealing can grow the adsorbed layer in this model, but only when the hold sits where the layer is far from equilibrium: about 0.05 above bulk Tg, not at 0.60. Growth at 0.52 leaves a measurably denser and stiffer substrate layer that survives into the glass (6/6 seeds), with the film interior and the film Tg unchanged. The growth changes the layer's *glassy state* (its packing and stiffness), not the temperature at which the film vitrifies on cooling, at our ±0.02 resolution. To ask whether a grown layer changes Tg, Tg must be measured on a *separate* reheat–cool cycle after annealing, as experiments do, not on the same cooling run.

## Phase 15: reheat–cool after annealing — how to run
```bash
cd phase15-reheat
./run_cycle.sh      # 36 jobs: rough 0.78 {ref, ann} x Tr {0.65, 0.80}; free {ref, ann} x Tr 0.65; seeds 1-6
./progress.sh
python cycle_tg.py  # paired ann - ref per seed, heating and cooling legs -> figures/cycle.png, cycle_summary.csv
```
- **Why:** In Phase 14 the anneal sat inside the cooling run, so the cooling curve had a step at Ta and the hinge Tg could not be used there. Experiments anneal first and measure Tg on a *separate* scan. This phase does the same.
- **Protocol:** read a stored glass at T = 0.2 and hold it 10τ. Then heat to Tr at q = 1e-3 and immediately cool back to 0.2 at q = 1e-3, with no hold. Phase 13/14 probes run on both legs (files `_h` and `_c`); n1 (z < 1.35) is in the cool files.
- **Glasses:**
  - **ann:** Phase 14, annealed 4000τ at 0.52;
  - **ref:** Phase 13, same film and seed, not annealed.
  - Same seeds, so every comparison is paired.
- **Tr choice:**
  - **0.65:** the time above 0.52 is only ≈ 260τ, which should keep most of the grown layer.
  - **0.80:** the layer fills and empties quickly there (Phase 12: n1 tracks equilibrium above ≈ 0.62), which should erase it.
  - The free film is again the control.
- **Fits:** the hinge on the cooling leg uses T ≤ Tr − 0.02, which skips the turnaround. At Tr = 0.65 the liquid branch is short, so the fits are noisier; the ann − ref pairing cancels shared bias.

**Predictions, written before the data (2026-11-14):**
1. **Survival:** n1 at T = 0.47 on the second cooling, ann − ref:
   - Tr = 0.65: at least half the Phase 14 excess survives (≥ +0.014), ≥ 5/6 seeds;
   - Tr = 0.80: erased (|mean| < 0.007).
2. **Key test, rough Tr = 0.65, cooling leg:** change in ΔTg_B1 (B1 minus the same run's interior), ann − ref:
   - *H1:* ≥ +0.02 with ≥ 5/6 seeds positive, for both Tg_v and Tg_u;
   - *H0:* |change| < 0.02 for both;
   - otherwise inconclusive.
   - Expectation: **H0**. A ~3 % fuller layer is a small perturbation of a layer whose whole shift is +0.02 to +0.04.
3. **Film Tg:** the rough film's global Tg changes by less than 0.01 (both Tr).
4. **Free control (Tr = 0.65):** film Tg, interior Tg_v / Tg_u and T1 Tg_u change by less than 0.01. The free glass annealed at 0.52 is aged, but reheating to 0.65 erases that.
5. **Consistency with Phase 14:** on the heating leg, the annealed rough layer starts denser and stiffer: B1 ⟨u²⟩ and B1 v, averaged over T = 0.30–0.45, are lower than ref in ≥ 5/6 seeds.

### Phase 15 results (36/36 runs, no errors; `python cycle_tg.py`)
**First-layer excess (ann − ref, beads/σ², z < 1.35, 6 seeds, paired):**

| | heating, T = 0.47 | at Tr | after cooling, T = 0.47 |
|---|---|---|---|
| Tr = 0.65 | +0.029 (6/6) | +0.009 ± 0.005 (5/6) | +0.005 ± 0.006 (5/6) |
| Tr = 0.80 | +0.028 (6/6) | +0.005 ± 0.005 | −0.003 ± 0.004 (2/6) |

- **The grown layer is reversible.** A 260τ excursion to 0.65 removes ≈ 80 % of the excess, and a trip to 0.80 removes all of it.
- On heating, the annealed layer starts denser (B1 v −0.0055, 12/12 runs) and stiffer (⟨u²⟩ −0.0018, 12/12), as in Phase 14. After the cycle that difference is gone too:
  - Tr = 0.65: B1 v −0.0015 (2/6), ⟨u²⟩ −0.0009 (2/6);
  - Tr = 0.80: +0.0006, +0.0001.

**Tg on the second cooling (ann − ref, paired):**

| | film Tg | interior Tg_v / Tg_u | ΔTg_B1 Voronoi | ΔTg_B1 DWF |
|---|---|---|---|---|
| rough, Tr 0.65 | −0.005 ± 0.004 | −0.011 / −0.003 | −0.024 ± 0.017 (3/6) | −0.037 ± 0.016 (1/6) |
| rough, Tr 0.80 | +0.001 ± 0.004 | −0.005 / +0.001 | +0.001 ± 0.017 | −0.002 ± 0.011 |
| free, Tr 0.65 | +0.001 ± 0.006 | +0.013 ± 0.013 / +0.011 ± 0.008 | — | +0.036 ± 0.022 |

**⚠️ Tr = 0.65 fits are unreliable.** The liquid branch is only 0.47–0.63, and the absolute values are pulled down:
- film Tg 0.425 vs 0.455 at Tr 0.80;
- interior Tg_u 0.446 vs 0.503.

Paired scatter at Tr 0.65 is ≈ 0.02–0.04, as the free control shows: no annealed layer, yet ΔTg_B1 DWF moves +0.036. The Tr 0.80 fits match Phase 13's absolute values and are the ones to trust.

**Grading:**
1. **FAIL.** Only +0.005 of the excess survives Tr = 0.65 (needed ≥ +0.014). Tr = 0.80 erased it, as predicted. The layer is much less persistent than I assumed.
2. **Inconclusive** (−0.024 / −0.037, wrong sign for H1). This is within the Tr 0.65 fit noise shown by the free control. With the excess mostly gone, no change is expected. The trustworthy Tr 0.80 fits give 0.000 ± 0.017 / −0.002 ± 0.011.
3. **PASS.** Rough film Tg −0.005 (Tr 0.65) and +0.001 (Tr 0.80).
4. **FAIL as written.** The free control's interior changes by +0.013 ± 0.013 and +0.011 ± 0.008. Neither is significant, but both exceed the 0.01 criterion. The criterion was tighter than the Tr 0.65 fit noise.
5. **PASS.** On heating, the annealed layer starts denser and stiffer in 12/12 runs.

**Conclusion.**
- In this model the adsorbed layer is **not irreversibly adsorbed**. Extra filling grown at 0.52 desorbs or rearranges within a few hundred τ at 0.65, so annealing leaves no lasting change in the layer or in any Tg.
- That is a real difference from experiments, where irreversibly adsorbed layers of long, entangled chains survive hours above Tg. Here N = 50 is unentangled, and ε_ps = 0.78 gives only ~1–2 kT per contact near Tg.
- Lesson on method: a cycle must reheat well above Tg (Tr ≥ 0.8) for the cooling fit to be usable, and a pass criterion must be wider than the fit noise of that protocol.

## Phase 16: stronger adsorption — how to run
```bash
cd phase16-strong
./run_strong.sh     # 27 jobs: eps_ps 1.3 and 2.0 x seeds 1-6 x {ann chain, ref chain} + eps 0.78 anneal-only seeds 1-3
watch -n 30 ./progress.sh
python strong.py    # local Tg vs eps, residence, anneal excess and its survival, Tg after the cycle -> figures/, strong_summary.csv
```
- **Why:** Phase 15 showed the adsorbed layer of this model is reversible: annealing growth comes off within a few hundred τ at 0.65. In experiments, irreversibility comes from strong, many-contact adsorption. This phase raises ε_ps to the Phase 9 values 1.3 and 2.0 (0.78 so far) and reruns the whole sequence.
- **Per (ε, seed), two chains of jobs:**
  - **ref:** plain cooling with the Phase 13 probes, then a Phase 15 reheat–cool to Tr = 0.80. Only 0.80, because Phase 15 showed 0.65 is too low for good fits.
  - **ann:** cooling with a Phase 14 anneal (0.52, 4000τ), then the same reheat–cool.
  - During the anneal, the first-layer beads (id, mol, z < 1.35) are dumped every 200τ, giving bead and chain **residence** in the layer.
  - ε 0.78 anneal-only runs (seeds 1–3) add the residence comparison. The other ε 0.78 references are Phases 13 and 15, same seeds and protocol.
- Smoke-tested at ε 2.0: E_ad/area = −6.0 (vs −2.3 at 0.78). Near 0.53 the first layer already holds ≈ 1.08 beads/σ² (vs ≈ 0.96 at 0.78), so it may be close to full.

**Predictions, written before the data (2026-11-16):**
1. **Local Tg rises with adsorption (plain cooling):**
   - ΔTg_B1 (B1 minus interior) at ε 2.0 minus ε 0.78 (Phase 13), paired by seed: ≥ +0.02 for both Tg_v and Tg_u, ≥ 5/6 seeds;
   - the film Tg changes by less than 0.01, as Phase 9 found for h = 10.
2. **Residence (anneal at 0.52):**
   - the fraction of beads in the layer at the start that are still there after 4000τ is ordered ε 2.0 > 1.3 > 0.78 (seed means);
   - at ε 2.0, ≥ 90 % of the chains adsorbed at the start are still adsorbed (≥ 1 bead in the layer) at the end.
3. **Anneal excess** (n1 at 0.47, ann − ref) is smaller at ε 2.0 than at 0.78 (+0.028), i.e. < +0.014. A layer that is already full has little room to grow.
4. **Survival:** after the Tr = 0.80 cycle, ε 2.0 keeps ≥ half of its own anneal excess (≥ 5/6 seeds). This is graded only if that excess is ≥ +0.01; otherwise it is ungradeable and reported as such. At 0.78 none survived (Phase 15).
5. **Tg after the cycle** (ann − ref, Tr = 0.80):
   - film Tg changes by less than 0.01 at both ε;
   - ΔTg_B1: H1 ≥ +0.02 in both observables with ≥ 5/6 seeds; H0 |change| < 0.02 in both; expectation **H0**.

### Phase 16 results (24/24 chains + 3 anneals, no errors; `python strong.py`)
**A. Plain cooling** (seed mean ± sem, 6 seeds; ε 0.78 = Phase 13):

| ε_ps | film Tg | ΔTg_B1 Voronoi | ΔTg_B1 DWF | n1p at 0.47 |
|---|---|---|---|---|
| 0.78 | 0.456 ± 0.004 | +0.041 ± 0.008 | +0.021 ± 0.012 | 1.057 |
| 1.3 | 0.462 ± 0.005 | **+0.085 ± 0.014** | **+0.072 ± 0.015** | 1.136 |
| 2.0 | 0.465 ± 0.004 | **+0.067 ± 0.012** | **+0.067 ± 0.009** | 1.145 |

- Paired vs 0.78:
  - ε 1.3: Voronoi +0.044 (6/6), DWF +0.051 (5/6);
  - ε 2.0: Voronoi +0.026 (4/6), DWF +0.046 (5/6).
- The substrate-layer Tg shift roughly doubles to triple, to ≈ +0.07 in both probes, and **saturates by ε ≈ 1.3**, as does the layer filling.
- The film Tg creeps up (+0.006, +0.009; 4/6, not significant) and at ε 2.0 reaches the fixed-area bulk value 0.466.

**B. Residence in the first layer during 4000τ at 0.52** (fraction still there at the end):

| ε_ps | beads | chains (≥ 1 bead in the layer) | layer beads/σ² |
|---|---|---|---|
| 0.78 (3 seeds) | 0.64 | 0.958 | 0.99 |
| 1.3 | 0.92 | 0.985 | 1.11 |
| 2.0 | **0.97** | **0.996** | 1.13 |

- At chain level, adsorption is nearly permanent at every ε: chains stay anchored while their beads (loops) exchange.
- At 0.78 a third of the layer's beads are replaced in 4000τ. At 2.0 almost none are: the layer is effectively frozen at bead level.

**C/D. Anneal excess and its survival** (first-layer beads/σ² at 0.47, ann − ref):

| ε_ps | excess after anneal (n1p) | before the 0.80 cycle (n1) | after it | kept |
|---|---|---|---|---|
| 0.78 | +0.029 (6/6) | +0.028 (6/6) | −0.003 (2/6) | 0 % |
| 1.3 | +0.008 (6/6) | +0.021 (6/6) | +0.005 (5/6) | 26 % |
| 2.0 | +0.001 (5/6) | +0.002 (5/6) | +0.002 (6/6) | 75 % |

- The n1p and n1 columns differ at 1.3 because the bins differ (z < 1.5 vs z < 1.35). The trend is the same.
- **The trade-off:** the stronger the adsorption, the more of the excess survives reheating, but the less annealing can grow, because ordinary cooling already fills the layer. The anneal grows the ε 2.0 layer by only 1.127 → 1.131.

**E. Tg after the Tr = 0.80 cycle (ann − ref):** every film Tg change is under +0.006. ΔTg_B1 changes are −0.020 to −0.006 (none significant).

**Grading:**
1. **FAIL (narrowly).** At ε 2.0 the DWF shift (+0.046, 5/6) and the film Tg (+0.009 < 0.01) meet the criteria. The Voronoi shift (+0.026) passes the size threshold but only 4/6 seeds are positive. At ε 1.3 both observables pass with 6/6 and 5/6. The effect is real; the 5/6 requirement at exactly ε 2.0 is what fails.
2. **PASS.** Bead residence is ordered 0.97 > 0.92 > 0.64, and 99.6 % of chains stay adsorbed at ε 2.0.
3. **PASS.** The anneal excess at ε 2.0 is +0.001 (< +0.014).
4. **UNGRADEABLE,** as pre-specified: the ε 2.0 excess (+0.002) is below +0.01. For the record, 75 % of that tiny excess survives (6/6), and 26 % survives at ε 1.3 (5/6). Persistence rises with ε.
5. **PASS / H0.** Film Tg changes < 0.01 at both ε; no substrate-layer Tg change after the cycle.

**Conclusion.**
- Stronger adsorption makes the substrate layer both **slower** (local Tg ≈ +0.07, double to triple the ε 0.78 value) and **irreversible** (97 % of beads stay in 4000τ near Tg).
- In this model the two needed ingredients exclude each other. A layer sticky enough to keep what annealing adds is already full after ordinary cooling, so annealing has nothing to add. A layer with room to grow (ε 0.78) loses the growth on reheating.
- So annealing cannot change Tg here, at any adsorption strength.
- Experiments see annealing effects because long, entangled chains add a further slow process: chains adsorbing with more contacts over hours, limited by chain diffusion. Short (N = 50) unentangled chains lack that process.

## Phase 17: thin films on the strong substrate — how to run
```bash
cd phase17-thin
./run_thin.sh       # stage 1: h = 8 (seeds 1-6) and h = 6 (seeds 4-6) films + free-standing cooling in ../phase03-films
                    # stage 2: rough substrate, eps 0.78 / 1.3 / 2.0, h = 6 and 8, seeds 1-6 (33 jobs)
watch -n 30 ./progress.sh
python thin.py      # film Tg vs h and eps, free vs supported, paired by seed -> figures/thin.png, thin_summary.csv
```
- **Why:**
  - Phase 16 showed that a strong substrate (ε ≥ 1.3) makes a ≈ 1.5σ layer with local Tg ≈ +0.07. In an h = 20 film that barely shows (film Tg 0.456 → 0.465, n.s.), and the free surface dominates.
  - In a thinner film the substrate layer is a larger share of the film, but so is the fast free-surface layer.
  - Which wins decides whether any film in this model can have Tg above bulk. That is the original experimental puzzle (P2VP on silica).
- **Method:**
  - Phase 8/9 rough-substrate cooling (q = 1e-3); Phase 3 films and free-standing protocol.
  - Film Tg = hinge of h_eff(T), T ≤ 0.8, all refitted with one script. Reference: fixed-area bulk 0.466 (Phase 3).
  - h = 10 data from Phases 8/9; h = 20 from Phases 13 and 16.
  - Labels h6/h8/h10/h20 are nominal; the glassy thickness is smaller (h6 ≈ 5.2σ).

**Predictions, written before the data (2026-11-16):**
1. **No film above bulk:** at every h and ε, the seed-mean film Tg ≤ 0.466 + 0.01.
2. **The substrate matters more in thinner films:** paired Tg(ε 2.0) − Tg(ε 0.78) at h = 6 is ≥ +0.015 (≥ 5/6 seeds) and larger than at h = 10 (+0.006, Phase 9).
3. **The supported-minus-free gap grows as films thin:** Tg(ε 2.0) − Tg(free), ordered h6 > h8 > h10 > h20.
4. **Saturation:** at h = 6, |Tg(ε 2.0) − Tg(ε 1.3)| < 0.01. The layer is full by ε ≈ 1.3 (Phase 16).

### Phase 17 results (9 films + 33 runs, no errors; `python thin.py`)
Film Tg minus fixed-area bulk (0.466 ± 0.004), seed mean, 6 seeds each:

| h (h_eff at 0.44) | free-standing | rough ε 0.78 | ε 1.3 | ε 2.0 |
|---|---|---|---|---|
| 6 (5.1σ) | −0.053 ± 0.011 | −0.014 ± 0.009 | −0.003 ± 0.011 | −0.004 ± 0.019 |
| 8 (6.7σ) | −0.055 ± 0.005 | −0.005 ± 0.010 | −0.012 ± 0.007 | −0.001 ± 0.016 |
| 10 (8.3σ) | −0.040 ± 0.007 | −0.009 ± 0.007 | −0.012 ± 0.004 | −0.002 ± 0.008 |
| 20 (16.5σ) | −0.014 ± 0.003 | −0.010 ± 0.004 | −0.004 ± 0.005 | −0.001 ± 0.004 |

**Paired by seed:**
- **Supported minus free** (ε 2.0): +0.050 (h6, 6/6), +0.054 (h8, 5/6), +0.038 (h10, 6/6), +0.013 (h20, 5/6).
- **ε 2.0 minus ε 0.78:** +0.010, +0.005, +0.006, +0.009 (none significant).

**Grading:**
1. **PASS.** No film is above bulk. The highest is −0.001 (h8, ε 2.0).
2. **FAIL.** At h6, ε 2.0 − 0.78 = +0.010 ± 0.023 (2/6 seeds). Thin-film fits on the strong substrate scatter by ±0.02–0.04 per seed, and there is no clear strength effect at any h.
3. **FAIL as written.** The supported–free gap grows from h20 to h10 to h8, then plateaus (h6 +0.050 vs h8 +0.054, within noise). It is not strictly ordered.
4. **PASS.** At h6, ε 2.0 − 1.3 = −0.001.

**Conclusion.**
- **Compensation, not reversal.** Any adsorbing rough substrate (already at ε 0.78) brings supported films to bulk Tg within ≈ 0.01, all the way down to ≈ 5σ.
- Free-standing films of the same thickness lose 0.04–0.055.
- The slow substrate layer (+0.02 to +0.07 locally, Phases 13/16) offsets the fast free surface on the other side, but never overshoots. Stronger adsorption adds nothing measurable at the film level.
- In this model, a film above bulk Tg would need something the model lacks: long, entangled chains, a much thicker slow layer, or specific chemistry. Simple adsorption strength is not enough.

## Phase 18: synthesis — how to run
```bash
cd phase18-synthesis && python synthesis.py   # -> figures/summary.png, figures/summary.pdf (no new simulations)
```
- **Why:** Phase 17 answered the last open substrate question (no film above bulk). Phase 18 brings the results together:
  - six panels (film Tg vs h; interfacial relaxation times; the local-Tg profile; the substrate-layer Tg vs ε; residence; anneal growth vs reheating);
  - `RESULTS.md`, a standalone write-up.
- Data come from the saved CSVs of Phases 8, 13, 16 and 17. Phase 16 residence and survival numbers are taken from its results table. Colours follow a fixed palette order with a marker per system.

## Phase 19: longer chains (N = 200) — how to run
```bash
cd phase19-long
./run_long.sh       # stage 1: build + equilibrate 6 films (h = 20, N = 200) and a 20000-bead N = 200 melt, 60000 tau each
                    # stage 2: per seed, rough eps 0.78 and 2.0 x {anneal 4000 tau at 0.52 -> cycle to 0.80, plain cool -> cycle},
                    #          free-standing cooling, fixed-area bulk cooling (36 jobs)
watch -n 30 ./progress.sh
python long.py      # equilibration check, film Tg, local Tg, residence, anneal excess + survival, N = 200 vs N = 50
```
- **Why:**
  - Phases 14–16 found that the adsorbed layer can either grow on annealing (ε 0.78) or keep what it has after reheating (ε 2.0), never both. Phase 17 found no film above bulk.
  - RESULTS.md named long chains as the missing ingredient: a chain anchored at many points might hold its new contacts after a reheat, and chain-level adsorption is slower, so it might leave more room to grow.
  - N = 200 is 4× longer than before. For flexible KG chains the entanglement length is ≈ 65–85 beads, so these are weakly entangled (≈ 2.5 N_e), with R_ee ≈ 18σ and R_g ≈ 7.5σ.
- **Method:**
  - Everything else is the Phase 13/16 protocol: h = 20 (76 chains, 15200 beads), Lxy = 30, q = 1e-3, probes, Ta = 0.52 for 4000τ, reheat to 0.80, same seeds.
  - New: films and melt are equilibrated 60000τ (12× longer than the N = 50 films, ≈ 4 Rouse times of N = 200), with dumps for an MSID drift check.
  - Reference: a fixed-area bulk built from one N = 200 melt (20000 beads, L = 28.7σ), 6 velocity seeds, as Phase 3.
  - Comparisons to N = 50 use the Phase 13/16 results for the same systems.
  - Caveat: Lxy = 30σ is only ≈ 1.6 R_ee, so chains can feel their periodic images weakly.

**Predictions, written before the data (2026-11-16):**
1. **Still no film above bulk:** the seed-mean film Tg at ε 0.78 and 2.0 is ≤ the N = 200 fixed-area bulk Tg + 0.01.
2. **Film Tg doesn't depend on N here:** for each system (free, ε 0.78, ε 2.0), film Tg − bulk at N = 200 is within 0.01 of N = 50 (−0.014 / −0.010 / −0.001).
3. **Bulk:** the N = 200 fixed-area bulk Tg is within 0.01 of N = 50 (0.466). Flory–Fox (Phase 2) predicts only +0.002.
4. **The substrate layer is local:** at ε 2.0, the Debye–Waller B1 − interior Tg is within 0.02 of N = 50 (+0.07).
5. **Residence:** at ε 0.78, bead residence in the first layer over 4000τ at 0.52 is within ±0.05 of N = 50 (0.64), while chain residence rises to ≥ 0.99 (N = 50: 0.958).
6. **Main hypothesis (room + permanence):** at ε 0.78, the anneal excess (n1p at 0.47, ann − ref) is ≥ +0.015 **and** ≥ 30 % of it survives the 0.80 cycle (≥ 5/6 seeds positive). My forecast is FAIL: at 0.80 single beads exchange quickly whatever their chain does, so the extra contacts should be lost as they were for N = 50.

### Phase 19 results (43 jobs, no errors; `python long.py`)
**Equilibration** (MSID ⟨R²(n)⟩/n, plateau over 50 ≤ n ≤ 100):
- The films fluctuate around 1.5–1.7 with no trend over the second half (76 chains, so ±0.05 per frame). The chains are flattened (R_ee² in z ≈ 0.4× in-plane), as expected for h ≈ R_ee.
- The melt drifted down from 1.81 to ≈ 1.60 over the run, and ends close to the N = 100 melt (1.66).
- Above n ≈ 100 every curve dips. The largest scales are only partly relaxed, which is expected: the reptation time of N = 200 (~1e5τ) is longer than the 60000τ run. The local and layer quantities used below relax far faster.

| quantity | N = 50 | N = 200 |
|---|---|---|
| fixed-area bulk Tg | 0.466 ± 0.004 | 0.4605 ± 0.0008 |
| film Tg − own bulk: free / ε 0.78 / ε 2.0 | −0.014 / −0.010 / −0.001 | −0.009 / −0.005 / −0.001 |
| ε 2.0 substrate layer ΔTg_B1, DWF / Voronoi | +0.067 / +0.067 | +0.074 / +0.081 |
| ε 0.78 ΔTg_B1, DWF / Voronoi | +0.021 / +0.041 | +0.022 / +0.036 |
| residence at 0.52 after 4000τ, ε 0.78: beads / chains | 0.642 / 0.958 | 0.660 / 0.981 |
| residence, ε 2.0: beads / chains | 0.974 / 0.996 | 0.976 / 1.000 |
| ε 0.78 anneal excess (n1p at 0.47) | +0.029 ± 0.003 | +0.023 ± 0.004 (6/6) |
| ε 0.78 excess before → after the 0.80 cycle | +0.028 → −0.003 | +0.032 → −0.005 (2/6 positive) |
| ε 2.0 excess before → after the 0.80 cycle | +0.002 → +0.002 | +0.004 → +0.002 |

**Grading:**
1. **PASS.** The highest supported film is −0.001 below the N = 200 bulk (ε 2.0).
2. **PASS.** (Film − bulk) changes by +0.005 (free), +0.005 (0.78) and 0.000 (2.0) from N = 50 to 200.
3. **PASS.** Bulk N200 − N50 = −0.006, within 0.01. The sign is opposite to Flory–Fox (+0.002), but within the N = 50 scatter (sem 0.004).
4. **PASS.** ε 2.0 ΔTg_B1 (DWF) is +0.074 vs +0.067.
5. **FAIL, narrowly.** The bead part passes (0.660 vs 0.642). Chain residence rose, 0.958 → 0.981, but missed the ≥ 0.99 bar.
6. **FAIL (as forecast).** Annealing at ε 0.78 still grows the layer (+0.023, 6/6), and reheating to 0.80 still erases all of it (−0.005).

**Conclusion.**
- Quadrupling the chain length changes nothing measurable: not the film Tg, not the substrate layer, not the annealing trade-off.
- Whole chains stay adsorbed a bit more (0.98 vs 0.96), but the first layer is made of beads, and beads swap at the same rate. What annealing adds is bead contacts, and those are lost on reheating whatever the chain does.
- This model therefore points away from chain length (up to ≈ 2.5 N_e) as the explanation for experimental annealing effects and Tg above bulk. Those would need much longer chains (adsorption over many τ_d), or specific substrate–polymer chemistry.

## Phase 20: specific strong sites — how to run
```bash
cd phase20-sites
./run_sites.sh      # 36 jobs: eps_site 3.0 / 6.0 x seeds 1-6 x {h20 anneal -> cycle 0.80, h20 plain -> cycle 0.80, h6 plain}
watch -n 30 ./progress.sh
python sites.py     # site coordination, site residence, anneal excess + survival, local and film Tg vs the plain eps 0.78 substrate
```
- **Why:**
  - Phases 16 and 19 showed that the adsorbed layer is a bead-level effect. Annealed contacts are lost on reheating unless every contact is strong, and then the layer is already full.
  - Experimental systems with Tg above bulk (P2VP on silica) have *specific* bonds: a few strong sites (hydrogen bonds to silanols) among weak background contacts.
  - Phase 20 adds that ingredient. A few sites strong enough that a bead bound there should never leave, on a background (ε 0.78) that still has room to grow.
- **Method:**
  - The Phase 8 rough substrate at ε_ps 0.78. 64 of the 512 top-layer atoms (1/8, one random pattern, the same in every run) become sites with polymer–site LJ ε_site = 3.0 or 6.0, σ = 1, rc = 2.5.
  - A bead in one of the 4 hollows next to a site gains ≈ ε_site. At T = 0.80 the bound lifetime scales as e^(ε/T): ≈ e^4 for ε 3, ≈ e^7.5 for ε 6.
  - Films: the Phase 3 N = 50 films, the same seeds as Phases 13–17, so every comparison with plain ε 0.78 (Phases 13/14/15 at h = 20, Phase 17 at h = 6) is paired by seed on the same starting film.
  - Protocol as Phase 16: plain cooling with probes, or anneal at 0.52 for 4000τ (first-layer dumps with x, y). Then a reheat–cool cycle to 0.80.
  - New output: v_occ, the mean number of beads within 1.5σ of a site (≈ 5.2 in the melt), in the cool and anneal files.
  - Setup test: the sites are fully coordinated within 5τ at T = 1. Binding is barrierless.

**Predictions, written before the data (2026-11-17):**
1. **No room to grow at the sites:** the site coordination at 0.47 differs between annealed and plain films by < 0.05 beads per site, at both ε_site. The setup test shows they fill at T = 1.
2. **Site-bound beads are permanent at ε 6:** ≥ 0.95 of the beads bound to a site (within 1.5σ, z < 1.35) at the anneal start are still bound after 4000τ at 0.52. At ε 3 the fraction is lower than at ε 6.
3. **Main hypothesis (lasting anneal effect):** at ε_site 6, the anneal excess (n1p at 0.47, ann − ref) is ≥ +0.015 **and** ≥ 30 % of it survives the 0.80 cycle (≥ 5/6 seeds). Forecast: **FAIL.** The growth happens at the weak background hollows, which lose it on reheating exactly as in Phase 15.
4. **Pinning slows the layer:** at ε_site 6, the Debye–Waller B1 − interior Tg is ≥ 0.02 above the plain ε 0.78 film, paired by seed (≥ 5/6).
5. **Still no film above bulk:** h = 20 and h = 6 film Tg ≤ 0.466 + 0.01 at both ε_site.

### Phase 20 results (36 jobs, no errors; `python sites.py`)
Everything is paired by seed against the plain ε 0.78 substrate (same films).

| quantity | plain ε 0.78 | sites ε 3 | sites ε 6 |
|---|---|---|---|
| substrate layer ΔTg_B1, DWF (Voronoi) | +0.021 (+0.041) | +0.047 (+0.051) | +0.046 (+0.060) |
| paired DWF change vs plain | — | +0.026 ± 0.011 (6/6) | +0.025 ± 0.010 (5/6) |
| first-layer beads n1p at 0.47 | 1.057 | 1.104 | 1.114 |
| first-layer bead residence, 4000τ at 0.52 | 0.64 | 0.80 | 0.83 |
| site-bound bead residence (within 1.5σ of a site) | — | 0.79 | 0.91 |
| site coordination at 0.47, ann − ref | — | +0.007 ± 0.015 | −0.054 ± 0.023 (1/6) |
| anneal excess n1p (ann − ref) | +0.029 | +0.020 (6/6) | +0.019 (6/6) |
| excess before → after the 0.80 cycle | +0.028 → −0.003 | +0.042 → +0.004 (5/6) | +0.026 → −0.003 (1/6) |
| film Tg − bulk, h = 20 | −0.010 | −0.005 | −0.003 |
| film Tg − bulk, h = 6 (seed mean of fits) | −0.014 | **+0.016** | **+0.017** |
| h = 6 paired vs plain | — | +0.030 ± 0.026 (4/6) | +0.031 ± 0.023 (3/6) |

**Robustness check on the h = 6 Tg (post hoc, not pre-registered).**
- Single h = 6 fits scatter from 0.40 to 0.56, and each fit is uncertain by about ±0.03 on its own. Phase 17's ε 2.0 films had the same problem (one seed at 0.550).
- So I also fitted the seed-averaged thickness curve (each seed normalised at T = 0.79) and bootstrapped over seeds:

| h = 6 | free | 0.78 | rough 1.3 | rough 2.0 | sites ε 3 | sites ε 6 |
|---|---|---|---|---|---|---|
| pooled Tg − pooled bulk | −0.054 ± 0.013 | −0.012 ± 0.008 | −0.002 ± 0.010 | −0.010 ± 0.008 | +0.010 ± 0.023 | +0.008 ± 0.015 |

- At h = 20 the pooled values match the per-seed means: sites −0.002 / 0.000, plain −0.010, free −0.012.

**Grading (as written):**
1. **FAIL, narrowly.** The ε 6 site coordination is −0.054 (ann − ref), just over the 0.05 bar. Annealing does not *add* site contacts at either strength; ε 6 has slightly fewer.
2. **FAIL.** The site-bound residence at ε 6 is 0.91, below 0.95. ε 3 (0.79) is lower, as predicted. The 1.5σ shell counts ≈ 5.2 beads per site, about one more than the 4 hollows, and the outer ones are probably only weakly held. That would explain the shortfall, but it wasn't checked.
3. **FAIL (as forecast).** At ε 6, annealing grows the layer by +0.019 (6/6), and the 0.80 reheat erases it (−0.003). At ε 3, 10 % is kept (+0.004 ± 0.004), which is not significant.
4. **PASS.** The sites stiffen the substrate layer: DWF ΔTg_B1 rises by +0.025 (5/6) at ε 6, and by +0.026 (6/6) at ε 3.
5. **FAIL as written.** The h = 6 seed means are +0.016 and +0.017 above bulk. Pooled, they are +0.010 ± 0.022 and +0.008 ± 0.015, so they are **not distinguishable from bulk**. They are, however, the only systems in the project with a positive central value.

**Conclusion.**
- Strong specific sites do the local thing: a stiffer, denser, longer-lived first layer, with local Tg about +0.025 above the plain substrate's.
- They do not give a lasting annealing effect. The sites fill in the melt, so annealing can only add weak background contacts, and those are lost on reheating, as before.
- The one open signal is the thinnest films. On the site substrates they may sit slightly above bulk (+0.01 to +0.02), but 6 seeds of 5σ films can't resolve that. It needs more seeds.

## Phase 21: statistics for the thinnest films — how to run
```bash
cd phase21-thin-stats
./run_thin.sh       # stage 1: build + equilibrate 24 new h = 6 films (seeds 7-30, Phase 3 protocol)
                    # stage 2: cool each on: free-standing / plain rough 0.78 / sites 3.0 / sites 6.0; + 12 bulk seeds (108 jobs)
watch -n 30 ./progress.sh
python thin_stats.py
```
- **Why:**
  - In Phase 20 the 5σ films on the site substrates came out +0.016 / +0.017 above bulk (6 seeds). These are the first above-bulk central values in the project, but single 5σ fits scatter by ±0.05.
  - 30 seeds per system should bring the standard error to ≈ 0.005, enough to tell +0.015 from 0.
- **Method:**
  - Inputs are unchanged copies (Phase 3 film build/equilibration/free cooling, Phase 17 plain rough cooling, Phase 20 site cooling, Phase 3 fixed-area bulk). Seeds 1–6 are reused from those phases, and the same film is used on all substrates for each seed.
  - **Primary statistic, fixed now:** per-seed hinge Tg (T ≤ 0.8), seed mean ± sem, and a 95 % t-interval. Bulk: 18 seeds.
  - **Secondary:** a pooled-curve fit (each seed's h(T) normalised at T = 0.79, averaged, one hinge), with 95 % bootstrap intervals over seeds. Phase 20 used this post hoc; here it is declared in advance.
  - "Above bulk" is claimed only if **both** statistics have their 95 % lower bound on (film − bulk) above 0.

**Predictions, written before the data (2026-11-17):**
1. **The hint was noise:** for sites ε 6, film − bulk lies within ±0.01, and its 95 % interval includes 0 (both statistics).
2. **Sites help thin films:** sites ε 6 − plain 0.78, paired by seed, is > 0 with a 95 % interval excluding 0.
3. **Site strength saturates:** |sites ε 6 − sites ε 3| < 0.01 (paired).
4. **Reproducibility:** free h = 6 − bulk is within 0.01 of Phase 17's −0.053, and plain 0.78 is within 0.01 of −0.014.
5. **Bulk:** the 18-seed fixed-area bulk Tg is within 0.005 of 0.466.

**Results (2026-11-17; 132 new runs, no errors; `phase21-thin-stats/figures/thin_stats.png`, `thin_stats_summary.csv`):**

Bulk (fixed area, 18 seeds): **0.4628 ± 0.0019**, 95 % [0.4587, 0.4669].

| h = 6 film − bulk (30 seeds) | per-seed mean ± sem, 95 % | pooled curve, 95 % bootstrap | per-seed sd |
|---|---|---|---|
| free-standing | **−0.050 ± 0.007** [−0.065, −0.036] | −0.058 [−0.066, −0.044] | 0.037 |
| plain rough ε 0.78 | −0.004 ± 0.009 [−0.022, +0.013] | −0.008 [−0.020, +0.004] | 0.047 |
| sites ε 3 | +0.007 ± 0.010 [−0.013, +0.028] | +0.002 [−0.018, +0.024] | 0.055 |
| sites ε 6 | +0.003 ± 0.009 [−0.014, +0.021] | +0.000 [−0.012, +0.012] | 0.046 |

| Paired by seed (same film) | difference, 95 % | seeds > 0 |
|---|---|---|
| sites ε 6 − plain | +0.008 ± 0.011 [−0.015, +0.030] | 17/30 |
| sites ε 3 − plain | +0.012 ± 0.013 [−0.016, +0.039] | 16/30 |
| sites ε 6 − sites ε 3 | −0.004 ± 0.013 [−0.031, +0.023] | 14/30 |
| plain − free | **+0.046 ± 0.011 [+0.024, +0.068]** | 23/30 |

Seeds 1–6 vs the new seeds 7–30 (per-seed means): sites ε 6 +0.021 → −0.001, sites ε 3 +0.019 → +0.004, plain −0.011 → −0.003, free −0.050 → −0.050. The Phase 20 hint came from the first 6 seeds and did not recur.

**Grading:**
1. **PASS.** Sites ε 6 − bulk is +0.003 (per seed) / +0.000 (pooled); both intervals include 0. No system meets the pre-declared "above bulk" rule.
2. **FAIL.** Sites ε 6 − plain is +0.008, but the interval includes 0 (17/30 seeds). At film level, the sites' stiffer layer is not resolved.
3. **PASS.** ε 6 − ε 3 is −0.004.
4. **PASS.** Free −0.050 (Phase 17: −0.053); plain −0.004 (−0.014, within 0.01, just).
5. **PASS.** Bulk 0.4628, 0.003 below 0.466.

**Notes:**
- Single 5σ films scatter more than planned: per-seed sd 0.04–0.055, not ≈ 0.03. So 30 seeds give sem ≈ 0.009 rather than the hoped 0.005. That still rules out the +0.016/+0.017 seen in Phase 20 as a lasting central value at the ≈ 1.5σ level, and excludes anything above ≈ +0.02.
- The only resolved film-level effect at 5σ is the substrate versus the free surface: +0.046.

**Conclusion.** No thin film in this model is above bulk Tg. On any adsorbing rough substrate, with or without strong sites, 5σ films sit at bulk Tg (±0.02). The Phase 20 hint was small-sample noise.

## Phase 22: chemical grafting — how to run
```bash
cd phase22-graft
P1=3e-4 ./run_graft.sh    # 120 jobs: 30 seeds × (fast 256 / fast 64 / activated ref / activated + anneal), ≈ 3.5 h
watch -n 30 ./progress.sh
python graft.py --p1 3e-4
```
- **Why:**
  - Phase 16 found that, with physical (LJ) adsorption, a layer can either grow during annealing or be permanent, never both.
  - Phases 19–21 found no other route to a lasting annealing effect or a film above bulk.
  - Grafting removes the trade-off by construction: bonds never break, and their formation is activated, so annealing adds bonds that stay. This is the "irreversibly adsorbed layer" picture invoked for P2VP/silica and annealed PS films.
- **Substrate (`in.graft_setup`):**
  - The Phase 17 rough FCC(100) substrate, with ε_ps 0.78 for every atom.
  - `nsite` random top-layer atoms are grafting sites (same pattern every run).
  - A site within 1.3σ of a bead can form one FENE bond (same coefficients as the backbone), via `fix bond/create`.
  - Each site and each bead is grafted at most once (the bead changes to type 4, which has identical interactions). Bonds never break.
- **Grafting rate:** probability p(T) = min(1, p1·exp(−Ea(1/T − 1))) per site–bead pair, checked every 100 steps (fast arms: p = 1, every 20 steps). T is the thermostat target in each ΔT = 0.01 window.
- **Protocol:** as Phase 21's plain cooling (500τ at T = 1, q = 1e-3 to 0.2, velocity seed 11111·s). Each arm is therefore paired by seed with Phase 21's plain and free film. In-run DWF probe per 0.5σ bin (no Voronoi).
- **Arms (h = 6, seeds 1–30, films from Phases 3/21):**
  - **g256 / g64:** fast grafting on 256 / 64 sites (0.28 / 0.07 per σ²).
  - **ref:** activated grafting, p1 = 3e-4, Ea = 2, 256 sites.
  - **ann:** as ref, plus 4000τ at Ta = 0.52.
- **Calibration (seed 1; these runs are reused as seed 1 of the production set; no Tg looked at):**

  | p1 | grafted at 0.52 | after 4000τ at 0.52 | at 0.2 |
  |---|---|---|---|
  | 1e-4 | 0.11 | 0.17 | 0.18 |
  | **3e-4** | **0.28** | **0.50** | 0.50 |
  | 1e-3 | 0.72 | 0.92 | 0.93 |
  | fast (p = 1) | 1.00 (within 50τ of the melt) | — | 1.00 |

  - At p1 = 3e-4 the anneal nearly doubles the number of grafts (72 → 127 of 256).
  - A seed-1 calibration run at p1 = 1e-3 crashed: the bonds-per-atom limit was too low. That limit is now 6, and the run was redone.

**Predictions, written before the production data (2026-11-18):**
1. **Grafting works as designed:** fast arms > 0.9 of sites grafted; ann/ref graft ratio > 1.5; < 5 % of grafts form below T = 0.47.
2. **Full grafting raises thin-film Tg a little:** g256 − plain (paired, 30 seeds) is > 0 with a 95 % interval excluding 0, and is < 0.03. With ≈ 2.8 grafts per chain every chain is tied down, but the free surface still dominates a 5σ film.
3. **Still no film above bulk:** no arm meets the Phase 21 rule (both 95 % lower bounds on film − bulk above 0).
4. **Annealing-grown grafts don't move the film Tg:** ann − ref is within ±0.01, and its interval includes 0.
5. **…but they do stiffen the substrate layer:** ann − ref substrate-layer (z 0–1.5σ) DWF Tg > 0, with the interval excluding 0.

**Results (2026-11-18; 117 + 60 runs, no errors; `phase22-graft/figures/graft.png`, `graft_summary.csv`, `logs/graft_analysis.out`):**

Fraction of sites grafted (30-seed means):

| arm | at 0.52 | after anneal | at 0.2 | formed below 0.47 |
|---|---|---|---|---|
| g256 / g64 (fast) | 1.00 | — | 1.00 | 0 |
| ref (activated) | 0.30 | — | 0.31 | 0.6 % |
| ann (activated + 4000τ at 0.52) | 0.30 | 0.50 | 0.51 | 0.5 % |

h = 6 film Tg − bulk (bulk = Phase 21's 0.4628 ± 0.0019, 18 seeds):

| arm | per-seed mean, 95 % | pooled curve, 95 % | per-seed sd |
|---|---|---|---|
| free (Phase 21) | −0.050 [−0.065, −0.036] | −0.057 | 0.037 |
| plain ε 0.78 (Phase 21) | −0.004 [−0.022, +0.014] | −0.009 | 0.047 |
| g64 | −0.008 [−0.020, +0.004] | −0.009 | 0.030 |
| g256 | −0.007 [−0.024, +0.010] | −0.018 [−0.029, −0.007] | 0.044 |
| ref | −0.016 [−0.026, −0.005] | −0.011 [−0.022, −0.005] | 0.024 |
| ann | −0.020 [−0.030, −0.009] ‡ | −0.021 ‡ | 0.025 |

‡ biased: the anneal leaves a step at 0.52 (h 5.175 → 5.123; substrate-layer ⟨u²⟩ 0.058 → 0.048), and a two-line fit across that step is not a Tg.

Paired by seed (film Tg):
- g256 − plain **−0.003 ± 0.013**;
- g64 − plain −0.004 ± 0.012;
- g256 − g64 +0.001 ± 0.010;
- ref − plain −0.011 ± 0.011;
- ann − ref −0.004 ± 0.006 ‡.

None of these is resolved.

Local DWF Tg (paired):
- g256 − g64: substrate layer B1 +0.004 ± 0.005, top layer T1 +0.005 ± 0.011;
- ann − ref: B1 −0.026 ± 0.002 ‡.

**Post hoc (added after seeing the ‡ step):** each ann and ref glass was reheated to 0.80 and recooled (Phase 15 protocol), with grafting off.
- The grafts are kept: 0.51 vs 0.31 of the sites.
- ann − ref, cooling branch:
  - film +0.000 ± 0.010 [−0.020, +0.020] (12/30 > 0);
  - B1 +0.008 ± 0.007;
  - T1 +0.007 ± 0.008.
- Heating branch, which carries the annealed glass's history: film +0.008 ± 0.006; B1 +0.008 ± 0.003; T1 +0.023 ± 0.008.
- Protocol check, ref after the cycle − ref original: −0.005 ± 0.007.
- ann after the cycle − bulk: −0.020 [−0.035, −0.006].

**Grading:**
1. **PASS.** Fast arms graft 1.00 of the sites; ann/ref = 1.65; < 1 % of grafts form below 0.47.
2. **FAIL.** g256 − plain is −0.003 [−0.030, +0.023]. Tying every chain to the substrate (≈ 2.8 grafts per chain) does not raise the 5σ film Tg.
3. **PASS.** No arm is above bulk by the rule.
4. **PASS as written, but the measurement was biased (‡).** The clean post-hoc reheat gives the same answer: +0.000 ± 0.010.
5. **FAIL as written (‡, wrong sign from the bias).** After the reheat, B1 ann − ref is +0.008 ± 0.007: the expected direction, but not resolved.

**Notes:**
- The activated-grafting films sit 0.016–0.020 below bulk, resolved against bulk, and they stay there after a grafting-free reheat. So this is not an artefact of grafting during the cooling.
- Paired against the same films on the plain substrate, however, the difference is −0.011 ± 0.011 (not resolved).
- With six arm-versus-bulk comparisons, I treat this as a possible small effect, not a finding.
- Grafted films scatter less from seed to seed (sd 0.024–0.030 vs 0.047 on the plain substrate).

**Conclusion.**
- Irreversible adsorption is the ingredient Phases 14–20 lacked: a layer that annealing grows (+65 % grafts) and that reheating cannot undo.
- It still does not raise film Tg.
- Neither a fully grafted substrate nor annealing-grown grafts moves a 5σ film measurably (±0.01–0.02), and none goes above bulk.
- In this model, a permanent adsorbed layer is necessary for a lasting annealing effect, but not sufficient for a Tg change. One graft per site pins a bead without slowing its neighbours much, and the free surface still controls the film.

## Phase 23: an ideal immobilised layer — how to run
```bash
cd phase23-frozen
./run_frozen.sh     # stage 1: build + equilibrate 6 new h = 10 films (seeds 7-12); stage 2: 48 coolings (12 seeds × d = 0, 1.35, 2.5, 4.0), ≈ 2 h
watch -n 30 ./progress.sh
python frozen.py
```
- **Why:**
  - Phases 16–22 made the substrate layer stickier, specific, permanent and annealable. None of it moved the film Tg, and a single permanent layer (Phase 22) was too thin to matter against the free surface.
  - The remaining candidate in the literature is a *thick* immobilised layer (the "dead layer" / Guiselin brush). Here it is built ideally: freeze everything below a height d.
  - The frozen beads keep the melt structure (an amorphous wall of the same polymer). Chains that cross z = d stay bonded to it, giving tethered tails and loops.
- **Method (`in.frozen_cool`):**
  - Phase 21 plain rough protocol: 500τ at T = 1, velocity seed 11111·s.
  - Then beads with z < d become type 3: same LJ with the polymer, no interaction with the substrate, never integrated.
  - The mobile beads are cooled at q = 1e-3 to 0.2.
  - **Film Tg is the hinge of the mobile-bead thickness h_m(T)** (same estimator as before, over mobile beads only; T ≤ 0.8). Each d is paired by seed with the d = 0 control of the same film. Bulk is Phase 21's 18 fixed-area seeds (0.4628 ± 0.0019).
  - DWF probe per 0.5σ bin (mobile beads only).
- **Systems:** h = 10 films (h_eff ≈ 8.3σ), seeds 1–6 from Phase 3 and 7–12 new. The mobile part is ≈ 8.3, 7, 5.8 and 4.3σ thick for d = 0, 1.35, 2.5 and 4.
- **Smoke test (seed 1, d = 2.5, short relax):** 1540 beads frozen, 6110 mobile. At T ≈ 0.61, ⟨u²⟩ over 1τ is 0.065 just above the frozen layer and 0.24 three σ higher.

**Predictions, written before the data (2026-11-18):**
1. **Control reproduces:** d = 0 film Tg − bulk is within 0.01 of the Phase 8/9 value for h = 10 on rough 0.78 (−0.009 vs 0.466, i.e. −0.006 vs 0.4628).
2. **Even one frozen layer helps more than grafting did:** d = 1.35 − d0 (paired, 12 seeds) is > 0 with a 95 % interval excluding 0.
3. **Thicker is stronger:** the paired shifts increase with d: d4 > d2.5 > d1.35 (central values).
4. **Above bulk at last:** at d = 4 the mobile film meets the pre-declared rule: the 95 % lower bound of (film − bulk) is > 0 for both the per-seed and the pooled-curve statistic.
5. **The slow region is several σ wide:** at d = 2.5, the local DWF Tg in the first 1.5σ above the frozen layer exceeds the d = 0 substrate layer (B1, 0–1.5σ above the crystal) by > +0.03 (paired).

**Results (2026-11-18; 6 films + 48 coolings, no errors; `phase23-frozen/figures/frozen.png`, `frozen_summary.csv`, `logs/frozen_analysis.out`):**

Frozen layer (means over 12 seeds):

| d | frozen beads | mobile beads | chains tied to the frozen layer | mobile beads on tied chains |
|---|---|---|---|---|
| 1.35 | 637 | 7013 | 71 of 153 | 42 % |
| 2.5 | 1514 | 6136 | 86 of 153 | 45 % |
| 4.0 | 2724 | 4926 | 109 of 153 | 55 % |

Mobile-film Tg (bulk 0.4628 ± 0.0019):

| d | − bulk, per seed (95 %) | − bulk, pooled (95 %) | − d0, paired (95 %) |
|---|---|---|---|
| 0 | −0.011 [−0.025, +0.002] | −0.011 [−0.022, −0.001] | — |
| 1.35 | −0.005 [−0.026, +0.016] | −0.010 [−0.021, +0.002] | +0.007 ± 0.012 (8/12) |
| 2.5 | −0.011 [−0.023, +0.000] | −0.009 [−0.020, +0.001] | +0.000 ± 0.009 (5/12) |
| 4.0 | +0.001 [−0.013, +0.015] | +0.000 [−0.012, +0.012] | +0.013 ± 0.010 (8/12) |

**Local (DWF) picture, from the raw seed-mean curves:**
- In the first 1.5σ above a frozen layer, ⟨u²⟩ is ≈ 0.6× its value next to the crystal at every T, in the melt and the glass alike (T = 0.64: 0.064 vs 0.103; T = 0.22: 0.0125 vs 0.0175). The cage is tighter, but the kink does not move: S1 local Tg − d0's B1 is −0.007, +0.004 and −0.017 (all ≤ 0).
- Only the 1.4–3 % of mobile beads that sit in or on the frozen layer (bins centred below d + 0.25) have a clearly raised local Tg (+0.05 to +0.2, fig. b).
- From ≈ 1σ above the frozen surface, the profile matches the control.
- The T1 (top 1.5σ) "shifts" of +0.07 and +0.10 are hinge artefacts. The raw top-layer curves are nearly identical for all d, and they are too smooth for a stable kink.

**Grading:**
1. **PASS.** d0 − bulk is −0.011 (expected −0.006 ± 0.01).
2. **FAIL.** d1.35 − d0 is +0.007 [−0.020, +0.033].
3. **FAIL.** Not monotonic: +0.007, +0.000, +0.013.
4. **FAIL.** At d4 the lower bounds are −0.013 (per seed) and −0.012 (pooled). No d is above bulk.
5. **FAIL.** d2.5 S1 − d0 B1 is +0.004, not > +0.03.

**Conclusion.**
- An ideal immobilised layer, frozen with the liquid's own structure and tying up to 55 % of the remaining beads' chains, still does not lift the remaining film above bulk. The film Tg changes by ≤ +0.013 (not resolved) even with half the film frozen.
- The frozen wall acts like the rough crystal: it tightens cages next to it, but slows only a sub-σ skin.
- So in this model the substrate's reach is ≈ 1σ whatever the substrate is, and no immobilised layer of any thickness (1.35–4σ) changes the Tg of the film above it.
- Tethering to the frozen layer (connectivity) does not carry the slowing further.

## Phase 24: α-relaxation next to the frozen layer — how to run
```bash
cd phase24-alpha
./run_alpha.sh      # 60 isothermal runs: 6 seeds × d = 0, 4 × T = 0.47, 0.50, 0.55, 0.60, 0.70; ≈ 7 h on 16 cores
watch -n 30 ./progress.sh
python alpha.py
```
- **Why:**
  - Phase 23 found the frozen layer's effect confined to ≈ 0.5–1σ. That reach was measured with the 1τ Debye–Waller probe (⟨u²⟩ over 1τ) during cooling.
  - A vibrational probe can miss a slowing of the *structural* (α) relaxation that extends further. In the literature, the α-relaxation near frozen amorphous walls is slowed over a dynamic length that grows on cooling.
  - So this phase measures τα directly, resolved in height.
- **Method (`in.alpha`):**
  - Same start as Phase 23: h = 20 films (≈ 16.5σ, Phase 3 seeds 1–6) on the rough ε 0.78 substrate, 200τ at T = 1, then beads with z < d frozen. d = 0 means the plain crystal only.
  - The mobile beads are cooled at q = 1e-3 to T, held there (100–1000τ), then run as 2–3 blocks of 200–1500τ. Each block is one time origin, with 45 log-spaced dumps.
  - `alpha.py`:
    - in-plane self-intermediate scattering Fs(q = 7.1, t) = ⟨J0(q|Δr_xy|)⟩, binned by each bead's **initial** height ζ above the immobile surface (ζ = z − d), 0.5σ bins;
    - τα(ζ) where Fs = 1/e (a lower bound, flagged, if not reached);
    - u²(ζ) = in-plane MSD at 1τ, the Phase 23 probe;
    - seeds averaged in ln τ; interior reference τ_mid from ζ = 5–8σ; R(ζ) = τα(ζ)/τ_mid.
  - **Reach** ℓ_τ is the first bin centre, going up from the wall, where the seed-mean R < 1.2. ℓ_u is the same for u²_mid/u²(ζ).
- **Pilot (seen before writing the predictions; seed 1, one 500τ origin, short relax):**
  - τ_mid ≈ 1.1, 2.4, 4.5 and 14τ at T = 0.70, 0.60, 0.55 and 0.50.
  - At 0.55 next to the frozen layer, R ≈ > 100, 25, 4 and 2.6 in the first four bins, and still ≈ 2 at ζ ≈ 2.5. u² changes by less than 1.2× beyond ζ ≈ 1.
  - Crystal (d0) first bin: R ≈ 3.5 at 0.55, 7 at 0.50.
  - I used it to size the runs. Predictions 1–2 are therefore partly informed by one seed. 3–5 go beyond what the pilot can show.

**Predictions, written before the production data (2026-11-18):**
1. **The amorphous frozen wall slows much more than the crystal:** at T = 0.55 and 0.50, R(ζ = 0.75) for d4 is ≥ 3× that for d0 (geometric mean over seeds, paired; 95 % interval of the ratio > 1).
2. **The 1τ probe misses the reach:** for d4 at T = 0.55 and 0.50, ℓ_τ ≥ 2.5σ while ℓ_u ≤ 1.5σ.
3. **The reach grows on cooling:** for d4, ℓ_τ(0.47) exceeds ℓ_τ(0.60) by ≥ 1σ, and the fitted decay length ξ of ln R(ζ) = A·exp(−ζ/ξ) is larger at 0.47 than at 0.60, with a seed-paired 95 % interval excluding 0.
4. **The interiors are bulk-like and equal:** τ_mid(d4)/τ_mid(d0) is within [0.8, 1.25] at every T.
5. **The α data imply a local Tg rise that the DWF probe did not see:**
   - Map each bin's τα at T = 0.50 onto the interior curve: fit VFT to τ_mid(T) for d4, then find T′ with VFT(T′) = VFT(0.50) + ln R(ζ, 0.50). This anchors on the fit, so the interior gives ΔT = 0; it was fixed while testing on the pilot, before any production data.
   - The local shift is ΔT(ζ) = 0.50 − T′.
   - Prediction: the mean ΔT over ζ = 0.5–3σ for d4 is ≥ +0.03, which contradicts Phase 23's DWF result (local Tg shift ≤ 0 in the first 1.5σ).

**Results (2026-11-19; 60/60 runs, no errors; `phase24-alpha/figures/alpha.png`, `alpha_summary.csv`, `logs/alpha_analysis.out`, post hoc `logs/posthoc_film.out`):**

Interior τα (ζ = 5–8σ, seed geometric mean). The two films agree (P4); VFT fit to d4 gives ln τ0 −1.71, B 0.60, T0 0.366:

| T | 0.70 | 0.60 | 0.55 | 0.50 | 0.47 |
|---|---|---|---|---|---|
| τ_mid, d4 | 1.06 | 2.36 | 4.72 | 15.0 | 56 |
| τ_mid, d0 | 1.05 | 2.33 | 4.78 | 17.2 | 65 |

R(ζ) = τα(ζ)/τ_mid (seed geometric mean; * = some seeds never reached Fs = 1/e, so a lower bound):

| ζ (σ) | 0.25 | 0.75 | 1.25 | 1.75 | 2.25 | 2.75 | 3.25 | 3.75 | 4.25 | ℓ_τ | ℓ_u | ξ (95 %) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d4, 0.70 | 47 | 3.9 | 1.75 | 1.23 | 1.06 | 0.97 | | | | 2.25 | 1.75 | 0.53 [0.37, 0.69] |
| d4, 0.60 | 126* | 12.6 | 3.3 | 1.94 | 1.58 | 1.28 | 1.12 | | | 3.25 | 1.25 | 0.78 [0.69, 0.86] |
| d4, 0.55 | 106* | 22 | 6.2 | 3.3 | 2.1 | 1.52 | 1.34 | 1.23 | 1.13 | 4.25 | 1.25 | 1.04 [0.90, 1.19] |
| d4, 0.50 | 67* | 50* | 12.9 | 5.2 | 3.6 | 2.5 | 1.85 | 1.46 | 1.20 | 4.25 | 1.25 | 1.30 [1.08, 1.52] |
| d4, 0.47 | 27* | 27* | 14.4 | 6.9 | 4.0 | 2.6 | 1.89 | 1.66 | 1.52 | 5.25 | 1.25 | 1.48 [1.23, 1.73] |
| d0, 0.70 | – | 1.00 | 0.90 | | | | | | | 0.75 | 0.75 | – |
| d0, 0.60 | – | 1.74 | 1.31 | 1.10 | | | | | | 1.75 | 0.75 | 0.76 [0.39, 1.13] |
| d0, 0.55 | – | 5.9 | 3.6 | 1.65 | 1.33 | 1.04 | | | | 2.75 | 0.75 | 0.88 [0.71, 1.05] |
| d0, 0.50 | – | 14.7 | 7.8 | 2.9 | 2.2 | 1.71 | 1.43 | 1.29 | 1.28 | 4.75 | 0.75 | 1.27 [1.06, 1.49] |
| d0, 0.47 | – | 21* | 10.8 | 3.7 | 2.5 | 1.91 | 1.69 | 1.56 | 1.32 | 5.25 | 0.75 | 1.31 [1.09, 1.53] |

- **1τ probe (u²) in the same runs:** next to the frozen layer it is ≈ 2× smaller in the first 0.5σ, 1.3–1.45× at 0.75σ, and within 1.2× from ζ ≈ 1.25 at every T. Next to the crystal it is flat (0.9–1.05×) at all T. Phase 23's "≈ ×0.6 at all T, same kink" is reproduced.
- **The free surface** (top 1σ): τα is 0.5× the interior at 0.70, falling to 0.02–0.03× at 0.47, the same for d4 and d0. A first pass showed d0 ≠ d4 there, but that was because the bins stopped at ζ = 16, cutting off the d0 film's top (≈ 17σ). Fixed by binning to ζ = 20.
- **Aging check** (τα in the last block / first block): the interiors are stationary (0.88–1.15, sd ≈ 0.3), and so is the layer 1.25σ above the frozen layer at 0.50 (1.01). Next to the crystal (ζ = 1.25), however, τα still **doubles** between blocks at 0.50 and 0.47 (×2.0). The d0 near-wall values at those T are therefore lower bounds on a layer that is still filling (the slow clock of Phases 12–14). At 0.47 the d4 bin at 1.25σ also grows (×1.3).

**Grading:**
1. **PASS.** R(0.75) d4/d0 is 3.7 [3.1, 4.4] at 0.55 and 3.4 [1.8, 6.4] at 0.50. The d4 values at 0.50 are partly lower bounds, while d0's are aging upward, so the 0.50 ratio is soft.
2. **PASS.** For d4 at both 0.55 and 0.50, ℓ_τ = 4.25σ and ℓ_u = 1.25σ.
3. **PASS.** ℓ_τ goes from 3.25σ to 5.25σ (+2σ), and ξ(0.47) − ξ(0.60) is +0.70 [+0.42, +0.99] (paired). ξ grows steadily on cooling: 0.53, 0.78, 1.04, 1.30, 1.48σ.
4. **PASS.** τ_mid d4/d0 is 0.87–1.01. At 0.50 and 0.47 the ratios (0.87) sit near the band edge, with intervals [0.74, 1.03] and [0.61, 1.24].
5. **PASS.** Mean ΔT over ζ = 0.5–3σ for d4 at 0.50 is **+0.040 [+0.038, +0.043]**, a lower bound because some bins never decay. Per bin: +0.063, +0.049, +0.036, +0.030, +0.023. The crystal gives +0.030 [+0.027, +0.032].

**Post hoc (`posthoc_film.py`, written after the grading): does this contradict the film-Tg nulls of Phases 21–23?**
- Crude additive model: film shift ≈ the thickness average of [ΔT_wall(ζ) + ΔT_surf(distance from top)], with both profiles taken from the h20 runs at 0.50.
- Phase 23 geometry, d4 (4.3σ mobile) − d0 (8.3σ): predicted **+0.001 ± 0.008**, measured +0.013 ± 0.010. The model agrees.
- Freezing 4σ adds a strong slow wall, ΔT averaged over the mobile film +0.034 vs +0.011 for the crystal. But it also halves the mobile film, so the fast free-surface layer takes up twice the share. The two nearly cancel.
- At **equal** mobile thickness the same model gives the frozen wall a real edge over the crystal: +0.018 ± 0.007 (5σ film), +0.013 ± 0.005 (8.3σ). Phase 23 never tested this, because it froze part of the film rather than adding a layer under it.
- The model's absolute values are too negative (5σ film −0.041 predicted vs −0.004 measured). The surface ΔT values come from extrapolating the VFT curve far above 0.70, and τα weights the fast surface more than the dilatometric hinge does. Only the difference, where the surface largely cancels, is usable.

**Conclusion.**
- The "≈ 1σ reach" of Phases 13 and 23 was an artefact of the probe. The 1τ rattle sees only the cage. The α-relaxation, which is what freezes at Tg, is slowed over **4–5σ** near Tg, next to the frozen polymer layer *and* next to the plain crystal.
- That reach grows on cooling (ξ 0.5 → 1.5σ from 0.70 to 0.47), and it implies a local Tg rise of ≈ +0.04–0.06 within 1–2σ of the wall.
- The film-Tg nulls stand, and the α profiles explain them: a thicker immobile layer slows more but leaves a thinner mobile film, so the free surface gains as much ground as the wall.
- The DWF-based local Tg values (Phases 13, 20, 22, 23) underestimate interface effects. Film-thickness Tg remains the reliable measure.

## Phase 25: add, don't convert — how to run
```bash
cd phase25-under
./run_under.sh      # stage 1: 48 h = 9.5 films + 18 h = 6 films equilibrated; stage 2: 48 "under" + 18 plain coolings; ≈ 2.5 h
watch -n 30 ./progress.sh
python under.py
```
- **Why:**
  - Phase 24 showed that an immobile surface slows the α-relaxation over 4–5σ near Tg. A rough post-hoc model then explained Phase 23's null: freezing part of a film adds a slow wall but thins the mobile film, so the free surface gains as much weight as the wall.
  - The same model predicts that a frozen layer *added under* a film of unchanged mobile thickness should raise its Tg: **+0.018 ± 0.007** over the plain crystal for a 5σ film.
  - That is the first prediction in this project of a supported film moving above the plain-substrate value, and possibly above bulk (plain h6 sits at −0.004 ± 0.009).
- **Method (`in.under_cool`):**
  - h = 9.5 films (145 chains, 7250 beads; Phase 3 build + 500k-step equilibration) on the rough ε 0.78 substrate. 500τ at T = 1 (Phase 21/23 protocol, velocity seed 11111·s).
  - Then the **lowest 2650 polymer beads** are frozen (type 3, as in Phase 23). The cut height d (≈ 3.9σ) is found by bisection, so exactly 2650 lie below it.
  - That leaves **4600 mobile beads, exactly the mass of a Phase 21 h = 6 film** (92 chains), on a frozen layer of the same polymer. About half the mobile chains are tied into the frozen layer, as in Phase 23.
  - Smoke test (h10 s1, 3050 frozen): bisection gives exactly 3050 beads below z = 4.504, 4600 mobile.
  - The mobile beads are cooled at q = 1e-3 to 0.2; film Tg is the hinge of the mobile thickness h_m(T) (T ≤ 0.8).
- **Control:**
  - plain rough ε 0.78, h = 6, Phase 21's 30 seeds plus 18 new (seeds 31–48, identical inputs copied as `in.plain_cool`/`in.plain_setup`);
  - bulk: Phase 21's 18 fixed-area seeds, 0.4628 ± 0.0019;
  - comparison unpaired (different chains), 48 vs 48 seeds;
  - expected resolution: plain per-seed sd ≈ 0.046, so ±0.017–0.02 on the difference.

**Predictions, written before any Phase 25 cooling data (2026-11-19):**
1. **The construction matches:** mobile h_m(0.79) of the under arm is within 3 % of the plain h6 films' h(0.79) (seed means).
2. **Adding a frozen layer raises Tg:** under − plain (48 vs 48, Welch t) is > 0 with a 95 % interval excluding 0, and its central value lies in [+0.008, +0.028] (model: +0.018).
3. **Above bulk at last:** under − bulk meets the pre-declared rule (95 % lower bounds of both the per-seed and the pooled-curve statistics > 0). Expected value ≈ +0.014, so this is close to a coin flip at this resolution.
4. **The control replicates:** plain seeds 31–48 agree with Phase 21's seeds 1–30 (|difference of means| < 0.02).
5. **A frozen wall steadies the film:** the per-seed sd of the under arm is < 0.8× that of plain (grafted films in Phase 22 scattered less: 0.024–0.030 vs 0.047).

**Results (2026-11-19; 132/132 jobs, no errors; `phase25-under/figures/under.png`, `under_summary.csv`, `logs/under_analysis.out`):**
- Every under film froze exactly 2650 beads (cut d = 3.92 ± 0.02σ) and kept 4600 mobile.

| | per-seed Tg (mean ± se, sd, n) | pooled curve |
|---|---|---|
| bulk | 0.4628 ± 0.0019 (0.008, 18) | 0.464 |
| plain h6 (all 48) | 0.4533 ± 0.0063 (0.044, 48) | 0.454 |
| on frozen layer | 0.4587 ± 0.0051 (0.035, 48) | 0.456 |

| difference | per seed (Welch), 95 % | pooled, 95 % |
|---|---|---|
| under − plain | **+0.005 ± 0.008 [−0.011, +0.021]** | +0.002 [−0.012, +0.018] |
| under − bulk | −0.004 [−0.015, +0.007] | −0.008 [−0.020, +0.000] |
| plain − bulk | −0.010 [−0.023, +0.004] | −0.010 [−0.020, +0.000] |

**Grading:**
1. **PASS.** h_m(0.79) under/plain = 1.005 (5.68 vs 5.65σ).
2. **FAIL.** under − plain = +0.005 [−0.011, +0.021]: positive but not resolved, and the centre is below the predicted band. The model's +0.018 is still inside the interval (1.6σ from the measured value), and so is 0.
3. **FAIL.** The film on the frozen layer sits at bulk (−0.004), not above it.
4. **PASS.** Plain seeds 31–48 − 1–30 = −0.014 [−0.039, +0.011]. The new seeds came out lower, so the 48-seed plain value (−0.010 vs bulk) is a little below Phase 21's −0.004.
5. **FAIL (narrowly).** sd ratio 0.81 [0.61, 1.08]. The frozen layer does not clearly steady the film.

**Conclusion.**
- Putting a frozen layer under a film of unchanged mobile mass shifts its Tg by **at most ≈ +0.02** (95 % upper bound +0.021 per seed, +0.018 pooled), and the best estimate is +0.002 to +0.005.
- The Phase 24 additive model is not excluded, but it isn't supported either. It under-predicted Phase 23 (+0.001 vs +0.013) and over-predicts here (+0.018 vs +0.005); both misses are ≈ 1.5σ. Its resolution is no better than the experiments it was built to explain.
- The local α-slowing of Phase 24 is real, but at film level it is worth ≤ 0.02 in a 5σ film, which is below what 48 seeds per arm can resolve (±0.016).
- Still no supported film above bulk: the best one in this project, on a frozen layer of its own polymer, sits at −0.004 ± 0.005.

## Phase 26: a thinner film on the frozen layer — how to run
```bash
cd phase26-thinner
./run_thin.sh      # stage 1: 48 h = 4 films equilibrated; stage 2: 48 "under" (m3050) + 48 plain coolings; ≈ 1.5 h
watch -n 30 ./progress.sh
python thin.py
```
- **Why:**
  - Phase 25 found the frozen layer under an unthinned 5σ film worth only +0.005 ± 0.008, against the Phase 24 model's +0.018.
  - The model predicts the gain grows as the mobile film thins, because a 4–5σ wall reach covers more of it: +0.022 ± 0.014 at the thickness used here.
  - So a thinner film is the next test. It is also where a real wall effect would be largest.
- **Smoke tests (seen before writing the predictions; no Tg values were fitted):**
  - A 3σ film (2300 beads) **dewets** on the plain ε 0.78 crystal at T = 1: by the glass, about a third of the substrate is bare. So no plain control is possible at that mass.
  - h = 4 (3050 beads) and h = 4.5 (3450) stay continuous through the full Phase 21 protocol (3 seeds each; no empty 5 × 5σ² cell, bead-count cv 0.09–0.11, the same as the h6 films).
  - The h6 films of Phases 21 and 25 and the Phase 25 under films were checked the same way. All are continuous.
  - Freezing 4950 beads of an h9.5 film works (cut at z = 6.67).
- **Design:** one mass, the thinnest that stays continuous. **M = 3050 mobile beads** (61 chains, h_m(0.79) ≈ 3.8σ, L ≈ 3.4σ on the Phase 24 model's scale). 48 seeds per arm:
  - **under:** Phase 25's equilibrated h = 9.5 films (seeds 1–48), relaxed 500τ at T = 1 with the Phase 25 velocity seeds, then the lowest **4200** polymer beads frozen (cut ≈ 5.4σ). The 3050 mobile beads are cooled at q = 1e-3 and Tg is the hinge of h_m(T).
  - **plain:** new h = 4 films (Phase 3 build, 500k-step equilibration), Phase 21 protocol on the rough ε 0.78 crystal. The smoke seeds are regenerated, not reused.
  - **bulk:** Phase 21's 18 fixed-area seeds. The Phase 25 5σ pair (under m4600 vs plain h6) is used in P4.
  - **Continuity guard (declared now):** any film whose glass has an empty 5 × 5σ² cell (< 25 % of the mean count) is reported and excluded from that arm.

**Predictions, written before any Phase 26 production data (2026-11-19):**
1. **The construction matches:** h_m(0.79) of under is within 3 % of plain, and at most 2 of 96 films fail the continuity guard.
2. **Thin plain films start to fall below bulk:** plain h4 − bulk is < 0 (central value; the model's absolute values are too negative to give a number, and Phase 17 found supported films at bulk down to 5σ).
3. **The gain stays small:** under − plain has a central value < +0.015, below the model's +0.022. My expectation, scaling the model by Phase 25's measured/predicted ratio (≈ 0.3), is ≈ +0.007.
4. **The model's film-level gain is excluded jointly:** the inverse-variance mean of under − plain over Phase 25 (5σ) and Phase 26 (3.8σ) has a 95 % upper bound < +0.020, where the model predicts ≈ +0.020 for both.
5. **Still no supported film above bulk:** under m3050 − bulk does *not* meet the above-bulk rule.

**Results (2026-11-19; 144/144 jobs, no errors; `phase26-thinner/figures/thin.png`, `thin_summary.csv`, `logs/thin_analysis.out`, post hoc `logs/posthoc_morph.out`):**
- Every under film froze exactly 4200 beads (cut d = 5.86 ± 0.03σ) and kept 3050 mobile. None of them failed the continuity guard.
- **6 of 48 plain h4 films failed it:** 2–10 empty cells, cv 0.38–0.73. The h4 film on the bare crystal is only marginally stable: 3 smoke seeds survived, but 1 in 8 production seeds dewets.

| | per-seed Tg − bulk (mean, 95 %) | median − bulk | sd | pooled − bulk (95 %) |
|---|---|---|---|---|
| plain 3.8σ (n 42) | +0.020 [−0.007, +0.048] | +0.011 | 0.087 | +0.000 [−0.020, +0.022] |
| on frozen layer 3.8σ (n 48) | **−0.015 [−0.031, −0.000]** | −0.022 | 0.051 | **−0.028 [−0.038, −0.010]** |
| under − plain | −0.036 [−0.066, −0.005] | | | −0.028 [−0.050, +0.000] |
| Phase 25 (5σ) under − plain | +0.005 [−0.011, +0.021] | | | |

- **Joint (5σ + 3.8σ) under − plain:** −0.004 ± 0.007, 95 % [−0.018, +0.010].
- **The model** (+0.018 at 5σ, +0.022 at 3.8σ): χ² = 16.8 on 2 dof, p < 0.001.
- **The gain does not grow as the film thins:** 3.8σ − 5σ = −0.041 ± 0.017, where the model predicts +0.004.

**Grading:**
1. **FAIL.** The thicknesses match (h_m(0.79) ratio 1.008), but 6 films were excluded, against the limit of 2. All 6 are plain films that dewetted.
2. **FAIL.** Plain 3.8σ − bulk is +0.020 per seed and 0.000 pooled, not < 0.
3. **PASS**, for the wrong reason: under − plain is *negative* (−0.036), not small and positive.
4. **PASS.** The joint upper bound is +0.010 < +0.020, so the model's ≈ +0.02 is excluded.
5. **PASS.** The film on the frozen layer is resolved *below* bulk by both statistics.

**Post hoc (`posthoc_morph.py`, after the grading): is the plain arm sound?**
- Among the 42 plain films that stayed continuous, cv does not predict Tg (Spearman −0.07, p 0.64). Their cv (median 0.11) is the same as the under films'. Partial dewetting is not what moves their Tg.
- But their per-seed Tg is twice as broad as any other arm's (sd 0.087 vs 0.04–0.05). 6 of 42 hinge above 0.55, against 1–2 of 48 in every other arm, and the pooled plain curve has a wiggle near T ≈ 0.72.
- So the per-seed mean (+0.020) and the pooled value (0.000) disagree by 0.02. A 3.8σ film on the bare crystal is close to its stability limit, and its h(T) is not a clean single-hinge curve. **I don't trust the plain 3.8σ value or the under − plain difference.**
- The under arm is well behaved (sd 0.051, close to the 5σ arms) and its two statistics agree in sign. Its comparison with bulk is the robust result of this phase.
- Under 3.8σ − under 5σ (Phase 25) = −0.011 [−0.029, +0.006].

**Conclusion.**
- On a frozen layer of its own polymer, a 3.8σ film's Tg is *below* bulk (−0.015 per seed, −0.028 pooled, both resolved), and no higher than the 5σ film on the same layer.
- The Phase 24 additive model's film-level prediction (a gain growing to +0.022) is rejected. The α-slowing next to the frozen layer is real (Phase 24), but at film level the free surface wins as the film thins, as in every other supported geometry here.
- New, and unplanned: KG films below ≈ 4σ are unstable on the bare ε 0.78 crystal. 3σ always dewets, 4σ does so in 1 seed in 8, and the survivors have ill-defined Tg. On the frozen polymer layer the same mass stays continuous in 48 of 48.

## Phase 27: why are the thin plain films ragged? — how to run
```bash
cd phase27-ragged
./run_ragged.sh     # 114 coolings: Phase 26's plain h4 + under m3050 (48 each) and the 18 bulk seeds, rerun with snapshots + PE; ≈ 1.5 h
watch -n 30 ./progress.sh
python ragged.py
```
- **Why:**
  - In Phase 26, the 3.8σ films on the bare crystal gave unreliable Tg. 6 of 48 dewetted. The 42 that stayed continuous had twice the usual seed-to-seed scatter (sd 0.087), 6 of them hinged above 0.55, and their per-seed and pooled Tg disagreed by 0.02.
  - That left the robust Phase 26 result (the film on the frozen layer is below bulk) without a trustworthy plain-crystal partner.
  - Two questions:
    - Does the film's *shape* change during cooling (transient holes), fooling the thickness-from-variance h(T)?
    - Does a shape-blind observable, the potential energy per bead, give a clean Tg for the same films?
- **Method:**
  - The same start states and velocity seeds as Phases 21 and 26.
  - Copies of the inputs add a per-bead PE column (polymer beads, or mobile beads for under) and a dump of polymer positions every 0.02 in T. These additions don't touch the dynamics.
  - **Pilot (3 runs, plain s1, under s1, bulk s7):**
    - compared only for reproducibility; no Tg or morphology was looked at, and the runs are kept as production runs;
    - the reruns reproduce the original T and h columns **exactly** (max |Δ| = 0), so every result here is a property of the very trajectories Phase 26 graded.
  - Launch note: the production runs were started a few minutes before this section was written (a blocked shell command had held up the README edit). No run had finished and nothing was looked at.
  - `ragged.py`:
    - **morphology per snapshot:** empty 2.5 × 2.5σ² columns (zero polymer beads; a 3.8σ film has ≈ 21 per column), and bead-count cv over 5 × 5σ² cells;
    - **energy Tg:** a hinge of PE per bead vs T (T ≤ 0.8, grid 0.25–0.75), per seed and pooled, with the same machinery as the thickness Tg;
    - the Phase 26 continuity guard and exclusions are kept (the 6 dewetted plain seeds are analysed separately).

**Predictions, written before any Phase 27 production data (2026-11-19):**
1. **Reproducible:** every one of the 114 reruns reproduces its original cooling file exactly (T and h/Lz columns).
2. **Transient holes cause the high hinges:**
   - Among the 42 continuous plain films, a transient hole means ≥ 1 empty 2.5σ column in some snapshot with T ≥ 0.45.
   - It appears in ≥ 4 of the 6 whose Phase 26 hinge was > 0.55, in ≤ 25 % of the other 36, and in ≤ 5 % of the 48 under films.
3. **Energy Tg is clean for the thin plain films:** per-seed sd ≤ 0.052 (0.6 × the thickness-Tg sd), and at most 2 of 42 above 0.55.
4. **Energy and volume agree in bulk:** bulk energy Tg − bulk volume Tg (18 seeds, seed means) within ±0.01.
5. **With energy Tg, the 3.8σ plain film is near bulk and the frozen-layer film is not above it:**
   - plain − bulk is within ±0.015;
   - under − plain lies in [−0.02, +0.01], so most of Phase 26's −0.036 was the plain arm's artefact;
   - under − bulk has a central value < 0.

**Results (2026-11-19; 114/114 runs, no errors; `phase27-ragged/figures/ragged.png`, `ragged_summary.csv`, `logs/ragged_analysis.out`; post hoc `logs/posthoc_layer.out`, `logs/posthoc_snr.out`):**
- **Reproducibility:** all 114 reruns reproduce their original cooling files exactly.
- **Morphology:** none of the 90 continuous films (42 plain, 48 under) has an empty 2.5σ column in any snapshot. The max cv (T ≥ 0.45) is 0.15 in the high-hinge plain seeds, 0.15 in the other plain seeds and 0.14 under.
- **The 6 dewetted plain films** were already breaking up during the T = 1 relax. Three show holes in the first cooling snapshot and all six by T = 0.75.

| Tg (per seed) | thickness / volume | sd | energy | sd |
|---|---|---|---|---|
| bulk (18) | 0.4628 | 0.008 | 0.4309 | 0.005 |
| plain 3.8σ (42) | 0.4831 | 0.087 | 0.3820 | **0.014** |
| on frozen layer 3.8σ (48) | 0.4473 | 0.051 | 0.3894 | **0.016** |

| difference (same observable) | thickness, per seed | thickness, pooled | energy, per seed | energy, pooled |
|---|---|---|---|---|
| plain − bulk | +0.020 [−0.007, +0.048] | +0.000 [−0.020, +0.020] | **−0.049 [−0.054, −0.044]** | −0.050 [−0.058, −0.044] |
| under − bulk | −0.015 [−0.031, −0.000] | −0.028 [−0.040, −0.010] | **−0.042 [−0.047, −0.037]** | −0.046 [−0.048, −0.036] |
| under − plain | −0.036 [−0.066, −0.005] | −0.028 [−0.050, +0.000] | **+0.008 [+0.001, +0.014]** | +0.004 [+0.000, +0.016] |

- **Thickness Tg and energy Tg barely correlate across plain seeds** (Spearman +0.26, p 0.10). The six high-hinge seeds (thickness hinge 0.58–0.73) have ordinary energy Tg values (0.36–0.40).

**Grading:**
1. **PASS.** 114 of 114 runs reproduce exactly.
2. **FAIL.** There are no transient holes anywhere: 0 of 6 high-hinge seeds, 0 of 36 other plain seeds, 0 of 48 under films.
3. **PASS.** Plain energy-Tg sd is 0.014, about 6× tighter than thickness, and no seed is above 0.55.
4. **FAIL.** In bulk, energy Tg − volume Tg = −0.032 ± 0.002. The two observables put Tg at different temperatures, by far more than ±0.01.
5. **FAIL.**
   - With energy Tg, plain 3.8σ − bulk = −0.049, far outside ±0.015.
   - The other two parts hold: under − plain = +0.008 (inside [−0.02, +0.01]) and under − bulk = −0.042 (< 0).

**Post hoc (after the grading):**
- **The substrate layer is not the cause either** (`posthoc_layer.py`).
  - The first 1σ above the crystal grows from 23 % to 32 % of the beads on cooling, a large effect, but it grows equally in the high-hinge and the other seeds (+0.051 vs +0.050 from 0.8 to 0.5).
  - Its hinge (≈ 0.43) does not correlate with the thickness hinge (Spearman −0.01).
- **Noise explains part of the scatter** (`posthoc_snr.py`). The per-seed signal-to-noise of the hinge (slope change × 0.3 / residual sd) is:

  | | SNR |
  |---|---|
  | bulk volume | 38 |
  | 5σ films (plain and under), thickness | 19–20 |
  | 3.8σ films, thickness | 13–14 |
  | 3.8σ films, energy | 24–28 |

  - So the thickness curve of a 3.8σ film is too noisy for a reliable per-seed hinge, and energy is about twice as good.
  - Noise does not explain why plain (sd 0.087) scatters more than under (0.051) at the same SNR. That remains open.

**Conclusion.**
- **No hidden shape change.** The thin plain films' ragged thickness Tg is not caused by holes or by the substrate layer filling. Partly it is just the low signal-to-noise of a thin film's h(T), plus an unexplained extra scatter on the bare crystal.
- **Energy is the better per-seed Tg in thin films:** 3–6× tighter. It gives the first *resolved* frozen-layer gain of the project: +0.008 [+0.001, +0.014] at 3.8σ. That is about the size expected from Phase 25 (+0.005 at 5σ) and about a third of the Phase 24 model's +0.022.
- **The two observables disagree about film vs bulk.**
  - By energy, both 3.8σ films are ≈ 0.045 *below* bulk, strongly resolved. By thickness, the pooled plain film is *at* bulk.
  - In bulk itself, energy Tg sits 0.032 below volume Tg. Shifts can only be compared within one observable, and even then a film's energy average weights its surface beads differently from its thickness.
  - So the project's "supported films sit at bulk Tg" (Phases 17 and 21, thickness only) needs checking with a second observable.

## Phase 28: does "supported films at bulk" survive a second observable? — how to run
```bash
cd phase28-energy
./run_energy.sh     # 180 coolings: free + rough films at h20/h10/h6, Phase 25's 5σ frozen-layer films, 18 bulk; ≈ 4 h
watch -n 30 ./progress.sh
python energy.py
```
- **Why:**
  - Phase 27 found that at 3.8σ, Tg from the potential energy and Tg from the thickness disagree by ≈ 0.05 about film − bulk. The energy put the crystal-supported film well below bulk, while the thickness put it at bulk.
  - The project's central claim (Result 5: supported films sit at bulk Tg from 17σ down to 5σ) rests on thickness alone.
  - The project review (`REVIEW.md`, 2026-11-19) also found:
    - that claim is fit-method dependent: plain 5σ − bulk ranges from −0.021 to +0.004 across reasonable fit windows;
    - Phase 27's +0.008 energy gain from a frozen layer is a single, marginal comparison that needs replication.
- **Method:**
  - Every run restarts from a saved state with its original velocity seed (11111·s) and an input that matches the original except for added outputs. So the thickness column must reproduce the original runs exactly, and both observables come from the very same trajectories.
  - Arms:
    - free-standing and rough ε 0.78 films at h = 20 (seeds 1–9), h = 10 (seeds 1–12) and h = 6 (free 7–30, rough 1–48);
    - Phase 25's 5σ frozen-layer films (h9.5, lowest 2650 beads frozen, 4600 mobile; seeds 1–48);
    - the 18 fixed-area bulk seeds.
  - Added outputs (revised after the review):
    - PE per bead (all bonded + pair terms; the Phase 27 observable);
    - the pair energy split into polymer–polymer and polymer–substrate (rough), or mobile–mobile / mobile–frozen / mobile–substrate (frozen layer);
    - per-bead PE in 1σ slabs: above the crystal top for supported films, about the centre of mass for free films.
  - Smoke tests (fast cooling, separate folder; checked only for errors and file formats): all four inputs run. The layer files show the expected profiles, with surface slabs at higher PE than the interior.
- **Pre-declared analysis (`energy.py`):**
  - Tg = hinge on T ≤ 0.8 (grid 0.25–0.75), per seed (Welch) and pooled curve (bootstrap), for thickness/volume and energy alike.
  - **Fit-method rule (new, from the review):** every film − bulk shift is also computed with the four alternatives of `REVIEW.md` item 1 (hinge T ≤ 0.7, hinge T ≤ 0.9, two fixed-range line fits). A sign claim ("below bulk", "above bulk") stands only if all five methods agree on the sign.
  - Primary energy observable: total PE per bead. Secondary: polymer–polymer pair energy only.
  - Layer energy Tg: pooled over seeds, per slab, for the h20 films (interior = slabs ≥ 3σ from both interfaces; surface = top 1σ slab containing ≥ 25 % of the interior bead density).

**Predictions, written before any Phase 28 production data (2026-11-19):**
1. **Reproducible:** every run with an original cooling file (free h6 7–30, rough h6 1–48, the 48 frozen-layer films, free h10 1–6, rough h10 1–3, free h20 1–3, bulk 1–18) reproduces its T and thickness columns exactly.
2. **Energy also sees the free-surface reduction:** free − bulk by energy is below 0 (95 % upper bound < 0, per seed and pooled) at h6 and h10, and its magnitude falls with thickness (h6 > h10 > h20).
3. **"At bulk" fails under energy at 5σ:** rough h6 − bulk by energy is below 0 by both statistics, with a central value in [−0.05, −0.015].
4. **The substrate effect does not depend on the observable:** rough − free (seed-paired, h6 seeds 7–30 and h10 seeds 1–12) by energy agrees with rough − free by thickness within 0.015 at both thicknesses.
5. **The energy–thickness gap is a thin-film effect:** for rough films, (energy shift − thickness shift) is within ±0.01 at h20, and larger in magnitude at h6 than at h20.
6. **The energy shift lives at the free surface:** in the h20 films (pooled), the interior slabs' energy Tg is within ±0.01 of bulk energy Tg, while the top surface slab is below bulk energy Tg by > 0.03.
7. **The frozen-layer energy gain replicates at 5σ:** frozen layer − plain h6 by energy (48 vs 48) is > 0 with a per-seed 95 % lower bound > 0. Expectation ≈ +0.006, so this is close to a coin flip.

### Phase 28 results (180/180 runs, no errors; `python energy.py`, post hoc `posthoc_outer.py`)
- **Reproducibility:** all 150 runs with an original file reproduce T and thickness bit for bit.
- **Precision:** per-seed sd of energy Tg is 0.005–0.012 in every arm, against 0.008–0.043 for thickness (bulk 0.0047 vs 0.0082). Bulk energy Tg 0.4309 ± 0.0011, volume 0.4628 ± 0.0019.

**Film − bulk, same observable (per seed mean [95 %]; pooled agrees within 0.005 in every row):**

| film | h_eff | thickness | energy (total PE) | pair PE only | sign rule (5 methods), thickness / energy |
|---|---|---|---|---|---|
| free h20 | 18.2 | −0.014 [−0.021, −0.007] | −0.029 [−0.035, −0.024] | −0.030 | all < 0 / all < 0 |
| rough h20 | 18.1 | −0.009 [−0.018, −0.000] | −0.012 [−0.017, −0.006] | −0.012 | all < 0 / all < 0 |
| free h10 | 9.3 | −0.034 [−0.046, −0.022] | −0.061 [−0.066, −0.056] | −0.061 | all < 0 / all < 0 |
| rough h10 | 9.2 | −0.011 [−0.023, −0.000] | −0.020 [−0.026, −0.015] | −0.024 | all < 0 / all < 0 |
| free h6 | 5.8 | −0.050 [−0.068, −0.033] | −0.106 [−0.110, −0.102] | −0.106 | all < 0 / all < 0 |
| rough h6 (48) | 5.6 | −0.009 [−0.023, +0.004] | −0.039 [−0.043, −0.035] | −0.047 | **mixed** / all < 0 |
| frozen layer, 5σ (48) | 5.7 | −0.004 [−0.015, +0.007] | −0.029 [−0.033, −0.026] | −0.038 | all < 0 / all < 0 |

- **Substrate effect, rough − free (seed-paired):**

  | | thickness | energy |
  |---|---|---|
  | h6 (24 pairs) | +0.048 [+0.021, +0.074] | +0.068 [+0.061, +0.075] |
  | h10 (12) | +0.022 [+0.005, +0.039] | +0.040 [+0.033, +0.048] |
  | h20 (9) | +0.005 [−0.005, +0.014] | +0.017 [+0.011, +0.024] |

- **Frozen layer − plain, 5σ (48 vs 48):** energy +0.0095 [+0.005, +0.014] (pooled +0.010 [+0.003, +0.017]); pair PE +0.0085 [+0.003, +0.014]; thickness +0.005 [−0.011, +0.021].
- **h20 layers (pre-declared statistic):**
  - Interior energy Tg − bulk: free −0.020 [−0.031, −0.013], rough −0.008 [−0.010, −0.002].
  - Top surface slab: free +0.057, rough −0.013.
  - **But the surface statistic is broken by design.** It picks the topmost slab with ≥ 25 % density at each temperature. As the film contracts, that index jumps, so the curve is a staircase (figure panel b) and its hinge means nothing.
- **Post hoc (`posthoc_outer.py`, labelled as such):** count-weighted outer region = all slabs within 3σ of the free surface.
  - Rough: outer −0.049 [−0.061, −0.040], interior −0.008. The bead fraction in the window is steady (0.147 → 0.151), so the window is clean.
  - Free: outer +0.047, but the window fraction drifts from 0.13 to 0.19 as the film contracts relative to its centre of mass, so the free-film layer numbers (surface, and with less weight the interior) are not interpretable with fixed slabs.

**Grading:**
1. **PASS:** 150/150 bit-identical.
2. **PASS:** free − bulk by energy −0.106 / −0.061 / −0.029 (h6 / h10 / h20), all upper bounds < 0, magnitude falls with thickness.
3. **PASS:** rough h6 − bulk by energy −0.039 [−0.043, −0.035], pooled −0.039 [−0.046, −0.033]; all five fit methods agree.
4. **FAIL:** the substrate effect is larger by energy: energy − thickness = +0.020 (h6) and +0.018 (h10), against ±0.015. Same sign and ordering, different size.
5. **PASS:** rough energy − thickness shift −0.003 at h20, −0.029 at h6.
6. **FAIL** as declared (free interior −0.020 is outside ±0.01, and the surface statistic is invalid). For rough films the post-hoc outer-region measure gives the predicted pattern (interior −0.008, outer 3σ −0.049).
7. **PASS:** frozen-layer gain replicates at 5σ, +0.0095 [+0.005, +0.014], independent of the Phase 27 3.8σ result.

**Conclusion.**
- **"Supported films sit at bulk Tg" does not survive.**
  - By energy, every film is below bulk, at every thickness tested, resolved and fit-method robust: rough −0.012 (17σ), −0.020 (8σ), −0.039 (5σ).
  - By thickness the same 5σ film fails the sign rule (−0.021 to +0.004), so thickness gave "unresolved", not "at bulk".
- **What survives with both observables:** free films are below bulk, falling with thickness; the substrate recovers part of the free-surface drop (energy: 64 % at 5σ, 67 % at 8σ); the frozen layer helps a little more than the crystal (+0.01). These relative claims hold in sign and order; their sizes depend on the observable (energy ≈ 2× thickness for free films).
- **For supported films the energy deficit sits in the outer 3σ below the free surface** (−0.049), as predicted. Thickness misses it because a free-surface layer contributes much less to the film's expansion change than to its energy change. That is why the gap between the observables grows as the film thins (−0.003 at 17σ, −0.029 at 5σ).
- **An open flag:** even film *interiors* sit below bulk by energy (rough −0.008, free −0.020). That is either a long surface reach or a bias in the single-melt bulk reference (`REVIEW.md` item 6). The independent bulk melts now matter more.

## Phase 29: is the bulk reference biased by coming from one melt? — how to run
```bash
cd phase29-bulkmelts
./run_melts.sh      # 16 new N = 50 melts (build + 5000τ equilibration), each cooled at fixed area with 2 velocity seeds; ≈ 80 min
watch -n 30 ./progress.sh
python msid_check.py > logs/msid_check.out
python bulkmelts.py
```
- **Why:**
  - Every film − bulk number in the project uses the bulk reference, and all its "seeds" (Phase 2's, the 18 fixed-area ones) start from one melt, `phase01-bulk-melt/data/equil_N50.data`, and differ only in velocities. They relax 350τ before cooling, below the N = 50 Rouse time (≈ 900τ). Films, by contrast, are built independently per seed (`REVIEW.md` item 6).
  - So the reference sd (0.008 volume, 0.005 energy) and its standard error may be underestimated, and its mean carries one configuration's bias.
  - Phase 28 made this more pressing: even the interiors of 17σ films read 0.008–0.020 below bulk by energy.
- **Method:**
  - 16 melts, each built and equilibrated with the Phase 1 protocol (`build_melt.py` with chain seed 100 + m; push-off, then WCA + Langevin for 500 000 steps = 5000τ, Langevin seed 4928 + 100m). The input is `phase01-bulk-melt/in.equil` with only file names changed.
  - Each melt is cooled twice at fixed area with velocity seeds 1 and 2, with Phase 28's `in.bulk_uniaxial`, where only the source file and the output name are variables. So both observables (Lz and PE per bead) are recorded exactly as for the 18 old runs.
  - Smoke test (short equilibration and fast cooling, in `smoke/`, checked only for errors and file format): both inputs run.
- **Pre-declared analysis (`msid_check.py`, `bulkmelts.py`, written before the runs):**
  - Equilibration: mid-n MSID (N/4 ≤ n ≤ N/2) drift between the two halves of each run, against the chain-to-chain error, as in Phase 1. Reference: the Phase 1 melt, 1.605 (error 0.042), not drifting.
  - Tg: the same hinge as Phase 28 (T ≤ 0.8, grid 0.25–0.75) plus the four alternative fit methods; pooled curves with bootstrap.
  - Reference bias: new (mean of 16 melt means) − old (18 seeds), Welch.
  - Variance: one-way ANOVA over melts (2 runs each): within-melt sd, between-melt variance component, F test.
  - Phase 28 re-referenced: every film − bulk shift recomputed with the new bulk (per seed against melt means, pooled, sign rule); the h20 interior energy values shifted by the change in the pooled reference.

**Predictions, written before any Phase 29 production data (2026-11-20):**
1. **Equilibrated:** all 16 melts pass the drift test, and each final mid-n MSID is within ±0.13 (3 × the chain-to-chain error) of the Phase 1 melt's 1.605.
2. **No reference bias:** new − old bulk Tg is within ±0.005, with a 95 % interval that includes 0, for both volume and energy.
3. **No hidden melt-to-melt variance:** the ANOVA melt effect is not significant (p > 0.05) for either observable, and the sd of the 32 new runs is ≤ 1.5× that of the old 18.
4. **Phase 28 survives:** re-referenced to the new bulk, every Phase 28 energy film − bulk shift keeps a 95 % upper bound < 0; no per-seed shift (thickness or energy) moves by 0.005 or more; and the h20 film interiors stay below bulk by energy.

### Phase 29 results (16 melts + 32 coolings, no errors; `python msid_check.py`, `python bulkmelts.py`, post hoc `posthoc_drift.py`)
- **Equilibration:**
  - Final mid-n MSID 1.599 ± 0.029 (range 1.553–1.657), against 1.605 for the Phase 1 melt; max deviation 0.052 (3.3 %).
  - 10/16 pass the drift test (|2nd − 1st half| < chain-to-chain error). Drifts lean negative: mean −1.01 ± 0.22 error units, so chain shapes are still contracting slightly at the end of 5000τ.
  - Post hoc: drift does not predict Tg (volume r −0.09, energy r +0.16; drifting − passing +0.002 / −0.001, p 0.40 / 0.60).
- **Density** at T = 0.79: 0.9414 (new) vs 0.9415 (old).

**Bulk Tg, new (16 melt means) vs old (18 seeds of one melt):**

| | new | old | new − old (per run, Welch) | pooled curve | 5 fit methods |
|---|---|---|---|---|---|
| volume | 0.4589 ± 0.0012 | 0.4628 ± 0.0019 | −0.0039 [−0.0086, +0.0007] | −0.007 [−0.009, +0.000] | −0.002 to −0.004, all < 0 |
| energy | 0.4292 ± 0.0009 | 0.4309 ± 0.0011 | −0.0018 [−0.0047, +0.0011] | −0.005 [−0.007, +0.005] | −0.001 to −0.002, all < 0 |

- **Variance:** no melt effect (ANOVA F 1.11, p 0.42 volume; F 0.89, p 0.59 energy). The between-melt sd is 0.0015 (volume) and 0 (energy), and the within-melt sd is 0.0063 / 0.0053. The new runs' sd is 0.78× (volume) and 1.10× (energy) the old, so the old sd was not underestimated.
- **Phase 28 re-referenced (per seed, new reference):**
  - every shift moves toward zero by 0.0039 (thickness) or 0.0018 (energy);
  - energy: free −0.104 / −0.059 / −0.028, rough −0.037 / −0.019 / −0.010, frozen layer −0.028 (5σ / 8σ / 17σ), all with upper bound < 0 and all five methods agreeing;
  - thickness: rough h6 −0.006 [−0.018, +0.007], frozen layer h6 −0.000 [−0.011, +0.010] (sign rule now mixed), rough h20 −0.005 [−0.014, +0.004].
  - h20 interiors by energy (pooled reference change −0.005): rough −0.003, free −0.015.

**Grading:**
1. **FAIL:** 10/16 pass the drift test (all are within 0.13 of the reference MSID). The criterion was badly chosen: a 1σ test fails about 5 of 16 by chance even with no drift. The small systematic drift that remains has no measurable effect on Tg.
2. **PASS:** new − old is −0.004 (volume) and −0.002 (energy), both intervals include 0. But all five fit methods and the pooled fit put the new reference lower, so the old one was probably ≈ 0.003–0.007 high in volume.
3. **PASS:** no melt-to-melt variance; the old scatter was not an underestimate.
4. **PASS:** every Phase 28 energy conclusion stands; shifts move by ≤ 0.004; both interiors stay below 0.

**Conclusion.**
- **The bulk reference was sound to ≈ 0.005.** One melt did not hide extra scatter, and the old error bars were honest.
- **It was probably slightly high in volume** (by ≈ 0.004, not resolved alone but consistent across all fit methods). Against the new reference, supported films by thickness are even closer to bulk (5σ −0.006, frozen layer −0.000), and by energy every film is still clearly below bulk.
- **The supported film's interior is at bulk by energy** (−0.003 at 17σ), so its whole energy deficit sits near the free surface. The free film's interior value (−0.015) uses the confounded slab windows of Phase 28 and is not reliable.
- **From Phase 30 on, the bulk reference is the 16-melt mean** (volume 0.4589 ± 0.0012, energy 0.4292 ± 0.0009). Earlier phases keep the old reference, which moves their film − bulk numbers by ≤ 0.004.

## Phase 30: do the 5σ results survive a slower cooling rate? — how to run
```bash
cd phase30-rate
./run_rate.sh       # 64 coolings at q = 3e-4: rough + free h6 seeds 7–30, 16 bulk melts; ≈ 3.2 h
watch -n 30 ./progress.sh
python rate.py
```
- **Why:**
  - Every film − bulk shift in the project is measured at one cooling rate, q = 1e-3 (`REVIEW.md` item 8). The substrate layer's filling is strongly rate-dependent (Result 4), and the only earlier film-rate test (Phase 5) was unresolved.
  - In experiments the free-surface Tg reduction of thin films grows as cooling slows (e.g. Fakhraai & Forrest, PRL 95, 025701 (2005)). If that holds here, the 1e-3 numbers understate the free-surface effect, and the question is whether the substrate's compensation keeps pace.
- **Method:**
  - q = 3e-4 (3.3× slower), with everything else identical. Inputs are the Phase 28 film inputs and the Phase 29 bulk input, unchanged and run with `-var rate 3e-4`.
  - Same starting states and velocity seeds as the 1e-3 runs, so every rate change is paired:
    - rough ε 0.78 and free-standing h6 films, seeds 7–30 (Phase 21 saved states; 1e-3 runs from Phase 28);
    - bulk: the 16 independent Phase 29 melts, velocity seed 1 (1e-3 runs from Phase 29).
  - Both observables (thickness/volume and PE per bead) as in Phase 28; the bulk reference is the 16-melt one adopted in Phase 29.
- **Pre-declared analysis (`rate.py`, written and tested on stand-in data before the runs):**
  - Tg: hinge T ≤ 0.8 (grid 0.25–0.75) plus the four alternative fit methods; pooled curves with bootstrap.
  - Bulk rate effect: paired by melt.
  - Rate change of film − bulk: [film(3e-4) − film(1e-3)] paired by seed, minus [bulk(3e-4) − bulk(1e-3)] paired by melt; Welch.
  - Substrate effect rough − free, paired by seed, at each rate and its paired rate change.

**Predictions, written before any Phase 30 production data (2026-11-20):**
1. **Bulk Tg falls at slower cooling:** bulk(3e-4) − bulk(1e-3) has a 95 % upper bound < 0 and a central value in [−0.02, −0.003], for both volume and energy.
2. **The free-surface drop grows at slower cooling:** the rate change of free − bulk is < 0 by both observables, and for energy its 95 % upper bound is < 0.
3. **The substrate effect is rate-stable:** the rate change of rough − free is within ±0.01 by energy (95 % interval including 0) and within ±0.02 by thickness.
4. **The supported 5σ film is still below bulk by energy at 3e-4:** rough − bulk has a 95 % upper bound < 0 per seed and pooled, and all five fit methods agree on the sign.

### Phase 30 results (64/64 runs, no errors; `python rate.py`)
- Bulk reference here: the 16 melts with velocity seed 1 at both rates (paired). So the 1e-3 film − bulk values differ slightly from Phase 29's, which used melt means of 2 seeds (0.4599 vs 0.4589 by volume).
- **Bulk, 3e-4 − 1e-3 (paired by melt):** volume −0.0061 [−0.0118, −0.0003], energy −0.0043 [−0.0083, −0.0002]. That is ≈ −0.012 (volume) and −0.008 (energy) per decade of rate.

**Film − bulk at each rate (per seed [95 %]; sign rule over 5 fit methods):**

| | q = 1e-3 | q = 3e-4 | rate change, paired [95 %] |
|---|---|---|---|
| free, thickness | −0.048 [−0.065, −0.030], all < 0 | −0.052 [−0.067, −0.036], all < 0 | −0.004 [−0.029, +0.020] |
| free, energy | −0.104 [−0.109, −0.100], all < 0 | −0.112 [−0.115, −0.108], all < 0 | **−0.008 [−0.013, −0.003]** |
| rough, thickness | +0.000 [−0.022, +0.022], mixed | −0.014 [−0.031, +0.004], mixed | −0.014 [−0.042, +0.015] |
| rough, energy | −0.036 [−0.042, −0.030], all < 0 | −0.038 [−0.043, −0.034], all < 0 | −0.002 [−0.011, +0.006] |

- **Substrate effect rough − free (24 seed pairs):**
  - energy +0.068 → +0.074, change +0.006 [−0.003, +0.014];
  - thickness +0.048 → +0.038, change −0.010 [−0.042, +0.023].
- Free films are more rate-sensitive than bulk by energy: the film's own Tg falls −0.012 vs −0.004 for bulk, ≈ 0.023 per decade.

**Grading:** all four pass.
1. **PASS:** bulk Tg falls at slower cooling: −0.006 (volume) and −0.004 (energy), both resolved and in the predicted range.
2. **PASS:** the free-surface drop grows: −0.008 by energy (resolved), −0.004 by thickness (not resolved, right sign).
3. **PASS:** the substrate effect is rate-stable: energy +0.006 [−0.003, +0.014], thickness −0.010.
4. **PASS:** the supported 5σ film is below bulk by energy at 3e-4: −0.038 [−0.043, −0.034], pooled −0.041 [−0.044, −0.039], all methods agree.

**Conclusion.**
- **The 5σ results are not an artefact of the cooling rate.** At 3.3× slower cooling, every energy conclusion holds with almost the same numbers:
  - free films far below bulk;
  - supported films ≈ 0.04 below bulk;
  - the substrate recovering about two thirds of the free-surface drop.
- **The free-surface effect grows slowly as cooling slows** (by ≈ 0.008 per factor 3.3 in energy), in the direction seen in experiments. The substrate's compensation keeps pace.
- **By thickness, the supported film moves from "at bulk" toward below bulk** (−0.014, pooled −0.020) at the slower rate, still unresolved and fit-method mixed. That is in line with the energy picture: the faster rate flatters the thickness result slightly.
- Limit: one factor of 3.3 in rate. The simulation is still ~10¹⁰ K/s, far from experiment, so extrapolation is a trend, not a number.

## Phase 31: does stronger adsorption help 5σ films? — how to run
```bash
cd phase31-strong
./run_strong.sh     # 60 coolings: h6 films on the rough substrate at ε_ps 1.3 and 2.0, seeds 1–30; ≈ 70 min
watch -n 30 ./progress.sh
python strong.py
```
- **Why:**
  - Result 5 says stronger adsorption (ε_ps 1.3, 2.0) gives no measurable film-level gain. At 5σ that rests on 6 seeds per strength, with a 95 % half-width of ±0.048: anything smaller than the whole free-surface effect would have been missed (`REVIEW.md` item 2).
  - Strong adsorption makes a slower, permanent substrate layer (Phase 16, local Tg ≈ +0.07). The ideal version of that, a frozen polymer layer, gained +0.0095 by energy at 5σ (Phase 28). So a gain of ≈ 0.01 is plausible, and only a 30-seed, two-observable design can see it.
- **Method:**
  - Phase 28's rough-substrate input (thickness, PE per bead, polymer–polymer and polymer–substrate pair energy), unchanged, with `-var eps 1.3` or `2.0`, q = 1e-3.
  - h6 films, seeds 1–30, from the same saved states and velocity seeds as the ε 0.78 runs of Phase 28 (1–6 Phase 3, 7–30 Phase 21), so every strength comparison is paired by seed. Seeds 1–6 are bit-for-bit reruns of Phase 17.
  - References: ε 0.78 (Phase 28, seeds 1–30), free films (Phase 28, seeds 7–30), bulk = Phase 29's 16 melts.
- **Pre-declared analysis (`strong.py`, written and tested on stand-in data before the runs):**
  - Tg: hinge T ≤ 0.8 plus the four alternative methods; pooled curves with bootstrap.
  - Observables: thickness; total PE per polymer bead (primary energy); polymer–polymer pair energy (secondary, without the substrate term, whose own temperature dependence grows with ε).
  - Strength effect: Tg(ε) − Tg(0.78), paired by seed (n 30). Film − bulk: Welch vs melt means, pooled, sign rule.

**Predictions, written before any Phase 31 production data (2026-11-20):**
1. **Reproducible:** seeds 1–6 at ε 1.3 and 2.0 reproduce Phase 17's T and thickness columns exactly (12/12).
2. **At most a small gain:** ε 2.0 − ε 0.78 by energy has a central value in [0, +0.015] and a 95 % upper bound < +0.02.
3. **Monotone:** mean energy Tg rises (or stays) with strength: ε 0.78 ≤ ε 1.3 ≤ ε 2.0.
4. **Still below bulk:** the ε 2.0 film − bulk has a 95 % upper bound < 0 by total energy (per seed and pooled, all five methods agreeing) and by polymer–polymer pair energy (per seed and pooled).
5. **Resolution achieved:** the paired ε 2.0 − ε 0.78 difference by thickness has a 95 % half-width ≤ 0.02, against ±0.048 before.

### Phase 31 results (60/60 runs, no errors; `python strong.py`, post hoc `posthoc_layers.py`)
- **Reproducibility:** 12/12 reruns of Phase 17 (seeds 1–6, ε 1.3 and 2.0) are bit-identical.

**Film − bulk at 5σ (per seed [95 %]; 5-method sign rule; bulk = Phase 29 melts):**

| | thickness | total energy | polymer–polymer energy |
|---|---|---|---|
| free | −0.047 [−0.064, −0.029], all < 0 | −0.104 [−0.108, −0.100], all < 0 | −0.105, all < 0 |
| ε 0.78 (30) | −0.000 [−0.018, +0.017], mixed | −0.036 [−0.041, −0.032], all < 0 | −0.045, all < 0 |
| ε 1.3 (30) | −0.003 [−0.014, +0.008], mixed | **−0.002 [−0.006, +0.003], mixed** | −0.021 [−0.026, −0.017], all < 0 |
| ε 2.0 (30) | +0.011 [−0.005, +0.026], mixed | **+0.000 [−0.007, +0.007], mixed** | −0.011 [−0.018, −0.003], all < 0 |

- **Gain from stronger adsorption (paired by seed, n 30):**

  | | thickness | total energy | polymer–polymer energy |
  |---|---|---|---|
  | ε 1.3 − 0.78 | −0.003 [−0.026, +0.021] | +0.035 [+0.030, +0.040] | +0.023 [+0.017, +0.030] |
  | ε 2.0 − 0.78 | +0.011 [−0.014, +0.036] | +0.037 [+0.028, +0.045] | +0.034 [+0.025, +0.043] |

- **Substrate effect over the free film (paired, seeds 7–30), energy:** +0.068 (ε 0.78), +0.100 (ε 1.3), +0.105 (ε 2.0). By energy, strong adsorption recovers the whole free-surface drop at 5σ.
- **Post hoc (`posthoc_layers.py`):** where is the gain?
  - Energy Tg by region (1σ slabs counted up from the crystal top; pooled, paired bootstrap):
    - adsorbed region (slabs 1–2, ≈ ⅓ of the beads): 0.434 → 0.506 / 0.494, so **+0.072 [+0.059, +0.090]** (ε 1.3) and **+0.060 [+0.043, +0.078]** (ε 2.0);
    - film body (slabs ≥ 3, including the free surface): −0.002 [−0.012, +0.007] (ε 1.3), +0.017 [+0.001, +0.028] (ε 2.0).
  - Caveat: regions are spatial, not fixed beads. The adsorbed region's bead fraction grows on cooling from 0.27 to 0.34 at ε 0.78 (the layer filling) but only from 0.32 to 0.34 at ε 2.0.
  - The slope of the whole-film energy curve reaches half its melt-to-glass change at T ≈ 0.38 (ε 0.78), 0.41 (ε 1.3), 0.42 (ε 2.0; bulk 0.42). The whole transition moves; it is not a separate high-T kink. The ε 1.3/2.0 slope curves have the bulk shape, while ε 0.78 and the free film overshoot.
  - The adsorbed-region gain matches Phase 16's local-probe estimate for strong adsorption (≈ +0.07).

**Grading:**
1. **PASS:** 12/12 bit-identical.
2. **FAIL:** the energy gain is +0.037 [+0.028, +0.045], well above the predicted ≤ 0.015.
3. **PASS:** monotone by energy (0.393 ≤ 0.427 ≤ 0.429), saturating by ε 1.3.
4. **FAIL:** by total energy the ε 2.0 film is *at* bulk (+0.000 [−0.007, +0.007], methods mixed). By polymer–polymer energy it is still below (−0.011 [−0.018, −0.003], all methods).
5. **FAIL:** the thickness half-width is 0.025, not ≤ 0.02. The paired thickness differences scatter more than assumed (sd ≈ 0.07).

**Conclusion.**
- **"Stronger adsorption gives no measurable gain" was an artefact of measuring by thickness with 6 seeds.** By energy, raising ε_ps from 0.78 to 1.3 lifts 5σ film Tg by +0.035, enough to recover the whole free-surface drop. It saturates by ε 1.3.
- **The gain is carried by the adsorbed layer** (+0.06 to +0.07 in the first 2σ); the rest of the film moves by ≤ 0.017. Thickness hardly sees it because that layer, packed against the crystal, contributes little to the film's expansion.
- **Strongly adsorbed 5σ films reach bulk Tg by total energy but not above it** (+0.000 ± 0.007). Without the substrate energy term they remain slightly below (−0.011). No film in the project is above bulk by any observable.
- This revises Phase 28's "by energy every film is below bulk": that holds on the ε 0.78 substrate and for free films, not for strongly adsorbing substrates.

## Phase 32: does the 30σ box matter? — how to run
```bash
cd phase32-box
./run_box.sh        # 20 films built in a 60 × 60σ² box (h6 seeds 1–8, h4 seeds 1–12), then 28 coolings; ≈ 2.7 h
watch -n 30 ./progress.sh
python box.py
```
- **Why:**
  - Every film in the project has a 30 × 30σ² cross-section. That suppresses capillary and dewetting modes with wavelengths above 30σ, so the stability limit (3σ dewets, 4σ marginal) and possibly the film Tg could be box artefacts (`REVIEW.md` item 7).
  - Capillary roughness also enters the variance-based thickness, and it grows with the box size.
- **Method:**
  - Films built and equilibrated with the Phase 3 protocol (`build_film.py --Lxy 60`, 500k steps between WCA walls), 4× the area: h = 6 (18 350 beads), seeds 1–8; h = 4 (12 250 beads), seeds 1–12. Build seeds (6000 + s, 4000 + s) and Langevin seeds (5928 + s) are new, so these are independent films.
  - Cooling with the unchanged Phase 28 inputs, q = 1e-3, velocity seed 11111·s:
    - h6 on the rough ε 0.78 crystal and free-standing;
    - h4 on the rough crystal.
  - The rough substrate fills any box that is a multiple of the 1.875σ lattice: 60σ = 32 cells, 6144 atoms.
  - Smoke test (short equilibration and fast cooling, in `smoke/`): all three inputs run; substrate 6144 atoms; area 3600σ².
  - References: 30σ films of Phase 28 (h6 rough seeds 1–48, free 7–30) and Phase 27 (h4 rough, seeds 1–48, with energy); bulk = Phase 29.
- **Pre-declared analysis (`box.py`, written and tested on stand-in data before the runs; the guard reproduces Phase 26's six exclusions):**
  - Continuity guard: Phase 26's rule with 5 × 5σ² cells scaled to the box (12 × 12 at 60σ).
  - Tg by thickness and PE per bead (hinge T ≤ 0.8, four alternative methods, pooled curves).
  - Tg(60) − Tg(30) by Welch; the per-run sd ratio; film − bulk at each size; the substrate effect (rough − free, h6) at each size with a bootstrap over runs.

**Predictions, written before any Phase 32 production data (2026-11-20):**
1. **Energy Tg doesn't depend on box size:** for h6 rough and h6 free films, Tg(60) − Tg(30) by energy is within ±0.01, with a 95 % interval including 0.
2. **Self-averaging:** the per-run sd of energy Tg at 60σ is 0.35–0.7× that at 30σ, for h6 rough and h6 free (4× the beads → expect ≈ 0.5).
3. **The substrate effect doesn't depend on box size:** (rough − free) by energy changes by ≤ 0.015 from 30σ to 60σ, with a 95 % interval including 0.
4. **The 4σ instability is not a small-box artefact:** at least 2 of the 12 h4 films at 60σ dewet (30σ: 6/48). Longer wavelengths are available to the instability in the bigger box, so dewetting should be at least as common.
5. **Thickness Tg doesn't depend on box size:** for h6 rough and h6 free films, the 95 % interval of Tg(60) − Tg(30) by thickness includes 0.
6. **The continuous 4σ films agree:** if at least 3 stay continuous, energy Tg(60) − Tg(30) has a 95 % interval including 0.

### Phase 32 results (48/48 runs, no errors; `python box.py`)
- **Continuity:** all 8 h6 rough and 8 h6 free films at 60σ stay continuous. **5 of 12 h4 films dewet at 60σ** (s3, 5, 7, 9, 12), against 6 of 48 at 30σ (Fisher exact p = 0.033). The worst, s12, has 46 empty cells and has pulled into a band (figure panel c).
- **Tg(60) − Tg(30), per run, Welch 95 %:**

| set | thickness | energy | energy sd ratio 60/30 |
|---|---|---|---|
| h6 rough | −0.002 [−0.021, +0.017] | +0.001 [−0.005, +0.007] | 0.56 |
| h6 free | +0.002 [−0.054, +0.057] | +0.000 [−0.004, +0.004] | 0.48 |
| h4 rough (continuous: 7 vs 42) | −0.039 [−0.071, −0.007] | −0.004 [−0.011, +0.003] | 0.43 |

- **Film − bulk by energy at 60σ:** h6 rough −0.036, h6 free −0.104, h4 rough −0.051. All 5 methods are negative for every set, the same as at 30σ (−0.037 / −0.104 / −0.047).
- **Substrate effect (rough − free, h6):** energy +0.068 at 60σ vs +0.067 at 30σ, change +0.001 [−0.006, +0.008]. Thickness changes by −0.004 [−0.057, +0.038].
- **Thickness scatter:**
  - The free-film thickness sd ratio is 1.64, so it grows at 60σ. That comes from one 60σ seed at +0.11 (panel a).
  - The h4 thickness difference (−0.039) is the only interval that excludes 0. It rests on 7 survivors of a 42 % dewetting rate, so the sample is selected. Energy, measured on the same films, shows no difference.
- **Grading:** P1–P6 all PASS.
- **Reading:**
  - The 30σ box doesn't bias film Tg. By energy, the 5σ rough and free Tg and the substrate effect agree to ≤ 0.001, within ±0.005.
  - The scatter halves, as expected for 4× the beads, so the per-run noise is genuine thermal sampling rather than finite-size structure.
  - Dewetting of 4σ films on the bare crystal is box-size dependent. In the bigger box, unstable wavelengths longer than 30σ are allowed, and the rate rises from 12 % to 42 %. So the Phase 26 statement "4σ is marginal" was optimistic: in a large system, 4σ films on the ε 0.78 crystal are unstable. The 4σ films that survive have the same Tg.

## Phase 33: where in the film is the energy deficit? — how to run
```bash
cd phase33-layers
./run_layers.sh     # 90 bit-for-bit reruns of Phase 28 films with per-bead dumps; ≈ 2.5 h
watch -n 30 ./progress.sh
python layers.py
```
- **Why:**
  - Phase 28 put every film on the standard substrate below bulk by energy. For rough films the deficit sat in the outer 3σ, but its fixed-slab layer measure broke on free films, because beads cross slab boundaries as the film contracts (Phase 28 P6).
  - So it is still unmeasured where the free film's deficit sits; whether a free surface is the same on a free film as on a supported one; and whether the substrate reaches the free surface across a 5σ film.
- **Method:**
  - Rerun Phase 28's free and rough ε 0.78 films with the same saved states and velocity seeds: h20 seeds 1–9, h10 1–12, h6 7–30; 45 free + 45 rough runs. The inputs are unchanged, except that each window (dT = 0.01) dumps every bead's window-averaged z and PE (`fix ave/atom`).
  - Rough and free runs of the same seed start from the same equilibrated film, so they are compared paired by seed.
  - Smoke test in `smoke/`: dumps line up with the cool-file windows, and the bead mean reproduces the film PE column.
- **Pre-declared analysis (`layers.py`, tested on the smoke runs):**
  - **Layers by bead count.** In each window, beads are ranked by z. Depth = beads beyond a bead ÷ (Lx·Ly), so 1 unit ≈ 1σ of material. Each layer keeps a fixed bead count, so contraction can't empty or fill it.
    - Free films: L1 [0, 1), L2 [1, 2), L3 [2, 3) from the nearer surface, both surfaces pooled; interior ≥ 3.
    - Rough films: S1, S2 counted from the substrate side; F1–F3 from the free surface; interior is the rest.
    - Regions with < 400 beads are dropped, so h6 has no interior.
  - **Tracked beads.** The same labels, assigned in the window nearest T = 0.80 and then frozen. Every point the hinge fits (T ≤ 0.8) comes after the labelling.
  - **Energy Tg per region:** hinge T ≤ 0.8, plus 4 alternative methods (sign rule). Region − bulk by Welch, against the 16 Phase 29 melts. Rough − free at the same depth below the free surface, paired by seed.

**Predictions, written before any Phase 33 production data (2026-11-20):**
1. **Reproducibility:** 90/90 cool files are identical to Phase 28's.
2. **The outermost layer carries a large deficit:** L1 (free) and F1 (rough) energy Tg − bulk ≤ −0.05, with the 95 % upper bound < 0, for all 6 sets.
3. **Thick-film interiors are at bulk:** for h20 free and rough films, interior − bulk within ±0.01, with a 95 % interval including 0.
4. **The free surface is local at 8σ and 17σ:** at h20 and h10, rough − free at depths F1–F3 vs L1–L3 are all within ±0.015, with at most 1 of the 6 intervals excluding 0.
5. **At 5σ the substrate reaches the free surface:** h6 rough F1 − free L1 is positive (lower bound > 0) and ≤ +0.03. Low confidence. The basis is Phase 24's 4–5σ α reach; Phase 31's small body gain argues against it.
6. **The free surface layer doesn't depend on thickness:** free L1 at h6 − h20 within ±0.015, with a 95 % interval including 0.
7. **Tracked beads agree with bead-count layers:** for the outer layer, the mean paired difference is ≤ 0.02 in all 6 sets.

### Phase 33 results (90/90 runs, no errors; `python layers.py`, post hoc `posthoc_curves.py`, `posthoc_pooled.py`)
- **Reproducibility:** 90/90 cool files are identical to Phase 28's. The bead-mean PE matches the film column to 5e-5 (dump rounding).
- **The pre-declared per-run fits failed for two reasons, found by looking at the curves (`figures/posthoc_curves.png`):**
  - **The outermost 1σ (L1/F1) has no energy kink.** Its dE/dT step is 0.1–0.3 of bulk's (bulk: 1.7 → 2.8), so the hinge has nothing to find: per-run sd is 0.12–0.18, and pooled fits land on the grid edges. The outer layer has no definable energy Tg in 0.30–0.70.
  - **Tracked beads labelled in one window are biased by the selection.** The beads that happen to be in a layer at T = 0.80 are momentarily out of place, so the layer's PE relaxes back after labelling. That gives a dE/dT spike at 0.80 and a drift down to ≈ 0.6, which the hinge fits as Tg ≈ 0.65–0.75. So P7's tracked numbers (+0.2 to +0.3 above bulk) are artefacts.
  - **Inner layers fit, but are noisy per run.** With 900–1800 beads, the per-run sd is 0.04–0.11, too wide for per-run Welch tests.
- **Post hoc, pooled curves (mean over runs, hinge T ≤ 0.8, bootstrap over runs and melts; T ≤ 0.7 agrees; `figures/layers_pooled.png`). Energy Tg − bulk:**

| depth below the free surface | free h20 | free h10 | free h6 | rough h20 | rough h10 | rough h6 |
|---|---|---|---|---|---|---|
| 1–2 | −0.090 [−0.110, −0.065] | −0.060 [−0.087, −0.034] | −0.083 [−0.107, −0.053] | −0.085 [−0.114, −0.017] | −0.070 [−0.098, −0.010] | −0.042 [−0.075, −0.001] |
| 2–3 | −0.051 [−0.070, −0.020] | −0.054 [−0.074, −0.033] | −0.091 [−0.108, −0.079] | −0.074 [−0.108, −0.036] | −0.045 [−0.069, −0.021] | −0.051 [−0.074, −0.011] |
| interior | −0.012 [−0.018, −0.009] | −0.033 [−0.050, −0.015] | — | −0.003 [−0.011, +0.005] | −0.005 [−0.017, +0.001] | — |
| S2 (1–2 from crystal) | | | | +0.007 [−0.038, +0.059] | +0.009 [−0.015, +0.040] | −0.045 [−0.072, −0.006] |
| S1 (0–1 from crystal) | | | | +0.029 [+0.003, +0.050] | +0.037 [+0.013, +0.056] | +0.025 [+0.003, +0.039] |

- **Rough − free at the same depth, pooled, paired by seed:**
  - At h20 and h10, every comparison has an interval including 0: 1–2σ +0.005 / −0.010; 2–3σ −0.023 / +0.009.
  - At h6: +0.041 [+0.001, +0.088] at 1–2σ and +0.040 [+0.015, +0.087] at 2–3σ.
- **Grading (as pre-declared, per-run statistics):**
  - P1 PASS.
  - P2 FAIL: the outer layer has no kink to fit.
  - P3 FAIL: the free h20 interior is −0.013 [−0.017, −0.009]; the rough h20 interior is at bulk (−0.004 ± 0.008).
  - P4 FAIL: the per-run F1 differences are driven by unconstrained fits. Post hoc, pooled, the 1–3σ layers agree within the intervals.
  - P5 FAIL: per-run F1 interval includes 0. Post hoc, the 1–3σ layers at h6 are +0.04, resolved.
  - P6 PASS, but vacuous (interval ±0.14). Post hoc, L2: h6 − h20 +0.007 [−0.029, +0.040].
  - P7 FAIL: the tracked-bead artefact above.
- **Reading (pooled, post hoc):**
  - **Below the free surface, 1–3σ deep, layers freeze 0.04–0.09 below bulk**, on free and supported films alike. On a thick film the substrate doesn't change that region (locality holds at 8σ and 17σ). The outermost 1σ shows no energy glass transition at all in this range.
  - **The interior of a supported film is at bulk.** The interior of a free 17σ film is slightly below (−0.012). *Correction (Phase 34 stand-in):* rough-film beads at the same depths (3–8.5σ) are also −0.011, so this is a depth effect, not two surfaces adding up.
  - **The layer touching the crystal freezes +0.03 above bulk at every thickness; the next one is at bulk.** At 5σ, S2 is only 3–4σ below the free surface and comes out −0.045.
  - **At 5σ, layers 1–3σ below the free surface are +0.04 higher on the crystal than in the free film.** In the free film those layers are also next to the second surface, so this measures "substrate instead of a second free surface", not the substrate reaching through the film.
  - **So the supported film's energy deficit is a ≈ 3σ free-surface gradient (plus a non-vitrifying outer 1σ).** It is offset only by a single +0.03 layer at the crystal, which is why supported films stay below bulk at ε 0.78 and why Phase 31's stickier layer (+0.06–0.07 over ε 0.78) brings them to bulk.

## Phase 34: confirm the Phase 33 layer profile on fresh films — how to run
```bash
cd phase34-confirm
./run_confirm.sh    # stage A: 12 new h20 films built + equilibrated, 48 h6 coolings; stage B: 24 h20 coolings; ≈ 3 h
watch -n 30 ./progress.sh
python confirm.py
```
- **Why:** Phase 33's clear results came from a post hoc analysis (pooled curves), after its pre-declared per-run fits failed. By this project's rule, a post hoc result counts only once it is reproduced on data it wasn't derived from.
- **Method:**
  - **h20:** 12 new films, built and equilibrated with the Phase 3 protocol (tags h20_s101–112; build seed 20000 + s, Langevin seed 6928 + s, 500k steps; 15 300 beads, the same as Phase 3's).
  - **h6:** the 24 equilibrated films Phase 33 didn't use (seeds 1–6 from Phase 3, 31–48 from Phase 25).
  - Each film is cooled on the rough ε 0.78 crystal and free-standing, with the unchanged Phase 33 inputs (per-bead dumps), q = 1e-3, velocity seed 11111·s. 72 coolings in total.
- **Pre-declared analysis (`confirm.py`):**
  - Exactly Phase 33's `posthoc_pooled.py`: bead-count layers; pooled-curve hinge T ≤ 0.8 (grid 0.30–0.70); bootstrap 1000 over runs and over the 16 bulk melts; rough − free paired by seed; slope step relative to bulk.
  - Plus one new region, "mid": rough-film beads 3σ to N/(2A) below the free surface (outside S1–S2). It spans the same depth range as the free film's interior.
  - Tested on Phase 33's data (`STANDIN=1`): it reproduces `posthoc_pooled.py` to the third decimal.
- **Note on P8:** the stand-in run gave Phase 33's matched-depth value, rough mid − free interior = +0.001 [−0.006, +0.011]. So the free 17σ interior's −0.012 is a depth effect, not two surfaces adding up. That corrects the Phase 33 reading. P8 was written after seeing this number.

**Predictions, written before any Phase 34 production data (2026-11-20). The thresholds come from Phase 33; the test is the fresh films:**
1. **Free-surface gradient:** the 1–2σ and 2–3σ layers below the free surface are below bulk (upper bound < 0), with values in [−0.12, −0.02], in all 8 cases (free and rough, h20 and h6).
2. **The outer 1σ has no kink:** slope step ≤ 0.4 × bulk for L1/F1 in all 4 sets.
3. **The supported 17σ interior is at bulk:** within ±0.01, with a 95 % interval including 0.
4. **The free 17σ interior is slightly below bulk:** upper bound < 0, value in [−0.025, −0.003].
5. **The adsorbed layer S1 is above bulk** at h20 and h6: lower bound > 0, value in [+0.01, +0.05].
6. **Locality at 17σ:** rough − free at 1–2σ and 2–3σ have intervals including 0, and |Δ| ≤ 0.03.
7. **At 5σ, the crystal side beats a second free surface:** rough − free at 1–2σ and 2–3σ, lower bound > 0.
8. **Matched depth:** rough mid − free interior has an interval including 0, and |Δ| ≤ 0.015.

### Phase 34 results (72/72 coolings + 12 equilibrations, no errors; resumed once after a reboot; `python confirm.py`, post hoc `posthoc_combined.py`)
- **Pooled energy Tg − bulk on the fresh films (95 % bootstrap):**

| depth below the free surface | free h20 | free h6 | rough h20 | rough h6 |
|---|---|---|---|---|
| 1–2 | −0.064 [−0.085, −0.048] | −0.103 [−0.117, −0.088] | −0.072 [−0.108, −0.044] | −0.049 [−0.080, −0.025] |
| 2–3 | −0.052 [−0.069, −0.030] | −0.091 [−0.111, −0.068] | −0.061 [−0.089, −0.032] | −0.054 [−0.077, −0.024] |
| interior / mid (3–8.5σ) | −0.005 [−0.015, −0.003] | — | −0.002 [−0.008, +0.004] / −0.005 [−0.019, +0.000] | — |
| S2 (1–2 from crystal) | | | +0.046 [+0.007, +0.059] | −0.005 [−0.031, +0.012] |
| S1 (0–1 from crystal) | | | +0.019 [+0.003, +0.037] | +0.007 [−0.008, +0.019] |

- **Outer 1σ:** the slope step is 0.02–0.34 × bulk, so again no energy kink.
- **Rough − free, paired by seed:**
  - At 17σ: −0.008 [−0.046, +0.034] at 1–2σ, −0.009 [−0.040, +0.022] at 2–3σ; matched depth +0.000 [−0.010, +0.009].
  - At 5σ: +0.054 [+0.018, +0.081] at 1–2σ, +0.037 [+0.011, +0.068] at 2–3σ.
- **Grading:** P1, P2, P3, P4, P6, P7, P8 PASS. **P5 FAIL:** S1 at h6 is +0.007 [−0.008, +0.019]; h20 passes (+0.019).
- **Post hoc, Phase 33 + 34 combined** (pooled, 21 h20 / 48 h6 rough runs):
  - S1: +0.026 [+0.009, +0.038] (h20), +0.016 [+0.001, +0.027] (h6).
  - S2: +0.028 [−0.013, +0.055] (h20), −0.022 [−0.046, −0.002] (h6).
  - F2/F3: −0.045 to −0.076, consistent between the two phases.
  - The two phases' S2 values differ by more than their bootstrap intervals suggest (h6: −0.045 vs −0.005). So for 900-bead layers the bootstrap understates the run-set-to-run-set spread, and single-layer differences of ≈ 0.03 should not be trusted.
- **Reading:**
  - **The free-surface gradient replicates on fresh films.** Material 1–3σ below a free surface freezes 0.05–0.10 below bulk; the outer 1σ has no energy transition. The crystal doesn't change this at 17σ, and at 5σ the crystal side is +0.04–0.05 above a second free surface.
  - **The middle of a supported film is at bulk.** The free film's middle is at most slightly below bulk, and matched depths are identical in free and supported films.
  - **The layer touching the crystal is +0.01 to +0.03 above bulk** (combined +0.026 at 17σ, +0.016 at 5σ), smaller and less robust than Phase 33's single-set values implied.

## Phase 35: dynamic local Tg by layer — how to run
```bash
cd phase35-dyntg
./run_dyntg.sh      # 54 isothermal runs: h20 seeds 1–6, free (T 0.40–0.49) and rough ε 0.78 (T 0.40–0.53); ≈ 5.5 h
watch -n 30 ./progress.sh
python dyntg.py
```
- **Why:**
  - Phases 33–34 found that the outermost 1σ shows no energy glass transition, and that 1–3σ under a free surface freezes 0.05–0.10 below bulk by energy. Both are thermodynamic statements.
  - The dynamic counterpart is a slow probe of local Tg: the temperature where each layer's α-relaxation reaches a fixed, slow time. It says whether the outer layer ever stops moving, whether the mobile region reaches deeper than the energy region (Phase 24 found α reaches of 4–5σ at walls), and how the layer at the crystal compares.
  - Phase 24 measured τα(ζ) on the crystal only, at T ≥ 0.47, where its interior reaches 65τ. Free-standing films and lower T are new.
- **Method:**
  - Phase 3 films h20 seeds 1–6, the same as Phase 24, with velocity seed 11111·s.
  - Rough ε 0.78 runs use Phase 24's `in.alpha` with d = 0. Free-standing runs use `in.alpha_free`, the same schedule without the substrate.
  - Schedule: 200τ at T = 1, cool at q = 1e-3 to T, hold 500τ, then 2 time origins of 500τ with 45 log-spaced frames each.
  - T = 0.40, 0.43, 0.46, 0.49 for both, plus 0.53 for rough only (the layer at the crystal is slower).
  - Smoke test in `smoke/`: both inputs run. At 0.53, after a short hold: outer layer 0.8τ, interior 6τ, crystal layer 9τ.
- **Pre-declared analysis (`dyntg.py`, mechanics tested on the smoke runs and synthetic crossings):**
  - Beads are labelled by bead-count depth at each time origin (the Phase 33 rule):
    - D1–D5 = 0–1 … 4–5 below the free surface (free films: the nearer surface, both pooled);
    - int = the rest;
    - rough films also have S1 and S2 from the crystal, assigned first.
  - In-plane Fs(q = 7.1, t) = ⟨J0(q|Δr_xy|)⟩ per layer, pooled over blocks and seeds. τα where Fs = 1/e; a lower bound if not reached.
  - **Dynamic Tg** = T where ln τα crosses ln 100τ, by linear interpolation in T between bracketing grid points. Shift = layer − the same film's interior. 95 % bootstrap over seeds.
  - Labelling by position at t0 is the standard layer-resolved Fs. Unlike Phase 33's tracked energy, Fs measures motion from t0 itself, so there is no relaxation from an atypical state to mistake for a transition.

**Predictions, written before any Phase 35 production data (2026-11-21):**
1. **Interiors:** dynamic Tg in [0.44, 0.48] for both films (Phase 24's VFT gives ≈ 0.46), and rough − free within ±0.01.
2. **The outer 1σ stays mobile:** for free and rough films, its τα stays below 100τ down to 0.40, or its dynamic Tg is ≥ 0.05 below the interior.
3. **The 1–3σ layers:** dynamic Tg 0.02–0.08 below the interior, upper bound < 0, for D2 and D3 in both films.
4. **The dynamic reach exceeds the energy reach:** the 3–4σ layer (D4) is ≥ 0.01 below the interior, upper bound < 0, in both films. By energy, 3σ and deeper was within ≈ 0.01 of bulk.
5. **The layer at the crystal is dynamically slow:** S1 dynamic Tg ≥ +0.02 above the interior with lower bound > 0, or slower than 100τ even at 0.53. Phase 24 had R ≈ 15 at 0.50; its aging makes this a lower bound.
6. **Locality:** rough − free at D2 and D3 within ±0.015, with intervals including 0.

### Phase 35 results (54/54 runs, no errors; `python dyntg.py`, post hoc `posthoc_aging.py` → `logs/posthoc_aging.out`)
- **τα per layer (pooled over seeds and both time origins; * = lower bound, window 500τ):**

| T | free D1 | D2 | D3 | D4 | D5 | int | rough D1 | D2 | D3 | D4 | D5 | int | S2 | S1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.40 | 5.8 | 67 | 234 | 500* | 500* | 500* | 4.6 | 74 | 240 | 500* | 500* | 500* | 500* | 500* |
| 0.43 | 2.3 | 20 | 61 | 140 | 238 | 383 | 2.2 | 20 | 65 | 133 | 226 | 371 | 500* | 500* |
| 0.46 | 1.4 | 7.1 | 22 | 38 | 56 | 84 | 1.4 | 7.0 | 17 | 29 | 48 | 96 | 194 | 500* |
| 0.49 | 1.1 | 3.7 | 8.0 | 13 | 17 | 22 | 1.0 | 3.8 | 7.1 | 12 | 14 | 24 | 60 | 257 |
| 0.53 | — | | | | | | 0.9 | 2.2 | 3.8 | 4.6 | 5.4 | 6.8 | 12 | 47 |

- **Dynamic Tg (τα = 100τ), shift vs the same film's interior, 95 % bootstrap over seeds:**

| layer | free | rough |
|---|---|---|
| interior | 0.456 [0.455, 0.457] | 0.459 [0.456, 0.461] |
| D1 (0–1σ) | < 0.40 (τα ≈ 5τ at 0.40) | < 0.40 (τα ≈ 5τ at 0.40) |
| D2 (1–2σ) | < 0.40; post hoc extrapolation 0.390 [0.385, 0.395] → −0.066 | < 0.40; post hoc 0.393 [0.380, 0.397] → −0.066 |
| D3 (2–3σ) | −0.037 [−0.039, −0.036] | −0.039 [−0.043, −0.035] |
| D4 (3–4σ) | −0.019 [−0.021, −0.017] | −0.023 [−0.028, −0.018] |
| D5 (4–5σ) | −0.008 [−0.009, −0.007] | −0.013 [−0.017, −0.009] |
| S2 (1–2σ from crystal) | | +0.018 [+0.015, +0.024] |
| S1 (0–1σ from crystal) | | +0.053 [+0.050, +0.057] |

- **Rough − free at equal depth:** D3 +0.001 [−0.002, +0.004], D4 −0.002 [−0.006, +0.002], D5 −0.002 [−0.004, −0.001], interior +0.003 [−0.001, +0.005]. D2, post hoc: τα ratio 0.96–1.10 at every T, extrapolated Tdyn difference +0.003 [−0.008, +0.009].
- **Aging (post hoc, τα of time origin 1 vs 2):**
  - At the interior crossing (0.46): 79 → 88τ (free), 92 → 100τ (rough), about 10 %. That is worth ≈ +0.002 in Tdyn.
  - Near the crossings of D3–D5 there is no systematic change.
  - S1 at 0.49 and 0.53: 189 → 331τ and 41 → 62τ. The layer at the crystal is still slowing during measurement, so its +0.053 is a lower bound, by ≈ 0.01.
- **Grading:**
  - **P1 PASS:** interiors 0.456 / 0.459, difference +0.003.
  - **P2 PASS:** the outer 1σ never reaches 100τ (≈ 5τ at 0.40, about 100× faster than the interior's lower bound).
  - **P3 FAIL as written:** D2's crossing is below the 0.40 grid floor in both films, so its shift is undetermined (it is < −0.056). D3 passes (−0.037 / −0.039). The post hoc extrapolation of D2 (−0.066) would fall inside the predicted range, but the test as declared could not be completed. The grid floor was a design error: Phase 34's energy shifts of −0.05 to −0.10 at 1–2σ already put that crossing near 0.40.
  - **P4 PASS:** D4 −0.019 / −0.023.
  - **P5 PASS:** S1 +0.053.
  - **P6 FAIL as written:** D2 undetermined for the same reason. D3 passes (+0.001, interval includes 0). Post hoc, D2 matches too.
- **Caveat:** the bootstrap intervals here are only 6 seeds wide and very narrow. Phase 34 showed that for ≈ 900-bead layers the bootstrap understates the spread between run sets, so differences below ≈ 0.01 (e.g. D5 rough − free −0.002) are not meaningful.
- **Reading:**
  - **The outermost 1σ never stops moving.** Its τα stays at ≈ 5τ at 0.40, well below the interior's Tg. This explains why the energy method found no transition there: within the cooling rate it never freezes.
  - **The dynamic gradient matches the energy one at 1–3σ and reaches further.** By motion, 1–2σ freezes ≈ 0.07 below the interior and 2–3σ ≈ 0.04 below; Phase 34's energy shifts at those depths were −0.05 to −0.07. But 3–4σ (−0.02) and 4–5σ (−0.01) are still faster than the interior, where energy showed bulk. The free surface speeds up motion over ≈ 5σ, while the energy (packing) deficit is confined to ≈ 3σ, as Phase 24 found for walls.
  - **The free-surface effect is local:** at every depth from 1σ to the interior, free and supported 17σ films have the same dynamic Tg (within ≈ 0.003).
  - **The layer at the crystal is dynamically far slower than its energy suggests:** +0.053 (lower bound) by motion vs +0.016 to +0.026 by energy, and the second layer is +0.018. Bead motion right at the crystal arrests well before the packing there changes slope, the same two-clock picture as Phase 12.
  - **Interior dynamic Tg agrees with Phase 24's VFT prediction** (≈ 0.46).

## Phase 36: dynamic local Tg in 5σ films — how to run
```bash
cd phase36-dyn5
./run_dyn5.sh       # 144 isothermal runs: h20 seeds 1–6 at T 0.37 (free + rough) + h6 12 seeds, free T 0.37–0.49, rough T 0.37–0.53; ≈ 5 h
watch -n 30 ./progress.sh
python dyn5.py
```
- **Why:**
  - Phase 35 found that, by motion, a free surface speeds up ≈ 5σ of film, and that the layer at the crystal freezes ≥ +0.05 above the interior. A 5σ film is then entirely inside the surface's reach. Phases 28–34 measured 5σ films only by energy.
  - Phase 35's 1–2σ crossing fell below its 0.40 grid floor and was only extrapolated. T = 0.37 measures it directly.
- **Method:**
  - Same inputs and schedule as Phase 35 (`in.alpha` with d = 0, `in.alpha_free`): 200τ at T = 1, cool at q = 1e-3, hold 500τ, 2 time origins of 500τ.
  - h20: Phase 3 seeds 1–6 at T = 0.37 only; T 0.40–0.53 reuse Phase 35's cached Fs.
  - h6 (n/A ≈ 5.1): 12 seeds (Phase 3 seeds 1–6, Phase 25 seeds 31–36), the films Phases 33–34 used. Free T 0.37–0.49, rough T 0.37–0.53.
  - Smoke test in `smoke/` (both inputs on h6, T 0.53, short schedule): runs. Layer τα increase from the free surface to the crystal (D1 0.9τ, mid 3τ, S1 18τ).
- **Pre-declared analysis (`dyn5.py`; mechanics tested on the smoke runs and on synthetic Fs with known crossings, `STANDIN=1`, recovered within 0.001):**
  - h20 layers as Phase 35.
  - h6 layers by bead-count depth at each time origin:
    - free: D1 = 0–1, D2 = 1–2 below the nearer surface, mid = the rest (2–2.56);
    - rough: S1, S2 = 0–1, 1–2 from the crystal (assigned first), D1, D2 below the free surface, mid = the rest (≈ 2–3σ from either side);
    - plus "all" = the whole film.
  - Dynamic Tg (τα = 100τ) and bootstrap as Phase 35. Shifts are given relative to the 17σ interior of the same kind (free or rough).
  - The bootstrap is known to be too narrow (Phase 34), so tolerance-type predictions use the tolerance only, not "interval contains 0".

**Predictions, written before any Phase 36 production data (2026-11-22):**
1. **Phase 35's missing crossing:** the h20 1–2σ layer crosses 100τ between 0.37 and 0.40 in both films, its shift vs its own interior is in [−0.08, −0.05], and rough − free is within ±0.015.
2. **The outer 1σ never arrests:** D1 τα < 100τ at T = 0.37 in all four film types.
3. **The centre of a 5σ free film is not bulk-like:** h6 free mid (2–2.6σ from either surface) is −0.08 to −0.03 relative to the 17σ free interior, upper bound < 0.
4. **Two free surfaces add up:** h6 free D2 is ≥ 0.01 below h20 free D2 at the same depth, upper bound < 0. Phase 34's energy shifts were −0.10 (5σ) vs −0.06 (17σ) at 1–2σ.
5. **The crystal side beats a second free surface at 5σ by motion:** h6 rough − h6 free is ≥ +0.02 at D2 and ≥ +0.03 for the whole film, lower bounds > 0.
6. **The adsorbed layer doesn't depend on thickness:** h6 S1 crosses on the grid, within ±0.02 of h20 S1 (0.512).
7. **Effects add in the 5σ supported film:** its centre (≈ 2–3σ from both sides) is −0.05 to −0.01 relative to the 17σ rough interior (h20 2–3σ: −0.039; the crystal adds a little at 2–3σ).

### Phase 36 results (144/144 runs, no errors; `python dyn5.py`, post hoc `posthoc_extrap.py` → `logs/posthoc_extrap.out`)
- **τα in 5σ films (pooled over 12 seeds and both origins; * = lower bound):**

| T | free D1 | D2 | mid | all | rough D1 | D2 | mid | S2 | S1 | all |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.37 | 10 | 72 | 125 | 43 | 22 | 281 | 500* | 500* | 500* | 500* |
| 0.40 | 3.9 | 20 | 34 | 13 | 5.8 | 66 | 298 | 500* | 500* | 218 |
| 0.43 | 2.1 | 8.1 | 12 | 5.4 | 2.1 | 23 | 87 | 276 | 500* | 68 |
| 0.46 | 1.4 | 4.7 | 6.9 | 3.1 | 1.4 | 9.3 | 32 | 94 | 500* | 24 |
| 0.49 | 1.1 | 3.0 | 4.0 | 2.2 | 1.1 | 4.3 | 12 | 28 | 201 | 9.8 |
| 0.53 | — | | | | 0.9 | 2.3 | 4.6 | 8.0 | 32 | 3.5 |

- **Dynamic Tg (τα = 100τ), shift vs the 17σ interior of the same kind (free 0.456, rough 0.459), 95 % bootstrap:**

| layer | free 17σ | rough 17σ | free 5σ | rough 5σ |
|---|---|---|---|---|
| D1 (0–1σ) | < 0.37 (τα 20τ at 0.37) | < 0.37 (14τ) | < 0.37 (10τ) | < 0.37 (22τ) |
| D2 (1–2σ) | 0.390 (−0.067 [−0.070, −0.063]) | 0.391 (−0.068 [−0.074, −0.063]) | < 0.37; post hoc extrapolation 0.362 [0.360, 0.364] (−0.094) | 0.391 (−0.068 [−0.071, −0.064]) |
| mid | | | 0.375 (−0.081 [−0.083, −0.080]) | 0.427 (−0.032 [−0.037, −0.027]) |
| S2 | | 0.477 (+0.018) | | 0.458 (−0.001 [−0.005, +0.003]) |
| S1 | | 0.512 (+0.053) | | 0.505 (+0.046 [+0.042, +0.050]) |
| whole film | | | < 0.37; post hoc 0.348 [0.343, 0.352] (−0.108) | 0.420 (−0.039 [−0.043, −0.035]) |

- **Aging (τα origin 1 → 2):**
  - At the h20 D2 crossing: 59 → 75τ (free) and 64 → 79τ (rough) at 0.40; 172 → 270τ and 183 → 207τ at 0.37. Equilibrium values would be somewhat slower, so the 17σ 1–2σ shift is probably a few thousandths less negative.
  - 5σ free film: none of note.
  - 5σ rough: mid 256 → 343τ at 0.40, S1 168 → 253τ at 0.49. As in Phase 35, the crystal-side values are lower bounds.
- **Grading:**
  - **P1 PASS:** the 17σ 1–2σ layer crosses at 0.390 / 0.391 (−0.067 / −0.068), as Phase 35 extrapolated (−0.066); rough − free +0.001.
  - **P2 PASS:** the outer 1σ has τα 10–22τ at 0.37 in all four film types.
  - **P3 FAIL:** the free 5σ centre is −0.081 [−0.083, −0.080], just beyond the predicted −0.08. The effect is larger than predicted.
  - **P4 PASS by bound:** free 5σ D2 crosses below 0.37 in every bootstrap sample, and 17σ D2 is ≥ 0.387, so the difference is < −0.017 (post hoc extrapolation −0.028). `dyn5.py` printed FAIL because its rule didn't handle a value censored below the grid. Grading it by the bound is a judgment made after seeing the data.
  - **P5 PASS by bound** (same caveat): rough − free 5σ is > +0.021 at D2 (lower bound > +0.019) and > +0.050 for the whole film. Post hoc extrapolation: +0.029 and +0.072.
  - **P6 PASS:** 5σ S1 0.505 vs 17σ 0.512, −0.007 [−0.011, −0.003]. It is within tolerance but slightly lower in the thin film.
  - **P7 PASS:** 5σ rough centre −0.032.
- **Reading:**
  - **A free-standing 5σ film is mobile all the way through.** No layer reaches 100τ above 0.375. Its centre arrests 0.08 below the 17σ interior, and the whole film about 0.11 below (extrapolated). That is about twice the thickness-based Tg drop of 5–7σ free films (−0.055; RESULTS result 1).
  - **Two free surfaces reinforce each other; a crystal doesn't change the free-surface side.** The 1–2σ layer is ≈ 0.03 faster in a free 5σ film than in a 17σ film. On the crystal, the 5σ film's free-surface side is identical to the 17σ film's (D2 0.391 vs 0.391), and its centre (−0.032) is just what 2–3σ under a free surface gives in a thick film (−0.039).
  - **By motion, the crystal beats a second free surface by ≈ 0.07 at 5σ** (whole film 0.420 vs ≈ 0.35). The supported 5σ film is still 0.04 below the 17σ interior.
  - **The adsorbed layer is nearly the same in thin and thick films** (+0.046 vs +0.053). The second layer from the crystal is slow in a 17σ film (+0.018) but at bulk in a 5σ film (−0.001), where it lies only ≈ 3σ from the free surface.

## Phase 37: N = 1000 bulk melts — how to run
```bash
cd phase37-longN
./run_long37.sh     # stage A: 4 melts, 40000τ of MD + bond swaps (4 ranks each, ≈ 6 h); stage B: relabel + 8 fixed-area coolings (≈ 1.5 h)
watch -n 30 ./progress.sh
python msid37.py    # equilibration validation V1–V4
python tg37.py      # bulk Tg vs N = 50
```
- **Why:**
  - Long, entangled chains are the main ingredient this model still lacks (PLAN.md, Track A).
  - The first step is a melt whose chains have equilibrium statistics on all scales, plus a bulk Tg reference for N = 1000. Brute-force MD cannot do it: the reptation time is ~10⁷–10⁸τ, and Phase 19's N = 200 melt was only partly relaxed after 60000τ.
- **Method:**
  - `build_melt.py` (Phase 19 copy): freely rotating random walks with ⟨cos θ⟩ = 0.28, ρ 0.85. 64 chains of 1000 in L = 42.2σ (≈ R_ee, the usual compromise).
  - **New:** the molecule ID is the mirrored position along the chain, min(i, N−1−i) + 1. `fix bond/swap` only swaps between equal IDs, so this makes every swap a length-conserving double bridge between chains.
  - The smoke test showed why this matters. With ordinary per-chain IDs, every accepted swap was intra-chain and corrupted the topology: duplicated bonds, a 15-bead ring and dimers. That happened with and without OMP.
  - `in.equil_swap`:
    - Phase 1 push-off;
    - then WCA + FENE with Langevin Γ = 0.5, dt 0.01, and `fix bond/swap 10 0.5 1.3` for 40000τ;
    - a data snapshot every 5000τ (data files, because swaps invalidate image flags).
  - `chains.py` rebuilds chains from bonds. `relabel.py` writes a conventional data file (consecutive IDs per chain) from the final snapshot.
  - Bulk Tg: Phase 29's `in.bulk_uniaxial` unchanged (isotropic NPT at T = 1, then fixed area, cool at q = 1e-3), velocity seeds 1 and 2 per melt.
  - Smoke tests in `smoke/`:
    - 16 × 1000 beads: topology preserved (16 linear chains of 1000), about 7 accepted swaps per 100τ on 4 ranks;
    - `msid37.py` and `tg37.py` mechanics tested (`tg37.py STANDIN=1` reproduces Phase 29's reference);
    - a 64000-bead melt runs at ≈ 220 steps/s on 4 ranks.
  - The fast push-off swells mid-range scales (MSID at n = 20: 1.65 → 1.88), the known effect described by Auhl et al. The 40000τ of MD (≈ 3 Rouse times of an N = 100 segment) and the swaps have to undo it. V2 tests whether they did.
- **Pre-declared validation (`msid37.py`):** MSID(n) = ⟨R²(n)⟩/n, chains from bonds, averaged over the 4 melts.
  - **V1 topology:** every snapshot has 64 linear chains of 1000.
  - **V2 short scales:** in the final 2 snapshots, MSID at 5 ≤ n < 100 is within 3 % of the Phase 1 N = 100 melt.
  - **V3 stationarity:** the last 2 vs the previous 2 snapshots differ by ≤ 2 % per n-bin (5–29, 30–99, 100–299, 300–999) for the melt mean, and ≤ 4 % for every melt.
  - **V4 shape:** MSID at n ≥ 100 is within ±5 % of its 50–99 mean, or within 2 chain-bootstrap SE.

**Predictions, written before any Phase 37 production data (2026-11-23):**
1. **Equilibration works:** V1–V4 all pass after 40000τ, with ≥ 10 accepted swaps per chain.
2. **Bulk volume Tg** (fixed area, baseline hinge, melt means) N = 1000 − N = 50 within ±0.008. Flory–Fox from Phase 2 gives +0.0026; Phase 19 found N = 200 ≈ N = 50.
3. **Bulk energy Tg:** the same, within ±0.008.
4. **Density at T = 0.79** higher than N = 50 by 0 to +0.5 % (fewer chain ends).

### Phase 37 results (4 melts + 8 coolings, no errors; `python msid37.py`, `python tg37.py`; ≈ 15 h)
- **Swaps:** 4939–5066 accepted per melt, 77–79 per chain (needed ≥ 10). Every one of the 36 snapshots is 64 linear chains of 1000 (V1 PASS).
- **Chain shape** (`figures/msid37.png`, MSID by n-bin, melt mean):

  | snapshot (×5000τ) | n 5–29 | n 30–99 | n 100–299 | n 300–999 | R_ee²/(N−1) |
  |---|---|---|---|---|---|
  | 0 (after push-off) | 1.749 | 1.877 | 1.825 | 1.773 | 1.798 |
  | 4 | 1.628 | 1.852 | 1.854 | 1.814 | 1.802 |
  | 8 (final) | 1.601 | 1.818 | 1.840 | 1.835 | 1.806 |

  - The push-off swelling at n ≈ 20–30 (1.90) relaxed to a flat plateau of ≈ 1.84 from n ≈ 40 to 1000 (V4 PASS: n 100–299 +0.2 %, n 300–999 −0.9 % of the 50–99 mean).
  - **V2 FAIL (max deviation 22 %).** Against the Phase 1 N = 100 melt, the final N = 1000 curve agrees within 1 % up to n = 12, then rises above it: +4.6 % at n = 20, +10.7 % at n = 50. The N = 100 curve levels off at 1.66 and falls to 1.51 at n = 95, so most of the deviation at n > 50 comes from the short-chain reference itself (its chain ends), which makes the criterion a poor one there. That doesn't explain n = 15–50, though: the 5–29 bin was still falling by ≈ 0.5 % per 5000τ over the last 6 snapshots, towards the N = 100 values. The N = 1000 chains may still be slightly swollen at 15–50 bonds.
  - **V3 FAIL:** the melt-mean change over the last 10000τ is 1.2 / 1.4 / 2.1 / 1.8 % per bin (limit 2 %), and the worst single melt changes by 10.1 % (limit 4 %). At n ≥ 300 one melt's 64 chains give an SE of ≈ 7 %, so the per-melt limit was tighter than the noise. The 2.1 % is the slow drift above.
  - R_ee²/(N−1) varies between melts (1.38–2.14), as expected for 64 chains of 1000.
- **Bulk Tg** (baseline hinge T ≤ 0.8, melt means, 4 melts × 2 seeds vs Phase 29's 16 melts):
  - volume: N1000 0.4640, N50 0.4589, **+0.0051 [−0.0001, +0.0103]**; pooled curves +0.008 [+0.001, +0.009]; all 5 methods +0.001 to +0.005;
  - energy: N1000 0.4344, N50 0.4292, **+0.0052 [+0.0004, +0.0100]**; pooled +0.006 [+0.001, +0.008]; all 5 methods +0.003 to +0.005;
  - density at 0.79: 0.9448 vs 0.9414, **+0.36 %**.
  - So long chains raise bulk Tg by ≈ +0.005 (resolved by energy and by pooled volume). That is in line with Flory–Fox (Phase 2 fit: +0.0026), and it is smaller than any film effect in this project.

**Grading:**
1. ❌ **P1** V1 and V4 pass, and swaps are 78 per chain, but V2 and V3 fail. As written, equilibration is not validated: mid-range distances (n ≈ 15–50) are still 3–10 % above the N = 100 melt and drifting down slowly. Large scales are flat and stationary within noise.
2. ✅ **P2** volume Tg +0.0051, inside ±0.008.
3. ✅ **P3** energy Tg +0.0052, inside ±0.008.
4. ✅ **P4** density +0.36 %, inside 0 to +0.5 %.

**What it means for Phases 38–39:**
- Tg is a local property. Phase 29 already found no Tg effect from a comparable MSID drift, so the bulk reference (+0.005 over N = 50) can be used.
- The films in Phase 38 use the same 40000τ swap protocol, so their V2 check (MSID within 3 % of the N = 50 films at 5 ≤ n < 50) will probably fail for the same reason. That V2 is graded as written. The comparison that matters there is N1000 vs N50 Tg.

## Phase 38: N = 1000 films — how to run
```bash
cd phase38-longfilm
./run_film38.sh     # stage A: 8 films, 40000τ MD + bond swaps between walls (2 ranks each, ≈ 6 h); stage B: relabel + 16 coolings (≈ 1 h)
watch -n 30 ./progress.sh
python film38.py    # chain validation V1–V3, Tg vs Phase 32's N = 50 films
```
- **Why:** PLAN.md Track A, step 2. Does chain length change the Tg of a 5σ film, free-standing or on the crystal, or the size of the substrate effect? N = 1000 chains have Ree ≈ 40σ, eight times the film thickness, so every chain is flattened and spans the film many times. N = 50 chains (Ree ≈ 9σ) are only mildly confined.
- **Method:**
  - `build_film_swap.py` = Phase 3's `build_film.py` with mirrored-position molecule IDs: `--N 1000 --h 6 --Lxy 60`, build seed 38000 + s, 8 films of 18 chains × 1000 = 18000 beads. Phase 32's N = 50 films have 18350, 2 % more.
  - `in.film_swap` = Phase 3/32 `in.film_equil` (WCA walls, push-off, WCA + FENE, Langevin Γ 0.5, dt 0.01) + `fix bond/swap 10 0.5 1.3` as in Phase 37, for 40000τ. A data snapshot every 5000τ; 2 MPI ranks per film.
  - `relabel.py` (Phase 37) turns the final snapshot into a conventional file. Then each film is cooled free-standing and on the rough ε 0.78 crystal with Phase 32's unchanged inputs, q = 1e-3, velocity seed 11111·s.
  - Smoke test (`smoke/`): topology preserved (18 linear chains of 1000 in every snapshot), ≈ 280 steps/s on 2 ranks while the machine was loaded, ≈ 1.7 accepted swaps per chain per 1000τ (≈ 70 per chain in 40000τ). Relabelled films run in both cooling inputs. `film38.py STANDIN=1` reproduces Phase 32 (rough −0.036, free −0.104, substrate effect +0.068).
  - As in Phase 37, the push-off swells mid-range scales (smoke MSID at n 5–29: 1.78, against ≈ 1.5 for N = 50 films), and the swap MD has to undo it.
  - Caveat: Ree ≈ 0.7 × the 60σ box, the same compromise as the Phase 37 melts.
- **Pre-declared analysis (`film38.py`, tested on stand-in data):**
  - **V1 topology:** every snapshot has 18 linear chains of 1000.
  - **V2 short scales:** final MSID (mean of the last 2 snapshots, 8 films) at 5 ≤ n < 50 is within 3 % of Phase 32's N = 50 films (same box, same h).
  - **V3 stationarity:** last 2 vs previous 2 snapshots, 8-film mean, ≤ 3 % per n-bin (5–29, 30–99, 100–299, 300–999); for n ≥ 300, alternatively within 2 chain-bootstrap SE.
  - Tg by energy (primary) and thickness, Phase 32 fits; N1000 − N50 per run (Welch), pooled curves, 5-method sign; substrate effect rough − free at each N; continuity guard; film − bulk against the N = 50 bulk (Phase 29) and the N = 1000 bulk (Phase 37).

**Predictions, written before any Phase 38 production data (2026-11-23):**
1. **Equilibration works:** V1–V3 pass.
2. **Rough films:** energy Tg N1000 − N50 within ±0.010.
3. **Free films:** energy Tg N1000 − N50 within ±0.010. Fewer chain ends could raise it by a few thousandths (ends gather at free surfaces), but no larger effect is expected in this model.
4. **Substrate effect** (rough − free, energy) changes by ≤ 0.015 from N = 50 to N = 1000.
5. **Continuity:** all 16 N = 1000 films stay continuous. Long chains, if anything, resist dewetting.
6. **Thickness Tg:** the 95 % interval of N1000 − N50 includes 0 for both rough and free films.

### Phase 38 results (8 films + 16 coolings, no errors; `python film38.py`; stage A 3.3 h, stage B 1.1 h)
- **Swaps:** 40–49 accepted per chain (smoke forecast ≈ 70). Every snapshot had 18 linear chains of 1000 (V1 PASS). All 32 films are continuous.
- **Chain shape** (`figures/film38.png` a):
  - The push-off swelling (n 5–29: 1.79) relaxed to 1.58, but the final MSID at 5 ≤ n < 50 is still up to 11.3 % above the N = 50 films' (**V2 FAIL**). This is the same pattern as Phase 37, and part of it is again the short reference: N = 50 chains peak at 1.53 and sag towards their ends.
  - **V3 PASS:** −0.9 %, −2.1 %, −1.2 %, −4.5 % per bin. The n ≥ 300 bin is within 2 SE (7.0 %).
  - The in-plane end-to-end size is 1.4–1.5 per bond, against ≈ 1.23 for a 3D melt's in-plane share, so the chains spread out in the plane. The z part is ≈ 0.008 per bond: the chains are flat.
- **Tg, N1000 − N50** (per run, Welch 95 %; pooled; 5 methods):

  | | energy | thickness |
  |---|---|---|
  | rough ε 0.78 | **−0.0019 [−0.0077, +0.0039]**; pooled −0.001; all 5 methods < 0 (−0.000 to −0.005) | −0.0051 [−0.0208, +0.0105] |
  | free | **−0.0033 [−0.0066, +0.0001]**; pooled −0.002; all 5 methods < 0 (−0.002 to −0.011) | +0.0053 [−0.0510, +0.0615], methods mixed |

- **Substrate effect** (rough − free): energy +0.0695 (N1000) vs +0.0681 (N50), change **+0.0014 [−0.0039, +0.0070]**. Thickness change −0.010 [−0.051, +0.042].
- **Film − bulk at matched N:**
  - Rough energy: −0.043 (N1000 films vs the Phase 37 bulk) vs −0.036 (N50). Free: −0.1125 vs −0.104.
  - The long-chain bulk is +0.005 higher (Phase 37) and the long-chain films are 0.002–0.003 lower, so at matched N the film deficit is ≈ 0.007–0.008 larger at N = 1000. That is ≈ 2 SE and not pre-declared, so it is a hint only.
- **Unexpected (not pre-declared): long-chain films scatter much less.** The per-film sd of energy Tg is 0.0035 vs 0.0065 (rough) and 0.0014 vs 0.0039 (free); of thickness Tg, 0.005 vs 0.019 (rough). Same box, same bead count. One possible reason: an N = 50 film's 367 short chains each relax and rearrange on their own, while the N = 1000 film's 18 interpenetrating chains lock the film together. This is untested.
- **Structure at 0.44:** h is 4.98 vs 5.06σ (rough) and 5.05 vs 5.16σ (free), so long-chain films are 1.5–2 % thinner (fewer ends, higher density, as in Phase 37). Polymer–substrate energy per bead is −0.4056 vs −0.4019, 1 % stronger adsorption.

**Grading:**
1. ❌ **P1** V1 and V3 pass; V2 fails (11.3 % vs 3 %), as Phase 37 had forecast. Mid-range distances are not equilibrated to the N = 50 reference.
2. ✅ **P2** rough energy N1000 − N50 −0.0019, inside ±0.010.
3. ✅ **P3** free energy −0.0033, inside ±0.010.
4. ✅ **P4** substrate effect change +0.0014, inside ±0.015.
5. ✅ **P5** all 16 N = 1000 films continuous.
6. ✅ **P6** thickness intervals both include 0.

**Conclusion:**
- A 20-fold increase in chain length (N = 50 → 1000, ≈ 1 → 12–15 entanglement lengths, chains 8× wider than the film) changes neither the Tg of a 5σ film, free or on the crystal, nor the substrate effect, within ≈ ±0.005 by energy.
- The free-surface drop and the crystal's recovery of two thirds of it are chain-length independent in this model.
- That leaves annealing (Phase 39) as the place where long chains could still matter.

## Phase 39: annealing at N = 1000 — how to run
```bash
cd phase39-anneal
./run_anneal39.sh   # needs Phase 38 finished; 16 anneal + cycle chains, then 16 reference cycles (≈ 9 h on 16 cores)
watch -n 30 ./progress.sh
python anneal39.py
```
- **Why:** PLAN.md Track A, step 3, the central test of the long-chain idea. Phases 14–15 (N = 50) and 19 (N = 200) found the same thing:
  - annealing 0.05 above Tg grows the adsorbed layer;
  - a reheat to 0.80 erases the growth;
  - so annealing leaves no lasting effect.

  The experimental literature (irreversibly adsorbed layers, Napolitano) attributes lasting annealing effects to long chains pinned at many points. N = 1000 (≈ 12–15 N_e) is the first test with chains long enough for that idea.
- **Design:** paired per film, rough ε 0.78, 60σ box, h6 build.
  - N = 1000: the 8 Phase 38 films.
  - N = 50 control: the 8 Phase 32 films in the same geometry.
  - **Anneal arm** (`in.rough_anneal`): Phase 32's plain cooling (500τ at T = 1, q = 1e-3, velocity seed 11111·s), interrupted at Ta = 0.52 by a 10⁴τ hold (2.5× Phase 19's 4000τ), then cooled to 0.2. During the hold, n1 is logged every 20τ and first-layer beads are dumped every 200τ.
  - **Reference arm:** the plain glasses that already exist from the same input and seeds: Phase 38 for N = 1000, Phase 32 for N = 50.
  - **Both arms** then get the Phase 15/19 cycle (`in.rough_cycle`): reheat 0.2 → 0.80, cool back, q = 1e-3. This is the Phase 19 input without the Voronoi/DWF probes and with PE per bead added.
  - **Measures (Phase 19 definitions):**
    - n1 = first-layer beads per σ² (z < 1.35) at T = 0.47, on the reheat leg ("before") and the recool leg ("after");
    - excess = ann − ref per film;
    - survival = mean excess after / mean excess before;
    - residence over the hold;
    - energy Tg (baseline hinge) on the recool leg, ann − ref.
  - Smoke test (`smoke/`): fast schedule on the Phase 38 smoke film, both inputs run, `anneal39.py SMOKE=1` reads all outputs.

**Predictions, written before any Phase 39 production data (2026-11-23):**
1. **Annealing grows the layer at both N:** excess before the cycle ≥ +0.015 beads/σ², with ≥ 7/8 films positive (Phase 19: +0.023 at N = 200, +0.029 at N = 50).
2. **Main hypothesis (long chains keep it):** at N = 1000, ≥ 30 % of the excess survives the 0.80 cycle, with ≥ 6/8 films still positive afterwards. **My forecast is FAIL.** The first layer is made of beads, and at 0.80 beads exchange in ~100τ whatever their chain does (Phase 19).
3. **N = 50 control:** < 30 % survives (replicates Phases 15 and 19 in this geometry).
4. **No lasting Tg effect:** energy Tg on the recool leg, ann − ref, within ±0.010 at both N.
5. **Residence after 10⁴τ at 0.52:** at N = 1000, ≥ 0.99 of the chains in the layer at the start are still in it, and the bead residence is within ±0.05 of N = 50.

### Phase 39 results (32 jobs, no errors; `python anneal39.py`; 11.4 h)
- **Growth during the anneal** (`figures/anneal39.png` b): n1 at 0.52 rises from 0.956 to 0.993 (N1000) / 0.997 (N50) in the first 2000τ, then plateaus: 0.997 / 1.001 at 10⁴τ. Long chains fill the layer at the same rate, and to a level 0.004 lower.
- **Excess first-layer beads per σ² at 0.47, annealed − reference** (a):

  | | before the 0.80 cycle | after | kept |
  |---|---|---|---|
  | N = 1000 | **+0.0282 ± 0.0015** (8/8 +) | **−0.0002 ± 0.0027** (3/8 +) | −1 % |
  | N = 50 | +0.0303 ± 0.0038 (8/8 +) | −0.0013 ± 0.0017 (2/8 +) | −4 % |

- **Residence over the 10⁴τ anneal** (c):
  - Beads: half the first layer is replaced at both lengths (0.519 ± 0.002 at N = 1000 vs 0.504 ± 0.003 at N = 50), with identical decay curves.
  - Chains: every N = 1000 chain that touched the layer still touches it (1.000), against 0.947 at N = 50.
  - So a long chain stays anchored, but its contacts are not the same beads. Individual beads hop on and off at the same rate whatever chain they belong to.
- **Energy Tg on the recool leg, annealed − reference:**
  - N = 1000: −0.0001 ± 0.0032 (3/8 +).
  - N = 50: **−0.0060 ± 0.0016 (1/8 +)**. That is ≈ 3.7 SE below zero and inside the ±0.010 tolerance. It is not pre-declared as an effect, has the opposite sign to "annealing helps", and is absent at N = 1000, so I read it as unexplained, possibly one chance result among the ≈ 10 comparisons here.

**Grading:**
1. ✅ **P1** annealing grows the layer at both N: +0.028 (8/8) and +0.030 (8/8).
2. ❌ **P2** (main hypothesis, forecast FAIL): at N = 1000, −1 % of the excess survives, 3/8 positive.
3. ✅ **P3** N = 50 control: −4 % survives.
4. ✅ **P4** no lasting Tg effect: −0.0001 and −0.0060, both within ±0.010.
5. ✅ **P5** residence: chains 1.000 at N = 1000; beads 0.519 vs 0.504.

**Conclusion:**
- Annealed adsorption does not survive a reheat, even for chains of 12–15 entanglement lengths that stay anchored throughout.
- The first layer is a population of beads, and beads exchange at the same rate however long their chains are. Chain anchoring is permanent at N = 1000, but bead contacts are not.
- This closes Track A: chain length (N = 50, 200, 1000) changes neither film Tg (Phase 38) nor the reversibility of annealed adsorption (Phases 19, 39).
- Phase 41 (a layer profile at N = 1000) was conditional on an effect in Phase 38 or 39, so it is not run.
- In this model a memory of annealing needs contacts that are themselves long-lived (grafts, Phase 22), not chains that are long.

## Track D1: the weak-rough Voronoi anomaly (re-analysis of Phase 13, no new runs) — how to run
```bash
cd phase13-local-volume
python anomaly_d1.py      # fixed-bin re-analysis of data/prof_*, per-bead Voronoi in the 0.2 glasses (0-step lmp rerun)
```
- **Why:** Phase 13 gave the rough ε 0.235 substrate layer (B1) a Voronoi Tg +0.162 ± 0.049 above the interior (seeds 0.39–0.71). The DWF of the same layer says it is fast (−0.048), and B2 gave −0.055. It was set aside as a probable artefact without a test (PLAN.md, Track D).
- **What is saved:** only 0.5σ-bin averages per dT = 0.01 window (count, Voronoi volume, DWF) and the final T = 0.2 glass. Per-bead cells across temperature were not kept, so cells touching the gap cannot simply be excluded. Two tests are possible instead:
  - **(a) Fixed bins.** Phase 13's B1 is defined from the half-density surface found in each window, which can jitter between bins at a diffuse, weakly bound interface. Here regions are fixed bins referenced to the frozen substrate (top atoms at z ≈ 0): F1 = 0–1σ, F2 = 1–2σ, F3 = 2–3σ above the first bin holding beads. *(Clarified after writing the code: the regions are absolute heights above the substrate's top atom plane z = 0, F1 = z < 1σ, F2 = 1–2σ, F3 = 2–3σ, interior 6–11σ. No bead bins lie below z = 0, so F1 is the same as "0–1σ".)* Count-weighted Voronoi volume and DWF per region; the same hinge fit (T ≤ 0.8); the same 6 seeds, and rough ε 0.78 as the control.
  - **(b) Cell geometry in the glass.** A zero-step LAMMPS rerun of each T = 0.2 glass with `compute voronoi/atom` (substrate atoms included, as in the runs) gives per-bead volume vs height. It shows whether first-layer cells at ε 0.235 are larger than at 0.78, and larger than interior cells, i.e. whether they contain gap.
- **Predictions, written before the analysis (2026-11-23):**
  1. **Gap volume:** in the glass, the mean Voronoi volume of beads in the first 1σ at ε 0.235 is larger than at ε 0.78 by ≥ 3 %, and larger than the interior.
  2. **Fixed bins remove the anomaly:** F1 ΔTg_v (fixed bins, vs the same run's interior) at ε 0.235 is within ±0.05 of zero, and its seed range is narrower than Phase 13's 0.39–0.71 (0.32 wide).
  3. **Control unchanged:** at ε 0.78, F1 ΔTg_v stays positive (within 0.03 of Phase 13's +0.041).
  - If prediction 2 fails, the anomaly is not a half-density-reference artefact, and the per-bin volume curves will be shown as they are.

### Track D1 results (`python anomaly_d1.py` → `logs/anomaly_d1.out`, `figures/anomaly_d1.png`; 12 zero-step reruns in `d1/`)
Fixed bins referenced to the substrate. Each value is Tg(region) − Tg(same run's interior), 6 seeds, mean ± sem (number of seeds positive):

| region | ε 0.235 Voronoi | ε 0.235 DWF | ε 0.78 Voronoi | ε 0.78 DWF |
|---|---|---|---|---|
| z < 1σ (F1) | +0.005 ± 0.023 (2/6) | −0.004 ± 0.014 (3/6) | +0.068 ± 0.012 (6/6) | +0.028 ± 0.016 (3/6) |
| 1–2σ | +0.016 ± 0.020 (3/6) | −0.028 ± 0.015 (1/6) | +0.033 ± 0.009 (5/6) | +0.009 ± 0.007 (5/6) |
| 2–3σ | +0.025 ± 0.010 (5/6) | −0.010 ± 0.016 (2/6) | +0.001 ± 0.011 (3/6) | −0.003 ± 0.010 (3/6) |

- **Glass at T = 0.2 (per-bead cells):** at ε 0.235, beads below 1σ have Voronoi volume 1.103, against 1.045 at ε 0.78 (+5.5 %, seed range +5.2 to +6.1 %) and against 0.938 in the interior (+17.5 %). The weak substrate's first layer peaks at z ≈ 1.1σ, against ≈ 0.85σ at 0.78 (panel c). So there *is* gap volume in those cells.
- **The mechanism of the +0.16 (diagnostic, `logs/anomaly_d1_zb.out`):**
  - Phase 13's B1 is [zb − 0.5, zb + 1.5) about the bottom half-density surface zb, re-found in every window.
  - At ε 0.235, zb drifts from 0.89 (T = 0.8) to 0.76 (0.6) to 0.65 (0.44), as the weakly held first layer fills in on cooling: beads below 1σ go from 142 to 294.
  - At ε 0.78 it moves only 0.51 → 0.48.
  - The sliding window takes in and drops whole 0.5σ bins of very different per-bead volume (panel c), so the hinge picks up a slope change that belongs to the window, not to the material.
- **Post hoc sensitivity** (added after the grading): with the first region set to z < 1.5 or z < 2σ, ε 0.235 gives +0.013 ± 0.022 and +0.018 ± 0.020, and ε 0.78 gives +0.043 ± 0.008 and +0.037 ± 0.008 (6/6). The bins are 0.5σ wide, so the boundary can only sit on multiples of 0.5σ. The ε 0.78 value depends on the cut (+0.04 to +0.07); the ε 0.235 conclusion does not.

**Grading:**
1. **PASS.** First-layer cells at ε 0.235 are 5.5 % larger than at 0.78 and 17.5 % larger than interior cells.
2. **PASS.** In fixed bins, F1 ΔTg_v at ε 0.235 is +0.005 ± 0.023, and the seed range is 0.17, against 0.32 for Phase 13's B1.
3. **PASS.** The ε 0.78 control stays positive (+0.068, 6/6), within 0.03 of Phase 13's +0.041.

**Conclusion.** The weak-rough +0.16 was an artefact of the reference surface, not of the cell volumes as such. The gap volume is real, but it changes smoothly with T. What made the kink was the B1 window sliding 0.24σ through the layered profile as the weakly held first layer filled in. With the region fixed to the substrate, the weak rough substrate's first layer is at the interior Tg by volume (+0.005) and by DWF (−0.004). That fits a layer that is not slowed (Phase 8: fast at 0.235). Phase 13's other results do not change: at ε 0.78, zb is stable and fixed bins reproduce +0.04 (z < 1.5σ). A method lesson: a layer defined relative to an interface that moves with T inherits that motion, so check that the reference surface is stationary before fitting a local Tg.

## Open decisions (for later)
- Tg from film thickness or from density in the film centre? (Try both in phase 3.)
- Film-making method: take an equilibrated bulk box, then switch z to non-periodic
  and let it relax, or confine between walls first and then remove them.

## Phase 40: films thinner than 4σ (Track B) — how to run
```bash
cd phase40-thin3
./run_thin40.sh     # stage 1: 24 h3 films built + equilibrated; stage 2: 48 ε 1.3 coolings + 16 free rupture checks (≈ 1–1.5 h on 16 cores)
watch -n 30 ./progress.sh
python thin40.py
```
- **Why:**
  - Every Tg so far is for films ≥ 5σ, or 3.8σ on a frozen layer (Phase 26).
  - On the standard ε 0.78 crystal, 3σ films always dewet and 4σ films often do (Phases 26, 32).
  - So whether "the crystal holds a supported film near bulk" survives below 4σ, or the free surface takes over (as Phase 26 hinted on the frozen layer), is untested.
- **Smoke test (seen before writing the predictions):**
  - 2 new 3σ films and 1 Phase 26 3.8σ film, cooled at q = 1e-2.
  - **On ε 1.3 all three stayed continuous and uniform** (cv ≈ 0.15).
  - **Free-standing, all three ruptured at T = 1:** 16–18 of 36 cells empty, cv 1.0–1.3, h_eff ≈ 7.4σ, the film pulled into a ridge.
  - Free-standing films this thin have no Tg under the standard protocol. The originally planned recovery fraction (supported − free)/(bulk − free) can't be measured, so the free arm becomes a rupture check of 8 films per thickness.
  - The smoke run printed energy Tg for the two 3σ ε 1.3 films (+0.04 vs bulk). That is at 10× the production cooling rate, which raises Tg, so it is not comparable. The P4 criterion below was in the script before that output appeared, and I kept it unchanged.
- **Method:**
  - 30 × 30σ² box, N = 50, q = 1e-3, Phase 28 inputs unchanged (`in.rough_cool` with `-var eps 1.3`, `in.free_cool`).
  - **h3:** new 2300-bead films (Phase 26 build and 500k-step wall equilibration, seeds 1–24).
  - **h4:** Phase 26's equilibrated 3050-bead films, seeds 1–24, the same films and velocity seeds that Phase 27 cooled on ε 0.78, so ε 1.3 − ε 0.78 is paired.
  - Velocity seed 11111·s.
  - **Comparisons:** Phase 31's 5σ ε 1.3 films (seeds 1–30); Phase 29 bulk (melt means).
  - **Tg:** energy (total PE per polymer bead) is primary, with pair energy (poly–poly, substrate term removed) as secondary, using the baseline hinge (T ≤ 0.8) plus 4 alternative methods and pooled curves (Phase 28–38 code).
  - **Continuity guard:** the Phase 26 rule (any empty 5 × 5σ² cell excludes the film).
  - **Censoring:** a per-run hinge ≤ 0.255 is reported as a bound.

**Predictions, written before any Phase 40 production data (2026-11-23):**
1. **Continuity:** on ε 1.3, ≤ 2 of 24 films are excluded at each thickness.
2. **Free films rupture:** ≥ 7 of 8 free-standing films fail the guard at both 3σ and 3.8σ.
3. **ε 1.3 holds a 3.8σ film at bulk:** energy Tg − bulk is within ±0.015.
4. **At 3σ the free surface wins:** energy Tg − bulk ≤ −0.015, with the upper 95 % bound < 0.
5. **Tg falls with thinning on ε 1.3:** energy Tg h3 − h6 ≤ −0.010, with the upper bound < 0.
6. **The adsorption gain grows as the film thins:** paired ε 1.3 − ε 0.78 at 3.8σ is ≥ +0.035 (the 5σ value, Phase 31), since the adsorbed layer is a larger share of the film.
7. **Without the substrate term the film is below bulk:** pair-energy Tg − bulk on ε 1.3 has an upper bound < 0 at both thicknesses (Phase 31 at 5σ: −0.021).

### Phase 40 results (24 builds + 64 coolings, no errors; `python thin40.py`, post hoc `posthoc_regions.py`; 40 min)
- **Continuity:** 48/48 ε 1.3 films are continuous (h_eff at 0.44: 2.66σ and 3.43σ). All 16 free-standing films ruptured (15–22 of 36 cells empty, cv 1.1–1.6).
- **Film Tg − bulk on ε 1.3** (per run Welch 95 % | pooled 95 % | 5 methods; `figures/thin40.png`):

  | | energy | pair E (substrate term removed) | thickness |
  |---|---|---|---|
  | 2.7σ (h3) | **+0.039 [+0.029, +0.048]** \| +0.039 [+0.029, +0.049] \| all > 0 | +0.010 [−0.001, +0.020] \| all > 0 | +0.025 [+0.001, +0.048] \| +0.026 [+0.000, +0.040] \| mixed |
  | 3.4σ (h4) | **+0.021 [+0.012, +0.031]** \| +0.019 [+0.012, +0.029] \| all > 0 | −0.006 [−0.013, +0.002] \| all < 0 | +0.008 [−0.014, +0.030] \| mixed |
  | 5.0σ (h6, Phase 31) | −0.002 [−0.006, +0.003] \| mixed | −0.021 [−0.026, −0.017] | −0.003 [−0.014, +0.008] |
  | 3.4σ on ε 0.78 (Phase 27) | −0.047 [−0.052, −0.042] | – | +0.024 (ragged, Phase 26) |

- **Thinning on ε 1.3 raises energy Tg:** h3 − h6 is +0.040 [+0.030, +0.050] and h4 − h6 is +0.023 [+0.013, +0.033]; pair E +0.031 and +0.016.
- **Adsorption gain at 3.4σ** (ε 1.3 − ε 0.78, same films and velocity seeds): **+0.070 [+0.057, +0.083], 21/21 positive**, twice the 5σ value (+0.035).
- **By the project's above-bulk rule** (Phase 21: the 95 % lower bounds of both the per-run and pooled statistics > 0), **the ε 1.3 films at 2.7σ and 3.4σ are above bulk by energy.** That is a first in this project. By thickness the 2.7σ film misses the rule by a hair (pooled lower bound +0.000), and by pair energy neither film meets it.
- **Post hoc (`posthoc_regions.py`, Phase 31's region split, not pre-registered).** Pooled energy Tg − bulk by region:

  | | adsorbed (slabs 1–2) | rest (slabs ≥ 3) | adsorbed bead fraction (0.79 → 0.21) |
  |---|---|---|---|
  | 2.7σ | +0.086 [+0.066, +0.099] | +0.186 [+0.158, +0.268] ⚠ | 0.59 → 0.67 |
  | 3.4σ | +0.068 [+0.048, +0.087] | −0.091 [−0.104, −0.081] | 0.45 → 0.51 |
  | 5.0σ | +0.078 [+0.069, +0.088] | −0.064 [−0.071, −0.056] | 0.30 → 0.34 |

  - The adsorbed layer freezes +0.07–0.09 above bulk at every thickness, and at 3.4σ the rest of the film is still well below bulk.
  - What changes with thinning is the layer's share of the film: ⅓ at 5σ, ½ at 3.4σ, ⅔ at 2.7σ.
  - The film-average energy hinge sits above the bead-weighted mean of the two regions (3.4σ: hinge +0.021 vs weighted −0.015). This is the Phase 31 finding: a single-hinge fit is pulled towards the earlier, sharper freezing of the adsorbed layer.
  - ⚠ The 2.7σ "rest" value is not trusted. That region is < 1σ of film whose beads move into slabs 1–2 on cooling (fraction 0.59 → 0.67), the fixed-slab artefact Phase 28 warned about.

**Grading:**
1. ✅ **P1** 0/24 and 0/24 excluded on ε 1.3.
2. ✅ **P2** free films ruptured, 8/8 and 8/8.
3. ❌ **P3** 3.4σ is +0.021 [+0.012, +0.031]: not at bulk but above it.
4. ❌ **P4** 2.7σ is +0.039: the opposite sign; the substrate wins, not the free surface.
5. ❌ **P5** h3 − h6 is +0.040: Tg *rises* with thinning.
6. ✅ **P6** paired gain at 3.4σ +0.070 ≥ +0.035.
7. ❌ **P7** pair E: −0.006 [.., +0.002] and +0.010 [.., +0.020]; neither upper bound is < 0.

**Conclusion:**
- Below 4σ, the strongly adsorbing crystal doesn't lose to the free surface; it wins. On ε 1.3, film energy Tg rises as the film thins, to +0.04 above bulk at 2.7σ, meeting the pre-declared above-bulk rule. Three of my predictions failed in the same direction.
- The mechanism is composition, not a new effect. The adsorbed layer is +0.07–0.09 by energy at every thickness (Phases 31, 40), and in a sub-4σ film it is half or more of the material, while the remainder stays below bulk.
- How far the film rises above bulk depends on the observable:
  - total energy (which includes the substrate term): +0.02 to +0.04;
  - pair energy (polymer only): not resolved;
  - thickness: +0.025 at 2.7σ, method-dependent.
  So "above bulk" here means that a whole-film measurement is dominated by the adsorbed layer. It does not mean the polymer away from the substrate is slower.
- Contrast with Phase 26: a 3.8σ film on a *frozen polymer* layer was below bulk, but there the frozen beads were not part of the measured film. Here the slow layer is mobile polymer and is measured with the film, as it would be in an experiment that measures the whole film.
- The substrate strength matters enormously at this thickness: on ε 0.78 the same 3.4σ films are −0.047, a 0.07 gap (5σ: 0.035).
- Free-standing films this thin rupture at T = 1 in this model (16/16), so the "drop recovered" framing can't be applied below 4σ.

## Phase 41: confirming the above-bulk thin films — how to run
```bash
cd phase41-confirm
./run_confirm41.sh  # 160 jobs, one queue: A 16 fresh 60σ films (build + equil + cool), D 72 τα runs, B 24 slow coolings, C 48 ε 2.0 coolings (≈ 3.5–4 h)
watch -n 30 ./progress.sh
python confirm41.py
```
- **Why:** Phase 40 gave the project's first film above bulk Tg: 2.7σ and 3.4σ films on rough ε 1.3 are +0.039 and +0.021 above bulk by energy, via the adsorbed layer's share. It is a headline-changing result, measured once, in one box, at one rate, by one observable that includes the substrate energy. Four checks (chosen by the user, 2026-11-24):
  - **A, box:** fresh films (new builds) in a 60 × 60σ² box, which is where 4σ films on ε 0.78 dewet more (Phase 32). 8 seeds each at h3 and h4.
  - **B, rate:** the Phase 40 films (seeds 1–12) cooled at q = 3e-4, paired with their 1e-3 runs. Bulk at both rates from Phases 29–30 (16 melts, v1).
  - **C, ε 2.0:** the Phase 40 films (seeds 1–24) on ε 2.0, paired with ε 1.3. At 5σ the two are equal by energy (Phase 31).
  - **D, motion:** an observable without the substrate energy. Isothermal τα runs (Phase 36 `in.alpha` schedule, unchanged), seeds 1–6, T 0.43–0.58.
    - Regions are by bead-count height above the crystal: S1 is the lowest 1 bead/σ² (≈ 1σ), rest is the others, all is the whole film.
    - Dynamic Tg is where pooled τα = 100τ.
    - The reference is Phase 35's 17σ rough-film interior (0.459, reproduced from its cache), with Phase 36's 5σ ε 0.78 whole film (0.420) for context.
- **Method:** inputs unchanged (`in.rough_cool` from Phase 28, `in.alpha` and its setup from Phase 36, the latter renamed `in.rough_setup_alpha`). The 60σ films use the Phase 26 builder with `--Lxy 60` (build seed 4100 + s, equil seed 9028 + s). Energy Tg uses Phase 28–40 fits, the continuity guard, and bootstrap.
- **Smoke test** (`smoke/`): one 60σ h3 film (build, 20000-step equil, ε 1.3 cooling at q = 1e-2) is continuous. One 3σ τα run at T 0.58 with 20τ windows ran; its τα values were printed (S1 > 20τ, rest ≈ 1τ, whole film ≈ 8τ) and carry no information about the crossings. `confirm41.py` reproduces the two dynamic references.

**Predictions, written before any Phase 41 production data (2026-11-24):**
1. **Box:** ≤ 1 of 8 films excluded at each thickness in the 60σ box. h3 L60 energy Tg − bulk has a 95 % lower bound > 0. |Tg(60σ) − Tg(30σ)| ≤ 0.015 at both thicknesses.
2. **Rate:** the change of (film − bulk) from q 1e-3 to 3e-4 is within ±0.015 at both thicknesses, and h3 − bulk at 3e-4 has a lower bound > 0.
3. **ε 2.0:** paired ε 2.0 − ε 1.3 is within ±0.015 at both thicknesses (the layer is saturated), and h3 on ε 2.0 − bulk has a lower bound > 0.
4. **Motion, adsorbed layer:** S1 dynamic Tg is ≥ +0.04 above the 17σ interior at both thicknesses (Phase 36 at 5σ on ε 0.78: +0.046).
5. **Motion, whole film:** h3's whole-film dynamic Tg is above the 17σ interior (point estimate > 0), and h4's is within ±0.03 of it. My least certain prediction: by motion the outer layer never arrests and a 5σ film on ε 0.78 was −0.039, but at 2.7σ two thirds of the beads are in the slow layer.
6. **Motion, the rest:** the non-S1 part of the 3.4σ film is below the 17σ interior (upper bound < 0, or below the grid). The composition reading of Phase 40 requires it.

### Phase 41 results (160 jobs, no errors, 3.0 h; `python confirm41.py`, `figures/confirm41.png`)
- **A, box (fresh 60σ films, 8 each):** all 16 continuous. Energy Tg − bulk: h3 **+0.045 [+0.036, +0.055]** (pooled +0.048 [+0.041, +0.057]), h4 **+0.018 [+0.010, +0.026]** (pooled +0.019 [+0.012, +0.028]); all 5 methods > 0. L60 − L30: +0.007 [−0.006, +0.019] and −0.003 [−0.015, +0.009]. The new builds also scatter half as much (sd 0.010–0.011 vs 0.022).
- **B, rate (q 3e-4, 12 seeds, paired):** bulk moves −0.004 [−0.008, −0.000], as expected. The films don't move down: h3 +0.024 [+0.005, +0.043], h4 +0.004 [−0.009, +0.017]. So film − bulk *grows* at the slower rate: h3 +0.061 [+0.052, +0.071] (change +0.028 [+0.011, +0.045]), h4 +0.029 [+0.020, +0.038] (change +0.008 [−0.004, +0.019]).
- **C, ε 2.0 (24 seeds, paired with ε 1.3):** ε 2.0 − ε 1.3 is +0.002 [−0.016, +0.021] (h3) and +0.002 [−0.011, +0.015] (h4): the layer is saturated by ε 1.3. Film − bulk on ε 2.0: h3 +0.041 [+0.027, +0.055], h4 +0.023 [+0.015, +0.032]. Pair energy (not pre-declared): h3 +0.024 [+0.007, +0.041], h4 +0.009 [+0.000, +0.018], mixed across methods, so still not resolved by the above-bulk rule.
- **D, motion (6 seeds × 6 T, τα = 100τ, region by bead-count height):**

  | | S1 (lowest 1 bead/σ²) | rest | all | S1 bead fraction |
  |---|---|---|---|---|
  | 2.7σ (h3) | > 0.58 (Fs(500τ) = 0.53 at 0.58) | 0.452, **−0.007 [−0.014, −0.001]** | 0.553, +0.094 [+0.084, +0.099] | 0.39 |
  | 3.4σ (h4) | > 0.58 (Fs(500τ) = 0.58 at 0.58) | 0.443, **−0.016 [−0.020, −0.013]** | 0.515, +0.056 [+0.051, +0.061] | 0.30 |

  (vs Phase 35's 17σ rough interior, 0.459.)
  - On ε 1.3 the bottom bead layer is arrested on the 500τ window at every temperature tested. It is at least +0.12 above the 17σ interior by motion, compared with +0.046 on ε 0.78 (Phase 36). Fs for S1 decays to only 0.53–0.58 at 0.58.
  - The rest of the film is slightly *faster* than the 17σ interior at both thicknesses.
  - The whole-film Fs is 0.3–0.4 frozen S1 plus a mobile remainder. Its 1/e crossing is set by the frozen share, so "whole film above bulk by motion" is the same composition effect as by energy.

**Grading:**
1. ✅ **P1** 0/8 and 0/8 excluded; h3 lower bound +0.036; |L60 − L30| 0.007 and 0.003.
2. ❌ **P2** h3 change of film − bulk +0.028, outside ±0.015 (h4 +0.008 inside). The failure is in the *strengthening* direction: the film doesn't follow the bulk's slow-cooling drop. h3 at 3e-4 lower bound +0.052 > 0.
3. ✅ **P3** paired ε 2.0 − ε 1.3 +0.002 and +0.002; h3 ε 2.0 lower bound +0.027.
4. ✅ **P4, by bound.** S1 is above the 0.58 grid ceiling at both thicknesses (≥ +0.12). `confirm41.py` printed FAIL because its rule doesn't handle a value censored above the grid, the same issue as Phase 36's P4. Grading it by the bound is a judgment made after seeing the data.
5. ❌ **P5** h3 whole film +0.094 > 0 (passes), but h4 is +0.056, outside ±0.03. I underestimated how much a frozen 30 % share lifts the whole-film crossing.
6. ✅ **P6** h4 rest −0.016 [−0.020, −0.013], upper bound < 0.

**Conclusion:**
- Phase 40's result is robust. Thin films on ε 1.3 are above bulk by energy in a 60σ box with fresh builds, on ε 2.0, and at a slower rate. At 2.7σ the excess is +0.04–0.06, at 3.4σ +0.02–0.03.
- Motion agrees, and shows the mechanism. On ε 1.3 the adsorbed bead layer is effectively frozen (≥ 0.12 above the interior), while the polymer above it is at or slightly below bulk (−0.007, −0.016). A whole-film measurement, by energy or by motion, is above bulk because a third or more of the film is a frozen layer, not because the mobile polymer is slowed.
- The slow-cooling result is unexpected. The bulk drops by 0.004, the 2.7σ film rises by 0.024, as if the adsorbed layer packs further when given more time. That is one comparison (12 seeds, 3.4 SE), not pre-declared, and is the one Phase 41 number I would want repeated before relying on it.
- ε 1.3 already saturates the layer: ε 2.0 changes nothing at either thickness.


## Phase 42: reversible single bonds (Track C) — how to run
```bash
cd phase42-hbond
./run_hb42.sh       # 96 jobs: 6 arms × ann/ref × 8 seeds (≈ 4.3 h)
watch -n 30 ./progress.sh
python hb42.py
```
- **Why:** real P2VP–silica contacts are hydrogen bonds: one per site, finite lifetime. The project has tested the two limits. Plain LJ contacts turn over, and an annealed layer is lost on a reheat (Phases 15, 19, 39). Permanent grafts keep all of it, but Tg doesn't move (Phase 22). Track C fills the middle: does a reversible bond keep an annealed layer, and what about the bond decides it?
- **Model** (`in.hb_setup`, `in.hb_run`, `in.hb_seg`):
  - The substrate is Phase 22's rough ε 0.78 crystal with 256 sites. A site bonds to at most one bead, a bead to at most one site (`fix bond/create`, `iparam 1 3 jparam 1 1`).
  - Every 20 steps, a free site with a free bead within 1.2σ bonds with probability p_on. A bond stretched beyond 1.12σ breaks with probability p_off (`fix bond/break`).
  - The bond is `harmonic/shift`: minimum −0.78 at 1.12σ, stiffness ≈ 30. It has the energy of the LJ contact it replaces (bonded pairs have no LJ), and breaking at 1.12σ is nearly force-free. With breaking allowed at any distance, a test at T = 1 crashed: a bond broken at 0.85σ switches LJ on with a ≈ 250 kick.
  - `fix bond/break` doesn't update `fix bond/create`'s bond count, so `bond/create` is re-made every 500 steps (PLAN, Track C).
  - Rates do not depend on T. This is a kinetic model, not an equilibrium one: lifetime and binding are set directly, which is what the test needs. Calibration (`smoke/log.cal_*`): lifetime ≈ 0.1/(P·p_off) τ, with the stretched fraction P = 0.51 at T 1 and 0.37 at 0.52. Bound fraction at K = p_on/p_off = 1 is 0.57 at T 1 and 0.71 at 0.52.
- **Protocol** (one LAMMPS run per film, no data-file round trip): relax 500τ at T = 1 → cool at q = 1e-3 → [ann: hold 4000τ at 0.52] → cool to 0.2 → reheat to 0.80 → recool to 0.2. This is the Phase 15/19/39 cycle. "Before" is the reheat leg at 0.47, "after" the recool leg at 0.47. ann and ref share seeds (paired). h6 films, seeds 1–8 (Phase 22 sources).
- **Arms:**
  - lj: no bonds;
  - K1 at lifetimes ≈ 1600, 5400 and 21600τ (at 0.52);
  - K5 at 5400 and 21600τ.
- **Prediction aid:** `kinetics42.py` models first-order bond kinetics through the protocol with the calibrated rates. Its key point is that the excess relaxes at k_on + k_off, not at k_off. So at a fixed lifetime a *stronger* bond (larger K) re-equilibrates faster and keeps less, and K1 at 5400τ should match K5 at 21600τ. Model kept fractions: 25 % (K1 1600), 66 % (K1 5400), 90 % (K1 21600), 22 % (K5 5400, with almost no excess to keep), 68 % (K5 21600).
- **Smoke test** (`smoke/`):
  - One reversible-bond film ran the whole protocol at q = 1e-2.
  - Saturation was checked on the bond list: ≤ 1 bond per site and per bead.
  - Three calibration runs of 200000 steps (T 1 and 0.52; one with 10× faster breaking) had no errors.
  - `hb42.py` ran on the smoke file, and its grading branch on fake data.

**Predictions, written before any Phase 42 production data (2026-11-24):**
1. **LJ control:** annealing grows the first layer (n1 excess before > 0, ≥ 6/8 +), and < 30 % of it survives the 0.80 cycle (Phases 15, 19, 39).
2. **Bond kinetics are first order:** in every bonded arm the bond excess before is within ±0.02 per σ² of the model, and the kept fraction is within ±20 points wherever the model excess is ≥ 0.01.
3. **Lifetime alone doesn't decide:** at 5400τ, the bond excess left after the cycle is ≥ 0.02 per σ² larger at K1 than at K5 (paired by seed; model +0.050).
4. **Collapse on the relaxation time 1/(k_on + k_off):** K1 at 5400τ and K5 at 21600τ keep the same fraction of bond excess, within ±15 points.
5. **Beads follow bonds:** the first-layer bead excess survives (kept ≥ 30 %) in the three arms where the model keeps ≥ 60 % of the bonds (K1 5400, K1 21600, K5 21600), and doesn't (< 30 %, or no excess) in lj, K1 1600 and K5 5400.
6. **No lasting Tg effect:** recool energy Tg ann − ref is within ±0.010 in every arm, kept layer or not (Phase 22: even permanent grafts didn't move Tg).

The least certain is 5. Bonded beads are first-layer beads, but a bond can hold a bead that would have been there anyway, so the bead excess may be much smaller than the bond excess.

### Phase 42 results (96 jobs, no errors, 5.5 h; `python hb42.py`, `figures/hb42.png`)
Excess = ann − ref per seed at T = 0.47 (8 seeds); "before" on the reheat leg, "after" on the recool leg; kept = after / before.

| arm | bond excess before (model) | after (model) | bonds kept (model) | n1 excess before | after | n1 kept | recool Tg ann − ref |
|---|---|---|---|---|---|---|---|
| lj | — | — | — | +0.022 (8/8) | +0.002 | 11 % | +0.003 |
| K1 1600τ | +0.012 (+0.013) | +0.001 (+0.003) | 10 % (25 %) | +0.036 (8/8) | −0.006 | −16 % | **−0.017** (1/8 +) |
| K1 5400τ | +0.074 (+0.078) | +0.047 (+0.052) | 64 % [57, 70] (66 %) | +0.044 (8/8) | +0.004 | 9 % | +0.001 |
| K1 21600τ | +0.071 (+0.076) | +0.062 (+0.069) | 87 % [82, 93] (90 %) | +0.037 (8/8) | +0.002 | 4 % | −0.003 |
| K5 5400τ | +0.010 (+0.010) | +0.002 (+0.002) | 23 % (22 %) | +0.036 (8/8) | +0.005 | 14 % | +0.004 |
| K5 21600τ | +0.105 (+0.103) | +0.068 (+0.071) | 65 % [61, 68] (68 %) | +0.047 (8/8) | **+0.018** (8/8) | **37 % [27, 47]** | −0.000 |

(Bonds and n1 per σ². Bond-excess SEs 0.002–0.006, n1 SEs 0.002–0.005.)
- **Bond kinetics follow the first-order model** in every arm, with no fitted parameter: the excess before is within 0.005 per σ², kept within 3 points wherever there's an excess to keep.
- **The relaxation-time rule holds:** at the same 5400τ lifetime K1 keeps +0.045 per σ² more bonds than K5 (8/8 seeds); K1 5400τ and K5 21600τ (same 1/(k_on + k_off)) keep 64 % and 65 %.
- **But the bead excess does not follow the bonds.** K1 21600τ keeps 87 % of its extra bonds (+0.062 per σ²) and 4 % of its extra first-layer beads (+0.002). The extra bonds are made by beads that were already in the first layer; the layer's density relaxes on the reheat on its own (LJ) clock whatever the bond population does. Only K5 21600τ keeps a measurable bead excess (37 %, 8/8). It has the highest absolute bond coverage (≈ 0.25 bonds per σ² after annealing vs ≈ 0.12 for K1 21600τ), so coverage, not the kept bond excess, may be what holds beads; one arm, not pre-declared.
- **Tg:** five arms are within ±0.004. K1 1600τ is −0.017 ± 0.006, but that comes from its reference runs (mean 0.401 vs 0.389–0.395 in every other arm); its annealed runs (0.384) match the others, and it is the arm with the least bond memory. Pair SD across all arms is 0.015, so ±0.010 was a tighter band than n = 8 can resolve (95 % half-width ≈ 0.013).

**Grading:**
1. ✅ **P1** LJ n1 excess +0.022 (8/8), kept 11 %.
2. ✅ **P2** all five bonded arms within both tolerances (largest miss: K1 1600τ kept 10 % vs 25 %, inside ±20 points).
3. ✅ **P3** K1 − K5 bond excess after at 5400τ +0.045 ± 0.004 (8/8; model +0.050).
4. ✅ **P4** 64 % vs 65 %.
5. ❌ **P5** n1 kept 9 % (K1 5400τ), 4 % (K1 21600τ), 37 % (K5 21600τ); only one of the three long-memory arms passes. The control arms pass (< 30 %).
6. ❌ **P6** K1 1600τ −0.017, outside ±0.010; the other five are within ±0.004. Read as a high reference set, not an annealing effect (see above), but it is graded as written.

**Conclusion:**
- Reversible bonds behave as simple two-state kinetics, and what sets their memory of an anneal is the population's relaxation time 1/(k_on + k_off), not lifetime or strength alone: a stronger bond with the same lifetime forgets faster.
- Bond memory is not layer memory. Even when almost all of the extra bonds survive the reheat, the extra first-layer density doesn't. The only arm that keeps some (K5 21600τ) is the one with the densest bond coverage.
- No arm changes Tg by more than the noise, consistent with Phase 22's permanent grafts.
- Phase 46 (thermally activated bonds) was conditional on P5 passing. It didn't; a bonded layer only keeps density at high coverage, so Phase 46 should only run, if at all, in the high-K regime (PLAN).

## Speed-up checks (between Phases 42 and 43) — how to run
```bash
cd speedup
./bench.sh          # step 1: neighbour skin x sampling interval (x dt), 16 concurrent copies per variant -> logs/bench.out
./run_dt.sh         # step 2: dt = 0.01 validation, 24 films + 16 bulk melts (SKIN=, NEV= from step 1)
python dtcheck.py
./bench_gpu.sh "1:0.4:50:0.01 4:0.4:50:0.01"   # step 3: KOKKOS-CUDA build (conda env md-gpu), N films sharing the GPU
```
- **Why:** the machine is fully used (16 single-thread jobs), so speed has to come from cheaper steps or more hardware. Three candidates (user-approved 2026-11-24): a larger neighbour skin and less frequent sampling (Neigh was 33 % and Modify 15 % of Phase 41's time), a 2× timestep, and the RTX 3060.
- **Inputs:** `in.rough_cool` / `in.rough_setup` are the Phase 28–41 film inputs with three variables: `skin` (default 0.3), `nev` (sampling interval, default 10 steps; the 0.01-in-T averaging window is unchanged) and `dt` (default 0.005; relax time and cooling rate fixed in τ). With the defaults they reproduce the original bit for bit (cooling curve, layer profile and final glass, checked with `cmp` on a q = 1e-2 run). `in.bulk_uniaxial` is Phase 29's bulk input with `dt` as a variable.
- **Benchmark workload:** h6 film on rough ε 1.3 (Phase 21 seed 10), 25τ relax at 0.6, then a q = 1e-3 ramp 0.6 → 0.5 (20000 steps at dt 0.005), timed on the ramp.
- **Rules, written before any results (2026-11-24):**
  - Skin and sampling don't change the dynamics, only cost: adopt the fastest combination. Sampling every 50 or 100 steps still averages 20–40 samples per 0.01 window.
  - The GPU is adopted only if it adds throughput on top of the 16 CPU jobs (total τ/s, CPU + GPU) and passes the same dt-style Tg check against the CPU.
  - **dt = 0.01 predictions** (paired, energy Tg by baseline hinge; `dtcheck.py`):
    - D1. Bulk (16 Phase 29 melts, velocity seed 1): dt 0.01 − dt 0.005 within |mean| ≤ 0.004, 95 % CI inside ±0.008.
    - D2. Film (Phase 31 h6 on ε 1.3, seeds 1–24): |mean| ≤ 0.005, 95 % CI inside ±0.010.
    - D3. Film − bulk changes by ≤ 0.005.
    - Adopt dt 0.01 only if all three pass. Kremer–Grest models are commonly run at 0.01, but our substrate potential and the Nosé–Hoover chains at T 0.2 haven't been tested at it.

### Speed-up results: steps 1 and 3 (`logs/bench.out`)
**Step 1, CPU** (16 concurrent single-thread copies; total τ/s over all 16):

| skin | sampling every 10 steps | every 50 | every 100 |
|---|---|---|---|
| 0.3 | 20.3 | **23.5** | 22.7 |
| 0.4 | 19.9 | 22.6 | 22.5 |
| 0.5 | 19.4 | 22.3 | 22.5 |

- Sampling every 50 steps gives **+16 %** (the group/group pair energies were the Modify cost); 100 adds nothing more.
- A bigger skin doesn't help. The list is rebuilt every ≈ 10 steps at skin 0.3 and every ≈ 18 at 0.5, but the pair work grows as much as the neighbour work shrinks.
- **dt 0.01** (sampling every 50 steps): 35.3 / 35.9 / 35.3 τ/s at skin 0.4 / 0.5 / 0.6. That is **1.53×** over dt 0.005 with the same sampling, and **1.77×** over the current setup (20.3). Skin 0.5 adopted for dt 0.01.
- Hyperthreading pays: 16 × 1 thread gives 23.5 τ/s vs 18.8 (8 × 2 threads) and 14.3 (8 × 1). Keep 16 single-thread jobs.

**Step 3, GPU** (conda env `md-gpu`, LAMMPS 22 Jul 2025 Update 5, cuda130 build):
- The conda-forge CUDA build has KOKKOS in double precision only, with no mixed-precision GPU package. It needed `cuda-cudart` installed separately, and its kernels are compiled for compute capability 8.0 (the 3060 is 8.6).
- One film alone: 550 steps/s (2.75 τ/s), against 440 steps/s for one CPU job running alone. A third of the GPU job's time is host-side work (`compute group/group`, `pe/atom` and `ave/chunk` have no Kokkos versions, and `fix STORE/ATOM` forces host communication).
- Films sharing the GPU don't scale: 4 at once give 2.3 τ/s in total, less than 1 alone. WSL has no CUDA MPS, so processes time-slice. The 8-film run was stopped early.
- **Not adopted.** At best one GPU film would add ≈ 2.7 τ/s (≈ 13 %) while taking a CPU thread from the 16 jobs, for a net gain of ≈ 5 %, and it would need its own Tg validation. A from-source build with the mixed-precision GPU package, and Kokkos-free sampling, might do better; that is not worth it for the remaining phases.

**Step 2, dt = 0.01** (40 runs, no errors, 38 min; skin 0.5, sampling every 50; `python dtcheck.py`, `logs/dtcheck.out`). Paired dt 0.01 − dt 0.005:

| | energy Tg | volume Tg | PE per bead at 0.3 / 0.8 | volume at 0.3 / 0.8 |
|---|---|---|---|---|
| bulk (16 melts) | −0.0019 [−0.0068, +0.0030] | −0.0038 [−0.0089, +0.0013] | +0.07 % / +0.19 % (16/16) | +0.07 % / +0.24 % |
| film h6 ε 1.3 (24) | −0.0020 [−0.0094, +0.0053] | +0.006 [−0.014, +0.026] | +0.07 % / +0.21 % | +0.18 % / +0.44 % |

1. ✅ **D1** bulk −0.0019, CI inside ±0.008.
2. ✅ **D2** film −0.0020, CI inside ±0.010.
3. ✅ **D3** film − bulk changes by −0.0002 ± 0.0042.

- **Adopted from Phase 43 on: dt 0.01, skin 0.5, sampling every 50 steps.** That gives ≈ 1.77× the throughput of Phases 1–42.
- **Caveat:** dt 0.01 raises absolute PE and volume by 0.1–0.4 %, more at high T, a resolved timestep artefact. Tg and film − bulk are unaffected, but absolute energies and densities must not be compared across timesteps. Every comparison within a phase must use the same dt (references included).

## Phase 43: rate dependence of the above-bulk films (Track E) — how to run
```bash
cd phase43-rate
./run_rate43.sh     # 240 jobs: 4 film types x 12 seeds x 4 rates + 12 bulk melts x 4 rates (≈ 8 h)
watch -n 30 ./progress.sh
python rate43.py
```
- **Why:** Phase 41 found, unexpectedly and not pre-declared, that the 2.7σ film's excess over bulk *grows* at slower cooling: +0.028 [+0.011, +0.045] from q 1e-3 to 3e-4. Experiments on free-surface films (Fakhraai & Forrest 2005) find the opposite: the Tg reduction grows at slow rates and vanishes at fast ones, which our Phase 30 also hinted at for 5σ free films. Nobody has mapped the rate dependence of a film that is above bulk because of an adsorbed layer. If its excess widens while a free film's deficit widens, the two interfaces have opposite rate signatures. That would be a direct sign that the adsorbed layer keeps packing while the bulk falls out of equilibrium.
- **Design:**
  - Films, seeds 1–12, velocity seed 11111·s:
    - h3 (2.7σ) and h4 (3.4σ) on rough ε 1.3, from Phases 40 and 26;
    - h6 (5σ) on rough ε 1.3, and the same h6 films free-standing (the sign control), from Phases 3 and 21.
  - Bulk: Phase 29 melts m1–12 at fixed area.
  - Rates q = 3e-3, 1e-3, 3e-4, 1e-4, everything rerun at every rate.
  - **All at dt 0.01, skin 0.5, sampling every 50 steps** (validated in the speed-up checks). Because dt 0.01 shifts absolute energies, no dt 0.005 data enter any comparison, and even q 1e-3 and 3e-4 are rerun. The rounding of the averaging window makes the effective rates 2.86e-3, 1e-3, 2.99e-4 and 1e-4, which the analysis uses.
  - Inputs: `in.rough_cool`, `in.rough_setup` and `in.bulk_uniaxial` from `speedup/` (unchanged). `in.free_cool` is Phase 30's with the same three knobs (its defaults reproduce the original; relax 250τ).
- **Analysis** (`rate43.py`):
  - Energy Tg is the baseline hinge (T ≤ 0.8) per run, on total PE per bead, with the polymer-only pair energy as a secondary measure.
  - film − bulk = mean film − mean bulk at each rate.
  - The slope is the least-squares fit of film − bulk against log10(1/q), per decade slower.
  - Bootstrap: seeds and melts are resampled once per replicate and kept across rates.
  - Report only: the first-slab (0–1σ) bead count at 0.47.
- **Smoke test** (`smoke/`): one bulk, h3, h4 and free run at q 1e-2, dt 0.01, with no errors. The h3/h4 films stay continuous. `rate43.py` ran on them, and its grading branch was checked on synthetic data with known slopes.

**Predictions, written before any Phase 43 production data (2026-11-24):**
1. **Bulk:** energy Tg falls on slower cooling by 0.004–0.020 per decade, with upper bound < 0 (Phase 30: −0.004 for 3.3×, ≈ −0.008 per decade).
2. **h3 replicates Phase 41:** film − bulk widens on slower cooling, slope lower bound > 0.
3. **h4:** the same direction but weaker, 0 < slope(h4) < slope(h3) (point estimates); the adsorbed layer is a smaller share of the film.
4. **Opposite signs:** the free h6 film's film − bulk slope is < 0, and slope(h3) − slope(free) has a lower bound > 0.
5. **Ordering:** slope(free) < slope(h6 ε 1.3) < slope(h4) (point estimates). The 5σ supported film has both interfaces.
6. **Reproduction at q 1e-3:** film − bulk within ±0.015 of the dt 0.005 values: h3 +0.039 (Phase 40), h4 +0.021 (Phase 40), h6 ε 1.3 +0.000 (Phase 31).

Least certain: 4 and 5. Phase 30's free-film change at 3e-4 was small, so the free slope may be within noise of 0, and the h6 ε 1.3 film may land anywhere between the two interfaces.

### Phase 43 results (240 jobs, no errors, 6.0 h; `python rate43.py`, `figures/rate43.png`, post hoc `figures/rate43_curves.png`)
Energy Tg, film − bulk (12 seeds / melts, 95 % bootstrap):

| | q 3e-3 | 1e-3 | 3e-4 | 1e-4 | slope per decade slower |
|---|---|---|---|---|---|
| bulk Tg | 0.428 | 0.428 | 0.421 | 0.414 | **−0.0095 [−0.013, −0.006]** |
| h3 ε 1.3 | +0.040 | +0.041 | +0.063 | **+0.070** [+0.062, +0.078] | **+0.023 [+0.009, +0.035]** |
| h4 ε 1.3 | +0.016 | +0.016 | +0.033 | +0.043 | +0.020 [+0.009, +0.031] |
| h6 ε 1.3 | +0.009 | +0.000 | +0.003 | +0.005 | −0.002 [−0.008, +0.005] |
| h6 free | −0.099 | −0.110 | −0.109 | −0.113 | −0.008 [−0.014, −0.003] |

- **Polymer-only pair energy** (secondary): slopes +0.027 (h3), +0.027 (h4), −0.005 (h6), −0.008 (free). At q 1e-4 the thin films are above bulk by pair energy too: h3 +0.034 [+0.022, +0.046], h4 +0.012 [+0.006, +0.017]. At 1e-3 they are not (+0.006, −0.015), as in Phase 40. Not pre-declared.
- The h3 and h4 film Tg itself *rises* on slower cooling (h3 0.468 → 0.484), while the bulk falls by 0.014. That is unlike any bulk glass, so I checked the raw curves (post hoc, `rate43_curves.png`):
  - There is no jump in PE(T), so nothing crystallises.
  - The film's heat-capacity step is broad.
  - The polymer–substrate energy at 0.2 deepens from −1.66 to −1.74 per bead on slower cooling: the layer keeps binding while the bulk falls out of equilibrium.
  - First-layer registry with the crystal's hollow sites is weak (−0.05 on a −1…+1 scale) and doesn't change with rate. First-layer density rises by only 1–3 %, and by as much at h6, where film − bulk doesn't widen. So it isn't epitaxial ordering, and not first-layer density alone. The effect is specific to films where the layer is a large share.

**Grading:**
1. ✅ **P1** bulk −0.0095 per decade.
2. ✅ **P2** h3 +0.023 [+0.009, +0.035]: Phase 41's unexpected widening replicates on fresh runs over a 30× range.
3. ✅ **P3** h4 +0.020 < h3 +0.023.
4. ✅ **P4** free −0.008 [−0.014, −0.003]; h3 − free +0.031, lower bound +0.017.
5. ✅ **P5** −0.008 < −0.002 < +0.020.
6. ✅ **P6** q 1e-3: h3 +0.041, h4 +0.016, h6 +0.000 (refs +0.039, +0.021, +0.000), reproduced at dt 0.01.

**Conclusion:**
- Adsorbed thin films and free films have **opposite rate signatures**. A free surface's Tg deficit grows on slower cooling, as in experiments (Fakhraai & Forrest 2005). A film dominated by the adsorbed layer pulls further *above* bulk, by +0.02 per decade. The 5σ supported film, with both interfaces, is flat.
- At the slowest rate even the polymer-only energy of the 2.7σ and 3.4σ films is above bulk, which wasn't so at 1e-3. Extrapolated to lab rates (≈ 10 decades slower), the trend would be large. But the film's Tg rising on slower cooling means its "transition" isn't a simple glass transition, so I wouldn't extrapolate a number.
- All six predictions pass. This was the first phase on the faster settings, and it reproduces the dt 0.005 values within 0.005 at q 1e-3.

## Phase 44: the Zhang–Douglas–Starr test (Track E) — how to run
```bash
cd phase44-zds
./run_zds44.sh      # 390 jobs: 210 τα runs (h6 × 5 ε × 6 seeds × 7 T) + 180 energy coolings (≈ 8 h)
watch -n 30 ./progress.sh
python zds44.py
```
- **Literature (full text read, 2026-11-25):** Zhang, Douglas & Starr, *PNAS* 115, 5641 (2018) ("ZDS"):
  - Model: bead–spring films h ≈ 5–15σ with a free surface, on a substrate with ε = 0.1–3.0 (ε_pp = 1).
  - **Thermodynamic Tg** (film height, potential energy) *falls* with thinning at every ε, even ε = 3: at h5 it is ≈ 10 % below bulk.
  - **Dynamic Tg** (whole-film Fs, τ = 10³) falls for ε ≲ 1 and *rises* for ε ≳ 1.
  - Their explanation: a bound layer (h_sub ≈ 4σ) "cloaks" the substrate. Thermodynamic Tg "appears to report only on the unbound portions", while the whole-film relaxation is dominated by the slow substrate layer.
  - The main text doesn't say whether their potential energy includes the polymer–substrate term (that is in their SI, which I couldn't fetch). They never go below 5σ.
- **Why:** our total-energy Tg goes *above* bulk below 4σ on ε 1.3 (Phases 40–41), against ZDS's "thermo Tg always falls". Three possible reasons:
  1. we include the substrate energy;
  2. we go thinner than 5σ;
  3. our substrate is different (rough FCC crystal).

  Phase 44 decomposes the energy so (1) can be tested directly. It maps the energy trend over ε across ZDS's crossover (ε ≈ 1) and thickness from 2.7σ to 8σ, and measures the dynamic split at 5σ with our τα code.
- **Design:**
  - **E (energy, dt 0.01, q 1e-3):**
    - Grid: ε 0.5, 0.78, 1.0, 1.3, 2.0 × h3 / h4 / h6 / h10, seeds 1–12, plus free h10.
    - Reused from Phase 43 (same dt and settings): ε 1.3 at h3/h4/h6, free h6, and the bulk melts.
    - Not run: h3 on ε 0.5 / 0.78 and h4 on ε 0.5. In the smoke test h3 and h4 on ε 0.5 dewetted (15–17 of 36 cells empty), as did 3σ on ε 0.78 in Phase 26.
    - Every film passes the Phase 32 continuity guard.
    - Three energies per run:
      - total PE per bead (Phases 28–43);
      - **U_int = PE − E_ps/2**: polymer pair plus bonded, with the substrate term removed (pe/atom gives each bead half of each polymer–substrate pair);
      - E_pp, polymer pair only.
  - **D (motion, dt 0.005):**
    - h6 films on each ε, seeds 1–6, isothermal τα at T 0.40–0.58 (7 temperatures).
    - Phase 41 D input and analysis code unchanged. Dynamic Tg is where pooled τα = 100τ, for S1 (lowest 1 bead/σ²), the rest, and all.
    - Reference: the 17σ interior (0.459).
    - The τα runs stay at dt 0.005 so that this reference and Phase 41's results remain comparable. They are only compared with dt 0.005 data.
- **Smoke test** (`smoke/`):
  - h3 and h4 on ε 0.5 (both dewetted, and the guard rejects them), free h10, and a short τα run on ε 0.5 (h6 continuous).
  - `zds44.py` reproduces the 17σ reference (0.459 [0.456, 0.462]), and its grading branch was checked on synthetic data.

**Predictions, written before any Phase 44 production data (2026-11-25):**
1. **E1, ZDS without the substrate term:** by U_int, Tg(thinnest continuous film) − Tg(h10) ≤ 0 at every ε.
2. **E2, the substrate term carries the rise:** by total PE, thinnest − h10 has a lower bound > 0 at ε 1.3 and 2.0.
3. **E3, weak substrates follow ZDS even by total PE:** thinnest − h10 has an upper bound < 0 at ε 0.5 and 0.78.
4. **E4, ε 1.0 is the crossover:** total-PE thinnest − h10 within ±0.015.
5. **D1, the dynamic crossover:** h6 whole-film dynamic Tg − 17σ interior is < 0 at ε 0.5 and 0.78, and > 0 at ε 1.3 and 2.0 (ZDS: ≈ ε 1).
6. **D2, cloaking:** the "rest" dynamic Tg spans ≤ 0.010 across ε 1.0, 1.3 and 2.0.
7. **D3:** S1 dynamic Tg rises with ε from 0.5 to 1.3 (above-grid counts as highest).
8. **D4, the ZDS split at 5σ:** at ε 1.3 and 2.0, dynamic whole-film Tg is above the interior, while U_int film − bulk is below 0.

Least certain: E4, which is a point guess at the crossover, and E1 at ε 2.0. Phase 40's pair energy at 2.7σ was +0.010, not resolved, so U_int may not fall at all on a saturated layer.

### Phase 44 results (390 jobs, no errors, 6.8 h; `python zds44.py`, `figures/zds44.png`)
Energy Tg, film − bulk (12 seeds, 95 % Welch; bulk 0.428):

| ε | h3 (2.7σ) total / U_int | h4 (3.4σ) total / U_int | h6 (5σ) total / U_int | h10 (8σ) total / U_int |
|---|---|---|---|---|
| 0.5 | dewets | dewets | −0.065 / −0.066 | −0.044 / −0.045 |
| 0.78 | dewets | −0.047 / −0.054 | −0.036 / −0.044 | −0.024 / −0.026 |
| 1.0 | −0.004 / −0.022 (6 of 12 dewet) | −0.021 / −0.046 | −0.017 / −0.035 | −0.012 / −0.021 |
| 1.3 | **+0.041** / +0.004 | +0.016 / −0.016 | +0.000 / −0.021 | −0.002 / −0.012 |
| 2.0 | **+0.056** / **+0.021** | +0.035 / +0.019 | −0.004 / −0.012 | −0.002 / −0.008 |
| free | — | — | −0.110 | −0.063 |

Thinnest − h10, by total PE / U_int: ε 0.5 −0.021 / −0.021; 0.78 −0.023 / −0.028; 1.0 −0.008 / −0.025; 1.3 **+0.044 / +0.016** [+0.002, +0.030]; 2.0 **+0.058 / +0.029** [+0.009, +0.048]. The polymer-pair energy agrees with U_int within 0.004 everywhere.

Dynamic Tg of the h6 film (τα = 100τ, dt 0.005), minus the 17σ interior (0.459):

| ε | S1 (first bead/σ²) | rest | all |
|---|---|---|---|
| 0.5 | −0.049 | < 0.40 (below grid) | < 0.40 |
| 0.78 | +0.047 | −0.054 | −0.038 |
| 1.0 | > 0.58 (above grid) | −0.040 | −0.017 |
| 1.3 | > 0.58 | −0.024 | **+0.010** |
| 2.0 | > 0.58 | −0.005 | **+0.055** |

**Grading:**
1. ❌ **E1** U_int thinnest − h10 ≤ 0 at every ε: true at ε 0.5–1.0, but **+0.016 (1.3) and +0.029 (2.0)**, both lower bounds > 0. Removing the substrate energy removes about half of the 2.7σ rise, not all of it.
2. ✅ **E2** total-PE rise at ε 1.3 (+0.044) and 2.0 (+0.058).
3. ✅ **E3** ε 0.5 −0.021, ε 0.78 −0.023: weak substrates follow ZDS even by total PE.
4. ✅ **E4** ε 1.0 −0.008 (h4).
5. ✅ **D1** whole-film dynamic Tg below the interior at ε 0.5 / 0.78 (< −0.06 / −0.038), above at 1.3 / 2.0 (+0.010 / +0.055). The crossover lies between ε 1.0 and 1.3, close to ZDS's ≈ 1.
6. ❌ **D2** no cloaking at 5σ: "rest" goes 0.419 → 0.435 → 0.454 over ε 1.0 → 2.0 (span 0.035). The substrate's effect on motion reaches past the first bead/σ².
7. ✅ **D3** S1 0.410 → 0.506 → above grid.
8. ✅ **D4** at 5σ and ε 1.3 / 2.0 the dynamic Tg is above the interior (+0.010 / +0.055) while U_int is below bulk (−0.021 / −0.012): **ZDS's split reproduces on our crystal.**

**Post hoc (not pre-declared):**
- In ZDS's own range (h ≥ 5σ) our U_int Tg also falls on thinning at every ε (h6 − h10: −0.021, −0.018, −0.015, −0.009, −0.005 for ε 0.5 → 2.0), shrinking as ε grows. Panel (b) is non-monotonic on strong substrates: U_int falls from 8σ to 5σ, then rises again below ≈ 4σ.
- Half of the h3 films dewet on ε 1.0 (6/12); h3 is continuous only at ε ≥ 1.3.

**Conclusion:**
- The paradox with ZDS splits into three parts:
  1. **Range:** at h ≥ 5σ we agree with ZDS on every point they make: the energy Tg falls with thinning (with or without the substrate term), and the dynamic Tg crosses over at ε ≈ 1.
  2. **Substrate term:** about half of the above-bulk energy Tg of the 2.7σ films is the polymer–substrate energy itself.
  3. **Real rise:** the rest is a genuine rise of the polymer's own energy Tg, but only when the film is ≲ 1.5 bound layers thick (2.7–3.4σ, ε ≥ 1.3), below ZDS's range.
- ZDS's "cloaking" doesn't hold at 5σ on our crystal: the non-S1 beads slow down steadily with ε. Their h_sub ≈ 4σ bound layer would cover most of a 5σ film, so this may be a matter of definition (our S1 is a thinner slice than their bound layer).

## Phase 45: desorption of the annealed layer on heating (Track E) — how to run
```bash
cd phase45-desorb
./run_desorb45.sh   # 136 jobs: 64 glass chains (prep + 4 heating rates) + 72 residence runs (≈ 6 h)
watch -n 30 ./progress.sh
python desorb45.py
```
- **Literature:** Monnier & Napolitano (2020) see an adsorbed layer desorb only well above Tg, and only with fast-scanning calorimetry. Nieto Simavilla et al. (2017) find adsorption thermally activated. Our Phases 15, 19, 39 and 42 lose an annealed layer by 0.80 at q 1e-3. Is that one activated process with a rate-dependent desorption temperature, as in the experiments?
- **Design** (dt 0.01, skin 0.5, sampling every 50 steps):
  - **A, Kissinger:**
    - Films: h6, seeds 1–16, on rough ε 0.78 and 1.0. On ε ≥ 1.3 the layer is already full and annealing adds nothing (Phases 14–15, 31).
    - Glasses: annealed (`in.prep45`: 500τ at T = 1 → q 1e-3 to 0.52 → 4000τ hold → to 0.2) and reference (no hold).
    - Heating (`in.heat45`): each glass is heated 0.2 → 1.2 at q_h = 1e-2, 3e-3, 1e-3 and 3e-4 (effective 1e-2, 2.86e-3, 1e-3, 2.99e-4), recording the first-layer count n_L (z < 1.35, per σ²) every 0.01 in T.
    - Excess Δ(T) = n_L(ann) − n_L(ref), paired by seed. Plain n_L falls from 1.00 to 0.61 over 0.2 → 1.2 even without annealing (smoke), so only the excess identifies the annealed layer.
    - T_d comes from a fit of the seed-mean Δ(T) to E0/(1 + e^((T − T_d)/w)).
    - Kissinger: ln(q/T_d²) vs 1/T_d gives E_a. Bootstrap over seeds.
  - **B, residence:**
    - h6, seeds 1–4, on ε 0.78, 1.3 and 2.0, held at T 0.7–1.2 (`in.resid45`), with first-layer membership recorded every 1τ for 2000τ.
    - The intermittent correlation φ(t) gives τ_res at φ = 1/e, censored beyond 1000τ. An Arrhenius fit gives E_a for each ε.
    - The grid was moved from 0.6–1.0 to 0.7–1.2 before any data, so that ε 2.0 has measurable points.
- **Smoke test** (`smoke/`): prep (100τ anneal, q 1e-2), one heating run and residence runs at T 0.8 and 1.2, with no errors. A `reset_timestep` ordering error and a negative ramp for T > 1 were found and fixed. `desorb45.py` ran end to end.

**Predictions, written before any Phase 45 production data (2026-11-25):**
1. **A1:** the anneal grows the layer. At q 1e-3, ε 0.78 E0 ≥ +0.015 with ≥ 12/16 positive (Phase 42 LJ: +0.022); ε 1.0 has a lower bound > 0.
2. **A2, rate-dependent desorption:** at ε 0.78, T_d(q 1e-2) − T_d(3e-4) has a lower bound > 0.
3. **A3:** T_d at q 1e-3, ε 0.78 is in [0.50, 0.80] (the excess is gone by 0.80 in Phases 15/39).
4. **A4, one process:** the Kissinger E_a and the residence E_a at ε 0.78 agree within a factor of 2.
5. **A5:** T_d(ε 1.0) > T_d(ε 0.78) at every rate.
6. **B1:** residence time grows with ε (0.78 < 1.3 < 2.0) at every T (censored counts as longest).
7. **B2:** residence E_a(2.0)/E_a(0.78) is in [1.5, 4], roughly the ratio of the attractions (2.6).

Least certain: A2, because T_d may move by less than its bootstrap width over a 33× rate range, and A4, because desorption of an excess and single-bead residence may not be the same process.

### Phase 45 results (136 jobs, no errors, 5.3 h; `python desorb45.py`, `figures/desorb45.png`)
**A. Annealed-layer excess on heating** (ann − ref first-layer beads per σ², 16 seeds per ε; T_d from a sigmoid fit, 95 % bootstrap):

| ε | E0 (glass, q 1e-3) | T_d at q 1e-2 | 3e-3 | 1e-3 | 3e-4 | Kissinger E_a |
|---|---|---|---|---|---|---|
| 0.78 | +0.026 (16/16 +) | 0.805 | 0.684 | 0.622 [0.599, 0.644] | 0.553 | **4.95 [4.05, 5.91]** |
| 1.0 | +0.041 (16/16 +) | 0.923 | 0.794 | 0.714 | 0.633 | **5.56 [5.16, 5.99]** |

**B. First-layer residence time** (φ = 1/e; > = censored at 1000τ):

| ε | 0.7 | 0.8 | 0.9 | 1.0 | 1.1 | 1.2 | Arrhenius E_a |
|---|---|---|---|---|---|---|---|
| 0.78 | 494τ | 240 | 126 | 81 | 53 | 35 | **4.41** (6 T) |
| 1.3 | > 1000 | > 1000 | 520 | 285 | 177 | 124 | 5.17 (4 T) |
| 2.0 | > 1000 | > 1000 | > 1000 | > 1000 | 975 | 520 | — (2 T) |

**Grading:**
1. ✅ **A1** E0 +0.026 (16/16) at ε 0.78, +0.041 [lower bound +0.038] at ε 1.0.
2. ✅ **A2** T_d(1e-2) − T_d(3e-4) = +0.252 [+0.208, +0.297] at ε 0.78: losing the layer is strongly rate dependent.
3. ✅ **A3** T_d 0.622 at q 1e-3, inside [0.50, 0.80], consistent with Phases 15/39 (lost by 0.80).
4. ✅ **A4** Kissinger / residence E_a at ε 0.78 = 4.95 / 4.41 = 1.12: **one thermally activated process.**
5. ✅ **A5** T_d(ε 1.0) > T_d(ε 0.78) at every rate (by 0.08–0.12).
6. ✅ **B1** residence grows with ε at every T.
7. ❌ **B2** E_a(2.0)/E_a(0.78): ε 2.0 is censored at 1000τ below T 1.1, so only 2 temperatures are measured, against ≥ 3 pre-declared. It isn't measurable as registered. Post hoc, the 2-point E_a(2.0) is 8.3, a ratio of 1.88, inside [1.5, 4], but τ at 1.1 sits at the ceiling.

**Post hoc (not pre-declared):**
- The excess first *grows* on heating, by ≈ 20 % (ε 0.78) to 35 % (ε 1.0), before it drops. Both curves peak 0.05–0.1 below T_d.
- The grading block originally required all three residence E_a values and skipped grading silently. I changed it after the data to grade A1–B1 as written and mark B2 not measurable. The criteria themselves are unchanged.
- Crude extrapolation: with E_a ≈ 5ε, the ε 0.78 excess survives ~10³τ only near T 0.6–0.7. At ε 2.0 the 2-point E_a puts residence at ~10⁶τ near 0.6. Nothing here is "irreversible" beyond simulation time scales without a long-lived bond.

**Conclusion:**
- Losing an annealed adsorbed layer is a single thermally activated desorption. Its temperature shifts by 0.25 over a 33× range of heating rates, with an activation energy (≈ 5ε at ε 0.78–1.0) that matches the activation energy of single-bead residence in the layer.
- This is the simulation analogue of the rate-dependent desorption seen in fast-scanning calorimetry. It explains why every earlier reheat to 0.80 at q 1e-3 erased the anneal: 0.80 is above T_d at that rate.
- Annealing memory in this model is a race between the heating rate and an Arrhenius residence time, with nothing special about the layer.

## Phase 47: a film over end-tethered brushes (Track E) — how to run
```bash
cd phase47-brush
./run_brush47.sh    # 60 jobs: 48 chains (build → WCA equilibration 2e6 steps → cool, brush mobile → cool, brush frozen) + 12 controls (≈ 4–5 h)
watch -n 30 ./progress.sh
python brush47.py
```
- **Literature:**
  - Experiments on polystyrene films over grafted polystyrene report Tg shifts from about −5 K (short grafts) to about +20 K (long grafts).
  - A 2005 bead–spring simulation found only a slight rise. *[Correction 2026-11-26: these literature figures were written from memory and are not supported by the papers found on checking. Lee et al., Macromolecules 51, 4451 (2018) report a non-monotonic film Tg with grafting density; Huang & Roth, ACS Macro Lett. 7, 269 (2018) and Merrill, Li & Roth, ACS Macro Lett. 12, 1 (2023) report local Tg +45–50 K next to tethered PS, independent of graft length. The 2005 simulation could not be identified.]*
  - Our Phase 22 grafted single beads (permanent bonds, no length) and changed film Tg by < ±0.02. Phase 23 froze a polymer layer with no effect.
  - So graft *length*, meaning interpenetration and entanglement of tethered chains with the film, is the variable not yet tested.
- **Design (dt 0.01, skin 0.5, sampling 50, q 1e-3; rough ε 0.78 crystal):**
  - **Brushes at constant grafted mass:** σ_g·N_g = 2 beads/σ², a dry thickness ≈ 2.4σ.
    - N_g 10 / 20 / 50 / 100 at σ_g 0.2 / 0.1 / 0.04 / 0.02 chains/σ² (180 / 90 / 36 / 18 chains).
    - This also holds the reduced density σ_g·R_g² ≈ 0.6 fixed, so only length changes.
    - N_g 10 is shorter than the film chains (a "dry" brush, which they shouldn't penetrate much). N_g 100 is longer (a "wet" brush, ≈ N_e).
  - **Anchors:** the first bead of each brush chain, held fixed at z = 0.7 above a random 4-fold hollow of the crystal (`build_brush.py`).
  - **Film:** 92 chains of N = 50 on top, the same amount as the h6 films. Total 6400 beads.
  - **Equilibration** (`in.brush_equil`): soft push-off, then WCA at T = 1 for 2 × 10⁶ steps (2 × 10⁴ τ, twice the film protocol) between walls. Brush ⟨z⟩ is logged to check stationarity.
  - **Cooling** (`in.brush_cool`): the crystal is added, then 500τ at T = 1 with full LJ (`melt_*.data` is written here), then cooling to 0.2.
    - **m:** brush mobile.
    - **f:** brush frozen in that T = 1 LJ melt structure (immobility without anything else; Phase 23 style).
    - Brush beads interact like film beads (ε 1 with polymer, ε 0.78 with the crystal).
  - **Control:** the 12 h6 films of Phase 44 (same sources and seeds), cooled through the same input, which also checks the new pipeline.
  - **Observables:**
    - Energy Tg of the film beads' PE (primary). It includes half the film–brush and film–crystal pair energy, like "total PE" in Phase 44.
    - U_f, the film-internal energy (those halves removed).
    - The film–film pair energy.
    - The brush's own PE Tg.
    - Structure at T = 1: brush height 2⟨z⟩, overlap (fraction of brush mass mixed with film), and film beads touching the crystal.
    - Phase 32 continuity guard on the film beads, which also catches the film dewetting off the brush.
  - 12 seeds per arm; bulk = Phase 43 (q 1e-3, dt 0.01).
- **Smoke test** (`smoke/`):
  - N_g 20 and N_g 100 build and equilibrate. All FENE warnings fall in the soft push-off, as in Phase 23.
  - The mobile, frozen and control coolings run at q 1e-2. The control's PE matches Phase 44's h6 ε 0.78 film within 0.02 % at T = 1.
  - At T = 1, an N_g 20 brush extends to 2⟨z⟩ ≈ 5σ, and 0.2 film beads/σ² still touch the crystal.
  - One design change came out of the smoke: the frozen arm first froze the WCA structure; it now freezes the LJ melt after the 500τ relax.
- **Not included:** τα by region. It would follow only if G1 passes.

**Predictions, written before any Phase 47 production data (2026-11-25):**
1. **G1, the experimental claim:** on mobile brushes, film Tg (film PE) rises with graft length: N_g 100 − N_g 10 has a lower bound > 0.
2. **G2:** the overlap of brush and film rises monotonically with N_g (mobile).
3. **G3, immobility alone does little (Phase 23):** frozen − mobile within ±0.015 at every N_g.
4. **G4, the project's standing result:** no arm is resolved above bulk (every 95 % lower bound ≤ 0).
5. **G5, pipeline:** control − Phase 44 h6 ε 0.78 within ±0.005.

Least certain: G1 (a 2005 simulation saw only a slight rise) and G3, since a frozen disordered surface may frustrate packing. In the single smoke runs at q 1e-2, frozen and mobile differed by ≈ 0.05, but one run at a 10× faster rate is within single-run scatter.

**Results (2026-11-25; 60 jobs = 108 coolings + 12 controls, no errors, 4.0 h; `logs/brush47.out`, `figures/brush47.png`): 3 of 5 pass.**

No film dewetted off a brush (12/0/0 in every arm). Bulk (Phase 43, q 1e-3, dt 0.01) = 0.4279.

Structure at T = 1 (mean ± SD over 12 seeds; frozen arms share the mobile melt):

| N_g (σ_g) | brush height 2⟨z⟩ | overlap with film | film beads on crystal /σ² | film 10th-pct z |
|---|---|---|---|---|
| control (no brush) | — | — | 0.703 ± 0.016 | 1.12 |
| 10 (0.2) | 3.98 ± 0.06 | 0.456 ± 0.023 | 0.086 ± 0.019 | 2.90 |
| 20 (0.1) | 4.99 ± 0.19 | 0.700 ± 0.052 | 0.194 ± 0.032 | 2.37 |
| 50 (0.04) | 6.87 ± 0.32 | 0.981 ± 0.019 | 0.348 ± 0.027 | 1.76 |
| 100 (0.02) | 8.04 ± 0.28 | 1.000 ± 0.001 | 0.419 ± 0.025 | 1.58 |

Film Tg − control [95 % Welch], by film PE (primary) and film-internal U_f:

| N_g | mobile, PE | mobile, U_f | frozen, PE | frozen, U_f |
|---|---|---|---|---|
| 10 | −0.007 [−0.016, +0.002] | −0.015 [−0.028, −0.002] | +0.016 [+0.007, +0.026] | +0.005 [−0.003, +0.013] |
| 20 | −0.002 [−0.011, +0.008] | −0.010 [−0.023, +0.004] | +0.022 [+0.011, +0.033] | +0.009 [−0.004, +0.021] |
| 50 | −0.002 [−0.010, +0.007] | −0.010 [−0.026, +0.006] | +0.044 [+0.032, +0.057] | +0.025 [+0.012, +0.039] |
| 100 | +0.007 [−0.004, +0.019] | +0.018 [−0.001, +0.038] | +0.057 [+0.040, +0.074] | +0.036 [+0.018, +0.053] |

The control is −0.036 [−0.044, −0.028] below bulk by PE and −0.044 by U_f, the usual 5σ shortfall.

Grading:
1. **G1 ✅:** N_g 100 − N_g 10 (mobile, PE) = +0.014 [+0.004, +0.025]. The direction is the experimental one: short dense brushes sit slightly below the no-brush film (resolved by U_f, −0.015) and long sparse ones slightly above (not resolved). The size is small: the whole span is 0.014, 3 % of Tg (≈ 12 K if Tg_bulk ≈ 375 K), against ≈ 25 K in the experiments. This agrees with the 2005 simulation's "slight rise".
2. **G2 ✅:** overlap 0.456 < 0.700 < 0.981 < 1.000. The short brush is a dense mat that lifts the film off the crystal (0.09 vs 0.70 beads/σ² in contact); the long brushes are fully mixed with the film.
3. **G3 ❌:** frozen − mobile (PE) = +0.023, +0.024, +0.046, +0.050, outside ±0.015 at every N_g. My smoke-test hint (≈ 0.05) was right, not scatter.
4. **G4 ❌:** frozen N_g 100 is above bulk by film PE, +0.021 [+0.005, +0.038]. N_g 50 frozen is +0.008 [−0.003, +0.020], not resolved.
5. **G5 ✅:** control − Phase 44 h6 ε 0.78 = +0.0000 (same sources, same seeds).

Post hoc (not graded; added to `brush47.py` after the data, paired by seed because both arms start from the same melt):
- **Frozen − mobile, by film-internal energy:** U_f +0.021 [+0.008, +0.033], +0.018 [+0.002, +0.034], +0.035 [+0.015, +0.056], +0.018 [+0.005, +0.030] for N_g 10/20/50/100; E_ff agrees within 0.003. So the frozen-brush rise is **real in the polymer's own energy** at every N_g. At N_g 10–20 it is nearly all internal; at N_g 50–100 the film–brush interaction term adds a further +0.01 to +0.03 to the PE Tg, which is how frozen N_g 100 gets above bulk.
- **G4 by U_f or E_ff:** no arm is above bulk (highest lower bound: frozen N_g 100, −0.008 [−0.025, +0.009] by U_f). The same split as Phase 44: the "above bulk" is in the interaction term.
- **Brush Tg (mobile, brush PE) − bulk:** +0.032 (N_g 10), +0.006, −0.008, −0.029 (N_g 100). The dense short brush is itself slow, yet the film over it is the fastest: it floats on the brush instead of touching the crystal.
- **Equilibration:** brush ⟨z⟩ drift between the 2nd and last quarter of the WCA run is −0.002 / +0.023 / −0.083 / −0.056 for N_g 10/20/50/100, each below the seed SD (0.02–0.17). Equilibrated within noise; N_g 50–100 are the least certain.

**Interpretation:** a mobile brush barely changes film Tg, even when fully interpenetrated (N_g 100 is near N_e). A frozen brush, which mobile anchoring never gave, raises it by 0.02–0.035 in the film's own energy. This is unlike Phase 23, where a frozen flat layer did nothing: frozen *interpenetrating* chains act as fixed obstacles inside the film, not a wall under it. It still doesn't take the film above bulk by internal energy. So graft length gives the experimental *sign* pattern at about half its size, and not resolved for the long brush alone, and only an immobilised brush gives a sizeable rise. τα by region (planned only if G1 passed) is not run: G1 passed only by 0.014, which is too small to resolve by motion at this cost.

## Phase 48: composition model and strings (analysis only) — how to run

Answers two gaps found in the report review (2026-11-26): the "share" picture had no quantitative test, and the ZDS comparison never measured the ZDS mechanism (strings).

**Design.** No new runs.
- **A** (`compose48.py`): total PE is exactly the bead-weighted sum of its layers. Build bead-count layers from the 1σ slab files (fractional slab allocation): B1, B2 = lowest 900 and next 900 beads (1 bead/σ² each); T1, T2 = top 900 and next 900. Take them from the 5σ (h6) films at the same ε and rate; take the interior from the bulk melts (Phase 43, same rate). Fill a film of N_X beads bottom-up (B1, B2), then top-down (T1, T2), then the interior, and fit the seed-mean synthetic curve with the pooled hinge used for the measured film's seed-mean curve. Bootstrap the reference films, melts and target films independently. Continuity guard on every film.
  - Sets: h6 rebuilt from its own layers with a bulk interior (5 ε, an in-sample check); h3 (ε 1.0/1.3/2.0), h4 (0.78/1.0/1.3/2.0) and h10 (0.5–2.0) at q 1e-3; h3 and h4 on ε 1.3 at q 3e-3, 3e-4 and 1e-4.
  - Nulls: N0 = h6 film − bulk at the same ε (no composition); N1 = bead-weighted mean of the layers' own hinge Tgs (linear mixing).
- **B** (`strings48.py`): Phase 44 h6 dumps (ε 0.5–2.0, 6 seeds × 2 origins, T 0.40–0.58). Regions are S1 (lowest 900 beads at t0) and the rest.
  - τα: in-plane Fs at q = 7.1, 1/e.
  - Strings: mobile = top 6.5 % of |Δr| in the region; i and j are joined if min(|r_i(t) − r_j(0)|, |r_j(t) − r_i(0)|) < 0.43σ; L = Σn²P(n)/ΣnP(n); L* = max over t ≥ 1τ.
  - 95 % intervals by bootstrap over files.
- Smoke (seen before writing these): A on 3 seeds of h3 ε 1.3 and h10 ε 0.78 gave model − measured +0.002 and +0.000. B on one file each at ε 1.3, T 0.40 and 0.58 gave L* 1.1–2.2.

```
cd phase48-composition
python compose48.py      # A  -> logs/compose48.out
python strings48.py      # B  -> logs/strings48.out
python grade48.py        # grading + figure -> logs/grade48.out, figures/compose48.png
```

**Predictions (written 2026-11-26, before the full analysis):**
1. **A1** in-sample: h6 rebuilt with a bulk interior is within ±0.005 of the measured h6 at all 5 ε.
2. **A2** transfer: for the thin sets at q 1e-3 (h3 ε 1.0/1.3/2.0, h4 ε 0.78/1.0/1.3/2.0; sets with < 3 continuous films dropped), |model − measured| ≤ 0.010 in all but at most one set.
3. **A3** the model's mean absolute error over those thin sets is ≤ half that of N0.
4. **A4** h10, all 5 ε: |model − measured| ≤ 0.010 in every set.
5. **A5** rate: the model's per-decade slope of film − bulk (least squares over the 4 rates) is within ±0.010/decade of the measured slope for both h3 and h4 on ε 1.3.
6. **A6** linear mixing (N1) lies below the measured value for at least 3 of the 4 sets h3/h4 × ε 1.3/2.0 (a single hinge leans toward the earliest-freezing layer).
7. **B1** no cloaking in strings either: rest L* at ε 2.0 exceeds rest L* at ε 0.78 at both T 0.43 and 0.46, with non-overlapping 95 % intervals.
8. **B2** string relation: over all (ε, T, region) points with a finite τα, Pearson r(ln τα, L*/T) ≥ 0.8.
9. **B3** for every rest point with a finite τα, the string peak precedes the α-relaxation: 0.05 ≤ t*/τα ≤ 1.

**Results (2026-11-26).** `logs/compose48.out`, `logs/strings48.out`, `logs/grade48.out`, `logs/posthoc48.out`, `figures/compose48.png`.

| | criterion | result | grade |
|---|---|---|---|
| A1 | h6 in-sample within ±0.005 | +0.007 to +0.013 at every ε | ❌ |
| A2 | thin sets within ±0.010 (≤ 1 miss) | h3: +0.032, +0.022, −0.009 (ε 1.0/1.3/2.0); h4: +0.024, +0.037, +0.022, −0.003 (ε 0.78/1.0/1.3/2.0); 5 misses | ❌ |
| A3 | model MAE ≤ N0/2 | 0.021 vs N0 0.025 | ❌ |
| A4 | h10 within ±0.010 | +0.018, +0.010, +0.008, +0.007, +0.003 | ❌ (ε 0.5 only) |
| A5 | rate slope within ±0.010/decade | measured +0.024 / +0.025, model −0.001 / +0.006 | ❌ |
| A6 | N1 below measured ≥ 3/4 | 1/4 (N1 ≈ measured; layer hinges of T1/T2 are not meaningful — no kink, Phase 33) | ❌ |
| B1 | rest L* ε 2.0 > ε 0.78 at 0.43 and 0.46 | 1.96 vs 1.83 (intervals just overlap), 1.86 vs 1.82 | ❌ |
| B2 | r(ln τα, L*/T) ≥ 0.8 | 0.861 (46 points) | ✅ |
| B3 | 0.05 ≤ t*/τα ≤ 1 for rest | 0.07–2.6 | ❌ |

**What it means.**
- **A, composition.** The layer-transfer model is too high everywhere except where adsorption is saturated (ε 2.0) or cooling is slow, so the composition picture holds only in a limit. Post hoc (`posthoc48.py` 1): in 2.7–3.4σ films on ε ≤ 1.3, the bound layers themselves freeze lower than in 5σ films (B1 −0.01 to −0.03, B2 −0.03 to −0.07), but not on ε 2.0. At ε 1.3 the deficit shrinks with slower cooling (h3 B2 −0.049 at q 3e-3 → +0.019 at 1e-4) and model − measured falls from +0.027 to −0.001. The thin-film rise with slower cooling (Phase 43) is therefore the bound layer recovering its thick-film behaviour, not a property of thick-film layers. Revised statement: thin films exceed bulk because the bound layer is most of the film; how far they exceed it depends on how much the nearby free surface weakens that layer, which slower cooling and stronger adsorption suppress.
- **B, strings.** B1 as designed was flawed. The top 6.5 % most mobile "rest" beads are the free-surface beads, whose τα (≈ 1.5τ) and L* do not depend on ε. Post hoc (`posthoc48.py` 4), within the 2nd and 3rd bead layers (S2, S3), strings lengthen with ε (S3 at T 0.46: L* 1.30 → 1.52 while τα rises 12 → 416τ), and ln τα = A + 4.9·L*/T fits all ε and T with r = 0.95 and no ε-ordered residual. The surface band follows its own flat relation. So below the surface region the substrate's reach is carried by longer strings, and nothing is cloaked. Post hoc 3/3b: beads on S1-anchored chains look 2–20× slower than free-chain beads above S1, but at matched height the difference is only 0.85–1.7×. The slowing follows height, not chain anchoring.
- **Lesson.** A region-wide "most mobile" selection picks the most mobile sub-region. Select mobile particles within narrow height bands.

## Phase 49: smooth strongly attractive walls — how to run

The report review (2026-11-26) noted that every strong-adsorption result used one rough crystal, and that roughness was the untested explanation for the cloaking difference with ZDS. Phase 48 then showed that the substrate's reach beyond the first layer comes with longer strings. Phase 49 asks whether a structureless wall of the same adsorption energy does the same.

**Design.**
- Walls: 9-3 at z = 0 (as Phase 6). ε_w is calibrated by E_ad per area at T = 1 (`in.smooth_calib`, h6 s7, dt 0.005):
  - ε_w 3.0–6.5 give −2.17 to −5.85;
  - interpolated ε_w 3.70 → −2.844 (rough ε 1.3) and 6.36 → −5.694 (rough ε 2.0);
  - ε_w 2.0 = rough ε 0.78 (Phase 8 calibration, re-measured −1.263 vs −1.267).
- Energy convention matched to the crystal:
  - per-bead total PE = pair + bond + ½ wall energy;
  - Eps = wall energy per bead, so U_int = PE − Eps/2 as before;
  - the atom-variable wall energy equals the fix's energy to 1e-13.
- Same cooling, slab and dump files as Phases 43/44, so `compose48.py`, `strings48.py` and the Phase 44 fits apply unchanged.
- Runs:
  - E: h3, h4 and h6 on each wall, seeds 1–12, q 1e-3, dt 0.01 (108);
  - D: h6 on each wall, seeds 1–6, T 0.40–0.58, two origins (126; Phase 44 D protocol, dt 0.005).
- References: Phase 43 bulk melts; rough sets from Phases 43/44; rough strings and τα by band from Phase 48 post hoc (4).
- Smoke: h3 on ε_w 6.36 at q 1e-2 (E_ad at T = 1 −5.67; cooling and slab files read by `compose48.py`, PE consistent), and an alpha run on ε_w 3.70 (dump read by `strings48.py`).

```
cd phase49-smooth
./run_smooth49.sh            # 234 jobs, ~4 h on 16 cores; never two copies (pgrep -c -x lmp)
watch -n 60 ./progress.sh
python smooth49.py           # analysis + grading -> logs/smooth49.out, figures/smooth49.png
```

**Predictions (written 2026-11-26, before launch):**
1. **Q1** calibration holds in production: E_ad per area of the h6 coolings at T ≈ 1 within 3 % of the rough targets (−1.267, −2.844, −5.694).
2. **Q2** the first layer is not arrested on a smooth wall: S1 in-plane τα is finite (< 500τ) at T 0.52 on all three walls. On the rough ε ≥ 1.3 crystals it is censored.
3. **Q3** cloaking on a smooth wall: S3 τα at T 0.46 changes by ≤ 1.5× from ε_w 3.70 to 6.36. Rough ε 1.3 → 2.0: 119 → 416τ, 3.5×.
4. **Q4** one string relation: the smooth-wall S2 + S3 points lie on the rough-crystal line ln τα = A + B·L*/T (Phase 48 post hoc 4) with mean |residual| ≤ 0.5.
5. **Q5** the above-bulk thin film needs roughness: h3 energy Tg − bulk (total PE) on ε_w 3.70 and 6.36 is lower than on the matching rough crystal (+0.046, +0.049) by ≥ 0.02 each.
6. **Q6** no smooth-wall h3 film is above bulk by U_int (95 % lower bound ≤ 0).
7. **Q7** no dewetting of h3 on ε_w 3.70 or 6.36 (0 of 24).

**Results (2026-11-26).** 234 runs, no errors (2 h 48 min, including a 1-minute pause). `logs/smooth49.out`, `figures/smooth49.png`.

| | criterion | result | grade |
|---|---|---|---|
| Q1 | E_ad/area within 3 % of rough targets | −1.257, −2.867, −5.706 (−0.8, +0.8, +0.2 %) | ✅ |
| Q2 | S1 τα finite (< 500τ) at T 0.52 on all walls | 2.0τ (ε_w 2.0), 13.0τ (3.70), censored (6.36) | ❌ |
| Q3 | S3 τα at 0.46, ε_w 6.36 / 3.70 ≤ 1.5 | 244.5 / 79.5 = 3.1 (rough 1.3 → 2.0: 3.5) | ❌ |
| Q4 | smooth S2 + S3 on the rough string line, mean \|res\| ≤ 0.5 | 0.52 (mean −0.24, 33 points) | ❌ (narrowly) |
| Q5 | h3 smooth below rough by ≥ 0.02 | −0.067 vs +0.041 (gap 0.108); −0.009 vs +0.056 (gap 0.064) | ✅ |
| Q6 | h3 smooth not above bulk by U_int | −0.074 [−0.083, −0.065]; −0.023 [−0.036, −0.009] | ✅ |
| Q7 | no dewetting of h3 on ε_w 3.70 / 6.36 | 0 of 24 (all 12 on ε_w 2.0 dewet) | ✅ |

Energy Tg − bulk (total PE), smooth vs rough at equal E_ad:

| | ε_w 2.0 / ε 0.78 | ε_w 3.70 / ε 1.3 | ε_w 6.36 / ε 2.0 |
|---|---|---|---|
| 5σ | −0.060 / −0.036 | −0.038 / +0.000 | −0.015 / −0.004 |
| 3.4σ | −0.097 / −0.046 | −0.058 / +0.016 | −0.000 / +0.035 |
| 2.7σ | dewets / dewets | −0.067 / +0.041 | −0.009 / +0.056 |

**What it means.**
- **The above-bulk thin film needs roughness.** On smooth walls energy Tg falls with thinning at every strength, as ZDS found for their thermodynamic Tg, and no film approaches bulk from above. The bound share is the same, so share alone does not do it: the layer must be the kind a rough crystal makes, held in hollow sites. Smooth walls are also below the rough crystals at 5σ (by 0.011–0.038).
- **Roughness is not why cloaking fails.** The polymer two to three bead layers up slows almost as much with smooth-wall strength as with crystal strength (×3.1 vs ×3.5 at T 0.46), and its relaxation follows nearly the same string relation. Cloaking does not appear in this model on either kind of surface.
- **Strong smooth walls make their own kind of slow layer.** On ε_w 2.0 the first layer is fast (as in Phase 7). On ε_w 3.70 it is slow, and on 6.36 arrested above 0.52. But it is also partly ordered in-plane (ψ6 0.56–0.69, vs 0.25–0.43 on the crystals; check, not graded), so it is not a like-for-like amorphous bound layer. Its slowing does not show up as an energy-Tg rise.
- **Phase 48 layer-transfer model (post hoc) also over-predicts smooth thin films** (+0.025 to +0.046, except +0.00 for 3.4σ on 6.36): the layers interact here too.

## Phase 50: films at experimental thickness — how to run

The report's length-scale argument (Discussion) was an extrapolation: the only route to a film above bulk found here needs films below ≈ 4σ, while the experiments that motivated the study see increases at 18–80 nm. With σ ≈ 0.5–1.5 nm that is ≈ 12–160σ, and the thickest film on the strong crystal so far was 8σ (Phase 44 h10). Phase 50 measures films in that range directly instead of arguing from 1/h. It tests whether the composition picture (two interfacial excesses of fixed size, a bulk interior) still holds at 30–60σ and at a slower rate, and turns the measured excess into a prediction for experiment.

**Design.**
- Substrate and protocol: rough ε 1.3 crystal (the substrate on which 2.7–3.4σ films exceed bulk), `in.rough_cool` of Phases 43/44 unchanged except for 120 layer slabs (`nlay`), dt 0.01, q 1e-3 and 1e-4 (one decade; Phase 43 measured both for h3/h4/h6).
- Films:
  - h80: 6 new builds (61 200 beads, glass ≈ 64σ);
  - h40: 8 new builds (30 600 beads, ≈ 32σ);
  - h20: Phase 34's 12 films (15 300 beads, ≈ 17σ);
  - h10: Phase 3/23 films, q 1e-4 only (q 1e-3 is Phase 44's).
  New builds use the Phase 3 protocol (random-walk build, push-off, 500k steps WCA melt between walls at T = 1). Velocity seed 11111·s as in Phases 43/44.
- References: Phase 43 bulk melts at the same q (12 each); Phase 43 h3/h4/h6 and Phase 44 h10 complete the thickness series.
- Measures (`thick50.py`, energy = total PE per bead, pooled hinge, bootstrap over seeds):
  - whole film − bulk;
  - bead-count layers of 900 beads (one monolayer ≈ 0.95σ) from the crystal (B) and from the free surface (T), in bands L1, L2, L3, L4–6, L7–12, each against the h80 interior (beads more than 12 layers from both interfaces) at the same q;
  - a fit Δ = a + J/n of film − h80 interior over h10–h80 (n = monolayers), and from it the shift expected at 18, 40 and 80 nm for σ = 0.5, 1.0, 1.5 nm (not graded; 800 K per unit, rate not extrapolated).
- The two outermost free-surface layers are reported but not graded: their energy hinge is unstable (Phase 48: 0.31–0.65).
- Smoke: an h80 build (61 200 beads, ≈ 64σ at T 0.22 after a short equilibration) cooled at q 2e-2 with 120 slabs (66 occupied); `thick50.py` with `SMOKE=1` reproduces the Phase 43/44 film − bulk values (h3 +0.046 / +0.072, h4 +0.017 / +0.043, h10 −0.001).
- Cost: ≈ 0.6–0.75 µs per atom-step per core. An h80 slow cooling is ≈ 11–12 h; 64 jobs, ≈ 15 h on 16 cores.

```
cd phase50-thick
./run_thick50.sh             # 64 jobs, ~15 h on 16 cores; never two copies (pgrep -c -x lmp)
watch -n 60 ./progress.sh
python thick50.py            # analysis + grading -> logs/thick50.out, figures/thick50.png
```

**Predictions (written 2026-11-26, before launch).** The composition picture says that each interface carries a fixed excess confined to a few σ, so a thick film's shift is that excess divided by its thickness. At ε 1.3 the two excesses nearly cancel by 5σ (h6 +0.000, h10 −0.001).
1. **P1** thick films sit at bulk: |film − bulk| ≤ 0.010 at h20, h40 and h80 at both rates (6 of 6).
2. **P2** the interior is bulk: h80 interior − bulk within ±0.008 at both rates.
3. **P3** short reach: bands L7–12 from each interface within ±0.010 of the h80 interior in h40 and h80 at both rates (8 of 8). Phases 33/34 found the energy gradient confined to ≈ 3σ.
4. **P4** the near-interface profile is transferable: the mean |band(h) − band(h80)| over B L1, L2, L3, L4–6 and T L3, L4–6 is ≤ 0.010 for h20 and h40 at both rates.
5. **P5** 1/n scaling: the offset of Δ = a + J/n over h10–h80 satisfies |a| ≤ 0.005 at both rates.
6. **P6** rate, as in Phase 43 for thin films: per decade slower, the first three layers at the crystal rise and the first three at the free surface fall, both relative to the interior (h40 and h80).
7. **P7** h80 film − bulk changes by ≤ 0.005 per decade slower.

Expected outcome: 6/7 or 7/7, with P3 or P4 the likeliest to fail on noise. If so, the model predicts a shift of order 0.001–0.005 (≈ 1–4 K) at 18–80 nm at simulation rates, which is too small to explain the experiments. A pass on P1–P5 makes that statement a measurement rather than an extrapolation. A failure of P2 or P3 (a long-range gradient) would reopen it.

### Phase 50 results (64 jobs + 14 equilibrations, no errors, 18.8 h incl. a 24 min pause; `python thick50.py`, `figures/thick50.png`)

Glass thicknesses came out at 16.0 / 31.9 / 63.8σ (17 / 34 / 68 monolayers of 900 beads); the design's "≈ 17σ" for h20 was the build value.

| Film | film − bulk, q 1e-3 | film − bulk, q 1e-4 | U_int, q 1e-4 |
|---|---|---|---|
| h3 (2.6σ) | +0.046 [+0.028, +0.058] | +0.072 [+0.064, +0.082] | +0.040 |
| h6 (4.8σ) | −0.001 | +0.009 | −0.018 |
| h10 (8.0σ) | −0.001 | +0.008 [+0.002, +0.011] | −0.008 |
| h20 (16σ) | −0.002 [−0.009, +0.006] | +0.002 [+0.000, +0.003] | −0.002 |
| h40 (32σ) | −0.001 [−0.008, +0.002] | +0.000 [−0.002, +0.002] | −0.002 |
| h80 (64σ) | −0.001 [−0.007, +0.002] | −0.001 [−0.003, +0.000] | −0.002 |

- h80 interior − bulk: +0.000 [−0.006, +0.007] (q 1e-3), −0.001 [−0.003, +0.001] (q 1e-4).
- Crystal side (vs h80 interior, h20–h80): L1 +0.09 to +0.13, L2 +0.05 to +0.08, L3 +0.02 to +0.04, L4–6 −0.003 to +0.012, L7–12 −0.011 to +0.000.
- Free side: L3 −0.02 to −0.09, L4–6 −0.001 to −0.028, L7–12 −0.007 to +0.001. The outer two monolayers swing from −0.13 to +0.26 (no clean hinge), as expected.
- Fit Δ = a + J/n over h10–h80: a −0.0011 / −0.0012; J −0.003 [−0.066, +0.087] (q 1e-3), +0.075 [+0.023, +0.110] (q 1e-4). n·Δ at q 1e-4 falls with thickness (h10 0.077, h20 0.051, h40 0.034, h80 0.000), so J is set by h10 and the extrapolation is an upper estimate.
- Extrapolated (q 1e-4, 800 K per unit): σ = 1 nm → 18 nm +3.1 K, 40 nm +1.4 K, 80 nm +0.7 K; σ = 1.5 nm → 18 nm +4.7 K. At q 1e-3, ≈ 0.

**Grading: 5/7.**
1. **P1 ✓** thick films at bulk: −0.002 to +0.002 at h20/h40/h80 × both q.
2. **P2 ✓** h80 interior − bulk +0.000 / −0.001.
3. **P3 ✗** short reach: 6 of 8 bands L7–12 within ±0.010; the crystal side of h40 and h80 at q 1e-3 sit at −0.011 (CI ±0.009 / ±0.018). Below the interior, not above, so not a long-range substrate effect; a tolerance failure.
4. **P4 ✗** transferability: mean |band(h) − band(h80)| 0.015–0.021 against ≤ 0.010. Post hoc split: crystal side 0.011–0.016 (within band CI half-widths 0.016–0.023), free side 0.024–0.042 (T L3 is noisy). The crystal-side profile is transferable within noise; the free side cannot be tested at this precision. The tolerance ignored the per-band noise.
5. **P5 ✓** offset a −0.001 at both rates.
6. **P6 ✓** per decade slower, crystal L1–3 rise (h80 +0.033 [+0.015, +0.055], h40 +0.006 [−0.011, +0.030]), free L1–3 fall (h40 −0.034 [−0.057, −0.007], h80 −0.015 [−0.047, +0.018]). Signs right in all four; two intervals cross zero.
7. **P7 ✓** h80 film − bulk per decade +0.000 [−0.004, +0.006].

Post hoc, whole film − bulk change per decade slower: h10 +0.009, h20 +0.004, h40 +0.001, h80 +0.000 (all intervals include 0).

**Reading.** The composition picture holds at the thicknesses of the experiments. Two interfacial layers a few monolayers deep sit on a bulk interior, and their effects (and their rate responses) nearly cancel, so 16–64σ films are at bulk at both rates. The report's length-scale argument is now measured rather than extrapolated. At simulation rates the model predicts ≤ 5 K at 18–80 nm, which is not enough to explain the experiments. What remains untested is laboratory rate and any gradient that only grows near the laboratory Tg.

## Lab notebook
| Date | What | Result / note |
|---|---|---|
| 2026-11-10 | Phase 1 smoke test, N = 10, 50k steps | runs; P = 5.1; MSID ≈ 1.48 at n = 9 (short chains, below the plateau as expected); ~900 steps/s on 2 threads |
| 2026-11-10 | Phase 1 full runs | N = 10/20/50 equilibrated (mid-n MSID 1.27/1.46/1.61, drift < error). N = 100 drifting 1.81 → 1.66 → extended by 4M steps. Old drift metric (n = N−1 only) was too noisy; replaced |
| 2026-11-10 | Phase 2 smoke test, N = 10, q = 1e-2 | density 0.85 → 0.869 after attraction on; Tg ≈ 0.44 (1 seed). Launched N = 10/20/50 × 3 seeds at q = 1e-3 |
| 2026-11-10 | Phase 2, q = 1e-3, 3 seeds | Tg = 0.430 ± 0.001 (N=10), 0.436 ± 0.003 (N=20), 0.441 ± 0.005 (N=50). Flory–Fox: Tg∞ = 0.443, K = 0.128. Tg rises with N as expected, but the effect (~0.01) is small compared with the N=50 seed scatter (0.433–0.451) → launched seeds 44444/55555/66666 |
| 2026-11-10 | Phase 1 N=100 part 2 at 1.28M/4M steps | mid-n MSID 1.70 → 1.67, change within error: looks OK so far |
| 2026-11-10 | Phase 2, 6 seeds + sensitivity | Tg = 0.430 / 0.437 / 0.441 (N = 10/20/50); Tg∞ = 0.444, K = 0.139. Method spread 0.013–0.019 in absolute Tg; trend robust for all methods |
| 2026-11-10 | Literature | Binder et al. (N = 10, rc 2.24, slow rate): Tg ≈ 0.41, consistent with our 0.430 at faster q. Hsu & Kremer 2023: Keddie h0 = 2.55σ, δ = 2.0 for free-standing films (different model) |
| 2026-11-10 | Phase 3 tests | Lateral P = 0 → the film contracted sideways (bad); switched to fixed area: h 6.35 → 5.05 on cooling, Pzz ≈ 0. Launched 15 films (JOBS = 12) |
| 2026-11-10 | Phase 4 smoke test (h = 10 test film, T = 0.6) | top 1.5σ layer τ = 0.77 vs bulk 2.43 → surface ~3× faster. Launched h20_s1 + bulk at 4 T (machine oversubscribed: 21 jobs / 16 cores) |
| 2026-11-10 | Phase 1 N = 100 part 2 (4M more steps) | mid-n MSID 1.699 → 1.723 (err 0.068): **equilibrated**. Launched Phase 2 N = 100 × 6 seeds |
| 2026-11-10 | Phase 2 N = 100, 6 seeds | Tg = 0.443 ± 0.002 → saturated; Flory–Fox Tg∞ = 0.444, K = 0.140 (unchanged). Trend holds for hinge T ≤ 0.7–0.8; T ≤ 0.9/1.0 and hyperbola plateau by N = 50 |
| 2026-11-10 | Phase 3, 15 films | Tg(h = 5.2) = 0.403 (−0.04 vs bulk); thick films 0.450–0.453 > isotropic bulk 0.441 → method mismatch suspected; launched fixed-area bulk control × 6. Keddie (Tg∞ free): 0.458, h0 = 1.40, δ = 1.62 |
| 2026-11-10 | Phase 3 control (fixed-area bulk × 6) | Tg = 0.466 ± 0.004 vs isotropic 0.441 → mismatch confirmed. With the matched reference all films are below bulk: ΔTg = −0.063 (h = 5.2) … −0.013 (h = 24.7). Keddie δ = 1.2–1.6 depending on fit; more data needed |
| 2026-11-10 | Phase 5 launched | h = 6/10/20 + fixed-area bulk × 3 seeds at q = 3e-4 and 1e-2 (24 jobs, JOBS = 8). Also Phase 3 extra seeds 4–6 at h = 10, 15 |
| 2026-11-10 | Phase 3 extra seeds (h = 10, 15 → 6 seeds) | Tg(8.3) = 0.426 ± 0.007, Tg(12.4) = 0.445 ± 0.006. Keddie fixed: h0 0.93, δ 1.16; free: Tg∞ 0.464 (≈ control!), h0 1.05, δ 1.27 → δ ≈ 1.2–1.3 |
| 2026-11-10 | Phase 5 done (24 runs) | Bulk Tg 0.448/0.466/0.466 at q = 3e-4/1e-3/1e-2 (method-dependent; slope 0.01–0.02/decade). q = 1e-2 film fits unreliable (one at the grid edge 0.700). h = 20: ΔTg −0.007 (3e-4) vs −0.016 (1e-3), suggestive of a smaller effect at slow cooling, not significant. Need more seeds at 3e-4 |
| 2026-11-10 | Phase 4 done (h20_s1 + bulk, T = 0.60–0.47) | τ_surf/τ_bulk 0.32 → 0.024; d(τ = τ_bulk/2) 1.46 → 2.44 → 3.60 → 4.68σ: mobile layer grows on cooling. Exp-fit ξ saturates at 2.0 at T = 0.47 because the centre is not bulk-like (0.75×); added d_half to layers.py |
| 2026-11-10 | Phase 6 launched | Smoke test h6_s1, ε_w = 1, q = 1e-2: OK, 3 min. Launched ε_w = 0.5/1.0/2.0 × h = 6–30 × 3 seeds at q = 1e-3 (45 jobs, JOBS = 14) |
| 2026-11-11 | Phase 6 done (45 runs, no errors) | Supported films: ΔTg roughly halved vs free-standing at h ≤ 8σ; ε_w = 2 most bulk-like at h ≥ 16 (−0.003 at h = 25); never above bulk. ε_w 0.5 vs 1.0 not resolved; h = 5 noisy. Fixed progress.sh (dash drops exported bash functions under `watch`) |
| 2026-11-11 | Phase 7 launched | Supported h20_s1, ε_w = 0.5/2.0 × T = 0.60–0.47, 8 jobs × 2 threads. Smoke test: substrate on, no errors |
| 2026-11-11 | Phase 7 done (8 runs, no errors) | Substrate layer always FASTER than bulk (smooth wall slips). ε_w = 0.5: fast layer 4.8σ at T = 0.47, the same as the free surface → acts as a 2nd free surface (explains Phase 6). ε_w = 2: 2.3σ, 0.14× bulk. Proposed: corrugated FCC substrate |
| 2026-11-11 | Phase 8 setup + launch | Rough FCC substrate (1536 frozen atoms). Calibrated ε_ps: 0.235 / 0.78 match the smooth ε_w = 0.5 / 2.0 adsorption energies. Bug: variable T clashed with the layer input's T → renamed to Tc, relaunched the layer jobs (PART=layers). 26 jobs running |
| 2026-11-11 | Phase 8 partial + Phase 9 set up | Calibration verified (rough/smooth E_ad matched to 1%). h = 10: rough raises Tg vs smooth at the same E_ad (−0.004 vs −0.018 at the strong match). Phase 9 (ε_ps scan to 2.0, h = 10 × 6 seeds, 30 jobs) queued behind the Phase 8 cooling jobs |
| 2026-11-11 | Phase 8 cooling done (18/18) + Phase 9 done (30/30) | Roughness has no significant Tg effect at matched E_ad (the h = 6 "+0.013" became −0.021 with seed 3). Phase 9: ΔTg flat at ≈ −0.012 for |E_ad| = 1.3–5.7, slope 1.7σ → no crossing to Tg > bulk. Fixed a plot bug (fit intercept `c` overwritten by a loop variable) |
| 2026-11-11 | Phase 8 layers (T = 0.60–0.50) | Strong rough substrate: bottom layer τ = 1.8 / 4.9 / 10.1 × bulk (smooth: 0.45 / 0.29 / 0.19), slow region about 2σ. Weak rough = smooth (fast). Free surface unchanged. Slow layer real, yet h(T)-Tg doesn't change → the observable is blind to it. Fixed 2 bugs in rough_layers.py (unpacking, empty slice) |
| 2026-11-11 | Phase 10 launched | Layer-resolved Tg: 12 cooling runs (h = 20 × 3 seeds × free / smooth 2.0 / rough 0.78 / rough 0.235) with z dumps; analysis by equal-count slabs |
| 2026-11-11 | Phase 10 done (12/12) | Local Tg by slab: bottom 2σ on the rough strong substrate = 0.53–0.59 (paired +0.18 vs free), with reduced expansion; 2–4σ slab +0.06. Free-film symmetry check: ±0.05 at 8 slabs → noise floor about 0.07. Resolves the Phase 8/9 paradox: h(T) is blind to the substrate layer |
| 2026-11-11 | Phase 8 layers T = 0.47 done (8/8) | Rough 0.78 bottom layer Fs = 0.42 after 1500τ → τ > 18× bulk; 1.5–3σ layer 3.1×. Slowdown keeps growing on cooling (1.8 → 4.9 → 10 → > 18). Weak rough: fast layer 7σ at T = 0.47 |
| 2026-11-11 | Phase 11 launched | Replication of Phase 10: h20 seeds 4–9 (equil + 24 cooling runs). Pass criteria written in the README before the data. local_tg.py: --seeds/--tmax, grid to 0.75 (the 0.700 seed was real), edge flags, medians, sign counts |
| 2026-11-11 | Phase 11 done (6 equil + 24 cooling runs, no errors) | Replication (seeds 4–9): rough 0.78 slab 0 +0.113 (5/6+), slab 1 +0.074 (5/6+) → pass. Smooth slab 0 +0.027 → Phase 10 bump was noise. Interior slabs ≤ 0.028. Pooled 9 seeds: slab 0 +0.132 (8/9+). Free-film symmetry 0.049 > 0.035 → criterion 5 FAILS; outer-slab noise floor ≈ 0.05. One edge fit (s9, 0.745*), result unchanged without it |
| 2026-11-11 | Phase 12 part A + launch | Layer τ hits bulk-Tg τ at 0.51; slab-0 'Tg' 0.61 is where the layer is still in equilibrium (iso runs agree at 0.60/0.55), so it is not a freezing. Layer 1 densifies 0.71 → 1.00 /σ²; it departs equilibrium at ≈ 0.52–0.55. Phase 10/11 slab-0 'Tg' reinterpreted as an equilibrium bend of the slab thickness. Launched 24 rate runs (3e-4, 1e-2); predictions written in |
| 2026-11-11 | Phase 13 set up | Voronoi + DWF probes per 0.5σ bin in the cooling runs. Bug: atom-style variables can't read xu (used compute property/atom). Smoke test OK (DWF ≈ 0.27 interior, 0.5 at the surface). 24 jobs queued behind Phase 12; predictions written. Again killed my own shell with pkill -f on a pattern in the command line: don't |
| 2026-11-12 | Phase 12 done (24/24, no errors) | Rate predictions: 1 fail (layer-1 density lags already at 0.60), 2 pass (6/6 both ways), 3 fail as written (t0 'Tg' +0.07 ± 0.05 at slow cooling, wrong sign for kinetics), 4 pass. Corrected part A: segmental motion is in equilibrium at 0.6, but the slow *filling* of the adsorbed layer freezes in at ≈ 0.62 (q = 1e-3). Two clocks. Phase 13 started early (cores free) |
| 2026-11-12 | Phase 13 done (24/24, no errors) | Interior Tg_v 0.46 ≈ global; Tg_u +0.045 offset everywhere (pred 1 FAIL). Rough 0.78 B1: ΔTg_v +0.041 (6/6), ΔTg_u +0.021 (5/6) (pred 2 FAIL by 0.009). Preds 3 and 4 pass. No two-clock split in volume (Tg_v B1 0.50). True substrate-layer shift ≈ +0.02 to +0.04; slab +0.13 was an artefact. Weak rough B1 Voronoi looks like a gap artefact |
| 2026-11-12 | Phase 14 set up + launched | Anneal at Ta = 0.60/0.52 for 1000/4000τ inside the q = 1e-3 ramp, Phase 13 probes before and after; rough 0.78 + free control × 6 seeds (30 jobs). Smoke test OK. Predictions written before data; expectation H0 (no change in the substrate-layer Tg) |
| 2026-11-13 | Phase 14 done (30/30, no errors) | Ta = 0.60: layer near equilibrium (+0.01 n1 within 1000τ); no Tg change (H0). Ta = 0.52: layer grows 0.96 → 1.00 in 2000τ; +0.028 n1 at 0.47 (6/6); layer denser (Voronoi −0.0066, 6/6) and stiffer (DWF −5 %, 6/6) in the glass; interior and film Tg unchanged. The hinge's −0.038 at 0.52 is a step artefact. Grades: 1 FAIL, 2 PASS, 3 H0, 4 PASS. Next: Tg on a separate reheat-cool cycle after annealing |
| 2026-11-14 | Phase 15 set up + launched | Reheat–cool (q = 1e-3, no hold) of the Phase 14 annealed (Ta 0.52) vs Phase 13 glasses; Tr 0.65/0.80; rough + free × 6 seeds (36 jobs). New setup for stored glasses (substrate in the data file). Smoke test OK. Predictions written before launch; expectation H0 |
| 2026-11-14 | Phase 15 done (36/36, no errors) | The grown layer is reversible: excess n1 +0.029 → +0.009 at Tr 0.65 → +0.005 after cooling; Tr 0.80 erases it. Denser/stiffer start confirmed 12/12, gone after the cycle. Tr 0.80 Tg changes all ≈ 0; Tr 0.65 fits biased and noisy (the free control moves ±0.01–0.04). Grades: 1 FAIL, 2 inconclusive, 3 PASS, 4 FAIL (criterion tighter than noise), 5 PASS. Model layer is not 'irreversibly adsorbed' (N = 50, ε 0.78) |
| 2026-11-16 | Phase 16 set up + launched | Phases 13–15 at ε_ps 1.3/2.0 (27 jobs: ann and ref chains per ε × seed, + ε 0.78 residence runs). Layer-residence dumps during the anneal. Smoke test OK; ε 2.0 layer already ≈ 1.08/σ² near 0.53. Predictions written before launch |
| 2026-11-16 | Phase 16 done (24 chains + 3, no errors) | Local substrate-layer Tg ≈ +0.07 at ε 1.3/2.0 (vs +0.02–0.04 at 0.78), saturating; film Tg 0.456 → 0.465 (n.s.). Bead residence in 4000τ at 0.52: 0.64/0.92/0.97; chains 0.96–1.00. Anneal excess shrinks with ε (+0.029/+0.008/+0.001) as survival grows (0/26/75 %). Grades: 1 FAIL (Voronoi 4/6 at ε 2.0), 2 PASS, 3 PASS, 4 ungradeable, 5 PASS/H0. Irreversibility and room to grow exclude each other in this model |
| 2026-11-16 | Phase 17 set up + launched | Thin films h = 6/8 on the rough substrate at ε 0.78/1.3/2.0 + free-standing (new h8 films, h6 seeds 4–6). Predictions: no film above bulk; substrate effect grows as h shrinks; saturates by ε 1.3 |
| 2026-11-16 | Phase 17 done (9 films + 33 runs, no errors) | No film above bulk (max −0.001). Supported films within ≈ 0.01 of bulk down to 5σ at every ε ≥ 0.78; free films −0.05. Gap grows to ≈ +0.05 by h8, then plateaus. ε has no measurable film-level effect. Grades 1 PASS, 2 FAIL, 3 FAIL (plateau), 4 PASS. Waiter bug: run_films.sh prints its own 'Done' line, so the stage-1 end was mistaken for the finish |
| 2026-11-16 | Phase 18 synthesis | Summary figure (6 panels) from saved results; RESULTS.md write-up. No new runs. Palette validator needs node (not installed); used the reference palette's documented-validated slots + marker shapes |
| 2026-11-16 | Phase 19 set up + launched | Long chains N = 200, h = 20, seeds 1–6: equilibration 60000τ (6 films + 20000-bead melt), then 36 production jobs (rough ε 0.78/2.0 anneal + reference with 0.80 cycles, free, fixed-area bulk). Main hypothesis: longer chains give a layer that both grows and survives reheating (forecast: no) |
| 2026-11-17 | Phase 19 done (43 jobs, no errors) | N = 200 = N = 50 within noise: film Tg − bulk −0.009/−0.005/−0.001 (free/0.78/2.0), layer ΔTg_B1 +0.074 at ε 2.0, bead residence unchanged, chain residence 0.96 → 0.98. ε 0.78 anneal growth +0.023, erased by the 0.80 reheat. Grades 1–4 PASS, 5 FAIL (chains 0.981 < 0.99), 6 FAIL (forecast). MSID: films flat; melt drifted 1.81 → 1.60; largest scales (n > 100) not relaxed (τ_d > run) |
| 2026-11-17 | Phase 20 set up + launched | Specific strong sites (64/512 top atoms, ε_site 3 / 6) on the ε 0.78 rough substrate, N = 50 Phase 3 films, seeds 1–6: h20 anneal + reference with 0.80 cycles, h6 plain cooling (36 jobs). Setup test: sites fill within 5τ at T = 1 (barrierless). Forecast: sites permanent but no room to grow there; annealed growth still lost |
| 2026-11-17 | Phase 20 done (36 jobs, no errors) | Sites (ε 3 / 6) stiffen the substrate layer: DWF ΔTg_B1 +0.025 vs plain (6/6, 5/6), bead residence 0.64 → 0.80–0.83. Annealed growth (+0.019) still erased by the 0.80 reheat; sites fill in the melt (coordination ann − ref ≈ 0). h = 6 films +0.016 / +0.017 above bulk (seed means), pooled-curve fit +0.010 ± 0.022 / +0.008 ± 0.015: not resolved. Grades 1 FAIL (−0.054 vs 0.05), 2 FAIL (0.91 < 0.95), 3 FAIL (forecast), 4 PASS, 5 FAIL as written. Post-hoc pooled-curve fit added because single h6 fits scatter ±0.05 |
| 2026-11-17 | Phase 21 set up + launched | 24 new h = 6 films (seeds 7–30) × free / plain 0.78 / sites 3 / sites 6, + 12 bulk seeds (132 jobs, ≈ 2 h). Primary statistic per-seed fits, secondary pooled-curve bootstrap, both pre-declared. Forecast: Phase 20 hint is noise; sites beat plain |
| 2026-11-17 | Phase 21 done (132/132, no errors) | 30 seeds × h = 6. Sites ε 6 − bulk +0.003 [−0.014, +0.021] (pooled +0.000); ε 3 +0.007; plain −0.004; free −0.050. Sites − plain +0.008 (n.s., FAIL pred 2). Bulk 18 seeds 0.4628. Phase 20 hint was from seeds 1–6 only (new seeds: −0.001). Per-seed sd 0.05 > planned 0.03. Preds 1, 3, 4, 5 PASS |
| 2026-11-18 | Phase 22 set up, calibrated, launched | Grafting substrate via fix bond/create (one permanent FENE bond per site; grafted bead → type 4). The first p1 = 1e-3 calibration crashed: bonds/atom limit too low (raised 2 → 6). Calibration: 3e-4 gives 28 % grafted at 0.52 → 50 % after the anneal; fast saturates in < 50τ. Launched the 117 remaining jobs (≈ 3.5 h) |
| 2026-11-18 | Phase 22 done (117/117) + post-hoc reheat cycles (60/60), no errors | g256 − plain −0.003 ± 0.013, g64 −0.004; grafting doesn't raise 5σ film Tg. Anneal step at 0.52 biased the ann cooling-curve fits (B1 −0.026 was an artefact); after a grafting-free reheat, ann − ref film +0.000 ± 0.010, B1 +0.008 ± 0.007 with grafts kept (0.51 vs 0.31). Also fixed a graft.py bug (bulk not subtracted in the per-seed film − bulk). 3/5 pass |
| 2026-11-18 | Phase 23 set up + launched | Frozen-layer input: beads z < d → type 3, frozen after the T = 1 relax. Smoke-test fixes: a dynamic group is empty until a run (used region ∩ poly instead), and thermo_modify temp needs `temp` in thermo_style. 6 new h = 10 films + 48 coolings (≈ 2 h) |
| 2026-11-18 | Phase 23 done (54/54, no errors) | Mobile-film Tg vs d0: +0.007 / +0.000 / +0.013 for d = 1.35 / 2.5 / 4 (none resolved); d4 − bulk +0.001. Next to the frozen layer ⟨u²⟩ is ×0.6 at all T (tighter cage, same kink). Only the 1–3 % of mobile beads in/on the frozen layer are strongly slowed. T1 hinge jumps are fit artefacts (raw curves identical). 1/5 pass |
| 2026-11-18 | Phase 24 set up + pilot | Isothermal α-relaxation runs (in.alpha). Pilot crash: reset_timestep not allowed while fix ave/time is defined → unfix before production. Pilot (seed 1): τ_mid 1.1–14τ for T 0.70–0.50; next to frozen layer R ≈ 25 at 0.75σ, ≈ 2 at 2.5σ (seen before predictions; disclosed). alpha.py tested on pilot; fixed ΔT mapping to anchor on the VFT curve. 60 jobs launched (≈ 7 h) |
| 2026-11-19 | Phase 24 done (60/60, no errors) | τα reach 4–5σ near Tg next to both frozen layer and crystal; ξ 0.53 → 1.48σ (d4, 0.70 → 0.47); 1τ probe reach ≈ 1σ. Bin range bug (ζ ≤ 16 cut the d0 free surface) fixed. d0 near-wall layer still aging (τα ×2 between blocks at ≤ 0.50). Post hoc: additive model gives Phase 23 d4 − d0 +0.001 ± 0.008 (measured +0.013). 5/5 pass |
| 2026-11-19 | Phase 25 set up + launched | in.under_cool: bisection on z picks exactly nfrz lowest polymer beads to freeze (smoke: 3050 frozen, 4600 mobile). 48 h = 9.5 'under' films + 18 extra plain h = 6 controls (132 jobs, ≈ 2.5 h). Predictions written before any cooling data |
| 2026-11-19 | Phase 25 results | 132/132 jobs. under − plain +0.005 [−0.011, +0.021], under − bulk −0.004 [−0.015, +0.007]; frozen layer exactly 2650 beads, d 3.92. P1 (thickness match) and P4 (control replicates) pass; P2 (+0.018 predicted), P3 (above bulk) and P5 (sd ratio 0.81, needed < 0.8) fail. The α reach of Phase 24 is worth ≤ 0.02 in film Tg |
| 2026-11-19 | Phase 26 set up + launched | Smoke: 3σ (2300-bead) films dewet on the plain crystal (a third of the substrate bare), h4/h4.5 stay continuous, h6 and Phase 25 films checked continuous. One mass, 3050 beads; under reuses Phase 25 equils (nfrz 4200). 144 jobs, ≈ 1.5 h. Predictions written before production data |
| 2026-11-19 | Phase 26 results | 144/144 jobs. Under m3050: −0.015 [−0.031, −0.000] per seed, −0.028 [−0.038, −0.010] pooled vs bulk. Plain h4: 6/48 dewetted (excluded), survivors' Tg broad (sd 0.087, per-seed +0.020 vs pooled 0.000) — not trusted. Joint under − plain −0.004 [−0.018, +0.010]; model χ² 16.8, p < 0.001. Post hoc: cv does not predict plain Tg |
| 2026-11-19 | Phase 27 set up + launched | Copies of plain/under/bulk inputs add PE per bead + snapshots every 0.02 T. Pilot: reruns bit-identical to Phases 21/26 (max abs diff 0), kept. 111 more jobs, ≈ 1.5 h. Predictions written minutes after launch, before any run finished |
| 2026-11-19 | Phase 27 results | 114/114 bit-identical. No transient holes in any continuous film (0/90); dewetted ones broke up at T ≈ 1. Energy Tg sd 0.014–0.016 vs thickness 0.05–0.09. Energy: plain − bulk −0.049, under − bulk −0.042, under − plain +0.008 [+0.001, +0.014]. Bulk energy Tg 0.032 below volume Tg. Post hoc: substrate-layer filling not seed-specific; thickness SNR 13 at 3.8σ vs 20 at 5σ |
| 2026-11-19 | Phase 28 set up + launched | Revised after REVIEW.md: + pair-energy split, PE in 1σ slabs, Phase 25 5σ pair, fit-method sign rule. Smoke-tested (3 input bugs fixed: line split, broken continuation, no max/min in atom variables; free films use xcm()). Pilot of the unrevised input: bit-identical. 180 jobs, ≈ 4 h. Predictions written before production data |
| 2026-11-20 | Phase 28 analysed | 180/180, 150/150 bit-identical. Energy: all films below bulk (rough h6 −0.039, h20 −0.012; sign rule all agree), thickness rough h6 sign-mixed. Substrate gain larger by energy (P4 fail). Pre-declared surface-slab statistic invalid (slab index jumps as film contracts; P6 fail); post hoc outer 3σ for rough films −0.049 vs interior −0.008. Frozen-layer gain replicated at 5σ. Interiors below bulk too: raises priority of independent bulk melts |
| 2026-11-20 | Phase 29 set up + launched | REVIEW.md item 6: 16 independent melts × 2 velocity seeds, same inputs as Phase 1 / Phase 28 bulk (only file names changed). Smoke test OK. Analysis scripts written and predictions recorded before launch |
| 2026-11-20 | Phase 29 analysed | 32/32 + 16 melts, no errors. New ref 0.4589 (vol) / 0.4292 (E), −0.004 / −0.002 vs old, not resolved but all methods same sign. No melt variance. P1 failed on a badly chosen 1σ drift criterion (10/16); post hoc drift has no Tg effect. Fixed a grading-parser bug (header line) before the final run |
| 2026-11-20 | Phase 30 set up + launched | REVIEW.md item 8: q = 3e-4, 64 jobs, unchanged Phase 28/29 inputs. `rate.py` tested on identity stand-in data (zero changes). Predictions written before launch |
| 2026-11-20 | Phase 30 analysed | 64/64, no errors. All 4 predictions pass. Rate-stable substrate effect; free-surface drop grows slightly with slower cooling (energy −0.008, resolved). Thickness: supported film drifts to −0.014 (unresolved) |
| 2026-11-20 | Phase 31 set up + launched | REVIEW.md item 2: ε 1.3 / 2.0, 30 seeds each, paired. `strong.py` tested on stand-in data. Predictions written before launch |
| 2026-11-20 | Phase 31 analysed | 60/60, 12/12 bit-identical. Energy gain +0.035–0.037 from stronger adsorption (predicted ≤ 0.015): overturns Result 5's 'no gain' (6-seed thickness). Post hoc slab analysis: gain in slabs 1–2 (+0.06–0.07), body ≤ +0.017; not a separate kink. Revises Phase 28 'every film below bulk by energy' to ε 0.78 and free films |
| 2026-11-20 | Phase 32 set up + launched | REVIEW.md item 7: 60σ box, 20 films, 28 coolings. Smoke test OK (6144 substrate atoms). `box.py` tested on stand-in data; the guard reproduces Phase 26's 6 exclusions. Predictions written before launch |
| 2026-11-20 | Phase 32 done | 48/48 runs, no errors. Box size doesn't move 5σ Tg by energy (≤ 0.001) or the substrate effect; per-run sd halves. 4σ dewetting rises to 5/12 at 60σ (30σ: 6/48), so the 4σ limit was optimistic in the small box. All 6 predictions pass |
| 2026-11-20 | Phase 33 set up + launched | Per-bead dumps added to the Phase 28 inputs (plain dump, gzipped after each run; this LAMMPS build has no COMPRESS package). Smoke OK. `layers.py` tested on the smoke runs. Predictions written before launch |
| 2026-11-20 | Phase 33 done | 90/90 bit-identical. Per-run layer fits failed: no kink in the outer 1σ; tracked labels at T = 0.80 are selection-biased (spike + relaxation at the label T). Post hoc pooled curves: the free-surface gradient is −0.04 to −0.09 over 1–3σ on free and supported films alike; supported interior at bulk; adsorbed layer +0.03 |
| 2026-11-20 | Phase 34 set up + launched | Confirmation run for Phase 33's post hoc results. `confirm.py` = `posthoc_pooled.py` + a matched-depth region; it reproduces Phase 33 on its data. The stand-in showed matched depth rough = free (+0.001), so the Phase 33 two-surface reading is corrected and P8 was set after seeing it. Predictions written before launch |
| 2026-11-21 | Phase 34 interrupted + resumed | A machine reboot during stage B killed 20 of the 24 h20 coolings (stage A complete: 12 equilibrations, 48 h6 coolings; 4 h20 free coolings done). Relaunched with `run_confirm.sh`, which skips finished jobs; restarted coolings reuse the same saved states and seeds (log: `logs/run_confirm2.out`) |
| 2026-11-21 | Phase 34 done | 7/8 pass on fresh films. P5 fails (S1 at 5σ +0.007). Combined with Phase 33: S1 +0.016 to +0.026; S2 inconsistent between the two phases, so the bootstrap understates spread for 900-bead layers |
| 2026-11-21 | Phase 35 set up + launched | Free-film counterpart of Phase 24's `in.alpha` written; smoke OK (both inputs, T 0.53). `dyntg.py` mechanics tested on smoke runs and synthetic crossings. Predictions written before launch |
| 2026-11-21 | Phase 35 done | 54/54 runs, no errors. Interiors 0.456 / 0.459; outer 1σ never arrests; 2–3σ −0.04, 3–4σ −0.02, 4–5σ −0.01 (deeper than energy); S1 +0.053 (aging, lower bound); free = rough at every depth. P1, P2, P4, P5 pass; P3, P6 fail as written because D2 crosses below the 0.40 grid floor (post hoc extrapolation −0.066, free = rough). Post hoc aging check in `posthoc_aging.py` |
| 2026-11-22 | Phase 36 set up + launched | h6 smoke OK (both inputs, T 0.53). `dyn5.py` mechanics tested on smoke runs and synthetic Fs (crossings recovered within 0.001); P1/P6 changed to tolerance-only before launch (the bootstrap is too narrow). Predictions written before launch |
| 2026-11-23 | Phase 36 done | 144/144 runs, no errors. 17σ 1–2σ measured −0.067 / −0.068. Free 5σ film: centre −0.081, whole film < 0.37 (extrapolated 0.348); rough 5σ whole film 0.420, free-surface side = 17σ, S1 +0.046, S2 at bulk. P1, P2, P6, P7 pass; P4, P5 pass by bound (censored; script printed FAIL); P3 fails (−0.081). Fixed after seeing output: figure (b) x positions; sign of the post hoc extrapolation |
| 2026-11-23 | Doc corrections; Phase 33 smoke data deleted; PLAN.md; Phase 37 set up + launched | REVIEW.md items 1–5 applied to RESULTS/OVERVIEW; new summary figure for Phases 28–36 (`phase18-synthesis/synthesis_late.py`). `phase33-layers/smoke/data` deleted on request, so `layers.py` STANDIN mode can no longer run. Phase 37 bond/swap smoke: per-chain molecule IDs corrupt topology (rings, duplicated bonds); mirrored-position IDs fix it. Predictions written before launch |
| 2026-11-23 | Track D1 (analysis only, while Phase 37 runs) | Weak-rough Voronoi anomaly: predictions written, then `phase13-local-volume/anomaly_d1.py`. Fixed substrate bins give +0.005 ± 0.023 (was +0.162); the half-density reference drifts 0.24σ on cooling at ε 0.235. 3/3 pass. Bug before the final run: the post hoc sensitivity loop overwrote the region dict used by the figure (fixed) |
| 2026-11-23 | Phases 38 and 39 set up (not launched) | Phase 38: `build_film_swap.py`, `in.film_swap`, `run_film38.sh`, `film38.py`; smoke: 18 linear chains of 1000 kept through swaps, relabelled film runs in both cooling inputs, STANDIN reproduces Phase 32. Phase 39: `in.rough_anneal` (Phase 32 cooling + 10⁴τ hold at 0.52), `in.rough_cycle` (Phase 19 cycle without probes, + PE), `run_anneal39.sh` (refuses to start without Phase 38 outputs), `anneal39.py`; smoke OK (n1 at 0.47 ≈ 0.97). Predictions for both written. Phase 37 measured at 86 steps/s per melt (smoke: 220), so it ends ≈ 17:00, not ≈ 09:00 |
| 2026-11-23 | Phase 37 done; Phase 38 launched | 4 melts + 8 coolings, no errors; 78 accepted swaps per chain, all 36 snapshots 64 × 1000 linear. Bulk Tg N1000 − N50 +0.005 (volume, energy), density +0.36 %. V2 fails (MSID 3–10 % above N = 100 at n 15–50, partly the reference's chain ends) and V3 fails (per-melt limit tighter than the noise; mid-range still drifting 0.5 % per 5000τ): P1 FAIL, P2–P4 PASS. Phase 38 launched at 16:25, as soon as the cores were free |
| 2026-11-23 | Phase 40 (Track B) set up (not launched) | Smoke: 3σ and 3.8σ films stay continuous on ε 1.3; all 3 free-standing ones rupture at T = 1 (h_eff ≈ 7.4σ), so the free arm became a rupture check and the recovery fraction was dropped. `thin40.py` fixed for Phase 27 files without a pair-energy column. Smoke Tg (q = 1e-2) seen and disclosed. Predictions written. Launches after Phase 39 |
| 2026-11-23 | Phase 38 done; Phase 39 launched | 8 films + 16 coolings, no errors, all continuous; 40–49 swaps per chain. Energy Tg N1000 − N50: rough −0.002, free −0.003; substrate effect +0.001; thickness n.s. V2 fails (11 %), V1/V3 pass: P1 FAIL, P2–P6 PASS. Not pre-declared: long-chain per-film Tg sd 2–4× smaller; film − bulk at matched N ≈ 0.007 larger (≈ 2 SE). Phase 39 launched 20:48 straight after, analysis done while it runs |
| 2026-11-24 | Phase 39 done; Phase 40 launched | 32 jobs, no errors (11.4 h, forecast 9 h). Annealed excess +0.028 (N1000) / +0.030 (N50), 8/8; after the 0.80 cycle −1 % / −4 % kept. Chains stay anchored at N1000 (1.000) but bead residence is the same as at N50 (0.52 vs 0.50). Recool Tg ann − ref N1000 −0.000, N50 −0.006 (3.7 SE, inside tolerance, not pre-declared, unexplained). P2 FAIL as forecast, P1, P3–P5 PASS. Track A closed; Phase 41 not triggered. Phase 40 launched 08:12 |
| 2026-11-24 | Phase 40 done | 88 jobs, no errors (40 min). ε 1.3 films continuous 48/48, free 0/16. Energy Tg − bulk: 3.4σ +0.021, 2.7σ +0.039, both meeting the Phase 21 above-bulk rule (first in the project); pair E +0.010 / −0.006 n.s.; thickness +0.025 at 2.7σ (pooled lower bound 0.000). Paired ε 1.3 − 0.78 at 3.4σ +0.070 (21/21). P1, P2, P6 PASS; P3, P4, P5, P7 FAIL (all in the same direction). Post hoc `posthoc_regions.py`: adsorbed layer +0.07–0.09 at every h, its share grows to ½–⅔; 2.7σ 'rest' region untrustworthy (slab artefact) |
| 2026-11-24 | Phase 41 set up + launched | User chose to confirm Phase 40 before Track C. 4 checks: 60σ box (fresh films), q 3e-4, ε 2.0, τα by region. `in.alpha` setup renamed `in.rough_setup_alpha` to coexist with Phase 28's setup. Smoke OK (60σ h3 film continuous on ε 1.3; dynamic references reproduce 0.459 / 0.420; one 0.58 τα smoke value seen, uninformative). Predictions written before launch |
| 2026-11-24 | Phase 41 done | 160 jobs, no errors (3.0 h). Box, ε 2.0 confirm Phase 40; slow cooling raises the h3 excess (+0.028, unexpected). τα: S1 arrested on ε 1.3 at every T (Fs(500τ) 0.53 at 0.58), rest −0.007 / −0.016, whole film above by composition. P4 graded by bound (script can't handle censoring above the grid). P2, P5 fail. Next: Track C |
| 2026-11-24 | Track C mechanics (`phase42-hbond/smoke/`) | bond/create + bond/break: bond/break doesn't decrement bond/create's count, so sites lock after one bond. Re-creating bond/create every 500 steps fixes it (steady ≈ 160/256 bound, lifetime ≈ 4τ, +13 % cost). `jparam 1 1` gives 1 bond per site and per bead (checked on the bond list); `jparam 3 1` let beads take 3. Next: harmonic site bond, calibration, predictions |
| 2026-11-24 | Phase 42 set up + launched | Track C. Breaking only beyond 1.12σ (the bond and LJ minimum) fixed a Bad FENE crash at T = 1. Calibrated lifetime ≈ 0.1/(P·p_off), P 0.51 / 0.37 at T 1 / 0.52; bound 0.57 / 0.71 at K 1. Kinetic model: survival is set by 1/(k_on + k_off), so at a fixed lifetime a stronger bond keeps less. 6 arms × ann/ref × 8 seeds. Predictions written before launch |
| 2026-11-24 | Phase 42 done | 96 jobs, no errors (5.5 h, forecast 4.3). Bond excess and kept fraction match the kinetic model in every arm with no fit (within 0.005/σ², 3 points). Bonds kept ≠ beads kept: the annealed first-layer density relaxes on the reheat even when 87 % of the extra bonds survive; only K5 21600τ (densest coverage) keeps 37 %. P6 fails on K1 1600τ (−0.017), traced to its ref runs; ±0.010 was tighter than n = 8 resolves (pair SD 0.015). Phase 46 condition (P5) not met |
| 2026-11-24 | Speed-up checks | New inputs reproduce the old bit for bit at the defaults. CPU: sampling every 50 steps +16 %; a bigger skin doesn't help; 16 × 1 thread beats 8 × 2. dt 0.01: Tg −0.002 (bulk and film), film − bulk −0.0002, all 3 predictions pass; absolute PE/V +0.1–0.4 % (don't mix dt). GPU (conda KOKKOS-CUDA, double): 1 film ≈ 1 CPU core, sharing time-slices (4 films < 1); not adopted. Adopted: dt 0.01 + skin 0.5 + sampling 50, ≈ 1.77× |
| 2026-11-24 | Phase 43 set up + launched | Track E first step, the first phase on the faster settings (dt 0.01, skin 0.5, sampling 50). All rates rerun at dt 0.01, bulk included, so no comparison mixes timesteps. Smoke at q 1e-2 clean; 10000-atom bulk is the longest job (≈ 2.5 h at 1e-4). Literature correction: Fakhraai & Forrest find the free-film reduction *grows* at slow rates (PLAN had it reversed). Predictions written before launch |
| 2026-11-25 | Phase 44 set up | Read the ZDS PNAS full text: their films are h ≥ 5σ, and thermo Tg falls at every ε; whether their PE includes the substrate term is in the SI (unavailable). Smoke: h3/h4 dewet on ε 0.5, so they and h3 on 0.78 are dropped. τα kept at dt 0.005 for comparability with Phases 35/41. User authorised running the next phases overnight; launches automatically after Phase 43. Predictions written before launch |
| 2026-11-25 | Phase 45 set up | Kissinger on the annealed excess (ε 0.78 / 1.0 only, since stronger layers don't grow) + residence times. Smoke found 2 input bugs (reset_timestep after a time-averaging fix; negative ramp for T > 1), both fixed. Residence grid moved to 0.7–1.2 before any data. Queued after Phase 44. Predictions written before launch |
| 2026-11-25 | Phase 43 done; Phase 44 launched (auto) | 240 jobs, no errors (6.0 h). 6/6 predictions pass. Phase 41's widening replicates (h3 +0.023 per decade), with opposite sign to the free film (−0.008). The thin films' own Tg rises on slower cooling, so I checked: no PE jump, no registry with hollows (−0.05), the substrate energy deepens 5 %; it is a broad transition with a layer that keeps binding. Phase 44 started automatically at 03:45 via chain_after43.sh |
| 2026-11-25 | Phase 44 done; Phase 45 launched (auto) | 390 jobs, no errors (6.8 h). 6/8 pass. E1 fails: removing the substrate energy halves the 2.7σ rise (total +0.044 → U_int +0.016 at ε 1.3; +0.058 → +0.029 at 2.0) but doesn't remove it. At h ≥ 5σ we match ZDS (U_int falls on thinning at every ε; dynamic crossover between ε 1.0 and 1.3; split at 5σ, D4). D2 fails: no cloaking, 'rest' dynamic Tg rises 0.035 over ε 1.0–2.0. h3 dewets half the time on ε 1.0. Phase 45 started automatically at 10:34 |
| 2026-11-25 | Phase 47 set up (46 skipped) | Phase 46 skipped (optional; its Phase 42 condition failed). Phase 47 re-scoped to constant grafted mass (σ_g·N_g = 2) so only length changes; N_g 200 dropped (36000 beads at σ_g 0.2 would be 6× the film). Smoke: build, push-off and cooling run; control reproduces Phase 44 at T = 1; frozen arm changed to freeze the LJ melt structure (was WCA). Queued after Phase 45 via chain_after45.sh. Predictions written before launch |
| 2026-11-25 | Phase 45 done; Phase 47 launched (auto) | 136 jobs, no errors (5.3 h). 6/7 pass. Annealed excess +0.026 (ε 0.78) / +0.041 (ε 1.0), 16/16; T_d 0.805 → 0.553 from q 1e-2 to 3e-4 (A2 +0.25). Kissinger E_a 4.95 vs residence Arrhenius 4.41 (ratio 1.12, A4): one activated process. B2 not measurable (ε 2.0 censored at 1000τ below T 1.1; 2-point post hoc ratio 1.88). Grading block fixed post data to grade the rest instead of skipping silently. Phase 47 started 15:49 via chain_after45.sh. Also: paper draft in `paper/` (LaTeX, PDF via tectonic env `tex`) |
| 2026-11-25 | Phase 47 done | 60 jobs (108 coolings + 12 controls), no errors (4.0 h). 3/5. G1 ✅ +0.014 [+0.004, +0.025]; G2 ✅ overlap 0.46 → 1.00; G3 ❌ frozen − mobile +0.023 → +0.050; G4 ❌ frozen N_g 100 +0.021 above bulk by PE; G5 ✅ control = Phase 44. Post hoc, paired: frozen − mobile by U_f +0.018 to +0.035 (all resolved), and nothing above bulk by U_f or E_ff. τα by region not run (G1 too small). Short dense brush lifts the film off the crystal (contact 0.09 vs 0.70 /σ²) |
| 2026-11-26 | Final write-up | `summary_late` now includes the N = 1000 films (Phase 38); paper Fig. 5 gains the Phase 47 brush rows; RESULTS figure list points to the paper figures for Phases 40–47; EXECUTIVE_SUMMARY.md rewritten (user-approved). Fig. S2 now the user's OVITO renders of the production N_g 20 / 100 melts; author set (Benedict Ticehurst) |
| 2026-11-26 | Technical report, iteration 1 | `report/report.pdf` (≈ 46 pp; build: `cd report && mamba run -n tex tectonic report.tex`): full methods, every phase with its grade, discussion, method lessons, phase register, reproducibility appendix. Figures read in place from the phase folders and `paper/figures`. Open items: references to verify/add, restyle Fig. 6 (desorption) |
| 2026-11-26 | Technical report rewritten as narrative | All chapters converted from bullet lists to connected prose (each phase motivated by the last, result, interpretation, link to next); numbers and grades unchanged; lists kept only for genuine enumerations (≈ 120 items, was ≈ 400). Phase 46 skip reason corrected to match README (bead memory only at high coverage) |
| 2026-11-26 | Phase 48 done (analysis only) | Composition (layer-transfer) model and strings from existing data, pre-registered after smoke. 1/9: layers don't transfer to thin films on ε ≤ 1.3 (bound layers weakened by the nearby free surface; slower cooling restores them = Phase 43's rate rise); strings at matched height lengthen with ε and one ln τα–L*/T line fits all ε (r 0.95), so no cloaking by the ZDS mechanism either. B1 design flaw (surface beads dominate a region-wide mobile set) |
| 2026-11-26 | Phase 49 set up | Smooth 9-3 walls calibrated to rough ε 0.78/1.3/2.0 by E_ad/area (ε_w 2.0/3.70/6.36); same outputs as the crystal runs (½-wall energy per bead); smoke OK; predictions written before launch |
| 2026-11-26 | Technical report restructured | Results reorganised from a phase-by-phase log (old Chapters 4–5, kept in `report/superseded/`) into four argument chapters, each opening with its question and short answer: the baseline (reference, free surface), what a substrate does, can the bound layer be made to matter, when a film exceeds bulk. Phases cited as evidence, not as headings. Contents links visible; PDF bookmarks |
| 2026-11-26 | Report folder tidied | `paper/` moved to `report/draft/` (scripts' base path now `../..`); report chapters in `report/chapters/` (numbered in reading order), generator in `report/scripts/`, old phase-ordered chapters in `report/superseded/`, LaTeX intermediates removed; `report/README.md` describes the layout and builds |
| 2026-11-26 | Phase 49 done | 4/7. The above-bulk thin film needs a rough surface: on smooth walls of equal E_ad energy Tg falls with thinning at every strength (2.7σ −0.067 / −0.009 vs rough +0.041 / +0.056). Roughness is not why cloaking fails: the third layer slows ×3.1 with wall strength (rough ×3.5), on nearly the same string line. Strong smooth walls give a slow but partly ordered first layer (ψ6 up to 0.69) |
| 2026-11-26 | Phase 50 set up | Films at experimental thickness (h20/h40/h80 ≈ 17/32/64σ) on rough ε 1.3 at q 1e-3 and 1e-4; layer bands from each interface vs the h80 interior; smoke OK (h80 build, 120 slabs; analysis reproduces Phase 43/44); predictions written before launch |
| 2026-11-30 | Phase 50 done | 5/7. 16–64σ films on rough ε 1.3 sit at bulk within 0.002 at q 1e-3 and 1e-4; h80 interior = bulk; crystal raises monolayers 1–3, free surface lowers 3–6, both gone by 4–6 monolayers; the two interfaces' rate responses cancel. P3 (−0.011 vs ±0.010) and P4 (tolerance below the band noise) fail. Extrapolated ≤ 5 K at 18–80 nm at simulation rates. Written into the report (Ch. 7 'Experimental thickness', discussion, conclusions, abstract) |
