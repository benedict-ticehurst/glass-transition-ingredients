# Project 06 — what happened, and why

A plain-language walk through Phases 1–37 of the thin-film Tg project: what each phase did, why it was
the next thing to do, what it found, and what it changed. Numbers, run commands and per-seed tables are in
`README.md`; this file is the story. All quantities are in Lennard-Jones units (Tg_bulk ≈ 0.47; σ ≈ 1 nm
and ΔTg × 800 K ≈ kelvin for polystyrene, as a rough guide only).

---

## The question

Thin polystyrene films can have a glass transition far below bulk (tens of kelvin, Forrest et al. 1996).
The usual explanation is a **mobile surface layer** — a skin at the free surface that stays liquid-like
below bulk Tg. Open questions: how thick is it, does it depend on cooling rate, and what happens on the
*other* side of a film, where it sits on a substrate? Some substrates (e.g. P2VP on silica) are reported to
*raise* Tg. This project tries to answer these in the simplest polymer model there is.

**Model:** Kremer–Grest bead-spring chains (N = 50 beads, unentangled), LJ attraction so a film can hold a
free surface. Everything is cooled at a constant rate q (mostly 1e-3 per τ) from T = 1.0 to 0.2, and Tg is
the kink ("hinge fit") in volume or thickness vs T.

---

## Part 1 — Build the tools and a trustworthy reference (Phases 1–3)

**Phase 1: equilibrate bulk melts (N = 10–100).**
*Why:* every later result inherits the starting structure; a non-equilibrated melt gives wrong chain sizes
and slow drifts that look like physics. *Check:* chain internal distances ⟨R²(n)⟩/n reach a plateau and stop
changing. N = 100 needed a second, longer run. ✅

**Phase 2: bulk Tg vs chain length.**
*Why:* to validate the cooling protocol against literature before touching films. *Result:* Tg rises from
0.430 (N = 10) to 0.443 (N = 100) and saturates (Flory–Fox Tg∞ = 0.444). The *analysis* choice moves absolute
Tg by ±0.01–0.02, but trends are robust → rule from here on: **compare like with like, same method.**

**Phase 3: free-standing films, h ≈ 5–25σ.**
*Why:* the headline experiment. *What went wrong first:* letting the film's sides relax (lateral P = 0) made
surface tension shrink the box and double the thickness — so the area was fixed instead. Then thick films came
out *above* the ordinary bulk Tg, which made no sense until I measured bulk **under the same fixed-area
constraint**: 0.466 instead of 0.441. *Result:* against the matched reference, every film is below bulk and the
drop shrinks with thickness (−0.063 at 5σ → −0.013 at 25σ), Keddie exponent δ ≈ 1.2–1.3.
*Lesson that shaped everything after:* **the reference must be measured the same way as the sample.**

## Part 2 — Is there really a mobile surface layer? (Phases 4–5)

**Phase 4: relaxation time layer by layer (film h ≈ 16.5σ, T = 0.60–0.47).**
*Why:* Phase 3 only shows *that* Tg drops; this tests the proposed *mechanism*. *Result:* yes. The surface
layer is 3× faster than bulk at T = 0.60 and 40× faster at 0.47, and the mobile region grows from 1.5σ to 4.7σ
on cooling. At 0.47 even the film centre is not bulk-like — which is why a 16σ film still has a lower Tg.

**Phase 5: does the Tg drop depend on cooling rate?**
*Why:* if the surface effect is partly kinetic, slower cooling should shrink it. *Result:* bulk Tg moves
≈ 0.01–0.02 per decade of rate (as in project 05); films at the slow rate look slightly *less* suppressed, but
only at ~2σ. The fastest rate (1e-2) gives film fits too noisy to use — recorded as "unmeasured", not as a
result.

## Part 3 — Put the film on a substrate (Phases 6–9)

**Phase 6: films on a smooth attractive wall (three strengths).**
*Why:* real films sit on something; the question is whether a sticky substrate can cancel or reverse the
free-surface drop. *Result:* the substrate removes half or more of the drop in thin films (one free surface
instead of two), and the strongest wall gives near-bulk Tg in thick films — but **never above bulk**.

**Phase 7: dynamics next to the smooth wall.**
*Why:* I expected a *slow* adsorbed layer to explain Phase 6. *Result:* wrong — the layer next to the wall is
always *faster* than bulk. A weak wall behaves like a second free surface. *Diagnosis:* a mathematically flat
wall has no lateral friction; beads slide along it.

**Phase 8: an atomically rough substrate (frozen FCC crystal), same adsorption energy.**
*Why:* to remove the "slippery wall" artefact while keeping the adsorption strength identical (calibrated to
1%). *Result:* the strong rough substrate does create a genuinely **slow** layer (2× bulk at 0.60, >18× at
0.47, about 2σ thick); the weak one is still fast. **But the film Tg didn't move.** That was the paradox: a
real slow layer, no Tg effect.

**Phase 9: scan adsorption strength upward (4.5× range).**
*Why:* maybe the substrate just needs to be stronger to win. *Result:* no. ΔTg is flat at ≈ −0.01; the free
surface sets a floor. In this model a substrate can cancel its own fast layer but not the free surface's.

## Part 4 — Look inside the film (Phases 10–16)

**Phase 10: a Tg for each layer.**
*Why:* the film-thickness Tg is dominated by the free surface (it expands most), so it might be blind to the
substrate layer. I split each film into 8 slabs of equal bead count and fit a Tg to each slab's thickness.
*Result:* the bottom slab on the strong rough substrate showed a "local Tg" ≈ 0.61, far above bulk (+0.15),
which seemed to resolve the paradox. It rested on 3 seeds.

**Phase 11: replicate with 6 fresh seeds, pass criteria written down first.**
*Why:* earlier phases twice produced 3-seed "effects" that vanished with more seeds. *Result:* the bottom-slab
bend replicated (+0.11, 5/6 seeds; +0.13 pooled), the smooth-wall bump turned out to be noise, and one of the
five criteria (free-film symmetry) failed, setting the noise floor at ≈ 0.05.

**Phase 12: is that 0.61 a real glass transition?**
*Why:* a replicated number is not the same as a correctly interpreted one. Phase 8 had measured how fast that
layer moves, so the two could be cross-checked. *Result:* they don't fit.
- At T = 0.61 the layer relaxes in ≈ 3τ while the cooling spends 10τ per 0.01 step — it cannot be frozen there.
- Long isothermal runs of the same film agree with the cooling run at 0.60 and 0.55: the layer **is in
  equilibrium** where its "Tg" was supposed to be.
- What actually happens: the first bead layer packs **40 % denser** on cooling and beads settle into the
  crystal's hollow sites. The slab thickness (an equal-count slab, so its size depends on how many beads fit
  in the first layer) tracks that packing, not the volume — so its "Tg" was never a clean measurement.
- **Cooling-rate test** (same films cooled 3.3× slower and 10× faster, 4 predictions written beforehand,
  2 passed, 2 failed). It corrected my first reading:
  - Bead-scale motion in that layer *is* in equilibrium at 0.6.
  - But the **filling** of the first layer — how many beads end up in it — is a far slower process. At the
    standard rate it falls behind equilibrium from ≈ 0.62 downward; cooled 10× faster it never keeps up,
    even at T = 0.95; cooled slower it keeps filling to lower T (+3.5 % denser at the end, 6/6 seeds).
  - So there *is* a genuine freezing near 0.6 at the substrate — but it is the arrest of adsorbed-layer
    **growth**, a second, slower clock, not the ordinary glass transition. This is the simulation cousin of
    the slowly growing "irreversibly adsorbed layer" that experiments link to Tg shifts in supported films.
  - The slab-thickness "Tg" did not behave like a kinetic Tg (it went *up* at slower cooling, though not
    significantly) — further reason to drop it as an observable.

**Phase 13: measure local Tg properly, two independent ways.**
*Why:* after Phase 12 the slab number could not be trusted, so local Tg was measured per 0.5σ height bin with
two per-bead quantities: the Voronoi volume (how much space each bead takes) and the Debye–Waller factor (how far
a bead rattles in its cage). *Result:* both agree that the strong rough substrate raises the local Tg of its
first ~1.5σ by only **+0.02 to +0.04** (6/6 and 5/6 seeds). That matches the Phase 12 dynamics estimate. The
earlier +0.13 to +0.15 was a counting artefact. Fast layers (free surfaces, smooth wall, weak rough) show the
expected lower local Tg. The expected volume "freeze at 0.6" did not appear: the filling arrest changes how many
beads are in the layer, not their volume. Two of four predictions passed. One failure was informative: the
rattling measure kinks 0.045 above the true Tg everywhere, so it is good for comparisons but not for absolute values.

**Phase 14: anneal to grow the adsorbed layer.**
*Why:* in experiments, holding a supported film above Tg grows an irreversibly adsorbed layer, and Tg shifts
with it. Phase 12 showed our layer fills on a slow clock, so the hold should let it fill. *Result:*
- Holding at 0.60 does almost nothing: the layer there is only about 1 % short of equilibrium.
- Holding at 0.52 (about 0.05 above bulk Tg) grows it clearly: from 0.96 to 1.00 beads/σ² over ≈ 2000τ, with
  +3 % left after cooling (6/6 seeds).
- That grown layer is denser and about 5 % stiffer in the glass (6/6), while the film interior and the film Tg
  are unchanged.
- The kink fit at 0.52 reported a *lower* layer Tg. That turned out to be a fitting artefact of the step
  the hold puts into the cooling curve, and was caught by looking at the curves themselves.
- Three of four predictions passed. The failure: the effect appears at 0.52, not at 0.60 where I predicted it.

**Phase 15: reheat and cool again, as experiments do.**
*Why:* Phase 14 couldn't read a Tg off a run with a hold inside it. Experiments anneal first, then measure Tg
on a separate scan. So the annealed and unannealed glasses were heated to 0.65 or 0.80 and cooled straight back.
*Result:*
- The extra layer filling did **not survive**: about 80 % was gone after a brief trip to 0.65, and all of it
  after 0.80.
- With it went the denser, stiffer layer, and no Tg changed.
- So in this model the adsorbed layer is reversible. Unlike real "irreversibly adsorbed" layers of long,
  entangled chains, our short chains with moderate stickiness come off again within a few hundred τ.
- Two of five predictions passed. Both clear failures came from my assumptions: that the layer would
  persist, and that a 0.65 turnaround gives Tg fits precise to 0.01. It doesn't, so those fits were set aside.

**Phase 16: make the layer stick — stronger adsorption.**
*Why:* Phase 15 showed our adsorbed layer comes off again, unlike the irreversibly adsorbed layers of
experiments, which come from strong, many-contact adsorption. So the substrate attraction was raised from
ε = 0.78 to 1.3 and 2.0 (the Phase 9 values) and the whole sequence rerun: plain cooling, annealing at 0.52
while tracking which beads and chains stay in the layer, and a reheat to 0.80. *Result:*
- **The substrate layer gets slower.** Its local Tg rises to about +0.07 above the interior in both probes,
  two to three times the ε = 0.78 value. It saturates by ε ≈ 1.3, when the first layer is full. The film Tg
  creeps up to the bulk value (not significant), but still not above it.
- **It also becomes irreversible.** Over 4000τ near Tg, 97 % of layer beads stay put at ε = 2.0, against 64 %
  at 0.78. Chains stay anchored at every strength; what changes is whether their beads keep exchanging.
- **But then annealing has nothing to add.** At ε = 2.0 ordinary cooling already fills the layer, so
  annealing grows it by only 0.4 %. The more sticky the substrate, the more of the growth survives reheating
  (0 → 26 → 75 %), and the less growth there is to keep.
- In this model the two ingredients of the experimental effect, room to grow and permanence, exclude each
  other, so annealing cannot shift Tg at any adsorption strength. Experiments presumably escape this through
  long, entangled chains that keep adding contacts over hours. Our short chains don't have that process.
- Three predictions passed and one was ungradeable, as planned when there's nothing to survive. One failed
  narrowly: the volume probe at ε = 2.0 had 4/6 seeds positive instead of 5/6.

## Part 5 — Can anything push a film above bulk? (Phases 17–18)

**Phase 17: thin films on the strong substrate.**
*Why:* Phase 16 gave the substrate a layer about +0.07 slower than the film interior, too thin a share of a
20σ film to matter. In thinner films (6σ and 8σ) it is a larger share, but so is the fast free-surface
layer. Whichever wins decides whether this model can ever produce a film Tg above bulk. *Result:*
- **No film goes above bulk,** at any thickness (5–17σ) or adsorption strength. The highest is 0.001 below bulk.
- **Any sticky rough substrate brings a supported film back to bulk,** within about 0.01, even at 5σ, where a
  free-standing film of the same thickness is 0.05 below.
- **Adsorption strength beyond 0.78 makes no measurable difference** to the film Tg.
- The slow substrate layer *compensates* for the fast free surface on the other side; it never *overshoots*.
- Two of four predictions passed. The two failures: I expected the strong-versus-moderate difference to grow
  in thin films (it doesn't), and the supported-versus-free gap to keep growing as films thin (it plateaus
  near +0.05 below 8σ).

**Phase 18: put it together.**
*Why:* with Phase 17 the substrate question is answered: no film above bulk. So no new simulations; one
summary figure built from the saved results (`phase18-synthesis/figures/summary.png`) and a standalone
write-up of the whole project (`RESULTS.md`), for anyone who wasn't following phase by phase.

## Part 6 — The last candidates: longer chains, specific bonds, and a closer look (Phases 19–37)

**Phase 19: does chain length change the answer?**
*Why:* every result so far used short, unentangled chains (N = 50). The adsorbed layer could either grow when
annealed (moderate stickiness) or keep its contacts after reheating (strong stickiness), never both, and no film
went above bulk. The obvious missing ingredient is long chains: a chain stuck to the substrate at many points
might hold on to new contacts, which is how experiments explain annealing effects in supported films.
*What:* the same h = 20 films, substrates (ε 0.78 and 2.0), anneal and reheat tests as Phases 13–16, but with
N = 200 chains (about 2–3 entanglement lengths), plus a matching bulk reference. These need much longer
equilibration (60000τ, about 12× the short-chain films), so the phase takes most of a day.
*Expectation (written beforehand):* film Tg and the local layer Tg won't change; whole chains will stay
adsorbed more, but individual beads won't, so the annealed growth will still be lost on reheating.
*Result:* exactly that. With 4× longer chains, the film Tg, the slow substrate layer (+0.07 at strong
adsorption) and the bulk Tg all match N = 50 within ≈ 0.006. Whole chains stay stuck a bit more (98 % vs 96 %),
but the beads in the first layer swap just as often. Annealing still adds about 2 % more beads to the first
layer, and a short reheat still removes all of them. Long chains, at least up to ≈ 2–3 entanglement lengths,
are not the missing ingredient. One caveat: the very largest chain scales were not fully relaxed in the time
available, which doesn't affect these local measurements.

**Phase 20: what about a few really strong bonds?**
*Why:* Phases 16 and 19 point to one thing: the adsorbed layer is made of individual bead contacts, and contacts
gained by annealing are weak ones, so they don't last. Real polymers that end up above bulk Tg on silica
make a few strong, specific bonds (hydrogen bonds) among many weak contacts. Phase 20 builds that: one
substrate atom in eight becomes a "site" 4–8× stickier than the rest.
*What:* the same films and tests as Phase 16 (anneal, reheat, local Tg) on the site substrate, plus very thin (h = 6) films.
*Expectation (written beforehand):* the sites fill immediately, even in the melt (a quick test confirmed this),
so annealing can't add anything there; the growth still happens at the weak contacts and is still lost on
reheating. The strong sites might stiffen the layer a little; no film above bulk.
*Result:* mostly as expected. The sites made the layer next to the substrate stiffer (local Tg about +0.025
higher than on the plain substrate) and its beads stay put longer. But annealing still only added weak
contacts, and a reheat still removed them. The surprise is the thinnest (5σ) films. On the site substrates
they came out slightly *above* bulk on average (+0.016), the first time in the project, but each 5σ film's Tg
is uncertain by about ±0.03, so with 6 seeds this is within noise (+0.008 ± 0.015 from a pooled fit). It
counts as a hint, not a result.

**Phase 21: is that thin-film hint real?**
*Why:* Phase 20's thinnest films sat slightly above bulk on average, but 5σ films are so noisy that six seeds
can't tell. This was cheap to settle: 30 seeds of each 5σ film (free-standing, plain substrate, both site
substrates) plus 18 bulk runs. The rule for calling something "above bulk" was fixed beforehand: both fitting
methods must exclude zero.
*Expectation (written beforehand):* the hint was noise, and the site substrates beat the plain one but stay at bulk.
*What happened:* the hint was noise. With 30 seeds the site films sit at +0.003 (ε 6) and +0.007 (ε 3) relative
to bulk, both ± about 0.01 and consistent with zero by both methods. The +0.017 in Phase 20 came entirely from
the first six seeds; the 24 new ones average −0.001. The plain substrate gives −0.004 and free films −0.050,
reproducing Phase 17. The one surprise was the other way round. At film level, the sites did *not* measurably beat the plain
substrate (+0.008, not resolved): their stiffer first layer is too thin to show in a 5σ film. Each 5σ film's Tg
also turned out noisier than assumed (±0.05), so the final precision is ±0.01 rather than ±0.005, still enough
to rule out the effect Phase 20 suggested.

**Phase 22: what if the adsorbed layer could grow *and* stay?**
*Why:* every adsorption we tried so far was physical: beads stick, but can always leave. Phase 16 showed the catch:
a layer that annealing can grow is one whose beads leave again on reheating, and a layer whose beads stay is
already full. Experiments that see annealing raise Tg usually invoke *irreversible* adsorption. So this phase
builds it directly. Substrate sites form one permanent chemical bond each to a polymer bead, and the bonding is
slow and needs heat, so annealing at 0.52 nearly doubles the number of bonds (28 % → 50 % of 256 sites), and
nothing undoes them. Four versions of the 5σ film, 30 seeds each: fully grafted at two site densities, and
part-grafted with and without the anneal.
*Expectation (written beforehand):* full grafting raises the thin-film Tg a little relative to the plain
substrate, but not above bulk. The extra grafts from annealing stiffen the layer next to the substrate without
measurably moving the film Tg.
*What happened:* the grafting worked as designed, and the films didn't care. Fully grafted substrates (every
site bonded, about three grafts per chain) left the 5σ film exactly where the plain substrate puts it (−0.003 ±
0.013). Annealing did what physical adsorption never could: it added 65 % more grafts, and a reheat to 0.80 kept
every one. But after that reheat, the annealed and un-annealed films had the same Tg (+0.000 ± 0.010), and even
the layer touching the substrate was only marginally stiffer (+0.008 ± 0.007). One trap along the way: the anneal itself
leaves a sudden step in the cooling curve, and fitting a Tg across it gave a large, precise and *wrong* result
(−0.026 in the substrate layer). The reheat, the same fix as in Phase 15, removed it. So the missing ingredient
was not just permanence: a permanently tied-down layer is still too thin, and the free surface still sets
the Tg of a thin film.

**Phase 23: how thick does a dead layer have to be?**
*Why:* every way of making the substrate layer stickier or more permanent (Phases 16–22) left the film Tg
alone, apparently because the layer is only one bead thick and the free surface wins. So this phase skips the
chemistry and builds the ideal case: freeze *everything* within a distance d of the substrate (d = 1.35, 2.5 and 4σ),
keeping its liquid structure, and cool what is left. Chains that cross the boundary stay tied to it. If any
immobilised layer can push a film above bulk, a thick, perfectly frozen one should.
*Expectation (written beforehand):* yes, at last: the shift grows with d, and with 4σ frozen the remaining
≈ 4σ film sits above bulk Tg.
*What happened:* no thickness was enough. With 1.35σ, 2.5σ or even 4σ frozen (half the film, and more than half
of the remaining chains tied into it), the rest of the film had the same Tg as the control: +0.007, +0.000,
+0.013, none resolved, and never above bulk. The raw data show why. Next to a frozen layer, beads rattle about 40 %
less, but by the same factor at every temperature, so they freeze at the same point. Only the 1–3 % of beads
lodged in the frozen layer's surface are really slowed, and a σ further up the film doesn't know the frozen
layer is there. My forecast was wrong on four of five counts. The "dead layer" idea fails here not because the layer is too
thin, but because a glassy surface's influence reaches only about one bead into the liquid, whatever it is made of.

**Phase 24: is the one-bead reach real, or a blind spot of the probe?**
*Why:* every "reach" so far was measured with a rattle probe: how far a bead wanders in 1τ. The thing that
actually freezes at Tg is the slower, structural (α) relaxation, the time for a bead to leave its cage
for good, and in other glass-formers that slowing reaches several beads from a frozen wall and further on cooling.
So this phase holds thick films at fixed temperatures just above Tg (0.47–0.70) and measures τα layer by layer,
next to a 4σ frozen layer and next to the plain crystal.
*Expectation (written beforehand, after a one-seed pilot):* the α-slowing near the frozen wall reaches ≥ 2.5σ,
well beyond what the rattle probe sees, grows on cooling, and implies a local Tg rise of ≥ +0.03 within 3σ.
*What happened:* all five predictions passed. Next to the frozen layer, τα is 13× the interior value 1.25σ away and
still 1.5× at 4σ (T = 0.47). The perturbed zone grows steadily on cooling (decay length 0.5σ → 1.5σ from 0.70 to 0.47).
The surprise is that the plain crystal does almost the same: a 4–5σ reach near Tg, about 3× weaker right at the wall.
The rattle probe in the very same runs sees nothing beyond ≈ 1σ. So the "one-bead reach" that closed Phase 23 was
a blind spot of the probe, not physics. Translated into temperatures, the α-slowing is worth about +0.04
in local Tg over the first 3σ next to the frozen layer. Then why did freezing 4σ in Phase 23 not raise the film's Tg? A rough
post-hoc estimate says the gain is real but paid for: freezing half the film also halves what is left to move, so the fast
free-surface layer takes up twice the share of it. The two cancel (predicted +0.001, measured +0.013 ± 0.010).
*(This explanation did not survive: Phases 25–26 tested its predictions and rejected it, so Phase 23's null is
still unexplained.)*
The film-level conclusions of Phases 17–23 stand; the local "≈ 1σ" explanations do not.

**Phase 25: add, don't convert.**
*Why:* Phase 24's explanation for Phase 23 makes a sharp prediction. If freezing half a film failed only because it left
less film to move, then putting a frozen layer *under* a film of unchanged thickness should work. So this phase builds
thicker films, freezes just enough of the bottom that the moving part has exactly the mass of the Phase 21 5σ films,
and compares the two, with 48 seeds each.
*Expectation (written beforehand):* the film's Tg rises by ≈ +0.02 over the same film on the plain crystal, which may
just be enough to put it above bulk.
*What happened:* the construction worked exactly (2650 beads frozen in every film, the moving part the same thickness as
the controls within 0.5 %), but the Tg barely moved: +0.005 ± 0.008 over the plain crystal, and −0.004 relative to
bulk. The predicted +0.018 is not ruled out, but neither is zero; what *is* ruled out is anything much above +0.02.
So the slow zone of Phase 24 is real, but in a 5σ film it is worth at most a hundredth or two in Tg, below what even
48 seeds per arm can resolve. The rough model that explained Phase 23 is no sharper than the experiments themselves.
Still no supported film above bulk, even one sitting on a frozen layer of its own polymer.

**Phase 26: a thinner film on the frozen layer.**
*Why:* the rough model behind Phase 25 says the frozen layer should help more as the film thins, since its 4–5σ slow
zone then covers more of the film. A first try at 3σ hit a snag that is a result in itself: a 3σ film on the plain crystal
doesn't stay a film. It breaks up into islands, leaving a third of the substrate bare. So this phase uses the thinnest
film that stays whole, ≈ 3.8σ, on the frozen layer and on the crystal, 48 seeds each.
*Expectation (written beforehand):* the gain stays small (≈ +0.007, well below the model's +0.022). Together with
Phase 25 that should rule out the model's ≈ +0.02 at film level.
*What happened:* the opposite of a gain. On the frozen layer the 3.8σ film's Tg fell clearly *below* bulk (−0.015
per seed, −0.028 from the pooled curve), lower than the 5σ film on the same layer. So the model's prediction is
rejected: as the film thins, the free surface wins, wall or no wall. The comparison with the crystal turned out to be
unreliable. Even at 3.8σ, 6 of the 48 films on the bare crystal broke up. The rest stayed whole but gave cooling curves
so ragged that two honest ways of reading Tg off them disagree by 0.02. The frozen layer of the film's own polymer,
by contrast, holds the same thin film together in every seed.

**Phase 27: why are the thin films on the crystal so ragged?**
*Why:* Phase 26 left one robust number (the film on the frozen layer is below bulk) and one unusable one (the same film on
the bare crystal). The suspicion is that the crystal-supported films change shape while they cool, opening and closing
small holes, and that this fools a thickness measurement. So the same coolings are rerun exactly, this time with
snapshots and with the potential energy, which doesn't care about the film's shape.
*Expectation (written beforehand):* the odd seeds show transient holes; the energy gives a clean Tg near bulk for the
crystal-supported film, and the frozen-layer film is still not above bulk.
*What happened:* the reruns matched Phase 26 bit for bit, and there were no holes: not one film that stayed whole ever
opened a gap. Nor was it the layer of beads piling onto the crystal, which grows the same way in every seed. Part of
the trouble is plain noise: a film this thin changes its thickness so little on cooling that a single run's kink is hard
to place. The energy turned out far better behaved, 3–6× less scatter per run. It shows, for the first time in the
project, a resolved benefit from the frozen layer: +0.008 over the crystal, small, about what Phase 25 hinted at.
*(In hindsight only suggestive on its own: it was one of about ten comparisons, its interval barely clears zero, and
the two films touch different materials. Phase 28 then found the same gain at 5σ in new films.)*
But it also says something uncomfortable. By energy, both thin films sit well *below* bulk (≈ −0.045), while by
thickness the crystal-supported one looked like bulk. Even in bulk the two measures put Tg 0.03 apart. So "the film is
at bulk Tg" depends on how you measure it, and the project's earlier "at bulk" results rest on thickness alone.

**Phase 28: is "at bulk" a matter of how you measure?**
*Why:* the project's main claim, that films on a sticky rough substrate sit at bulk Tg, was measured only through
film thickness. Phase 27 showed that the energy, measured in the same runs, can tell a different story. A review of the
whole project also showed the claim shifts with how the thickness curve is fitted. So this phase reruns the key films
(free and supported, thin to thick, plus the 5σ films on a frozen layer) and reads Tg both ways from each run, layer by
layer for the energy.
*Expectation (written beforehand):* both observables agree that free surfaces lower Tg and that the substrate helps,
but by energy even the supported 5σ film is below bulk, an effect carried by the free surface.
*What happened:* every rerun matched its original bit for bit. By energy, every film is below bulk, at every
thickness: the crystal-supported film by 0.012 at 17σ, 0.020 at 8σ and 0.039 at 5σ, with tight error bars and the same
sign under all five ways of fitting the curve. By thickness the 5σ film never actually showed "at bulk": depending on the
fit it came out anywhere from slightly below to slightly above, which is "unresolved". Both observables agree on the
relative story: free films drop most, the substrate wins back about two thirds of that, and the frozen-layer film beats
the crystal by ≈ 0.01, now replicated in a second, independent set of films. The sizes differ, though: energy roughly
doubles every shift. In the supported films, the energy deficit sits in the outer ≈ 3σ below the free surface. That
layer changes the energy a lot but the thickness little, which is why the two observables drift apart as the film
thins. One thing didn't come out cleanly: the pre-planned single-slab measure of the surface was broken (the slab it
tracked moved as the film shrank), and even film interiors read slightly below bulk, which points back at the
bulk reference itself.

**Phase 29: is the yardstick itself sound?**
*Why:* every "film vs bulk" number compares against a bulk reference, and all its runs start from one and the same
melt, just with different starting velocities. Each film, by contrast, is built from scratch. If that one melt happens to
be slightly unusual, every comparison inherits the error, and the reference's scatter looks smaller than it really is.
Phase 28 found even the middles of thick films slightly below bulk, which made this worth checking. So 16 new melts are
built from scratch the same way and each is cooled twice.
*Expectation (written beforehand):* the new melts give the same bulk Tg within 0.005, with no extra melt-to-melt scatter,
and Phase 28's conclusions stand.
*What happened:* the yardstick was fine. The 16 new melts look like the old one (same chain shapes, same density), the
scatter between melts is no larger than between runs of one melt, and the old error bars were honest. The new bulk Tg
is a touch lower (by 0.004 by volume, 0.002 by energy), too small to be sure of on its own, but every fitting method
agrees on the direction. Re-measured against it, every Phase 28 conclusion stands: by energy every film is still below
bulk, and by thickness the supported films sit even closer to it. The middle of the thick supported film is now at bulk
by energy, so all of its energy deficit sits near the free surface. One pre-planned check failed: it demanded every melt
pass a test that a third of perfectly good melts fail by chance. The project now uses the 16-melt reference.

**Phase 30: does it depend on how fast we cool?**
*Why:* every film result so far comes from one cooling speed. Cooling slower gives the material more time to settle,
and in real experiments that makes the free-surface drop in thin films larger. So the key 5σ films (free-standing and
on the crystal) and the bulk are cooled again, 3.3× more slowly, from the very same starting states.
*Expectation (written beforehand):* everything's Tg drops a little; the free-standing film drops more than bulk; the
substrate's advantage over the free film stays the same; the supported film is still below bulk by energy.
*What happened:* all four expectations held. Cooling 3.3× more slowly lowered bulk Tg slightly (by 0.004–0.006). The
free-standing film dropped a little further below bulk (0.008 more by energy), as experiments find. The substrate's
advantage over the free film didn't change, and the supported film stayed about 0.04 below bulk by energy. By thickness,
the supported film edged from "at bulk" toward "below bulk", still within the noise. So the main 5σ results aren't
an accident of the cooling speed, though this checks only one step in speed, still far faster than any experiment.

**Phase 31: does a stickier substrate help thin films after all?**
*Why:* the claim that stronger adsorption gives thin films no benefit came from only 6 runs per strength, which could
only have spotted a benefit as big as the whole free-surface effect. A perfectly frozen layer gave about +0.01, so a
benefit of that size is plausible. So the 5σ films are cooled 30 times on each of two stickier substrates, from the same
starting films as the standard substrate, and measured both ways.
*Expectation (written beforehand):* at most a small gain (under 0.015), rising with stickiness, and the films stay
below bulk by energy.
*What happened:* the gain was much bigger than expected, but only one way of measuring sees it. By energy, a stickier
substrate lifts the 5σ film's Tg by 0.035, enough to cancel the free surface's effect completely: the film reaches bulk
Tg, though not above it. Almost all of that comes from the layer stuck to the substrate, which freezes about 0.07 higher
than on the standard substrate, as the local probes of Phase 16 had suggested. The rest of the film barely changes. By
thickness the gain is invisible, because the stuck layer, packed against the crystal, hardly expands or shrinks anyway.
So the old conclusion "stronger adsorption doesn't help" was an artefact of measuring by thickness with too few runs.
And Phase 28's "by energy every film is below bulk" needs a footnote: not on sticky substrates.

**Phase 32: is the simulation box big enough?**
*Why:* every film so far is a 30σ × 30σ patch, repeated periodically. Ripples longer than the patch can't form, and
ripples are how thin films break up. So the "4σ films barely hold together" finding, and maybe the Tg values too, could
depend on the patch size. New films with four times the area were built and cooled.
*What happened:* the Tg values don't depend on the patch size. By energy, 5σ films on the crystal and free-standing
come out within 0.001 of the small-box values, and so does the substrate's advantage over the free film. The run-to-run
scatter halves, as it should with four times the beads. The thin films are a different story. In the big box, 5 of 12
films 4σ thick broke up on the crystal, against 6 of 48 in the small box. The longer ripples that the big box allows
are exactly the ones that tear these films apart, so 4σ on the standard substrate is not "marginal" but unstable once
the film is large. The 4σ films that did survive have the same Tg as before.


**Phase 33: where in the film is the shortfall?**
*Why:* by energy, every film on the standard substrate freezes below bulk. For supported films, Phase 28 traced that to
the 3σ under the free surface. Its way of slicing the film into layers broke for free-standing films, though, which
shrink as they cool. Phase 33 reruns the same films exactly and records every bead, then slices each film by bead count.
*What happened:* the planned per-run fits mostly failed, for two reasons that only showed when we looked at the curves.
The outermost 1σ of material has no glass "kink" in its energy at all, so there is nothing to fit. And following a fixed
set of beads labelled at one moment backfires: the beads that happen to be at the surface at that moment are atypical,
and their relaxation afterwards looks like a transition. Averaging the curves over all runs before fitting gives a clear
picture. In any film, the material 1–3σ below a free surface freezes 0.04–0.09 below bulk. That region looks the same
whether the film is free-standing or on the crystal, as long as the film is thick. The middle of a supported film is at
bulk, and the layer touching the crystal freezes about 0.03 above it. So a supported film's shortfall is a band of fast
material under the free surface, offset by a single, modestly slowed layer at the substrate. That is why the standard
substrate never quite reaches bulk, and why a stickier one (Phase 31) does.

**Phase 34: does the Phase 33 picture hold on fresh films?**
*Why:* Phase 33's clear answer came from an analysis chosen after the planned one failed. A result found that way
has to be reproduced on new data before it counts. Twelve new 17σ films and 24 unused 5σ films were cooled with and
without the crystal and analysed exactly as Phase 33 ended up doing it. A first look at Phase 33's own data already
corrected one point: the slightly cool middle of a free-standing film is cool simply because it is 3–8σ from a
surface. Material at the same depth in a supported film is just as cool.
*What happened:* the picture held, with one exception (a reboot interrupted the run once; it was resumed). On the new
films, too, the material 1–3σ under a free surface freezes 0.05–0.10 below bulk, and the outermost 1σ shows no
transition. The crystal makes no difference to that region in a thick film. The middle of a supported film is at
bulk, and at equal depths free and supported films match exactly. The exception is the layer touching the crystal.
On the new 5σ films it was barely above bulk (+0.007). Taking both sets of films together, it is +0.016 to +0.026:
real, but smaller than Phase 33 alone suggested. Single thin layers turned out noisier from one set of films to the
next than the error bars said.

**Phase 35: when does each layer stop moving?**
*Why:* Phases 33–34 measured where a film freezes by energy. The outermost layer never showed a freezing point at
all. Energy is only one view, though. The other is motion: at each temperature, how long does a bead in each layer
take to forget where it was? A layer counts as frozen once that time passes a fixed, long mark (100τ). Phase 35 holds
17σ films, free-standing and on the crystal, at five temperatures and times every layer. The goal is a freezing
temperature for each layer by motion, to set beside the energy profile.
*Expectation (written beforehand):* the outer layer is still moving at the lowest temperature. The 1–3σ layers stop
0.02–0.08 earlier (colder) than the interior. The speed-up reaches a little deeper than the energy deficit did, and
the layer at the crystal stops moving well before the interior.
*What happened:* the middle of both films stops moving at the same temperature (0.456 and 0.459), as Phase 24 had
predicted. The outermost 1σ never stops: even at 0.40, its beads forget their position in about 5τ, roughly a hundred
times faster than the interior. That is why the energy method found no freezing point there. Below it, each layer
stops at a lower temperature the closer it is to the surface: about −0.07 at 1–2σ, −0.04 at 2–3σ, −0.02 at 3–4σ and
−0.01 at 4–5σ. So by motion the surface reaches about 5σ deep, further than the ≈ 3σ seen by energy. At every depth,
films with and without the crystal underneath match. The layer touching the crystal stops moving +0.05 above the
interior, and was still slowing while being measured, so +0.05 is a minimum. That is twice what energy showed for it.
Two of the six predictions failed on a technicality of the design: the 1–2σ layer stops moving just below the
coldest temperature run (0.40), so its value had to be extrapolated afterwards rather than measured.

**Phase 36: when does a 5σ film stop moving?**
*Why:* by motion, a free surface reaches about 5σ into a film, so a 5σ film is all surface region. Earlier phases
measured 5σ films only by energy. Phase 36 times every layer of 5σ films, free-standing and on the crystal, at six
temperatures (12 films each), and adds a colder temperature (0.37) for the thick films. That measures directly the
1–2σ layer that Phase 35 could only extrapolate.
*Expectation (written beforehand):* the outer layer never stops moving. Nowhere in a free 5σ film reaches bulk:
its middle stops moving 0.03–0.08 early, and its two surfaces reinforce each other. On the crystal, the 5σ film stops
moving clearly later than a free one. The layer touching the crystal behaves the same as in a thick film.
*What happened:* a free-standing 5σ film never really stops moving. Its middle stops at 0.375, 0.08 below a thick
film's interior. Its other layers, and the film as a whole, are still moving at 0.37, the coldest temperature run;
extrapolating, the whole film stops at about 0.35, roughly 0.11 below bulk-like material. The two surfaces reinforce
each other: 1–2σ under the surface is about 0.03 faster than in a thick film. On the crystal the same 5σ film stops
at 0.42, about 0.07 later than the free one. Its free-surface side is exactly as in a thick film, and its middle is
what 2–3σ under a surface normally gives. The layer touching the crystal is almost the same as in a thick film
(+0.046 vs +0.053), but the second layer, which is close to the free surface here, has lost its slowdown. The thick
films' 1–2σ layer, measured directly this time, came out at −0.067, as Phase 35 had extrapolated. Six of seven
predictions held (two of them only as bounds, because the value was below the coldest temperature). The miss was
that the free film's middle is slightly more mobile than predicted.

**Track D1: the weak-substrate Voronoi oddity** *(analysis only, while Phase 37 runs)*
*Why:* Phase 13 left one number unexplained. On the weakly attracting crystal, the first layer seemed to freeze 0.16
above the film interior by volume per bead, while its motion said it was fast. It had been set aside as "probably an
artefact" without a test. Re-reading Phase 13's saved data showed what happened. That layer was defined relative to
the film's bottom edge, found afresh at each temperature. On the weak crystal the first layer is loosely held and
fills in as the film cools, so the edge itself slides down by a quarter of a bead diameter. The layer window slid
with it, picking up and dropping slices of very different packing, and that made a kink. Measured in slices fixed to
the crystal, the layer is at the interior's Tg (+0.005). The loosely held beads do take up extra room (17 % more than
interior beads in the glass), but that extra room changes smoothly with temperature. All three predictions held.
*Expectation (written beforehand):* an artefact that vanishes in substrate-fixed slices.

**Phase 37: can we make long-chain melts?**
*Why:* the most popular explanation for films that keep a memory of annealing, or sit above bulk Tg, is long
entangled chains: a chain stuck to the substrate at many points might hold on to new contacts. Phase 19 tried
chains 4× longer (N = 200) and saw nothing. Phase 37 starts on chains 20× longer (N = 1000). The obstacle is that
such chains need far longer than any simulation here to relax by ordinary motion. The standard trick is to let the
computer occasionally reconnect two nearby chains so that their ends swap, which reshapes chains instantly. The first
test showed that, set up the usual way, this trick quietly tied chains into rings; with the right bookkeeping it
works. Phase 37 makes four independent melts this way, checks that their chain shapes match a well-relaxed shorter
melt and stop changing, and measures their bulk Tg.
*Expectation (written beforehand):* the chain shapes pass every check, and the bulk Tg is within 0.008 of the N = 50
value.
*What happened:* mostly. The reconnection trick did its job: each chain was rewired about 78 times and every chain
stayed a single unbroken chain of 1000. On long scales the chains have the flat, settled shape of a relaxed melt. On
intermediate scales (15–50 beads apart) they are still 3–10 % more stretched than the shorter reference melt, and
that excess was shrinking slowly when the run ended. Part of the gap is the reference's own fault: its chains are
only 100 long, so their ends pull it down. But not all of it, so two of the four pre-declared shape checks fail. The
bulk Tg of the long chains is +0.005 above N = 50 by both volume and energy, a small but resolved rise of the kind
expected from having fewer chain ends, and well below every film effect in this project. Tg is a local property and
didn't respond to a similar shape drift in Phase 29, so the long-chain films (Phase 38, now running) can still be
compared with N = 50, with that caveat noted.

**Phase 38: does chain length change thin-film Tg?**
*Why:* with a bulk reference for N = 1000, the next question is whether long chains change the 5σ film, free and on
the crystal. Eight films of 18 chains, each chain about 40σ end to end (far wider than the film is thick), are
relaxed with the same reconnection trick and cooled both ways, against Phase 32's N = 50 films in the same box.
*Expectation (written beforehand):* no change in film Tg or in the substrate effect beyond ±0.010–0.015.
*What happened:* nothing changed. Twenty-times-longer chains leave the Tg of a 5σ film unchanged within a few
thousandths, free-standing or on the crystal, and the crystal recovers the same share of the free-surface drop. As in
Phase 37, the long chains are still a little stretched at intermediate scales, so one of the setup checks fails again.
Two things nobody predicted: the long-chain films agree with each other 2–4× more closely than short-chain films do
(perhaps because 18 interpenetrating chains hold the film together), and measured against their own bulk they sit
slightly further below it (≈ 0.007, a hint at about two standard errors).

**Phase 39: does a long-chain adsorbed layer remember annealing?**
*Why:* the one place long chains could still matter is the memory of annealing. A chain stuck to the crystal at many
points might keep the contacts it gains while being held just above Tg, even after a reheat that erased them for
N = 50 and N = 200 chains. Eight N = 1000 films and eight N = 50 films are held at 0.52 for 10⁴τ, then reheated to
0.80 and cooled again, alongside unannealed copies.
*Expectation (written beforehand):* annealing grows the layer at both chain lengths, but most of the gain is lost on
reheating at both, so the main hypothesis fails.
*What happened:* as expected. Holding the films just above Tg added about 3 % more beads to the layer touching the
crystal, at both chain lengths. After the reheat none of it was left (−1 % at N = 1000, −4 % at N = 50). The
reason shows in who stays: every long chain that touched the crystal still touched it at the end, but half of the
beads touching it had been swapped for others, exactly as fast as with short chains. A long chain stays anchored,
just not by the same beads, and the layer is made of beads. This closes the long-chain line of the project: up to
N = 1000, chain length changes neither film Tg nor the memory of annealing.

**Phase 40: films thinner than 4σ**
*Why:* every film Tg so far is at 5σ or thicker, because thinner films break up on the standard crystal. On the
stickier ε 1.3 crystal, 3σ and 3.8σ films stay whole, so the question can finally be asked: does the crystal still
hold a supported film near bulk Tg when it is this thin, or does the free surface take over? The test run also showed
that free-standing films this thin tear apart when heated, so there is no free-film comparison.
*Expectation (written beforehand):* a 3.8σ film stays at bulk Tg; a 3σ film falls resolvably below it.
*What happened:* the opposite. On the stickier crystal, the thinner the film, the *higher* its Tg by energy: at bulk
at 5σ, +0.02 at 3.4σ, +0.04 at 2.7σ. For the first time in this project a film meets the pre-declared "above bulk"
rule. The reason is simple once the film is split in two. The layer touching the crystal always freezes 0.07–0.09
above bulk, and the rest of the film below it. In a 5σ film that layer is a third of the material; at 2.7σ it is
two thirds, and a whole-film measurement is dominated by it. Remove the polymer–crystal energy from the measurement
and the effect is no longer resolved, so this is the adsorbed layer showing through, not slower polymer throughout.
That is close to how experiments that see thin films above bulk on strongly attractive substrates could arise:
they measure the whole film. Free-standing films this thin simply tore apart when heated, every time.

**Phase 41: is the above-bulk result real?** *(done)*
*Why:* a first is worth checking before building on it. The same thin films are re-made in a box four times larger,
cooled three times more slowly, put on an even stickier crystal, and, most importantly, measured by how fast the
beads move rather than by energy, which takes the crystal's own energy out of the measurement.
*Expectation (written beforehand):* the energy result survives every check; by motion, the layer on the crystal is
slow, the rest of the film is fast, and the thinnest film as a whole ends up just above bulk.
*What happened:* the energy result survived everything. In the big box the films are +0.045 and +0.018 above bulk,
as before. A stickier crystal changes nothing: ε 1.3 already fills the layer. Cooling more slowly made the effect
*larger*, not smaller (+0.06 at 2.7σ): the bulk freezes a little lower, the film a little higher. I didn't expect
that and would want it repeated. By motion the picture is sharper than I guessed. The bead layer touching the crystal
doesn't move on our time window at any temperature we tried, even 0.12 above where the interior freezes. The polymer
above it moves as fast as bulk or slightly faster. Measured as a whole, the film is above bulk by motion too (+0.09
and +0.06), purely because a third of it is that frozen layer. Two predictions failed: the slow-cooling change was
bigger than allowed, and the 3.4σ whole film was further above bulk than I said.

**Phase 42: bonds that break and re-form**
*Why:* real polymer–glass contacts are often hydrogen bonds: one per site, lasting a while, then breaking and
re-forming. The project has tried the two extremes. Ordinary sticky contacts forget an anneal as soon as the film is
reheated, and permanent bonds remember it but don't change Tg. Here the bonds are reversible, with a lifetime and
strength I can set separately.
*Expectation (written beforehand):* a simple rate model says what matters is how fast the *population* of bonds
re-equilibrates, not how long one bond lasts. So a stronger bond with the same lifetime should forget the anneal
*faster*, because broken bonds are replaced more quickly. Bonds that last long enough keep the annealed layer, and,
as with permanent bonds, Tg still doesn't move.
*What happened:* the bonds behaved exactly as the rate model said, in every arm and with nothing adjusted. A
stronger bond with the same lifetime did forget faster, and two arms with the same population relaxation time kept
the same 64–65 % of their extra bonds. But the layer itself didn't follow. In the longest-lived arm 87 % of the extra
bonds survived the reheat, and only 4 % of the extra beads next to the crystal did: annealing mostly added bonds to
beads that were already there, and the layer's density relaxed on its own clock. Only the arm with the densest bond
coverage kept a real part of its layer (37 %). Tg didn't move in five arms; the sixth showed −0.017, but that came
from its unannealed reference runs being unusually high, and my ±0.010 band was tighter than eight seeds can resolve.

**Faster runs** *(between Phases 42 and 43)*
I checked three ways to get more out of the machine. Measuring less often helps a little (+16 %). Doubling the
timestep is the big one: it leaves Tg unchanged within 0.002, for bulk and film alike, though absolute energies move
by a fraction of a percent, so old and new runs must never be mixed. Together that is ≈ 1.8× faster. The graphics card
didn't help: the ready-made GPU build runs one film about as fast as one CPU core, and several films sharing it run
slower, not faster.

**Phase 43: does the above-bulk excess depend on cooling rate?**
*Why:* Phase 41 saw the thinnest film's lead over bulk grow when cooled more slowly, the opposite of what
experiments find for films with a free surface, where slower cooling makes the drop bigger. If that's real, the two
kinds of interface pull in opposite directions as the cooling slows.
*Expectation (written beforehand):* over a 30× range of rates, the 2.7σ film's lead widens, the 3.4σ film's less so,
and a free-standing 5σ film falls further behind bulk.
*What happened:* exactly that, with every prediction passing. Per tenfold slowing, the 2.7σ film moves 0.023 further
above bulk, the 3.4σ film 0.020, the 5σ film on the crystal stays put, and the free 5σ film falls 0.008 further
behind. At the slowest rate the thinnest film is above bulk even when only the polymer's own energy is counted.
One oddity: the thin films' Tg goes *up* when cooled more slowly, which no ordinary glass does. Nothing crystallises,
and the beads don't lock into the crystal's pattern. The layer on the crystal just keeps binding more tightly while
the rest of the material has already frozen.

**Phase 44: is "above bulk" just the substrate's energy?**
*Why:* the best-known simulation study of this (Zhang, Douglas & Starr 2018) finds that a film's Tg measured by
energy always *falls* with thinning, even on very sticky substrates, while Tg measured by motion rises once the
substrate is stickier than the polymer itself. Ours rises by energy below 4σ. They never went below 5σ, and our energy
includes the polymer–substrate term. I split the energy into its parts, across five stickiness levels and
four thicknesses, and measured motion at 5σ on each substrate.
*Expectation (written beforehand):* without the substrate term our films fall with thinning like theirs, and with it
they rise only on the sticky crystals. By motion, the crossover is near "substrate as sticky as the polymer".
*What happened:* six of eight predictions passed. In their thickness range (5σ and up) we agree with them on
everything: the energy Tg falls with thinning on every substrate, with or without the substrate term, and the motion
Tg crosses from below to above the interior between ε 1.0 and 1.3. At 5σ on the sticky crystals the two measures
disagree in sign, just as they found. But the 2.7σ films stay above bulk even without the substrate term: removing
it takes away about half of the rise, not all of it. And their "cloaking" (the polymer above the bound layer ignoring
how sticky the substrate is) doesn't hold at 5σ: the beads above the first layer keep slowing as the crystal gets
stickier.

**Phase 45: is losing an annealed layer one activated process?**
*Why:* experiments (Monnier, Napolitano and co-workers) find that the extra adsorbed layer a long anneal builds up
is lost on heating at a temperature that depends on heating rate, like a desorption. Phase 42 showed that our extra
layer relaxes on reheating. I'm heating annealed films at four rates to see where the excess goes, and separately
timing how long beads stay in the first layer at fixed temperatures.
*Expectation (written beforehand):* the excess disappears at a temperature that rises with heating rate, and the
activation energy from that shift matches the one from residence times within a factor of 2.
*What happened:* yes, six of seven predictions passed. The extra layer disappears at a temperature that moves by a
quarter of the whole glass-transition scale as the heating rate changes 33-fold. Its activation energy (≈ 5ε) matches
the one from how long single beads stay in the layer at fixed temperature. Losing an annealed layer is plain thermally
activated desorption, a race between the heating rate and the beads' residence time. That is why every earlier reheat
to 0.80 erased the anneal. The one failure: on the stickiest crystal the beads stayed put beyond the measuring window at
most temperatures, so its activation energy couldn't be measured as planned.

**Phase 47: does graft length do what single grafts didn't?**
*Why:* experiments on polystyrene films over grafted polystyrene brushes report a Tg that rises with graft length, while
our single-bead grafts (Phase 22) and frozen layers (Phase 23) did nothing. I put the same film over tethered chains
10–100 beads long, keeping the grafted mass fixed, with the brush either mobile or frozen.
*Expectation (written beforehand):* film Tg rises with graft length, freezing the brush does little, and no film goes
above bulk.
*What happened:* three of five passed. With the brush mobile, graft length hardly matters: from the shortest to the
longest brush film Tg rises by 0.014. (An earlier comparison with an experimental graft-length trend was withdrawn on
2026-11-26: the figures were unverified.) The short, dense brush is a
mat that lifts the film off the crystal and makes it slightly faster; the long ones mix fully with the film and change
nothing. The surprise was the frozen brush: it raised the film's own Tg by 0.02–0.035 at every length, where a frozen
flat layer (Phase 23) never did. Frozen chains *inside* the film act as fixed obstacles; a frozen floor under it
doesn't. The longest frozen brush even read above bulk, but only in the total energy; with the film–brush energy term
removed it is still just below, the same story as Phase 44.

## Part 7 — Testing the picture (Phases 48–50)

*Why:* a review of the technical report found three weak points. The "composition" explanation of the above-bulk thin films rested on one post hoc split. The comparison with Zhang, Douglas and Starr never measured their mechanism, string-like cooperative motion. And every strong-adsorption result used one rough crystal.

### Phase 48 — does a thin film follow from its layers?
*Expectation (written beforehand):* a thin film built from layers measured in 5σ films reproduces the measured thin film within 0.01, including its rise with slower cooling; strings above the bound layer lengthen with ε.
*What happened:* one of nine passed. The built films came out 0.02–0.04 too high on ε ≤ 1.3. Looking layer by layer showed why: when the free surface is only two or three bead layers away, it weakens the bound layer itself. On the stickiest crystal, or with slow cooling, the bound layer recovers and the model works. That recovery is exactly the thin films' rise with slower cooling seen in Phase 43. So "composition" is right about why thin films can exceed bulk, but the layers interact, and the effect is only quantitative in a limit.

The string test as designed was flawed: the most mobile beads above the bound layer are the surface beads, which don't care about the substrate. Measured at matched height, strings do lengthen as the substrate gets stickier, and one line relates relaxation time to string length over every ε and temperature. The substrate's reach is carried by cooperative motion; nothing is cloaked. Beads on chains anchored to the crystal looked much slower at first, but at matched height they barely differ: the slowing follows height, not anchoring.

### Phase 49 — does it need a rough surface?
*Expectation (written beforehand):* a smooth wall of the same adsorption energy gives a fast first layer, cloaks the film above it, and gives no above-bulk thin film.
*What happened:* four of seven passed, and the two halves came apart. The thin films did need roughness: on smooth walls they stay below bulk at every strength, by 0.06–0.11 more than on the matching crystal at 2.7σ, so having the bound layer be most of the film is not enough. The kind of layer matters. But the reach did not need roughness. Two to three layers up, the polymer slows nearly as much with smooth-wall strength as with crystal strength, on almost the same string relation, so nothing is cloaked on either surface. The very strongest smooth wall did make a slow first layer after all, but a partly ordered one, unlike the amorphous layer on the crystal.

### Phase 50 — does it hold at the thicknesses of the experiments?
*Expectation (written beforehand):* films 16–64σ thick sit at bulk, their interior is bulk, and each interface's effect fades within about six monolayers, so the model predicts only a few kelvin at 18–80 nm.
*What happened:* five of seven passed, and the picture held. Every thick film is within 0.002 of bulk at both rates, and the interior of the thickest is bulk. The crystal raises the first three monolayers and the free surface lowers the next few, and both are gone by four to six monolayers. Slower cooling pushes the two sides in opposite directions, and in a thick film they cancel. The two failures were tolerances set tighter than the noise in a single band. The report's claim that the effect is far too small at experimental thickness is now a measurement, not an extrapolation; what remains untested is the ten-decade gap in cooling rate.

## What we know now

1. **Free surfaces lower Tg**, through a fast surface layer whose width grows on cooling (1.5σ → 4.7σ).
2. **Substrates halve the drop** in thin films; at 5σ and thicker no substrate tested raised the film Tg above bulk
   (below 4σ on a strongly adsorbing crystal one does, by energy: item 27).
3. **Smooth walls make a fast layer; only rough + strongly adsorbing substrates make a slow one.**
4. **The adsorbed layer on a rough, sticky substrate runs on two clocks.** Its bead motion slows (10–18×
   bulk) and freezes only modestly above bulk Tg (≈ +0.05 by the relaxation-time estimate), while its
   *filling* is much slower, falls out of equilibrium near 0.6 at our cooling rate, and can be made to catch up
   by annealing about 0.05 above Tg, which leaves a denser, stiffer layer (Phase 14). That growth is
   reversible and is lost on reheating (Phase 15), so annealing leaves no lasting Tg effect in this model.
   Its local Tg by the 1τ Debye–Waller and Voronoi probes is +0.02 to +0.04 above the interior (Phase 13; the weak
   substrate's apparent +0.16 was a sliding-reference artefact and is ≈ 0 in substrate-fixed slices, Track D1). Those
   probes understate interface effects (Phase 24); by energy it is +0.016 to +0.026 (Phases 33–34) and by the
   α-relaxation ≈ +0.05 (Phases 35–36). Either way the layer is thin (~1–2σ), so the film's overall Tg barely
   notices — the free surface dominates.
5. **"Local Tg" from slab thickness is not reliable at a layered interface.** Next to a crystal, packing
   changes look like a glass transition in any count-based thickness.
6. **Stronger adsorption makes the substrate layer slower and permanent** (local Tg ≈ +0.07, 97 % of beads
   staying near Tg; Phase 16). A permanent layer is already full after normal cooling, though, so annealing
   cannot change Tg at any strength. The film Tg rises at most to bulk, never above it.
7. **Supported films sit at bulk Tg down to 5σ by thickness; free films don't** (Phase 17). *Revised by Phase 28:
   by energy, supported films are below bulk at every thickness (item 16), and by thickness the 5σ result is
   fit-method dependent, so "at bulk" should read "much closer to bulk than free films". Phase 17's 6-seed tests at ε 1.3–2.0 could only have seen a gain of ≥ 0.04; with 30 seeds,
   Phase 31 found +0.035 by energy (item 19).* Any adsorbing rough substrate
   cancels the free surface's effect on thin films but never reverses it. A film Tg above bulk would need
   physics this model lacks, such as long entangled chains or a thicker, chemically specific slow layer.
8. **Chain length doesn't change any of this up to N = 200** (≈ 2.5 entanglement lengths; Phase 19). The adsorbed
   layer is a bead-level effect, so anchoring whole chains doesn't make annealed contacts last.
9. **A few very strong sites stiffen the substrate layer but still give no lasting annealing effect** (Phase 20),
   and they don't lift even 5σ films above bulk: +0.003 ± 0.009 with 30 seeds (Phase 21). No film in this
   model is resolved above bulk (with one alternative fit, a T ≤ 0.9 hinge, this film reaches +0.020 ± 0.011, so
   "not above bulk" holds within a fit-method band of ≈ ±0.015).
10. **Even irreversible adsorption doesn't move film Tg** (Phase 22). Grafting each site permanently to a bead
   gives what physical adsorption couldn't: a layer that annealing grows and reheating can't undo. Yet neither
   full grafting nor annealing-grown grafts change a 5σ film's Tg (±0.01–0.02). Permanence was necessary for
   a lasting annealing effect, but it isn't enough to produce a Tg change.
11. **Even a thick, perfectly immobile layer doesn't raise the Tg of the film above it** (Phase 23). Freezing
   up to 4σ of the film leaves the rest at the control Tg, and no supported film rises above bulk.
12. **Interfaces reach much further than the rattle probe showed** (Phase 24). The α-relaxation is slowed over
   4–5σ near Tg next to an immobile surface (frozen polymer or crystal), over a length that grows on cooling; the
   1τ rattle probe sees only ≈ 1σ. So the local Tg values from that probe (Phases 13, 20–23) understate interface
   effects. The film-Tg nulls survive, but are not explained: the idea that a thicker immobile layer shrinks the
   mobile film and so gives the free surface more weight was tested and rejected (Phases 25–26). The α-slowing is
   real; at film level it shows up as ≤ 0.01–0.02, and local τα does not add up to film Tg in any simple way.
13. **Even adding a frozen layer without thinning the film gains at most ≈ +0.02** (Phase 25). A 5σ film on
   a frozen layer of its own polymer sits +0.005 ± 0.008 above the same film on the crystal and at bulk Tg
   (−0.004 ± 0.005). The long α reach of Phase 24 is real but too weak to show up in film Tg at this resolution.
14. **Thinner still, the free surface wins even on a frozen layer** (Phase 26). A 3.8σ film on frozen polymer is
   below bulk (−0.015 to −0.028), so the wall's gain does not grow as the film thins. On the bare crystal, films
   ≈ 4σ and below are not stable (3σ always dewets; 4σ often does in a larger box, Phase 32), so "supported thin film"
   stops being one system there.
15. **How you measure Tg matters for thin films** (Phase 27). Potential-energy Tg is 3–6× more precise per run than
   thickness Tg at 3.8σ. It suggests a small frozen-layer gain (+0.008, borderline on its own, replicated at 5σ in
   Phase 28), but it puts both 3.8σ films ≈ 0.045 below
   bulk, where thickness had the crystal-supported film at bulk. The "at bulk" results of Phases 17–21 used
   thickness only, so they need a second observable before they count as settled.
16. **By energy, films on the standard substrate don't reach bulk Tg; the relative effects are robust** (Phase 28;
   on stickier substrates they do, item 19). Supported films sit
   −0.012 (17σ) to −0.039 (5σ) below bulk by energy, with every fit method agreeing; free films −0.029 to −0.106. The
   deficit of supported films lives in the outer 3σ under the free surface. Both observables agree that the substrate
   recovers about two thirds of the free-surface drop and that a frozen polymer layer beats the crystal by ≈ 0.01
   (replicated). Absolute "film vs bulk" numbers are observable-dependent and should be quoted with the observable.
17. **The bulk reference holds up** (Phase 29). Sixteen independent melts give the same bulk Tg within ≈ 0.005
   (volume 0.4589, energy 0.4292; the old single melt was ≈ 0.004 high by volume) with no melt-to-melt scatter. Against
   it, the supported 17σ film's interior is at bulk by energy, and its deficit is all near the free surface.
18. **The 5σ results are stable under slower cooling** (Phase 30, q 1e-3 → 3e-4). The free-surface drop grows slightly
   (−0.008 by energy), the substrate's compensation keeps pace (change +0.006 ± 0.008), and the supported film stays
   ≈ 0.04 below bulk by energy.
19. **A stickier substrate does help, through its adsorbed layer** (Phase 31, 30 seeds). By energy, ε_ps 1.3–2.0 lifts
   5σ films by +0.035 to bulk Tg (not above), saturating by ε 1.3; the first 2σ gain +0.06–0.07, the rest ≤ 0.017. Thickness
   doesn't see it (+0.011 ± 0.025). This overturns Phase 17's "no gain from stronger adsorption", which rested on
   thickness and 6 seeds.
20. **The 30σ box doesn't bias Tg, but it hides dewetting** (Phase 32, 60 × 60σ² films). 5σ film Tg (rough and free)
   and the substrate effect change by ≤ 0.001 by energy (95 % within ±0.007), and the per-run scatter halves. 4σ films
   on the ε 0.78 crystal dewet in 5 of 12 large films vs 6 of 48 small ones (p = 0.03), so they are unstable at large
   size; survivors match.
21. **The energy shortfall is a free-surface gradient** (Phase 33, post hoc pooled curves). Layers 1–3σ below any free
   surface freeze 0.04–0.09 below bulk, the same on free and supported films at 8–17σ, and the outer 1σ shows no energy
   glass transition at all (confirmed on fresh films in Phase 34). Supported interiors are at bulk (a free film's interior 3–8σ deep is −0.012, but so is a supported film's at the same depth); the layer touching the crystal is +0.016 to +0.026 (Phases 33 + 34). The pre-declared
   per-run layer fits and the tracked-bead method failed.
22. **By motion, the free surface reaches ≈ 5σ deep and the outer 1σ never freezes** (Phase 35, τα = 100τ by layer,
   17σ films). The outer 1σ stays liquid-like (τα ≈ 5τ at 0.40). Below it, layers freeze −0.07 (1–2σ, extrapolated),
   −0.04, −0.02 and −0.01 (4–5σ) below the interior, which is deeper than the energy deficit. Free and supported films
   are identical at every depth. The layer touching the crystal freezes ≥ +0.05 above the interior by motion, twice
   its energy shift.
23. **A 5σ free film is mobile throughout; a crystal recovers ≈ 0.07 of it** (Phase 36, 5σ films by motion). The
   free 5σ film's centre arrests 0.08 below a thick film's interior and the whole film ≈ 0.11 below (extrapolated);
   its two surfaces reinforce each other. On the crystal, the 5σ film arrests at 0.42 (−0.04): its free-surface side
   is the same as in a thick film, and the adsorbed layer is +0.046.
24. **Long chains barely move bulk Tg** (Phase 37, N = 1000 equilibrated with bond swaps). Bulk Tg rises by +0.005
   over N = 50 (volume and energy), density by 0.36 %. The chains are relaxed on large scales, but 15–50-bead
   distances were still 3–10 % above the N = 100 melt and drifting down, so the equilibration checks fail as written.
25. **Long chains don't change thin-film Tg** (Phase 38, 5σ films, N = 1000 vs 50, 60σ box). Energy Tg moves by
   −0.002 (on the crystal) and −0.003 (free), and the substrate effect by +0.001. Long-chain films scatter 2–4× less
   from film to film.
26. **Long chains don't keep annealed contacts either** (Phase 39, N = 1000 vs 50). Annealing adds the same +0.03
   beads/σ² to the first layer at both lengths, and a reheat to 0.80 removes all of it. Long chains stay anchored,
   but their contacting beads turn over as fast as short chains' do.
27. **Below 4σ on a strongly adsorbing crystal, a film can sit above bulk Tg** (Phase 40, ε 1.3). By energy, +0.02 at
   3.4σ and +0.04 at 2.7σ, meeting the above-bulk rule, because the adsorbed layer (+0.07–0.09) becomes half to two
   thirds of the film. The polymer-only energy is not resolved above bulk, and free-standing films this thin rupture.
28. **The above-bulk thin films are robust, and motion shows why** (Phase 41). The result survives a 4× larger box
   with fresh films, a stickier crystal and slower cooling (which widens it). By motion, the bead layer on the ε 1.3
   crystal is frozen at every temperature tried, while the polymer above it is at or slightly below bulk. "Above
   bulk" here means "a third or more of the film is a frozen layer", not "the polymer is slower".
29. **Reversible bonds remember an anneal; the layer mostly doesn't** (Phase 42). Single, reversible site bonds
   follow simple rate kinetics, and their memory is set by how fast the bond population re-equilibrates, not by bond
   lifetime or strength alone. But surviving extra bonds don't mean a surviving extra layer: the bead density next to
   the crystal relaxes on reheating unless bond coverage is dense. Tg doesn't move.
30. **Slower cooling pushes adsorbed films further above bulk and free films further below** (Phase 43). The two
   interfaces have opposite rate signatures: the adsorbed layer keeps binding after the bulk has frozen, while the
   free surface keeps the film mobile. At the slowest rate tried, the thinnest film is above bulk even by the
   polymer's own energy.
31. **The Zhang–Douglas–Starr picture holds down to 5σ; below that the film is mostly bound layer** (Phase 44).
   Down to 5σ, energy Tg falls with thinning on every substrate and motion Tg rises on sticky ones, as they found.
   Below ≈ 4σ on sticky crystals, the energy Tg rises above bulk. About half of that rise is the polymer–substrate
   energy term itself; the other half is real, in the polymer's own energy.
32. **An annealed layer is lost by ordinary activated desorption** (Phase 45). Its loss temperature shifts strongly with
   heating rate, with the same activation energy as single beads leaving the layer. Annealing memory is a race between
   heating and residence time, so without a long-lived bond it never outlasts a reheat.
33. **Tethered chains help only if they can't move** (Phase 47). A mobile brush under the film barely shifts its Tg,
   however long its chains. A brush frozen in place raises the film's own Tg by 0.02–0.035: obstacles inside the film
   work where a frozen floor (Phase 23) didn't. Still no film is above bulk by the polymer's own energy.

## Habits that came out of this (and why)

- **Matched references** (Phase 3): a 0.025 offset nearly produced a fake "thick films are above bulk" result.
- **≥ 6 seeds before believing a 0.01–0.02 difference** (Phases 8, 10): two 3-seed effects disappeared.
- **Pass criteria written before the data** (Phases 11, 12): keeps the analysis from bending to fit the result,
  and makes a failed criterion visible instead of quietly dropped.
- **Cross-check one observable with an independent one** (Phase 12): dynamics vs dilatometry caught a
  misinterpretation that replication alone could not.
- **Report fails as fails** (Phase 5's q = 1e-2, Phase 11's symmetry check, Phase 12's cubic test).

## Where it could go next

Open threads:
- ~~Resolve the thin-film hint from Phase 20~~: done in Phase 21; it was noise.
- ~~Irreversible (grafted) adsorption~~: done in Phase 22; no film-Tg effect.
- ~~Thicker immobilised layers~~: done in Phase 23; even 4σ frozen doesn't help.
- ~~Why is the reach only ≈ 1σ?~~: done in Phase 24; it isn't. τα is slowed over 4–5σ near Tg; the 1τ probe missed it.
- ~~Add, don't convert~~: done in Phase 25; a frozen layer under an unthinned 5σ film gains +0.005 ± 0.008, at most ≈ +0.02.
- ~~Thinner mobile films on a frozen layer~~: done in Phase 26; a 3.8σ film on the frozen layer is below bulk, and the model is rejected. 3σ films dewet on the bare crystal.
- ~~Why the plain 3.8σ cooling curves are ragged~~: done in Phase 27; no holes, not the substrate layer, partly low SNR.
- ~~Re-check "supported films at bulk" with energy Tg~~: done in Phase 28; by energy every film is below bulk, and relative effects are robust.
- ~~Independent bulk melts~~: done in Phase 29; the reference is sound to ≈ 0.005, and the supported-film interior is at bulk.
- ~~Lateral box size~~: done in Phase 32; no effect on Tg; 4σ films dewet more in a bigger box.
- ~~Layer energy for free films~~: done in Phase 33 with bead-count layers (pooled); tracked beads labelled at one T are selection-biased.
- ~~Redo local Tg with a slow probe~~: done in Phase 35 (τα = 100τ by layer); the surface reaches ≈ 5σ by motion, the outer 1σ never freezes, and the layer at the crystal is ≥ +0.05.
- **Directional or saturating bonds** (one bond per site, like hydrogen bonds), which the simple LJ sites here don't capture.
- ~~Much longer chains (N = 1000)~~: done in Phases 37–39; bulk Tg +0.005, film Tg unchanged, annealed contacts still lost on reheating.
- ~~Thin films below 4σ~~: done in Phase 40 on ε 1.3; above bulk by energy at 2.7–3.4σ through the adsorbed layer's share. Still open on the bare crystal: they dewet, more so in a bigger box (Phases 26, 32). A Tg there needs a
  dewetting-resistant protocol (stronger adsorption or a shorter T = 1 relax).
- ~~The weak-rough Voronoi anomaly~~: done in Track D1; the half-density reference slid 0.24σ on cooling, and in substrate-fixed slices the layer is at the interior Tg (+0.005).
