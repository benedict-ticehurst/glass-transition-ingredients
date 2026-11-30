# Project 06 review: weak claims, stale text, validation gaps (2026-11-19, after Phase 27)

A check of `RESULTS.md` / `OVERVIEW.md` against the data. Numbers marked **[new]** were computed for this review from
existing cooling files (scripts in the session scratchpad; nothing was rerun). Ranked by how much each issue matters.

## Status (2026-11-23, after Phase 36)
| item | status |
|---|---|
| 1 fit-method band | applied: Methods states a ≈ ±0.015 band for absolute thickness shifts and the five-method sign rule (used from Phase 28); Summary and result 5 quote it |
| 2 under-powered claims | applied: result 5 lists the interval behind each "within 0.01" claim; the ε 1.3–2.0 thin-film claim was redone with 30 seeds in Phase 31 (+0.035 by energy) |
| 3 rejected explanation | applied: Summary, Interpretation, result 11 and OVERVIEW item 12 (and the Phase 24 narrative) now say Phase 23's null is unexplained |
| 4 stale statements | applied: bulk references by phase, seed counts, "no film above bulk" wording, the summary figure now labelled Phases 3–17 plus a new Phases 28–36 figure (`synthesis_late.py`), probe-dependent local Tg, the PS mapping marked as order-of-magnitude |
| 5 frozen-layer gain | applied: called suggestive on its own (with the chemistry caveat); replicated at 5σ in Phase 28 (+0.0095 [+0.005, +0.014]) |
| 6 bulk from one melt | done in Phase 29: reference sound to ≈ 0.004 |
| 7 box size | done in Phase 32: no Tg effect; 4σ dewetting is box-dependent |
| 8 cooling rate | done in Phase 30: the 5σ results and substrate effect are rate-stable at 3e-4 |
| 9 which observable | done in Phase 28 (with layer PE, pair split and Phase 25's pair) and Phases 33–36 (energy and dynamic layer profiles) |
| 10 statistics | partly: pooled-curve primary statistics from Phase 33 on, bootstrap grid 0.001; multiple comparisons noted in Methods, not corrected |


### 1. The fit method moves absolute film − bulk shifts by more than the quoted ±0.01 **[new]**
- Every Tg in the project uses one recipe: a hinge on T ≤ 0.8, searched over 0.25–0.75. Refitting the 5σ data with other reasonable choices:

| method | bulk Tg | free h6 − bulk | plain h6 − bulk (48) | sites ε6 h6 − bulk |
|---|---|---|---|---|
| hinge, T ≤ 0.8 (used) | 0.4628 | −0.050 ± 0.007 | −0.009 ± 0.007 | −0.001 ± 0.009 |
| hinge, T ≤ 0.7 | 0.4494 | −0.053 ± 0.005 | **−0.021 ± 0.005** | −0.007 ± 0.007 |
| hinge, T ≤ 0.9 | 0.4737 | −0.030 ± 0.013 | +0.004 ± 0.006 | **+0.020 ± 0.011** |
| two lines, 0.22–0.36 / 0.58–0.78 | 0.4567 | −0.047 ± 0.010 | −0.013 ± 0.007 | −0.011 ± 0.008 |
| two lines, 0.22–0.32 / 0.65–0.85 | 0.4610 | −0.042 ± 0.015 | −0.010 ± 0.007 | −0.003 ± 0.010 |

- **Robust:**
  - free films are below bulk under every method (−0.03 to −0.05);
  - the substrate effect, plain − free, is +0.032 to +0.041 under every method.
- **Not robust:**
  - "supported 5σ films sit at bulk": by method, −0.021 (resolved below) to +0.004;
  - "no film above bulk": sites ε6 runs from −0.011 to +0.020.
- Bulk Tg itself moves by 0.025, because a hinge is a poor model of a curved transition. Films and bulk curve differently, so the fit choice doesn't cancel in the difference.
- **Fix:** quote a method-systematic band (≈ ±0.015 for absolute film − bulk shifts) next to every absolute claim. State the headline claims as *relative* ones (film vs free film, substrate A vs B), which survive. Or pre-declare a multi-method rule: a shift counts only if all methods agree on its sign.

### 2. "Within ≈ 0.01 of bulk from 17σ to 5σ" and "stronger adsorption gives no measurable gain" are under-powered **[new]**

| set | n | Tg − bulk | 95 % half-width |
|---|---|---|---|
| plain ε 0.78, h6 | 48 | −0.009 | ±0.014 |
| plain ε 0.78, h8 (Ph 17) | 6 | −0.002 | ±0.025 |
| ε 2.0, h8 | 6 | +0.003 | **±0.042** |
| ε 2.0, h6 | 6 | −0.000 | **±0.048** |
| plain, h10 (Ph 8 / Ph 23 d0) | 3 / 12 | −0.000 / −0.011 | ±0.040 / ±0.014 |
| plain, h20 (Ph 13) | 6 | −0.007 | ±0.012 |
| free, h20 (Ph 13) | 6 | −0.010 | ±0.008 |

- Only the plain substrate at 5σ (48 seeds) and the 17σ films meet ±0.01–0.014.
- At ε 1.3–2.0, thin films have 6 seeds and a resolution of ±0.04–0.05. So "no measurable gain from stronger adsorption" means nothing smaller than ≈ 0.04 could have been seen. That is the size of the whole free-surface effect.
- At 17σ, free (−0.010) and supported (−0.007) are indistinguishable. Saying the substrate "brings films back to bulk" at 17σ is empty: there is nothing to bring back.
- **Fix:** report these intervals in Result 5. The strong-adsorption thin-film claim needs ~30 seeds (as Phase 21 did for ε 0.78 / sites) or a weaker wording.

### 3. A rejected explanation is still presented as the explanation
- The Summary (bullet on α-relaxation), "Interpretation and limits" (second bullet) and OVERVIEW item 12 all explain Phase 23's null as "the frozen layer thins the mobile film, so the free surface gains as much as the wall".
- That is the Phase 24 additive model. Phases 25–26 tested it and rejected it (χ² 16.8, p < 0.001): adding a frozen layer *without* thinning gains ≈ 0, not +0.018.
- So Phase 23's null is **unexplained**, not explained.
- **Fix:** reword those three places. "The α-slowing is real but shows up at film level as ≤ 0.01; the additive mapping from local τα to film Tg fails."

### 4. Inconsistent or outdated statements
- **Methods, bulk reference:** "0.466 ± 0.004". From Phase 21 on, everything uses 0.4628 ± 0.0019 (18 seeds). Say which phases use which.
- **Methods, statistics:** "6 independent seeds per condition". Phases 21–27 used 18–48.
- **Result 5:** "No film exceeded bulk Tg: the highest was −0.001". This contradicts Result 8 (sites ε3 +0.007, ε6 +0.003 with 30 seeds) and the table in item 1 (ε6 +0.020 with T ≤ 0.9).
- **Summary figure:** `phase18-synthesis/figures/summary.png` covers Phases 3–17 only, but it is the only figure in RESULTS.
- **Summary, local Tg:** "+0.02 to +0.07 above the interior" is stated as fact. Phase 24 showed the probes behind it (1τ Debye–Waller, Voronoi) understate interface effects. The α-relaxation gives ≈ +0.04 within 3σ even at ε 0.78. Label it as probe-dependent.
- **PS mapping:** "−0.055 ≈ 40 K for polystyrene" scales by Tg ratio only. Simulated cooling is ~10¹⁰ K/s, and film shifts are rate-dependent. Mark it as an order-of-magnitude illustration.

### 5. "First resolved frozen-layer gain" (+0.008 [+0.001, +0.014], Phase 27) is fragile
- It is one of ~10 comparisons in Phase 27. Its lower bound is +0.001, and the pooled interval touches 0 ([+0.000, +0.016]).
- The two arms also differ in interface chemistry. Mobile beads touch ε = 1 frozen polymer in one arm and the ε 0.78 crystal in the other, so their energy curves differ for reasons other than Tg.
- **Fix:** call it "suggestive" until it is replicated. The replication is cheap: Phase 25's 5σ pair (48 + 48), rerun bit-for-bit with PE.

## B. Validation gaps that need runs

### 6. The bulk reference comes from one melt
- All 18 fixed-area bulk "seeds" (and Phase 2's) read `phase1-bulk-melt/data/equil_N50.data` and differ only in velocities. They then relax for 350τ, below the N = 50 Rouse time (≈ 900τ).
- Local structure decorrelates fast, so Tg is probably little affected. But the bulk sd (0.008) and its standard error (±0.002) are likely underestimated, and the bulk mean carries one configuration's bias.
- Films, by contrast, are built independently per seed.
- **Test:** build and equilibrate 6–12 independent N = 50 melts (Phase 1 protocol) and cool them at fixed area. If the mean or sd moves, every film − bulk number moves with it.

### 7. Only one lateral box size (30 × 30σ²)
- Dewetting and capillary modes with wavelengths above 30σ are suppressed. A 3σ film already dewets at this size, so the stability limit (and the "5σ films are fine") may be box-dependent. Capillary roughness also feeds the variance-based thickness.
- **Test:** a few seeds of h4 and h6 at 60 × 60σ²: dewetting rate, h(T) noise, Tg.

### 8. One cooling rate
- The substrate-layer filling is strongly rate-dependent (Result 4), and the film-rate test (Phase 5) was unresolved. All film − bulk shifts are at q = 1e-3.
- At minimum, the 5σ plain and free films at 3e-4 with ~20 seeds each would show whether the substrate effect is rate-stable.

### 9. Which observable is "Tg"?
- At 3.8σ, thickness and energy disagree by ≈ 0.05 about film − bulk.
- I checked whether the energy result is an artefact of the adsorption layer filling **[new]**. Removing the polymer–substrate energy makes the plain film's energy Tg slightly *lower* (−0.056 vs −0.049). So the gap is not adsorption; it is real and needs explaining.
- Phase 28 (planned) extends the energy check to 5σ, 8σ and 17σ. Suggested improvements before launching it:
  - **record layer-resolved PE** (pe/atom by z-chunk), to see whether the energy shift is carried by the free-surface beads;
  - **split polymer–polymer from polymer–substrate energy** in the output (easy: `Ead` is already there for rough films);
  - **add Phase 25's 5σ under/plain pair** (96 runs), to replicate item 5.

### 10. Statistics details
- Per-seed hinges are heavy-tailed (Phase 26: per-seed mean and pooled disagree by 0.02), yet Welch t on means is the primary test. Pre-declare a robust primary statistic (pooled curve, or median with a bootstrap interval).
- Pooled-curve bootstrap intervals are quantised on a 0.002 grid (e.g. "[−0.020, +0.000]"). Use a finer grid or a continuous minimiser.
- No correction for multiple comparisons. With ~5 graded predictions per phase over 15 phases, single "resolved" results at the 95 % edge (items 1 and 5) should be read with that in mind.

## C. What held up when checked

- **No dewetting in earlier work [new]:** all 1073 glass films in the project were scanned. Only the 6 known Phase 26/27 h4 films have holes, so no earlier result used a broken film.
- **Free-film Tg reduction and the plain − free substrate effect** are robust to the fit method (item 1).
- **Reproducibility:** reruns from saved states are bit-identical (Phase 27, 114 of 114; Phase 28 pilot, free and rough h6 seed 7, 2 of 2).
- **Energy-vs-thickness gap** is not caused by the adsorption energy (item 9).
- **Pre-registration discipline:** predictions were written before the data from Phase 11 on, and failed predictions are reported as such.

## Suggested order
1. **Doc fixes (items 1–5), no runs:** add a systematic band, reword the cancellation explanation, fix the stale numbers, regenerate the summary figure through Phase 27.
2. **Independent bulk melts (item 6):** cheap, and every comparison depends on them.
3. **Phase 28 with the additions in item 9.**
4. **Box size (item 7) and a second cooling rate (item 8)** for the 5σ claims.
5. **~30 seeds for ε 2.0 at h6** if the "stronger adsorption doesn't help" claim is to stay (item 2).
