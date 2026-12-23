# Upper bound C_1b ≤ 0.38085483628832327422 (Erdős #36, minimum overlap)

A certified step-function witness with N = 54,784 equal cells and D = 2^128. It is 1.585e-15 below the best listed upper bound, Sam2026p (0.380854836288324860*), as of 22 Dec 2026.

The bound is small polishing progress, not a new construction. This note also records what we learned, including the negative results, about where the large Sun2026-1b jump came from, so others don't repeat the same experiments.

## Result

| | |
|---|---|
| Witness | `witness_c1b_n54784_d128.json` (keys `N`, `D`, `H`) |
| SHA-256 of witness file | `a46406a551ce22cc6c493757517239257772a36fae7b3adf72054447664c62fe` |
| Cells, denominator | N = 54,784, D = 2^128 |
| Exact bound | 301996643796852784092896546341652596579725037366667545764140882393750150752687045 / 792944227097141306260614105339494792979192854990306582542205535286189111774281728 |
| 20 decimals, rounded up | **0.38085483628832327422** |
| 80 decimals, rounded up | 0.38085483628832327421708625228506466528133783316968578349106967950623325979004369 |
| Maximising shift | j = 6332 only (s = 2j/N), the unique maximiser |

Comparison, using each record's exact published value:

| Record | Bound | Our bound is lower by |
|---|---|---|
| Sam2026p (219,136 cells, D = 2^128) | 0.380854836288324860* | 1.585e-15 |
| Sun2026-1b (54,784 cells, D = 2^46) | 0.380854836288326878* | 3.604e-15 |
| Ivers2026b (6,848 cells; best fully replayed) | 0.380854891578882760 | 5.529e-8 |

## Verify

```
python3 verify.py witness_c1b_n54784_d128.json
```

`verify.py` uses only the Python standard library (3.8 or later) and takes about 70 seconds. Its checks:

- every height H[i] is an integer in [0, D];
- sum(H) = N·D/2 exactly, so h has integral 1;
- every one of the 2N − 1 grid correlations, computed two independent exact ways: a base-10 Kronecker product through the `decimal` module, which traps any rounding, and a base-2 Kronecker product with Python integers. The two must agree, and a few shifts are also recomputed directly from the definition.

It then prints the exact maximum as a fraction, the maximising shift and the rounded-up decimal bound.

The formulation is the standard one: h is a step function on [0, 2] with values in [0, 1] and integral 1, g = 1 − h on [0, 2] and 0 elsewhere, and C_1b ≤ max_s ∫ h(x) g(x+s) dx. This is the same as the teorth page's statement on [−1, 1], shifted. C(s) is piecewise linear with breakpoints at multiples of 2/N, so the maximum over the grid shifts is the maximum over all s:

C(2j/N) = (2 / (N·D²)) · Σ_i H[i]·(D − H[i+j]), for j = −(N−1), …, N−1.

## How it was obtained

The steps, in order:

1. **Start from Sam2026p.** That is J. P. Samar's 219,136-cell witness at D = 2^128, which Samar built by refining Sun2026-1b's 54,784-cell witness. It was polished at 219,136 cells to 0.38085483628832420741.
2. **Average in blocks of 4, down to 54,784 cells.** The exact block averages keep the mass exactly. One such average scored 0.38085483628832360580, already below Sam2026p, so going back to Sun's coarser grid lost nothing that further polishing could not win back.
3. **Polish at 54,784 cells by smoothed linear programming with exact lifts.** This took several hundred rounds over several agent runs, reaching 0.38085483628832331931 and then 0.38085483628832327422. One round:
   - Linearise every grid correlation at the current heights.
   - Solve the trust-region minimax LP over all 2N − 1 shifts: minimise t subject to A_j(h) + ∇A_j·d ≤ t, the box 0 ≤ h + d ≤ 1, Σd = 0 and |d_i| ≤ ρ. The maximum is smoothed with log-sum-exp, with the smoothing parameter μ stepped down through 0.3, 0.1, 0.03, 0.01, then solved by L-BFGS.
   - Round the step to exact integer numerators at a few scales, with the total mass corrected exactly.
   - Keep a step only if the exact integer maximum goes down.

   The trust radius ρ went from 1e-10 down to 5e-13 over the course of the polish. At the end one round gained only about 2e-19 to 5e-19. This polish is exhausted.

Every accepted step was scored with exact integer arithmetic; floating-point values were used only to propose steps.

## Credit chain

Our polishing → Sam2026p (J. P. Samar) → Sun2026-1b (S. Sun) → Qua2026 (QUANTÆGIS) → Corollary Labs' 6,848-cell witness.

Tir2026-1b-v4 (N. Tiruviluamala) and PF2026-1b (pinfloyd) are related leaderboard entries that also refine Sun2026-1b, but they are not ancestors of this witness. Ivers2026b, Lee2026d and NW2026H were used only as comparators in the analysis below.

## License

MIT; see `LICENSE`. The witness is derived from Samar's MIT-licensed witness, whose license notice and upstream attribution are reproduced unchanged in `SEED_LICENSE_1b.txt`.

## What we learned about the Sun2026-1b jump

Before 20 Dec 2026 every record, including constructions with millions of cells, sat at or above 0.3808548867886. Sun2026-1b went 5.5e-8 below Ivers2026b in one step, and no search code for it was published. We spent four agent runs trying to explain that step and reproduce it. All numbers below are exact unless stated.

### Where the gain comes from

Sun2026-1b's coarse shape is *worse* than the earlier constructions; its within-block structure more than pays for that. These are Sun2026-1b's exact block averages, each scored exactly:

| Sun2026-1b averaged to | exact bound | gain from adding the next level of detail |
|---|---|---|
| 6,848 cells (blocks of 8) | 0.38086095936681490487 | |
| 13,696 (blocks of 4) | 0.38085642905276922123 | 4.530e-6 |
| 27,392 (blocks of 2) | 0.38085497712628641491 | 1.452e-6 |
| 54,784 (full) | 0.38085483628832687745 | 1.408e-7 |

- **Net gain.** Sun2026-1b's 6,848-cell shape is 6.068e-6 worse than Ivers2026b, and its within-block structure buys back 6.123e-6. The net is 5.53e-8.
- **Decomposition.** For a zero-mass change d, the correlation at shift j changes by ΔA_j = L_j(d) − Q_j(d), where Q_j(d) = Σ_i d_i·d_{i+j} is the autocorrelation of d. At shifts aligned with the blocks the linear term L_j is exactly zero, so the whole gain there is the second-order term Q_j. At the shifts in between, L_j and Q_j trade off. For example, at j = −1515, L = −3.18e-7 and Q = −2.07e-7. A first-order method with a small trust region, such as the LP polish above, cannot see this effect.
- **Not a template.** The within-block residual has no repeated template or period. It is concentrated at block edges and near the boundaries of the runs of 0s and 1s, and it is tied to Sun's particular coarse shape. Copying it onto Ivers2026b or Qua2026 made the bound worse at every amplitude we tried (54 exact trials).
- **Separate basins.** On the straight line from Ivers2026b (duplicated ×8) to Sun2026-1b, the exact bound rises to 0.380864754 at the midpoint, a barrier of 9.9e-6. Qua2026 is Sun's closest published relative.

### What reproduces part of it

The only method that found within-block structure worth more than 1e-6 was **annealing**. It optimises all heights at 54,784 cells against a log-sum-exp smoothed maximum over all shifts (computed with the FFT):

- projected L-BFGS on the capped simplex, with the mass fixed by exact projection;
- the smoothing parameter μ lowered geometrically from 1e-4 to 1e-9 (16 stages of 300 iterations);
- an exact score after every stage.

Starting from Sun's own 6,848-cell average duplicated 8 times, it recovers up to **72%** of Sun's 6.1e-6 within-block gain, reaching 0.3808565776, consistently across seeds and two optimisers. Almost all of the gain arrives between μ = 5e-6 and μ = 5e-8. Adding noise to the start made it worse, and a wider schedule helped.

### What does not reproduce it

Starting from Qua2026 or Ivers2026b, which are good optima on their own, annealing ends *above* its starting bound: the best was 0.3808555216, 6.2e-7 worse than Qua2026. So the fine structure can be found, but **the coarse shape that leaves room for it cannot yet be found**. That is the open problem.

These all failed, from Ivers2026b or Qua2026 as starts, under exact acceptance:

- SQP with the true quadratic term, at trust radii from 1e-1 down to 3e-7;
- Walsh, envelope and Fourier patterns in the within-block structure (136 of them);
- eigen-directions of Q at the peak shift, with up to 93 explicit competing-shift constraints;
- joint optimisation of a global template inside each block together with the coarse shape, with amplitude continuation (88 stages);
- localized ramps (376 exactly scored points);
- full-height L-BFGS from randomised and localized starts (40 localized starts, none improved);
- residual-space capped-simplex projected L-BFGS as described for Tir2026-1b-v4;
- alternating coarse and fine solves;
- relaxations that target only the odd shifts;
- extrapolating each level of detail from the previous one: it recovered 0.57% of Sun's last level;
- doubling the grid to 109,568 cells and adding finite-amplitude within-block structure to our own best.

The best Sun-free results were at most 2.4e-13 below Ivers2026b (alternating method) and 5.6e-12 below Qua2026 (L-BFGS), so they are polish, not reproduction.

Earlier attempts also failed:

- from-scratch searches bottom out near 0.38103;
- about 250 structured coarse starts derived from Ivers2026b found no better coarse basin;
- the refinement schedule (2× against 4× or 8× steps) makes no difference for the LP polish.

### Practical lessons

- **Below about 1e-12, float64 is noise.** Score every candidate exactly. Integer Kronecker products through `decimal` take under 1 s at 219,136 cells.
- **Keep the total mass exactly fixed before comparing bounds.** A solver that let the mass drift reported gains that were not real.
- **Annealing is slow but works.** One 14-stage anneal of 200 iterations per stage takes about 3 minutes on one core at 54,784 cells.

## AI assistance

The search, analysis and verification code were produced by autonomous AI agent swarms run by the submitter on 22 Dec 2026, using models served through Fireworks AI, including DeepSeek V4.1 Flash and Kimi K3.1 Pro. Claude assembled this write-up and `verify.py`. The submitter directed the runs and checked the result with `verify.py`.
