# The condensation cache beside a live potential face constraint: keep what does not move

**A draft for `../../mfem-hdg-dev`, held in MEQ's tree and not sent.** At
3–9 % of setup + solve on one core and 0–4 % at eight threads, the saving
does not justify upstream's work. It is ready to send if profiling ever
gives `ComputeH` a larger share: re-measure with M-631's protocol, update
the tables below, and the user delivers it to that tree as
`doc/HDG-PARTIAL-CONDENSATION-CACHE-FROM-MEQ.md`. MEQ does not write into
that tree. The measurements behind it are MEQ's M-631.

## What MEQ sees

`MixedSystemHybridization::CanCacheCondensation()` (`MixedSystemHybridization` in
the installs, `14230f06bb`) refuses whenever `c_nlfi_p` is set:

```cpp
// A non-linear face constraint rewrites E, G and H at every gradient, and
// three of the six cached products are built from them.
if (c_nlfi_p || c_nlfi) { return false; }
```

On the host, MEQ's default stabilisation is state dependent:
`τ = max( τ_b, θ (|K|/|∂K|)/(k+1) c₊(x, ψ) )`, where c₊ is the positive part
of the source's reaction `(1/R) ∂F/∂ψ`. It is installed through
`MixedSystemForm::SetFaceConstraintMode( FaceConstraintMode::Live )`, so it fills
`c_nlfi_p`. Every one of the JCP paper's cases runs at this default, and on
every one `--profile` prints `condensation cache NO`. That includes the seven
fixed-boundary cases and the DIII-D free-boundary machine. So every gradient
redoes, per element:

- `getrs( nq, np )` for A⁻¹(∓Bᵀ);
- `getrs( nq, nt )` for A⁻¹Cᵀ;
- the products `Bg·A⁻¹Cᵀ`, `Ctᵀ·A⁻¹(∓Bᵀ)` and `Ctᵀ·A⁻¹Cᵀ`.

Here n_k = (k+1)(k+2)/2, np = n_k, nq = 2 n_k and nt = 3(k+1). None of these
depends on E, G or H. Keeping them would take ComputeH per gradient to
0.41–0.60 of its present cost on one core. That is 3.2–8.9 % of setup +
solve across the eight cases at k = 1–4, and 0–4.1 % at eight threads. By
the argument below the answer is the same to the bit; that is not measured,
because nothing is built.

MEQ cannot hand the term over as linear. τ moves with ψ through c₊, so a
frozen τ would be another discretisation, and its Jacobian would lack
`EvalGrad`'s ∂τ/∂ψ. On the paper's circular case the default does raise τ:
the answer moves from the `Tau = 1` answer by 1.0e-2 in the ψ coefficients
(3.4e-5 in `psi_ax`) at k = 1, and by 1.9e-8 at k = 4. On MAST-U, the
high-β ST and the negative-triangularity case, τ stays at τ_b to round-off.

Under `--device` MEQ uses the fixed τ_b and refuses the following one. There `c_bfi_p` is linear, and the existing cache is taken.

## Why most of the cache is still valid

- **What the live constraint writes.** It reaches the gradient through
  `ConstructGrad()` → `AssembleHDGGrad( el, FTr, NonlinearFormIntegrator &, … )`.
  That routine writes D (`D += blk`), E, G and H, and nothing else. It never
  touches `Af_data`, `Bf_data`, `Bg_data`, `Bnl_data` or `Ct_data`.
- **A stays factored.** `c_nlfi_p` does not move `lop_type` off `PotNL`: only
  `c_nlfi` does, in `Finalize()`. A is therefore factored once by
  `InvertA()`, and `ComputeElementH()` skips `LU_A.Factor()` on a gradient.
- **So these are invariant until `Reset()`,** exactly as they are under a
  linear constraint:
  - A⁻¹(∓Bᵀ);
  - A⁻¹Cᵀ;
  - `Bg·A⁻¹Cᵀ` before E is subtracted;
  - `Ctᵀ·A⁻¹(∓Bᵀ)` before G is added, zero on a boundary-condition row;
  - `Ctᵀ·A⁻¹Cᵀ`.
- **What moves is little.** The serial route already adds H afresh on every
  gradient (`H_l += H_f`). E and G are the only moving blocks the cache bakes
  in: E into `BAiCt_all` (the bracket) and G into `CAiBt_all`. The batched
  face-pair route bakes them into `bt_bracket` and `bt_CAiBt`.
  `bt_Hconst` is −C A⁻¹Cᵀ alone.

## The change asked for

Your judgement on the how; this is our reading of the smallest version.

1. **`CanCacheCondensation()` admits `c_nlfi_p`,** and
   `boundary_constraint_pot_nonlin_integs` with it: both reach the gradient
   only through the routine above. It keeps refusing `c_nlfi` and
   `boundary_constraint_nonlin_integs`, whose `AssembleHDGGrad(
   BlockNonlinearFormIntegrator &, … )` adds `elmat_A` into `Af_data`. Every
   other clause stays as it is: `PotNL`, `Bnl_empty`, `!m_nlfi && !m_nlfi_u`
   and `NE > 0`.
2. **`CondensationCache` records that its face blocks are live** (a flag such
   as `eg_live`, set by `EnsureCondensationCache()`). With it set:
   - **The fill** stores `Bg·A⁻¹Cᵀ` in `BAiCt_all` and `Ctᵀ·A⁻¹(∓Bᵀ)` in
     `CAiBt_all`, without E and without G.
   - **Every gradient, fill or replay,**
     - copies the bracket slice into `ws.BAiCt_all` (the copy is already
       there), subtracts E face by face, then calls `LU_S.Solve()`;
     - copies the `CAiBt_all` slice into `ws.CAiBt_all` and adds G face by
       face. The cache slice must not be added into in place.
   - **`CAiCt_all`, `AiBt_all` and `AiCt_all`** replay as they do today.
     H is added as it is today.
3. **The batched face-pair route** (`ComputeElementsHBatched()`) has two
   options, and the first is enough for MEQ, which reaches only the serial
   route on the host:
   - pass it `cc = NULL` when the face blocks are live, which is today's
     behaviour; or
   - make the same split: snapshot `bracket_c` before `BAiCt -= E_el` and
     `CAiBt_c` before `CAiBt += G_el`, then gather and apply E and G on
     every pass.

   `FactorElementsBatched()`'s replay of A⁻¹(∓Bᵀ) is valid under a live
   constraint as it stands.
4. **A way for the caller to tell which cache it has,** e.g.
   `CondensationCacheHoldsFaceBlocks()` or an enum
   `{ None, Full, FaceBlocksLive }`. MEQ prints it in `--profile` beside
   `condensation cache`.
5. **A replay counter for the serial route,** like `GetBatchedAiBtSolves()`
   and `GetBatchedFaceFills()`. A cache cannot be told from a recomputation
   by its answer, so a test can only assert that the replay fires by
   counting.

## Why it is bit-identical

Uncached, the serial route computes:

- `mfem::Mult( Bg, AiCt_w, bracket_w )` into `ws.BAiCt_all`, then
  `bracket_f -= E`;
- `MultAtB( Ctf, AiBt, CAiBt_f )`, then `CAiBt_f += G`.

Item 2 runs the same two products, on the same operands with the same calls,
into the cache's slice instead. It then copies the result and applies the
same E subtraction and G addition in the same order. A⁻¹(∓Bᵀ), A⁻¹Cᵀ and
`Ctᵀ·A⁻¹Cᵀ` replay as the existing cache replays them, which is already bit
for bit (the comment above `mfem::AddMult( Bg, AiBt, D )` says so). So the
cached and uncached routes give the same H to the bit, and so the same
Newton history.

**Acceptance, upstream:** a `PotNL` problem with an `HDGDiffusionIntegrator`
on the live slot under a state-dependent `HDGStabilization`. The trace
operator and the Newton history must be `BitwiseEqual()` with the cache and
without it, and the counter must show one fill and `N − 1` replays.
`Reset()` must drop the cache. `tests/unit/fem/mixed_system_plain_npc.hpp` (around
line 1641) and `test_mixed_system_batched_residual.cpp` (around line 876) already
build a problem on the live slot, and may serve as the starting point.

**Acceptance, MEQ:** on the seven fixed-boundary cases and `machine-f-diiid`
at k = 1–4, every float variable of the `.nc` must be bit-identical to
today's at a fixed thread count, with the same Newton counts.
`condensation cache` must read yes.

## What it is worth, measured

The linked MFEM cannot switch the cache off, so the two arms are one binary
(MEQ `main`, `2d267d2`) under two configuration keys:

- **live** is the shipped file: following τ, cache refused.
- **fixed** adds `Tau = 1.0`: τ = τ_b, a linear constraint, cache taken.

The table compares only `--profile`'s `ComputeH` leg per gradient. A
gradient-mode `ComputeElementH()` does the same arithmetic whatever τ's
value is; whether the cache is live is the only difference. The other legs
are not compared, because the live arm also assembles the face gradient per
face. The two arms take the same Newton count on every rung.

**One core.** The configurations are `race_desc.meq_config( stem, out, k, 0,
grid=65 )`. Each cell is the minimum of 7 runs, with the arms interleaved in
alternating order. `OMP_NUM_THREADS=MKL_NUM_THREADS=1`, `OMP_WAIT_POLICY=passive`,
pinned to cpu 12, 1-minute load 0.8–1.2.

- **The "replay / uncached" column** backs out one replayed gradient. It
  assumes the fill gradient costs what an uncached one does:
  r = (N·fixed − live)/(N − 1).
- **The projected saving** is (N − 1)(live − r) over the live run's own
  gradients.
- **The ComputeH leg is printed to the millisecond,** so k = 1 cells carry
  ±0.2 ms per gradient.

| case | k | Newton (gradients) | ComputeH per gradient, live → fixed (ms) | replay / uncached | projected saving (ms) | of setup + solve (live, s) |
|---|---|---|---|---|---|---|
| `fixed-h-circular` | 1 | 5 (5) | 5.40 → 3.40 | 0.54 | 10 | 4.4 % of 0.227 |
| `fixed-h-circular` | 2 | 5 (5) | 9.60 → 5.80 | 0.51 | 19 | 5.6 % of 0.342 |
| `fixed-h-circular` | 3 | 5 (5) | 16.00 → 9.20 | 0.47 | 34 | 6.2 % of 0.545 |
| `fixed-h-circular` | 4 | 4 (4) | 28.75 → 17.00 | 0.46 | 47 | 6.4 % of 0.737 |
| `fixed-f-diiid` | 1 | 4 (4) | 7.50 → 5.25 | 0.60 | 9 | 3.2 % of 0.278 |
| `fixed-f-diiid` | 2 | 4 (4) | 13.50 → 8.75 | 0.53 | 19 | 4.5 % of 0.418 |
| `fixed-f-diiid` | 3 | 4 (4) | 23.00 → 14.00 | 0.48 | 36 | 5.4 % of 0.671 |
| `fixed-f-diiid` | 4 | 4 (4) | 40.00 → 23.50 | 0.45 | 66 | 6.5 % of 1.014 |
| `fixed-g-mastu` | 1 | 5 (5) | 11.60 → 7.60 | 0.57 | 20 | 4.0 % of 0.501 |
| `fixed-g-mastu` | 2 | 5 (5) | 21.00 → 13.20 | 0.54 | 39 | 5.0 % of 0.780 |
| `fixed-g-mastu` | 3 | 5 (5) | 35.80 → 20.80 | 0.48 | 75 | 6.0 % of 1.256 |
| `fixed-g-mastu` | 4 | 5 (5) | 62.40 → 35.00 | 0.45 | 137 | 7.3 % of 1.867 |
| `fixed-i-st-highbeta` | 1 | 6 (6) | 7.67 → 4.83 | 0.56 | 17 | 4.9 % of 0.345 |
| `fixed-i-st-highbeta` | 2 | 6 (6) | 13.50 → 8.00 | 0.51 | 33 | 6.1 % of 0.541 |
| `fixed-i-st-highbeta` | 3 | 6 (6) | 23.00 → 12.33 | 0.44 | 64 | 7.3 % of 0.881 |
| `fixed-i-st-highbeta` | 4 | 6 (6) | 40.00 → 20.50 | 0.41 | 117 | 8.9 % of 1.314 |
| `fixed-j-shaped-highbetap` | 1 | 4 (4) | 7.50 → 5.25 | 0.60 | 9 | 3.5 % of 0.257 |
| `fixed-j-shaped-highbetap` | 2 | 4 (4) | 13.25 → 8.50 | 0.52 | 19 | 4.8 % of 0.396 |
| `fixed-j-shaped-highbetap` | 3 | 4 (4) | 22.50 → 14.25 | 0.51 | 33 | 5.1 % of 0.651 |
| `fixed-j-shaped-highbetap` | 4 | 4 (4) | 39.75 → 23.25 | 0.45 | 66 | 6.7 % of 0.983 |
| `fixed-k-negtri-beta1` | 1 | 6 (6) | 7.67 → 4.83 | 0.56 | 17 | 4.7 % of 0.359 |
| `fixed-k-negtri-beta1` | 2 | 6 (6) | 14.00 → 8.33 | 0.51 | 34 | 5.7 % of 0.596 |
| `fixed-k-negtri-beta1` | 3 | 6 (6) | 23.67 → 12.67 | 0.44 | 66 | 7.1 % of 0.936 |
| `fixed-k-negtri-beta1` | 4 | 6 (6) | 41.50 → 21.17 | 0.41 | 122 | 8.5 % of 1.436 |
| `fixed-l-soloviev-st` | 1 | 5 (5) | 8.20 → 5.40 | 0.57 | 14 | 4.2 % of 0.337 |
| `fixed-l-soloviev-st` | 2 | 5 (5) | 15.40 → 9.00 | 0.48 | 32 | 6.0 % of 0.531 |
| `fixed-l-soloviev-st` | 3 | 5 (5) | 25.80 → 14.40 | 0.45 | 57 | 6.6 % of 0.866 |
| `fixed-l-soloviev-st` | 4 | 5 (5) | 43.80 → 24.60 | 0.45 | 96 | 7.6 % of 1.266 |
| `machine-f-diiid` | 2 | 2 (11) | 44.09 → 22.45 | 0.46 | 238 | 4.6 % of 5.199 |

**Eight threads,** threaded assembly, `OMP_NUM_THREADS=MKL_NUM_THREADS=8`, passive,
on cpus 0, 2, 4, 6, 8, 10, 12 and 13. Otherwise the protocol is the same. The
1-minute load is 1.0–2.6. The leg is threaded and short, so these cells sit
near the profile's 1 ms resolution.

| case | k | ComputeH per gradient, live → fixed (ms) | projected saving (ms) | of setup + solve (live, s) |
|---|---|---|---|---|
| `fixed-g-mastu` | 1 | 5.80 → 5.20 | 3 | 1.6 % of 0.193 |
| `fixed-g-mastu` | 2 | 7.80 → 7.20 | 3 | 1.1 % of 0.269 |
| `fixed-g-mastu` | 3 | 10.80 → 9.20 | 8 | 2.0 % of 0.407 |
| `fixed-g-mastu` | 4 | 16.80 → 11.80 | 25 | 4.1 % of 0.604 |
| `fixed-h-circular` | 1 | 2.60 → 2.60 | 0 | 0.0 % of 0.111 |
| `fixed-h-circular` | 2 | 3.60 → 3.40 | 1 | 0.7 % of 0.143 |
| `fixed-h-circular` | 3 | 4.80 → 4.20 | 3 | 1.5 % of 0.202 |
| `fixed-h-circular` | 4 | 7.25 → 6.00 | 5 | 2.0 % of 0.251 |


**The control: the leg does not depend on τ's value.** It is run on MAST-U
and circular at k = 1–4. A third arm, `TauFollowsReaction = 1e-12`, keeps the
live constraint (cache refused) while τ = τ_b exactly, as in the fixed arm.

- **Its ComputeH per gradient is the default arm's.** On MAST-U it is 11.6,
  21.0, 35.0 and 61.8 ms, against 11.6, 21.0, 35.8 and 62.4 ms.
- **Its answers agree with the fixed arm's to round-off:** worst 1.5e-12 in
  B_R, `psi_ax` within 1.0e-15, with the same Newton counts.

**The projected saving** assumes that the partial cache's replay costs what
the full cache's does. On top of that replay it adds two element-sized
additions and a copy of nt·np doubles per element per gradient (450 doubles
at k = 4). That is negligible against a condensation of about 24 µs per
element at k = 4 (M-630), but it is **not measured**.

## Memory

The partial cache uses the existing cache's own layout per element:

| k | nq·np (A⁻¹Bᵀ) | nq·nt (A⁻¹Cᵀ) | np·nt + nt·np (the two products) | nt² (Ctᵀ·A⁻¹Cᵀ) | total, kB per element |
|---|---|---|---|---|---|
| 1 | 18 | 36 | 36 | 36 | 1.0 |
| 2 | 72 | 108 | 108 | 81 | 3.0 |
| 3 | 200 | 240 | 240 | 144 | 6.6 |
| 4 | 450 | 450 | 450 | 225 | 12.6 |

Measured, peak RSS (`/usr/bin/time`, minimum of 7). The rise is the fixed arm's
full cache, and it matches the layout:

| case | k | elements | peak RSS live → fixed (MB) | rise (MB) | cache layout predicted (MB) |
|---|---|---|---|---|---|
| `fixed-h-circular` | 2 | 1086 | 59.3 → 62.3 | 3.1 | 3.1 |
| `fixed-h-circular` | 4 | 1086 | 98.1 → 113.0 | 15.0 | 13.0 |
| `fixed-g-mastu` | 2 | 2355 | 79.8 → 86.9 | 7.1 | 6.6 |
| `fixed-g-mastu` | 4 | 2355 | 171.1 → 203.4 | 32.3 | 28.3 |


## Under a Device

MEQ refuses `TauFollowsReaction` under `--device` and uses the fixed τ_b
there (`Run::Impl::followingTheta()`). So in MEQ the live constraint never
meets a Device, and the existing full cache is what a device run takes.
Item 3's first option, `cc = NULL` on the batched route, is enough for MEQ.

## What MEQ does when it lands

- `GradShafranovSolver::condensationCacheTaken()` reads the new predicate,
  and `--profile` says which cache was taken.
- M-631 is re-measured as a direct comparison of the two builds: the `.nc`
  to the bit, setup + solve at one and eight threads, and peak RSS.
