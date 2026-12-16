# Resume note: fix/delivered-convergence-floors (not to be committed; delete on resume)

Updated 2026-12-16, slot 2. Task (coordinator): M-693's delivered floors —
which of field mesh / W fit / request kinks; one-change controls, 2x2 cross
where two interact; propose the fix; do NOT change the tie.

## Heads
* worktree wt-dcf, branch fix/delivered-convergence-floors from 8a10fe9;
  uncommitted PROBES: MEQ_PROBE_WFIT (Run.cpp deliverContents writes x, Psi,
  delivered, W_fit, V_fit per species per line), MEQ_PROBE_FIT_REFINEMENT
  (Run.cpp ContentSystem construction), ContentSystem::fittedWeights.
* build builds/wt-dcf (meq meq-run _meq); scratchpad dcf-build.sh, dcf-run.sh
  (watchdog 8 GB), chains dcf-chain*.sh.
* runs/dcf: request.py, smooth.py (deg-15 Chebyshev stand-in), miss.py,
  decompose.py (offline, interpolated W_line), exact.py (probe split),
  proxy-x.py (PROXY_TABLE_EXTRA, REQUEST=smooth).

## Found so far
* Build deterministic (base-c16 twice, bitwise). Slot 1's tie-c16 differs
  by 2.9e-4: M-693 ran another code state.
* Exact split base ladder (x>=0.1, N_D): projection 4.5e-3, 6.8e-4, 3.1e-4,
  1.3e-4 (falls to the kinks' ~1.5e-4); weight W_line-W_fit 1.9e-3, 3.2e-4,
  4.4e-4, 4.2e-4 = the floor. At x=0 the weight is the whole N_D miss.
* Request has value jumps 1e-4..2.6e-4 and slope jumps ~0.1 at 8-faces.

## Result (2026-12-16 ~13:00)
* Floor away from the label = W_fit (HDG volume moments) vs W_line (band):
  field error. Field ladder c16 weight 3.2e-4, 1.3e-4, 8.3e-5 (0.05/.035/.025);
  c32 4.2e-4 -> 2.1e-4 (0.035); k2-c32 3.2e-3. W_line moves 2e-5 from .035 to
  .025, W_fit 1.9e-4. Not fit space (fit2 no change), not moment order (mom8
  4.6e-8), not line nodes (129: 1.7e-5).
* Kinks: projection floor ~1.3-1.6e-4 away; smooth request -> 1.6e-5.
* Label: W_fit on first 2 intervals (1-D rows swap); field moves it; the rest
  is the tie's projection (2e-3 at c32, falls with knots).
* Proposal: rows read W, V from the band (consistent with delivered);
  offline estimate N_D x>=0.1 smooth 3.0e-3, 2.9e-4, 6.9e-5, 4.1e-5.

* k ladder c32 weight x>=0.25: 3.16e-3, 4.21e-4, 6.46e-5 (k 2,3,4); label
  N_D -1.29e-2, -8.3e-3, -5.0e-3 (k does not move the label; h does).
* Probes committed fe6da27.

## Next
Recorded and committed: M-695, TODO item (fix awaiting the user), plan
section 8.5.3 corrected, tools/manta-proxy/split.py, proxy.py hooks
(4520c74, on fe6da27). Stopped per the coordinator; the fix waits on the
user. Worktree and builds/wt-dcf stay until then.
