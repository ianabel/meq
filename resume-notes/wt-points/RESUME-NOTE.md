# Resume note: slot 1 in wt-points (not for commit)

## State (2026-12-16)
- wt-points is on fix/band-cap-inner-label at 0f3db0d (task done, reported). The
  branch goes to a merge gate after this commit: keep the change small.
- feat/band-psi-elements (e9fcd4f, M-694): reported; DO NOT TOUCH further.
- Task (coordinator 2026-12-16): RunSession's theDeliveredContentsConvergeToTheContentsAskedFor
  asserts the first knot interval (psi_N < 1/16, the 17-knot test's) falls with the knots
  (9, 17, 33 at k 3, PlasmaSize 0.1); the lines beyond it under h and k. Uncommitted in
  tests/convergence/RunSession.cpp. Run: scratchpad/tie4/runs.sh -> tie4/runs.out,
  tie4/RunSession.log (7.55 GB peak measured before: tight against the 8 GB watchdog).
- If green: remove RunSession's line from tests/known-red.txt. Else rewrite its reason.
- M-693: its delivered table is the 25 x 25 band (runs/manta-points/tie-c*); slot 2's
  8a10fe9 runs (runs/dcf/base-c*) are on the proxy's default 65 x 65 band. Same source
  (tie-src.patch == f2a5367's src diff). Rewrite M-693's figures to the default band, keep
  the 25 x 25 rows labelled. Confirmation runs re8a-c8, re8a-c16 (25 x 25 at 8a10fe9).
- M-695 belongs to slot 2: don't take it.
