# Resume note: fix/manta-exact-moments (not for commit)

## State (2026-12-09, 00:55)
- Committed, not pushed:
  - 5c97624: exact moments, the small fixture, the PARDISO one-count fix (M-662),
    M-660 and M-661, tools/manta-proxy/proxy.py, the crawl note in TODO;
  - 4ea86ed: proxy.py saves delivered.npz and takes ACCURACY_TARGET;
    tools/manta-proxy/compare.py; M-661's exact-moments rows at 5e-7 and 1e-4.
- Verified on build-moments-double, now deleted (targets _meq, meq, ContentResponse):
  - the adapter suite (-m "not long"): 24 passed, 1 skipped, 643 s;
  - PythonResponse: 4 passed, 649 s;
  - both thread-switch reproductions converge.
  - Logs: runs/manta-moments/adapter2.txt, response2.txt and repro7-*.txt.
- NOT run: PythonMantaAdapterGF1 (the `long` case). The coordinator's full gate runs it.
- The proxy pair (side by side, OMP 8 each): runs/manta-proxy/exact.txt and
  target-1e-4.txt, workdirs exact/ and target-1e-4/ (delivered.npz, proxy.json).
  Open from it: the delivered contents differ by 2.7e-3 to 3.3e-3 between the two
  targets, peaked at lines 32 to 42 of 121. Where that comes from is not measured;
  a third target (e.g. 1e-6 or 1e-5) would say which run carries it.

## Reproducers (copied to runs/manta-moments/; the scratchpad may be cleared)
- repro3.py takes SEQ TRACE. SEQ is a comma list of S<n> (solve), R (response),
  W<n> (warm from answer n) and T<n> (omp_set_num_threads). TRACE is pardiso,
  pardiso-free, pardiso-threads8 or umfpack.
- Red before the fix: OMP_NUM_THREADS=8, sequence S2,T1,S4,W2,S3 with pardiso.
- momenv2.sh was the environment for build-moments-double (deleted): rebuild a
  branch build of _meq, meq and ContentResponse and point it there.

## Next
- knots^2 and fix/session-warm-crawl: not started (the coordinator, 2026-12-08: wait
  for the user's reorder decision).
- Upstream: ~/projects/mfem-hdg-dev/doc/PARDISO-ERROR-SILENT-IN-RELEASE-FROM-MEQ.md
  is filed. Its session needs a ping (the coordinator).
