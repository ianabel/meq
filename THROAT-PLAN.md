# Throat plan: each open field line ends at its own B maximum

**Status: planned, not started. Not queued.** It builds on the inverse band
(`INVERSE-EQUILIBRIUM-PLAN.md`, `src/meq/InverseBand*`) and on the
support-side throat reading (branch `draft/throat-two-valued`, unbuilt and
older than the box's plane ends; the user's rule is that a mirror throat is a
smooth single maximum). Its consumer is MaNTA's tier-1 coupling
(`MANTA-EQUILIBRIUM-PLAN.md`, DM4 and DM6).

**Its first stage is not needed for the shape beside the throat**: B along a
line is a fit that reads no point on an end face
(→ **[M-787](MEASUREMENTS.md#m-787)**), and `B_throats` passes `MirrorGeometry`
on the plane ends (→ **[M-691](MEASUREMENTS.md#m-691)**). `TODO`, *B along a
served line has one well*, holds what is left of it.

## The goal

MaNTA's per-half coordinate s is 0 at the midplane and ±1 at the throats.
The throat is the line's maximum of |B| on each side of the midplane, the
mirror point that sets the loss boundary. Today a served line ends where the
inverse band ends: at the box's meshed end face on each half
(`BandEnds`). That face lies near the B peak, but not at it. When the peak
lies short of the face, or beyond it, `MirrorMaximumOffThroat` is set and the
line still ends at the face.

After this plan, every served line ends exactly at its own B maximum on each
half:
- its s, nodes, L per half, V′ and the throat's R and B are those of the line
  from midplane to throat;
- where the maximum lies beyond the box, the line is extended to reach it, and
  a flag says that was done.

## Why the rescale is cheap

The band's σ is normalised arc length along each line, enforced by the
solve's arc-length condition, not fitted. So moving a half's end from the box
face to its maximum is affine in σ. With σ₀ the midplane's σ and σ_max the
maximum's, the new per-half coordinate is

    s = ( σ − σ₀ ) / ( σ_max − σ₀ ),

exact on the band's own map. No re-solve is needed while the maximum lies
inside the band. Each line:

1. **Find σ_max on each half**, the root of ∂_σ|B| = 0 along the line, with
   ∂²_σ|B| < 0 there. The map X(σ) is the band's Chebyshev series. |B| is
   read from q̃ at the line's points: the support side's q̃ wherever a point
   lies on a meshed end face (`draft/throat-two-valued`). The tolerance
   follows `[accuracy] Target`.
2. **Resample on [σ₀, σ_max]**: the session's CGL nodes in s, by evaluating
   the series. That is cheap and exact, and needs nothing beyond the band.
3. **Recompute the slots** on the truncated line: R_j, Z_j and B_j at the
   nodes; L per half; V′ = 2π∫dl/B over [σ₀, σ_max] on each half; the
   throat's R and B. The dR/dV route (q̃ along each line) integrates over the
   same range.

## A maximum beyond the box: extend, and flag it

The plasma support ends at the box's meshed end faces. Beyond them the mesh
continues, in vacuum, out to the semicircular boundary Γ (the region where
F = 0). There ψ_h, q̃ and ψ_c exist, and the field lines continue. When B is
still rising at the end face, the line's maximum lies in that region.

**What MEQ does: extend the band into the region between the box's end and
Γ, and set a flag.**
- **The band's σ domain on that half gains one more domain.** It runs from
  the box's end face to an outer end curve inside Γ_h. Its split sits exactly
  at the end face, so F's jump there (the support's cutoff to 0) is a domain
  boundary and not a kink inside a Chebyshev domain. The outer end curve
  needs a rule: for example a fixed fraction of the way to Γ_h, or the
  surface where ∂_σ|B| first changes sign, found from a first solve. The
  extended domain's data are ψ̃ + ψ_c from the mesh, as for the rest of the
  band.
- **σ_max is then found on the extended line**, and the line is rescaled to
  it as above.
- **The flag:** a status bit, alongside `MirrorMinimumOffMidplane` and
  `MirrorMaximumOffThroat`, for example `MirrorThroatBeyondSupport`. It goes
  per half and per line, in the snapshot, the `_surfaces.nc` and Python,
  together with how far the throat lies beyond the box face, in arc length
  and in z.
- **The user's choice:**
  - accept the extended lines; or
  - **remesh and resolve:** move the box's ends to the throats (or past them)
    and solve again, so the support covers the whole line.

  MEQ reports. It never moves the box itself.

**B still rising at Γ: the solve is flagged as bogus.** If a line's |B| is
still increasing where the extended domain meets Γ_h, the throat lies outside
the computational domain. A domain that doesn't contain the mirror's throats
doesn't pose the mirror, so the equilibrium is not a valid answer.
- The run carries a run-level flag (for example `MirrorThroatOutsideDomain`)
  in the snapshot, the `.nc` and the `_surfaces.nc`, naming the lines and
  halves affected and B's slope at Γ_h.
- The driver exits non-zero with a message saying the domain must be enlarged
  so that Γ lies beyond the throats. Python raises.
- No served line is cut at Γ_h as if that were its throat.

## Consistency with the content route

MEQ's source fills the support box. MaNTA's content V′⟨n_s⟩ is an integral
along its lines, midplane to throat.
- **Throat inside the box:** the plasma between the throat and the end face
  is in MEQ's equilibrium but not on MaNTA's lines. That sliver is what the
  rescale exposes.
- **Throat beyond the box:** the line includes vacuum that carries no
  plasma, which is consistent, since n_s vanishes there.

The sliver is not corrected inside this plan. It is reported per line, as the
fraction of the line's content between throat and face, and the remesh option
above removes it by putting the box's ends at the throats. The content route
(`MANTA-EQUILIBRIUM-PLAN.md` §8.5) reads the support's volume; MC-7b, the
line-by-line content solve, would read the lines themselves.

## Derivatives (tier 1)

E′ (MC-6) gains σ_max's motion by the implicit-function step

    δσ_max = − δ( ∂_σ|B| ) / ∂²_σ|B|,

with δ(∂_σ|B|) assembled from the band's tangent and q̃'s state derivative,
as `InverseBandFamilyTangent` assembles δB. The affine map then carries δσ₀
and δσ_max into every resampled slot.
- **∂²_σ|B| < 0 is required,** and it is the same condition as *one smooth
  maximum, B_max(1 − a x²)*. Where it fails, the rescale refuses by name
  rather than dividing by a vanishing curvature.
- **q̃'s gradient jumps at element faces,** so when σ_max crosses one, E′ is
  one-sided. These are the same kinks as the measured B_j kinks (M-593).
- **In the extended domain,** E′ also carries the extended domain's band
  tangent. Its σ split at the end face is fixed geometry, with no motion.

## Stages

| stage | what | acceptance |
|---|---|---|
| TH-0 | land `draft/throat-two-valued` (q̃ two-valued on the meshed end faces) | B_throats back to its support-side rate; one smooth maximum per half (dB/ds → 0 at the maximum under refinement, exactly one local maximum next to it) |
| TH-1 | σ_max and the affine rescale inside the band; the slots recomputed | circle closed form with a prescribed B profile: σ_max and every slot to the band's truncation; on the shipped mirror, every line's served end is its B maximum to the accuracy target; MaNTA's s = ±1 at the maximum |
| TH-2 | σ_max's tangent in E′ | `MirrorFamilyTangent` with the rescale, against Richardson differences, at the existing bound; the refusal where ∂²_σ\|B\| ≥ 0 |
| TH-3 | the extended σ domain beyond the box end, the flag, and the bogus-solve flag | a fixture whose B peak lies beyond the box: the extended line ends at its maximum; the flag is set with its distance; the extended band's convergence in its σ count; with the box remeshed to the throats, the flag clears and the lines agree with the extended ones to the discretisation. A fixture whose Γ lies inside the throats: the run is flagged bogus, the driver exits non-zero, and Python raises |
| TH-4 | the content sliver reported per line | the sliver against a direct quadrature of each line; zero on a box whose ends are at the throats |

Each stage is double first, with single owed as the project's rule says, and
every tolerance derives from `[accuracy] Target`.

## Open questions

1. **The extended domain's outer end curve:** a fixed fraction of the way to
   Γ_h, the first sign change of ∂_σ|B|, or a user key?
2. **The sliver:** whether a threshold on it should warn by default, as the
   band-edge ratio does.
