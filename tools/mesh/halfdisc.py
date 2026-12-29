#!/usr/bin/env python3
"""A half-disc reaching the axis, with rectangular coils MESHED TO, for FB-6.

WHY A MESHING LIBRARY AT ALL.  Everything MEQ has meshed so far came from
`mfem::Mesh::MakeCartesian2D` -- a rectangle of triangles -- with curved and
non-rectangular geometry reached by the extension technique on top of it.  Free
boundary needs something that grid cannot be: a SEMICIRCLE centred on the axis,
reaching R = 0 EXACTLY, with the coil rectangles as their own subdomains.

    R = 0 IS NOT A CONVENIENCE, IT IS WHAT MAKES THE DECOUPLING LEGAL.
    docs/free_boundary.rst, The exterior on a semicircle, expands the exterior
    field in Gegenbauer functions of order -1/2 on a semicircle CENTRED ON
    THE AXIS; the expansion is a statement about that geometry and about no
    other.  A domain stopping at R = 0.05 is not a slightly worse version of
    it -- the basis does not span the exterior of that shape, and
    meq::ExteriorDtN's diagonal symbol is not the DtN map of it.  So `--rho` sets Gamma's radius and the flat side is
    the axis itself, and `--check` asserts on `R == 0.0` EXACTLY rather than on
    a tolerance, because a mesh that merely comes close has a different
    exterior problem and nothing downstream would say so.

WHY GMSH, AND WHY PYTHON.  MFEM reads gmsh's format natively --
`Mesh::ReadGmshMesh`, no converter -- so the coupling between MEQ and the
mesher is a FILE and nothing else.  gmsh ships a C++ API and a Python module,
and the Python module is ctypes over the same `libgmsh.so`, generated from the
same `api/gen.py`: identical function set, identical meshes, the same code doing
the work.  So linking it into `meq_core` would buy no capability and would cost
`libgmsh-dev` as a build dependency, on a tree whose CI cannot build the solver
at all.  This is a tool that writes a file, which is the whole interface.

Nothing here is MEQ-specific beyond the defaults; it is a plain gmsh script.

    python3 halfdisc.py --rho 1.5 --size 0.15 \
        --coil 0.90 -0.86 0.25 0.12 --coil 0.90 0.74 0.25 0.12 \
        --plasma 0.6 0.0 0.45 0.65 --plasma-size 0.04 -o machine.msh


THE COILS ARE MESHED TO RATHER THAN CUT
---------------------------------------

FB-2's finding applied rather than a convenience.  A conductor's geometry is
PRESCRIBED INPUT -- it does not move with the solution -- so it can always be
aligned to, and aligning it took the measured rates from 1.33 / 1.27 / 1.09 to
1.99 / 2.88 / 3.01.  Only the plasma support genuinely moves, and FB-4 measures
what that costs.  `occ.fragment` is what does it: it splits the disc along the
coil rectangles so their edges are mesh edges.


`--limiter` MESHES THE LIMITER CIRCLE IN, AND THE EQUILIBRIUM IT ENABLES IS OPEN
-------------------------------------------------------------------------------

Same argument as the coils, one line further: a limiter is prescribed input too,
so it can be aligned to.  What that is FOR is the limiter as a CURVE --
`psi_bnd = max psi` over it, with the contact found rather than prescribed,
which is what every production free-boundary code does and what would take
`freegs4e`'s own grid artefact out of MEQ's comparison against it
(CLAUDE_FB.md, FB-6 is beaten).

THE SOLVER HALF IS BUILT NOW -- `LimiterConstraint::LocatedContact`, reached
from a file as `[boundary.limiter] SurfaceAttribute`.  What is NOT settled is
whether it converges on a machine: `examples/limited-tokamak-filament-curve.toml`
is the same equilibrium as its point-limiter sibling with only the posture
changed, and it lands on a wall-hugging annulus from two starting points a whole
equilibrium apart, reaching the same wrong answer to every digit.  M-164 section
4.  So this option's mesh is correct and the equilibrium it enables is open.

`--align-plasma` MESHES THE --plasma BOX IN, FOR A SOURCE THAT JUMPS ACROSS IT
------------------------------------------------------------------------------

The same argument once more, for a line rather than a conductor.  A mirror's
box support drops the source at |z| = z_edge where the current is not small,
so the source JUMPS there, and a jump across a line that cuts elements caps the
order the way a source stepping at a plasma edge does.  The line is prescribed,
so it is aligned to: the box is fragmented in, its pieces keep the vacuum
attribute, and uniform refinement keeps its edges on element faces.


`--label-lines` GRADES TOWARD A MIRROR'S LABEL LINES, AND MESHES NOTHING TO THEM
-------------------------------------------------------------------------------

A mirror's F jumps across its two label lines, psi_N = 0 and 1, wherever the
profiles do not vanish there, so psi is C1 across them and its second
derivatives jump: q_h in an element a label cuts carries an O( h_K ) error
that no k removes (MEASUREMENTS.md M-636).  The lines are SOLVED, not
prescribed -- they move with beta -- so unlike the coils, the limiter and the
box's ends they are graded toward and never fragmented in.  `--label-lines`
names a file of polylines, `R z` a row and a blank line between lines (a run's
`_surfaces.nc`, `psi_n` 0 and 1, is what tools/adaptive-session/reference.py
writes there); the polylines are sampled at a quarter of the smaller of
`--label-size` and `--label-width` into gmsh points carrying no physical group,
so they are neither meshed into the surfaces nor written, and a `Distance`
field over them feeds a `Threshold`: `--label-size` within `--label-width` of a
line, growing by `--label-growth` per metre beyond it to the size the box
fields give, and joined to them by their `Min`.  It is MIRROR-BAND-PLAN.md
MB-2's option A, the instrument ADAPTIVE-SESSION-PLAN.md AS-0 builds its
reference on.

THE BOUNDARY GROUPS ARE THE OUTER BOUNDARY AND NOTHING ELSE, AND THE FIRST
VERSION OF THIS FILE GOT THAT WRONG IN A WAY NOTHING WOULD HAVE REPORTED
-------------------------------------------------------------------------

Gamma and the axis were selected by asking each 1-D entity where its centre of
mass was -- on the axis, or not.  After `occ.fragment` the model also contains
each CONDUCTOR'S OWN OUTLINE as 1-D entities, and every one of them is "not on
the axis", so they joined Gamma.  A 1-D physical group is written to the `.msh`,
and MFEM's reader turns 1-D elements into BOUNDARY elements whether or not they
are topologically on the boundary.  Measured on the example above: 64 boundary
faces, of which 32 on the arc, 20 on the axis and **12 on the coil rectangles**,
carrying Gamma's attribute in the middle of the mesh.

That is not a cosmetic mis-tag.  Attribute 1 is what carries the transferred
exterior datum, so the run would have imposed Gamma's Dirichlet condition on
twelve edges buried inside the conductors -- an interior constraint, converging
at full order to the wrong equilibrium, with nothing in any output saying so.

`gmsh.model.getBoundary( surfaces, combined = True )` is the fix and is the
right question in the first place: combined over ALL the surfaces, every edge
shared by two of them cancels, and what survives is the outer boundary.  The
axis is then told from the arc by geometry, which is what `--check` re-asserts
from the written file.


WHAT IT PRODUCES, MEASURED THROUGH MFEM RATHER THAN THROUGH GMSH
----------------------------------------------------------------

`--check` re-reads the `.msh`, but MFEM is the reader that matters, so the
numbers below were taken by loading the file with `mfem::Mesh` and walking it.
The example at the top of this file, `--rho 1.5 --size 0.15` with two coils:

    vertices 264, elements 474, boundary elements 52
    R over the mesh                          [0, 1.5]
    vertices at EXACTLY R == 0.0             21
    element attr  1  R [0.0000, 1.5000]  z [-1.5000, 1.5000]
    element attr 10  R [0.9000, 1.1500]  z [-0.8600, -0.7400]
    element attr 11  R [0.9000, 1.1500]  z [ 0.7400,  0.8600]
    bdr attr 1 (Gamma)  32 faces, worst | |x| - rho | = 4.441e-16
    bdr attr 2 (axis)   20 faces, worst |R|           = 0.000e+00
    faces on neither the arc nor the axis    0     <- was 12

`R == 0.0` and `|R| = 0.000e+00` are EXACT ZEROS and not small numbers.  The
axis is a straight geometric edge at x = 0, so every node OCC places on it lands
there bit exactly; that is the property the exterior expansion needs and the one
`--check` asserts without a tolerance.

AT `--order 2` THE ARC IS THE ARC AND THE AXIS IS STILL EXACT.  The mid-edge
nodes are placed on the OCC curve rather than on the chord: 48 arc nodes at
4.441e-16 from the true circle, 30 axis nodes at exactly 0.0.  That is why the
geometry is built as a disc-minus-halfplane rather than as an arc plus two
lines -- OCC owns the curvature, and gmsh has something to place them on.


THE GRADING, AND WHAT IT IS WORTH
---------------------------------

A coarse disc aggressively refined where the plasma is.  Gamma has to sit far
enough out that the exterior expansion converges, and the plasma occupies a
small part of what that encloses, so meshing the whole disc at the plasma's
resolution spends most of the elements on vacuum carrying no source.  Measured,
same two coils, plasma box R [0.30, 1.00] z [-0.55, 0.55] at h = 0.035:

    rho    graded    uniform at h = 0.035    saving
    1.5     2,965            7,672           2.6x
    3.0     3,368           30,392           9.0x

-- and the saving GROWS with rho, which is the direction the exterior coupling
pushes.  The graded mesh costs almost nothing extra to move Gamma out from 1.5
to 3.0 (2,965 to 3,368 elements) where the uniform one quadruples.


`--symmetric` MESHES z >= 0 AND REFLECTS IT, BECAUSE A SYMMETRIC GEOMETRY DOES
NOT GIVE A SYMMETRIC TRIANGULATION
-----------------------------------------------------------------------------

`[solver] UpDownSymmetry` projects the iterate onto the fields even in z, dof
for dof, so the two saddles of a double null are exactly degenerate when the
X-point search looks for them.  Being a DOF-FOR-DOF AVERAGE it needs a mesh
that is its own mirror image, and `meq::GradShafranovSolver::buildMirrorMaps`
refuses one that is not -- by name, rather than projecting onto something that
is not a reflection.

A MESHER HANDED A MIRROR-SYMMETRIC MACHINE DOES NOT RETURN A MIRROR-SYMMETRIC
MESH.  Every triangulation picks diagonals and gmsh picks them freely; measured
on MAST-U, 3624 of 4735 vertices have no partner while all 23 conductors are
paired to the last printed digit.  So the symmetry has to be MADE rather than
hoped for: mesh the half z >= 0, reflect it, and share the nodes on the seam.

WHAT THE REFLECTION ACTS ON IS THE WRITTEN FILE, AND THAT IS NOT SQUEAMISHNESS
ABOUT THE API.  A node's image has to be the EXACT negation of its coordinate,
and the coordinate that matters is the decimal gmsh wrote rather than the
double it held.  Negating the TOKEN -- dropping a leading `-`, or adding one --
is exact whatever precision gmsh chose, where negating the double and
reformatting is exact only if the formatter is.  The half is meshed and written
by gmsh exactly as an ordinary run is, and its header and physical names pass
through untouched.

A REFLECTED COIL TAKES THE ATTRIBUTE OF THE COIL IT IS THE MIRROR OF, WHICH IS
NOT THE ATTRIBUTE OF THE HALF IT WAS COPIED FROM.  `10 + i` is the i-th --coil
in COMMAND-LINE ORDER and a machine's [[coils]] blocks are written to match, so
the image of coil i has to come out as coil i's PARTNER j.  Get that backwards
and every conductor in z < 0 carries its opposite number's current: a mesh of a
machine nobody built, converging at full order, with nothing downstream able to
say so.

AND THE REFUSALS ARE ABOUT THE GEOMETRY AND NOT ABOUT THE SIZE FIELD, which is
the one line here worth drawing carefully.  An unpaired conductor, a limiter
circle off the midplane and a vessel outline that is not its own mirror are
REFUSED -- reflecting any of them makes a mesh of a different machine -- and
so are a mirror box's two --throat-polygon ends unless each is the other's
image; when they are, the upper one is built and the lower is its reflection.  An
asymmetric `--plasma` box is reported instead: it says where elements are
small rather than where anything IS, and the half that is meshed gets exactly
the refinement that was asked for.

THE SEAM IS SHARED AND IS NOT A BOUNDARY.  Nodes at z == 0 exactly have no
image and are used by both halves; a node merely NEAR the seam is refused,
because duplicating it gives a mesh that looks perfect and is two disconnected
halves.  The z = 0 line is also part of the meshed half's outer boundary, so it
is told from the arc by geometry and given no physical group at all -- MFEM's
reader turns 1-D elements into BOUNDARY elements wherever they sit, and this
one sits across the middle of the machine.

AND A REFLECTION REVERSES ORIENTATION, so an image element's nodes are
permuted.  The permutation is read out of gmsh's own reference-element tables
rather than tabulated here: `getElementProperties` gives the local coordinates,
the reference reversal is ( u, v ) -> ( v, u ) on a triangle and u -> -u on an
edge, and matching those against the node list gives the permutation at any
order.

`--symmetry-check FILE` IS THE CHECKER, AND IT IS A MODE RATHER THAN A PRIVATE
HELPER because the question it answers -- is this mesh its own mirror image --
is one worth asking of a mesh SOMEBODY ELSE made, and is the question MEQ asks
in `prepare()` a long way into a run.  It pairs every node, asserts the pairing
is an INVOLUTION, maps the element set onto itself, and reports the attribute
pairing and the element orientations it finds.  The involution is the check
with teeth: every way a pairing can go wrong short of leaving a node unmatched
leaves a map that is not its own inverse, which is to say not a reflection.
"""
import argparse
import atexit
import math
import os
import sys
import tempfile

import gmsh


AXIS_TOLERANCE = 1.0e-9

# THE TOLERANCE meq::GradShafranovSolver::buildMirrorMaps USES, and it is
# relative for the reason recorded there: a mesh generated symmetric mirrors to
# round-off, but a machine's geometry arrives as decimal text and a conductor
# at -1.0972 need not be the exact negation of one at +1.0972.  MEQ scales by
# max( |R| + |z| ) over the mesh, which on a disc of radius rho is rho times
# sqrt( 2 ), so scaling by rho alone is the TIGHTER of the two -- a mesh this
# accepts is one MEQ accepts, and not the other way about.
SYMMETRY_TOLERANCE = 1.0e-9

VACUUM_ATTRIBUTE = 1
FIRST_COIL_ATTRIBUTE = 10
LIMITER_ATTRIBUTE = 20

# EVERYTHING OUTSIDE THE VESSEL, WHICH IS AN ATTRIBUTE AND NOT A GEOMETRY.
#
# `--vessel` fragments a closed polygon into the half-disc and tags what lies
# OUTSIDE it, so that `[source] ExcludeAttributes = [ 30 ]` can say "the plasma
# cannot be here" once, at mesh time, instead of the solve deciding
# inside/outside per element on every residual evaluation.  A vessel does not
# move; the support does.
#
# IT IS NOT CONFINEMENT AND MUST NOT BE READ AS SUCH.  `psi_bnd` confines the
# plasma -- F is zero wherever Psi <= 0 -- and the connectivity fill separates
# the lobes of { Psi > 0 } that a level set leaves joined.  This is for the one
# case neither can settle: several O-points across a saddle, where connectivity
# cannot say which of them is the plasma.
OUTSIDE_VESSEL_ATTRIBUTE = 30
# The vacuum beyond a mirror box's end polygons, --throat-polygon: the elements
# the solver keeps the box's source off (meq::beyondThroatAttribute, the same
# number).
BEYOND_THROAT_ATTRIBUTE = 40

GAMMA_ATTRIBUTE = 1
AXIS_ATTRIBUTE = 2


def _polygon_height(polygon, R):
    """An end polygon's z at R, linear between its vertices and held level
    beyond its last one: meq::aboveThroatPolygon()'s reading."""
    if R <= polygon[0][0]:
        return polygon[0][1]
    for (R0, z0), (R1, z1) in zip(polygon, polygon[1:]):
        if R <= R1:
            return z0 + (z1 - z0)*(R - R0)/(R1 - R0)
    return polygon[-1][1]


def _inside_polygon(x, y, polygon):
    """Ray casting, on a closed polygon given as [ (R, z), ... ].

    A centroid test alone is not enough to name the vessel's own fragments --
    the OUTER region's centroid can land inside a convex shape, which is the
    trap `--limiter` already records and pays for with an AREA check beside it.
    """
    inside = False
    n = len(polygon)
    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            crossing = x1 + (y - y1)*(x2 - x1)/(y2 - y1)
            if x < crossing:
                inside = not inside
    return inside


def _polygon_area(polygon):
    total = 0.0
    n = len(polygon)
    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]
        total += x1*y2 - x2*y1
    return abs(total)/2.0


def _coil_of(centre, coils):
    """The index of the coil whose rectangle contains `centre`, or None.

    A None entry is a conductor that lies entirely in z < 0 under `--symmetric`
    and is therefore not built: its elements arrive as the reflection of its
    partner's.  It keeps its place in the list because the index IS the
    attribute -- `10 + i` is the i-th --coil on the command line, and a list
    that closed up over the missing ones would renumber every conductor after
    the first one below the midplane.
    """
    x, y, _ = centre
    for i, rectangle in enumerate(coils):
        if rectangle is None:
            continue
        R, z, w, h = rectangle
        if R <= x <= R + w and z <= y <= z + h:
            return i
    return None


def _mirror_partners(coils, tolerance):
    """For each coil, the index of the coil it is the mirror of about z = 0.

    Greedy and CONSUMING, so two conductors at the same place pair with each
    other rather than both claiming the first match -- which is what makes the
    result an INVOLUTION, the property meq::GradShafranovSolver's own mirror
    map asserts and the one a partner table can get wrong without leaving
    anything unmatched.

    Returns (partner, worst): `partner` a list with partner[partner[i]] == i,
    and `worst` the largest coordinate discrepancy over every pair, which the
    caller prints rather than hides -- a machine paired at 1e-10 is meshed as
    though it were paired exactly, and the number says by how much.

    Raises ValueError naming the first conductor with no partner.
    """
    def discrepancy(i, j):
        ri, zi, wi, hi = coils[i]
        rj, zj, wj, hj = coils[j]
        return max(abs(ri - rj), abs(wi - wj), abs(hi - hj),
                   abs(zj + (zi + hi)))

    partner = [None]*len(coils)
    worst = 0.0
    for i, (R, z, w, h) in enumerate(coils):
        if partner[i] is not None:
            continue
        # A conductor centred on z = 0 is its OWN mirror, and it is the case a
        # partner search cannot find: nothing else is where it is.  The
        # solenoid of every spherical tokamak is one.
        if abs(z + (z + h)) <= tolerance:
            partner[i] = i
            worst = max(worst, abs(z + (z + h)))
            continue
        found = None
        for j in range(len(coils)):
            if (j != i and partner[j] is None
                    and discrepancy(i, j) <= tolerance):
                found = j
                break
        if found is None:
            raise ValueError(
                "conductor %d, R [%.6f, %.6f] z [%.6f, %.6f], has no mirror "
                "partner about z = 0 within %g m. --symmetric meshes z >= 0 "
                "and reflects it, so a machine that is not itself symmetric "
                "would be meshed as a DIFFERENT machine -- every conductor "
                "below the midplane replaced by the image of one above it -- "
                "and nothing downstream could tell"
                % (i, R, R + w, z, z + h, tolerance))
        partner[i] = found
        partner[found] = i
        worst = max(worst, discrepancy(i, found))
    return partner, worst


def _upper_half_of(rectangle):
    """A coil rectangle clipped to z >= 0, or None if it lies wholly below.

    The comparisons are exact rather than toleranced on purpose: a conductor
    whose bottom edge is a rounding error below zero clips to a rectangle whose
    top is the same rounding error off, which is far inside every tolerance
    downstream, where a toleranced clip would leave a rectangle poking a
    rounding error INTO the half-plane that was cut away and hand OCC a sliver.
    """
    R, z, w, h = rectangle
    if z + h <= 0.0:
        return None
    if z >= 0.0:
        return (R, z, w, h)
    return (R, 0.0, w, z + h)


def _upper_half_polygon(polygon):
    """Sutherland-Hodgman against z >= 0, on a closed polygon."""
    clipped = []
    for i in range(len(polygon)):
        px, pz = polygon[i - 1]
        qx, qz = polygon[i]
        if (pz >= 0.0) != (qz >= 0.0):
            t = pz/(pz - qz)
            clipped.append((px + t*(qx - px), 0.0))
        if qz >= 0.0:
            clipped.append((qx, qz))
    # A vertex ON the seam is emitted once as itself and once as the crossing,
    # so consecutive duplicates are the normal case rather than a degeneracy.
    tidy = [point for i, point in enumerate(clipped)
            if point != clipped[i - 1]]
    return tidy


def _polygon_is_mirrored(polygon, tolerance):
    """Whether the closed polygon is its own image under z -> -z.

    THE VERTEX SET BEING SYMMETRIC IS NOT ENOUGH and that is the whole reason
    this is not three lines: a polygon can have a mirror-symmetric set of
    vertices and join them up asymmetrically, which clips to an upper half
    whose reflection is a different outline.  So the test is on the CURVE:
    reflect it, which reverses its orientation, and ask whether the result is a
    cyclic rotation of the original.
    """
    n = len(polygon)
    mirrored = [(R, -z) for (R, z) in reversed(polygon)]
    for shift in range(n):
        rotated = [mirrored[(i + shift) % n] for i in range(n)]
        if all(abs(a[0] - b[0]) <= tolerance and abs(a[1] - b[1]) <= tolerance
               for a, b in zip(polygon, rotated)):
            return True
    return False


def _reversal(kind):
    """The node permutation that reverses a gmsh element of type `kind`.

    Read out of gmsh's own reference-element table rather than tabulated here,
    so it is right at every geometric order instead of at the two somebody
    thought to write down.  `getElementProperties` gives the local coordinates
    in node order; the reference reversal is (u, v) -> (v, u) on a triangle and
    u -> -u on an edge, and the permutation is the one that carries each node
    onto the node at its reflected local coordinate.

    Returns (permutation, dimension), where the image element's j-th node is
    the image of the original's permutation[j]-th.  See the derivation in
    `_reflect_msh`.
    """
    _, dimension, _, count, local, _ = \
        gmsh.model.mesh.getElementProperties(kind)
    local = [float(value) for value in local]
    nodes = [tuple(local[dimension*i:dimension*(i + 1)]) for i in range(count)]
    if dimension == 1:
        span = min(u for (u,) in nodes) + max(u for (u,) in nodes)
        flipped = [(span - u,) for (u,) in nodes]
    elif dimension == 2:
        flipped = [(v, u) for (u, v) in nodes]
    else:
        raise ValueError(
            "gmsh element type %d has dimension %d, and --symmetric knows how "
            "to reverse an edge and a triangle" % (kind, dimension))

    permutation = []
    for want in flipped:
        matches = [k for k, have in enumerate(nodes)
                   if all(abs(a - b) <= 1.0e-9 for a, b in zip(want, have))]
        if len(matches) != 1:
            raise ValueError(
                "gmsh element type %d has no single node at the reflection of "
                "its node %d, so its reversal is not a permutation of its "
                "nodes" % (kind, len(permutation)))
        permutation.append(matches[0])
    return permutation, dimension


def _negated(token):
    """The exact negation of a decimal as WRITTEN, by its sign alone.

    -0 is not reachable here: only a node off the seam is ever negated, and a
    node on the seam is at exactly 0 and keeps its tag.
    """
    return token[1:] if token.startswith("-") else "-" + token


def _reflect_msh(path, attributes, tolerance):
    """Rewrite a z >= 0 mesh in place as the whole mesh, mirrored about z = 0.

    `attributes` maps (dimension, physical tag) to the physical tag its image
    carries -- which is the identity everywhere except the conductors, where
    the image of coil i is coil i's PARTNER and not coil i.

    THE PERMUTATION, DERIVED RATHER THAN ASSERTED.  An element is the map
    Phi(xi) = sum_k N_k(xi) x_k over its nodes.  Reflecting the nodes alone
    gives M . Phi, whose Jacobian has the opposite sign, so the image element
    is M . Phi . R with R the reference reversal.  Its own nodes are then
    y_j = M( x_p(j) ) where R carries reference node j onto reference node
    p(j), since N_k( R(n_j) ) = delta_{k, p(j)}.  `_reversal` returns p, and p
    is its own inverse because R is.

    Returns a dict of what the written file now holds.
    """
    with open(path) as source:
        lines = source.read().splitlines()

    def block(name):
        return lines.index("$" + name), lines.index("$End" + name)

    node_start, node_stop = block("Nodes")
    element_start, element_stop = block("Elements")
    node_lines = lines[node_start + 2:node_stop]
    element_lines = lines[element_start + 2:element_stop]

    # ---- the nodes, and the seam that is shared rather than copied ----
    image = {}
    extra_nodes = []
    seam = 0
    next_node = max(int(line.split()[0]) for line in node_lines)
    for line in node_lines:
        tag, R, z, third = line.split()
        value = float(z)
        if value == 0.0:
            image[int(tag)] = int(tag)
            seam += 1
            continue
        if abs(value) <= tolerance:
            raise ValueError(
                "a node sits at z = %.17g, within %g of the seam without being "
                "exactly on it. Reflecting it would leave TWO nodes where the "
                "mesh needs one, and a mesh whose halves are joined nowhere "
                "reads as a perfectly good mesh of two disconnected pieces"
                % (value, tolerance))
        next_node += 1
        image[int(tag)] = next_node
        extra_nodes.append("%d %s %s %s" % (next_node, R, _negated(z), third))

    # ---- the elements ----
    #
    # The image's elementary tag is shifted past every tag in the file, so the
    # two halves are distinct geometric entities.  MFEM reads the PHYSICAL tag
    # and skips the rest, so this is for every other reader of the file.
    shift = 1
    for line in element_lines:
        field = line.split()
        for value in field[3:3 + int(field[2])]:
            shift = max(shift, 1 + int(value))
    reversal = {}
    extra_elements = []
    surfaces = 0
    next_element = max(int(line.split()[0]) for line in element_lines)
    for line in element_lines:
        field = line.split()
        kind = int(field[1])
        count = int(field[2])
        tags = field[3:3 + count]
        nodes = [int(value) for value in field[3 + count:]]
        if kind not in reversal:
            reversal[kind] = _reversal(kind)
        permutation, dimension = reversal[kind]
        if dimension == 2:
            surfaces += 1
        mirrored = [image[nodes[k]] for k in permutation]
        if sorted(mirrored) == sorted(nodes):
            raise ValueError(
                "element %s lies entirely on the seam, so it is its own image "
                "and writing the reflection would duplicate it. The z = 0 line "
                "carries no physical group, so nothing on it should have been "
                "written at all" % field[0])
        next_element += 1
        if tags:
            tags = list(tags)
            tags[0] = str(attributes.get((dimension, int(tags[0])),
                                         int(tags[0])))
            if len(tags) > 1:
                tags[1] = str(int(tags[1]) + shift)
        extra_elements.append(
            " ".join([str(next_element), str(kind), str(count)] + tags
                     + [str(value) for value in mirrored]))

    whole = (lines[:node_start + 1]
             + [str(len(node_lines) + len(extra_nodes))]
             + node_lines + extra_nodes
             + lines[node_stop:element_start + 1]
             + [str(len(element_lines) + len(extra_elements))]
             + element_lines + extra_elements
             + lines[element_stop:])
    with open(path, "w") as target:
        target.write("\n".join(whole) + "\n")

    return dict(nodes=len(node_lines) + len(extra_nodes),
                elements=2*surfaces, seam_nodes=seam)


def build(rho, coils, size, out, order=1, plasma=None, plasma_size=None,
          coil_size=None, transition=None, limiter=None, vessel=None,
          symmetric=False, partner=None, align_plasma=False,
          align_coils=None, throat_polygons=None, label_lines=None,
          label_size=None, label_width=None, label_growth=None,
          size_table=None):
    """A half-disc of radius `rho` about the origin, R >= 0, with `coils` a list
    of (Rmin, zmin, width, height) rectangles fragmented into it.

    `plasma` is an optional (Rmin, zmin, width, height) box to refine inside, to
    `plasma_size`; `coil_size` refines inside the conductors.  Both default to
    the background `size`, so a caller who asks for neither gets a uniform mesh
    and the size field is not installed at all.

    `limiter` is an optional (R0, Z0, a) circle FRAGMENTED IN, for the same
    reason the conductors are: a limiter is PRESCRIBED INPUT and does not move
    with the solution, so it can be aligned to.  What that buys is that the
    limiter contact -- where psi_bnd is pinned -- lies on mesh entities, so the
    contact can be FOUND on the curve rather than prescribed as a point, and
    the trace space lives exactly there.

    ITS INTERIOR TAKES AN ELEMENT ATTRIBUTE AND NOT A 1-D GROUP, WHICH IS THE
    ONE DECISION IN THIS THAT COULD GO SILENTLY WRONG.  Tagging the circle as a
    1-D physical group would be the obvious thing and is exactly the defect this
    module's docstring records: MFEM's reader turns 1-D elements into BOUNDARY
    elements whether or not they are topologically on the boundary, and
    EnableHybridization registers a flux constraint on every marked boundary
    attribute -- so an interior curve tagged that way would impose a boundary
    condition through the middle of the plasma.  A 2-D attribute is safe, and
    the limiter faces are then recoverable as the interface between attribute
    20 and its neighbours, which is a question about element attributes rather
    than about boundary ones.

    `vessel` is an optional closed polygon [ (R, z), ... ] fragmented in the
    same way, whose OUTSIDE takes attribute 30 -- everything within Gamma that
    is not inside the vessel and is not a conductor.  It exists so that
    `[source] ExcludeAttributes` can name a region that can never be plasma
    ONCE, at mesh time, rather than the solve deciding inside/outside per
    element on every residual evaluation.  A vessel does not move and the
    support does, so the work belongs here.

    `align_plasma` fragments the `plasma` box in as well, so that its four
    edges are mesh lines; its pieces keep the vacuum attribute.  It is for a
    source that is DISCONTINUOUS across a prescribed line -- a mirror's axial
    cutoff, `PlasmaSupportShape::Box` -- which caps the order like a source
    stepping at a plasma edge wherever the line cuts elements, and costs
    nothing where it lies on their faces.  Uniform refinement keeps it there.

    `align_coils` is a list of (Rmin, zmin, width, height) rectangles fragmented
    in as GEOMETRY ONLY: their pieces keep the vacuum attribute and the size
    field does not grade them.  It is for a conductor the solve SUBTRACTS --
    `[conductors] Model = "subtracted"` or `"filament"`, under which no --coil
    is emitted at all -- so that the cells the copper occupies are whole cells
    of it, which is what `[mesh.generate] AlignConductors` asks for and what
    the .nc's material record reads.  The solve itself does not
    need it: the copper is vacuum to the remainder equation.

    `symmetric` meshes the half z >= 0 and reflects it, so that the result is
    its own mirror image dof for dof and `[solver] UpDownSymmetry` will take
    it; `partner` is then the conductor pairing from `_mirror_partners`, which
    says what attribute each reflected conductor carries.  The module docstring
    has the argument.  It changes the GEOMETRY that is built -- a conductor
    below the midplane is not built at all and a straddling one is clipped --
    and leaves the SIZE FIELD at its full extent, so the half that is meshed
    gets exactly the refinement the caller asked for.

    `throat_polygons` is a list of a mirror box's END POLYGONS, each a list of
    (R, z) vertices from the axis to the arc, fragmented in as straight edges
    so that the box's ends are element faces; the vacuum beyond them, away
    from z = 0, takes attribute 40.  `meq --mesh-command` emits them from
    meq::throatPlane(): the planes |z| = z_edge from the axis through the
    plasma box's outer radius to the arc.  The ends are interior edges: no
    1-D group, for the module docstring's reason.  Under `symmetric` they
    must be each other's reflection (`main` refuses otherwise) and only the
    end in z > 0 is built: the other, and the vacuum beyond it at attribute
    40, are the reflection's.

    `size_table` is read_size_table()'s, a size at every point of the disc in
    place of `size` and `plasma_size`; `coil_size` still refines a conductor.

    `label_lines` is a list of polylines, each a list of (R, z), graded
    toward to `label_size` within `label_width`, the size then growing by
    `label_growth` per unit distance: the module docstring's `--label-lines`.
    They are size-field input only and add nothing to the written mesh.

    Returns a dict of counts, which `main` prints and `--check` re-derives from
    the written file rather than trusting.
    """
    if symmetric and partner is None:
        # `main` works the pairing out first so that it can REFUSE before
        # anything is built, and passes it in; a caller who uses this as a
        # library still gets the refusal, one step later.
        partner, _ = _mirror_partners(coils,
                                      SYMMETRY_TOLERANCE*max(rho, 1.0))

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("halfdisc")
        occ = gmsh.model.occ

        disc = occ.addDisk(0, 0, 0, rho, rho)
        # A disc plus a cut rather than an arc plus two lines: OCC then owns the
        # curvature, so `--order > 1` puts the high-order nodes ON the true arc
        # instead of on the chord.
        box = occ.addRectangle(-rho, -rho, 0, rho, 2 * rho)
        cutters = [(2, box)]
        if symmetric:
            # And the half below the midplane goes the same way, for the same
            # reason: the cut plane is a straight geometric edge at z = 0, so
            # every node OCC places on the seam lands at EXACTLY 0.0 -- which
            # is what lets the two halves share those nodes rather than
            # duplicate them, and is the same property the axis relies on.
            cutters.append((2, occ.addRectangle(-rho, -rho, 0, 2 * rho, rho)))
        half, _ = occ.cut([(2, disc)], cutters)

        # The conductors as BUILT, which under --symmetric is the list clipped
        # to z >= 0 with the ones wholly below it left as None.  The index is
        # the attribute, so the list keeps its length; see `_coil_of`.
        meshed = ([_upper_half_of(rectangle) for rectangle in coils]
                  if symmetric else coils)
        tags = []
        for rectangle in meshed:
            if rectangle is None:
                continue
            R, z, w, h = rectangle
            tags.append(occ.addRectangle(R, z, 0, w, h))
        if limiter is not None:
            lr, lz, la = limiter
            disk = occ.addDisk(lr, lz, 0, la, la)
            if symmetric:
                # A limiter is only ever built centred on the midplane here --
                # main refuses any other -- so its upper half is a half-disc
                # and OCC still owns the curvature of the part that is kept.
                kept, _ = occ.cut([(2, disk)],
                                  [(2, occ.addRectangle(lr - la, lz - la, 0,
                                                        2 * la, la))])
                tags.extend(tag for (_, tag) in kept)
            else:
                tags.append(disk)
        if align_plasma:
            # A PRESCRIBED LINE IS ALIGNED TO FOR THE CONDUCTORS' REASON, and
            # the box is fragmented in exactly as they are.  It takes no
            # attribute of its own: what it buys is where the element faces
            # are, not a region anything names.
            box = _upper_half_of(plasma) if symmetric else plasma
            if box is not None:
                R, z, w, h = box
                tags.append(occ.addRectangle(R, z, 0, w, h))
        for rectangle in (align_coils or []):
            # THE CONDUCTOR AS GEOMETRY AND NOTHING ELSE.  No attribute -- its
            # pieces are told vacuum below, since no --coil contains them --
            # and no size field, so what it costs is exactly the elements its
            # edges force.  Under --symmetric the half below the midplane
            # arrives as the reflection, as a conductor's does.
            kept = _upper_half_of(rectangle) if symmetric else rectangle
            if kept is not None:
                R, z, w, h = kept
                tags.append(occ.addRectangle(R, z, 0, w, h))
        if vessel is not None:
            # A PLANE SURFACE FROM ITS OWN POINTS, not addPolygon: the OCC
            # kernel has no polygon primitive, and building the loop explicitly
            # is also what puts the vertices on the vessel EXACTLY rather than
            # wherever a helper rounds them to -- the same property --coil
            # depends on and halfdisc's own --check asserts.
            outline = _upper_half_polygon(vessel) if symmetric else vessel
            points = [occ.addPoint(R, z, 0) for (R, z) in outline]
            lines = [occ.addLine(points[i], points[(i + 1) % len(points)])
                     for i in range(len(points))]
            tags.append(occ.addPlaneSurface([occ.addCurveLoop(lines)]))
        ends = []
        # Under --symmetric only the end above the midplane is built; `main`
        # has checked that the other is its reflection.
        built_ends = ([polygon for polygon in (throat_polygons or [])
                       if min(z for _, z in polygon) > 0.0]
                      if symmetric else (throat_polygons or []))
        for polygon in built_ends:
            # THE END AS STRAIGHT EDGES BETWEEN ITS VERTICES, its first on the
            # axis and its last on the arc, so fragment splits both there and
            # moves neither.
            points = [occ.addPoint(R, z, 0) for (R, z) in polygon]
            ends.extend(occ.addLine(points[i], points[i + 1])
                        for i in range(len(points) - 1))
        if tags or ends:
            occ.fragment(half, [(2, t) for t in tags] + [(1, e) for e in ends])
        occ.synchronize()

        surfaces = [(2, t) for _, t in gmsh.model.getEntities(2)]

        # ---- element attributes: one per coil, one for everything else ----
        #
        # Ordered by the COIL's index rather than by the surface tag, so that
        # attribute 10 + i is the i-th --coil on the command line whatever OCC
        # decided to call it.  A caller writing [[coils]] blocks in the same
        # order then has the two lists lined up, which is the only way the
        # attributes are usable at all.
        #
        # AND A COIL IS TOLD BY AREA AS WELL, for the limiter's reason below:
        # the vacuum's centroid on a quarter disc is ( 4 rho/3 pi, 4 rho/3 pi ),
        # and on MAST under --symmetric that is inside P3U's square, so the
        # whole upper vacuum took P3U's attribute.  A piece of a conductor is
        # never larger than the conductor.
        owner = {}
        for dim, tag in surfaces:
            which = _coil_of(occ.getCenterOfMass(dim, tag), meshed)
            if which is not None:
                _, _, w, h = meshed[which]
                if occ.getMass(dim, tag) > 1.05*w*h:
                    which = None
            owner[tag] = which

        # THE LIMITER INTERIOR IS TOLD BY AREA AND NOT BY ITS CENTRE OF MASS,
        # and that is not fastidiousness: the OUTER region's centroid on this
        # geometry sits at about R = 1.11, which is INSIDE a limiter circle of
        # R0 = 1.00, a = 0.35, so a centre-of-mass test misclassifies the
        # vacuum as the limiter and every element in the mesh changes
        # attribute.  The areas differ by a factor of twenty-five.
        inside_limiter = []
        if limiter is not None:
            lr, lz, la = limiter
            for _, tag in surfaces:
                if owner[tag] is not None:
                    continue
                x, y, _ = occ.getCenterOfMass(2, tag)
                if (math.hypot(x - lr, y - lz) < la
                        and occ.getMass(2, tag) < 1.05*math.pi*la*la):
                    inside_limiter.append(tag)

        # THE VESSEL'S OUTSIDE, BY THE SAME TWO-PART TEST THE LIMITER USES AND
        # FOR THE SAME REASON: a centroid alone misclassifies the big outer
        # region, whose centre of mass can sit inside a convex vessel.  Area is
        # what separates them, and the two differ by a large factor here as
        # well.  A conductor keeps its own attribute either way -- a coil is
        # outside the vessel on every machine and saying so twice would lose
        # the coil.
        outside_vessel = []
        if vessel is not None:
            area = _polygon_area(vessel)
            for _, tag in surfaces:
                if owner[tag] is not None or tag in inside_limiter:
                    continue
                x, y, _ = occ.getCenterOfMass(2, tag)
                if not (_inside_polygon(x, y, vessel)
                        and occ.getMass(2, tag) < 1.05*area):
                    outside_vessel.append(tag)

        # BEYOND THE BOX'S ENDS, told by the centroid's side of each end: the
        # upper end above it, the lower below.  A conductor keeps its own
        # attribute, as beyond the vessel.
        beyond_throat = []
        if built_ends:
            upper = max(built_ends, key=lambda polygon: polygon[0][1])
            lower = min(built_ends, key=lambda polygon: polygon[0][1])
            for _, tag in surfaces:
                if (owner[tag] is not None or tag in inside_limiter
                        or tag in outside_vessel):
                    continue
                x, y, _ = occ.getCenterOfMass(2, tag)
                if (y > _polygon_height(upper, x)
                        or (lower is not upper and y < _polygon_height(lower, x))):
                    beyond_throat.append(tag)
        if beyond_throat:
            gmsh.model.addPhysicalGroup(2, sorted(beyond_throat),
                                        BEYOND_THROAT_ATTRIBUTE)
            gmsh.model.setPhysicalName(2, BEYOND_THROAT_ATTRIBUTE,
                                       "beyond_throat")

        vacuum = sorted(t for t in owner
                        if owner[t] is None and t not in inside_limiter
                        and t not in outside_vessel and t not in beyond_throat)
        gmsh.model.addPhysicalGroup(2, vacuum, VACUUM_ATTRIBUTE)
        gmsh.model.setPhysicalName(2, VACUUM_ATTRIBUTE, "vacuum")

        if outside_vessel:
            gmsh.model.addPhysicalGroup(2, sorted(outside_vessel),
                                        OUTSIDE_VESSEL_ATTRIBUTE)
            gmsh.model.setPhysicalName(2, OUTSIDE_VESSEL_ATTRIBUTE,
                                       "outside_vessel")

        if inside_limiter:
            gmsh.model.addPhysicalGroup(2, sorted(inside_limiter),
                                        LIMITER_ATTRIBUTE)
            gmsh.model.setPhysicalName(2, LIMITER_ATTRIBUTE, "limiter")

        coil_surfaces = {}
        for tag, which in owner.items():
            if which is not None:
                coil_surfaces.setdefault(which, []).append(tag)
        for which in sorted(coil_surfaces):
            attribute = FIRST_COIL_ATTRIBUTE + which
            gmsh.model.addPhysicalGroup(2, sorted(coil_surfaces[which]), attribute)
            gmsh.model.setPhysicalName(2, attribute, "coil%d" % which)

        # ---- boundary attributes: the OUTER boundary, and only that ----
        #
        # combined = True is the whole point: every edge shared by two surfaces
        # cancels, so the conductors' own outlines -- which fragment created and
        # which are interior -- do not appear.  See the module docstring for
        # what happened when they did.
        outer = gmsh.model.getBoundary(surfaces, combined=True, oriented=False)

        # Gamma and the axis must not share an attribute: Gamma carries the
        # transferred exterior datum and the axis carries a plain essential
        # condition.  They are told apart by geometry -- the axis is the only
        # boundary at R = 0 -- rather than by tag order, which OCC does not
        # promise and which fragment reshuffles.
        #
        # AND UNDER --symmetric THERE IS A THIRD KIND, WHICH MUST GET NO GROUP
        # AT ALL.  The z = 0 line bounds the half that is meshed and is
        # INTERIOR to the mesh that is written, so tagging it would impose
        # Gamma's transferred datum along the midplane of the machine -- the
        # same defect this module's docstring records for the conductor
        # outlines, one geometry further on, and the same silence.  It is told
        # from the arc by geometry, which is also how the axis is.
        arc, axis, seam = [], [], []
        for dim, tag in outer:
            x, y, _ = occ.getCenterOfMass(1, abs(tag))
            if abs(x) < AXIS_TOLERANCE:
                axis.append(abs(tag))
            elif symmetric and abs(y) < AXIS_TOLERANCE:
                seam.append(abs(tag))
            else:
                arc.append(abs(tag))
        gmsh.model.addPhysicalGroup(1, sorted(arc), GAMMA_ATTRIBUTE)
        gmsh.model.setPhysicalName(1, GAMMA_ATTRIBUTE, "Gamma")
        gmsh.model.addPhysicalGroup(1, sorted(axis), AXIS_ATTRIBUTE)
        gmsh.model.setPhysicalName(1, AXIS_ATTRIBUTE, "axis")

        # ---- the size field ----
        _install_size_field(rho, coils, size, plasma, plasma_size, coil_size,
                            transition, label_lines, label_size, label_width,
                            label_growth, size_table)

        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.model.mesh.generate(2)
        if order > 1:
            gmsh.model.mesh.setOrder(order)
        gmsh.write(out)

        node_tags, _, _ = gmsh.model.mesh.getNodes()
        elements = sum(len(block) // gmsh.model.mesh.getElementProperties(kind)[3]
                       for kind, block
                       in zip(*[gmsh.model.mesh.getElements(2)[i] for i in (0, 2)]))
        report = dict(surfaces=len(surfaces), coils=len(coil_surfaces),
                      arc_curves=len(arc), axis_curves=len(axis),
                      limiter_surfaces=len(inside_limiter),
                      outside_vessel_surfaces=len(outside_vessel),
                      beyond_throat_surfaces=len(beyond_throat),
                      throat_edges=len(ends),
                      nodes=len(node_tags), elements=elements,
                      seam_curves=len(seam), seam_nodes=0)

        if symmetric:
            if not seam:
                raise ValueError(
                    "--symmetric found no boundary curve on z = 0, so the "
                    "half-plane cut did not happen and there is nothing to "
                    "reflect about")
            # The image of conductor i is conductor i's PARTNER, which is what
            # makes the reflected half a mesh of THIS machine rather than of
            # one with its lower conductors relabelled.  Everything else --
            # the vacuum, the limiter, outside the vessel, Gamma, the axis --
            # is its own image and needs no entry.
            attributes = {(2, FIRST_COIL_ATTRIBUTE + i):
                          FIRST_COIL_ATTRIBUTE + partner[i]
                          for i in range(len(coils))}
            report.update(_reflect_msh(out, attributes,
                                       SYMMETRY_TOLERANCE*max(rho, 1.0)))
            # The conductor count is of the FILE and not of the half-model,
            # since a conductor below the midplane exists only as the image of
            # its partner and would otherwise be reported missing.
            report["coils"] = len(set(coil_surfaces)
                                  | {partner[i] for i in coil_surfaces})
        return report
    finally:
        gmsh.finalize()


def _label_points(lines, spacing):
    """Every polyline in `lines` sampled at no more than `spacing` along it,
    its own vertices included: the Distance field's points."""
    points = []
    for line in lines:
        for (R0, z0), (R1, z1) in zip(line, line[1:]):
            n = max(1, int(math.ceil(math.hypot(R1 - R0, z1 - z0) / spacing)))
            points.extend((R0 + (R1 - R0) * i / n, z0 + (z1 - z0) * i / n)
                          for i in range(n))
        points.append(line[-1])
    return points


def read_size_table(path, digest):
    """The table `meq --mesh-command` wrote for [mesh.generate] SizeFromSource
    (src/meq/MeshSizing.cpp): its notes, and a dict of the grid and its rows,
    one per z.  Raises ValueError for a table that is not the one the command
    names, which a rerun of `meq --mesh-command` on an edited file leaves."""
    notes, words, found = [], [], None
    with open(path) as handle:
        for row in handle:
            if row.startswith("#"):
                notes.append(row[1:].strip())
            elif row.startswith("digest"):
                found = row.split()[1]
            else:
                words.extend(row.split())
    if found != digest:
        raise ValueError("%s holds the sizes of digest %s and the command "
                         "names %s: run meq --mesh-command again"
                         % (path, found, digest))
    spacing, z_min = float(words[0]), float(words[1])
    radii, heights = int(words[2]), int(words[3])
    if len(words) != 4 + radii*heights:
        raise ValueError("%s holds %d sizes and its grid is %d by %d"
                         % (path, len(words) - 4, radii, heights))
    rows = [words[4 + j*radii:4 + (j + 1)*radii] for j in range(heights)]
    return notes[1:], dict(spacing=spacing, z_min=z_min, rows=rows)


def _size_table_field(table):
    """gmsh's own Structured field on the table, bilinear.  Its file is R
    slowest and z next, with a third direction it needs two points in."""
    rows, spacing = table["rows"], table["spacing"]
    handle, path = tempfile.mkstemp(suffix=".sizes")
    with os.fdopen(handle, "w") as out:
        out.write("0 %.17g -1\n%.17g %.17g 2\n%d %d 2\n"
                  % (table["z_min"], spacing, spacing, len(rows[0]), len(rows)))
        for column in zip(*rows):
            out.write(" ".join("%s %s" % (h, h) for h in column) + "\n")
    tag = gmsh.model.mesh.field.add("Structured")
    gmsh.model.mesh.field.setString(tag, "FileName", path)
    gmsh.model.mesh.field.setNumber(tag, "TextFormat", 1)
    return tag, path


def _install_size_field(rho, coils, size, plasma, plasma_size, coil_size,
                        transition, label_lines=None, label_size=None,
                        label_width=None, label_growth=None,
                        size_table=None):
    """A background size, refined inside the plasma box and inside the coils.

    THIS IS THE COARSE-DISC-AND-REFINED-PLASMA SHAPE, and it is what makes the
    half-disc affordable.  Gamma has to sit far enough out that the exterior
    expansion converges, and the plasma occupies a small part of what that
    encloses; meshing the whole disc at the plasma's resolution would spend most
    of the elements on vacuum that carries no source and needs no accuracy.

    Boxes rather than a distance field, because both regions ARE boxes and a
    Box field is exact on them -- `Thickness` gives the graded transition
    outward, so there is no jump in element size at the boundary of the refined
    region for the mesher to struggle with.
    """
    fields = []

    def box_field(Rmin, zmin, width, height, inside):
        tag = gmsh.model.mesh.field.add("Box")
        gmsh.model.mesh.field.setNumber(tag, "XMin", Rmin)
        gmsh.model.mesh.field.setNumber(tag, "XMax", Rmin + width)
        gmsh.model.mesh.field.setNumber(tag, "YMin", zmin)
        gmsh.model.mesh.field.setNumber(tag, "YMax", zmin + height)
        gmsh.model.mesh.field.setNumber(tag, "VIn", inside)
        gmsh.model.mesh.field.setNumber(tag, "VOut", size)
        gmsh.model.mesh.field.setNumber(tag, "Thickness", transition)
        fields.append(tag)

    if plasma is not None and plasma_size is not None:
        box_field(*plasma, inside=plasma_size)
    if coil_size is not None:
        for (R, z, w, h) in coils:
            box_field(R, z, w, h, inside=coil_size)

    if size_table is not None:
        tag, path = _size_table_field(size_table)
        fields.append(tag)
        # gmsh reads the file when the field is first evaluated, so it goes
        # with the process.
        atexit.register(os.remove, path)

    if label_lines:
        # The points carry no physical group, so neither they nor their mesh
        # nodes are written: the file is the mesh of the surfaces alone.
        spacing = 0.25 * min(label_size, label_width)
        tags = [gmsh.model.occ.addPoint(R, z, 0.0)
                for (R, z) in _label_points(label_lines, spacing)]
        gmsh.model.occ.synchronize()
        distance = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(distance, "PointsList", tags)
        # The size the label strip grades out to: the plasma box's where there
        # is one, since the lines lie inside it, and the background's else.
        outer = plasma_size if plasma_size is not None else size
        threshold = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(threshold, "InField", distance)
        gmsh.model.mesh.field.setNumber(threshold, "SizeMin", label_size)
        gmsh.model.mesh.field.setNumber(threshold, "SizeMax", outer)
        gmsh.model.mesh.field.setNumber(threshold, "DistMin", label_width)
        gmsh.model.mesh.field.setNumber(
            threshold, "DistMax",
            label_width + max(outer - label_size, 0.0) / label_growth)
        # Beyond DistMax the threshold imposes nothing, so the disc outside
        # the plasma box keeps the background size.
        gmsh.model.mesh.field.setNumber(threshold, "StopAtDistMax", 1)
        fields.append(threshold)

    if not fields:
        # No refinement asked for: a plain uniform mesh, and the field machinery
        # is left out entirely rather than installed with every value equal.
        gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        gmsh.option.setNumber("Mesh.MeshSizeMin", size / 8.0)
        return

    smallest = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(smallest, "FieldsList", fields)
    gmsh.model.mesh.field.setAsBackgroundMesh(smallest)

    # WITHOUT THESE THREE THE FIELD IS ONLY A CEILING.  gmsh otherwise also
    # takes sizes from the geometry -- from point sizes, from the curvature of
    # the arc, and by extending the boundary spacing inward -- and takes the
    # MINIMUM of all of them, so a coarse background over a curved boundary
    # quietly refines anyway and `--size` stops meaning what it says.
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)


def check(path, rho, coils):
    """Re-read the written file and assert the properties MEQ depends on.

    THE FILE, NOT THE MODEL IN MEMORY.  A check run against the live gmsh model
    would share every assumption with the code that built it -- CLAUDE.md
    records three separate occasions in this tree where a fixture was misread
    the same way as the thing it checked.  This opens the `.msh` again from
    disk, which is the artefact MFEM will read.

    Returns a list of failure strings; empty means every property holds.
    """
    problems = []
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(path)

        tags, coords, _ = gmsh.model.mesh.getNodes()
        # BY TAG, NOT BY POSITION.  getNodes() returns `coords` ordered to match
        # `tags`, and the tags are neither sorted nor necessarily contiguous --
        # they come out grouped by the entity that owns them.  Indexing `coords`
        # with `tag - 1` therefore reads a DIFFERENT node, and the first version
        # of this check did exactly that: it reported the axis group at
        # R = 1.4928 and a coil spanning most of the disc, which looked like a
        # catastrophic meshing failure and was the checker being wrong.
        at = {int(t): (coords[3 * i], coords[3 * i + 1])
              for i, t in enumerate(tags)}
        R = coords[0::3]
        z = coords[1::3]

        # R = 0 EXACTLY, on real nodes rather than within a tolerance.  See the
        # module docstring: a domain that merely comes close to the axis has a
        # different exterior problem.
        on_axis = sum(1 for value in R if value == 0.0)
        if on_axis == 0:
            problems.append("no node is at exactly R = 0.0; the exterior "
                            "expansion is not valid on this domain")
        if min(R) < 0.0:
            problems.append("a node is at R = %.17g < 0" % min(R))
        if max(R) > rho * (1.0 + 1.0e-12):
            problems.append("a node is at R = %.17g, outside rho = %g"
                            % (max(R), rho))

        # Every boundary element belongs to the arc or to the axis and to
        # nothing else.  This is the check the first version of this file did
        # not have and needed.
        stray = {}
        counts = {}
        for group_dim, group_tag in gmsh.model.getPhysicalGroups(1):
            for entity in gmsh.model.getEntitiesForPhysicalGroup(1, group_tag):
                types, _, node_tags = gmsh.model.mesh.getElements(1, entity)
                for kind, block in zip(types, node_tags):
                    per = gmsh.model.mesh.getElementProperties(kind)[3]
                    counts[group_tag] = counts.get(group_tag, 0) + len(block) // per
                    for node in block:
                        x, y = at[int(node)]
                        near_axis = abs(x) <= AXIS_TOLERANCE
                        near_arc = abs(math.hypot(x, y) - rho) <= 1.0e-9 * rho
                        if group_tag == AXIS_ATTRIBUTE and not near_axis:
                            stray.setdefault("axis", []).append((x, y))
                        if group_tag == GAMMA_ATTRIBUTE and not near_arc:
                            stray.setdefault("Gamma", []).append((x, y))
        for where, points in stray.items():
            problems.append(
                "%d boundary nodes carry the %s attribute without lying on it, "
                "the first at R = %.4f z = %.4f -- an interior edge has been "
                "tagged as a boundary"
                % (len(points), where, points[0][0], points[0][1]))
        for wanted, name in ((GAMMA_ATTRIBUTE, "Gamma"), (AXIS_ATTRIBUTE, "axis")):
            if counts.get(wanted, 0) == 0:
                problems.append("boundary attribute %d (%s) has no elements"
                                % (wanted, name))

        # Each coil attribute covers its own rectangle and no more.
        for i, (Rmin, zmin, width, height) in enumerate(coils):
            attribute = FIRST_COIL_ATTRIBUTE + i
            entities = gmsh.model.getEntitiesForPhysicalGroup(2, attribute)
            if len(entities) == 0:
                problems.append("coil %d has no element attribute %d"
                                % (i, attribute))
                continue
            lo = [float("inf")] * 2
            hi = [float("-inf")] * 2
            for entity in entities:
                _, _, node_tags = gmsh.model.mesh.getElements(2, entity)
                for block in node_tags:
                    for node in block:
                        for axis_index, value in enumerate(at[int(node)]):
                            lo[axis_index] = min(lo[axis_index], value)
                            hi[axis_index] = max(hi[axis_index], value)
            want = (Rmin, Rmin + width, zmin, zmin + height)
            got = (lo[0], hi[0], lo[1], hi[1])
            if max(abs(a - b) for a, b in zip(want, got)) > 1.0e-9:
                problems.append(
                    "coil %d (attribute %d) covers R [%.6f, %.6f] z [%.6f, %.6f], "
                    "not the requested R [%.6f, %.6f] z [%.6f, %.6f]"
                    % ((i, attribute) + got[:2] + got[2:] + want[:2] + want[2:]))
    finally:
        gmsh.finalize()
    return problems



def check_symmetry(path, tolerance=None):
    """Is this mesh its own mirror image about z = 0?  The file, re-read.

    THE QUESTION meq::GradShafranovSolver::buildMirrorMaps ASKS, asked here
    where it costs a second rather than there where it costs a run: that one
    runs in `prepare()`, so a mesh it will refuse is refused after the spaces
    are built.  It is also worth asking of a mesh this tool did not make, which
    is why it is a mode of its own and not a private half of `--check`.

    Three findings, in ascending order of teeth:

      * every node has a partner within `tolerance` -- the count of those that
        do not is the headline, and is 3624 of 4735 on a gmsh triangulation of
        a perfectly symmetric machine;
      * the pairing is an INVOLUTION, map[ map[ i ] ] == i.  Every way a
        pairing can go wrong without leaving anything unmatched -- two nodes
        claiming one partner, a tolerance wide enough to reach a neighbour --
        leaves a map that is not its own inverse, which is to say not a
        reflection;
      * the ELEMENT set maps onto itself under that map.  Symmetric nodes do
        not make a symmetric mesh: the diagonal a triangulation picks is
        exactly what a node-only check cannot see.

    And two things a reflection has to have got right, reported alongside: the
    physical tag each attribute's image carries, which for a conductor is its
    PARTNER's and not its own, and the sign of every element, since a
    reflection reverses orientation.

    Returns (problems, report); `problems` empty means every property holds.
    """
    problems = []
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(path)

        tags, coords, _ = gmsh.model.mesh.getNodes()
        # BY TAG, NOT BY POSITION, for the reason `check` records at length.
        at = {int(tag): (coords[3*i], coords[3*i + 1])
              for i, tag in enumerate(tags)}
        if not at:
            return ["%s carries no nodes" % path], dict(nodes=0)
        if tolerance is None:
            extent = max(abs(R) + abs(z) for (R, z) in at.values())
            tolerance = SYMMETRY_TOLERANCE*max(extent, 1.0)

        def cell(value):
            return int(round(value/tolerance))

        table = {}
        for tag, (R, z) in at.items():
            table.setdefault((cell(R), cell(z)), []).append(tag)

        mirror = {}
        unpaired = []
        seam = 0
        worst = 0.0
        for tag, (R, z) in at.items():
            if abs(z) <= tolerance:
                seam += 1
            found, offset = None, 0.0
            # The 3 x 3 sweep is not fastidiousness: a coordinate a hair either
            # side of a cell boundary hashes to a neighbour of the cell its
            # partner is in, and the lookup would miss a pair that is exact.
            for dr in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for other in table.get((cell(R) + dr, cell(-z) + dz), ()):
                        gap = max(abs(at[other][0] - R), abs(at[other][1] + z))
                        if gap <= tolerance:
                            found, offset = other, gap
            if found is None:
                unpaired.append(tag)
            else:
                mirror[tag] = found
                worst = max(worst, offset)

        if unpaired:
            R, z = at[unpaired[0]]
            problems.append(
                "%d of %d nodes have no mirror partner within %g m, the first "
                "at R = %.6f z = %.6f. meq::GradShafranovSolver refuses this "
                "mesh by name rather than projecting onto something that is "
                "not a reflection"
                % (len(unpaired), len(at), tolerance, R, z))

        involution = sum(1 for tag in mirror
                         if mirror.get(mirror[tag], -1) != tag)
        if involution:
            problems.append(
                "%d nodes reflect to a node that does not reflect back, so the "
                "pairing is not an involution and is therefore not a "
                "reflection" % involution)

        # ---- the elements, and the attribute each image carries ----
        elements = []
        physical_of = {}
        for dimension in (1, 2):
            for _, entity in gmsh.model.getEntities(dimension):
                groups = gmsh.model.getPhysicalGroupsForEntity(dimension,
                                                               entity)
                physical = int(groups[0]) if len(groups) else 0
                kinds, _, blocks = gmsh.model.mesh.getElements(dimension,
                                                               entity)
                for kind, block in zip(kinds, blocks):
                    per = gmsh.model.mesh.getElementProperties(kind)[3]
                    for start in range(0, len(block), per):
                        nodes = tuple(int(value)
                                      for value in block[start:start + per])
                        elements.append((dimension, kind, physical, nodes))
                        physical_of[(dimension, kind,
                                     tuple(sorted(nodes)))] = physical

        stray = 0
        pairs = {}
        for dimension, kind, physical, nodes in elements:
            if any(node not in mirror for node in nodes):
                stray += 1
                continue
            key = (dimension, kind,
                   tuple(sorted(mirror[node] for node in nodes)))
            if key not in physical_of:
                stray += 1
                continue
            pairs.setdefault((dimension, physical), set()).add(
                physical_of[key])
        if stray:
            problems.append(
                "%d of %d elements have no image in the element set, so the "
                "nodes may be paired but the triangulation is not"
                % (stray, len(elements)))
        for (dimension, physical), images in sorted(pairs.items()):
            if len(images) != 1:
                problems.append(
                    "dimension %d attribute %d reflects onto attributes %s -- "
                    "one attribute cannot be the image of a region and of "
                    "part of another"
                    % (dimension, physical, sorted(images)))

        # ---- orientation, which a reflection reverses ----
        negative = 0
        for dimension, kind, physical, nodes in elements:
            if dimension != 2:
                continue
            (r0, z0), (r1, z1), (r2, z2) = (at[node] for node in nodes[:3])
            if 0.5*((r1 - r0)*(z2 - z0) - (r2 - r0)*(z1 - z0)) <= 0.0:
                negative += 1
        if negative:
            problems.append(
                "%d of %d surface elements have a non-positive signed area. A "
                "reflection reverses orientation, so an image element's nodes "
                "have to be permuted; MFEM would integrate these with the "
                "wrong sign" % (negative, sum(1 for e in elements if e[0] == 2)))

        report = dict(nodes=len(at), unpaired=len(unpaired), seam_nodes=seam,
                      elements=len(elements),
                      surface_elements=sum(1 for e in elements if e[0] == 2),
                      involution_failures=involution, unmatched_elements=stray,
                      negative_elements=negative, worst_pairing=worst,
                      tolerance=tolerance,
                      attribute_pairs={key: sorted(value)
                                       for key, value in sorted(pairs.items())})
    finally:
        gmsh.finalize()
    return problems, report


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rho", type=float, default=1.5,
                   help="radius of the semicircle Gamma, metres. Gamma must "
                        "enclose every conductor: the exterior expansion is "
                        "only valid where the field is Delta*-harmonic")
    p.add_argument("--size", type=float, default=0.15,
                   help="background element size, metres")
    p.add_argument("--order", type=int, default=1,
                   help="geometric order; >1 curves the arc")
    p.add_argument("--coil", type=float, nargs=4, action="append",
                   metavar=("RMIN", "ZMIN", "WIDTH", "HEIGHT"), default=None,
                   help="a rectangular coil, repeatable. Meshed TO, and given "
                        "element attribute 10 + i in this order")
    p.add_argument("--coil-size", type=float, default=None,
                   help="element size inside the conductors; defaults to --size")
    p.add_argument("--plasma", type=float, nargs=4, default=None,
                   metavar=("RMIN", "ZMIN", "WIDTH", "HEIGHT"),
                   help="a box to refine inside, where the plasma is expected")
    p.add_argument("--plasma-size", type=float, default=None,
                   help="element size inside --plasma; required with it")
    p.add_argument("--align-plasma", action="store_true",
                   help="fragment the --plasma box in as well, so its edges "
                        "are mesh lines and stay so under uniform refinement. "
                        "For a source that jumps across a prescribed line -- "
                        "a mirror's axial cutoff -- which caps the order "
                        "wherever the line cuts elements. The box keeps the "
                        "vacuum attribute and must lie inside the disc, clear "
                        "of every conductor")
    p.add_argument("--throat-polygon", type=float, nargs="+", action="append",
                   metavar="R_Z",
                   help="a mirror box's end, as alternating R and Z from the "
                        "axis (R = 0 exactly) to the arc, R increasing: "
                        "fragmented in as straight element faces, the vacuum "
                        "beyond it taking attribute 40.  meq --mesh-command "
                        "emits two, the planes |z| = z_edge "
                        "(meq::throatPlane())")
    p.add_argument("--align-coil", type=float, nargs=4, action="append",
                   metavar=("RMIN", "ZMIN", "WIDTH", "HEIGHT"), default=None,
                   help="a conductor rectangle fragmented in as GEOMETRY ONLY, "
                        "repeatable: its edges become mesh lines, its pieces "
                        "keep the vacuum attribute and no size field grades "
                        "it. For a conductor the solve subtracts, so that the "
                        "cells its copper occupies are whole; [mesh.generate] "
                        "AlignConductors emits it. May not overlap a --coil")
    p.add_argument("--vessel", type=float, nargs="+", default=None,
                   metavar="R Z",
                   help="a closed vessel polygon, given as alternating R and Z "
                        "in metres. Everything inside Gamma, outside this and "
                        "not a conductor takes element attribute %d, which "
                        "[source] ExcludeAttributes can then name as a region "
                        "that can never be plasma. The polygon is fragmented "
                        "in, so its edges are mesh faces."
                        % OUTSIDE_VESSEL_ATTRIBUTE)
    p.add_argument("--limiter", type=float, nargs=3, default=None,
                   metavar=("R0", "Z0", "A"),
                   help="a circular limiter to mesh TO, given element "
                        "attribute 20 inside it. A limiter is prescribed input "
                        "and does not move with the solution, so aligning to "
                        "it is the same argument as aligning to a conductor -- "
                        "and it is what lets the contact be FOUND on the curve "
                        "rather than prescribed as a point")
    p.add_argument("--label-lines", metavar="FILE", default=None,
                   help="polylines to grade toward, `R z` a row and a blank "
                        "line between lines: a mirror's label lines, across "
                        "which F jumps. Size-field input only; nothing is "
                        "meshed to them (the module docstring)")
    p.add_argument("--label-size", type=float, default=None,
                   help="element size within --label-width of a label line; "
                        "required with --label-lines")
    p.add_argument("--label-width", type=float, default=None,
                   help="distance from a label line within which elements "
                        "take --label-size; defaults to --label-size, the "
                        "elements a line cuts and their neighbours")
    p.add_argument("--label-growth", type=float, default=0.3,
                   help="the size's growth per unit distance beyond "
                        "--label-width, up to the --plasma-size or --size "
                        "around it: the mesher's grading rate")
    p.add_argument("--size-table", metavar="FILE", default=None,
                   help="a size at every point of the disc, in place of "
                        "--plasma-size: what meq --mesh-command writes under "
                        "[mesh.generate] SizeFromSource, and names here with "
                        "its --size-digest")
    p.add_argument("--size-digest", metavar="HEX", default=None,
                   help="the digest --size-table must carry; required with it")
    p.add_argument("--transition", type=float, default=None,
                   help="width of the graded transition out of a refined "
                        "region, metres; defaults to four background sizes")
    p.add_argument("--symmetric", action="store_true",
                   help="mesh the half z >= 0 and REFLECT it, so the result "
                        "is its own mirror image node for node and element "
                        "for element. [solver] UpDownSymmetry is a "
                        "dof-for-dof average and needs one; a triangulation "
                        "of a symmetric geometry is not one, because every "
                        "mesher picks diagonals. The geometry must itself be "
                        "symmetric and an unpaired conductor is refused")
    p.add_argument("--symmetry-check", metavar="FILE", default=None,
                   help="read FILE and report whether it is mirror-symmetric "
                        "about z = 0 -- the question meq's buildMirrorMaps "
                        "asks. Generates nothing and ignores every other "
                        "option; non-zero exit if the mesh is not")
    p.add_argument("--check", action="store_true",
                   help="re-read the written file and assert MEQ's "
                        "preconditions on it; non-zero exit if any fails")
    p.add_argument("-o", "--out", default="halfdisc.msh")
    a = p.parse_args()

    if a.symmetry_check is not None:
        return _report_symmetry(a.symmetry_check)

    coils = a.coil or []
    for (R, z, w, h) in coils:
        if R <= 0.0:
            p.error("a coil at RMIN = %g reaches or crosses the axis; the "
                    "operator's 1/R is not integrable through R = 0, which is "
                    "the same refusal meq::Coil and [[coils]] make" % R)
        if w <= 0.0 or h <= 0.0:
            p.error("a coil of WIDTH %g HEIGHT %g has no cross-section" % (w, h))
        if math.hypot(max(abs(R), abs(R + w)), max(abs(z), abs(z + h))) >= a.rho:
            p.error("a coil reaches R = %g z = %g, outside or on Gamma at "
                    "rho = %g. The exterior expansion assumes the field is "
                    "Delta*-harmonic outside Gamma, and a current there is not"
                    % (R + w, max(abs(z), abs(z + h)), a.rho))
    align_coils = a.align_coil or []
    for (R, z, w, h) in align_coils:
        # --coil's own refusals, for --coil's reasons: the rectangle is
        # fragmented into the disc, so it must be inside it and clear of the
        # axis, and it must have an area.
        if R <= 0.0:
            p.error("an --align-coil at RMIN = %g reaches or crosses the axis, "
                    "which a [[coils]] block may not" % R)
        if w <= 0.0 or h <= 0.0:
            p.error("an --align-coil of WIDTH %g HEIGHT %g has no "
                    "cross-section" % (w, h))
        if math.hypot(max(abs(R), abs(R + w)), max(abs(z), abs(z + h))) >= a.rho:
            p.error("an --align-coil reaches R = %g z = %g, outside or on the "
                    "arc at rho = %g" % (R + w, max(abs(z), abs(z + h)), a.rho))
        # AND NOT OVER A --coil, whose pieces are told by their centre of mass:
        # a piece of both would take the coil's attribute for part of a
        # rectangle that is meant to carry none.
        for (cR, cz, cw, ch) in coils:
            if (R < cR + cw and cR < R + w and z < cz + ch and cz < z + h):
                p.error("an --align-coil overlaps the --coil at ( %g, %g ). "
                        "A meshed conductor is already aligned to; the option "
                        "is for one the solve subtracts" % (cR, cz))
    if (a.plasma is None) != (a.plasma_size is None):
        p.error("--plasma and --plasma-size go together: a region with no size "
                "refines nothing, and a size with no region has nowhere to act")

    if a.align_plasma:
        if a.plasma is None:
            p.error("--align-plasma aligns the --plasma box, and there is none")
        R, z, w, h = a.plasma
        if R < 0.0 or w <= 0.0 or h <= 0.0:
            p.error("--align-plasma needs a box with R >= 0 and a positive "
                    "extent; got RMIN %g WIDTH %g HEIGHT %g" % (R, w, h))
        # THE --vessel REFUSAL'S REASON: fragment keeps the part of a tool
        # outside the shape it is fragmented into, so a box reaching past the
        # arc would add mesh beyond Gamma with Gamma's attribute inside it.
        if math.hypot(R + w, max(abs(z), abs(z + h))) >= a.rho:
            p.error("--align-plasma's box reaches R = %g z = %g, on or outside "
                    "the arc at rho = %g" % (R + w, max(abs(z), abs(z + h)),
                                             a.rho))
        # AND A PIECE OF IT INSIDE A CONDUCTOR would be told a coil by its
        # centre of mass and a vacuum by nothing, so an overlap is refused
        # rather than resolved.
        for (cR, cz, cw, ch) in coils:
            if (R < cR + cw and cR < R + w and z < cz + ch and cz < z + h):
                p.error("--align-plasma's box overlaps the conductor at "
                        "( %g, %g ); a box aligned to is geometry, and the "
                        "attributes cannot say a region is both"
                        % (cR, cz))
        if a.symmetric and abs(2.0*z + h) > SYMMETRY_TOLERANCE*max(a.rho, 1.0):
            p.error("--align-plasma makes the box geometry, so --symmetric "
                    "needs it symmetric about z = 0; z [%g, %g] is not"
                    % (z, z + h))

    throat_polygons = []
    for numbers in (a.throat_polygon or []):
        if len(numbers) < 4 or len(numbers) % 2 != 0:
            p.error("--throat-polygon takes alternating R and Z, at least two "
                    "vertices; got %d numbers" % len(numbers))
        polygon = [(numbers[i], numbers[i + 1])
                   for i in range(0, len(numbers), 2)]
        # THE AXIS EXACTLY, for the axis's own reason (the module docstring),
        # and the ARC to the tolerance a vertex is written to, then put on it
        # exactly, so the arc stays the circle it is.
        if polygon[0][0] != 0.0:
            p.error("--throat-polygon starts at R = %r; it starts ON the axis, "
                    "R = 0 exactly" % polygon[0][0])
        R1, z1 = polygon[-1]
        reach = math.hypot(R1, z1)
        if abs(reach - a.rho) > AXIS_TOLERANCE*max(a.rho, 1.0):
            p.error("--throat-polygon ends at radius %r, not on the arc at "
                    "rho = %r" % (reach, a.rho))
        polygon[-1] = (R1*a.rho/reach, z1*a.rho/reach)
        for (R0, z0), (R1, z1) in zip(polygon, polygon[1:]):
            if not R1 > R0:
                p.error("--throat-polygon's R must increase vertex by vertex; "
                        "it goes from %r to %r" % (R0, R1))
        for (R, z) in polygon[1:-1]:
            if math.hypot(R, z) >= a.rho:
                p.error("--throat-polygon's vertex ( %r, %r ) is on or outside "
                        "the arc at rho = %r" % (R, z, a.rho))
        throat_polygons.append(polygon)
    if len(throat_polygons) > 2:
        p.error("a box has two ends, and %d --throat-polygon were given"
                % len(throat_polygons))
    if throat_polygons and a.align_plasma:
        p.error("--throat-polygon is the box's ends, and --align-plasma's "
                "rectangle would put a second edge beside each; give one")
    if throat_polygons and a.symmetric:
        # A MIRROR BOX'S ENDS ARE GEOMETRY, so under --symmetric they are
        # refused as a conductor is unless they pair: two ends, each the
        # other's image under z -> -z vertex for vertex. Only the upper one
        # is built; the lower arrives as its reflection, attribute 40 and all.
        tolerance = SYMMETRY_TOLERANCE*max(a.rho, 1.0)
        if len(throat_polygons) != 2:
            p.error("--symmetric needs a box's two ends, each the other's "
                    "reflection about z = 0; %d --throat-polygon were given"
                    % len(throat_polygons))
        upper, lower = sorted(throat_polygons, key=lambda polygon: -polygon[0][1])
        if (len(upper) != len(lower) or min(z for _, z in upper) <= 0.0
                or any(abs(Ru - Rl) > tolerance or abs(zu + zl) > tolerance
                       for (Ru, zu), (Rl, zl) in zip(upper, lower))):
            p.error("--throat-polygon's two ends are not each other's image "
                    "under z -> -z within %g m, so --symmetric would mesh one "
                    "end and report its reflection as the other end of a box "
                    "nobody described" % tolerance)

    # THE CONDUCTOR ATTRIBUTES RUN 10, 11, ... AND THE OTHER TWO ARE FIXED
    # NUMBERS IN THAT RANGE, so enough conductors collide with them.  The
    # eleventh coil is attribute 20 and the twenty-first is 30, and an element
    # carrying one of those is then two things at once -- which nothing
    # downstream can tell, `[source] ExcludeAttributes = [ 30 ]` least of all.
    #
    # REFUSED RATHER THAN RENUMBERED.  Moving LIMITER_ATTRIBUTE out of the way
    # would change every mesh that already has one and every config that names
    # it, to buy a case nobody has posed: the machines with twenty conductors
    # are free boundary with no meshed limiter, and the limiter cases have two
    # coils.  The refusal costs those nothing and says what to do.
    coils = a.coil or []
    if a.limiter is not None and len(coils) + 10 > LIMITER_ATTRIBUTE:
        p.error("%d conductors reach attribute %d, which is the limiter's, so "
                "the %dth --coil and the --limiter interior would be the same "
                "element attribute. Mesh the limiter as a coil, or drop "
                "--limiter and recover its faces from the geometry"
                % (len(coils), LIMITER_ATTRIBUTE,
                   LIMITER_ATTRIBUTE - 10 + 1))
    if a.vessel is not None and len(coils) + 10 > OUTSIDE_VESSEL_ATTRIBUTE:
        p.error("%d conductors reach attribute %d, which is the outside of the "
                "vessel, so the %dth --coil and everything beyond the vessel "
                "would be the same element attribute -- and [source] "
                "ExcludeAttributes would then exclude a conductor"
                % (len(coils), OUTSIDE_VESSEL_ATTRIBUTE,
                   OUTSIDE_VESSEL_ATTRIBUTE - 10 + 1))

    if a.limiter is not None:
        lr, lz, la = a.limiter
        if la <= 0.0:
            p.error("a limiter of radius %g has no interior" % la)
        if lr - la <= 0.0:
            p.error("a limiter at R0 = %g a = %g reaches the axis; a closed "
                    "plasma surface through R = 0 carries a non-integrable "
                    "1/R, which is meq::BoundaryShape's own refusal" % (lr, la))
        if math.hypot(lr + la, abs(lz) + la) >= a.rho:
            p.error("a limiter reaching R = %g z = %g is outside Gamma at "
                    "rho = %g; the plasma has to be inside the coupled domain"
                    % (lr + la, abs(lz) + la, a.rho))
        for (R, z, w, h) in coils + align_coils:
            nearest_r = min(max(lr, R), R + w)
            nearest_z = min(max(lz, z), z + h)
            if math.hypot(nearest_r - lr, nearest_z - lz) < la:
                p.error("the limiter circle ( %g, %g ) a = %g cuts the "
                        "conductor at ( %g, %g ); fragmenting both would make "
                        "a surface that is inside the limiter AND inside a "
                        "coil, which the attributes cannot express"
                        % (lr, lz, la, R, z))

    vessel = None
    if a.vessel is not None:
        if len(a.vessel) < 6 or len(a.vessel) % 2 != 0:
            p.error("--vessel takes alternating R and Z and needs at least "
                    "three points, so an even count of six or more; got %d "
                    "numbers" % len(a.vessel))
        vessel = [(a.vessel[i], a.vessel[i + 1])
                  for i in range(0, len(a.vessel), 2)]
        for (R, z) in vessel:
            if R < 0.0:
                p.error("--vessel reaches R = %g, and the half-disc is R >= 0"
                        % R)
            # AND IT HAS TO FIT INSIDE THE DISC, which is the refusal --coil
            # and --limiter already make and this one did not.  `occ.fragment`
            # keeps the parts of a tool that lie OUTSIDE the shape it is
            # fragmented into, so a vessel reaching past rho adds surfaces to
            # the model that are not the domain: measured, a polygon out to
            # R = 2.5 on rho = 1.5 writes a mesh reaching R = 2.5 with 32
            # nodes carrying Gamma's attribute in the middle of it.  Gamma's
            # attribute is what carries the transferred exterior datum, so
            # that is an interior Dirichlet condition converging at full order
            # to the wrong equilibrium.  The disc is convex, so testing the
            # VERTICES tests the whole outline.
            if math.hypot(R, z) >= a.rho:
                p.error("--vessel reaches ( %g, %g ), on or outside Gamma at "
                        "rho = %g. The vessel is fragmented INTO the disc, so "
                        "the part of it that sticks out becomes mesh of its "
                        "own -- a domain bigger than the one the exterior "
                        "expansion is written for, with Gamma's attribute on "
                        "edges inside it" % (R, z, a.rho))
        if _polygon_area(vessel) <= 0.0:
            p.error("--vessel has zero area: its points are collinear or "
                    "repeated")

    partner = None
    if a.symmetric:
        # THE REFUSALS ARE ABOUT THE MACHINE AND THEY COME FIRST.  Reflecting
        # a geometry that is not its own mirror image produces a mesh of a
        # DIFFERENT machine -- conductors below the midplane replaced by the
        # images of the ones above -- which converges at full order and which
        # nothing downstream can question, since the mesh is all it gets.
        tolerance = SYMMETRY_TOLERANCE*max(a.rho, 1.0)
        try:
            partner, worst = _mirror_partners(coils, tolerance)
            # An aligned rectangle is geometry, so it is reflected as a
            # conductor is and must be paired as one; only the pairing's
            # existence matters, since it carries no attribute to map.
            _mirror_partners(align_coils, tolerance)
        except ValueError as failure:
            p.error(str(failure))
        if a.limiter is not None and a.limiter[1] != 0.0:
            p.error("--limiter names ONE circle and --symmetric would need a "
                    "mirror pair of them, so a limiter at Z0 = %g has no "
                    "partner the option can express. A limiter on the "
                    "midplane, Z0 = 0, is its own" % a.limiter[1])
        if vessel is not None and not _polygon_is_mirrored(vessel, tolerance):
            p.error("--vessel's outline is not its own image under z -> -z "
                    "within %g m, so --symmetric would mesh the upper half of "
                    "one vessel and report the reflection as the other half "
                    "of a vessel nobody described" % tolerance)
        # AND THE SIZE FIELD IS NOT REFUSED, WHICH IS THE LINE WORTH DRAWING
        # CAREFULLY.  --plasma says where elements are SMALL rather than where
        # anything is, so an asymmetric box makes a valid mesh of the right
        # machine; the half that is meshed gets exactly the refinement asked
        # for and the other half gets its reflection.  Said out loud rather
        # than left to be discovered from an element count.
        if (a.plasma is not None
                and abs(2.0*a.plasma[1] + a.plasma[3]) > tolerance):
            print("  note: --plasma z [%.4f, %.4f] is not symmetric about "
                  "z = 0. It is a size field and not geometry, so the machine "
                  "is unaffected; z >= 0 is refined as asked and z < 0 gets "
                  "the reflection of that"
                  % (a.plasma[1], a.plasma[1] + a.plasma[3]))
        if coils:
            print("  symmetric: %d conductors paired about z = 0, %d of them "
                  "their own mirror, worst discrepancy %.3e m"
                  % (len(coils), sum(1 for i, j in enumerate(partner)
                                     if i == j), worst))

    label_lines = None
    if a.label_lines is not None:
        if a.label_size is None or a.label_size <= 0.0:
            p.error("--label-lines needs a positive --label-size")
        if a.label_width is None:
            a.label_width = a.label_size
        if a.label_width <= 0.0 or a.label_growth <= 0.0:
            p.error("--label-width and --label-growth must be positive; got "
                    "%g and %g" % (a.label_width, a.label_growth))
        if a.symmetric:
            p.error("--label-lines beside --symmetric is not built: the lines "
                    "are solved, and nothing makes them their own reflection")
        label_lines, line = [], []
        for row in open(a.label_lines):
            words = row.split()
            if row.lstrip().startswith("#"):
                continue
            if not words:
                if line:
                    label_lines.append(line)
                line = []
                continue
            line.append((float(words[0]), float(words[1])))
        if line:
            label_lines.append(line)
        if not label_lines or any(len(one) < 2 for one in label_lines):
            p.error("--label-lines %s holds no polyline of two or more points"
                    % a.label_lines)
    elif a.label_size is not None or a.label_width is not None:
        p.error("--label-size and --label-width grade toward --label-lines, "
                "and none were given")

    size_table = None
    if (a.size_table is None) != (a.size_digest is None):
        p.error("--size-table and --size-digest go together")
    if a.size_table is not None:
        if a.plasma_size is not None or label_lines:
            p.error("--size-table is the size everywhere, so --plasma-size and "
                    "--label-lines have nothing left to say")
        try:
            notes, size_table = read_size_table(a.size_table, a.size_digest)
        except (OSError, ValueError) as error:
            p.error("--size-table: %s" % error)
        for note in notes:
            print("  %s" % note)

    transition = a.transition if a.transition is not None else 4.0 * a.size
    rep = build(a.rho, coils, a.size, a.out, a.order, a.plasma, a.plasma_size,
                a.coil_size, transition, a.limiter, vessel, a.symmetric,
                partner, a.align_plasma, align_coils, throat_polygons,
                label_lines, a.label_size, a.label_width, a.label_growth,
                size_table)
    print("  %s: %d elements, %d nodes, %d surfaces (%d coil, %d limiter, "
          "%d outside the vessel), %d arc curves, %d axis curves"
          % (a.out, rep["elements"], rep["nodes"], rep["surfaces"],
             rep["coils"], rep["limiter_surfaces"],
             rep["outside_vessel_surfaces"], rep["arc_curves"],
             rep["axis_curves"]))
    if throat_polygons:
        print("  the box's ends: %d straight edges from %d polygon(s), %d "
              "surfaces beyond them at attribute %d"
              % (rep["throat_edges"], len(throat_polygons),
                 rep["beyond_throat_surfaces"], BEYOND_THROAT_ATTRIBUTE))
    if a.symmetric:
        print("  reflected about z = 0: %d curves on the seam carry no "
              "physical group, %d nodes are shared by both halves. The "
              "surface and curve counts above are the half gmsh meshed; the "
              "elements, the nodes and the conductors are the whole file"
              % (rep["seam_curves"], rep["seam_nodes"]))

    if a.check:
        problems = check(a.out, a.rho, coils)
        for problem in problems:
            print("  FAIL: %s" % problem, file=sys.stderr)
        if problems:
            return 1
        print("  check: R reaches 0 exactly, Gamma and the axis are the outer "
              "boundary and nothing else, every coil covers its rectangle")
        if a.symmetric and _report_symmetry(a.out) != 0:
            return 1
    return 0


def _report_symmetry(path):
    """`--symmetry-check`, and the tail of `--symmetric --check`."""
    problems, rep = check_symmetry(path)
    for problem in problems:
        print("  FAIL: %s" % problem, file=sys.stderr)
    print("  %s: %d nodes (%d unpaired, %d on the seam), %d elements (%d "
          "surface, %d without an image), involution failures %d, "
          "non-positive elements %d, worst pairing %.3e m at a tolerance of "
          "%.3e m"
          % (path, rep["nodes"], rep["unpaired"], rep["seam_nodes"],
             rep["elements"], rep["surface_elements"],
             rep["unmatched_elements"], rep["involution_failures"],
             rep["negative_elements"], rep["worst_pairing"],
             rep["tolerance"]))
    print("  attributes: %s"
          % ", ".join("%dD %d -> %s" % (dimension, physical,
                                        ",".join(str(v) for v in images))
                      for (dimension, physical), images
                      in rep["attribute_pairs"].items()))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
