"""MaNTA's ``EquilibriumModel`` over a content-driven ``meq.Session``: MC-8,
MEQ's half (MANTA-EQUILIBRIUM-PLAN.md section 4.7, MC-8 and section 8.5.9).

MaNTA hands the model its transport state at the basis nodes; the model
returns the geometry MaNTA's mirror case reads, DM4's slots and route A's
outputs, at whichever points it asks, and with ``response =
manta.EquilibriumResponse.Model`` the response ``G' dp`` along a direction of
that state. The model owns the maps between MaNTA's variables and MEQ's
inputs (Pi, section 4.7):

* each ion's content ``N_s`` and the angular momentum ``L`` (per unit x) pass
  through as their moments against MEQ's face-knot basis, ``b_j = int l_j N
  dx``, the Galerkin moments of MaNTA's state: in every cell the degree-k
  polynomial its k + 1 basis nodes' values fix (MaNTA's state is that
  polynomial), integrated exactly by Gauss-Legendre at enough points for
  degree p + k (cell_quadrature()); or, as a fallback, from values and
  slopes at the faces, by ``meq.content_moments``. MaNTA's weights, its
  interpolatory rule on its nodes, are exact only to degree k, and are not
  used;
* the temperatures ``T_s = ( 2/3 ) W_s/N_s`` at the nodes, ``W_s`` the energy
  content: the L2 projection onto the same face-knot Hermite space, with
  the exact mass matrix, of the cellwise degree-k interpolant of the nodal
  T_s -- values and psi_n-slopes at the faces, one ``T_i`` shared by every
  ion (Q6) and ``T_e`` from the electrons' energy over their quasineutral
  content ``sum_i Z_i N_i``. A node where a content is not positive is
  refused, never clamped.

``x = psi_n`` (DM1): the band is the whole plasma, from the electrode's label,
x = 0, to the limiter's, x = 1 (MIRROR-BAND-PLAN.md MB-0). The lines MEQ serves are at
MaNTA's faces and its basis nodes, frozen for the session at the first solve,
so the geometry is read at those points exactly; any other point is refused
by name. MaNTA's output points (``[configuration] OutputPoints``, where its
NetCDF output and restart file read every slot) are frozen beside them for
their values only: an output point that is no physics line has no response,
and an ``applyResponse`` asked there is refused by name.

Each density is MEQ's own unknown N_s on the band, read there and nowhere
else; an iterate whose density is not positive somewhere on it is refused,
never read. F, the densities and the pressure jump to zero at each label
wherever MaNTA's boundary values are not zero.

A PLASMA GIVEN, NOT FOUND (``GivenPlasma``, ANISOTROPY-PLAN.md AN-7): a
kinetic code's phi, omega and distributions on MaNTA's surfaces, handed over
by ``MirrorCoupling.give()``. Every Solve is then the equilibrium of that
plasma, whatever MaNTA's state, until another is given; the slots gain what it
delivers of each species and its largest residual charge, by which the outer
loop closes, and there is no response. Until one is given the answer is the
content-driven one, which is where the kinetic code gets its first lines.

``MirrorCoupling`` is the model without MaNTA: what a test drives directly.
``model( ... )`` wraps it in a ``manta.EquilibriumModel`` subclass, importing
``manta`` only then.
"""

import copy
import json
import math
import os
import sys
import time
import tomllib

import numpy

from ._meq import (DEFAULT_ACCURACY_TARGET, BandTable, ConfigError, Session, SolveError, Table, content_moments,
                   potential_on_heights, transport_nodes)

#: The coupled run's degree (D8), the adapter's default and not meq's.
DEGREE_DEFAULT = 3

#: MaNTA's [configuration] OutputPoints default (ConfigSchema.cpp).
OUTPUT_POINTS_DEFAULT = 301

#: The first Solve's continuation (MirrorCoupling.continue_to()): the
#: smallest step in its parameter before it refuses, six halvings of the
#: whole way; [MEQEquilibrium] ContinuationMinimumStep.
CONTINUATION_MINIMUM_STEP_DEFAULT = 2.0**-6
#: The content moments' base rule order a MaNTA session runs at, every
#: target (the user's rule, 2026-12-09, MEASUREMENTS.md M-664): order 6 is the
#: lowest whose rows' Jacobian is exact; [MEQEquilibrium] ContentMomentOrder,
#: or MEQ's [discretisation] ContentMomentOrder, replaces it.
CONTENT_MOMENT_ORDER_DEFAULT = 6
#: The band's counts a MaNTA session runs at, at a target of
#: BAND_NODES_LOOSE_TARGET or looser (the user's, 2026-12-09, MEASUREMENTS.md
#: M-666): 25 in psi and 25 in sigma a half, where 25 x 25 delivers the
#: contents within 6.9e-4 and L within 7.5e-4 of 65 x 65 in a third of the
#: warm Solve's time. At a tighter target the band's counts stay derived (the
#: delivered stop). [MEQEquilibrium] MirrorBandPsiNodes / MirrorBandSigmaNodes,
#: or MEQ's [output] keys of those names, replace it.
BAND_NODES_LOOSE = 25
BAND_NODES_LOOSE_TARGET = 1e-3
#: psi's count at that target where the band is elements on MaNTA's cells
#: (MirrorBandPsiBasis = "elements"): each element's, 7 and from
#: BAND_NODES_ELEMENT_FINE_CELLS cells 5, the fewest that hold every line
#: quantity, dV'/dpsi included, to 1e-3 (MEASUREMENTS.md M-829).
BAND_NODES_ELEMENT = 7
BAND_NODES_ELEMENT_FINE = 5
BAND_NODES_ELEMENT_FINE_CELLS = 16

#: How near a point is to a line to be read there: MaNTA's points and the
#: lines frozen from them are the same doubles up to their own arithmetic.
LINE_TOLERANCE = 1e-12

#: DM4's per-line slots, by the names apply_response() and the snapshot use,
#: and the line's x-derivatives the mirror case reads beside them (V''s and
#: each half's length's).
LINE_SLOTS = ("psi", "dpsi_dx", "Vprime", "R_mid", "B_mid", "dR_mid_dx", "R_throat_lower", "R_throat_upper",
              "B_throat_lower", "B_throat_upper", "L_par_lower", "L_par_upper",
              "dVprime_dx", "dL_par_lower_dx", "dL_par_upper_dx")
#: DM4's per-node slots, each at every s node, and their x-derivatives at
#: fixed s.
NODE_SLOTS = ("R_j", "B_j", "dR_j_dx", "dB_j_dx", "Z_j", "dZ_j_dx")
#: Route A's per-line outputs beside the species': omega and its
#: x-derivative, and the reference phi = 0 and n_hat_<s> are taken at --
#: R_midplane, the midplane gauge's crossing R_0( Psi ) at the line's label
#: (Snapshot.lines()' R_crossing), and dR_midplane_dx. R_midplane is not
#: R_mid, the line's own midplane radius (the band map's s = 0 node): the
#: two differ by the gauge's interpolation and the band's discretisation.
ROUTE_A_LINE_SLOTS = ("omega", "domega_dx", "R_midplane", "dR_midplane_dx")
#: Route A's per-node outputs beside the species': phi and its x-derivative
#: at fixed s.
ROUTE_A_NODE_SLOTS = ("phi_j", "dphi_j_dx")
#: A GIVEN plasma's own per-line slots, after every other: content_<s>, what
#: the answer delivers of each species per unit x on that line, and the line's
#: largest | sum_s Z_s n_s | over half of sum_s | Z_s | n_s
#: (Snapshot.held_lines). Not a content-driven run's: its contents are the
#: rows' and its charge is zero.
GIVEN_LINE_SLOT = "residual_charge"
#: The uniform heights a given potential is carried to, over | z | <=
#: AxialEdge; [MEQEquilibrium] PotentialHeights.
POTENTIAL_HEIGHTS_DEFAULT = 129


def hermite_basis(knots, psi):
    """MEQ's face-knot basis on the band at ``psi`` (psi_n): the cubic Hermite
    functions on ``knots``, entry 2 i knot i's value function and 2 i + 1 its
    psi_n-slope function, as meq::ContentBasis lays them out. A row of
    ``2 len( knots )`` a point."""
    knots = numpy.asarray(knots, dtype=float)
    psi = numpy.atleast_1d(numpy.asarray(psi, dtype=float))
    out = numpy.zeros((psi.size, 2 * knots.size))
    for q, p in enumerate(psi):
        if p < knots[0] or p > knots[-1]:
            raise ValueError(f"meq.manta: psi_n = {p} is off the band [{knots[0]}, {knots[-1]}]")
        i = min(int(numpy.searchsorted(knots, p, side="right")) - 1, knots.size - 2)
        h = knots[i + 1] - knots[i]
        t = (p - knots[i]) / h
        out[q, 2 * i] = 2 * t**3 - 3 * t**2 + 1
        out[q, 2 * i + 1] = h * (t**3 - 2 * t**2 + t)
        out[q, 2 * i + 2] = -2 * t**3 + 3 * t**2
        out[q, 2 * i + 3] = h * (t**3 - t**2)
    return out


#: The face-knot basis's degree, p: the cubic Hermite functions
#: (meq::ContentBasis).
BASIS_DEGREE = 3


def cell_rule(degree, nodes):
    """The Gauss-Legendre rule cell_quadrature() integrates a cell on when
    the state is of degree ``degree`` (k) and the basis of BASIS_DEGREE (p),
    and ``nodes`` (k + 1) are where the state is given: ceil( ( p + k + 1 )/2 )
    points, exact for the moments' degree p + k, and at least p + 1, exact for
    the mass matrix's 2p. Returns the points and weights on [ 0, 1 ] and
    the Lagrange matrix from the nodes' values (scaled to [ 0, 1 ]) to the
    points'."""
    count = max(math.ceil((BASIS_DEGREE + degree + 1) / 2), BASIS_DEGREE + 1)
    g, w = numpy.polynomial.legendre.leggauss(count)
    g, w = 0.5 * (g + 1.0), 0.5 * w
    nodes = numpy.asarray(nodes, dtype=float)
    lagrange = numpy.ones((count, nodes.size))
    for i in range(nodes.size):
        for j in range(nodes.size):
            if i != j:
                lagrange[:, i] *= (g - nodes[j]) / (nodes[i] - nodes[j])
    return g, w, lagrange


def star_points(faces, degree):
    """MaNTA's k + 2 star nodes in every cell, cell-major, as
    Postprocessor::starPointsOn() places them for transport degree
    ``degree``: the degree-( k + 1 ) nodal basis's Chebyshev nodes
    cos( ( i + 1/2 ) pi/( k + 2 ) ), ascending, mapped by Interval::fromRef(),
    ( xi + 1 )( x_u - x_l )/2 + x_l, in the same operations."""
    count = degree + 2
    nodes = [0.0] * count
    for i in range(count):
        nodes[count - 1 - i] = math.cos((i + 0.5) * math.pi / count)
    faces = [float(f) for f in faces]
    return numpy.array([(xi + 1.0) * (upper - lower) / 2.0 + lower
                        for lower, upper in zip(faces[:-1], faces[1:]) for xi in nodes])


def _band_table(knots, entries):
    """A BandTable from basis entries, value and slope interleaved."""
    entries = numpy.asarray(entries, dtype=float)
    return BandTable(list(knots), entries[0::2], entries[1::2])


_ABSENT = object()


def _get(table, key, default=None):
    """table[ key ], or ``default`` where it is absent: a dict, or MaNTA's
    TomlValue, which has __getitem__ only. Indexed one table at a time, never
    on the whole config: a TomlValue missing a key at its top level searches
    its subtables for it."""
    if isinstance(table, dict):
        return table.get(key, default)
    try:
        return table[key]
    except (KeyError, IndexError, ValueError, TypeError, RuntimeError):
        return default


def _parts(given, what, required, optional):
    """``given``'s keys are ``required`` and any of ``optional``, or refused by
    name."""
    for key in required:
        if key not in given:
            raise ValueError(f"meq.manta: {what} states no {key!r}")
    for key in given:
        if key not in required and key not in optional:
            raise ValueError(f"meq.manta: {what} has no entry {key!r}: its entries are "
                             + ", ".join(tuple(required) + tuple(optional)))


#: [MEQEquilibrium] Extension's keys, MEQ's [source.extension]'s, and each
#: one's type.
EXTENSION_KEYS = {"Type": str, "ZeroOrder": int, "LabelOrder": int, "Blend": float, "Width": float,
                  "InnerWidthFraction": float, "QuadratureExtraOrder": int, "MinimumWidth": float,
                  "TemperatureFloor": float, "JumpThreshold": float}


def _extension_of(table):
    """[MEQEquilibrium] Extension as MEQ's [source.extension]: the keys it
    sets, each as its type. A dict's key outside EXTENSION_KEYS is refused
    by name, as MEQ's parser refuses it; a TomlValue is asked for each."""
    if isinstance(table, dict):
        unknown = sorted(set(table) - set(EXTENSION_KEYS))
        if unknown:
            raise ValueError(f"meq.manta: [MEQEquilibrium] Extension has no key {unknown[0]}: its keys are MEQ's "
                             f"[source.extension]'s, {', '.join(EXTENSION_KEYS)}")
    out = {}
    for key, kind in EXTENSION_KEYS.items():
        value = _get(table, key, _ABSENT)
        if value is not _ABSENT:
            out[key] = kind(value)
    return out


#: MaNTA's own keys, which the coupling reads from its [configuration] and
#: which [MEQEquilibrium] does not repeat.
_MANTAS_KEYS = ("Superconvergent", "TransportDegree")


class MirrorCoupling:
    """The model's work, without MaNTA.

    ``config``: the coupling's own table, MaNTA's ``[MEQEquilibrium]``:

    * ``Config`` -- MEQ's configuration for a box mirror with a rotating
      source, its species named: either a path to MEQ's TOML, read relative
      to ``BaseDirectory``, whose own relative paths are read relative to
      it; or the configuration itself as a table, ``[MEQEquilibrium.Config]``
      with MEQ's tables beneath it, so that one TOML drives MaNTA and MEQ
      and nothing passes between them on disk; its relative paths are then
      read relative to ``BaseDirectory``;
    * ``Ions`` -- the ion species' names, as MEQ's configuration names them;
      ``Electron`` the electrons';
    * ``Contents`` -- {ion: column}, ``IonEnergy`` and ``ElectronEnergy``,
      ``AngularMomentum``: the columns of MaNTA's ``states["Variable"]`` that
      hold each ion's content, the ions' and the electrons' energy contents
      ``W`` and ``L``, all per unit x;
    * ``Charges`` -- {ion: Z};
    * ``ContentScale``, ``EnergyScale`` (J), ``MomentumScale``: MaNTA's units
      into MEQ's SI, 1 by default;
    * ``PolynomialDegree`` (MEQ's,
      3), ``MirrorNodeCount`` (the nodes per line, odd; MEQ's TOML's if it
      sets one, else required here);
    * ``ContentMomentSelection`` -- whether the session chooses the content
      moments' order per knot interval after its first Solve and after an
      adapt (Session.select_content_moment_orders()); true by default, and
      false keeps ``ContentMomentOrder`` everywhere;
    * ``ContentChordTheta``, ``ContentChordUses`` -- hold the content step
      across MEQ's Newton steps and from one Solve to the next
      (Session.set_content_chord(), CONTENT-CHORD-PLAN.md): taken while the
      last step contracted the residual by the theta given or better, for at
      most ``ContentChordUses`` steps. On by default, at theta
      CONTENT_CHORD_THETA_DEFAULT (0.1) and CONTENT_CHORD_USES_DEFAULT (4)
      uses; ``ContentChordTheta = 0`` turns it off. The residual and the
      stopping test stay exact, so the answer is the test's either way;
    * ``ContinuationMinimumStep`` -- the first Solve's continuation's
      smallest step (continue_to()), 2^-6 by default;
    * ``ContentMomentOrder`` -- MEQ's [discretisation] key of that name for
      the session, the content moments' rule order: MEQ's TOML's, else 6
      (CONTENT_MOMENT_ORDER_DEFAULT), whatever the target. After the first
      Solve, and after an adapt, the session lowers it to 3 on each knot
      interval where that keeps the delivered profiles within a tenth of
      the target, and nowhere where no choice does
      (Session.select_content_moment_orders());
    * ``MirrorBandPsiNodes``, ``MirrorBandSigmaNodes`` -- MEQ's [output]
      keys of those names for the session, the band's counts: MEQ's TOML's,
      else 25 each (BAND_NODES_LOOSE) where MEQ's [accuracy] Target is 1e-3
      or looser, else derived by the band's delivered stop;
    * ``MirrorBandPsiBasis`` -- MEQ's [output] key of that name, its TOML's by
      default. ``"elements"`` puts the band's element edges in psi at MaNTA's
      faces, where the profiles it hands over break, unless MEQ's TOML gives
      ``MirrorBandPsiEdges``; ``MirrorBandPsiNodes`` is then each element's,
      7, or 5 from 16 cells (BAND_NODES_ELEMENT), where it would be 25;
    * ``TraceSolverReproducible`` -- MEQ's [solver] key of that name for the
      session: PARDISO's reproducible mode at a fixed N, the same bits at
      every thread count and from run to run, PARDISO at N threads;
      MEQ's TOML's, else off, by default;
    * ``Extension`` -- a table of MEQ's ``[source.extension]`` keys (``Type =
      "smooth"`` turns it on), set as that table of MEQ's TOML for the
      session: each ion's N_s and omega continued past the labels where F
      would jump there, the contents still held on the band and the
      particles past the labels recorded as a modelling artefact
      (Snapshot.content_beyond_labels). MEQ's TOML's, else off, by default.
      Where it acts MEQ takes the fixed source rule in place of the box's
      exact cut rule, and refuses a ``CutRule = true`` its TOML writes.
    * ``ReportTimings`` -- print one line per call MaNTA makes (Solve,
      applyResponse, Adapt, WriteRestart) to stderr with its wall time and
      MEQ's legs (``timings``, timing_line()); off by default. The record is
      kept either way.
    * ``TimingsFile`` -- append each call's record to this file as one JSON
      line, as it is kept (``timings``; MEQ's legs as [wall, cpu]); none by
      default. A path the run writes, so relative to the working directory.
    * ``RestartFile`` -- the .nc the model wrote beside MaNTA's restart file
      (WriteRestart(), ``<base>.restart.meq.nc``), read relative to
      ``BaseDirectory``. The mirror-physics driver sets it on a restart, not
      MaNTA: on a restart the
      first Solve opens the session from it at MaNTA's state, on the mesh it
      was solved on -- the adapted one, after an adapt -- which at the
      file's own inputs is the exact restart in no Newton step, and with no
      continuation (ADAPTIVE-SESSION-PLAN.md section 2.4). Absent, the first
      Solve continues from the tables.

    * ``GivenPlasma`` -- a plasma is given to the coupling (give()), and from
      then on not found from MaNTA's contents; false by default. MaNTA's
      state is then the first solve's start and delivered_misses()'s. MEQ's
      tau is fixed for it, so a hot fast plasma's configuration sets a Tau
      its elements take, or the answer is refused by the fold criterion. No
      response (run MaNTA
      without one, FieldCoupling = "consistent"), and refused beside MEQ's
      ``[adaptivity]``.
    * ``PotentialHeights`` -- the uniform heights a given potential is carried
      to, POTENTIAL_HEIGHTS_DEFAULT.

    Under MEQ's ``[adaptivity]`` the session adapts its mesh only when asked,
    at a safe point (adapt(), MaNTA's ``Adapt``), and once before the first
    Solve returns (continue_to()); ``adapts`` records each, and reset()
    returns to the opening mesh. ``Adapt`` hands back the very answer it was
    given where nothing moved; MaNTA's C++ Adapt returns a unique_ptr, null
    for unchanged, and MaNTA's trampoline maps the one to the other.

    MaNTA's scheme and degree are MaNTA's own keys, read from its
    [configuration] (coupling_from()) and handed here: ``superconvergent``
    (under it MaNTA's physics and tier 1's response read the geometry at
    each cell's k + 2 star nodes beside the k + 1 basis nodes every Solve is
    handed, so the star nodes are frozen among the lines at the first solve,
    star_points()), and ``transport_degree``, checked against the first
    Solve's points, which fix k (None on a restart, whose order is the
    file's). A [MEQEquilibrium] that repeats them is refused.
    ``output_points``, MaNTA's [configuration] OutputPoints: the count of
    its output points x_i = lo + i ( hi - lo )/( n - 1 ) on the faces' span,
    frozen at the first solve as values-only lines (output_points_for()).

    ``faces``: MaNTA's faces in x, from 0 to 1.
    """

    def __init__(self, config, faces, mesh_ready=False, superconvergent=False, transport_degree=None,
                 output_points=OUTPUT_POINTS_DEFAULT):
        self.mesh_ready = mesh_ready
        for key in _MANTAS_KEYS:
            if _get(config, key, _ABSENT) is not _ABSENT:
                raise ValueError(f"meq.manta: [MEQEquilibrium] {key} is MaNTA's own key, read from its "
                                 "[configuration]: delete it from [MEQEquilibrium]")
        get = lambda key, default=None: _get(config, key, default)  # noqa: E731
        given = get("Config")
        base = get("BaseDirectory", ".")
        if isinstance(given, dict):
            # MEQ's configuration inline, as MaNTA hands a table: a copy, so
            # that what follows edits this coupling's and not the caller's.
            self.config = {"Config": "[MEQEquilibrium] Config"}
            self.meq_config = copy.deepcopy(given)
            self.base_dir = os.path.abspath(base)
        elif isinstance(given, (str, os.PathLike)):
            self.config = {"Config": str(given)}
            path = os.path.join(base, self.config["Config"])
            with open(path, "rb") as f:
                self.meq_config = tomllib.load(f)
            self.base_dir = os.path.dirname(os.path.abspath(path))
        else:
            raise ValueError("meq.manta: [MEQEquilibrium] Config is MEQ's configuration, a path to its TOML "
                             f"or the table itself, not {type(given).__name__}")
        output = self.meq_config.setdefault("output", {})
        if get("MirrorBandEdge", output.get("MirrorBandEdge")) is not None:
            raise ValueError("meq.manta: MirrorBandEdge is not a key: the band is the whole plasma, x = psi_n "
                             "from 0 at the electrode's label to 1 at the limiter's (MIRROR-BAND-PLAN.md MB-0). "
                             "Delete it, and run MaNTA's grid across the whole band")
        nodes = get("MirrorNodeCount", output.get("MirrorNodeCount"))
        if nodes is None:
            raise ValueError("meq.manta: the nodes per line are fixed for the run, so MirrorNodeCount is stated, "
                             "in [MEQEquilibrium] or in MEQ's [output]")
        self.nodes = int(nodes)
        output["MirrorNodeCount"] = self.nodes
        discretisation = self.meq_config.setdefault("discretisation", {})
        discretisation["PolynomialDegree"] = int(get("PolynomialDegree", DEGREE_DEFAULT))
        # The content moments' base order: MaNTA's coupling runs order 6 at
        # every target unless [MEQEquilibrium] or MEQ's TOML says otherwise
        # (MEASUREMENTS.md M-664).
        discretisation["ContentMomentOrder"] = int(get("ContentMomentOrder", discretisation.get(
            "ContentMomentOrder", CONTENT_MOMENT_ORDER_DEFAULT)))
        # The band's basis in psi, and its counts: 25 x 25, or
        # BAND_NODES_ELEMENT by 25 an element, at 1e-3 or looser, derived
        # at a tighter one, unless [MEQEquilibrium] or MEQ's TOML says
        # otherwise (MEASUREMENTS.md M-666).
        target = float(self.meq_config.get("accuracy", {}).get("Target", DEFAULT_ACCURACY_TARGET))
        basis = get("MirrorBandPsiBasis")
        if basis is not None:
            output["MirrorBandPsiBasis"] = str(basis)
            if basis != "elements":
                output.pop("MirrorBandPsiEdges", None)
        if output.get("MirrorBandPsiBasis") == "elements" and not output.get("MirrorBandPsiEdges"):
            inner = [float(p) for p in self.psi_n(faces)[1:-1]]
            if inner:
                output["MirrorBandPsiEdges"] = inner
        loose = {"MirrorBandPsiNodes": BAND_NODES_LOOSE, "MirrorBandSigmaNodes": BAND_NODES_LOOSE}
        if output.get("MirrorBandPsiEdges"):
            fine = len(output["MirrorBandPsiEdges"]) + 1 >= BAND_NODES_ELEMENT_FINE_CELLS
            loose["MirrorBandPsiNodes"] = BAND_NODES_ELEMENT_FINE if fine else BAND_NODES_ELEMENT
        for key in ("MirrorBandPsiNodes", "MirrorBandSigmaNodes"):
            count = get(key, output.get(key))
            if count is None and target >= BAND_NODES_LOOSE_TARGET:
                count = loose[key]
            if count is not None:
                output[key] = int(count)
        reproducible = get("TraceSolverReproducible")
        if reproducible is not None:
            self.meq_config.setdefault("solver", {})["TraceSolverReproducible"] = int(reproducible)
        extension = get("Extension")
        if extension is not None:
            self.meq_config.setdefault("source", {})["extension"] = _extension_of(extension)
        self.ions = [str(name) for name in get("Ions")]
        self.electron = str(get("Electron"))
        charges, contents = get("Charges"), get("Contents")
        self.charges = {name: float(_get(charges, name)) for name in self.ions}
        self.columns = {name: int(_get(contents, name)) for name in self.ions}
        self.ion_energy = int(get("IonEnergy"))
        self.electron_energy = int(get("ElectronEnergy"))
        self.momentum = int(get("AngularMomentum"))
        self.content_scale = float(get("ContentScale", 1.0))
        self.energy_scale = float(get("EnergyScale", 1.0))
        self.momentum_scale = float(get("MomentumScale", 1.0))
        restart = get("RestartFile")
        self.restart_file = None if restart is None else os.path.join(base, str(restart))
        self.adaptive = bool(self.meq_config.get("adaptivity", {}).get("Enabled", False))
        self.takes_plasma = bool(get("GivenPlasma", False))
        self.heights = int(get("PotentialHeights", POTENTIAL_HEIGHTS_DEFAULT))
        if self.takes_plasma and self.adaptive:
            raise ValueError("meq.manta: MEQ's [adaptivity] has no estimate of a given plasma's answer: take it out "
                             "of its configuration, or GivenPlasma out of [MEQEquilibrium]")
        self.plasma = None
        self.plasma_answer = None
        self.continued = 0.0
        self.adapts = []
        self.report_timings = bool(get("ReportTimings", False))
        timings_file = get("TimingsFile")
        self.timings_file = None if timings_file is None else str(timings_file)
        self.timings = []
        self.stage_timings = []
        self.minimum_step = float(get("ContinuationMinimumStep", CONTINUATION_MINIMUM_STEP_DEFAULT))
        theta = float(get("ContentChordTheta", CONTENT_CHORD_THETA_DEFAULT))
        self.content_chord = (theta, int(get("ContentChordUses", CONTENT_CHORD_USES_DEFAULT)) if theta > 0.0 else 0)
        selection = get("ContentMomentSelection", True)
        if not isinstance(selection, bool):
            raise ValueError("meq.manta: ContentMomentSelection is true or false")
        self.content_moment_selection = selection
        if not 0.0 < self.minimum_step <= 1.0:
            raise ValueError(f"meq.manta: [MEQEquilibrium] ContinuationMinimumStep = {self.minimum_step}, and the "
                             "continuation's smallest step is in ( 0, 1 ]")
        self.stages = []
        self.faces = numpy.asarray(faces, dtype=float)
        if self.faces.ndim != 1 or self.faces.size < 2 or numpy.any(numpy.diff(self.faces) <= 0.0):
            raise ValueError("meq.manta: the faces are increasing, at least two")
        if abs(self.faces[0]) > 1e-12 or abs(self.faces[-1] - 1.0) > 1e-12:
            raise ValueError("meq.manta: the faces run from x = 0 to x = 1")
        self.knots = self.psi_n(self.faces)
        self.knots[0], self.knots[-1] = 0.0, 1.0
        self.superconvergent = bool(superconvergent)
        self.stated_degree = transport_degree
        self.output_count = int(output_points)
        if self.output_count < 2:
            raise ValueError(f"meq.manta: MaNTA's [configuration] OutputPoints = {output_points}, and its output "
                             "grid lo + i ( hi - lo )/( n - 1 ) needs at least two")
        self.star = numpy.empty(0)
        self.session = None
        self.lines_x = None
        self.output_x = None

    # ---- the label ------------------------------------------------------
    def psi_n(self, x):
        """DM1: psi_n = x, the band being the whole plasma."""
        return numpy.array(x, dtype=float)

    # ---- Pi: MaNTA's state to MEQ's inputs --------------------------------
    def cell_quadrature(self, values, points):
        """MaNTA's state f, given at ``points`` (its k + 1 basis nodes in
        every cell, cell-major), as the polynomial of degree k they fix in
        each cell, at each cell's Gauss-Legendre points (cell_rule()):
        the points, their weights in x and f there. Exact, for the state is
        that polynomial. ``points`` off their cell are refused by name."""
        points = numpy.asarray(points, dtype=float)
        degree = self.transport_degree(points)
        cells = self.faces.size - 1
        nodes = points.reshape(cells, degree + 1)
        f = numpy.asarray(values, dtype=float).reshape(cells, degree + 1)
        x, w, at = [], [], []
        for c in range(cells):
            lower, upper = self.faces[c], self.faces[c + 1]
            h = upper - lower
            t = (nodes[c] - lower) / h
            if numpy.any(t < 0.0) or numpy.any(t > 1.0) or numpy.any(numpy.diff(t) <= 0.0):
                raise ValueError(f"meq.manta: the points handed in cell {c}, x in [{lower}, {upper}], are "
                                 f"{list(nodes[c])}: not {degree + 1} increasing basis nodes inside it")
            g, gw, lagrange = cell_rule(degree, t)
            x.append(lower + h * g)
            w.append(h * gw)
            at.append(lagrange @ f[c])
        return numpy.concatenate(x), numpy.concatenate(w), numpy.concatenate(at)

    def moments(self, values, points, weights):
        """b_j = int l_j f dx: the Galerkin moments of MaNTA's state f per
        unit x, given at its basis nodes ``points``, against the face-knot
        basis, which are its moments per unit psi_n (section 8.5.9); exact,
        on the cells' polynomials (cell_quadrature()). MaNTA's ``weights``
        are not used: its rule on its nodes is exact only to degree k, and
        l_j f is of degree p + k."""
        x, w, f = self.cell_quadrature(values, points)
        return hermite_basis(self.knots, self.psi_n(x)).T @ (w * f)

    def projection(self, values, points, weights):
        """The L2 projection onto the face-knot Hermite space of f's cellwise
        degree-k interpolant at its basis nodes ``points``, with the exact
        mass matrix: values and psi_n-slopes at the faces. Well posed at
        every k, k = 1 included. ``weights`` are not used (moments())."""
        x, w, f = self.cell_quadrature(values, points)
        basis = hermite_basis(self.knots, self.psi_n(x))
        mass = basis.T @ (w[:, None] * basis)
        return numpy.linalg.solve(mass, basis.T @ (w * f))

    def contents_at(self, variables):
        """Each ion's content at the nodes, MEQ's units; refused where not
        positive."""
        out = {}
        for name in self.ions:
            n = self.content_scale * numpy.asarray(variables[:, self.columns[name]], dtype=float)
            if numpy.any(~(n > 0.0)):
                bad = int(numpy.argmax(~(n > 0.0)))
                raise ValueError(f"meq.manta: the content of {name!r} is {n[bad]} at node {bad}: a temperature "
                                 "W/N needs a positive content, and no density reaches a content that is not")
            out[name] = n
        return out

    def inputs(self, states, points, weights):
        """resolve()'s species and angular momentum from MaNTA's state."""
        variables = numpy.asarray(states["Variable"], dtype=float)
        contents = self.contents_at(variables)
        ions = sum(contents[name] for name in self.ions)
        electrons = sum(self.charges[name] * contents[name] for name in self.ions)
        ti = (2.0 / 3.0) * self.energy_scale * variables[:, self.ion_energy] / ions
        te = (2.0 / 3.0) * self.energy_scale * variables[:, self.electron_energy] / electrons
        ti_band = _band_table(self.knots, self.projection(ti, points, weights))
        te_band = _band_table(self.knots, self.projection(te, points, weights))
        species = {name: {"maxwellians": [{"content": _band_table(self.knots,
                                                                 self.moments(contents[name], points, weights)),
                                           "temperature": ti_band}]} for name in self.ions}
        species[self.electron] = {"maxwellians": [{"temperature": te_band}]}
        momentum = self.momentum_scale * variables[:, self.momentum]
        return species, _band_table(self.knots, self.moments(momentum, points, weights))

    def inputs_from_faces(self, contents, momentum, ion_temperature, electron_temperature):
        """The fallback: contents and L per unit x as BandTables of values
        and psi_n-slopes at the faces (MEQ's units), their moments by
        meq.content_moments; the temperatures as given."""
        species = {name: {"maxwellians": [{"content": content_moments(contents[name]),
                                           "temperature": ion_temperature}]} for name in self.ions}
        species[self.electron] = {"maxwellians": [{"temperature": electron_temperature}]}
        return species, content_moments(momentum)

    def direction(self, states, dp, points, weights):
        """Pi' dp: MaNTA's direction ``dp`` (a GlobalState shaped as
        ``states``) as apply_response()'s -- the contents' and L's moments
        linear in it, the temperatures' L2 projections of
        dT = ( 2/3 )( dW/N - W dN/N^2 )."""
        variables = numpy.asarray(states["Variable"], dtype=float)
        dvariables = numpy.asarray(dp["Variable"], dtype=float)
        contents = self.contents_at(variables)
        dcontents = {name: self.content_scale * dvariables[:, self.columns[name]] for name in self.ions}
        ions = sum(contents[n] for n in self.ions)
        dions = sum(dcontents[n] for n in self.ions)
        electrons = sum(self.charges[n] * contents[n] for n in self.ions)
        delectrons = sum(self.charges[n] * dcontents[n] for n in self.ions)
        wi = self.energy_scale * variables[:, self.ion_energy]
        we = self.energy_scale * variables[:, self.electron_energy]
        dwi = self.energy_scale * dvariables[:, self.ion_energy]
        dwe = self.energy_scale * dvariables[:, self.electron_energy]
        dti = (2.0 / 3.0) * (dwi / ions - wi * dions / ions**2)
        dte = (2.0 / 3.0) * (dwe / electrons - we * delectrons / electrons**2)
        return {
            "contents": {n: _band_table(self.knots, self.moments(dcontents[n], points, weights)) for n in self.ions},
            "angular_momentum": _band_table(self.knots, self.moments(
                self.momentum_scale * dvariables[:, self.momentum], points, weights)),
            "ion_temperature": _band_table(self.knots, self.projection(dti, points, weights)),
            "electron_temperature": _band_table(self.knots, self.projection(dte, points, weights)),
        }

    # ---- the solve ------------------------------------------------------
    def transport_degree(self, points):
        """MaNTA's degree k, fixed by the first Solve's points: its k + 1
        basis nodes in every cell. A [configuration] PolynomialDegree that
        disagrees is refused here, naming both."""
        cells = self.faces.size - 1
        count = numpy.asarray(points).size
        if count % cells != 0 or count // cells < 2:
            raise ValueError(f"meq.manta: the first Solve is handed {count} points over {cells} cells, not the "
                             "k + 1 basis nodes of each cell MaNTA hands it")
        degree = count // cells - 1
        if self.stated_degree is not None and self.stated_degree != degree:
            raise ValueError(f"meq.manta: MaNTA's [configuration] PolynomialDegree = {self.stated_degree}, but its "
                             f"first Solve hands {degree + 1} basis nodes a cell, degree {degree}")
        return degree

    def reset(self):
        """Forget the run: the session, its frozen lines, the star nodes
        placed at them and the adapts recorded. MaNTA's resetForRun(), so
        that a solver reused for a second run starts from the cold state a
        fresh one does, on the opening mesh, and repeats its first run to the
        bit, adapts included. A plasma given stays given: it is an input."""
        self.session = None
        self.lines_x = None
        self.output_x = None
        self.star = numpy.empty(0)
        self.adapts = []
        self.timings = []
        self.plasma_answer = None

    def lines_for(self, points):
        """The lines frozen at the first solve: the faces, the basis nodes it
        is handed, and under the superconvergent scheme each cell's star
        nodes at the degree those points fix."""
        if self.superconvergent:
            self.star = star_points(self.faces, self.transport_degree(points))
        elif self.stated_degree is not None:
            self.transport_degree(points)
        return numpy.unique(numpy.concatenate([self.faces, numpy.asarray(points, dtype=float), self.star]))

    def output_points_for(self, lines):
        """MaNTA's output points that are none of ``lines``: its NetCDF
        output's and its restart file's grid, x_i = lo + i ( hi - lo )/( n - 1 )
        on the faces' span, in the operations of SystemSolver's
        initialiseNetCDF() and WriteRestartFile(). Lines for their values
        only."""
        lo, hi, n = float(self.faces[0]), float(self.faces[-1]), self.output_count
        grid = numpy.array([lo + i * (hi - lo) / (n - 1) for i in range(n)])
        near = numpy.abs(grid[:, None] - numpy.asarray(lines)[None, :]).min(axis=1)
        return grid[near > LINE_TOLERANCE]

    def open(self, points, restart_from="", species=None, momentum=None):
        """The session, at the first solve: its lines (lines_for()) and the
        output points that are none of them (output_points_for()) frozen for
        the run, the latter for their values only; from ``restart_from``, a
        .nc write_restart() wrote, at the inputs ``species`` and ``momentum``
        (Session's restart_from, species and angular_momentum)."""
        lines = self.lines_for(points)
        self.lines_x = lines
        self.output_x = self.output_points_for(lines)
        psi = self.psi_n(lines)
        # The temperatures MaNTA hands at each solve replace the file's
        # tables slot by slot, so the file's are handed over as tables in J
        # at the start, each TemperatureScale taken into its table: a scale
        # beside a table handed in is refused. The scales come off a copy, so
        # a session opened again after reset() reads the same file.
        config = copy.deepcopy(self.meq_config)
        profiles = {}
        for sp in config.get("source", {}).get("species", []):
            scale = sp.pop("TemperatureScale", None)
            if scale is None or "TemperatureFile" not in sp:
                continue
            path = os.path.join(self.base_dir, sp["TemperatureFile"])
            rows = numpy.array([[float(t) for t in line.split()[:3]] for line in open(path)
                                if line.strip() and not line.startswith("#")])
            profiles[f"species.{sp['Name']}.Temperature"] = Table(rows[:, 0], scale * rows[:, 1],
                                                                  scale * rows[:, 2], abscissa="Psi")
        self.session = Session.from_dict(config, base_dir=self.base_dir, name=self.config["Config"],
                                         mesh_ready=self.mesh_ready, profiles=profiles, mirror_lines=list(psi),
                                         output_lines=list(self.psi_n(self.output_x)),
                                         restart_from=restart_from, species=species, angular_momentum=momentum)
        self.session.set_content_chord(*self.content_chord)

    def solve(self, states, points, weights, warm=None):
        """MEQ's equilibrium at MaNTA's state: an Answer, warm from ``warm``;
        the first, by continuation from the session's opening state
        (continue_to()), or on a restart opened from ``RestartFile`` at
        MaNTA's state."""
        if self.plasma is not None:
            return self._solve_plasma(states, points, weights, warm)
        return self._solve_contents(states, points, weights, warm)

    def _solve_contents(self, states, points, weights, warm):
        """solve() of the plasma that holds MaNTA's contents."""
        record = {"call": "solve", "kind": "resolve"}
        started = time.perf_counter()
        species, momentum = self.inputs(states, points, weights)
        record["inputs"] = time.perf_counter() - started
        mark = time.perf_counter()
        try:
            if self.session is None and self.restart_file is not None:
                record["kind"] = "restart"
                self.open(points, self.restart_file, species, momentum)
            elif self.session is None:
                record["kind"] = "first"
                self.open(points)
                record["open"] = time.perf_counter() - mark
                self.continue_to(states, points, weights)
                record["stages"] = self.stage_timings
            else:
                self.session.resolve(species=species, angular_momentum=momentum,
                                     warm=None if warm is None else warm.snapshot)
        except Exception:
            # A failed solve costs MaNTA a cut step: kept, with no MEQ legs,
            # since the session holds the state it held before.
            record["kind"] += " failed"
            record["resolve"] = time.perf_counter() - mark
            record["total"] = time.perf_counter() - started
            record["stages"] = getattr(self, "stage_timings", None) if record["kind"].startswith("first") else None
            self._report(record)
            raise
        record["resolve"] = time.perf_counter() - mark
        mark = time.perf_counter()
        snapshot = self.session.snapshot()
        record["snapshot"] = time.perf_counter() - mark
        mark = time.perf_counter()
        answer = Answer(self, snapshot, species, momentum)
        record["answer"] = time.perf_counter() - mark
        record["total"] = time.perf_counter() - started
        self._record(record)
        self._select_moment_orders()
        return answer

    # ---- a plasma given ---------------------------------------------------
    def give(self, plasma):
        """The plasma every Solve from here is the equilibrium of, until
        another is given: a kinetic code's, on the surfaces at MaNTA's basis
        nodes, in SI. A dict of

        * ``potential`` -- {"Z", "dZ_dx", "value", "slope"}, each (surfaces,
          line nodes): phi in V along the lines it was computed on, zero at the
          midplane, with its x-derivative at the lines' own fixed node, and
          the nodes' Z with theirs, the ``Z_j`` and ``dZ_j_dx`` slots they
          were served as. A line may end short of the box, where phi goes on
          by its value and slope: ``continued`` is how far, m;
        * ``rotation``, ``midplane_radius`` -- omega, and R_0, where the energy
          is measured from: ``meq.BandTable`` s on the basis nodes, values and
          x-derivatives;
        * ``species`` -- every species' distribution by name, as
          Session.resolve() takes a held plasma's: ``maxwellians``, a
          ``numerical`` f_s with its slopes at fixed ( E, mu ), or both;
        * ``field_nodes``, ``potential_nodes``, ``margin`` -- the pressure
          table's, optional.

        Nothing is solved here. An entry unknown, missing or off MaNTA's nodes
        is refused by name, and what was given before stands."""
        if not self.takes_plasma:
            raise ValueError("meq.manta: this coupling finds its plasma from MaNTA's contents; [MEQEquilibrium] "
                             "GivenPlasma = true makes one that is given it")
        optional = ("field_nodes", "potential_nodes", "margin")
        _parts(plasma, "a given plasma", ("potential", "rotation", "midplane_radius", "species"), optional)
        potential = plasma["potential"]
        _parts(potential, "a given plasma's potential", ("Z", "dZ_dx", "value", "slope"), ())
        cells = self.faces.size - 1
        nodes = numpy.asarray(plasma["rotation"].x, dtype=float)
        if nodes.size % cells != 0 or nodes.size // cells < 2:
            raise ValueError(f"meq.manta: a given plasma's rotation is on {nodes.size} points over {cells} cells, not "
                             "the k + 1 basis nodes of each")
        degree = nodes.size // cells - 1
        basis = numpy.asarray(transport_nodes(list(self.knots), degree))
        for name in ("rotation", "midplane_radius"):
            at = numpy.asarray(plasma[name].x, dtype=float)
            if at.shape != basis.shape or numpy.max(numpy.abs(at - basis)) > LINE_TOLERANCE:
                raise ValueError(f"meq.manta: a given plasma's {name} is not on MaNTA's basis nodes")
        edge = float(self.meq_config["source"]["AxialEdge"])
        z = numpy.asarray(potential["Z"], dtype=float)
        if z.ndim != 2 or z.shape[0] != basis.size:
            raise ValueError(f"meq.manta: a given plasma's potential is shaped {z.shape}, and MaNTA has "
                             f"{basis.size} surfaces")
        value, slope = potential_on_heights(z, numpy.asarray(potential["dZ_dx"], dtype=float),
                                            numpy.asarray(potential["value"], dtype=float),
                                            numpy.asarray(potential["slope"], dtype=float), -edge, edge, self.heights)
        held = {"faces": list(self.knots), "degree": degree, "heights": (-edge, edge),
                "potential": BandTable(list(basis), value, slope)}
        for name in ("rotation", "midplane_radius"):
            held[name] = BandTable(list(basis), plasma[name].value, plasma[name].derivative)
        held.update({name: plasma[name] for name in optional if name in plasma})
        self.continued = float(max(0.0, edge - numpy.min(z[:, -1]), edge + numpy.max(z[:, 0])))
        self.plasma = (plasma["species"], held)
        self.plasma_answer = None

    def _solve_plasma(self, states, points, weights, warm):
        """solve() of the plasma given: MaNTA's state is no part of it, so the
        answer already found is handed back until another plasma is given. A
        run's first is warm from the content-driven answer at ``states``: a
        plasma given can have more than one equilibrium, and the one it was
        computed in is that answer's neighbour and not the configuration's
        tables' (MEASUREMENTS.md M-798)."""
        started = time.perf_counter()
        species, held = self.plasma
        if self.plasma_answer is not None:
            self._report({"call": "solve", "kind": "unchanged", "total": time.perf_counter() - started})
            return self.plasma_answer
        if self.transport_degree(points) != held["degree"]:
            raise ValueError(f"meq.manta: the plasma given is on nodes of degree {held['degree']}, and MaNTA's are of "
                             f"degree {self.transport_degree(points)}")
        if self.session is None:
            self._solve_contents(states, points, weights, None)
            started = time.perf_counter()
        record = {"call": "solve", "kind": "given"}
        mark = time.perf_counter()
        try:
            self.session.resolve(species=species, held=held, warm=None if warm is None else warm.snapshot)
        except Exception:
            record["kind"] += " failed"
            record["resolve"] = time.perf_counter() - mark
            record["total"] = time.perf_counter() - started
            self._report(record)
            raise
        record["resolve"] = time.perf_counter() - mark
        mark = time.perf_counter()
        snapshot = self.session.snapshot()
        record["snapshot"] = time.perf_counter() - mark
        self.plasma_answer = Answer(self, snapshot, species, None, held)
        record["total"] = time.perf_counter() - started
        self._record(record)
        return self.plasma_answer

    def delivered_misses(self, answer, states, points):
        """How far what a given plasma's ``answer`` delivers at MaNTA's
        ``points`` is from its ``states``: by ion, the electrons (against the
        ions' charge) and "angular_momentum", each the largest miss over the
        largest asked for. What the outer loop closes. A content-driven
        answer's rows hold them in the mean, and its momentum is left out."""
        variables = numpy.asarray(states["Variable"], dtype=float)
        asked = self.contents_at(variables)
        asked[self.electron] = sum(self.charges[name] * asked[name] for name in self.ions)
        asked["angular_momentum"] = self.momentum_scale * variables[:, self.momentum]
        lines = answer.snapshot.content_lines
        contents = lines["content"] if "content" in lines else _contents_on(
            answer.snapshot.lines(), lines, answer.snapshot.psi_boundary - answer.snapshot.psi_inner)
        index = self.line_index(points)
        out = {}
        for name, wanted in asked.items():
            if name == "angular_momentum" and name not in lines:
                continue
            found = lines[name] if name == "angular_momentum" else contents[name]
            out[name] = float(numpy.max(numpy.abs(numpy.asarray(found)[index] - wanted)) / numpy.max(numpy.abs(wanted)))
        return out

    def _select_moment_orders(self):
        """The content moments' order per knot interval, chosen at the answer
        just held where the session holds no selection on its mesh (after the
        first Solve, and after an adapt): MEQ's
        Session.select_content_moment_orders(), which every later solve
        reads. Recorded as its own call."""
        if not self.content_moment_selection or self.session is None \
                or self.session.timings().get("content_moment_selection") is not None:
            return
        started = time.perf_counter()
        made = self.session.select_content_moment_orders()
        record = {"call": "select", "kind": "moment orders" if made else "none",
                  "total": time.perf_counter() - started}
        self._report(record)

    # ---- the timing instruments ------------------------------------------
    def _record(self, record):
        """Keep one call's timing record in ``timings``, with MEQ's legs for
        the state the session holds after it (Session.timings()), and print
        it under ``ReportTimings``."""
        if self.session is not None:
            try:
                record["meq"] = self.session.timings()
            except Exception:  # no solved state: a refused first solve
                record["meq"] = None
        self._report(record)

    def _report(self, record):
        """Keep the record, print it under ``ReportTimings`` and append it to
        ``TimingsFile``."""
        self.timings.append(record)
        if self.report_timings:
            print(timing_line(record), file=sys.stderr, flush=True)
        if self.timings_file is not None:
            with open(self.timings_file, "a") as out:
                out.write(json.dumps(record, default=float) + "\n")

    def timing_summary(self):
        """The record added up by call and kind: {(call, kind): {"count",
        "total", and each Python leg's and MEQ leg's wall seconds summed}}.
        MEQ's legs are the held state's after each call, so a response or a
        write_restart, which solve nothing, repeat the last solve's: only
        the solves' MEQ legs are summed."""
        out = {}
        for record in self.timings:
            key = (record["call"], record.get("kind", ""))
            entry = out.setdefault(key, {"count": 0})
            entry["count"] += 1
            for name, value in record.items():
                if isinstance(value, float):
                    entry[name] = entry.get(name, 0.0) + value
            if record["call"] == "solve" and record.get("meq"):
                for name, value in record["meq"].items():
                    if isinstance(value, tuple):
                        entry["meq." + name] = entry.get("meq." + name, 0.0) + value[0]
                    else:
                        entry["meq." + name] = entry.get("meq." + name, 0) + value
        return out

    def opening_variables(self, snapshot, points, states):
        """The state ``snapshot`` holds in MaNTA's variables at ``points``:
        each ion's content and L per unit x the state delivers on the
        points' lines, and the energies W = ( 3/2 ) T N from its
        temperatures there (one T_i, the ions' content-weighted mean, as
        inputs() reads it back). MaNTA's other columns as ``states`` has
        them."""
        index = self.line_index(points)
        delivered = snapshot.delivered_contents
        temperature = snapshot.delivered_temperatures
        out = numpy.array(states["Variable"], dtype=float)
        contents = {name: numpy.asarray(delivered[name])[index] for name in self.ions}
        for name in self.ions:
            out[:, self.columns[name]] = contents[name] / self.content_scale
        out[:, self.ion_energy] = 1.5 * sum(numpy.asarray(temperature[name])[index] * contents[name]
                                            for name in self.ions) / self.energy_scale
        out[:, self.electron_energy] = (1.5 * numpy.asarray(temperature[self.electron])[index]
                                        * sum(self.charges[name] * contents[name] for name in self.ions)
                                        / self.energy_scale)
        out[:, self.momentum] = numpy.asarray(snapshot.delivered_angular_momentum)[index] / self.momentum_scale
        return out

    def continue_to(self, states, points, weights):
        """THE FIRST SOLVE, BY CONTINUATION from the session's opening state
        (its configuration's tables) to MaNTA's state, linear in MaNTA's
        variables: stage lambda resolves at ( 1 - lambda ) v_0 + lambda v,
        v_0 the opening state's own (opening_variables(), read only once a
        stage short of MaNTA's state is needed), warm from the last stage
        reached. The whole way is tried first; a stage the
        bordered Newton refuses, or would reach only by crawling (a step
        damped below 1/64, Snapshot.longest_crawl), is replaced by one half as
        far from the last stage reached, so a refused target is never tried
        twice in a row, and the step doubles again after a stage that
        converges cleanly. A stage takes no crawl, so its resolve gives
        up at the first (Session.resolve's stall_limit) rather than crawling
        on to an answer it would be rejected for. Below ``ContinuationMinimumStep`` the solve
        is refused, naming where it stopped. The last stage is MaNTA's own
        inputs, bit for bit. Why: a full Newton step from the tables to a
        state far from them can overflow the Boltzmann exponents near a
        label, where the line search crawls (MEASUREMENTS.md M-604).
        ``stages`` records each stage reached, ( lambda, Newton steps ), and
        each refused, ( lambda, why ). Under MEQ's [adaptivity] the session
        then adapts at MaNTA's state (adapt()), before the first answer is
        returned, and ``stages`` ends ( "adapt", its outcome )."""
        held = self.session.snapshot()
        opening, start = held, None
        target = numpy.asarray(states["Variable"], dtype=float)
        self.stages = []
        self.stage_timings = []
        # The crawls a stage may take: none. Its resolve stops at one more.
        accepted = 0
        reached, step = 0.0, 1.0
        while reached < 1.0:
            to = 1.0 if step >= 1.0 - reached else reached + step
            if to < 1.0 and start is None:
                start = self.opening_variables(opening, points, states)
            moved = states if to == 1.0 else {"Variable": (1.0 - to) * start + to * target}
            species, momentum = self.inputs(moved, points, weights)
            why = None
            stage = {"lambda": to}
            mark = time.perf_counter()
            try:
                self.session.resolve(species=species, angular_momentum=momentum, warm=held,
                                     stall_limit=accepted + 1)
                stage["resolve"] = time.perf_counter() - mark
                mark = time.perf_counter()
                got = self.session.snapshot()
                stage["snapshot"] = time.perf_counter() - mark
                stage["meq"] = self.session.timings()
                if got.longest_crawl > accepted:
                    why = f"crawled ({got.longest_crawl} steps damped below 1/64)"
            except SolveError as failure:
                stage["resolve"] = time.perf_counter() - mark
                why = f"refused or stopped at a crawl ({str(failure).splitlines()[0]})"
            stage["outcome"] = "reached" if why is None else "refused"
            self.stage_timings.append(stage)
            if why is None:
                held, reached = got, to
                self.stages.append((to, got.newton_iterations))
                step = min(2.0 * step, 1.0)
                continue
            self.stages.append((to, why))
            # Half the stage just refused, which is the step only while the
            # step fits: after a doubling the stage to 1.0 is shorter than it.
            step = min(step, 1.0 - reached) / 2.0
            if step < self.minimum_step:
                raise SolveError(f"meq.manta: the first Solve's continuation from the session's opening state to "
                                 f"MaNTA's inputs stopped at lambda = {reached}: the stage to lambda = {to} {why}, and "
                                 f"a smaller step is below [MEQEquilibrium] ContinuationMinimumStep = "
                                 f"{self.minimum_step}")
        # AND THE MESH TO THE TARGET AT MaNTA'S STATE before the first answer
        # is returned: the opening mesh is the configuration's, sized for its
        # tables, and the first Solve is a safe point.
        if self.adaptive:
            self.stages.append(("adapt", self._adapt(None)["outcome"]))

    # ---- the mesh --------------------------------------------------------
    def _adapt(self, t):
        """Session.adapt() at the held state, recorded in ``adapts``."""
        report = self.session.adapt()
        self.adapts.append({"time": t, "outcome": report["outcome"], "generation": report["generation"],
                            "estimate_before": report["estimate_before"],
                            "estimate_after": report["estimate_after"], "reason": report["reason"]})
        return report

    def adapt(self, answer, t=None):
        """MaNTA's ``Adapt``, at a safe point (ADAPTIVE-SESSION-PLAN.md
        section 2.1): the session's estimate of ``answer``'s state against
        MEQ's target, and above it the same equilibrium on a new mesh. Holds
        ``answer`` first where the session has solved elsewhere since. The
        answer returned is ``answer`` itself where nothing moved -- at or
        below the target, or an adapt that failed, which leaves the session
        as it was -- and otherwise a new Answer at the same inputs, in the
        next mesh generation: every answer, Jacobian or response of an older
        generation is then stale, and a response at one is refused by name.
        ``adapts`` records each call, with ``t``."""
        if not self.adaptive:
            raise ValueError("meq.manta: the session adapts only under MEQ's [adaptivity]; its configuration "
                             "has none")
        session = self.session
        started = time.perf_counter()
        record = {"call": "adapt"}
        if session.snapshot().sequence != answer.snapshot.sequence:
            session.hold(answer.snapshot, species=answer.species, angular_momentum=answer.momentum)
            record["hold"] = time.perf_counter() - started
        mark = time.perf_counter()
        report = self._adapt(t)
        record["adapt"] = time.perf_counter() - mark
        record["kind"] = report["outcome"]
        if report["outcome"] != "adapted":
            record["total"] = time.perf_counter() - started
            self._record(record)
            return answer
        adapted = Answer(self, session.snapshot(), answer.species, answer.momentum)
        record["total"] = time.perf_counter() - started
        self._record(record)
        return adapted

    def write_restart(self, answer, path):
        """MEQ's .nc for ``answer``'s state, at ``path`` (``.nc`` added where
        it is missing): what MaNTA's WriteRestart writes beside each restart
        file, as ``<base>.restart.meq.nc``. ``answer`` need not be the last
        one solved -- at an output time it is MaNTA's outputEquilibriumCache's,
        and the last Solve may have been at a residual point -- so the session
        holds it first where it has solved elsewhere since (Session.hold():
        no Newton step), and is left holding it, as a response leaves it.
        An answer of an older mesh generation is refused by name
        (meq.ConfigError): its state is numbered by a mesh the session no
        longer holds. The file holds the state, its band and the adapted
        mesh it was solved on."""
        session = self.session
        held = session.snapshot()
        if answer.snapshot.generation != held.generation:
            raise ConfigError(f"meq.manta: write_restart() was handed an answer of mesh generation "
                                  f"{answer.snapshot.generation}, and the session is on generation "
                                  f"{held.generation}: its state is numbered by a mesh the session no longer "
                                  f"holds, so it cannot be written; write the answer the adapt returned")
        started = time.perf_counter()
        record = {"call": "write_restart"}
        if held.sequence != answer.snapshot.sequence:
            session.hold(answer.snapshot, species=answer.species, angular_momentum=answer.momentum,
                         held=answer.held)
            record["hold"] = time.perf_counter() - started
        stem = path[:-3] if path.endswith(".nc") else path
        mark = time.perf_counter()
        session.write_restart(stem)
        record["write"] = time.perf_counter() - mark
        record["total"] = time.perf_counter() - started
        self._record(record)
        return stem + ".nc"

    # ---- the geometry ----------------------------------------------------
    def slot_names(self):
        """Every slot, in the order geometry() and the response give them."""
        names = list(LINE_SLOTS) + list(ROUTE_A_LINE_SLOTS)
        names += [f"n_hat_{s}" for s in self.species_names()] + [f"dn_hat_dx_{s}" for s in self.species_names()]
        for slot in NODE_SLOTS + ROUTE_A_NODE_SLOTS:
            names += [f"{slot}_{j}" for j in range(self.nodes)]
        for s in self.species_names():
            names += [f"n_j_{s}_{j}" for j in range(self.nodes)]
        for s in self.species_names():
            names += [f"dn_j_dx_{s}_{j}" for j in range(self.nodes)]
        if self.takes_plasma:
            names += [f"content_{s}" for s in self.species_names()] + [GIVEN_LINE_SLOT]
        return names

    def species_names(self):
        return [self.electron] + self.ions

    def column_index(self, points):
        """Each point's column in Answer.columns, the session's lines first
        and its output-only lines after them; a point that is neither is
        refused."""
        points = numpy.atleast_1d(numpy.asarray(points, dtype=float))
        output = numpy.empty(0) if self.output_x is None else self.output_x
        every = numpy.concatenate([self.lines_x, output])
        order = numpy.argsort(every, kind="stable")
        ranked = every[order]
        out = numpy.clip(numpy.searchsorted(ranked, points), 0, ranked.size - 1)
        for k, (p, i) in enumerate(zip(points, out)):
            near = min((j for j in (i - 1, i) if 0 <= j < ranked.size), key=lambda j: abs(ranked[j] - p))
            if abs(ranked[near] - p) > LINE_TOLERANCE:
                hint = "" if self.superconvergent else (
                    "; a star node, if MaNTA runs Superconvergent = true, which the coupling reads from the "
                    "[configuration] its factory is handed")
                raise ValueError(f"meq.manta: x = {p} is not one of the session's lines -- MaNTA's faces, the "
                                 "basis nodes of its first solve and, under its superconvergent scheme, the star "
                                 "nodes, and for their values only its output points -- and MEQ's geometry is "
                                 f"served there only{hint}")
            out[k] = order[near]
        return out

    def line_index(self, points):
        """Each point's line among the session's physics lines, where a
        response is assembled; an output-only point is refused by name, as
        is a point that is no line."""
        out = self.column_index(points)
        lines = self.lines_x.size
        for p, c in zip(numpy.atleast_1d(numpy.asarray(points, dtype=float)), out):
            if c >= lines:
                raise ValueError(f"meq.manta: x = {p} is one of MaNTA's output points ([configuration] "
                                 "OutputPoints) and none of its physics points, and MEQ serves its values only: "
                                 "no response is assembled there")
        return out

    def table(self, per_line):
        """(slots, lines) from a dict of the per-line slots, the node slots
        (lines, nodes), route A's outputs and the species' by name."""
        rows = [per_line[name] for name in LINE_SLOTS]
        rows += [per_line[name] for name in ROUTE_A_LINE_SLOTS]
        rows += [per_line["n_hat"][s] for s in self.species_names()]
        rows += [per_line["dn_hat_dx"][s] for s in self.species_names()]
        for slot in NODE_SLOTS + ROUTE_A_NODE_SLOTS:
            rows += list(numpy.asarray(per_line[slot]).T)
        for s in self.species_names():
            rows += list(numpy.asarray(per_line["n_j"][s]).T)
        for s in self.species_names():
            rows += list(numpy.asarray(per_line["dn_j_dx"][s]).T)
        if self.takes_plasma:
            rows += [per_line["content"][s] for s in self.species_names()] + [per_line[GIVEN_LINE_SLOT]]
        return numpy.vstack([numpy.asarray(r, dtype=float) for r in rows])


class Answer:
    """One equilibrium: the snapshot, its slots at the session's lines, and
    the inputs it answers (what a response holds the snapshot at, where the
    session has solved elsewhere since, section 4.3): MaNTA's contents as
    ``species`` and ``momentum``, or a plasma given, ``species`` and
    ``held``."""

    def __init__(self, coupling, snapshot, species, momentum, held=None):
        self.coupling = coupling
        self.snapshot = snapshot
        self.species = species
        self.momentum = momentum
        self.held = held
        self.slots = coupling.table(_per_line(coupling, snapshot, snapshot.lines(), snapshot.content_lines))
        self.columns = self.slots
        if coupling.output_x.size:
            output = coupling.table(_per_line(coupling, snapshot, snapshot.lines(output=True),
                                              snapshot.output_content_lines))
            self.columns = numpy.hstack([self.slots, output])

    def geometry(self, points):
        """The slots at ``points``: physics lines and output-only lines
        alike, a lookup into the values extracted at this state."""
        return self.columns[:, self.coupling.column_index(points)]


class LineMixer:
    """The outer loop's lines, by Anderson's method: next() takes the answer
    computed at the lines it last handed out and hands out the next to compute
    a plasma on, the slots and nothing else (``geometry()``, as an Answer's).

    Handing each answer straight back is the fixed-point iteration, and at
    M = 6 on GF1 it moves away from its fixed point by 2.7 a pass, with one
    sign, so that no under-relaxation turns it (MEASUREMENTS.md M-799): a line
    that moves out carries its density by exp( m omega^2 R^2/2T ), which the
    plasma as given does not take back until the next pass. ``depth`` past
    passes are what it is extrapolated from."""

    def __init__(self, coupling, points, depth=3):
        self.points = numpy.asarray(points, dtype=float)
        self.depth = depth
        # What a plasma is computed from: the lines.
        self.watched = [i for i, name in enumerate(coupling.slot_names()) if name.startswith(("R_j_", "B_j_"))]
        self.lines = None
        self.history = []

    def geometry(self, points):
        """The lines to compute the next plasma on, at the ``points`` this was
        made at."""
        if self.lines is None:
            raise ValueError("meq.manta: a LineMixer has no lines before its first next()")
        if not numpy.array_equal(numpy.asarray(points, dtype=float), self.points):
            raise ValueError("meq.manta: a LineMixer's lines are at the points it was made at")
        return self.lines

    def next(self, answer):
        """The lines after ``answer``: the first's own, and then the mixture
        of the last ``depth`` + 1 passes whose misses cancel best."""
        found = answer.geometry(self.points)
        if self.lines is None:
            self.lines = found
            return self
        miss = found - self.lines
        self.history = (self.history + [(self.lines, miss)])[-(self.depth + 1):]
        self.lines = found
        if len(self.history) > 1:
            scale = numpy.max(numpy.abs(found), axis=1)[self.watched]
            scale = numpy.where(scale > 0.0, scale, 1.0)[:, None]
            steps = [(b[0] - a[0], b[1] - a[1]) for a, b in zip(self.history, self.history[1:])]
            columns = numpy.stack([(m[self.watched] / scale).ravel() for _, m in steps], axis=1)
            weights = numpy.linalg.lstsq(columns, (miss[self.watched] / scale).ravel(), rcond=1.0e-8)[0]
            self.lines = found - sum(w * (x + m) for w, (x, m) in zip(weights, steps))
        return self


def _contents_on(lines, content, dpsi_dx):
    """Each species' content per unit x on every line, 2 pi | dpsi/dx | the
    integral of n dl/B, by Clenshaw and Curtis's rule on each half's nodes: a
    content-driven answer's, whose rows hold it in the mean over a line's
    neighbours and which says it on no line."""
    middle = (lines["B"].shape[1] - 1) // 2
    orders = numpy.arange(middle + 1)
    integrals = numpy.array([0.0 if k % 2 else 2.0 / (1.0 - k * k) for k in orders])
    rule = numpy.linalg.solve(numpy.cos(numpy.outer(orders, math.pi * orders / middle)), integrals)
    length = numpy.zeros(lines["B"].shape)
    length[:, :middle + 1] += 0.5 * numpy.asarray(lines["L_parallel_lower"])[:, None] * rule
    length[:, middle:] += 0.5 * numpy.asarray(lines["L_parallel_upper"])[:, None] * rule
    return {name: 2.0 * math.pi * abs(dpsi_dx) * (length * n / lines["B"]).sum(axis=1)
            for name, n in content["n_j"].items()}


def _per_line(coupling, snapshot, lines, content):
    """The slots by name from the snapshot's lines and route A's outputs on
    them (Snapshot.lines() and its content lines)."""
    dpsi_dx = snapshot.psi_boundary - snapshot.psi_inner
    given = {}
    if coupling.takes_plasma:
        given = {name: content[name] for name in ("content", GIVEN_LINE_SLOT)} if "content" in content \
            else {"content": _contents_on(lines, content, dpsi_dx), GIVEN_LINE_SLOT: numpy.zeros(lines["psi"].shape)}
    return {**given, "psi": lines["psi"], "dpsi_dx": numpy.full(lines["psi"].shape, dpsi_dx),
            "Vprime": lines["V_prime"], "R_mid": lines["R_mid"], "B_mid": lines["B_midplane"],
            "dR_mid_dx": lines["dR_mid_dpsi"] * dpsi_dx,
            "R_midplane": lines["R_crossing"], "dR_midplane_dx": lines["dR_crossing_dpsi"] * dpsi_dx,
            "dVprime_dx": lines["dV_prime_dpsi"] * dpsi_dx,
            "dL_par_lower_dx": lines["dL_parallel_lower_dpsi"] * dpsi_dx,
            "dL_par_upper_dx": lines["dL_parallel_upper_dpsi"] * dpsi_dx,
            "dR_j_dx": lines["dR_dpsi"] * dpsi_dx, "dB_j_dx": lines["dB_dpsi"] * dpsi_dx,
            "R_throat_lower": lines["R"][:, 0], "R_throat_upper": lines["R"][:, -1],
            "B_throat_lower": lines["B"][:, 0], "B_throat_upper": lines["B"][:, -1],
            "L_par_lower": lines["L_parallel_lower"], "L_par_upper": lines["L_parallel_upper"],
            "R_j": lines["R"], "B_j": lines["B"], "Z_j": lines["Z"], "dZ_j_dx": lines["dZ_dpsi"] * dpsi_dx,
            "omega": content["omega"], "domega_dx": content["domega_dx"], "phi_j": content["phi_j"],
            "dphi_j_dx": content["dphi_j_dx"], "n_hat": content["n_hat"], "dn_hat_dx": content["dn_hat_dx"],
            "n_j": content["n_j"], "dn_j_dx": content["dn_j_dx"]}


def response(coupling, answer, states, dp, points, weights, geometry_points):
    """G' dp at ``answer``: Pi' takes MaNTA's direction ``dp`` (a GlobalState
    of the same shape as ``states``) to MEQ's -- the contents' and L's
    moments linear, the temperatures' L2 projections of
    dT = ( 2/3 )( dW/N - W dN/N^2 ) -- and the session's response is read at
    ``geometry_points``. Where the session has solved elsewhere since
    (another Solve, at an output time or a step MaNTA rejected), it holds
    ``answer``'s snapshot again first (Session.hold(): no Newton step, the
    state to the bit), since its response is the held state's (section 4.3).
    So the response at ``answer`` is the same bits whatever was solved
    between. A given plasma has none (ANISOTROPY-PLAN.md AN-7), and is refused."""
    if coupling.takes_plasma:
        raise NotImplementedError("meq.manta: a given plasma has no response yet (ANISOTROPY-PLAN.md AN-7): run MaNTA "
                                  "without one, [configuration] FieldCoupling = \"consistent\"")
    session = coupling.session
    started = time.perf_counter()
    record = {"call": "response"}
    if session.snapshot().sequence != answer.snapshot.sequence:
        session.hold(answer.snapshot, species=answer.species, angular_momentum=answer.momentum)
        record["hold"] = time.perf_counter() - started
    mark = time.perf_counter()
    direction = coupling.direction(states, dp, points, weights)
    record["direction"] = time.perf_counter() - mark
    mark = time.perf_counter()
    table = coupling.table(session.apply_response(direction))
    record["apply"] = time.perf_counter() - mark
    record["total"] = time.perf_counter() - started
    coupling._record(record)
    return table[:, coupling.line_index(geometry_points)]


#: The content step held across Newton steps by default (CONTENT-CHORD-PLAN.md
#: CC-3): taken while the last step contracted by this or better, at most
#: CONTENT_CHORD_USES_DEFAULT times. GF1 cold at ContentMomentOrder 3 and
#: Target 1e-3: wall -18%, the profiles within 5.3e-7 of their scale.
CONTENT_CHORD_THETA_DEFAULT = 0.1
CONTENT_CHORD_USES_DEFAULT = 4


#: MEQ's legs timing_line() prints, in order: the resolve's solve and its
#: Newton, then the snapshot and the band inside it.
TIMING_LINE_LEGS = ("solve", "newton_total", "snapshot", "band_solve", "band_read", "post")

#: The Newton's own legs, disjoint, which together with newton_other close
#: newton_total (GradShafranovSolver::StepProfile): the residual and the
#: Jacobian, the trace factorisation and its solves, the element loops
#: around those solves, locating what the borders constrain, building the
#: border's rows and columns and eliminating them, and the re-assembly the
#: exterior datum forces, the plasma fill, and Route A's content rows: the
#: steps' preparation, the moments' refreshes and their elimination.
NEWTON_LEGS = ("residual", "gradient", "trace_factor", "trace_solve", "npc_traversal",
               "constraint", "border_assembly", "border_solve", "prepare", "component",
               "content_step", "content_refresh", "content_elimination")


#: content_step's parts, inside it (so not among NEWTON_LEGS) and tiling it
#: but for its set-up: the columns C, their face terms under a following
#: tau, the moments' rows, the moments' point sums, and the rows through the
#: moments with their LU.
CONTENT_STEP_PARTS = ("content_columns", "content_face_columns", "content_moment_rows",
                      "content_point_sums", "content_rows_lu")


def newton_other(meq):
    """newton_total less NEWTON_LEGS: the Newton's time no leg names, as
    (wall, cpu). Each leg is clocked on its own, so a small negative wall is
    clock skew and is reported as it is."""
    wall, cpu = meq["newton_total"]
    for name in NEWTON_LEGS:
        wall -= meq[name][0]
        cpu -= meq[name][1]
    return wall, cpu


def timing_line(record):
    """One call's record (MirrorCoupling.timings) as one line: the call, its
    wall time and Python legs, then MEQ's Newton steps and legs as wall
    seconds with busy cores, cpu/wall, in brackets."""
    words = [f"meq.manta {record['call']}"]
    if record.get("kind"):
        words.append(f"({record['kind']})")
    words.append(f"{record.get('total', 0.0):.2f} s:")
    words += [f"{name} {value:.2f}" for name, value in record.items()
              if isinstance(value, float) and name != "total"]
    if record.get("stages"):
        words.append(f"stages {len(record['stages'])}")
    meq = record.get("meq")
    if meq and record["call"] == "solve":
        words.append(f"| MEQ: {meq['newton_iterations']} Newton,")
        legs = [(name, meq[name]) for name in TIMING_LINE_LEGS]
        legs.append(("|", None))
        legs += [(name, meq[name]) for name in NEWTON_LEGS]
        legs.append(("newton_other", newton_other(meq)))
        if meq.get("content_steps_prepared"):
            legs.append(("| content_step's", None))
            legs += [(name, meq[name]) for name in CONTENT_STEP_PARTS]
            rows, moving = meq["content_moment_rows"], meq["content_motion_build"]
            legs.append(("|", "points"))
            legs += [("content_point_build", meq["content_point_build"]),
                     ("content_motion_build", moving),
                     ("content_row_scatter", (rows[0] - moving[0], rows[1] - moving[1]))]
            legs.append(("|", "gradient"))
        for name, clock in legs:
            if clock is None:
                words.append(f"{name} Newton's:" if name == "|" else
                             f"{name} ({meq['content_steps_prepared']} prepared, "
                             f"{meq['content_refreshes']} refreshes):")
                continue
            if clock == "gradient":
                spent = meq["content_conductor_gradient_thread_seconds"]
                cpu = meq["content_motion_build"][1]
                words.append(f"| coil gradient {spent:.2f} thread-s over "
                             f"{meq['content_conductor_gradient_calls']} calls, "
                             f"{spent / cpu if cpu > 0.0 else 0.0:.1%} of the motion build's cpu")
                continue
            if clock == "points":
                words.append(f"| points ({meq['content_point_builds']} without the motion, "
                             f"{meq['content_point_build_points']} points, "
                             f"{meq['content_point_serves']} held; "
                             f"{meq['content_motion_builds']} with, "
                             f"{meq['content_motion_build_points']} points; order "
                             f"{meq['content_moment_order']}, up to {meq['content_moment_raised_order']} "
                             f"for {meq['content_motion_build_raised_points']} of the latter):")
                selection = meq.get("content_moment_selection")
                if selection is not None:
                    raised = [j for j, order in enumerate(selection["orders"]) if order > selection["floor"]]
                    words.append(f"| moment orders {selection['floor']} to {selection['top']}, intervals "
                                 f"{raised} raised of {len(selection['orders'])}: estimate "
                                 f"{selection['estimate_at_floor']:.2e} -> {selection['estimate_selected']:.2e} "
                                 f"against {selection['budget']:.1e} ({selection['seconds']:.2f} s)")
                continue
            wall, cpu = clock
            words.append(f"{name} {wall:.2f} [{cpu / wall if wall > 0.0 else 0.0:.1f}]")
    return " ".join(words)


def coupling_from(config, faces, mesh_ready=False, table="MEQEquilibrium"):
    """The coupling from the config MaNTA hands a registered factory: the
    whole config on both of its run paths, the model's own table under
    ``table`` and every solver key under ``configuration`` (a Runner dict's
    non-table entries put there by physicsConfigFromDict()). The scheme is
    [configuration]'s ``Superconvergent``, false where absent; the degree
    its ``PolynomialDegree`` (or the alias ``Polynomial_degree``), required
    except on a restart, whose order is the file's (restartRunOrder()) and
    which the first Solve's points alone fix; the output points its
    ``OutputPoints``, MaNTA's default where absent."""
    solver = _get(config, "configuration")
    own = _get(config, table)
    if solver is None or own is None:
        raise ValueError(f"meq.manta: the factory is handed MaNTA's whole config, its [configuration] and the "
                         f"model's [{table}]: pass the config factory( config, grid ) is given, not a table of it")
    superconvergent = bool(_get(solver, "Superconvergent", False))
    restart = bool(_get(solver, "restart", _get(solver, "Restart", False)))
    degree = _get(solver, "PolynomialDegree", _get(solver, "Polynomial_degree"))
    if restart:
        degree = None
    elif degree is None:
        raise ValueError("meq.manta: MaNTA's [configuration] states no PolynomialDegree, which the coupling "
                         "checks the first Solve's points against")
    output_points = int(_get(solver, "OutputPoints", OUTPUT_POINTS_DEFAULT))
    return MirrorCoupling(own, faces, mesh_ready, superconvergent, None if degree is None else int(degree),
                          output_points)


def model(config, grid, mesh_ready=False, table="MEQEquilibrium"):
    """A ``manta.EquilibriumModel`` over MirrorCoupling, ``response =
    Model``: what ``manta.registerEquilibriumModel("MEQ", factory)``'s
    factory returns from ``factory(config, grid)``, ``config`` the whole
    config MaNTA hands it (coupling_from()) and ``grid`` a ``manta.Grid`` or
    its faces. Imports manta here, so meq needs none otherwise."""
    import manta

    faces = grid.cellBoundaries() if hasattr(grid, "cellBoundaries") else grid
    coupling = coupling_from(config, faces, mesh_ready, table)

    class MirrorEquilibrium(manta.EquilibriumModel):
        # MaNTA calls WriteRestart only on a model that declares it writes
        # one, and names the file <base>.restart.<name lowercased>.nc, so
        # "MEQ" is what [MEQEquilibrium] RestartFile's <base>.restart.meq.nc
        # expects. The spec passed below is what MaNTA reads: its base class
        # reads the class attributes only when it builds the spec itself.
        name = "MEQ"
        writes_restart = True

        def __init__(self):
            spec = manta.EquilibriumSpec(geometry=[manta.GeometrySlot(name) for name in coupling.slot_names()],
                                         label="x", name=self.name, response=manta.EquilibriumResponse.Model,
                                         writesRestart=self.writes_restart)
            super().__init__(spec)
            self.coupling = coupling

        def Solve(self, states, points, weights, t, warm):
            return coupling.solve(states, points, weights, warm)

        def Geometry(self, equilibrium, points):
            return equilibrium.geometry(points)

        def applyResponse(self, equilibrium, states, dp, input_points, weights, t, geometry_points):
            return response(coupling, equilibrium, states, dp, input_points, weights, geometry_points)

        def Adapt(self, equilibrium, states, points, weights, t):
            return coupling.adapt(equilibrium, t)

        def WriteRestart(self, equilibrium, path):
            return coupling.write_restart(equilibrium, path)

        def resetForRun(self):
            coupling.reset()

    return MirrorEquilibrium()
