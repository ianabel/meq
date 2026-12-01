"""MaNTA's ``EquilibriumModel`` over a content-driven ``meq.Session``: MC-8,
MEQ's half (MANTA-EQUILIBRIUM-PLAN.md section 4.7, MC-8 and section 8.5.9).

MaNTA hands the model its transport state at the basis nodes; the model
returns the geometry MaNTA's mirror case reads, DM4's slots and route A's
outputs, at whichever points it asks, and with ``response =
manta.EquilibriumResponse.Model`` the response ``G' dp`` along a direction of
that state. The model owns the maps between MaNTA's variables and MEQ's
inputs (Pi, section 4.7):

* each ion's content ``N_s`` and the angular momentum ``L`` (per unit x) pass
  through as their moments against MEQ's face-knot basis, computed with
  MaNTA's own quadrature, ``b_j = sum_q w_q l_j( x_q ) N( x_q )`` -- MaNTA's
  answers' decision (section 8.5.9); or, as a fallback, from values and
  slopes at the faces, by ``meq.content_moments``;
* the temperatures ``T_s = ( 2/3 ) W_s/N_s`` at the nodes, ``W_s`` the energy
  content, projected onto the same face-knot Hermite space in MaNTA's L2
  inner product: values and psi_n-slopes at the faces, one ``T_i`` shared by
  every ion (Q6) and ``T_e`` from the electrons' energy over their
  quasineutral content ``sum_i Z_i N_i``. A node where a content is not
  positive is refused, never clamped.

``x = ( psi_n - alpha )/( 1 - 2 alpha )`` (DM1). The lines MEQ serves are at
MaNTA's faces and its basis nodes, frozen for the session at the first solve,
so the geometry is read at those points exactly; any other point is refused
by name.

``MirrorCoupling`` is the model without MaNTA: what a test drives directly.
``model( ... )`` wraps it in a ``manta.EquilibriumModel`` subclass, importing
``manta`` only then.
"""

import math
import os
import tomllib

import numpy

from ._meq import BandTable, Session, Table, content_moments

#: meq::mirrorBandEdgeDefault (src/meq/MirrorGeometry.hpp).
BAND_EDGE_DEFAULT = 0.08

#: The coupled run's degree (D8), the adapter's default and not meq's.
DEGREE_DEFAULT = 3

#: DM4's per-line slots, by the names apply_response() and the snapshot use.
LINE_SLOTS = ("psi", "dpsi_dx", "Vprime", "R_mid", "B_mid", "dR_mid_dx", "R_throat_lower", "R_throat_upper",
              "B_throat_lower", "B_throat_upper", "L_par_lower", "L_par_upper")
#: DM4's per-node slots, each at every s node.
NODE_SLOTS = ("R_j", "B_j")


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


class MirrorCoupling:
    """The model's work, without MaNTA.

    ``config``: the coupling's own table, MaNTA's ``[MEQEquilibrium]``:

    * ``Config`` -- MEQ's TOML (a path, read relative to ``BaseDirectory``)
      for a box mirror with a rotating source, its species named;
    * ``Ions`` -- the ion species' names, as MEQ's configuration names them;
      ``Electron`` the electrons';
    * ``Contents`` -- {ion: column}, ``IonEnergy`` and ``ElectronEnergy``,
      ``AngularMomentum``: the columns of MaNTA's ``states["Variable"]`` that
      hold each ion's content, the ions' and the electrons' energy contents
      ``W`` and ``L``, all per unit x;
    * ``Charges`` -- {ion: Z};
    * ``ContentScale``, ``EnergyScale`` (J), ``MomentumScale``: MaNTA's units
      into MEQ's SI, 1 by default;
    * ``MirrorBandEdge`` (alpha, MEQ's default), ``PolynomialDegree`` (3),
      ``MirrorNodeCount`` (the nodes per line, odd; MEQ's TOML's if it sets
      one, else required here).

    * ``Superconvergent``: MaNTA's scheme, false by default. Under it MaNTA's
      physics, and tier 1's response, read the geometry at each cell's
      k + 2 star nodes beside the k + 1 basis nodes every Solve is handed, so
      the star nodes are frozen among the lines at the first solve
      (star_points()). A registered model is handed its own table only, so
      the scheme is stated here on a Runner dict's path; from a config file
      MaNTA's own keys are read (coupling_from()). The degree k is not
      stated: the first Solve's points, k + 1 a cell, fix it, and a
      ``TransportDegree`` or MaNTA's PolynomialDegree, where given, is
      checked against them there.

    ``faces``: MaNTA's faces in x, from 0 to 1.
    """

    def __init__(self, config, faces, mesh_ready=False, superconvergent=None, transport_degree=None):
        self.mesh_ready = mesh_ready
        self.config = dict(config)
        base = self.config.get("BaseDirectory", ".")
        path = os.path.join(base, self.config["Config"])
        with open(path, "rb") as f:
            self.meq_config = tomllib.load(f)
        self.base_dir = os.path.dirname(os.path.abspath(path))
        output = self.meq_config.setdefault("output", {})
        self.alpha = float(self.config.get("MirrorBandEdge", output.get("MirrorBandEdge", BAND_EDGE_DEFAULT)))
        output["MirrorBandEdge"] = self.alpha
        nodes = self.config.get("MirrorNodeCount", output.get("MirrorNodeCount"))
        if nodes is None:
            raise ValueError("meq.manta: the nodes per line are fixed for the run, so MirrorNodeCount is stated, "
                             "in [MEQEquilibrium] or in MEQ's [output]")
        self.nodes = int(nodes)
        output["MirrorNodeCount"] = self.nodes
        self.meq_config.setdefault("discretisation", {})["PolynomialDegree"] = int(
            self.config.get("PolynomialDegree", DEGREE_DEFAULT))
        self.ions = list(self.config["Ions"])
        self.electron = self.config["Electron"]
        self.charges = {name: float(self.config["Charges"][name]) for name in self.ions}
        self.columns = {name: int(self.config["Contents"][name]) for name in self.ions}
        self.ion_energy = int(self.config["IonEnergy"])
        self.electron_energy = int(self.config["ElectronEnergy"])
        self.momentum = int(self.config["AngularMomentum"])
        self.content_scale = float(self.config.get("ContentScale", 1.0))
        self.energy_scale = float(self.config.get("EnergyScale", 1.0))
        self.momentum_scale = float(self.config.get("MomentumScale", 1.0))
        self.faces = numpy.asarray(faces, dtype=float)
        if self.faces.ndim != 1 or self.faces.size < 2 or numpy.any(numpy.diff(self.faces) <= 0.0):
            raise ValueError("meq.manta: the faces are increasing, at least two")
        if abs(self.faces[0]) > 1e-12 or abs(self.faces[-1] - 1.0) > 1e-12:
            raise ValueError("meq.manta: the faces run from x = 0 to x = 1")
        self.knots = self.psi_n(self.faces)
        self.knots[0], self.knots[-1] = self.alpha, 1.0 - self.alpha
        if superconvergent is None:
            superconvergent = bool(self.config.get("Superconvergent", False))
        if transport_degree is None and "TransportDegree" in self.config:
            transport_degree = int(self.config["TransportDegree"])
        self.superconvergent = superconvergent
        self.stated_degree = transport_degree
        self.star = numpy.empty(0)
        self.session = None
        self.lines_x = None

    # ---- the label ------------------------------------------------------
    def psi_n(self, x):
        """DM1: psi_n = alpha + ( 1 - 2 alpha ) x."""
        return self.alpha + (1.0 - 2.0 * self.alpha) * numpy.asarray(x, dtype=float)

    # ---- Pi: MaNTA's state to MEQ's inputs --------------------------------
    def moments(self, values, points, weights):
        """b_j = sum_q w_q l_j( x_q ) f( x_q ), MaNTA's own quadrature: the
        moments of f per unit x against the face-knot basis, which are its
        moments per unit psi_n (section 8.5.9)."""
        basis = hermite_basis(self.knots, self.psi_n(points))
        return basis.T @ (numpy.asarray(weights, dtype=float) * numpy.asarray(values, dtype=float))

    def projection(self, values, points, weights):
        """The L2 projection of f onto the face-knot Hermite space in MaNTA's
        quadrature: values and psi_n-slopes at the faces."""
        basis = hermite_basis(self.knots, self.psi_n(points))
        w = numpy.asarray(weights, dtype=float)
        mass = basis.T @ (w[:, None] * basis)
        return numpy.linalg.solve(mass, basis.T @ (w * numpy.asarray(values, dtype=float)))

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
        species = {name: {"maxwellians": [{"content": content_moments(contents[name], self.alpha),
                                           "temperature": ion_temperature}]} for name in self.ions}
        species[self.electron] = {"maxwellians": [{"temperature": electron_temperature}]}
        return species, content_moments(momentum, self.alpha)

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
        basis nodes in every cell. A stated TransportDegree that disagrees is
        refused here, naming both."""
        cells = self.faces.size - 1
        count = numpy.asarray(points).size
        if count % cells != 0 or count // cells < 2:
            raise ValueError(f"meq.manta: the first Solve is handed {count} points over {cells} cells, not the "
                             "k + 1 basis nodes of each cell MaNTA hands it")
        degree = count // cells - 1
        if self.stated_degree is not None and self.stated_degree != degree:
            raise ValueError(f"meq.manta: [MEQEquilibrium] TransportDegree = {self.stated_degree}, but MaNTA's "
                             f"first Solve hands {degree + 1} basis nodes a cell, its PolynomialDegree = {degree}")
        return degree

    def lines_for(self, points):
        """The lines frozen at the first solve: the faces, the basis nodes it
        is handed, and under the superconvergent scheme each cell's star
        nodes at the degree those points fix."""
        if self.superconvergent:
            self.star = star_points(self.faces, self.transport_degree(points))
        elif self.stated_degree is not None:
            self.transport_degree(points)
        return numpy.unique(numpy.concatenate([self.faces, numpy.asarray(points, dtype=float), self.star]))

    def open(self, points):
        """The session, at the first solve: its lines (lines_for()) frozen for
        the run."""
        lines = self.lines_for(points)
        self.lines_x = lines
        psi = self.psi_n(lines)
        psi[0], psi[-1] = self.alpha, 1.0 - self.alpha
        # The temperatures MaNTA hands at each solve replace the file's
        # tables slot by slot, so the file's are handed over as tables in J
        # at the start, each TemperatureScale taken into its table: a scale
        # beside a table handed in is refused.
        profiles = {}
        for sp in self.meq_config.get("source", {}).get("species", []):
            scale = sp.pop("TemperatureScale", None)
            if scale is None or "TemperatureFile" not in sp:
                continue
            path = os.path.join(self.base_dir, sp["TemperatureFile"])
            rows = numpy.array([[float(t) for t in line.split()[:3]] for line in open(path)
                                if line.strip() and not line.startswith("#")])
            profiles[f"species.{sp['Name']}.Temperature"] = Table(rows[:, 0], scale * rows[:, 1],
                                                                  scale * rows[:, 2], abscissa="Psi")
        self.session = Session.from_dict(self.meq_config, base_dir=self.base_dir, name=self.config["Config"],
                                         mesh_ready=self.mesh_ready, profiles=profiles, mirror_lines=list(psi))

    def solve(self, states, points, weights, warm=None):
        """MEQ's equilibrium at MaNTA's state: an Answer, warm from ``warm``."""
        if self.session is None:
            self.open(points)
        species, momentum = self.inputs(states, points, weights)
        self.session.resolve(species=species, angular_momentum=momentum,
                             warm=None if warm is None else warm.snapshot)
        return Answer(self, self.session.snapshot(), species, momentum)

    # ---- the geometry ----------------------------------------------------
    def slot_names(self):
        """Every slot, in the order geometry() and the response give them."""
        names = list(LINE_SLOTS) + ["omega", "domega_dx"]
        names += [f"n_hat_{s}" for s in self.species_names()] + [f"dn_hat_dx_{s}" for s in self.species_names()]
        for slot in NODE_SLOTS + ("phi_j",):
            names += [f"{slot}_{j}" for j in range(self.nodes)]
        for s in self.species_names():
            names += [f"n_j_{s}_{j}" for j in range(self.nodes)]
        return names

    def species_names(self):
        return [self.electron] + self.ions

    def line_index(self, points):
        """Each point's line; a point that is no line is refused."""
        points = numpy.atleast_1d(numpy.asarray(points, dtype=float))
        out = numpy.searchsorted(self.lines_x, points)
        out = numpy.clip(out, 0, self.lines_x.size - 1)
        for k, (p, i) in enumerate(zip(points, out)):
            near = min((j for j in (i - 1, i) if 0 <= j < self.lines_x.size), key=lambda j: abs(self.lines_x[j] - p))
            if abs(self.lines_x[near] - p) > 1e-12:
                hint = "" if self.superconvergent else (
                    "; if MaNTA runs Superconvergent = true, its star nodes are asked for, and [MEQEquilibrium] "
                    "says so (Superconvergent = true)")
                raise ValueError(f"meq.manta: x = {p} is not one of the session's lines -- MaNTA's faces, the "
                                 "basis nodes of its first solve and, under its superconvergent scheme, the star "
                                 f"nodes -- and MEQ's geometry is served there only{hint}")
            out[k] = near
        return out

    def table(self, per_line):
        """(slots, lines) from a dict of the per-line slots, the node slots
        (lines, nodes), route A's outputs and the species' by name."""
        rows = [per_line[name] for name in LINE_SLOTS]
        rows += [per_line["omega"], per_line["domega_dx"]]
        rows += [per_line["n_hat"][s] for s in self.species_names()]
        rows += [per_line["dn_hat_dx"][s] for s in self.species_names()]
        for slot in NODE_SLOTS + ("phi_j",):
            rows += list(numpy.asarray(per_line[slot]).T)
        for s in self.species_names():
            rows += list(numpy.asarray(per_line["n_j"][s]).T)
        return numpy.vstack([numpy.asarray(r, dtype=float) for r in rows])


class Answer:
    """One equilibrium: the snapshot, its slots at the session's lines, and
    the inputs it answers (what a response re-poses where the session has
    moved on, section 4.3)."""

    def __init__(self, coupling, snapshot, species, momentum):
        self.coupling = coupling
        self.snapshot = snapshot
        self.species = species
        self.momentum = momentum
        lines = snapshot.lines()
        content = snapshot.content_lines
        per_line = {"psi": lines["psi"], "dpsi_dx": numpy.full(lines["psi"].shape, (1.0 - 2.0 * coupling.alpha)
                                                               * (snapshot.psi_boundary - snapshot.psi_inner)),
                    "Vprime": lines["V_prime"], "R_mid": lines["R_midplane"], "B_mid": lines["B_midplane"],
                    "dR_mid_dx": lines["dR_midplane_dpsi"] * (1.0 - 2.0 * coupling.alpha)
                    * (snapshot.psi_boundary - snapshot.psi_inner),
                    "R_throat_lower": lines["R"][:, 0], "R_throat_upper": lines["R"][:, -1],
                    "B_throat_lower": lines["B"][:, 0], "B_throat_upper": lines["B"][:, -1],
                    "L_par_lower": lines["L_parallel_lower"], "L_par_upper": lines["L_parallel_upper"],
                    "R_j": lines["R"], "B_j": lines["B"],
                    "omega": content["omega"], "domega_dx": content["domega_dx"], "phi_j": content["phi_j"],
                    "n_hat": content["n_hat"], "dn_hat_dx": content["dn_hat_dx"], "n_j": content["n_j"]}
        self.slots = coupling.table(per_line)

    def geometry(self, points):
        return self.slots[:, self.coupling.line_index(points)]


def response(coupling, answer, states, dp, points, weights, geometry_points):
    """G' dp at ``answer``: Pi' takes MaNTA's direction ``dp`` (a GlobalState
    of the same shape as ``states``) to MEQ's -- the contents' and L's
    moments linear, the temperatures' L2 projections of
    dT = ( 2/3 )( dW/N - W dN/N^2 ) -- and the session's response is read at
    ``geometry_points``. The session is re-posed at ``answer`` first where it
    has moved on (its response is the held state's, section 4.3)."""
    session = coupling.session
    if session.snapshot().sequence != answer.snapshot.sequence:
        session.resolve(species=answer.species, angular_momentum=answer.momentum, warm=answer.snapshot)
    direction = coupling.direction(states, dp, points, weights)
    table = coupling.table(session.apply_response(direction))
    return table[:, coupling.line_index(geometry_points)]


def coupling_from(config, faces, mesh_ready=False, table="MEQEquilibrium"):
    """The coupling from what MaNTA's factory is handed, which depends on the
    run's path. From a config file (runManta) it is the whole file: the
    model's own table under ``table``, and ``configuration``, MaNTA's solver
    keys, whose ``Superconvergent`` and ``PolynomialDegree`` (or its alias
    ``Polynomial_degree``) are then the scheme and the degree -- a
    [MEQEquilibrium] ``Superconvergent`` or ``TransportDegree`` that
    disagrees is refused here, naming both. A restart's degree is the
    file's, which the key need not state, so on a restart the key's degree
    is not read and the first Solve's points fix k, as they do everywhere.
    From a Runner dict it is the physics table with no solver keys: the
    scheme is the model's own key, the degree the first Solve's points'."""
    config = dict(config)
    own = dict(config[table]) if table in config else config
    solver = config.get("configuration")
    superconvergent = transport_degree = None
    if solver is not None:
        superconvergent = bool(solver.get("Superconvergent", False))
        if "Superconvergent" in own and bool(own["Superconvergent"]) != superconvergent:
            raise ValueError(f"meq.manta: [{table}] Superconvergent = {str(bool(own['Superconvergent'])).lower()}, "
                             f"but MaNTA's [configuration] Superconvergent = {str(superconvergent).lower()}")
        # PolynomialDegree or its alias Polynomial_degree (MaNTA refuses both).
        # A restart runs at the file's order (restartRunOrder()), which may
        # differ from the key as written, so there the key states nothing and
        # the first Solve's points alone fix k.
        restart = bool(solver.get("restart", solver.get("Restart", False)))
        degree = solver.get("PolynomialDegree", solver.get("Polynomial_degree"))
        if degree is not None and not restart:
            transport_degree = int(degree)
            if "TransportDegree" in own and int(own["TransportDegree"]) != transport_degree:
                raise ValueError(f"meq.manta: [{table}] TransportDegree = {int(own['TransportDegree'])}, but "
                                 f"MaNTA's [configuration] PolynomialDegree = {transport_degree}")
    return MirrorCoupling(own, faces, mesh_ready, superconvergent, transport_degree)


def model(config, grid, mesh_ready=False, table="MEQEquilibrium"):
    """A ``manta.EquilibriumModel`` over MirrorCoupling, ``response =
    Model``: what ``manta.registerEquilibriumModel("MEQ", factory)``'s
    factory returns from ``factory(config, grid)``, ``config`` as MaNTA hands
    it (coupling_from()) and ``grid`` a ``manta.Grid`` or its faces. Imports
    manta here, so meq needs none otherwise."""
    import manta

    faces = grid.cellBoundaries() if hasattr(grid, "cellBoundaries") else grid
    coupling = coupling_from(config, faces, mesh_ready, table)

    class MirrorEquilibrium(manta.EquilibriumModel):
        def __init__(self):
            spec = manta.EquilibriumSpec(geometry=[manta.GeometrySlot(name) for name in coupling.slot_names()],
                                         label="x", name="MEQ", response=manta.EquilibriumResponse.Model)
            super().__init__(spec)
            self.coupling = coupling

        def Solve(self, states, points, weights, t, warm):
            return coupling.solve(states, points, weights, warm)

        def Geometry(self, equilibrium, points):
            return equilibrium.geometry(points)

        def applyResponse(self, equilibrium, states, dp, input_points, weights, t, geometry_points):
            return response(coupling, equilibrium, states, dp, input_points, weights, geometry_points)

    return MirrorEquilibrium()
