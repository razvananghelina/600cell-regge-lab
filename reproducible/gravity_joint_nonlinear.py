"""Nonlinear Regge / closed potential-current action on the frozen fine carrier.

This module performs no experiment on import. It generalizes the accepted
static derivative to arbitrary future-timelike current coefficients.
"""

from itertools import combinations
import mpmath as mp
import sympy as sp
import verify_gravity_joint_current_legendre as joint

fine = joint.fine
GEO, INDEX, PAIRS5 = joint.GEO, joint.INDEX, joint.PAIRS5
OLD_GEO = [i for i, v in enumerate(GEO) if v[0] == "old"]
NEW_GEO = [i for i, v in enumerate(GEO) if v[0] == "new"]
UNKNOWN = joint.INTERNAL + joint.NEW + list(range(211, 296))


class DomainError(ValueError):
    """A trial has left the preregistered open causal component."""


def temporal_flux(facet):
    xs = [joint.point(v)[:3, :] for v in facet]
    return -sp.Matrix.hstack(*(x-xs[0] for x in xs[1:])).det()


class Engine:
    def __init__(self, initial, current, boundary):
        self.tag = current["tag"]
        self.current, self.boundary = current, boundary
        self.order = fine.ORDERS[0 if self.tag.endswith("forward") else 1]
        populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
        self.comb = fine.incidence(self.order, populations)
        self.exact = joint.reference_cells(current, boundary)
        self.length_strings = initial["selected"]["120"]["edge_lengths"]
        self.facets = [tuple(map(tuple, f)) for f in current["facets"]]
        self.basis = joint.restore(boundary["boundary_lift_columns"]).row_join(
            joint.restore(current["kernel_columns"]))
        self.F0 = sp.Matrix([temporal_flux(f) for f in self.facets])
        self.cached_dps = None
        self.refresh()

    def refresh(self):
        if self.cached_dps == mp.mp.dps:
            return
        self.lengths = {tuple(fine.mask(t) for t in k.split("|")): mp.mpf(v)
                        for k, v in self.length_strings.items()}
        self.q0 = fine.product(self.lengths, mp.mpf("0.001"))
        self.refs = {}
        for cell, r in self.exact.items():
            Einv, B = joint.matrix_mp(r["Einv"]), joint.matrix_mp(r["B"])
            edges = [fine.p["edge_coordinate"](*(cell[i] for i in edge)) for edge in PAIRS5]
            Q = [sign*Einv.T*joint.gram_derivative(edge)*Einv
                 for edge, (_, sign) in zip(PAIRS5, edges)]
            squared = fine.p["simplex_squared"](cell, self.q0)
            signs = {f: mp.sign(fine.p["signed_volume_square"](squared, f))
                     for n in range(2, 6) for f in combinations(range(5), n)}
            if not all(signs.values()):
                raise DomainError("reference has a null subsimplex")
            self.refs[cell] = {"Einv": Einv, "B": B, "V": joint.rational_mp(r["V"]),
                               "active": r["active"], "edges": edges, "Q": Q,
                               "signs": signs}
        self.cached_dps = mp.mp.dps

    def initial_unknown(self):
        return mp.matrix([mp.log(self.q0[GEO[i]]) if i < 165 else 0 for i in UNKNOWN]+[0])

    def unpack(self, x):
        self.refresh()
        full = mp.matrix(296, 1)
        for i, v in enumerate(GEO):
            full[i] = mp.log(self.q0[v])
        for k, i in enumerate(UNKNOWN):
            full[i] = x[k]
        for i in OLD_GEO:
            full[i] = 2*mp.log(self.lengths[GEO[i][1:]])+2*x[223]
        return ({v: mp.exp(full[i]) for i, v in enumerate(GEO)}, full[165:296, :])

    @staticmethod
    def masses(y):
        result = []
        for start in (0, 23):
            small = list(y[start:start+23, :])
            result.append([mp.mpf(1)/24+x for x in small]
                          +[mp.mpf(1)/24-mp.fsum(small)])
        return result

    def evaluate(self, q, y, hessian=True, progress=None, reverse_current=False):
        self.refresh()
        if min(q.values()) <= 0 or min(v for side in self.masses(y) for v in side) <= 0:
            raise DomainError("nonpositive edge quantity or boundary child mass")
        H = mp.matrix(296, 296) if hessian else None
        g, mg = mp.matrix(296, 1), mp.matrix(296, 1)
        angles, derivatives = {}, {}
        matter_action, identity, min_argument = mp.mpf(0), mp.mpf(0), mp.inf
        min_speed2, min_future, min_face = mp.inf, mp.inf, mp.inf
        currents = {}
        for count, cell in enumerate(self.comb["simplices"], 1):
            r = self.refs[cell]
            squared = fine.p["simplex_squared"](cell, q)
            G = r["Einv"].T*joint.gram(squared)*r["Einv"]
            # Sylvester criterion on each constant-time hyperplane, then inertia.
            if any(mp.det(G[:n, :n]) <= 0 for n in (1, 2, 3)) or mp.det(G) >= 0:
                raise DomainError(f"nonspacelike time section or wrong Lorentzian inertia: {cell}")
            for face, sign in r["signs"].items():
                volume2 = fine.p["signed_volume_square"](squared, face)
                min_face = min(min_face, abs(volume2))
                if sign*volume2 <= 0:
                    raise DomainError(f"causal subsimplex component changed: {cell}, {face}")
            j = mp.matrix([0, 0, 0, 6])+r["B"]*mp.matrix([y[i] for i in r["active"]])
            if reverse_current:
                j = -j
            Gj = G*j
            speed2 = -(j.T*Gj)[0]
            if j[3] <= 0 or speed2 <= 0:
                raise DomainError(f"current is not strictly future timelike: {cell}")
            currents[cell] = j
            min_future, min_speed2 = min(min_future, j[3]), min(min_speed2, speed2)
            if hessian:
                theta, jac, error, argument = joint.angle_jacobian(squared)
            else:
                theta, error, argument = fine.p["angle_record"](squared)
            identity, min_argument = max(identity, error), min(min_argument, argument)
            for hinge, theta_value in theta.items():
                key = cell, fine.canonical(cell[i] for i in hinge)
                angles[key] = theta_value
                if hessian:
                    derivatives[key] = {INDEX[v]: sign*jac[hinge][edge]
                                        for edge, (v, sign) in zip(PAIRS5, r["edges"])}
            speed, factor, B = mp.sqrt(speed2), 8*mp.pi*r["V"], r["B"]
            matter_action -= factor*speed
            cy = factor*B.T*Gj/speed
            if hessian:
                yy = factor*B.T*(G/speed+(Gj*Gj.T)/speed**3)*B
            for a, ka in enumerate(r["active"]):
                mg[165+ka] += cy[a]
                if hessian:
                    for b, kb in enumerate(r["active"]):
                        H[165+ka, 165+kb] += yy[a, b]
            local = []
            for (v, _), Q in zip(r["edges"], r["Q"]):
                k, Qj = INDEX[v], Q*j
                scalar = (j.T*Qj)[0]
                mg[k] += factor*scalar/(2*speed)
                if hessian:
                    mixed = factor*B.T*(Qj/speed+scalar*Gj/(2*speed**3))
                    for a, ka in enumerate(r["active"]):
                        H[k, 165+ka] += mixed[a]
                        H[165+ka, k] += mixed[a]
                    local.append((k, scalar))
            if hessian:
                for a, va in local:
                    for b, vb in local:
                        H[a, b] += factor*va*vb/(4*speed**3)
            if progress and count % 24 == 0:
                progress(count)
        gravity = mp.mpc(0)
        for row in self.comb["triangles"]:
            states, population = row["states"], row["count"]
            curvature = mp.pi if len({t for _, t in states}) == 1 else 2*mp.pi
            dc = {}
            for cell, multiplicity in row["star"]:
                key = cell, states
                curvature += int(multiplicity)*angles[key]
                if hessian:
                    for v, value in derivatives[key].items():
                        dc[v] = dc.get(v, 0)+int(multiplicity)*value
            area, first = fine.p["triangle_area_and_derivatives"](states, q)
            records = [fine.p["edge_coordinate"](*(states[i] for i in edge))
                       for edge in combinations(range(3), 2)]
            coeff = -mp.j*population
            gravity += coeff*area*curvature
            for a, (v, da) in enumerate(first):
                ia = INDEX[v]
                g[ia] += coeff*curvature*da
                if hessian:
                    for ib, value in dc.items():
                        H[ia, ib] += coeff*da*value
                    for b, (w, db) in enumerate(first):
                        dQ2 = mp.mpf(-1 if a == b else 1)*records[a][1]*records[b][1]/8
                        H[ia, INDEX[w]] += coeff*curvature*(dQ2/(2*area)-da*db/area)
        g += mg
        scale = [q[v] for v in GEO]+[mp.mpf(1)]*131
        for a in range(296):
            if hessian:
                for b in range(296):
                    H[a, b] *= scale[a]*scale[b]
            g[a] *= scale[a]
            mg[a] *= scale[a]
            if hessian and a < 165:
                H[a, a] += g[a]
        imag = max(abs(mp.im(z)) for z in g)
        if hessian:
            imag = max(imag, max(abs(mp.im(z)) for z in H))
        reality_gate = mp.power(10, -mp.mp.dps+15)*max(1, joint.maxabs(g),
                          joint.maxabs(H) if hessian else 0)
        if imag > reality_gate or identity > mp.power(10, -mp.mp.dps+15) or min_argument <= 0:
            raise DomainError("signed action lost real branch or angle identity")
        meta = {"matter_action": matter_action, "action": mp.re(gravity)+matter_action,
                "matter_gradient": mg, "identity": identity, "argument": min_argument,
                "min_speed_square": min_speed2, "min_future_component": min_future,
                "min_face_square_abs": min_face, "imaginary_error": imag, "currents": currents}
        return g.apply(mp.re), H.apply(mp.re) if hessian else None, meta

    def residual(self, g, meta):
        T0 = mp.mpf("0.001")
        return mp.matrix([g[i]/(8*mp.pi*T0) for i in UNKNOWN]
                         +[(-meta["matter_action"]/(8*mp.pi)-T0)/T0])

    def jacobian(self, H, meta):
        T0 = mp.mpf("0.001")
        A = mp.matrix(224, 224)
        for a, i in enumerate(UNKNOWN):
            for b, j in enumerate(UNKNOWN):
                A[a, b] = H[i, j]/(8*mp.pi*T0)
            A[a, 223] = 2*mp.fsum(H[i, j] for j in OLD_GEO)/(8*mp.pi*T0)
        mg = meta["matter_gradient"]
        for b, j in enumerate(UNKNOWN):
            A[223, b] = -mg[j]/(8*mp.pi*T0)
        A[223, 223] = -2*mp.fsum(mg[j] for j in OLD_GEO)/(8*mp.pi*T0)
        return A

    def spatial_volume(self, q, time):
        total = mp.mpf(0)
        for child in self.boundary["child_labels"]:
            vertices = tuple((m, time) for m in child)
            s = [[mp.mpf(0) for _ in range(4)] for _ in range(4)]
            for a, b in combinations(range(4), 2):
                key, sign = fine.p["edge_coordinate"](vertices[a], vertices[b])
                s[a][b] = s[b][a] = sign*q[key]
            G = mp.matrix([[(s[0][i]+s[0][j]-s[i][j])/2 for j in range(1, 4)]
                           for i in range(1, 4)])
            total += 14400*mp.sqrt(mp.det(G))/6
        return total


def reflected_coordinates(first, second, q, y):
    """Exact flux pullback / coordinate change, then numerical evaluation."""
    source = first.basis
    target_facets = {f: i for i, f in enumerate(second.facets)}
    U = sp.zeros(300, 300)
    for i, facet in enumerate(first.facets):
        reflected = [(m, 1-t) for m, t in facet]
        canonical = fine.canonical(reflected)
        permutation = [canonical.index(v) for v in reflected]
        inversions = sum(permutation[a] > permutation[b] for a in range(4) for b in range(a+1, 4))
        U[target_facets[canonical], i] = (-1)**inversions
    if U*first.F0 != second.F0 or U.T*U != sp.eye(300):
        raise ValueError("time reversal failed the exact rest flux / involution control")
    # Boundary masses swap. Internal coefficients change with the chosen lifts.
    C = sp.zeros(131, 131)
    C[:23, 23:46], C[23:46, :23] = sp.eye(23), sp.eye(23)
    delta = U*source-second.basis*C
    Z = second.basis[:, 46:]
    rows = list(Z.T.rref()[1])
    C[46:, :] = Z[rows, :].inv()*delta[rows, :]
    if second.basis*C != U*source:
        raise ValueError("time reversal lost a closed-current component")
    changed = {}
    for v in GEO:
        other = (("new" if v[0] == "old" else "old"),)+v[1:] if v[0] in ("old", "new") else v
        changed[v] = q[other]
    return changed, joint.matrix_mp(C)*y, C
