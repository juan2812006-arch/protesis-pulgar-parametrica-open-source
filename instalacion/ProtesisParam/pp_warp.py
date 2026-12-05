"""F7 — Deformación por zonas de sólidos B-spline (BaseFeatures orgánicas) conservando la topología.

warp_shape(shape, field): field(Q) recibe puntos globales (N,3) y devuelve desplazamientos (N,3).
Método: shape.toNurbs() → para cada cara, su superficie B-spline se reajusta por mínimos cuadrados (mismos nudos y grados → la
parametrización UV se conserva, las pcurves de los bordes siguen siendo válidas) a los puntos deformados de una rejilla densa; las
aristas se reconstruyen sobre la superficie nueva desde sus pcurves y las caras se cosen → sólido. Coste: sin ajuste a malla, solo
álgebra lineal por cara.
"""
import os
import numpy as np
import FreeCAD as App, Part
from scipy.interpolate import BSpline


def _flat(knots, mults):
    return np.repeat(np.asarray(knots, float), np.asarray(mults, int))


def _design(x, t, k):
    return BSpline.design_matrix(np.clip(x, t[k], t[-k - 1] - 1e-12), t, k).toarray()


def _design_periodic(x, knots, mults, k):
    """matriz de base de un B-spline PERIÓDICO (convención de polos de OCC) en los parámetros x: columna j = curva periódica con
    el polo j = 1 y el resto 0 (sondeo exacto, sin reimplementar el plegado de la base)."""
    n = int(sum(mults[:-1])); B = np.zeros((len(x), n)); c = Part.BSplineCurve()
    for j in range(n):
        c.buildFromPolesMultsKnots([App.Vector(1.0 if i == j else 0.0, 0, 0) for i in range(n)], list(mults), list(knots), True, k)
        B[:, j] = [c.value(float(t)).x for t in x]
    return B


def _refine_params(knots, length_of, hmax):
    """nudos nuevos para que cada tramo mida ≤ hmax (geometría y parametrización intactas)."""
    new = []
    for a, b in zip(knots[:-1], knots[1:]):
        n = int(np.ceil(length_of(a, b) / hmax)) - 1
        new += [a + (b - a) * i / (n + 1) for i in range(1, n + 1)]
    return new


def refine_surface(S, hmax=1.0):
    S = S.copy()
    u0, u1, v0, v1 = S.bounds()
    vm = [v0 + (v1 - v0) * q for q in (0.0, 0.5, 1.0)]; um = [u0 + (u1 - u0) * q for q in (0.0, 0.5, 1.0)]
    ulen = lambda a, b: max(S.vIso(v).length(a, b) for v in vm)
    vlen = lambda a, b: max(S.uIso(u).length(a, b) for u in um)
    nu = _refine_params(list(S.getUKnots()), ulen, hmax); nv = _refine_params(list(S.getVKnots()), vlen, hmax)
    if nu: S.insertUKnots(nu, [1] * len(nu), 1e-9, False)
    if nv: S.insertVKnots(nv, [1] * len(nv), 1e-9, False)
    return S


def refine_curve(c, hmax=1.0):
    c = c.copy(); nk = _refine_params(list(c.getKnots()), lambda a, b: c.length(a, b), hmax)
    if nk: c.insertKnots(nk, [1] * len(nk), 1e-9, False)
    return c


def _rigid_shift(pts, field, tol=1e-9):
    """Si el campo es una traslación pura sobre los puntos dados, devuelve el vector; si no, None."""
    D = field(np.asarray(pts, float))
    return D.mean(0) if np.ptp(D, axis=0).max() < tol else None


def _translated(g, v):
    g = g.copy(); g.translate(App.Vector(*v)); return g


def _zone_motion(pts, field):
    """Movimiento rígido EXACTO (Rm 3×3, t) si todos los puntos caen en la misma zona rígida declarada por el campo
    (field.zones(P) → id > 0, field.motion(id) → (Rm, t) en coords locales); si el campo no declara zonas, traslación detectada."""
    pts = np.asarray(pts, float)
    if hasattr(field, "zones"):
        z = field.zones(pts)
        return field.motion(int(z[0])) if len(z) and z[0] > 0 and np.all(z == z[0]) else None
    v = _rigid_shift(pts, field)
    return None if v is None else (np.eye(3), v)


def _moved(g, mot):
    Rm, t = mot; g = g.copy(); M = App.Matrix()
    M.A11, M.A12, M.A13, M.A14 = Rm[0, 0], Rm[0, 1], Rm[0, 2], t[0]
    M.A21, M.A22, M.A23, M.A24 = Rm[1, 0], Rm[1, 1], Rm[1, 2], t[1]
    M.A31, M.A32, M.A33, M.A34 = Rm[2, 0], Rm[2, 1], Rm[2, 2], t[2]
    g.transform(M); return g


def warp_surface(S, field, dens=4, nmin=24, hmax=1.0):
    """S: Part.BSplineSurface (no periódica, no racional). Devuelve una copia refinada con los polos reajustados.
    Si el campo tiene `exact_rigid` y es una traslación pura sobre la cara, la superficie se traslada EXACTA (sin reajuste:
    conserva redondeos racionales y planos)."""
    S = S.copy()
    closeU = closeV = False
    if getattr(field, "clamp_closed", False):
        # superficies tubo con nudos SIN sujetar (representación periódica guardada como no periódica, p. ej. barras del Link):
        # el cierre no se ve en los polos → sujetar (segment) y forzar después el cierre geométrico exacto de la costura
        u0, u1, v0, v1 = S.bounds(); ct = getattr(field, "close_tol", 1e-7)     # Ring: barras LSQ cerradas a ~1e-5
        closeU = max((S.value(u0, b) - S.value(u1, b)).Length for b in np.linspace(v0, v1, 25)) < ct
        closeV = max((S.value(a, v0) - S.value(a, v1)).Length for a in np.linspace(u0, u1, 25)) < ct
        mu, mv = S.getUMultiplicities(), S.getVMultiplicities()
        if getattr(field, "clamp_segment", True) and (min(mu[0], mu[-1]) < S.UDegree + 1 or min(mv[0], mv[-1]) < S.VDegree + 1):
            S.segment(u0, u1, v0, v1)
    if S.UDegree < 3 or S.VDegree < 3: S.increaseDegree(max(3, S.UDegree), max(3, S.VDegree))   # planos → C2 al refinar
    wrapU = wrapV = False
    if getattr(field, "wrap_periodic", False):
        # tubos guardados como periódicos "desenrollados" (nudos uniformes sin sujetar, las k primeras filas/columnas de polos =
        # las k últimas; p. ej. barras LSQ del Ring) → superficie PERIÓDICA de verdad (misma geometría y parametrización: las
        # pcurvas siguen valiendo), refinado normal y ajuste con base periódica → costura cerrada EXACTA
        P0 = np.array([[tuple(x) for x in row] for row in S.getPoles()]); ku0, kv0 = S.UDegree, S.VDegree
        mu, mv = S.getUMultiplicities(), S.getVMultiplicities()
        wrapU = min(mu[0], mu[-1]) < ku0 + 1 and np.abs(P0[:ku0] - P0[-ku0:]).max() < 1e-9
        wrapV = min(mv[0], mv[-1]) < kv0 + 1 and np.abs(P0[:, :kv0] - P0[:, -kv0:]).max() < 1e-9
        if wrapU: S.setUPeriodic()
        if wrapV: S.setVPeriodic()
    S = refine_surface(S, hmax)
    ku, kv = S.UDegree, S.VDegree
    nu, nv = S.NbUPoles, S.NbVPoles
    if S.isUPeriodic():
        ku_, u0_, u1_ = S.getUKnots(), S.bounds()[0], S.bounds()[1]; u = np.linspace(u0_, u1_, max(nmin, dens * nu) + 1)[:-1]
        Bu = _design_periodic(u, S.getUKnots(), S.getUMultiplicities(), ku)
    else:
        tu = _flat(S.getUKnots(), S.getUMultiplicities()); u = np.linspace(tu[ku], tu[-ku - 1], max(nmin, dens * nu)); Bu = _design(u, tu, ku)
    if S.isVPeriodic():
        v0_, v1_ = S.bounds()[2], S.bounds()[3]; v = np.linspace(v0_, v1_, max(nmin, dens * nv) + 1)[:-1]
        Bv = _design_periodic(v, S.getVKnots(), S.getVMultiplicities(), kv)
    else:
        tv = _flat(S.getVKnots(), S.getVMultiplicities()); v = np.linspace(tv[kv], tv[-kv - 1], max(nmin, dens * nv)); Bv = _design(v, tv, kv)
    P = np.array([[tuple(S.value(a, b)) for b in v] for a in u])            # (mu, mv, 3)
    Q = P + field(P.reshape(-1, 3)).reshape(P.shape)
    Bui, Bvi = np.linalg.pinv(Bu), np.linalg.pinv(Bv)
    C = np.einsum("ia,abk,jb->ijk", Bui, Q, Bvi)                            # (nu, nv, 3)
    # superficies cerradas (costura): forzar el cierre exacto (filas de polos extremas iguales) — si no, la costura se abre
    if getattr(field, "exact_rigid", False):
        # polos cuyo soporte cae entero en una zona rígida (campo = traslación constante): traslación EXACTA (no LSQ) → la
        # superficie es exacta allí y las aristas compartidas con caras rígidas (trasladadas exactas) coinciden
        P0 = np.array([[tuple(x) for x in row] for row in S.getPoles()])
        su = [np.nonzero(Bu[:, i] > 1e-12)[0] for i in range(nu)]; sv = [np.nonzero(Bv[:, j] > 1e-12)[0] for j in range(nv)]
        for i in range(nu):
            for j in range(nv):
                mot = _zone_motion(P[np.ix_(su[i], sv[j])].reshape(-1, 3), field)
                if mot is not None: C[i, j] = mot[0] @ P0[i, j] + mot[1]
    if (S.isUClosed() or closeU) and not S.isUPeriodic(): m = 0.5 * (C[0] + C[-1]); C[0] = m; C[-1] = m          # (periódica: el
    if (S.isVClosed() or closeV) and not S.isVPeriodic(): m = 0.5 * (C[:, 0] + C[:, -1]); C[:, 0] = m; C[:, -1] = m  # cierre ya es exacto)
    S2 = S.copy()
    if S2.isURational() or S2.isVRational():
        # superficie racional (p. ej. cilindros tras toNurbs): P se muestreó en la geometría racional EXACTA y el ajuste usa la base
        # no racional de los mismos nudos → resultado no racional con la misma parametrización (pesos a 1)
        for i in range(nu):
            for j in range(nv): S2.setWeight(i + 1, j + 1, 1.0)
    for i in range(nu):
        for j in range(nv):
            S2.setPole(i + 1, j + 1, App.Vector(*C[i, j]))
    err = np.abs(np.einsum("ai,ijk,bj->abk", Bu, C, Bv) - Q).max()
    return S2, float(err)


def warp_curve(c, field, dens=6, nmin=40, hmax=1.0):
    """c: Part.BSplineCurve (no periódica). Refinado + reajuste LSQ de los polos (parámetro conservado)."""
    if getattr(field, "exact_rigid", False):
        mot = _zone_motion([tuple(c.value(a)) for a in np.linspace(c.FirstParameter, c.LastParameter, 25)], field)
        if mot is not None: return _moved(c, mot), 0.0
    c = c.copy()
    if c.Degree < 3: c.increaseDegree(3)
    c = refine_curve(c, hmax)
    k = c.Degree; t = _flat(c.getKnots(), c.getMultiplicities()); n = c.NbPoles
    u = np.linspace(t[k], t[-k - 1], max(nmin, dens * n))
    P = np.array([tuple(c.value(a)) for a in u]); Q = P + field(P)
    B = _design(u, t, k); Cp = np.linalg.pinv(B) @ Q
    if getattr(field, "exact_rigid", False):
        P0 = np.array([tuple(x) for x in c.getPoles()])
        for i in range(n):
            mot = _zone_motion(P[B[:, i] > 1e-12], field)
            if mot is not None: Cp[i] = mot[0] @ P0[i] + mot[1]
    c2 = c.copy()
    if c2.isRational():
        for i in range(n): c2.setWeight(i + 1, 1.0)
    for i in range(n): c2.setPole(i + 1, App.Vector(*Cp[i]))
    return c2, float(np.abs(B @ Cp - Q).max())


def _wire_edges(f):
    return [e for w in f.Wires for e in w.OrderedEdges]


def _has_seam(f):
    es = _wire_edges(f)                      # f.Edges no repite la costura: hay que contarla en los contornos
    return any(sum(1 for b in es if b.isSame(a)) > 1 for a in es)


def warp_shape(shape, field, verbose=False, tol=2e-3, hmax=0.6):
    """Deforma un sólido de caras B-spline conservando la topología (mismas caras/aristas).
    - Superficies: refinado (tramos ≤ hmax) + reajuste LSQ con la misma parametrización.
    - Aristas COMPARTIDAS (un único objeto por arista original → el shell queda conectado sin coser; sewShape() no cose
      en FreeCAD 1.1): las de las caras con costura (cerradas en un sentido) se construyen desde sus pcurves (la costura
      necesita sus dos pcurves); el resto = curva 3D deformada (refinado + LSQ, extremos en los vértices deformados una vez).
    - Las pcurves que faltan las añade ShapeFix por proyección; tolerancia final uniforme `tol`."""
    nurbs = shape.copy(True, False).toNurbs()          # sin triangulación: toNurbs() sobre forma teselada → segfault OCC
    vmap, emap, errs = {}, [], []
    def vwarp(p):
        key = (round(p.x, 6), round(p.y, 6), round(p.z, 6))
        if key not in vmap: vmap[key] = App.Vector(*(np.array(tuple(p)) + field(np.array([tuple(p)]))[0]))
        return vmap[key]
    def lookup(ed):
        for e0, ne in emap:
            if e0.isSame(ed): return ne
        return None
    def edge3d(ed):
        ne = lookup(ed)
        if ne is not None: return ne
        c = ed.Curve
        if not isinstance(c, Part.BSplineCurve): c = c.toBSpline(ed.FirstParameter, ed.LastParameter)
        c = c.copy(); c.segment(ed.FirstParameter, ed.LastParameter)
        c2, e = warp_curve(c, field, hmax=hmax); errs.append(e)
        c2.setPole(1, vwarp(c.value(ed.FirstParameter))); c2.setPole(c2.NbPoles, vwarp(c.value(ed.LastParameter)))
        ne = c2.toShape(ed.FirstParameter, ed.LastParameter); emap.append((ed, ne)); return ne
    # caras en zona rígida (campo = traslación pura sobre la cara; solo si el campo declara `exact_rigid`): superficie
    # trasladada EXACTA y aristas desde sus pcurves (como las de costura) → conserva redondeos racionales/planos sin reajuste
    shift = {}; orig = shape.copy(True, False)          # caras originales (planos/extrusiones exactos), mismo orden que `nurbs`
    if getattr(field, "exact_rigid", False):
        for k, f in enumerate(nurbs.Faces):
            u0, u1, v0, v1 = f.ParameterRange
            shift[k] = _zone_motion([tuple(f.Surface.value(a, b)) for a in np.linspace(u0, u1, 15) for b in np.linspace(v0, v1, 15)], field)
    order = sorted(range(len(nurbs.Faces)), key=lambda k: 0 if shift.get(k) is not None else (1 if _has_seam(nurbs.Faces[k]) else 2))   # rígidas primero: sus aristas exactas mandan
    newf = {}; etol = getattr(field, "edge_tol", None)
    for k in order:
        f = nurbs.Faces[k]
        fo = None
        if shift.get(k) is not None:
            fo = orig.Faces[k]
            ok_map = len(fo.Wires) == len(f.Wires) and all(len(a.OrderedEdges) == len(b.OrderedEdges) and all(abs(x.Length - y.Length) < 1e-6
                         for x, y in zip(a.OrderedEdges, b.OrderedEdges)) for a, b in zip(fo.Wires, f.Wires))
            if not ok_map: fo = None
        if fo is not None: S2, e = _moved(fo.Surface, shift[k]), 0.0              # superficie ORIGINAL movida (planos siguen planos)
        elif shift.get(k) is not None: S2, e = _moved(f.Surface, shift[k]), 0.0
        else: S2, e = warp_surface(f.Surface, field, hmax=hmax)
        errs.append(e)
        seam = _has_seam(f) or shift.get(k) is not None
        def wire_of(w):
            es = []
            wo = None
            if fo is not None: wo = fo.Wires[[i for i, x in enumerate(f.Wires) if x.isSame(w)][0]].OrderedEdges
            for ie, ed in enumerate(w.OrderedEdges):
                ne = lookup(ed)
                if ne is None and (seam or ed.Degenerated):
                    if wo is not None: c2, a, b = fo.curveOnSurface(wo[ie])[:3]
                    else: c2, a, b = f.curveOnSurface(ed)[:3]
                    ne = c2.toShape(S2, a, b)
                    if not ed.Degenerated:
                        # sus extremos pasan a ser los vértices "oficiales" (las curvas 3D vecinas se ajustan a ellos)
                        for po, pn in ((ed.valueAt(ed.FirstParameter), ne.valueAt(ne.FirstParameter)),
                                       (ed.valueAt(ed.LastParameter), ne.valueAt(ne.LastParameter))):
                            vmap.setdefault((round(po.x, 6), round(po.y, 6), round(po.z, 6)), pn)
                        if sum(1 for x in _wire_edges(f) if x.isSame(ed)) == 1: emap.append((ed, ne))
                elif ne is None:
                    ne = edge3d(ed)
                if etol and ne.Tolerance < etol: ne.fixTolerance(etol)    # vértices que se tocan a 1e-7 → contornos cerrados
                es.append(ne.reversed() if ed.Orientation == "Reversed" else ne)
            return Part.Wire(es)
        try:
            outer = wire_of(f.OuterWire); inners = [wire_of(w) for w in f.Wires if not w.isSame(f.OuterWire)]
            nf = Part.Face(S2, outer)
            for wi in inners:                    # agujeros uno a uno, con la orientación que de verdad recorta (cara con costura y huecos)
                a0 = nf.Area; done = False
                for ww in (wi, wi.reversed()):
                    t = nf.copy(); t.cutHoles([ww])
                    if t.isValid() and t.Area < a0 - 1e-9: nf = t; done = True; break
                if not done: nf.cutHoles([wi])
            if not seam: nf.fix(1e-7, 1e-7, 1e-4)
        except Exception as ex:
            if os.environ.get("WARP_DEBUG"):                    # diagnóstico: distancia de cada arista nueva a la superficie nueva
                for w in f.Wires:
                    for ed in w.OrderedEdges:
                        ne = lookup(ed); src = "emap" if ne is not None else "-"
                        if ne is None: continue
                        dmax = max((ne.valueAt(t) - S2.value(*S2.parameter(ne.valueAt(t)))).Length for t in np.linspace(ne.FirstParameter, ne.LastParameter, 15))
                        print(f"   [debug cara {k}] arista len {ed.Length:.2f} → {ne.Length:.2f} ({src}) dist. a la superficie {dmax:.2e} tol {ne.Tolerance:.1e}", flush=True)
            raise RuntimeError(f"warp: cara {k} (área {f.Area:.1f}, {len(f.Wires)} contornos): {ex}")
        if f.Orientation == "Reversed": nf.reverse()
        newf[k] = nf
    faces = [newf[k] for k in range(len(nurbs.Faces))]
    info = [(round(a.Area, 1), round(abs(b.Area), 1), b.isValid(), b.ShapeType) for a, b in zip(nurbs.Faces, faces)]
    flat = [x for nf in faces for x in (nf.Faces if nf.ShapeType != "Face" else [nf])]
    shell = Part.Shell(flat)
    sol = None
    if shell.isClosed():
        try: sol = Part.Solid(shell)
        except Exception:
            # caras con costura y varios contornos (p. ej. barras del Link) pueden quedar con contornos mal orientados: ShapeFix del shell
            shell.fix(1e-7, 1e-7, 1e-4); sol = Part.Solid(shell)
    if sol is not None:
        sol.fix(1e-7, 1e-7, 1e-4)
        if sol.Volume < 0: sol.reverse()
        sol.fixTolerance(tol)
    if verbose and not shell.isClosed():
        fe = shell.getFreeEdges().Edges
        for e in fe:
            m = e.valueAt(0.5 * (e.FirstParameter + e.LastParameter))
            best = min(nurbs.Edges, key=lambda o: Part.Vertex(App.Vector(*(np.array(tuple(o.valueAt(0.5 * (o.FirstParameter + o.LastParameter)))) +
                       field(np.array([tuple(o.valueAt(0.5 * (o.FirstParameter + o.LastParameter)))]))[0]))).distToShape(Part.Vertex(m))[0])
            owners = [k for k, f in enumerate(nurbs.Faces) if any(x.isSame(best) for x in f.Edges)]
            print("   arista libre len %.2f ~ original len %.2f caras %s costura-en %s" % (e.Length, best.Length, owners,
                  [k for k in owners if _has_seam(nurbs.Faces[k])]), flush=True)
    if verbose: print("  ajuste máx %.1e" % max(errs), "| shell cerrado", shell.isClosed(), "aristas libres",
                      len(shell.getFreeEdges().Edges) if hasattr(shell, "getFreeEdges") else "?", "| caras", info, flush=True)
    return sol, max(errs), int(shell.isClosed())


def fillet_template_edges(sol, edge_idx, radii=(0.5, 0.4, 0.3)):
    """Redondeo de aristas de la BASE por índice de la plantilla (la deformación conserva la topología → sin TNP).
    Devuelve (sólido, radio usado o None)."""
    for r in radii:
        try:
            f = sol.makeFillet(r, [sol.Edges[i - 1] for i in edge_idx])
            if f.isValid() and len(f.Solids) == 1: return f, r
        except Exception:
            pass
    return sol, None


def fillet_groups(sol, groups, tol=1e-4):
    """Varios redondeos SEGUIDOS sobre la base deformada: groups = [(índices de aristas de la PLANTILLA, radios a probar), …].
    Tras cada redondeo las aristas de los grupos siguientes se reencuentran por geometría (puntos de la arista deformada, que un
    redondeo ajeno no mueve). Devuelve (sólido, [radio usado o None por grupo])."""
    P = {i: [sol.Edges[i - 1].valueAt(t) for t in np.linspace(sol.Edges[i - 1].FirstParameter, sol.Edges[i - 1].LastParameter, 5)]
         for idx, _ in groups for i in idx}
    cur, used = sol, []
    for idx, radii in groups:
        edges = []
        for i in idx:
            bb = Part.makePolygon(P[i]).BoundBox; bb.enlarge(0.01)
            cand = [e for e in cur.Edges if e.BoundBox.intersect(bb) and max(e.distToShape(Part.Vertex(q))[0] for q in P[i]) < tol]
            if cand: edges.append(cand[0])
        r_ok = None
        if len(edges) == len(idx):
            for r in radii:
                try:
                    f = cur.makeFillet(r, edges)
                    if f.isValid() and len(f.Solids) == 1: cur, r_ok = f, r; break
                except Exception:
                    pass
        used.append(r_ok)
    return cur, used


# ------------------------------------------------------------------------------------------------ campo de la Cup
def soft_ramp(x, a, b, w=1.5):
    """0 antes de a, 1 después de b, LINEAL entre medias (deformación proporcional) con esquinas suaves (C∞) de ancho ~w."""
    sp = lambda z: w * np.logaddexp(0.0, z / w)
    return (sp(x - a) - sp(x - b)) / (b - a)


def smoothstep(x):
    x = np.clip(x, 0.0, 1.0); return x * x * (3 - 2 * x)


class CupField:
    """Campo de desplazamientos de la Cup en el marco del dedo (W,H,F), origen de F en J4.
    p: dict con dW_cup, dH_cup, dW_IF, dH_IF, dL_cup, dHJ2P, dHJ2M (desplazamientos de las caras interiores de los ojos J2)."""
    def __init__(self, R, p, base=(0, 0, 0), J4=(-22.242, 15.207), Wc=-21.7, Hc=-1.405, a=8.6, b=10.3):
        """base: traslación local→global del Body (las caras de la BaseFeature están en coords locales)."""
        self.R = np.asarray(R); self.p = p; self.base = np.asarray(base, float)
        self.J4 = J4; self.Wc, self.Hc, self.a, self.b = Wc, Hc, a, b; self.t0, self.tw = 12.0, 8.5; self.sw = 9.0

    def __call__(self, P):
        q = (P + self.base) @ self.R                         # (W,H,F) global
        W, H, F = q[:, 0], q[:, 1], q[:, 2]; Fr = F - self.J4[1]; p = self.p
        # manga: de la IF (F_rel<5) al muñón (F_rel>9)
        m = smoothstep((Fr - 3.0) / 8.0)
        dW = (1 - m) * p["dW_IF"] + m * p["dW_cup"]; dH = (1 - m) * p["dH_IF"] + m * p["dH_cup"]
        xW, xH = (W - self.Wc) / self.a, (H - self.Hc) / self.b
        r = np.sqrt(xW ** 2 + xH ** 2); rho = (r ** 4 + 0.5 ** 4) ** 0.25
        sW, sH = dW * xW / rho, dH * xH / rho
        # zona J2 (brazos y ojos): traslación rígida por lado
        # brazos J2 (solo lado DORSAL, W < Wc − 3…6): transición manga → herraje J2; el borde palmar sigue a la manga
        v2 = p.get("ver", 1) >= 2
        # v1 (≤ v06): transición F_rel 12 → 20.5 en TODA la sección → el final de la manga (F_rel 12–17) seguía solo ~83 % del muñón
        # (palmar dW·(1−2t)); v2 (v07, 7.6d): transición F_rel 15 → 20.5 (los ojos J2 siguen rígidos desde 20.5) y, en W, solo en el
        # lado DORSAL (brazos: W < Wc − 2…7) → el borde palmar sigue a la manga
        t = smoothstep((Fr - 15.0) / 5.5) if v2 else smoothstep((Fr - self.t0) / self.tw)
        side = 2 * smoothstep((H - self.Hc) / self.sw + 0.5) - 1   # = ±1 exacto para |H−Hc| ≥ sw/2 (brazos rígidos: |H−Hc| ≥ 4.7)
        hJ2 = 0.5 * (p["dHJ2P"] + p["dHJ2M"]) + 0.5 * (p["dHJ2P"] - p["dHJ2M"]) * side
        tW = t * smoothstep((self.Wc - 2.0 - W) / 5.0) if v2 else t
        DW = (1 - tW) * sW + tW * (-p["dW_cup"]); DH = (1 - t) * sH + t * hJ2
        DF = p["dL_cup"] * soft_ramp(Fr, 6.0, p.get("L_m_nom", 17.3))   # la manga se alarga/acorta en proporción (desde F_rel 6: lejos del ojo J4)
        if p.get("ver", 1) >= 3 and p["dW_IF"] > 0:                    # solo cuando la IF crece (en IF finas la pastilla se aleja del Ring)
            # v3 (v07, 7.6b): la PASTILLA (esquina dorsal +H de la pared junto a la IF, parte EXTERIOR) se mueve como el herraje del
            # Ring con el que hace tope: rígida respecto a J4 + dH_IF en H. La cara interior de la manga (r ≤ 1.04) sigue a la IF; la
            # pared se adelgaza/engrosa entre r 1.04 y 1.28 (en s 1.20 quedan ≥ 1.5 mm: la pastilla mide ≥ 3 mm). Sin esto, en IF
            # gruesas el flanco dorsal de la pastilla avanzaba ~0.7·dW_IF hacia la cabeza +H del Ring (s 1.20 no extendía).
            wp = ((1 - smoothstep((Fr - 4.0) / 4.0)) * smoothstep((xH - 0.3) / 0.4) * (1 - smoothstep((xW + 0.1) / 0.4))
                  * smoothstep((r - 1.04) / 0.36))
            DW = (1 - wp) * DW; DH = (1 - wp) * DH + wp * p["dH_IF"]; DF = (1 - wp) * DF
        # ojo de la lengüeta J4 (lado −H, bajo el fondo de la pared H−Hc < −12.65, cerca de J4): herraje rígido, solo H
        rJ4 = np.hypot(W - self.J4[0], Fr)                     # distancia al eje J4 en el plano (W,F)
        wl = smoothstep((-(H - self.Hc) - 10.0) / 2.5) * (1 - smoothstep((rJ4 - 4.0) / 4.0))
        DW = (1 - wl) * DW; DH = (1 - wl) * DH + wl * (-p["dH_IF"]); DF = (1 - wl) * DF
        D = np.c_[DW, DH, DF]
        return D @ self.R.T                                   # de vuelta a global


# ------------------------------------------------------------------------------------------------ campo del Link
def lin_ramp(x, a, b, w=1.5):
    """0 para x ≤ a−w, 1 para x ≥ b+w (EXACTOS: zonas rígidas sin colas), lineal entre a+w y b−w, esquinas C1 cuadráticas."""
    x = np.asarray(x, float); f = np.where(x <= a - w, 0.0, np.where(x < a + w, (x - a + w) ** 2 / (4 * w), x - a))
    f = np.where(x > b - w, np.where(x < b + w, (b - a) - (b + w - x) ** 2 / (4 * w), b - a), f)
    return f / (b - a)


def smooth_ramp(x, a, b, c):
    """0 para x ≤ a y 1 para x ≥ b (EXACTOS: zonas rígidas sin colas), lineal en medio, esquinas C3 de ancho c (la pendiente sube
    con S5 = 6t⁵−15t⁴+10t³) → la deformación es suave de orden alto y el reajuste B-spline la sigue con error O(h⁴)."""
    x = np.asarray(x, float); A = 1.0 / (b - a - c); P = lambda t: t ** 6 - 3 * t ** 5 + 2.5 * t ** 4
    t1 = np.clip((x - a) / c, 0, 1); t2 = np.clip((b - x) / c, 0, 1)
    return np.where(x <= a, 0.0, np.where(x >= b, 1.0, np.where(x < a + c, A * c * P(t1),
                    np.where(x > b - c, 1.0 - A * c * P(t2), A * (0.5 * c + (x - a - c))))))


class LinkField:
    """Campo de desplazamientos del Link (biela dorsal en U, J1 → J3), evaluado en el marco de la Cup en REPOSO (origen F en J4):
    el Link se lleva allí con el movimiento rígido medido en el ensamblaje (giro 1.94° en (W,F) y −0.2435 en H) y el resultado
    vuelve a coords del Link.
    - Alrededor de la manga el Link SIGUE a la Cup: mismo desplazamiento radial elíptico normalizado (dW, dH de la IF al muñón),
      el mismo alargamiento en F (rampa F_rel 6 → 17.3, sin colas) y la misma transición a traslación rígida (F_rel 12 → 20.5)
      → en reposo se conservan las holguras Cup–Link.
    - Extremo (ápice, columna redondeada, placa, boss J3; F_rel ≥ 20.5): traslación rígida EXACTA (−dW_cup, 0, dL_cup)
      = desplazamiento de J2 = de J3 (el boss J3 es herraje fijo en H).
    - J1 (ojos y patas, r ≤ 4 del eje): rígido en W,F (palanca del Ring fija) y ±dH_IF en H; se funde con lo anterior en r 4 → 10.
    - Arco: el extremo rígido además GIRA alrededor del eje J3 (el boss gira sobre sí mismo: J3 no se mueve) para elevar en
      dorsal el puente/ápice dW_arco mm (medido en el punto de referencia del puente): conserva la holgura Cup–Link en flexión
      en tallas pequeñas (con palancas fijas el Link gira más respecto a la Cup).
    - Zonas rígidas declaradas (zones/motion): 1 = extremo (F_rel ≥ 20.5), 2/3 = patas J1 (r ≤ 4, lado ±H) → el núcleo las mueve
      EXACTAS (planos, redondeos racionales) y las aristas compartidas coinciden.
    p: dict con dW_cup, dH_cup, dW_IF, dH_IF, dL_cup, dW_arco."""
    J4 = np.array([-22.242, 15.207]); J1v = np.array([-9.796, 0.212]); J2v = np.array([-7.942, 24.22]); tipv = np.array([4.255, 5.158])
    J1l = np.array([-32.982, 15.654]); J3l = np.array([-25.888, 44.596])
    dHlc = -0.2435                                            # H(Cup) = H(Link) + dHlc (ensamblaje)
    Wc, Hc, a, b = -21.7, -1.405, 8.6, 10.3                   # elipse de la manga (CupField)
    exact_rigid = True                                        # caras en zona rígida (columna redondeada, placa, boss): traslación exacta
    clamp_closed = True                                       # barras = tubos con nudos sin sujetar: sujetar y cerrar la costura

    def __init__(self, R, p, base=(0, 0, 0), Hl=-0.7615, sw=10.0, L_m_nom=17.3):
        self.R = np.asarray(R); self.p = p; self.base = np.asarray(base, float); self.Hl, self.sw, self.Lm = Hl, sw, L_m_nom
        self.J1c = self.J4 + self.J1v; J3c = self.J4 + self.J2v + self.tipv
        a, b = self.J3l - self.J1l, J3c - self.J1c
        th = np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b); c, s = np.cos(th), np.sin(th)
        self.Q = np.array([[c, -s], [s, c]])                  # (W,F) Link → Cup en reposo
        self.th = th; self.J3c = J3c
        # extremo: (W,F) Cup → J3c + T + Rβ (p − J3c); β eleva el punto de referencia del puente dW_arco en −W
        v = self.to_cup(np.array([[-35.78, 34.88]]))[0] - J3c
        beta = p.get("dW_arco", 0.0) / v[1] if abs(v[1]) > 1e-9 else 0.0       # ΔW = −β·v_F (giro pequeño) = −dW_arco
        cb, sb = np.cos(beta), np.sin(beta); self.Rb = np.array([[cb, -sb], [sb, cb]]); self.beta = beta
        self.T = np.array([-p.get("dW_cup", 0.0), p.get("dL_cup", 0.0)])
        # movimientos rígidos exactos (coords locales del Body): x' = M x + c, a partir del campo (afín en cada zona)
        self._mot = {}
        for z in (1, 2, 3):
            X = np.vstack([np.zeros(3), np.eye(3)]); Y = X + self._zone_D(X, z)
            c0 = Y[0]; Mz = (Y[1:] - c0).T
            self._mot[z] = (Mz, c0)

    def to_cup(self, wf):
        return (wf - self.J1l) @ self.Q.T + self.J1c

    def _parts(self, P):
        q = (P + self.base) @ self.R
        Hl = q[:, 1]; wf = self.to_cup(q[:, [0, 2]]); return q, Hl, wf, wf[:, 1] - self.J4[1]

    def _end_D(self, wf):
        """desplazamiento (W,F) en coords Cup del extremo rígido (traslación de J3 + giro β alrededor de J3)."""
        return self.J3c + self.T + (wf - self.J3c) @ self.Rb.T - wf

    def _to_local(self, DW, DH, DF):
        dWF = np.c_[DW, DF] @ self.Q                           # de vuelta al marco del Link (Q ortogonal)
        return np.c_[dWF[:, 0], DH, dWF[:, 1]] @ self.R.T

    def _zone_D(self, P, z):
        q, Hl, wf, Fr = self._parts(P); n = len(P)
        if z == 1:
            d = self._end_D(wf); return self._to_local(d[:, 0], np.zeros(n), d[:, 1])
        sgn = 1.0 if z == 2 else -1.0
        return self._to_local(np.zeros(n), np.full(n, sgn * self.p.get("dH_IF", 0.0)), np.zeros(n))

    def zones(self, P):
        q, Hl, wf, Fr = self._parts(np.asarray(P, float))
        rJ1 = np.hypot(wf[:, 0] - self.J1c[0], wf[:, 1] - self.J1c[1]); x = (Hl - self.Hl) / self.sw
        z = np.zeros(len(P), int)
        z[(Fr >= 20.5) & (rJ1 >= 10.0)] = 1
        z[(rJ1 <= 4.0) & (x >= 0.5)] = 2; z[(rJ1 <= 4.0) & (x <= -0.5)] = 3
        return z

    def motion(self, z):
        return self._mot[z]

    def __call__(self, P):
        q, Hl, wf, Fr = self._parts(P); Hc = Hl + self.dHlc; W = wf[:, 0]; p = self.p
        # Cup: manga (radial elíptico) → transición (F_rel 12 → 20.5) al movimiento rígido del extremo
        m = smoothstep((Fr - 3.0) / 8.0)
        dW = (1 - m) * p["dW_IF"] + m * p["dW_cup"]; dH = (1 - m) * p["dH_IF"] + m * p["dH_cup"]
        xW, xH = (W - self.Wc) / self.a, (Hc - self.Hc) / self.b
        r = np.sqrt(xW ** 2 + xH ** 2); rho = (r ** 4 + 0.5 ** 4) ** 0.25
        t = smoothstep((Fr - 15.0) / 5.5) if p.get("ver", 1) >= 2 else smoothstep((Fr - 12.0) / 8.5)   # = CupField (v2: 7.6d)
        dE = self._end_D(wf)
        DW = (1 - t) * dW * xW / rho + t * dE[:, 0]; DH = (1 - t) * dH * xH / rho
        DF = (1 - t) * p["dL_cup"] * lin_ramp(Fr, 6.0, self.Lm) + t * dE[:, 1]
        # J1: rígido (W,F) y ±dH_IF (H) cerca del eje; fusión r 4 → 10
        g = smoothstep((np.hypot(W - self.J1c[0], wf[:, 1] - self.J1c[1]) - 4.0) / 6.0)
        side = 2 * smoothstep((Hl - self.Hl) / self.sw + 0.5) - 1
        DW = g * DW; DF = g * DF; DH = (1 - g) * p["dH_IF"] * side + g * DH
        return self._to_local(DW, DH, DF)


# ------------------------------------------------------------------------------------------------ campo de la Tip / TipInsert
class TipField:
    """Campo de la Tip (falange artificial) y de su inserto, en el marco del INSERTO (x = H', y = F', z = t sobre la base del inserto;
    coords de pp_tipdata). El cubo J2/J3 (y ≤ y_h, F ≲ 48.5) es herraje: identidad EXACTA (zona 1).
    - Sección (H y grosor): escala s_tipH en x (centro x = 0) y s_tipW en z respecto al PLANO BASE del inserto (z = 0) → el resalte
      del asiento queda fijo y los prismas ∥ n (asiento, cavidad, flancos del inserto) siguen siendo prismas; entra con m(y)
      (transición y_h → y_h + L_m desde el cubo).
    - Longitud: y' = y + dL_tip·rampa(y) (compresión/estiramiento entre el cubo y la punta; la punta, y ≥ 9, se traslada sin
      cambiar su espesor en F).
    p: s_tipH, s_tipW, dL_tip."""
    exact_rigid = True
    clamp_closed = True
    edge_tol = 1e-3                                           # inserto: paredes-tubo de los trazos comparten curvas cerradas con el domo
    y_h, L_m, ra, rb, rw = -6.4, 6.0, -5.4, 8.0, 1.0           # zona lineal de la rampa = rb − ra = 13.4 (= Funcional.L_nariz_nom)

    # v2 (v08, forma de dedo): la sección de la punta respecto al cubo rígido (20.5 mm en todas las tallas) se limita a [R_MIN, R_MAX]
    # y entra en L_m 8 → sin «hombros» (tallas pequeñas: cono sobre el cubo) ni bulbo (grandes: punta más ancha que el cubo); la
    # compresión/estiramiento en F abarca toda la zona libre (hasta rb 9.75: también la tapa) → la punta redondeada se escala
    # entera en vez de afilarse. s 1 = idéntico. Fuera de [R_MIN, R_MAX] la punta ya no sigue exactamente C_ancho/C_grosor.
    R_MIN, R_MAX = 0.88, 1.06

    def __init__(self, R, p, base=(0, 0, 0)):
        import pp_tipdata as TD
        if p.get("ver", 1) >= 2:
            p = dict(p); p["s_tipH"] = float(np.clip(p["s_tipH"], self.R_MIN, self.R_MAX))
            p["s_tipW"] = float(np.clip(p["s_tipW"], self.R_MIN, self.R_MAX))
            self.L_m, self.rb = 8.0, 9.75
        self.R = np.asarray(R); self.p = p; self.base = np.asarray(base, float)
        self.c0 = np.array(TD.C0); self.Bm = np.c_[TD.E1, TD.E2, TD.N]          # columnas e1, e2, n en (W,H,F)
        self.seat = np.array(TD.SEAT)

    def _xyz(self, P):
        q = (np.asarray(P, float) + self.base) @ self.R
        return (q - self.c0) @ self.Bm

    def mapxy(self, x, y):
        """mapa en el plano del inserto (independiente de z): (x, y) → (x', y')"""
        p = self.p; m = smoothstep((y - self.y_h) / self.L_m)
        return x * (1 + m * (p["s_tipH"] - 1)), y + p["dL_tip"] * lin_ramp(y, self.ra, self.rb, self.rw)

    def __call__(self, P):
        X = self._xyz(P); x, y, z = X[:, 0], X[:, 1], X[:, 2]; p = self.p
        m = smoothstep((y - self.y_h) / self.L_m)
        x2, y2 = self.mapxy(x, y); z2 = z * (1 + m * (p["s_tipW"] - 1))
        D = np.c_[x2 - x, y2 - y, z2 - z] @ self.Bm.T                            # (W,H,F)
        return D @ self.R.T

    def zones(self, P):
        # margen 0.3: el campo es identidad hasta y_h, pero solo se DECLARA rígido hasta y_h − 0.3 → una cara/polo clasificada
        # rígida por muestreo no puede tener puntos sin muestrear donde el campo ya no es exactamente cero
        X = self._xyz(P); return np.where(X[:, 1] <= self.y_h - 0.3, 1, 0)

    def motion(self, z):
        return (np.eye(3), np.zeros(3))


class TipShellField(TipField):
    """Tip: además reconstruye en cada talla el ASIENTO del inserto y la CAVIDAD (prismas ∥ n mapeados con el mismo mapa M del plano
    del inserto que deforma el inserto):
      asiento' = M(asiento ⊖ g0) ⊕ g0   (g0 = holgura de construcción 0.06 de la reconstrucción) → holgura inserto–asiento nominal en TODAS
                 las tallas; prisma desde el resalte (t = −0.001) hasta fuera de la pieza (t = 12).
      cavidad' = M(cavidad), desde el suelo t_floor·s_tipW (el grosor escala) hasta t = 0.5 (solapa el asiento: sin piel en t = 0).
    Se recortan con una booleana (no en el núcleo de deformación)."""
    g0, T0, T1 = 0.06, -0.001, 12.0
    edge_tol = 1e-5                                           # Tip: contornos de caras-tubo con agujeros que no cierran a 1e-7

    def _resample(self, Q, n):
        seg = np.linalg.norm(np.diff(np.vstack([Q, Q[:1]]), axis=0), axis=1); s = np.r_[0, np.cumsum(seg)]; Qc = np.vstack([Q, Q[:1]])
        u = np.linspace(0, s[-1], n + 1)[:-1]; return np.c_[np.interp(u, s, Qc[:, 0]), np.interp(u, s, Qc[:, 1])]

    def _prism(self, Q2, t0, t1, n=240):
        Q2 = self._resample(Q2, n)
        W3 = self.c0 + Q2[:, :1] * self.Bm[:, 0] + Q2[:, 1:] * self.Bm[:, 1] + t0 * self.Bm[:, 2]
        L3 = W3 @ self.R.T - self.base
        c = Part.BSplineCurve(); c.interpolate([App.Vector(*v) for v in L3], PeriodicFlag=True)
        return Part.Face(Part.Wire([c.toShape()])).extrude(App.Vector(*((t1 - t0) * (self.Bm[:, 2] @ self.R.T))))

    def _map_poly(self, Q):
        Q = self._resample(np.asarray(Q, float), 800); x2, y2 = self.mapxy(Q[:, 0], Q[:, 1]); return np.c_[x2, y2]

    def seat_tool(self):
        from shapely.geometry import Polygon
        big = lambda g: g if g.geom_type == "Polygon" else max(g.geoms, key=lambda x: x.area)
        P = big(Polygon(self.seat).buffer(-self.g0, 32))
        P2 = big(Polygon(self._map_poly(np.array(P.exterior.coords)[:-1])).buffer(0).buffer(self.g0, 32))
        return self._prism(np.array(P2.exterior.coords)[:-1], self.T0, self.T1)

    def cavity_tool(self):
        import pp_tipdata as TD
        from shapely.geometry import Polygon
        P2 = Polygon(self._map_poly(np.array(TD.CAV))).buffer(0)
        P2 = P2 if P2.geom_type == "Polygon" else max(P2.geoms, key=lambda x: x.area)
        return self._prism(np.array(P2.exterior.coords)[:-1], TD.T_FLOOR * self.p["s_tipW"], 0.5)

    def post(self, sol):
        tool = self.seat_tool().fuse(self.cavity_tool())
        out = sol.cut(tool)
        if len(out.Solids) == 1: out = out.Solids[0]
        return out


# ------------------------------------------------------------------------------------------------ huella del inserto por talla
def face_heights(faces, X, Y, R, base, c0, Bm, newton=True):
    """t (marco del inserto: x = H', y = F', t ∥ n) de la CIMA de un conjunto de caras sobre los puntos (X, Y) del plano del
    inserto (máximo t de los cortes de la recta ∥ n que caen DENTRO de la cara; NaN si no corta). `base` lleva las coords de la
    forma (con su Placement) a las globales. Caras B-spline: Newton en
    (u, v) sobre (x(u,v), y(u,v)) = (X, Y) desde el nodo más cercano de una rejilla uv (exacto, ~50× más rápido que intersect);
    resto de caras (y fallos de Newton): Surface.intersect. Mismo resultado en la plantilla y en cada talla."""
    from scipy.spatial import cKDTree
    X = np.asarray(X, float); Y = np.asarray(Y, float)
    a1, a2, an = R @ Bm[:, 0], R @ Bm[:, 1], R @ Bm[:, 2]; k = (base @ R - c0) @ Bm
    nl = Bm[:, 2] @ R.T; out = np.full(len(X), np.nan)
    def upd(i, vg, o):
        t = (np.array(tuple(vg)) - o) @ nl
        if not (out[i] >= t): out[i] = t
    def by_intersect(face, idx):                                # face.Surface ya lleva la Placement de la forma
        S = face.Surface
        for i in idx:
            o = (c0 + X[i] * Bm[:, 0] + Y[i] * Bm[:, 1]) @ R.T - base
            try: pts = S.intersect(Part.Line(App.Vector(*o), App.Vector(*(o + nl))))[0]
            except Exception: continue
            for p in pts:
                vg = App.Vector(p.X, p.Y, p.Z)
                if face.isInside(vg, 1e-6, True): upd(i, vg, o)
    for face in faces:
        S = face.Surface
        if not (newton and type(S).__name__ == "BSplineSurface"):
            by_intersect(face, range(len(X))); continue
        u0, u1, v0, v1 = face.ParameterRange; nu = nv = 80
        us, vs = np.linspace(u0, u1, nu), np.linspace(v0, v1, nv)
        G = np.array([[tuple(S.value(u, v)) for v in vs] for u in us]).reshape(-1, 3)
        q = np.c_[G @ a1 + k[0], G @ a2 + k[1]]; tree = cKDTree(q)
        UV = np.array([(u, v) for u in us for v in vs]); tg = G @ an + k[2]
        fail = []
        _, J8 = tree.query(np.c_[X, Y], k=8)
        for i in range(len(X)):
            o = (c0 + X[i] * Bm[:, 0] + Y[i] * Bm[:, 1]) @ R.T - base; found = False
            for j in sorted(J8[i], key=lambda j: -tg[j])[:3]:           # varios arranques, primero los más altos (la recta
                u, v = UV[j]; ok = False                                # puede cortar la cara más de una vez: vale la cima)
                for _ in range(12):
                    P = np.array(tuple(S.value(u, v))); Su = np.array(tuple(S.getDN(u, v, 1, 0))); Sv = np.array(tuple(S.getDN(u, v, 0, 1)))
                    f = np.array([P @ a1 + k[0] - X[i], P @ a2 + k[1] - Y[i]])
                    if abs(f).max() < 1e-9: ok = True; break
                    Jm = np.array([[Su @ a1, Sv @ a1], [Su @ a2, Sv @ a2]])
                    try: d = np.linalg.solve(Jm, -f)
                    except np.linalg.LinAlgError: break
                    u, v = u + d[0], v + d[1]
                    if S.isUPeriodic(): u = u0 + (u - u0) % (u1 - u0)
                    if not (u0 - 1e-9 <= u <= u1 + 1e-9 and v0 - 1e-9 <= v <= v1 + 1e-9): break
                if ok and face.isInside(App.Vector(*P), 1e-6, True): upd(i, App.Vector(*P), o); found = True
            if not found: fail.append(i)
        # sin solución de Newton: la recta no corta la cara (fuera de su huella) o rejilla insuficiente → intersect
        # (solo los puntos dentro de la huella de la rejilla uv; fuera, NaN)
        if fail:
            from shapely.geometry import MultiPoint, Point
            hull = MultiPoint([tuple(x) for x in q]).convex_hull
            by_intersect(face, [i for i in fail if hull.distance(Point(X[i], Y[i])) < 0.05])
    return out


def biharmonic_fill(Z, known):
    """rellena los nodos NO conocidos de una rejilla con la extensión biarmónica de los conocidos (mínimo de Σ(ΔZ)², Laplaciano de
    5 puntos): suave (C1) y sin escalones → la B-spline interpolada por la rejilla no oscila ni se pliega."""
    import scipy.sparse as sp, scipy.sparse.linalg as spl
    nx, ny = Z.shape; idx = np.arange(nx * ny).reshape(nx, ny); rows, cols, vals = [], [], []
    for i in range(nx):
        for j in range(ny):
            nb = [idx[i + a, j + b] for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) if 0 <= i + a < nx and 0 <= j + b < ny]
            r = i * ny + j; rows += [r] * (len(nb) + 1); cols += [idx[i, j]] + nb; vals += [-float(len(nb))] + [1.0] * len(nb)
    L = sp.csr_matrix((vals, (rows, cols)), shape=(nx * ny, nx * ny)); A = (L.T @ L).tocsr()
    k = np.asarray(known, bool).ravel(); u = ~k; z = np.where(k, np.nan_to_num(Z.ravel()), 0.0)
    if u.any(): z[u] = spl.spsolve(A[u][:, u].tocsc(), -(A[u][:, k] @ z[k]))
    return z.reshape(nx, ny)


def fill_nearest(Z):
    """rellena los NaN de una rejilla 2D con el valor válido más cercano (extensión de la cima fuera del domo)."""
    from scipy import ndimage
    bad = ~np.isfinite(Z)
    if not bad.any(): return Z
    idx = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True)
    return Z[tuple(idx)]


class TipInsertField(TipField):
    """Inserto con la HUELLA RECONSTRUIDA en cada talla (post) sobre el domo deformado (plantilla = domo SIN huella; datos de la
    huella aprobada en pp_huella). El domo, los flancos y la base siguen el mismo mapa que el asiento de la Tip (encaje intacto).
    - Patrón = trazos aprobados (B-splines exactos del plano del inserto) con una SEMEJANZA S_k de centro CP → M(CP):
        k_fit = mayor k con S_k(H) ⊂ M(H)  (H = envolvente convexa de los trazos; M = mapa del plano del inserto) → 1 en s = 1,
                el patrón crece con la yema sin deformarse;
        k_min = max(ancho_min / W_T, sep_min / G_T)  (imprimibilidad: trazos y huecos nunca por debajo de lo pedido);
        k = max(k_fit, k_min). Si k > k_fit el patrón no cabe → se RECORTA con M(H): extremos cortados redondeados (apertura
        r = 0.45·ancho) y se quitan los trozos más estrechos que ancho_min o más cortos que ~2.5 anchos.
    - Tapa plana de la cúspide del domo medio pisada (resto < CAP_MIN = astilla): el trazo la cubre si respeta sep_min; si no, se
      aparta de ella (queda libre, como en la pieza aprobada).
    - Cima = domo deformado + k_h·H sobre la rejilla S_k(rejilla aprobada) (sub-rectángulo que cubre M(H) ⊕ MARGEN), k_h =
      max(k, alto_min / H_T). Domo medido (Newton, exacto) solo en M(H) ⊕ MARGEN con pendiente ≤ PENDIENTE_MAX; fuera, relleno
      biarmónico (sin escalones ni acantilados → la B-spline no oscila); H = cima aprobada − domo extendido por el MISMO
      procedimiento → en s = 1 la cima es la aprobada. Si la interpolación por cuerdas se pliega → parametrización uniforme.
    - Cada trazo = prisma ∥ n desde t = TPAD·min(1, s_tipW) hasta la cima (= Pad UpToFace de la plantilla) ∪ domo.
    p: s_tipH, s_tipW, dL_tip, huella_ancho_min, huella_sep_min, huella_alto_min."""
    R_OPEN, R_CLOSE, A_MIN, CAP_MIN = 0.3, 0.1, 2.5, 0.15                 # CAP_MIN: resto de tapa que se trata como astilla (la aprobada deja 0.369; apartar el trazo de 0.16–0.19 borraría el gancho central en s 0.7)
    CAP_CLEAR = 0.05                                          # apartar el trazo de la tapa: holgura mínima (el trazo se parte, no desaparece)

    HUELLAS = ("dactilar", "estrella", "corazon", "arana")     # dactilar = pp_huella (aprobada); resto = pp_huella_<nombre> (huella_figuras.py)

    def _hd(self):
        """datos de la huella elegida. Figuras con VARIANTES (niveles de detalle, de completa a mínima): la más detallada que, a la escala
        k = max(k_fit, k_min), cabe en la ZONA de la yema M(envolvente aprobada de la dactilar) → la figura no se recorta salvo que ni la
        mínima quepa (el mapa encoge todas las figuras igual: k_fit no depende del tamaño; lo que cambia es k_min y el sitio libre).
        Dactilar: un solo nivel (recorte contra su propia envolvente, como en la v08)."""
        if getattr(self, "_hdc", None) is not None: return self._hdc
        import importlib
        from types import SimpleNamespace
        h = self.p.get("huella", "dactilar")
        if h not in self.HUELLAS: raise ValueError(f"huella desconocida: {h}")
        mod = importlib.import_module("pp_huella" if h == "dactilar" else f"pp_huella_{h}")
        vs = getattr(mod, "VARIANTES", None)
        if not vs:
            self._hdc = mod; return mod
        import pp_huella as HD0
        from shapely.geometry import Polygon
        w_min = self.p.get("huella_ancho_min", 0.8); g_min = self.p.get("huella_sep_min", 0.5); i = len(vs) - 1
        Zm = self._region(HD0.HULL)
        for j, v in enumerate(vs):
            k_fit, _, c1 = self._kfit(v["HULL"], v["CP"]); k = max(k_fit, w_min / v["W_T"], g_min / v["G_T"])
            if Polygon(c1 + k * (np.array(v["HULL"]) - np.array(v["CP"]))).difference(Zm).area < 1e-6: i = j; break
        base = {k: getattr(mod, k) for k in ("TPAD", "GX0", "GY0", "GS", "NX", "NY", "MARGEN", "PENDIENTE_MAX", "H")}
        self._hdc = SimpleNamespace(**base, **vs[i], VARIANTE=i, NVAR=len(vs), ZONA=HD0.HULL)
        return self._hdc

    def _region(self, hull):
        """M(envolvente) en el plano del inserto de esta talla"""
        from shapely.geometry import Polygon
        hd = self._dense(np.array(hull)); return Polygon(np.c_[self.mapxy(hd[:, 0], hd[:, 1])]).buffer(0)

    def _kfit(self, hull, cp):
        """mayor k con S_k(H) ⊂ M(H) (H = envolvente de los trazos, centro cp → M(cp)) → (k_fit, M(H), M(cp))"""
        from shapely.geometry import Polygon
        cp = np.array(cp); hull = np.array(hull); hd = self._dense(hull)
        Hm = Polygon(np.c_[self.mapxy(hd[:, 0], hd[:, 1])]).buffer(0)
        c1 = np.array([float(v[0]) for v in self.mapxy(cp[:1], cp[1:2])])
        fits = lambda k: Polygon(c1 + k * (hull - cp)).difference(Hm).area < 1e-7
        lo, hi = 0.0, 4.0
        for _ in range(48):
            m = 0.5 * (lo + hi); lo, hi = (m, hi) if fits(m) else (lo, m)
        return round(lo, 6), Hm, c1

    def _dense(self, Q, step=0.2):
        Q = np.asarray(Q, float); out = []
        for a, b in zip(Q, np.roll(Q, -1, axis=0)):
            n = max(1, int(np.ceil(np.linalg.norm(b - a) / step))); out += [a + (b - a) * i / n for i in range(n)]
        return np.array(out)

    def _to_local(self, x, y, t):
        x, y, t = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(t, float))
        P = self.c0 + x[..., None] * self.Bm[:, 0] + y[..., None] * self.Bm[:, 1] + t[..., None] * self.Bm[:, 2]
        return P @ self.R.T - self.base

    def _curve(self, P2, st, t):
        L = self._to_local(P2[:, 0], P2[:, 1], t)
        c = Part.BSplineCurve()
        c.buildFromPolesMultsKnots([App.Vector(*v) for v in L], st["mults"], st["knots"], st["periodic"], st["deg"])
        return c

    def _loop(self, Q2, t, step=0.12):
        """B-spline periódico por el contorno de un trozo recortado: remuestreo cada `step`, suavizado gaussiano periódico (quita los
        picos de la apertura) y comprobación de que el lazo no se corta (si no, más suavizado)."""
        from shapely.geometry import Polygon
        from scipy.ndimage import gaussian_filter1d
        Q2 = np.asarray(Q2, float)
        seg = np.linalg.norm(np.diff(np.vstack([Q2, Q2[:1]]), axis=0), axis=1); s = np.r_[0, np.cumsum(seg)]; Qc = np.vstack([Q2, Q2[:1]])
        u = np.linspace(0, s[-1], max(24, int(s[-1] / step)) + 1)[:-1]; Q = np.c_[np.interp(u, s, Qc[:, 0]), np.interp(u, s, Qc[:, 1])]
        for sig in (1.0, 2.0, 3.0):
            Qs = gaussian_filter1d(Q, sig, axis=0, mode="wrap")
            L = self._to_local(Qs[:, 0], Qs[:, 1], t)
            c = Part.BSplineCurve(); c.interpolate([App.Vector(*v) for v in L], PeriodicFlag=True)
            D = ((np.array([tuple(v) for v in c.toShape().discretize(Distance=0.02)]) + self.base) @ self.R - self.c0) @ self.Bm[:, :2]
            if Polygon(D).is_valid: return c
        return c

    def cap_polygon(self, sol):
        """huella de la tapa de la cúspide del domo (la cara que no es domo ni base), o None"""
        from shapely.geometry import Polygon
        bf = self.base_face(sol); dome = max(sol.Faces, key=lambda f: f.Area)
        caps = [f for f in sol.Faces if not f.isSame(bf) and not f.isSame(dome)]
        if not caps: return None
        X = lambda P: ((np.asarray(P) + self.base) @ self.R - self.c0) @ self.Bm
        return Polygon(X([tuple(v) for v in caps[0].OuterWire.discretize(Distance=0.02)])[:, :2]).buffer(0)

    def base_face(self, sol):
        X = lambda P: ((np.asarray(P) + self.base) @ self.R - self.c0) @ self.Bm
        return min(sol.Faces, key=lambda f: X([tuple(v) for v in f.tessellate(0.3)[0]])[:, 2].max())

    def dome_grid(self, sol, XY, shape, region):
        """altura del domo en los nodos XY (N×2, rejilla regular de forma `shape`) dentro de region ⊕ MARGEN (resto NaN: fuera de la
        huella la recta ∥ n no corta) y la máscara de los nodos válidos (medidos y con pendiente ≤ PENDIENTE_MAX)"""
        HD = self._hd()
        from shapely.geometry import Point
        from shapely.prepared import prep
        zp = prep(region.buffer(HD.MARGEN)); bf = self.base_face(sol)
        mask = np.array([zp.contains(Point(x, y)) for x, y in XY])
        D = np.full(len(XY), np.nan)
        if mask.any():
            D[mask] = face_heights([f for f in sol.Faces if not f.isSame(bf)], XY[mask, 0], XY[mask, 1], self.R, self.base, self.c0, self.Bm)
        mask &= np.isfinite(D)
        # acantilados (pared casi vertical del domo, p. ej. la cara proximal junto al cubo): fuera de la máscara → la cima no
        # oscila (el relleno biarmónico los cruza suave); bajo los trazos aprobados la pendiente es ≤ 1.2
        D = D.reshape(shape); mask = mask.reshape(shape)
        XYg = XY.reshape(shape + (2,)); dx = float(XYg[1, 0, 0] - XYg[0, 0, 0]); dy = float(XYg[0, 1, 1] - XYg[0, 0, 1])
        gxD, gyD = np.gradient(np.where(mask, D, np.nan), dx, dy); sl = np.hypot(gxD, gyD)
        mask &= np.isfinite(sl) & (np.nan_to_num(sl, nan=1e9) <= HD.PENDIENTE_MAX)
        return D, mask

    def _folded(self, cs, n=120):
        """¿la cima interpolada se pliega en el plano del inserto? (jacobiano de (x, y) respecto a (u, v) con signo variable)"""
        u0, u1, v0, v1 = cs.bounds(); us = np.linspace(u0, u1, n); vs = np.linspace(v0, v1, n)
        P = np.array([[tuple(cs.value(u, v)) for v in vs] for u in us])
        Q = ((P + self.base) @ self.R - self.c0) @ self.Bm[:, :2]
        xu = np.diff(Q, axis=0)[:, :-1]; xv = np.diff(Q, axis=1)[:-1]
        det = xu[..., 0] * xv[..., 1] - xu[..., 1] * xv[..., 0]
        return not (np.all(det > 0) or np.all(det < 0))

    def _exact_poly(self, d):
        from shapely.geometry import Polygon
        P2, st = d; c = Part.BSplineCurve()
        c.buildFromPolesMultsKnots([App.Vector(x, y, 0) for x, y in P2], st["mults"], st["knots"], st["periodic"], st["deg"])
        return Polygon([(v.x, v.y) for v in c.toShape().discretize(Distance=0.03)]).buffer(0)

    def layout(self, sol=None):
        """escala del patrón y trozos de trazo (2D) para esta talla → (k, k_fit, k_h, c1, [(tipo, datos)], info)"""
        HD = self._hd()
        from shapely.geometry import Polygon
        from shapely.ops import unary_union
        p = self.p
        w_min = p.get("huella_ancho_min", 0.8); g_min = p.get("huella_sep_min", 0.5); h_min = p.get("huella_alto_min", HD.H_T)
        cp = np.array(HD.CP); k_fit, Hm, c1 = self._kfit(HD.HULL, HD.CP)
        if hasattr(HD, "ZONA"): Hm = self._region(HD.ZONA)              # figuras: recorte (si acaso) contra la zona de la yema
        S = lambda Q, k: c1 + k * (np.asarray(Q, float) - cp)
        k_min = max(w_min / HD.W_T, g_min / HD.G_T)
        k = max(k_fit, k_min); k_h = max(k, h_min / HD.H_T)
        pieces, n_cut, n_drop = [], 0, 0
        w = k * HD.W_T
        for st in HD.STROKES:
            P2 = S(np.array(st["poles"]), k)
            c2 = Part.BSplineCurve(); c2.buildFromPolesMultsKnots([App.Vector(x, y, 0) for x, y in P2], st["mults"], st["knots"], st["periodic"], st["deg"])
            T = Polygon([(v.x, v.y) for v in c2.toShape().discretize(Distance=0.05)]).buffer(0)
            if T.difference(Hm).area < 1e-3:
                pieces.append(("exact", (P2, st))); continue
            n_cut += 1; r = self.R_OPEN * w
            Cc = T.intersection(Hm).buffer(-r, 32).buffer(r, 32).buffer(self.R_CLOSE, 32).buffer(-self.R_CLOSE, 32)
            for g in getattr(Cc, "geoms", [Cc]):
                if g.is_empty or g.geom_type != "Polygon": continue
                if g.area < self.A_MIN * w * w or g.buffer(-0.49 * w_min).is_empty: n_drop += 1; continue
                pieces.append(("poly", np.array(g.exterior.coords)[:-1]))
        cap_note = ""
        if sol is not None:                                # tapa de la cúspide medio pisada → resto diminuto (astilla): el trazo la cubre
            cap = self.cap_polygon(sol)
            if cap is not None:
                pol = [Polygon(d).buffer(0) if kd == "poly" else self._exact_poly(d) for kd, d in pieces]
                rem = cap.difference(unary_union(pol)).area
                if 1e-6 < rem < min(self.CAP_MIN, cap.area - 1e-6):
                    i = int(np.argmax([q.intersection(cap).area for q in pol]))
                    newp = pol[i].union(cap.buffer(0.03, 32)).buffer(0.15, 32).buffer(-0.15, 32)
                    if newp.geom_type == "Polygon" and all(newp.distance(q) >= 0.98 * g_min for j, q in enumerate(pol) if j != i):
                        pieces[i] = ("poly", np.array(newp.exterior.coords)[:-1]); cap_note = f", tapa de la cúspide cubierta (resto {rem:.3f} mm²)"
                    else:                                  # cubrirla acercaría el trazo al vecino → apartarlo de la tapa
                        r = self.R_OPEN * w
                        cut = pol[i].difference(cap.buffer(self.CAP_CLEAR, 32)).buffer(-r, 32).buffer(r, 32).buffer(self.R_CLOSE, 32).buffer(-self.R_CLOSE, 32)
                        new = [g for g in getattr(cut, "geoms", [cut]) if g.geom_type == "Polygon" and not g.is_empty
                               and g.area >= self.A_MIN * w * w and not g.buffer(-0.49 * w_min).is_empty]
                        pieces = pieces[:i] + [("poly", np.array(g.exterior.coords)[:-1]) for g in new] + pieces[i + 1:]
                        cap_note = f", trazo apartado de la tapa de la cúspide (resto {rem:.3f} mm² → tapa libre)"
        nivel = f" nivel {HD.VARIANTE + 1}/{HD.NVAR}" if hasattr(HD, "VARIANTE") else ""
        info = f"huella {p.get('huella', 'dactilar')}{nivel} k={k:.3f} (cabe {k_fit:.3f}, mín. imprimible {k_min:.3f}), relieve ×{k_h:.3f}, {len(pieces)} trazos ({n_cut} recortados, {n_drop} trozos quitados){cap_note}"
        return k, k_fit, k_h, c1, pieces, info

    def post(self, sol):
        HD = self._hd()
        k, k_fit, k_h, c1, pieces, info = self.layout(sol)
        cp = np.array(HD.CP); S = lambda Q: c1 + k * (np.asarray(Q, float) - cp)
        # cima: rejilla aprobada llevada por S_k (solo el sub-rectángulo que cubre M(H) ⊕ MARGEN: extrapolación corta); altura = domo
        # deformado medido en M(H) ⊕ MARGEN y extendido con el relleno biarmónico + k_h·H (H = cima − domo extendido, de la plantilla)
        from shapely.geometry import Polygon
        Hm = self._region(getattr(HD, "ZONA", HD.HULL))     # figuras: domo medido en toda la zona (los trazos pueden pasar de M(su envolvente))
        gx = HD.GX0 + HD.GS * np.arange(HD.NX); gy = HD.GY0 + HD.GS * np.arange(HD.NY)
        sx = c1[0] + k * (gx - cp[0]); sy = c1[1] + k * (gy - cp[1]); b0x, b0y, b1x, b1y = Hm.buffer(HD.MARGEN + 2 * HD.GS * k).bounds
        ii = np.where((sx >= b0x) & (sx <= b1x))[0]; jj = np.where((sy >= b0y) & (sy <= b1y))[0]
        ii = np.arange(max(0, ii[0] - 1), min(HD.NX, ii[-1] + 2)); jj = np.arange(max(0, jj[0] - 1), min(HD.NY, jj[-1] + 2))
        XX, YY = np.meshgrid(sx[ii], sy[jj], indexing="ij"); XY = np.c_[XX.ravel(), YY.ravel()]
        D, mask = self.dome_grid(sol, XY, XX.shape, Hm)
        Z = biharmonic_fill(D, mask) + k_h * np.array(HD.H)[np.ix_(ii, jj)]
        L = self._to_local(XX, YY, Z)
        cs = Part.BSplineSurface(); cs.interpolate([[App.Vector(*L[a, b]) for b in range(L.shape[1])] for a in range(L.shape[0])])
        fold = self._folded(cs)
        if fold:                                                              # reserva: parametrización uniforme (grafo puro)
            cs = Part.BSplineSurface(); cs.interpolate([[float(z) for z in row] for row in Z], float(XX[0, 0]), float(XX[1, 0] - XX[0, 0]), float(YY[0, 0]), float(YY[0, 1] - YY[0, 0]))
            M4 = App.Matrix(); A3 = self.R @ self.Bm; t3 = self.R @ self.c0 - self.base      # (x, y, t) → coords locales
            M4.A11, M4.A12, M4.A13, M4.A14 = A3[0, 0], A3[0, 1], A3[0, 2], t3[0]
            M4.A21, M4.A22, M4.A23, M4.A24 = A3[1, 0], A3[1, 1], A3[1, 2], t3[1]
            M4.A31, M4.A32, M4.A33, M4.A34 = A3[2, 0], A3[2, 1], A3[2, 2], t3[2]
            cs.transform(M4)
        tl = HD.TPAD * min(1.0, self.p["s_tipW"]); nl = self.Bm[:, 2] @ self.R.T; zt = float(Z.max()) + 1.0
        slab = Part.Face(cs).extrude(App.Vector(*(-nl * (zt - tl + 2.0))))
        if slab.Volume < 0: slab.reverse()
        tools = []
        for kind, data in pieces:
            c = self._curve(data[0], data[1], tl) if kind == "exact" else self._loop(data, tl)
            pr = Part.Face(Part.Wire([c.toShape()])).extrude(App.Vector(*(nl * (zt - tl))))
            if pr.Volume < 0: pr.reverse()                                    # croquis en sentido horario → prisma invertido
            tz = pr.common(slab)
            if tz.Solids: tools.append(tz.Solids[0])
        try: out = sol.fuse(tools) if tools else sol
        except Exception: out = None
        if out is None or len(out.Solids) != 1:                               # reserva: de uno en uno
            out = sol
            for tz in tools: out = out.fuse(tz)
        if len(out.Solids) == 1: out = out.Solids[0]
        self.info = info + (" | cima con parametrización uniforme" if fold else "") + ("" if len(tools) == len(pieces) else f" ¡{len(pieces) - len(tools)} trazos sin sólido!")
        return out


# ------------------------------------------------------------------------------------------------ campo del Ring
class RingField:
    """Campo del Ring (barra fija) en SU marco (W,H,F globales del archivo original = coords de los croquis de build_ring; ejes
    comunes a todas las piezas; base = Placement del Body). s = (q − J4)·uL, uL = dirección J4 → centro del aro (= `aro_dir` de la
    hoja: eje de la falange proximal; el lazo va inclinado 26° respecto a ella).
    - BANDA (s ≥ s1): radial elíptica respecto al eje del lazo (CEN, N; x = palmar D, y = H) que conserva la pared:
      (dD_aro, dH_aro por lado, como el hueco = falange + 2·h_aro) + traslación dL_aro a lo largo de uL (posición en la falange).
    - OJOS J1 (±H) y J4 (−H) con sus cabezas y la lente (s ≤ s0): herrajes RÍGIDOS: traslación en H por lado, +dH_IF (+H) y
      −dH_IF (−H) → caras interiores = H_J1_ringP/M_in, H_J4_ring_in (siguen a la IF, apilados J1/J4 con huelgo fijo).
    - POSTES y ARCO (s0 < s < s1): mezcla smooth_ramp (lineal con esquinas C3) de los dos movimientos (los postes y el arco se
      estiran/acortan); en H el lado (side) es ±1 exacto para |H − Hm| ≥ 9.2 (ojos, postes) y lineal en medio (el arco dorsal se
      estira con la IF). Tubos (postes, arco, cabezas) = superficies periódicas en el núcleo (wrap_periodic).
    p: dH_aro, dD_aro, dL_aro, dH_IF."""
    exact_rigid = True
    edge_tol = 1e-4                                           # arco/postes: costuras de barras LSQ fusionadas (contornos que cierran a ~1e-5)
    wrap_periodic = True                                      # postes/arco/cabezas: tubos periódicos "desenrollados" → costura exacta
    J4 = np.array([-23.592, 0.0, 12.774]); CEN = np.array([-22.540333, -1.0, -11.250001])
    D = np.array([0.8792049, 0.0, 0.4764438]); N = np.array([-0.4764438, 0.0, 0.8792049])
    aD, aH = 11.01, 11.36                                    # semiejes del hueco nominal (22.02 × 22.72)
    s0, s1, rc = 2.0, 13.0, 2.0                               # ojos rígidos hasta s0; banda desde s1; esquinas C3 de la rampa
    Hm, hH, hc = -0.3955, 9.2, 3.0                            # centro en H entre las caras interiores de los ojos J1; side ±1 en |ΔH| ≥ 9.2

    def __init__(self, R, p, base=(0, 0, 0)):
        self.R = np.asarray(R); self.p = p; self.base = np.asarray(base, float)
        u = self.CEN - self.J4; u[1] = 0.0; self.uL = u / np.linalg.norm(u)

    def _q(self, P): return (np.asarray(P, float) + self.base) @ self.R

    def _side(self, H): return 2.0 * smooth_ramp(H - self.Hm, -self.hH, self.hH, self.hc) - 1.0

    def _w(self, s): return smooth_ramp(s, self.s0, self.s1, self.rc)

    def __call__(self, P):
        q = self._q(P); p = self.p; Hv = np.array([0.0, 1.0, 0.0])
        s = (q - self.J4) @ self.uL
        x = (q - self.CEN) @ self.D; y = q[:, 1] - self.CEN[1]
        xD, xH = x / self.aD, y / self.aH; r = np.hypot(xD, xH); rho = (r ** 8 + 0.7 ** 8) ** (1 / 8)   # ≈ r en la banda (r ≥ 1):
        band = (p["dD_aro"] * xD / rho)[:, None] * self.D + (p["dH_aro"] * xH / rho)[:, None] * Hv + p["dL_aro"] * self.uL   # hueco exacto
        eye = (p["dH_IF"] * self._side(q[:, 1]))[:, None] * Hv
        w = self._w(s)[:, None]
        return ((1 - w) * eye + w * band) @ self.R.T

    def zones(self, P):
        q = self._q(P); s = (q - self.J4) @ self.uL; dh = q[:, 1] - self.Hm
        rig = s <= self.s0 - 0.3
        return np.where(rig & (dh >= self.hH + 0.3), 1, np.where(rig & (dh <= -(self.hH + 0.3)), 2, 0))

    def motion(self, z):
        t = np.array([0.0, (1.0 if z == 1 else -1.0) * self.p["dH_IF"], 0.0]) @ self.R.T
        return (np.eye(3), t)
