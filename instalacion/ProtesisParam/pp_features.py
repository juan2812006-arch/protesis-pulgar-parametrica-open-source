"""ProtesisParam — nodos paramétricos (FeaturePython) para FreeCAD 1.1.

WarpBase: BaseFeature orgánica de un Body = PLANTILLA nominal (forma congelada, coords locales del Body) deformada por zonas
según parámetros ligados con expresiones a la hoja `Derivados`. Conserva la topología de la plantilla (mismas caras/aristas) y
aplica los redondeos de la base por índice de arista de la plantilla (sin referencias topológicas frágiles).
Salidas de solo lectura: RadioUsado, DesplPastilla (para anclar croquis con expresiones), Estado.
"""
import json
import numpy as np
import FreeCAD as App
import pp_warp as W

FIELDS = {"cup": (W.CupField, ["dW_cup", "dH_cup", "dW_IF", "dH_IF", "dL_cup", "dHJ2P", "dHJ2M"]),
          "link": (W.LinkField, ["dW_cup", "dH_cup", "dW_IF", "dH_IF", "dL_cup", "dW_arco"]),
          "tip": (W.TipShellField, ["s_tipH", "s_tipW", "dL_tip"]),
          "tipins": (W.TipField, ["s_tipH", "s_tipW", "dL_tip"]),                      # v04: plantilla con la huella deformada
          "ring": (W.RingField, ["dH_aro", "dD_aro", "dL_aro", "dH_IF"]),
          "tipins2": (W.TipInsertField, ["s_tipH", "s_tipW", "dL_tip",                 # v05: domo deformado + huella reconstruida
                                         "huella_ancho_min", "huella_sep_min", "huella_alto_min"])}
RO = 1  # Prop_ReadOnly


class WarpBase:
    def __init__(self, obj, kind):
        obj.Proxy = self
        cls, params = FIELDS[kind]
        obj.addProperty("App::PropertyString", "Tipo", "Deformacion", "Campo de deformación (cup, ring, link, tip, insert)").Tipo = kind
        obj.addProperty("Part::PropertyPartShape", "Plantilla", "Deformacion", "Forma nominal congelada (coords locales del Body)")
        obj.addProperty("App::PropertyFloatList", "Marco", "Deformacion", "Matriz 3×3 (columnas W,H,F) del marco del dedo")
        obj.addProperty("App::PropertyVector", "BaseBody", "Deformacion", "Traslación coords locales del Body → globales")
        obj.addProperty("App::PropertyVector", "PuntoPastilla", "Deformacion", "Punto (W,H,F) global cuyo desplazamiento se publica")
        obj.addProperty("App::PropertyFloat", "TolFinal", "Deformacion", "Tolerancia final del sólido (mm)").TolFinal = 2e-3
        obj.addProperty("App::PropertyFloat", "TramoMax", "Deformacion", "Refinado de nudos: tramo máximo (mm)").TramoMax = 0.6
        for p in params:
            obj.addProperty("App::PropertyFloat", p, "Parametros", "Ligado a Derivados." + p)
        obj.addProperty("App::PropertyIntegerList", "AristasRedondeo", "Redondeo", "Aristas de la PLANTILLA (índice 1…) a redondear")
        obj.addProperty("App::PropertyFloatList", "RadiosRedondeo", "Redondeo", "Radios a probar en orden").RadiosRedondeo = [0.5, 0.4, 0.3]
        obj.addProperty("App::PropertyString", "GruposRedondeo", "Redondeo", "JSON [[[aristas de la plantilla], [radios]], …]: redondeos seguidos (tras AristasRedondeo)")
        obj.addProperty("App::PropertyFloat", "RadioUsado", "Salidas", "Radio de redondeo aplicado (0 = no se pudo)", RO)
        obj.addProperty("App::PropertyVector", "DesplPastilla", "Salidas", "Desplazamiento (W,H,F) en PuntoPastilla", RO)
        obj.addProperty("App::PropertyString", "Estado", "Salidas", "Resultado de la última deformación", RO)

    def execute(self, obj):
        cls, params = FIELDS[obj.Tipo]
        R = np.array(obj.Marco, float).reshape(3, 3)
        base = np.array(tuple(obj.BaseBody), float)
        prm = {k: float(getattr(obj, k)) for k in params}
        prm["ver"] = int(getattr(obj, "VersionCampo", 1))                  # v2 (v07): cambios de campo opcionales (p. ej. 7.6d)
        prm["huella"] = str(getattr(obj, "Huella", "dactilar"))            # v09: figura de la huella del inserto (tipins2)
        fld = cls(R, prm, base=base)
        sol, err, ok = W.warp_shape(obj.Plantilla, fld, tol=obj.TolFinal, hmax=obj.TramoMax)
        if sol is None or not sol.isValid():
            obj.Estado = "ERROR: la deformación no produce un sólido válido (talla fuera del rango del método)"
            raise RuntimeError(obj.Estado)
        r = 0.0
        if obj.AristasRedondeo:
            sol, rr = W.fillet_template_edges(sol, list(obj.AristasRedondeo), tuple(obj.RadiosRedondeo))
            r = rr or 0.0
        extra = ""
        if getattr(obj, "GruposRedondeo", ""):
            sol, used = W.fillet_groups(sol, [(g[0], g[1]) for g in json.loads(obj.GruposRedondeo)])
            extra = f" | redondeos {used}" + (" ¡ALGUNO NO SE PUDO!" if None in used else "")
        if hasattr(fld, "post"): sol = fld.post(sol)                       # p. ej. asiento del inserto reconstruido (Tip)
        sol, extra2 = cut_rotated_tool(obj, sol); extra += extra2             # 7.6c: rebaje de un tope (herramienta girada)
        q = np.array(tuple(obj.PuntoPastilla), float)
        if np.linalg.norm(q) > 0:
            pl = q @ R.T - base
            obj.DesplPastilla = App.Vector(*(fld(pl[None, :])[0] @ R))
        obj.RadioUsado = r
        obj.Estado = f"OK: {len(sol.Faces)} caras, ajuste máx {err:.1e} mm, redondeo r={r}" + extra + (f" | {fld.info}" if hasattr(fld, "info") else "")
        obj.Shape = sol

    def onDocumentRestored(self, obj):
        obj.Proxy = self

    def dumps(self):
        return None

    def loads(self, state):
        return None


def add_tool_props(obj):
    """7.6c — recorte opcional con una HERRAMIENTA girada alrededor de un eje (coords locales del Body): rebaje de un tope cuando la pieza
    que apoya en él gira con su campo (p. ej. la placa J3 del Link gira 5.71°/mm de dW_arco alrededor de J3)."""
    for n, t, d in (("Herramienta", "Part::PropertyPartShape", "Sólido a restar (pose nominal del tope, coords locales del Body)"),
                    ("EjePunto", "App::PropertyVector", "Punto del eje de giro (local)"), ("EjeDir", "App::PropertyVector", "Dirección del eje (local)"),
                    ("GiroHerramienta", "App::PropertyFloat", "Giro (grados) ligado a Derivados; ≤ GiroMinimo → no se recorta"),
                    ("GiroMinimo", "App::PropertyFloat", "Giro por debajo del cual no se recorta (evita cortes rasantes)")):
        if not hasattr(obj, n): obj.addProperty(t, n, "Herramienta", d)


def cut_rotated_tool(obj, sol):
    if not hasattr(obj, "Herramienta") or obj.Herramienta.isNull(): return sol, ""
    g = float(obj.GiroHerramienta) - float(obj.GiroMinimo)
    if g <= 1e-6: return sol, f" | herramienta: sin recorte (giro {float(obj.GiroHerramienta):.2f}°)"
    tool = obj.Herramienta.copy(); tool.rotate(obj.EjePunto, obj.EjeDir, g)
    v0 = sol.Volume; cut = sol.cut(tool)
    if len(cut.Solids) != 1 or not cut.isValid():
        obj.Estado = f"ERROR: el recorte de la herramienta (giro {g:.2f}°) no deja un sólido válido"; raise RuntimeError(obj.Estado)
    return cut.Solids[0], f" | herramienta girada {g:.2f}° (quita {v0 - cut.Solids[0].Volume:.3f} mm³)"


class ViewProviderWarpBase:
    def __init__(self, vobj):
        vobj.Proxy = self

    def getIcon(self):
        return ""

    def attach(self, vobj):
        self.Object = vobj.Object

    def dumps(self):
        return None

    def loads(self, state):
        return None


def make_warp_base(doc, name, kind, template, R, base, placement):
    o = doc.addObject("Part::FeaturePython", name)
    WarpBase(o, kind)
    if App.GuiUp:
        ViewProviderWarpBase(o.ViewObject)
    o.Plantilla = template
    o.Marco = [float(x) for x in np.asarray(R).reshape(-1)]
    o.BaseBody = App.Vector(*base)
    o.Placement = placement
    return o
