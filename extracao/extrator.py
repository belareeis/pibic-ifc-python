"""
EXTRATOR de dados de armaduras de modelos IFC (IFC2X3 e IFC4)

O que ele faz, para cada arquivo .ifc:
  1. acha as armaduras (instancias de IfcReinforcingBar e elementos tipados por IfcReinforcingBarType)
  2. converte as unidades do arquivo para milimetros
  3. obtem diametro (atributo da barra -> atributo do tipo -> geometria) e confere com a geometria e com o nome
  4. calcula o comprimento pela curva da barra (retas, arcos, ganchos) e compara com o atributo BarLength
  5. acha o eixo da viga (pelo concreto; se nao houver, pela caixa das armaduras)
  6. classifica cada barra (papel IFC -> laco fechado na geometria) e separa estribos transversais,
     estribos em outro plano e alcas de icamento (laco fechado que sai do concreto)
  7. agrupa os estribos em familias (mesmo diametro e comprimento) e calcula as posicoes e os espacamentos
  8. grava um JSON em saidas/<modelo>_extraido.json

Uso:
    python extracao/extrator.py                 # todos os .ifc da pasta modelos/
    python extracao/extrator.py caminho.ifc     # um arquivo
Precisa de: pip install ifcopenshell numpy
"""
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import ifcopenshell
import ifcopenshell.geom
import ifcopenshell.util.element as E
import ifcopenshell.util.unit as U

RAIZ = Path(__file__).resolve().parent.parent
PASTA_MODELOS = RAIZ / "modelos"
PASTA_SAIDAS = RAIZ / "saidas"

CONF = ifcopenshell.geom.settings()
CONF.set("use-world-coords", True)          # geometria ja posicionada no mundo

PAPEIS_ESTRIBO = {"LIGATURE", "STIRRUP", "SHEAR", "RING"}
PAPEIS_PRINCIPAL = {"MAIN"}
RE_NOME = re.compile(r"(\d+(?:[.,]\d+)?)\s*(CA-?\s?\d{2}[AB]?)", re.I)   # ex.: "20 CA-50"
EIXOS = "XYZ"


# ============================================================ 1. curvas e comprimento
def _arco_3_pontos(a, b, c):
    """Comprimento do arco que passa por a, b, c (b = ponto intermediario)."""
    a, b, c = (np.array(p, dtype=float) for p in (a, b, c))
    ab, ac = b - a, c - a
    n = np.cross(ab, ac)
    n2 = float(np.dot(n, n))
    if n2 < 1e-12:                                   # pontos colineares
        return float(np.linalg.norm(c - a))
    centro = a + (np.dot(ac, ac) * np.cross(n, ab) + np.dot(ab, ab) * np.cross(ac, n)) / (2 * n2)
    r = float(np.linalg.norm(a - centro))

    def ang(p, q):
        cs = np.dot(p - centro, q - centro) / (r * r)
        return math.acos(max(-1.0, min(1.0, cs)))

    return r * (ang(a, b) + ang(b, c))


def comprimento_curva(c, k_ang):
    """Comprimento de uma curva IFC, nas unidades do projeto. k_ang converte angulos para radianos."""
    if c.is_a("IfcPolyline"):
        p = [pt.Coordinates for pt in c.Points]
        return sum(math.dist(p[i], p[i + 1]) for i in range(len(p) - 1))
    if c.is_a("IfcCompositeCurve"):                  # Revit
        return sum(comprimento_curva(s.ParentCurve, k_ang) for s in c.Segments)
    if c.is_a("IfcTrimmedCurve"):                    # arco de circulo (Revit)
        base = c.BasisCurve
        if not base.is_a("IfcCircle"):
            raise NotImplementedError("curva aparada sobre " + base.is_a())
        t1 = [x for x in c.Trim1 if not x.is_a("IfcCartesianPoint")]
        t2 = [x for x in c.Trim2 if not x.is_a("IfcCartesianPoint")]
        if not (t1 and t2):
            raise NotImplementedError("arco aparado por pontos")
        a1, a2 = t1[0].wrappedValue * k_ang, t2[0].wrappedValue * k_ang
        delta = (a2 - a1) if c.SenseAgreement else (a1 - a2)
        return base.Radius * (delta % (2 * math.pi))
    if c.is_a("IfcIndexedPolyCurve"):                # gerador e buildingSMART
        pts = [tuple(p) + (0.0,) * (3 - len(p)) for p in c.Points.CoordList]
        if not c.Segments:
            return sum(math.dist(pts[i], pts[i + 1]) for i in range(len(pts) - 1))
        total = 0.0
        for s in c.Segments:
            idx = [i - 1 for i in s[0]]
            if s.is_a("IfcLineIndex"):
                total += sum(math.dist(pts[idx[i]], pts[idx[i + 1]]) for i in range(len(idx) - 1))
            else:
                total += _arco_3_pontos(pts[idx[0]], pts[idx[1]], pts[idx[2]])
        return total
    raise NotImplementedError(c.is_a())


# ============================================================ 2. geometria e dados da barra
def item_solido(e):
    """Primeiro item da geometria; se for mapeado, segue ate a forma original."""
    if e.Representation is None:
        return None
    for rep in e.Representation.Representations:
        for it in rep.Items:
            if it.is_a("IfcMappedItem"):
                it = it.MappingSource.MappedRepresentation.Items[0]
            return it
    return None


def caixa_mundo(e):
    """Caixa envolvente (min, max) em mm no sistema global (a malha sai em metros)."""
    v = np.array(ifcopenshell.geom.create_shape(CONF, e).geometry.verts).reshape(-1, 3) * 1000.0
    return v.min(axis=0), v.max(axis=0)


def achar_armaduras(modelo):
    achados = {}
    for b in modelo.by_type("IfcReinforcingBar"):
        achados[b.id()] = b
    for e in modelo.by_type("IfcElement"):           # proxies tipados por IfcReinforcingBarType (IFC4)
        if e.id() in achados:
            continue
        t = E.get_type(e)
        if t is not None and t.is_a("IfcReinforcingBarType"):
            achados[e.id()] = e
    return list(achados.values())


def diametro_camadas(e, K):
    """(diametro em mm, fonte). Tenta atributo da barra, atributo do tipo, geometria."""
    d = getattr(e, "NominalDiameter", None)
    if d:
        return d * K, "atributo da barra"
    t = E.get_type(e)
    if t is not None and getattr(t, "NominalDiameter", None):
        return t.NominalDiameter * K, "atributo do tipo"
    it = item_solido(e)
    if it is not None and it.is_a("IfcSweptDiskSolid"):
        return 2 * it.Radius * K, "geometria (2 x raio do disco)"
    return None, "nao encontrado"


def diametro_geometria(e, K):
    it = item_solido(e)
    return 2 * it.Radius * K if it is not None and it.is_a("IfcSweptDiskSolid") else None


def dados_do_nome(e):
    """(diametro mm, aco) lidos do nome/ObjectType, ex.: 'Barra do vergalhao:20 CA-50'."""
    texto = " ".join(x for x in (getattr(e, "ObjectType", None), e.Name) if x)
    m = RE_NOME.search(texto)
    if not m:
        return None, None
    return float(m.group(1).replace(",", ".")), m.group(2).upper().replace(" ", "")


def papel_ifc(e):
    """Papel declarado: PredefinedType (IFC4), BarRole (IFC2X3) ou o do tipo. None se nao definido."""
    v = getattr(e, "PredefinedType", None)
    if v in (None, "NOTDEFINED", "USERDEFINED"):
        v = getattr(e, "BarRole", None)
    if v in (None, "NOTDEFINED", "USERDEFINED"):
        t = E.get_type(e)
        v = getattr(t, "PredefinedType", None) if t is not None else None
    return None if v in (None, "NOTDEFINED", "USERDEFINED") else v


# ============================================================ 3. concreto e eixo da viga
def achar_concreto(modelo, ids_armadura):
    """Elemento de concreto: IfcBeam; senao o maior proxy/membro que nao e armadura. -> (elem, min, max, fonte)"""
    candidatos, fonte = modelo.by_type("IfcBeam"), "IfcBeam"
    if not candidatos:
        candidatos = [e for cls in ("IfcMember", "IfcBuildingElementProxy") for e in modelo.by_type(cls)
                      if e.id() not in ids_armadura and e.Representation is not None]
        fonte = "elemento sem classe de viga (proxy/membro)"
    melhor = None
    for e in candidatos:
        try:
            lo, hi = caixa_mundo(e)
        except Exception:
            continue
        vol = float(np.prod(hi - lo))
        if melhor is None or vol > melhor[0]:
            melhor = (vol, e, lo, hi)
    return (melhor[1], melhor[2], melhor[3], fonte) if melhor else None


# ============================================================ 4. analise de um modelo
def analisar_modelo(caminho):
    modelo = ifcopenshell.open(str(caminho))
    K = U.calculate_unit_scale(modelo) * 1000.0                  # unidade do projeto -> mm
    k_ang = U.calculate_unit_scale(modelo, "PLANEANGLEUNIT")     # angulo do projeto -> radianos
    avisos = []
    if abs(K - 1.0) > 1e-9:
        avisos.append(f"Unidade de comprimento do arquivo nao e mm (fator {K:g} para mm); valores convertidos.")

    armaduras = achar_armaduras(modelo)
    ids_arm = {e.id() for e in armaduras}
    n_instancias = len(modelo.by_type("IfcReinforcingBar"))
    if len(armaduras) != n_instancias:
        avisos.append(f"{len(armaduras) - n_instancias} armaduras nao sao IfcReinforcingBar (achadas pelo tipo).")

    # grupos (conjuntos de barras, ex.: 'rebar set' do Revit)
    grupo_de = {}
    for g in modelo.by_type("IfcGroup"):
        membros = [r for rel in g.IsGroupedBy for r in rel.RelatedObjects]
        for r in membros:
            grupo_de[r.id()] = (g.GlobalId, len(membros))

    # ---- geometria de cada barra
    regs = []
    for e in armaduras:
        lo, hi = caixa_mundo(e)
        d, fonte_d = diametro_camadas(e, K)
        d_geo = diametro_geometria(e, K)
        d_nome, aco_nome = dados_do_nome(e)
        try:
            L = comprimento_curva(item_solido(e).Directrix, k_ang) * K
        except (NotImplementedError, AttributeError):
            L = None
        L_attr = getattr(e, "BarLength", None)
        if L_attr is None:
            t = E.get_type(e)
            L_attr = getattr(t, "BarLength", None) if t is not None else None
        aco = getattr(e, "SteelGrade", None) or getattr(e, "Steelgrade", None) or aco_nome
        regs.append(dict(e=e, lo=lo, hi=hi, d=d, fonte_d=fonte_d, d_geo=d_geo, d_nome=d_nome, aco=aco,
                         L=L, L_attr=L_attr * K if L_attr else None))

    # ---- eixo da viga
    concreto = achar_concreto(modelo, ids_arm)
    if concreto:
        _, clo, chi, fonte_eixo = concreto
        viga_fonte = fonte_eixo
    else:
        clo = np.min([r["lo"] for r in regs], axis=0)
        chi = np.max([r["hi"] for r in regs], axis=0)
        viga_fonte = "caixa das armaduras (sem elemento de concreto)"
        avisos.append("Modelo sem elemento de concreto: eixo da viga deduzido pela caixa das armaduras.")
    ext_v = chi - clo
    eixo = int(np.argmax(ext_v))
    if concreto and concreto[3] != "IfcBeam":
        avisos.append(f"Sem IfcBeam: concreto lido de '{concreto[0].is_a()}' ({concreto[0].Name}).")

    # ---- classificacao
    for r in regs:
        d = r["d"] or r["d_geo"] or 0.0
        ext = r["hi"] - r["lo"]
        ordem = np.sort(ext)[::-1]
        plana = bool(ordem[2] <= 3.0 * d + 1.0)
        a, b = ordem[0] - d, ordem[1] - d
        R = (r["L"] / (2 * (a + b))) if (r["L"] and a + b > 0) else None
        fechado = bool(plana and b >= 3 * d and R is not None and 0.85 <= R <= 1.35)
        normal = int(np.argmin(ext)) if plana else None
        papel = papel_ifc(r["e"])
        if papel in PAPEIS_ESTRIBO:
            eh_estribo, por = True, "papel IFC"
        elif papel is not None:
            eh_estribo, por = False, "papel IFC"
        else:
            eh_estribo, por = fechado, "geometria (laco fechado)"
        fora = float(max(np.max(r["hi"] - chi), np.max(clo - r["lo"]), 0.0))      # quanto sai do concreto (mm)
        if eh_estribo and fechado and fora > max(50.0, 3 * d):
            cat = "alca_de_icamento"                # laco fechado que sai do concreto
        elif eh_estribo and normal == eixo:
            cat = "estribo_transversal"
        elif eh_estribo:
            cat = "estribo_outro_plano"
        else:
            cat = "outra"
        r.update(plana=plana, fechado=fechado, normal=normal, papel=papel, categoria=cat, classificado_por=por, fora=fora,
                 pos=float((r["lo"][eixo] + r["hi"][eixo]) / 2))

    # ---- familias de estribos transversais e espacamentos
    trans = [r for r in regs if r["categoria"] == "estribo_transversal"]
    fam = defaultdict(list)
    for r in trans:
        fam[(round(r["d"] or 0, 1), round(r["L"] or 0))].append(r)
    familias, esp_todos = [], Counter()
    for (d, L), rs in sorted(fam.items()):
        pos = sorted(r["pos"] for r in rs)
        difs = [round(y - x) for x, y in zip(pos, pos[1:])]
        coinc = sum(1 for x, y in zip(pos, pos[1:]) if y - x < 1.0)
        cont = Counter(x for x in difs if x >= 1)
        esp_todos.update(cont)
        familias.append(dict(diametro_mm=d, comprimento_mm=L, n=len(rs), n_coincidentes=coinc,
                             primeira_posicao_mm=round(pos[0], 1), ultima_posicao_mm=round(pos[-1], 1),
                             espacamentos_mm={str(k): v for k, v in sorted(cont.items())}))

    # ---- conferencias cruzadas
    c_diam = [(r["d"], r["d_geo"]) for r in regs if r["fonte_d"] != "geometria (2 x raio do disco)" and r["d"] and r["d_geo"]]
    c_nome = [(r["d"], r["d_nome"]) for r in regs if r["d"] and r["d_nome"]]
    c_len = [(r["L"], r["L_attr"]) for r in regs if r["L"] and r["L_attr"]]
    conf = {
        "diametro_atributo_vs_geometria": {"n": len(c_diam), "ok_5pct": sum(abs(a - b) <= 0.05 * b for a, b in c_diam)},
        "diametro_vs_nome": {"n": len(c_nome), "ok_0_5mm": sum(abs(a - b) <= 0.5 for a, b in c_nome)},
        "comprimento_atributo_vs_curva": {
            "n": len(c_len), "ok_2pct": sum(abs(a - b) <= 0.02 * a for a, b in c_len),
            "erro_medio_pct": round(float(np.mean([(b - a) / a * 100 for a, b in c_len])), 3) if c_len else None,
            "erro_max_abs_pct": round(float(max(abs(b - a) / a * 100 for a, b in c_len)), 3) if c_len else None},
    }
    if c_diam and conf["diametro_atributo_vs_geometria"]["ok_5pct"] < len(c_diam):
        avisos.append("Diametro do atributo diverge da geometria em algumas barras.")
    sem_papel = sum(1 for r in regs if r["papel"] is None)
    if sem_papel:
        avisos.append(f"{sem_papel} de {len(regs)} barras sem papel definido (BarRole/PredefinedType): classificadas pela geometria.")
    sem_aco = sum(1 for r in regs if not (getattr(r["e"], "SteelGrade", None) or getattr(r["e"], "Steelgrade", None)))
    if sem_aco and any(r["aco"] for r in regs):
        avisos.append(f"{sem_aco} barras sem SteelGrade: aco lido do nome.")
    if any(r["L_attr"] is None for r in regs):
        avisos.append("Algumas barras sem BarLength: comprimento so pela curva.")

    # ---- saida
    est = [r for r in regs if r["categoria"] == "estribo_transversal"]
    diams_est = sorted({round(r["d"], 2) for r in est if r["d"]})
    L_total = sum(r["L"] for r in regs if r["L"])
    peso = sum(math.pi * r["d"] ** 2 / 4 * r["L"] * 7.85e-6 for r in regs if r["d"] and r["L"])
    resumo = {
        "total_barras": len(regs),
        "n_estribos": len(est),
        "n_estribos_outro_plano": sum(r["categoria"] == "estribo_outro_plano" for r in regs),
        "n_alcas_icamento": sum(r["categoria"] == "alca_de_icamento" for r in regs),
        "n_outras_barras": sum(r["categoria"] == "outra" for r in regs),
        "diametros_estribo_mm": diams_est,
        "espacamentos_distintos_mm": sorted(int(k) for k in esp_todos),
        "comprimento_total_aco_m": round(L_total / 1000, 3),
        "peso_total_kg": round(peso, 2),
        "diametros_todas_as_barras_mm": {str(k): v for k, v in sorted(Counter(round(r["d"], 2) for r in regs if r["d"]).items())},
    }
    if len(diams_est) == 1:
        resumo["diametro_estribo_mm"] = diams_est[0]
    return {
        "modelo": Path(caminho).stem, "schema": modelo.schema, "unidades": "mm",
        "fator_unidade_do_arquivo_para_mm": K,
        "eixo_da_viga": EIXOS[eixo],
        "viga": {"comprimento_mm": round(float(ext_v[eixo]), 1),
                 "dimensoes_transversais_mm": [round(float(x), 1) for i, x in enumerate(ext_v) if i != eixo],
                 "fonte": viga_fonte},
        "convencao_de_posicao": "centro da caixa envolvente da barra, ao longo do eixo da viga",
        "resumo": resumo,
        "familias_de_estribos": familias,
        "grupos": {"n": len({g for g, _ in grupo_de.values()}),
                   "tamanhos": dict(sorted(Counter(n for _, n in {v for v in grupo_de.values()}).items()))},
        "conferencias": conf,
        "avisos": avisos,
        "barras": [{
            "id": r["e"].id(), "global_id": r["e"].GlobalId, "nome": r["e"].Name,
            "categoria": r["categoria"], "classificado_por": r["classificado_por"], "papel_ifc": r["papel"],
            "diametro_mm": round(r["d"], 3) if r["d"] else None, "diametro_fonte": r["fonte_d"],
            "aco": r["aco"],
            "comprimento_mm": round(r["L"], 3) if r["L"] else None,
            "comprimento_atributo_mm": round(r["L_attr"], 3) if r["L_attr"] else None,
            "posicao_no_eixo_mm": round(r["pos"], 2),
            "plano_normal": EIXOS[r["normal"]] if r["normal"] is not None else None,
            "laco_fechado": r["fechado"],
            "fora_do_concreto_mm": round(r["fora"], 1),
            "grupo": grupo_de.get(r["e"].id(), (None, None))[0],
        } for r in regs],
    }


# ============================================================ 5. execucao
def imprimir_resumo(res):
    r = res["resumo"]
    print(f"\n=== {res['modelo']}  ({res['schema']}, fator p/ mm = {res['fator_unidade_do_arquivo_para_mm']:g})")
    print(f"  eixo da viga: {res['eixo_da_viga']} | vao: {res['viga']['comprimento_mm']:.0f} mm | concreto: {res['viga']['fonte']}")
    print(f"  barras: {r['total_barras']} | estribos transversais: {r['n_estribos']} | estribos em outro plano: "
          f"{r['n_estribos_outro_plano']} | alcas de icamento: {r['n_alcas_icamento']} | outras: {r['n_outras_barras']}")
    print(f"  diametros dos estribos: {r['diametros_estribo_mm']} mm | espacamentos: {r['espacamentos_distintos_mm']} mm")
    print(f"  aco total: {r['comprimento_total_aco_m']} m | {r['peso_total_kg']} kg")
    for f in res["familias_de_estribos"]:
        print(f"    familia O{f['diametro_mm']:g} L={f['comprimento_mm']} mm: {f['n']} estribos, espacamentos {f['espacamentos_mm']}"
              + (f", {f['n_coincidentes']} coincidentes" if f["n_coincidentes"] else ""))
    c = res["conferencias"]["comprimento_atributo_vs_curva"]
    if c["n"]:
        print(f"  BarLength vs curva: {c['ok_2pct']}/{c['n']} dentro de 2% (erro medio {c['erro_medio_pct']}%, max {c['erro_max_abs_pct']}%)")
    for a in res["avisos"]:
        print("  ! " + a)


def main(argv):
    alvos = [Path(a) for a in argv[1:]] or sorted(PASTA_MODELOS.glob("*.ifc"))
    PASTA_SAIDAS.mkdir(exist_ok=True)
    for ifc in alvos:
        res = analisar_modelo(ifc)
        saida = PASTA_SAIDAS / f"{ifc.stem}_extraido.json"
        saida.write_text(json.dumps(res, ensure_ascii=False, indent=2, default=float), encoding="utf-8")
        imprimir_resumo(res)
    print(f"\nJSON gravados em {PASTA_SAIDAS}")


if __name__ == "__main__":
    main(sys.argv)