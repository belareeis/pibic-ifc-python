"""
COMPARAR: confere a saida do extrator com o gabarito de cada modelo.

Le   saidas/<modelo>_extraido.json  (feito por extrator.py)
     modelos/<modelo>_gabarito.json (feito pelo gerador, ou derivado do arquivo no modelo D)
Grava resultados/validacao.csv e resultados/validacao.md (a Tabela 3 do artigo)

Modelos sem gabarito (ex.: o modelo real do Revit) recebem so as conferencias internas:
diametro (atributo x geometria x nome) e comprimento (BarLength x curva).

Uso:  python extracao/comparar.py        (rode antes: python extracao/extrator.py)
"""
import csv
import json
from pathlib import Path

import numpy as np

RAIZ = Path(__file__).resolve().parent.parent
SAIDAS = RAIZ / "saidas"
MODELOS = RAIZ / "modelos"
RESULTADOS = RAIZ / "resultados"


def carregar(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def comprimento_estribo_gabarito(gt):
    if "comprimento_estribo_mm" in gt:                                   # modelo D
        return gt["comprimento_estribo_mm"]
    ls = [b["comprimento_mm"] for b in gt.get("barras", []) if b.get("papel") == "ESTRIBO"]
    return float(np.mean(ls)) if ls else None


def comparar(ext, gt):
    re_, rg = ext["resumo"], gt["resumo"]
    trans = [b for b in ext["barras"] if b["categoria"] == "estribo_transversal"]
    pos_ext = sorted(b["posicao_no_eixo_mm"] for b in trans)
    pos_gab = sorted(gt["estribos_x_mm"])

    out = {
        "modelo": ext["modelo"],
        "barras": f"{re_['total_barras']}/{rg['total_barras']}",
        "estribos": f"{re_['n_estribos']}/{rg['n_estribos']}",
        "diametro_mm": re_["diametros_estribo_mm"],
        "espacamentos_mm": re_["espacamentos_distintos_mm"],
    }
    ok_barras = re_["total_barras"] == rg["total_barras"]
    ok_est = re_["n_estribos"] == rg["n_estribos"]
    ok_diam = [round(x, 2) for x in re_["diametros_estribo_mm"]] == [round(rg["diametro_estribo_mm"], 2)]
    ok_esp = re_["espacamentos_distintos_mm"] == sorted(int(round(x)) for x in rg["espacamentos_distintos_mm"])

    out["erro_comprimento_total_pct"] = round((re_["comprimento_total_aco_m"] - rg["comprimento_total_aco_m"])
                                              / rg["comprimento_total_aco_m"] * 100, 3)
    Lg = comprimento_estribo_gabarito(gt)
    Le = float(np.mean([b["comprimento_mm"] for b in trans])) if trans else None
    out["erro_comprimento_estribo_pct"] = round((Le - Lg) / Lg * 100, 3) if (Lg and Le) else None

    if len(pos_ext) == len(pos_gab):
        dif = np.array(pos_ext) - np.array(pos_gab)
        out["deslocamento_posicao_mm"] = round(float(dif.mean()), 2)
        out["erro_posicao_apos_deslocamento_mm"] = round(float(np.abs(dif - dif.mean()).max()), 3)
        ok_pos = out["erro_posicao_apos_deslocamento_mm"] <= 1.0
    else:
        out["deslocamento_posicao_mm"] = out["erro_posicao_apos_deslocamento_mm"] = None
        ok_pos = False
    out["coincide"] = bool(ok_barras and ok_est and ok_diam and ok_esp and ok_pos)
    return out


def conferencia_interna(ext):
    c = ext["conferencias"]
    return {
        "modelo": ext["modelo"],
        "diametro_atributo_vs_geometria": f"{c['diametro_atributo_vs_geometria']['ok_5pct']}/{c['diametro_atributo_vs_geometria']['n']}",
        "diametro_vs_nome": f"{c['diametro_vs_nome']['ok_0_5mm']}/{c['diametro_vs_nome']['n']}",
        "comprimento_atributo_vs_curva": f"{c['comprimento_atributo_vs_curva']['ok_2pct']}/{c['comprimento_atributo_vs_curva']['n']}",
        "erro_medio_comprimento_pct": c["comprimento_atributo_vs_curva"]["erro_medio_pct"],
        "erro_max_comprimento_pct": c["comprimento_atributo_vs_curva"]["erro_max_abs_pct"],
    }


def main():
    RESULTADOS.mkdir(exist_ok=True)
    com_gab, sem_gab = [], []
    for arq in sorted(SAIDAS.glob("*_extraido.json")):
        ext = carregar(arq)
        g = MODELOS / f"{ext['modelo']}_gabarito.json"
        (com_gab if g.exists() else sem_gab).append(comparar(ext, carregar(g)) if g.exists() else conferencia_interna(ext))

    print("\nVALIDACAO CONTRA O GABARITO")
    print(f"{'modelo':<34}{'barras':>8}{'estribos':>10}{'diam(mm)':>10}{'esp(mm)':>14}{'erro L tot%':>12}{'erro L estr%':>13}{'desloc(mm)':>11}{'resid(mm)':>10}  coincide")
    for r in com_gab:
        print(f"{r['modelo']:<34}{r['barras']:>8}{r['estribos']:>10}{str(r['diametro_mm']):>10}{str(r['espacamentos_mm']):>14}"
              f"{r['erro_comprimento_total_pct']:>12}{str(r['erro_comprimento_estribo_pct']):>13}{str(r['deslocamento_posicao_mm']):>11}"
              f"{str(r['erro_posicao_apos_deslocamento_mm']):>10}  {'SIM' if r['coincide'] else 'NAO'}")
    n_ok = sum(r["coincide"] for r in com_gab)
    print(f"\n{n_ok}/{len(com_gab)} modelos com gabarito coincidem.")

    if sem_gab:
        print("\nSEM GABARITO (so conferencias internas)")
        for r in sem_gab:
            print(f"  {r['modelo']}: diametro atributo x geometria {r['diametro_atributo_vs_geometria']} | "
                  f"diametro x nome {r['diametro_vs_nome']} | BarLength x curva {r['comprimento_atributo_vs_curva']} "
                  f"(erro medio {r['erro_medio_comprimento_pct']}%, max {r['erro_max_comprimento_pct']}%)")

    if com_gab:
        with open(RESULTADOS / "validacao.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(com_gab[0].keys()), delimiter=";")
            w.writeheader()
            w.writerows(com_gab)
        linhas = ["| Modelo | Barras | Estribos | Diametro (mm) | Espacamentos (mm) | Erro do comprimento total (%) | Deslocamento de posicao (mm) | Coincide |",
                  "|---|---|---|---|---|---|---|---|"]
        for r in com_gab:
            linhas.append(f"| {r['modelo']} | {r['barras']} | {r['estribos']} | {r['diametro_mm']} | {r['espacamentos_mm']} | "
                          f"{r['erro_comprimento_total_pct']} | {r['deslocamento_posicao_mm']} | {'Sim' if r['coincide'] else 'Nao'} |")
        (RESULTADOS / "validacao.md").write_text("\n".join(linhas) + "\n", encoding="utf-8")
        print(f"\nGravados: {RESULTADOS / 'validacao.csv'} e validacao.md")


if __name__ == "__main__":
    main()