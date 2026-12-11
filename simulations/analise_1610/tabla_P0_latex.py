"""Genera doc/tabla_P0.tex: metricas ABSOLUTAS de mono, bi aislado y fusion para los alvos P0.

Orientacoes 03/10, §10: "Tabela comparativa mono versus bi versus fusao para todos os casos P0".
Lee io/analise_1610/expD/expD_objetos.csv (Exp. D, orientacion nominal, Rx TM co-polar) y escribe
una tabla LaTeX en portugues que la tesis incluye con \\input{tabla_P0}.
Fusion = fusion a presupuesto constante (N muestras), como en el resto de la tesis.
Uso: python tabla_P0_latex.py
"""
import os
import pandas as pd

from bisar import config

CSV = os.path.join(config.SIM, "io", "analise_1610", "expD", "expD_objetos.csv")
OUT = os.path.join(os.path.dirname(config.SIM), "doc", "tabla_P0.tex")
ALVOS = [("punto", "Ponto"), ("esfera", "Esfera"), ("cubo", "Cubo"), ("caja", "Caixa"),
         ("cilindro_vertical", "Cilindro vertical")]
DPHI = [90, 135]


def num(x, fmt):
    s = fmt.format(x).replace(".", ",")
    return f"${s}$" if s.startswith("-") else s


d = pd.read_csv(CSV)
L = ["% Gerado por simulations/analise_1610/tabla_P0_latex.py a partir de expD_objetos.csv. Nao editar.",
     "\\begin{longtable}{@{}llrrrrrrr@{}}",
     "\\caption{Métricas absolutas dos casos P0 em orientação nominal (receptor TM co-polar): canal "
     "monoestático, canal biestático isolado e fusão a orçamento constante, para "
     "$\\Delta\\phi=90^\\circ$ e $135^\\circ$.}\\label{tab:app_p0}\\\\",
     "\\toprule",
     "Alvo & Canal & $\\delta_x$ & $\\delta_z$ & $V_{-3}$ & PSLR & ISLR & Contr. & SNR \\\\",
     " & & [m] & [m] & [l] & [dB] & [dB] & [dB] & [dB] \\\\",
     "\\midrule\\endfirsthead",
     "\\toprule",
     "Alvo & Canal & $\\delta_x$ & $\\delta_z$ & $V_{-3}$ & PSLR & ISLR & Contr. & SNR \\\\",
     "\\midrule\\endhead",
     "\\bottomrule\\endfoot"]
for k, (obj, nome) in enumerate(ALVOS):
    x = d[d.objeto == obj]
    linhas = [("Monoestático", x[(x.canal == "mono") & (x.dphi == DPHI[0])].iloc[0])]
    for dp in DPHI:
        linhas.append((f"Biestático ${dp}^\\circ$", x[(x.canal == "bi") & (x.dphi == dp)].iloc[0]))
        linhas.append((f"Fusão ${dp}^\\circ$", x[(x.canal == "fusN") & (x.dphi == dp)].iloc[0]))
    for i, (canal, r) in enumerate(linhas):
        cel = [nome if i == 0 else "", canal, num(r.fwhm_x, "{:.3f}"), num(r.fwhm_z, "{:.2f}"),
               num(1000 * r.vol3dB_m3, "{:.1f}"), num(r.PSLR_dB, "{:.1f}"), num(r.ISLR_dB, "{:.1f}"),
               num(r.contrast_dB, "{:.1f}"), num(r.SNR_dB, "{:.1f}")]
        L.append(" & ".join(cel) + " \\\\")
    if k < len(ALVOS) - 1:
        L.append("\\midrule")
L.append("\\end{longtable}")
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(L) + "\n")
print("->", OUT)
