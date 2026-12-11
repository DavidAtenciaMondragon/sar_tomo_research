"""Genera las tablas del Monte Carlo en SO(3) de la tesis (Cap. 8) desde expE*/expE_resumen.csv.

  doc/tabla_mc_tm.tex  receptor TM co-polar (Exp. E)        -> \\input{tabla_mc_tm}
  doc/tabla_mc_al.tex  receptor alineado (Exp. E2)          -> \\input{tabla_mc_al}
Mediana de (fusion a presupuesto constante - mono) y probabilidad de mejora; potencia media del bi
relativa al mono. En negrita, la mayor mediana de Delta contraste de cada alvo.
Uso: python tabla_MC_latex.py [carpeta_io]   (por defecto io/analise_1610)
"""
import os
import sys
import pandas as pd

from bisar import config

IO = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(config.SIM, "io", "analise_1610")
DOC = os.path.join(os.path.dirname(config.SIM), "doc")
NOMES = {"cubo": "cubo", "caja": "caixa", "cilindro": "cilindro", "tubo": "tubo"}
MET = [("SNR_dB", "{:+.1f}"), ("contrast_dB", "{:+.1f}"), ("PSLR_dB", "{:+.2f}"), ("vol3dB_m3", "{:+.1f}")]


def m(x, fmt):
    s = fmt.format(x)
    if s.startswith("-") and float(s) == 0:  # evita "-0,0"
        s = "+" + s[1:]
    return "$" + s.replace(".", ",") + "$"


def pct(x):
    return f"${100 * x:.0f}\\,\\%$"


def tabela(exp, caption, label):
    d = pd.read_csv(os.path.join(IO, exp, "expE_resumen.csv"))
    pw = d[d.metrica == "potencia_media_bi_vs_mono_dB"]
    f = d[d.canal == "fusN"]
    N = sorted(f.N.unique())
    L = [f"% Gerado por simulations/analise_1610/tabla_MC_latex.py a partir de {exp}/expE_resumen.csv. Nao editar.",
         "\\begin{table}[H]", "\\centering\\small", f"\\caption{{{caption}}}", f"\\label{{{label}}}",
         "\\resizebox{\\textwidth}{!}{\\begin{tabular}{@{}lrr|rrrrrrrr@{}}", "\\toprule",
         "Alvo & $\\Delta\\phi$ & $\\bar P_{bi}/\\bar P_{mono}$ & \\multicolumn{2}{c}{$\\Delta$SNR [dB]} & "
         "\\multicolumn{2}{c}{$\\Delta$Contr. [dB]} & \\multicolumn{2}{c}{$\\Delta$PSLR [dB]} & "
         "\\multicolumn{2}{c}{$\\Delta V$ [dB]} \\\\",
         " & & [dB] & med. & $P_{\\text{mel}}$ & med. & $P_{\\text{mel}}$ & med. & $P_{\\text{mel}}$ & med. & "
         "$P_{\\text{mel}}$ \\\\", "\\midrule"]
    objs = [o for o in NOMES if o in set(f.objeto)]
    for k, o in enumerate(objs):
        c = f[(f.objeto == o) & (f.metrica == "contrast_dB")]
        best = c.loc[c.mediana_dif.idxmax(), "dphi"]
        for dphi in sorted(f[f.objeto == o].dphi.unique()):
            p = pw[(pw.objeto == o) & (pw.dphi == dphi)].media_dif.values[0]
            cel = [NOMES[o], f"${dphi}^\\circ$", m(p, "{:+.1f}")]
            for met, fmt in MET:
                r = f[(f.objeto == o) & (f.dphi == dphi) & (f.metrica == met)].iloc[0]
                a, b = m(r.mediana_dif, fmt), pct(r.P_mejora)
                if met == "contrast_dB" and dphi == best:
                    a, b = f"$\\mathbf{{{a[1:-1]}}}$", f"$\\mathbf{{{b[1:-1]}}}$"
                cel += [a, b]
            L.append(" & ".join(cel) + " \\\\")
        if k < len(objs) - 1:
            L.append("\\midrule")
    L += ["\\bottomrule", "\\end{tabular}}", "\\end{table}"]
    return "\n".join(L) + "\n", N


for exp, nome, cap, lab in [
        ("expE", "tabla_mc_tm.tex",
         "Monte Carlo em $SO(3)$ por aquisição com receptor TM co-polar ({n} orientações por alvo): mediana "
         "de (fusão a orçamento constante $-$ monoestático) e probabilidade de melhoria $P_{{\\text{{mel}}}}$. Em "
         "negrito, a separação de maior ganho de contraste de cada alvo.", "tab:alv_mc_tm"),
        ("expE2", "tabla_mc_al.tex",
         "Monte Carlo em $SO(3)$ por aquisição com receptor alinhado de dupla polarização ({n} orientações por "
         "alvo). Em negrito, a separação de maior ganho de contraste de cada alvo.", "tab:alv_mc_al")]:
    d = pd.read_csv(os.path.join(IO, exp, "expE_resumen.csv"))
    ns = sorted(d[d.canal == "fusN"].N.unique())
    n = f"{ns[0]}" if len(ns) == 1 else " a ".join(str(x) for x in (ns[0], ns[-1]))
    txt, _ = tabela(exp, cap.format(n=n), lab)
    with open(os.path.join(DOC, nome), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(txt)
    print("->", os.path.join(DOC, nome), "N =", ns)
