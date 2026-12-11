"""Controles de las metricas de H1 (orientaciones del 26/11, §3.7).

El ISLR/PSLR/contraste de psf_metrics excluye el lobulo principal de CADA imagen (elipsoide de
sus primeros nulos).  Como la fusion ensancha el lobulo, parte de su ganancia podria venir de
una region excluida mayor.  Este script recalcula, para el blanco en el eje:
  propio     metricas con la region de cada imagen (las de la tesis)
  comun      misma region fisica en las tres imagenes: el elipsoide de primeros nulos de fusN
  E_fuera    energia fuera de un elipsoide fijo (semiejes r_h, r_h, r_z) / energia total [dB]
  mono_apod  mono con la resolucion horizontal igualada a la de fusN (media incoherente de
             la intensidad sobre una celda gaussiana), con ambas regiones
Configuraciones: dphi constante 45/90/105/135 (kappa 1) y la trayectoria seleccionada
(dphi = 105 +- 45 grados, kappa 0,85).
Salida: io/analise_1610/expB/expB_controles.csv y doc/tabla_controles_H1.tex
"""
import os
import numpy as np
import pandas as pd
from scipy import ndimage, optimize

from bisar import config, geometry, imaging, metrics, runner, scene

DB = metrics.DB
p = config.load("expB")
out = config.outdir("expB")
DOC = os.path.join(os.path.dirname(config.SIM), "doc")
sysm = scene.System(p)
t, Ptx = geometry.tx_trajectory(p)
M = len(Ptx)
T = t[-1] - t[0]
rg = p["rejilla_psf"]
tgt = np.array(p["blancos"]["centro"])
g = imaging.Grid.around(tgt, rg["hx"], rg["dx"], rg["z_lo"], rg["z_hi"], rg["dz"])
X, Y, Z = np.meshgrid(g.x, g.y, g.z, indexing="ij")
R_H, R_Z = 0.5, 1.5  # elipsoide fijo para la energia fuera [m]
odd = (np.arange(M) % 2 == 1).astype(float)

s_m, _ = scene.target_echo(sysm, Ptx, Ptx, tgt)
I_m = g.cube(runner.bp(sysm, Ptx, Ptx, s_m, g.vox))
I_mo = runner.bp(sysm, Ptx, Ptx, s_m, g.vox, odd)


def region(I):
    """Elipsoide de primeros nulos centrado en el pico (como psf_metrics)."""
    A = np.abs(I)
    ix, iy, iz = np.unravel_index(np.argmax(A), A.shape)
    sem = []
    for ax, prof, ii in [(g.x, A[:, iy, iz], ix), (g.y, A[ix, :, iz], iy), (g.z, A[ix, iy, :], iz)]:
        l, r, _, _ = metrics.first_nulls_1d(ax, prof, ii)
        sem.append(max(min(l, r), ax[1] - ax[0]))
    c = (g.x[ix], g.y[iy], g.z[iz])
    E = ((X - c[0]) / sem[0]) ** 2 + ((Y - c[1]) / sem[1]) ** 2 + ((Z - c[2]) / sem[2]) ** 2 <= 1
    return E, sem


def lobes(I, E):
    P = np.abs(I) ** 2
    pk, side = P.max(), P[~E]
    return {"PSLR_dB": DB(side.max() / pk), "ISLR_dB": DB(side.sum() / P[E].sum()),
            "contrast_dB": DB(pk / side.mean())}


E_fix = ((X - tgt[0]) / R_H) ** 2 + ((Y - tgt[1]) / R_H) ** 2 + ((Z - tgt[2]) / R_Z) ** 2 <= 1


def e_out(I):
    P = np.abs(I) ** 2
    return DB(P[~E_fix].sum() / P.sum())


def fwhm_x(I):
    A = np.abs(I)
    ix, iy, iz = np.unravel_index(np.argmax(A), A.shape)
    return metrics.fwhm_1d(g.x, A[:, iy, iz], ix)


def apod(I, s_m):
    """Media incoherente de la intensidad sobre una celda gaussiana horizontal de desvio s_m.
    Una apodizacion compleja isotropa no sirve: el soporte horizontal del mono es un anillo
    delgado (banda de 12 %), y J0 * gaussiana = c J0, de modo que el ancho casi no cambia."""
    s = s_m / rg["dx"]
    return np.sqrt(ndimage.gaussian_filter(np.abs(I) ** 2, (s, s, 0), mode="constant"))


casos = [(f"{d}°", d, 1.0) for d in (45, 90, 105, 135)]
casos.append(("varrida 60°–150°", 105 + 45 * (2 * (t - t[0]) / T - 1), 0.85))
rows = []
for nome, dphi, kap in casos:
    Prx = geometry.rx_from_tx(Ptx, dphi, kap)
    s_b, _ = scene.target_echo(sysm, Ptx, Prx, tgt)
    imgs = runner.four_images(sysm, Ptx, Prx, s_m, s_b, g.vox, I_m.ravel(), I_mo)
    I_f = g.cube(imgs["fusN"])
    wf = fwhm_x(I_f)
    # sigma del gaussiano que iguala la resolucion horizontal del mono a la de fusN
    sig = optimize.brentq(lambda s: np.nan_to_num(fwhm_x(apod(I_m, s)), nan=9.0) - wf, 1e-4, 0.15, xtol=1e-4) if wf > fwhm_x(I_m) else 0.0
    I_a = apod(I_m, sig) if sig > 0 else I_m
    E_f, sem_f = region(I_f)
    for canal, I in [("mono", I_m), ("mono_apod", I_a), ("fusN", I_f)]:
        E_own, sem = region(I)
        r = {"caso": nome, "canal": canal, "fwhm_x": fwhm_x(I), "sigma_apod_m": sig if canal == "mono_apod" else 0.0,
             "nulo_x": sem[0], "nulo_z": sem[2], "E_fuera_dB": e_out(I)}
        r.update({k + "_propio": v for k, v in lobes(I, E_own).items()})
        r.update({k + "_comum": v for k, v in lobes(I, E_f).items()})
        rows.append(r)
    print(nome, f"fwhm fusN {wf:.3f}  sigma {sig:.3f}", flush=True)

d = pd.DataFrame(rows)
d.to_csv(os.path.join(out, "expB_controles.csv"), index=False)
print(d.round(2).to_string())


# ------------------------------------------------------------------ tabla LaTeX (diferencias fusN - referencia)
def f(x, n=1):
    s = f"{x:+.{n}f}"
    if s.startswith("-") and float(s) == 0:
        s = "+" + s[1:]
    return "$" + s.replace(".", ",") + "$"


L = ["% Gerado por simulations/analise_1610/exp_B_controles.py a partir de expB/expB_controles.csv. Nao editar.",
     "\\begin{table}[H]", "\\centering\\small",
     "\\caption{Controles das métricas de H1 para o alvo no eixo: diferença fusão a orçamento constante "
     "$-$ referência [dB]. ``Própria'': cada imagem exclui o seu lóbulo principal (métrica dos Capítulos 7 e 10); "
     "``comum'': as duas imagens excluem a mesma região física, o elipsoide de primeiros nulos da fusão; "
     "$E_{\\text{fora}}$: energia fora de um elipsoide fixo de semieixos "
     + f"${R_H:g}$, ${R_H:g}$ e ${R_Z:g}\\,$m".replace(".", ",") + ". "
     "Referência ``mono'': monoestático; ``mono suav.'': monoestático com a intensidade suavizada horizontalmente até a resolução da fusão. "
     "Valores negativos de ISLR, PSLR e $E_{\\text{fora}}$ e positivos de contraste favorecem a fusão.}",
     "\\label{tab:geo_controles}",
     "\\resizebox{\\textwidth}{!}{\\begin{tabular}{@{}ll|rrr|rrrr@{}}", "\\toprule",
     " & & \\multicolumn{3}{c|}{Região própria} & \\multicolumn{4}{c}{Região comum e raio fixo} \\\\",
     "Separação & Referência & $\\Delta$ISLR & $\\Delta$PSLR & $\\Delta$Contr. & $\\Delta$ISLR & $\\Delta$PSLR & "
     "$\\Delta$Contr. & $\\Delta E_{\\text{fora}}$ \\\\", "\\midrule"]
for k, (nome, _, _) in enumerate(casos):
    c = d[d.caso == nome].drop(columns="caso").set_index("canal")
    for ref, rlab in [("mono", "mono"), ("mono_apod", "mono suav.")]:
        dd = c.loc["fusN"] - c.loc[ref]
        L.append(" & ".join([nome.replace("°", "$^\\circ$") if ref == "mono" else "", rlab,
                             f(dd.ISLR_dB_propio), f(dd.PSLR_dB_propio), f(dd.contrast_dB_propio),
                             f(dd.ISLR_dB_comum), f(dd.PSLR_dB_comum), f(dd.contrast_dB_comum),
                             f(dd.E_fuera_dB)]) + " \\\\")
    if k < len(casos) - 1:
        L.append("\\midrule")
L += ["\\bottomrule", "\\end{tabular}}", "\\end{table}"]
with open(os.path.join(DOC, "tabla_controles_H1.tex"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(L) + "\n")
print("->", os.path.join(DOC, "tabla_controles_H1.tex"))
