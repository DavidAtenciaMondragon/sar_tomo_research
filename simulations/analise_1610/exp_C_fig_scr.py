"""Figuras del Exp. C: SCR en el voxel del blanco frente a la incidencia y al error angular.

Lee io/analise_1610/expC/expC_scr_imagen.csv (escrito por exp_C_brewster.py), de modo que las
figuras se rehacen sin repetir la simulacion. Las familias se rotulan como en la tesis:
F1 = familia helicoidal (helice girada), F2 = familia de incidencia constante.
Figuras: C_scr_incidencia_rugosa, C_scr_incidencia_lisa, C_scr_error_angular
Uso: python exp_C_fig_scr.py
"""
import os
import pandas as pd
import matplotlib.pyplot as plt

from bisar import config, em, plotting as P

NAME = "expC"
p = config.load(NAME)
out = config.outdir(NAME)
csv = os.path.join(out, "expC_scr_imagen.csv")
if not os.path.exists(csv):  # con BISAR_IO redirigido (figuras_tese.py) se leen los CSV versionados
    csv = os.path.join(config.SIM, "io", "analise_1610", NAME, "expC_scr_imagen.csv")
ds = pd.read_csv(csv)
eps = {k: em.eps_complex(v["eps_r"]) for k, v in p["suelos"].items()}
thB = {k: em.pseudo_brewster_deg(e)[0] for k, e in eps.items()}
sh_ref = p["rugosidad"]["sigma_h"]
FAM = {"F1": "Familia helicoidal", "F2": "Familia de incidencia constante"}

# --- Fig. 8 SCR vs incidencia y error angular (S1, rugosidad moderada y superficie lisa)
for surf, sh in [("rugosa", sh_ref), ("lisa", 0.0)]:
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.4), sharey="row")
    for j, fam in enumerate(["F1", "F2"]):
        for i, pol in enumerate(["TM", "TE"]):
            a = axs[i, j]
            d = ds[(ds.suelo == "S1") & (ds.familia == fam) & (ds.pol == pol) & (ds.sigma_h == sh)
                   & ds.tipo.isin(["fuera", "pB"])].sort_values("theta_c")
            for (ch, dphi), col, lab in [(("mono", 0), P.C["mono"], "Mono"), (("bi", 90), P.SERIES[6], "Bi 90°"),
                                         (("bi", 135), P.SERIES[3], "Bi 135°"), (("bi", 180), P.C["bi"], "Bi 180° (Ref1)"),
                                         (("fus", 135), P.C["fus"], "Mono+Bi 135°")]:
                dd = d[(d.canal == ch) & (d.dphi == dphi)]
                a.plot(dd.theta_c, dd.SCR_img_dB, color=col, marker="o", ms=3.5, label=lab)
            a.axvline(thB["S1"], color=P.C["s8"], lw=0.8, ls="--")
            a.set_title(f"{FAM[fam]} | {pol}")
            a.set_xlabel("incidencia central $\\theta_c$ [°]")
            if j == 0:
                a.set_ylabel("SCR en imagen [dB]")
    axs[0, 0].legend(fontsize=7, ncol=2)
    fig.suptitle(f"Exp. C: SCR en el voxel del blanco (S1, superficie {surf}"
                 f"{'' if sh == 0 else f', s = {sh*100:g} cm'}); linea roja: pseudo-Brewster", y=1.0)
    fig.tight_layout()
    P.save(fig, f"C_scr_incidencia_{surf}", out)

# --- SCR vs error angular (zoom) para la familia de incidencia constante, TM y TE, rugosa
fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.4), sharey=True)
for a, pol in zip(axs, ["TM", "TE"]):
    d = ds[(ds.suelo == "S1") & (ds.familia == "F2") & (ds.pol == pol) & (ds.tipo == "pB") & (ds.sigma_h == sh_ref)]
    for (ch, dphi), col, lab in [(("mono", 0), P.C["mono"], "Mono"), (("bi", 135), P.SERIES[3], "Bi 135°"),
                                 (("bi", 180), P.C["bi"], "Bi 180° (Ref1)"), (("fus", 135), P.C["fus"], "Mono+Bi 135°")]:
        dd = d[(d.canal == ch) & (d.dphi == dphi)].sort_values("err_deg")
        a.plot(dd.err_deg, dd.SCR_img_dB, color=col, marker="o", ms=3.5, label=lab)
    a.set_xlabel("error de incidencia respecto a $\\theta_{pB}$ [°]")
    a.set_title(f"{FAM['F2']} en $\\theta_{{pB}}$, S1, s = 2 cm, {pol}")
axs[0].set_ylabel("SCR en imagen [dB]")
axs[0].legend(fontsize=7)
P.save(fig, "C_scr_error_angular", out)

