"""Experimento E - resumen estadistico y figura del Monte Carlo en SO(3).

Lee expE_mc_<objeto>.csv (escritos por exp_E_montecarlo.py) y genera expE_resumen.csv (medianas,
IC 95 % bootstrap y probabilidad de mejora) y la figura E_montecarlo / E2_montecarlo_rx_alineado.
Separado de la simulacion para poder rehacer la figura (p. ej. en portugues) sin repetirla.
Uso: python exp_E_fig.py            (BISAR_EXP=expE2 para el Rx alineado)
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from bisar import config, plotting as P

NAME = os.environ.get("BISAR_EXP", "expE")
p = config.load(NAME)
out = config.outdir(NAME)
VERSIONADO = os.path.join(config.SIM, "io", "analise_1610", NAME)
METS = ["SNR_dB", "contrast_dB", "PSLR_dB", "vol3dB_m3", "fwhm_x", "fwhm_z", "loc_err_h_m", "energia_en_region"]
BETTER = {"SNR_dB": +1, "contrast_dB": +1, "PSLR_dB": -1, "vol3dB_m3": -1, "fwhm_x": -1, "fwhm_z": -1,
          "loc_err_h_m": -1, "energia_en_region": +1}


def mc_csv(name):
    """CSV de repeticiones: el de la carpeta de salida o, con BISAR_IO redirigido, el versionado."""
    f = os.path.join(out, f"expE_mc_{name}.csv")
    if not os.path.exists(f):
        f = os.path.join(VERSIONADO, f"expE_mc_{name}.csv")
    if not os.path.exists(f):
        raise FileNotFoundError(f)
    return f


# ===================================================================== resumen
bs = np.random.default_rng(1)
summ = []
for name in p["objetos"]:
    try:
        d = pd.read_csv(mc_csv(name))
    except FileNotFoundError:
        continue
    mono = d[d.canal == "mono"].set_index("rep")
    for dphi in p["dphi_list"]:
        for ch in ["bi", "fusN"]:
            x = d[(d.canal == ch) & (d.dphi == dphi)].set_index("rep")
            for met in METS:
                diff = (x[met] - mono[met]).values
                if met == "vol3dB_m3":
                    diff = 10 * np.log10(x[met].values / mono[met].values)
                diff = diff[np.isfinite(diff)]
                b = np.median(diff[bs.integers(0, len(diff), (p["n_boot"], len(diff)))], axis=1)
                summ.append({"objeto": name, "dphi": dphi, "canal": ch, "metrica": met, "N": len(diff),
                             "mediana_dif": np.median(diff), "IC95_lo": np.percentile(b, 2.5),
                             "IC95_hi": np.percentile(b, 97.5), "media_dif": diff.mean(),
                             "P_mejora": float(np.mean(BETTER[met] * diff > 0))})
        x = d[(d.canal == "bi") & (d.dphi == dphi)].set_index("rep")
        r = 10 * np.log10(np.mean(10 ** (x.Pr_bi_dBm / 10)) / np.mean(10 ** (mono.Pr_mono_dBm / 10)))
        summ.append({"objeto": name, "dphi": dphi, "canal": "bi", "metrica": "potencia_media_bi_vs_mono_dB",
                     "N": len(x), "mediana_dif": np.median(x.Pr_bi_dBm.values - mono.Pr_mono_dBm.values),
                     "IC95_lo": np.nan, "IC95_hi": np.nan, "media_dif": r,
                     "P_mejora": float(np.mean(x.Pr_bi_dBm.values > mono.Pr_mono_dBm.values))})
ds = pd.DataFrame(summ)
ds.to_csv(f"{out}/expE_resumen.csv", index=False)

# ===================================================================== figura
show = [("SNR_dB", "$\\Delta$SNR fus(N)-mono [dB]"), ("contrast_dB", "$\\Delta$contraste [dB]"),
        ("PSLR_dB", "$\\Delta$PSLR [dB]"), ("vol3dB_m3", "volumen fus/mono [dB]")]
names = [n for n in p["objetos"] if (ds.objeto == n).any()]
fig, axs = plt.subplots(len(names), len(show), figsize=(13, 2.3 * len(names)), squeeze=False)
fig.subplots_adjust(hspace=0.6, wspace=0.3)
for i, nm in enumerate(names):
    d = pd.read_csv(mc_csv(nm))
    mono = d[d.canal == "mono"].set_index("rep")
    for j, (met, lab) in enumerate(show):
        data = []
        for dphi in p["dphi_list"]:
            x = d[(d.canal == "fusN") & (d.dphi == dphi)].set_index("rep")
            v = (10 * np.log10(x[met] / mono[met])) if met == "vol3dB_m3" else (x[met] - mono[met])
            data.append(v.values[np.isfinite(v.values)])
        a = axs[i, j]
        bp_ = a.boxplot(data, positions=range(len(data)), widths=0.55, showfliers=False, patch_artist=True)
        for patch in bp_["boxes"]:
            patch.set_facecolor("#a8e3cf"); patch.set_edgecolor(P.C["ink2"])
        for med in bp_["medians"]:
            med.set_color(P.C["ink"])
        a.axhline(0, color=P.C["s8"], lw=0.8)
        a.set_xticks(range(len(data))); a.set_xticklabels([f"{x}°" for x in p["dphi_list"]])
        a.set_title(f"{nm}: {lab}", fontsize=8, pad=11)
        rr = ds[(ds.objeto == nm) & (ds.canal == "fusN") & (ds.metrica == met)].sort_values("dphi")
        for k, pm in enumerate(rr.P_mejora.values):
            a.text(k, a.get_ylim()[1], f"{100*pm:.0f}%", ha="center", va="bottom", fontsize=6.5, color=P.C["ink2"])
fig.suptitle("Exp. E: Monte Carlo SO(3) por adquisicion; caja = cuartiles de (fusion N - mono); "
             "% = probabilidad de mejora", y=1.0)
P.save(fig, "E_montecarlo" if NAME == "expE" else "E2_montecarlo_rx_alineado", out)
print("Exp. E terminado ->", out)
