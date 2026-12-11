"""Experimento D (P1) - Rejilla de 64 puntos en cuatro profundidades (Orientacoes 03/10, §5.5).

4 x 4 puntos isotropos (paso horizontal 1 m) en z = -1; -2,5; -4; -5,5 m (paso vertical 1,5 m),
suelo S0 sin perdidas, para que la atenuacion no enmascare la dinamica en profundidad.
Canales mono, bi, fusion completa y fusion a presupuesto constante.

La separabilidad se evalua POR DIRECCION (metrics.separability_axes): vecinos horizontales
(misma z) y verticales (misma x, y). La version anterior, dentro de exp_D_biblioteca.py, solo
probaba los vecinos mas cercanos (los horizontales, a 1 m) y daba "100 % resueltos" sin
probar z; ademas su error de localizacion medio (~0,35 m) era en realidad un sesgo vertical
por interferencia entre capas (un punto aislado se localiza sin error: ver `aislado`).

Salidas (io/analise_1610/expD): expD_rejilla64.csv, expD_rejilla64_aislado.csv
Figura: D_rejilla64
Uso: python exp_D_rejilla64.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from bisar import config, geometry, imaging, metrics, plotting as P, runner, scene

NAME = "expD"
p = config.load(NAME)
out = config.outdir(NAME)
t, Ptx = geometry.tx_trajectory(p)
M = len(Ptx)
odd = (np.arange(M) % 2 == 1).astype(float)

r64 = p["rejilla64"]
sys0 = scene.System(p, soil=p["suelos"][r64["suelo"]]["eps_r"])
Z = r64["z"]
pts = np.array([[x, y, z] for z in Z for x in r64["xy"] for y in r64["xy"]])
gm = r64["malla"]
g64 = imaging.Grid(np.arange(-gm["hx"], gm["hx"] + 1e-9, gm["dx"]), np.arange(-gm["hx"], gm["hx"] + 1e-9, gm["dx"]),
                   np.arange(gm["z_lo"], gm["z_hi"] + 1e-9, gm["dz"]))

# ---------------------------------------------- referencia: un punto aislado por profundidad
rows_ais = []
for z in Z:
    q = np.array([0.5, 0.5, z])
    gl = imaging.Grid(np.arange(0.2, 0.81, 0.02), np.arange(0.2, 0.81, 0.02), np.arange(z - 1.5, z + 1.51, 0.02))
    s1, _ = scene.target_echo(sys0, Ptx, Ptx, q, None)
    I1 = runner.bp(sys0, Ptx, Ptx, s1, gl.vox)
    A1 = np.abs(gl.cube(I1))
    j = np.unravel_index(A1.argmax(), A1.shape)
    pk = np.array([gl.x[j[0]], gl.y[j[1]], gl.z[j[2]]])
    prof = A1[j[0], j[1], :] / A1.max()
    above = gl.z[prof >= 1 / np.sqrt(2)]
    rows_ais.append({"z": z, "err_m": float(np.linalg.norm(pk - q)), "delta_z_m": float(above.max() - above.min()),
                     "pico_rel_dB": float(20 * np.log10(A1.max()))})
dais = pd.DataFrame(rows_ais)
dais["pico_rel_dB"] -= dais["pico_rel_dB"].max()
dais.to_csv(f"{out}/expD_rejilla64_aislado.csv", index=False)
print(dais.to_string(index=False), flush=True)

# ---------------------------------------------- rejilla completa
tg = [(q, None, 1.0) for q in pts]
s_m = scene.multi_target_echo(sys0, Ptx, Ptx, tg)
I_m = runner.bp(sys0, Ptx, Ptx, s_m, g64.vox)
I_mo = runner.bp(sys0, Ptx, Ptx, s_m, g64.vox, odd)
rows64, keep64 = [], {}
for dphi in p["dphi_list"]:
    Prx = geometry.rx_from_tx(Ptx, dphi)
    s_b = scene.multi_target_echo(sys0, Ptx, Prx, tg)
    imgs = runner.four_images(sys0, Ptx, Prx, s_m, s_b, g64.vox, I_m, I_mo)
    keep64[dphi] = imgs
    for ch in ["mono", "bi", "fus", "fusN"]:
        s = metrics.separability_axes(g64, imgs[ch], pts)
        row = {"dphi": dphi, "canal": ch,
               "frac_resueltos_h": s["frac_resolved_h"], "frac_resueltos_z": s["frac_resolved_v"],
               "loc_err_h_m": s["loc_err_h_mean"], "loc_err_z_m": s["loc_err_z_mean"],
               "disp_amplitud_dB": s["amp_spread_dB"]}
        for z in Z:
            m = pts[:, 2] == z
            row[f"res_h_z{z:g}"] = float(s["resolved_h"][m].mean())
            row[f"res_z_z{z:g}"] = float(s["resolved_v"][m].mean())
            row[f"sesgo_z_z{z:g}"] = float(s["bias_z"][m].mean())
        rows64.append(row)
    print(f"rejilla64 dphi={dphi}", flush=True)
d64 = pd.DataFrame(rows64)
d64.to_csv(f"{out}/expD_rejilla64.csv", index=False)
print(d64[["dphi", "canal", "frac_resueltos_h", "frac_resueltos_z", "loc_err_h_m", "loc_err_z_m",
           "disp_amplitud_dB"]].to_string(index=False), flush=True)

# ---------------------------------------------- figura
fig, axs = plt.subplots(2, 4, figsize=(12.5, 6.2))
fig.subplots_adjust(wspace=0.4, hspace=0.45)
ref = np.abs(I_m).max()
iy = np.argmin(np.abs(g64.y - 0.5))
for j, (ti, I) in enumerate([("Mono", I_m), ("Bi 90°", keep64[90]["bi"]), ("Mono+Bi 90°", keep64[90]["fus"]),
                             ("Mono+Bi 135°", keep64[135]["fus"])]):
    A = np.abs(g64.cube(I))
    im = P.show_slice(axs[0, j], g64.x, g64.y, A.max(axis=2), ref, ti + "\nMIP en z")
    P.show_slice(axs[1, j], g64.x, g64.z, A[:, iy, :], ref, "corte y = 0.5 m", "x [m]", "z [m]")
    for z in Z:
        axs[1, j].axhline(z, color=P.C["s8"], lw=0.4, ls=":")
    sel = pts[np.isclose(pts[:, 1], 0.5)]
    axs[1, j].plot(sel[:, 0], sel[:, 2], "+", color="w", ms=5, mew=0.8)
fig.colorbar(im, ax=axs, shrink=0.5, label="dB re pico mono (rango 30 dB)")
P.save(fig, "D_rejilla64", out)
print("Exp. D rejilla64 terminado ->", out, flush=True)
