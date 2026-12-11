"""Regenera en portugués las figuras de analise_1610 que usa la tesis.

Ejecuta los experimentos con BISAR_LANG=pt (bisar/idioma.py traduce los textos al
guardar) y redirige las salidas, de modo que NO se tocan los CSV versionados de
io/analise_1610 ni las figuras en español de doc/figures/relatorio_1610:
  figuras -> doc/figures/tese_1610/
  CSV     -> carpeta temporal (argumento 1, por defecto io/analise_1610_tese)
Los textos finales de cada figura quedan en <CSV>/textos_figuras.txt para revisarlos.
Los experimentos usan semillas fijas, así que los números coinciden con los de la tesis.
Duración: la de run_all.py (unas 4-5 h en 16 núcleos).
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
IO_TESE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(SIM, "io", "analise_1610_tese")
FIG_TESE = os.path.join(os.path.dirname(SIM), "doc", "figures", "tese_1610")
os.makedirs(IO_TESE, exist_ok=True)
os.makedirs(FIG_TESE, exist_ok=True)
ENV = {**os.environ, "BISAR_LANG": "pt", "BISAR_IO": IO_TESE, "BISAR_FIGDOC": FIG_TESE,
       "BISAR_LANG_LOG": os.path.join(IO_TESE, "textos_figuras.txt"), "PYTHONIOENCODING": "utf-8"}

# Mismo orden que run_all.py, sin los pasos que escriben tablas LaTeX en doc/,
# más las figuras de C que run_all no incluye.
STEPS = [
    ("exp_A_referencias.py", {}),
    ("exp_B_barrido_dphi.py", {}),
    ("exp_B_fig_geometria.py", {}),
    ("t_resolucion_analitica.py", {}),
    ("exp_C_brewster.py", {}),
    ("exp_C_fig_scr.py", {}),
    ("exp_C_figuras_enlace.py", {}),
    ("exp_C_fig_geometria.py", {}),
    ("exp_C_fig_trayectorias3d.py", {}),
    ("exp_C_fig_sigma0_suelos.py", {}),
    ("exp_C2_nulos.py", {}),
    ("exp_C2_fig.py", {}),
    ("exp_D_biblioteca.py", {}),
    ("exp_D_rejilla64.py", {}),
    ("exp_D2_rejilla_densa.py", {}),
    ("exp_D3_rx_alineado.py", {}),
    ("exp_E_montecarlo.py", {"BISAR_EXP": "expE2"}),
    ("exp_F_trayectoria.py", {}),
    ("exp_F_fig_robustez.py", {}),
    ("exp_F2_calibracion_fase.py", {}),
]
falhas = []
for s, env in STEPS:
    t0 = time.time()
    print(f"=== {s} {env}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(HERE, s)], cwd=HERE, env={**ENV, **env})
    print(f"=== {s} {'OK' if r.returncode == 0 else 'FALHOU'} ({time.time()-t0:.0f} s)", flush=True)
    if r.returncode:
        falhas.append(s)
print("Falhas:", falhas if falhas else "nenhuma", flush=True)
