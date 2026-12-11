# Archivo: documentos obsoletos

Esta carpeta guarda documentos que ya no se usan. Se movieron aquí el 27/11/2026 para que no
se confundan con los documentos vigentes. **No los edites ni los envíes.**

Los documentos vigentes son estos:

- La tesis: `doc/dissertacao_tomo_sar.tex` y su PDF.
- El plan de trabajo: `planificacion_readme.md` (orientaciones del 03/10).

El 28/11/2026 también se movieron a esta carpeta `plano_tarefas_orientador_2610.md` (control de
fases del plan del 26/10), `Plano_Conclusao_Doutorado_David_2026-2027.docx.pdf` y
`revision_literatura_bistatica.*`. El plan del 26/10 sigue siendo la referencia de plazos y
de las fases F0–F6; `planificacion_readme.md` remite a él.

| Carpeta | Contenido | Por qué es obsoleto |
|---|---|---|
| `respuestas_orientador/` | Respuesta al Prof. Hugo sobre el relatorio_1610 (18–20/10) | Sus propuestas se pasaron a las Perspectivas del Cap. 12 y a la Fase 2 del plan |
| `relatorio_1610/` | Informe de los Exp. A–F (16–18/10, en español) | Su contenido está condensado en los Caps. 6–10 de la tesis |
| `relatorio_2809/` | Informe de potencia y Brewster (28/09) | La hipótesis de potencia fue refutada. Está resumida en el Cap. 5 |
| `versiones_tesis/` | PDFs de la tesis del 21/09 y del 24/10 | Los reemplaza la versión del 18/11 |

Las figuras siguen en `doc/figures/relatorio_1610/` y `doc/figures/relatorio_2809/`, porque la
tesis las usa (`\graphicspath`).

Si vuelves a correr `simulations/analise_1610/tabla_C_latex.py`, se crearán otra vez las tablas
`doc/relatorio_1610_tablaC_*.tex`. La tesis no las usa.

Para compilar un informe archivado, cópialo de vuelta a `doc/`, porque las rutas de las figuras
son relativas a esa carpeta.
