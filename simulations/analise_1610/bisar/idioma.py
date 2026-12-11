"""Traducción al portugués de los textos de las figuras (para la tesis).

Las figuras del relatorio_1610 están en español. Con la variable de entorno
BISAR_LANG=pt, plotting.save() pasa por traduz_figura() antes de guardar: se
traducen títulos, ejes, leyendas, anotaciones y etiquetas fijas de los ticks.
Solo se toca el texto fuera de las fórmulas $...$ (mathtext queda intacto).
Si BISAR_LANG_LOG apunta a un archivo, se anotan allí los textos finales para
revisarlos.
"""
import os
import re

import matplotlib.text as mtext
from matplotlib.ticker import FixedFormatter, FuncFormatter

# Frases: se aplican primero (las más largas antes)
FRASES = [
    ("frente a lo que cae", "frente ao que cai"),
    ("no basta", "não basta"),
    ("una sola vez", "uma única vez"),
    ("respecto de la", "em relação à"),
    ("respecto del", "em relação ao"),
    ("en el origen", "na origem"),
    ("en region", "na região"),
    ("hacia abajo", "para baixo"),
    ("línea de vista", "linha de visada"),
    ("probabilidad de mejora", "probabilidade de melhora"),
    ("alrededor del", "em torno do"),
    ("desde el", "a partir do"),
    ("en imagen", "na imagem"),
    ("lo que cae", "o que cai"),
    ("respecto de la mono", "em relação ao mono"),
    ("respecto del mono", "em relação ao mono"),
    ("respecto al pico mono", "em relação ao pico mono"),
    ("respecto a", "em relação a"),
    ("dB re pico", "dB rel. ao pico"),
    ("rango efectivo", "faixa efetiva"),
    ("rango 30 dB", "faixa de 30 dB"),
    ("lugar geométrico", "lugar geométrico"),
    ("parche difuso", "região difusa"),
    ("a la misma", "à mesma"),
    ("a la", "à"),
    ("de la", "da"),
    ("de las", "das"),
    ("de los", "dos"),
    ("en el", "no"),
    ("en la", "na"),
    ("en los", "nos"),
    ("por el", "pelo"),
    ("por la", "pela"),
    ("alrededor de", "em torno de"),
    ("sin perdidas", "sem perdas"),
    ("sin pérdidas", "sem perdas"),
    ("franco-arenoso humedo", "franco-arenoso úmido"),
    ("franco humedo", "franco úmido"),
    ("1er orden", "1.ª ordem"),
]

PALAVRAS = {
    "del": "do", "al": "ao", "la": "a", "el": "o", "los": "os", "las": "as",
    "lo": "o", "en": "em", "con": "com", "sin": "sem", "un": "um", "una": "uma",
    "solo": "só", "sólo": "só", "están": "estão",
    "misma": "mesma", "mismo": "mesmo", "todas": "todas", "cae": "cai",
    "presupuesto": "orçamento", "blanco": "alvo", "blancos": "alvos",
    "superficie": "superfície", "vóxel": "voxel", "helice": "hélice",
    "cono": "cone", "incidencia": "incidência", "ganancia": "ganho",
    "ubicar": "posicionar", "continua": "contínua", "discontinua": "tracejada",
    "continuo": "contínuo", "punteado": "pontilhado", "potencia": "potência",
    "potencias": "potências", "imagen": "imagem", "minimo": "mínimo",
    "error": "erro", "errores": "erros", "atitud": "atitude",
    "fusion": "fusão", "fusión": "fusão", "trayectoria": "trajetória",
    "trayectorias": "trajetórias", "propuesta": "selecionada",
    "propuesto": "selecionado", "canales": "canais", "sumar": "somar",
    "frontera": "fronteira", "ningun": "nenhum", "termino": "termo",
    "lobulos": "lóbulos", "lobulo": "lóbulo", "secundarios": "secundários",
    "ventana": "janela", "resolucion": "resolução", "separacion": "separação",
    "separación": "separação", "acimutal": "azimutal", "soporte": "suporte",
    "dominio": "domínio", "naranja": "laranja", "union": "união",
    "volumen": "volume", "costo": "custo", "calidad": "qualidade",
    "restriccion": "restrição", "geometría": "geometria", "familias": "famílias", "familia": "família",
    "polarizacion": "polarização", "alineada": "alinhada",
    "orientacion": "orientação", "monoestatica": "monoestática",
    "monoestatico": "monoestático", "caja": "caixa", "cuartiles": "quartis",
    "adquisicion": "aquisição", "dispersión": "dispersão", "punto": "ponto",
    "puntos": "pontos", "desde": "a partir", "media": "média",
    "origen": "origem", "intermedio": "intermediário", "identicos": "idênticos",
    "resueltos": "resolvidos", "coherencia": "coerência", "mutua": "mútua",
    "radio": "raio", "reflectancia": "reflectância", "efectiva": "efetiva",
    "roll": "rolamento", "simulación": "simulação", "teoria": "teoria",
    "tiempo": "tempo", "incoherente": "incoerente", "inviable": "inviável",
    "magnitud": "magnitude", "perturbacion": "perturbação",
    "leyenda": "legenda", "biestatico": "biestático", "barre": "varre",
    "mantiene": "mantém", "elevación": "elevação", "rango": "faixa",
    "transceiver": "transceptor", "comun": "comum", "condicionamiento":
    "condicionamento", "matriz": "matriz", "cobertura": "cobertura",
    "contraste": "contraste", "anisotropia": "anisotropia", "uso": "uso",
    "nulos": "nulos", "exige": "exige", "calibrar": "calibrar", "basta": "basta",
    "UNA": "UMA", "censurado": "censurado", "cortes": "cortes",
    "relativa": "relativa", "nominal": "nominal", "único": "único",
    "vistos": "vistos", "colapsa": "colapsa", "planta": "planta",
    "remoto": "remoto", "humedo": "úmido", "húmedo": "úmido", "muy": "muito",
    "referencia": "referência", "validacion": "validação", "suelo": "solo",
    "suelos": "solos", "pico": "pico", "fondo": "fundo", "por": "por",
    "girada": "girada", "constante": "constante", "frente": "frente",
    "objetos": "objetos", "rejilla": "grade", "escena": "cena",
    "orden": "ordem", "esp": "esp", "caída": "queda", "cuál": "qual",
    "ganancias": "ganhos", "nadir": "nadir", "efectivo": "efetivo",
    "pesos": "pesos", "principales": "principais", "max.": "máx.",
    "distancia": "distância", "alrededor": "em torno", "coherente": "coerente",
    "fija": "fixa", "fijo": "fixo", "area": "área", "suma": "soma",
    "recorre": "percorre", "es": "é",
    "vueltas": "voltas", "baja": "desce", "conos": "cones", "línea": "linha",
    "linea": "linha", "líneas": "linhas", "lineas": "linhas", "grises": "cinza",
    "roja": "vermelha", "rojo": "vermelho", "mejor": "melhor", "mejora": "melhora",
    "peor": "pior", "más": "mais", "mismos": "mesmos", "inicio": "início",
    "fin": "fim", "cuadrado": "quadrado", "punteada": "pontilhada",
    "discontinuas": "tracejadas", "recorrido": "percorrido", "veces": "vezes",
    "su": "sua", "ángulo": "ângulo", "respecto": "em relação", "acimut": "azimute",
    "desfasada": "defasada", "desplaza": "desloca", "cambia": "muda",
    "posicion": "posição", "localizacion": "localização", "ruido": "ruído",
    "region": "região", "vuelo": "voo", "alineado": "alinhado",
    "probabilidad": "probabilidade",
}

PL = {k.lower(): v for k, v in PALAVRAS.items()}
_PAL = re.compile(r"(?<![\w\{_^])(" + "|".join(sorted(map(re.escape, PL), key=len, reverse=True)) + r")(?![\w}])",
                  re.IGNORECASE)


def _caso(orig, novo):
    if orig.isupper() and len(orig) > 1:
        return novo.upper()
    if orig[0].isupper():
        return novo[0].upper() + novo[1:]
    return novo


def _traduz_trecho(s):
    for es, pt in FRASES:
        s = re.sub(r"(?<!\w)" + re.escape(es) + r"(?!\w)", lambda m: _caso(m.group(0), pt), s, flags=re.IGNORECASE)
    # "y" só entre palavras: "Tx y Rx" -> "Tx e Rx", mas "y [m]" fica
    s = re.sub(r"(?<=[\w)°]) y (?=[\w($])", " e ", s)
    s = re.sub(r"(?m)^y (?=[a-zà-ÿ])", "e ", s)   # "y" a inicio de línea (continuación)
    return _PAL.sub(lambda m: _caso(m.group(0), PL[m.group(0).lower()]), s)


def traduz(s):
    """Traduce un texto, dejando intactas las fórmulas $...$."""
    if not s or not re.search(r"[A-Za-zÀ-ÿ]", s):
        return s
    partes = re.split(r"(\$[^$]*\$)", s)
    return "".join(p if p.startswith("$") and p.endswith("$") and len(p) > 1 else _traduz_trecho(p) for p in partes)


def traduz_figura(fig):
    textos = []
    for t in fig.findobj(mtext.Text):
        s = t.get_text()
        n = traduz(s)
        if n != s:
            t.set_text(n)
        if n.strip():
            textos.append(n)
    for ax in fig.axes:
        eixos = [ax.xaxis, ax.yaxis] + ([ax.zaxis] if hasattr(ax, "zaxis") else [])
        for e in eixos:
            f = e.get_major_formatter()
            if isinstance(f, FixedFormatter):
                f.seq = [traduz(x) for x in f.seq]
                textos += list(f.seq)
            elif isinstance(f, FuncFormatter) and not getattr(f, "_traduzido", False):
                # matplotlib >= 3.5: set_*ticklabels(lista) crea un FuncFormatter, no un
                # FixedFormatter; se envuelve para traducir cada rótulo al dibujar.
                novo = FuncFormatter(lambda x, pos, _f=f: traduz(_f(x, pos)))
                novo._traduzido = True
                e.set_major_formatter(novo)
                textos += [traduz(t.get_text()) for t in e.get_ticklabels()]
    log = os.environ.get("BISAR_LANG_LOG")
    if log:
        with open(log, "a", encoding="utf-8") as fh:
            fh.write("\n".join(sorted(set(textos))) + "\n----\n")
