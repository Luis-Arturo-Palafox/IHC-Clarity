# -*- coding: utf-8 -*-
# VERSION RECONSTRUIDA (10-dic-2026): 000 v2 con el que se prepararon CD56 y CD161 (14-nov-2026) y
# CD16 de evaluacion / CD16EVAL (16-nov-2026). MACENKO_VERSION = "v2_conserva_dab"; escala v1 (sin
# ESCALA_VERSION, sin "rehacer siempre"). Verificado: reproduce pixel a pixel las imagenes _Ajustada y el
# objetivo_macenko_*.json de esas tres carpetas.
"""
000_estandarizar_tamano.py   (MV12.3 - fase de preparacion: escala, normalizacion y perfil preliminar)
=========================================================================================
MV12.3 -- MARCADORES NUEVOS (el modelo de CD16 se aplica a cualquier marcador)
  1. ESCALA COMO CD16: si existe Output_CD16_Ajustada (con su registro), el tamano de
     referencia es el de CD16, para que los nucleos midan lo mismo en pixeles que en el
     entrenamiento. Al final compara el tamano nuclear tipico con CD16 y avisa si difiere.
  2. NORMALIZACION MACENKO (solo marcadores INMUNES: CD56, CD8, FOXP3...): con tu imagen de
     referencia en una carpeta Referencia_<MARCADOR> (p. ej. Referencia_CD8, junto a Output_CD8).
     Hematoxilina -> la de CD16 (Referencia_CD16 o, si no hay, Output_CD16_Ajustada);
     color de la DAB -> el de tu Referencia_<MARCADOR> (o el estandar si la referencia tiene poca DAB).
     v2 (CONSERVA LA DAB): cada imagen se separa con SU hematoxilina y la DAB de cada pixel se copia tal
     cual (no se pierde la tincion debil ni se crea donde no hay). Despues se VERIFICA el archivo guardado
     y se escribe imagenes_con_fallas_normalizacion_<MARCADOR>.txt / reporte_normalizacion_<MARCADOR>.csv
     (% de DAB perdida y generada por imagen) y revision_normalizacion/ (comparacion de las que fallan).
     Imprime los vectores que debes poner en el PRESET del 00 y del 06.
     Los MOLECULARES (MICA, PODN, IL22RA2, S100B: 1+/2+/3+) NUNCA se normalizan.
  3. PERFIL PRELIMINAR por pixeles (P1-P5): perfiles_preliminares_<MARCADOR>.csv. Es
     orientativo; el perfil que decide que especialista se aplica lo da el 04m (con las celulas).
¿Por que? El modelo y la deteccion de QuPath (00) miden en PIXELES: si unas
imagenes son de 2592 x 1944 y otras de 1600 x 1200 (el MISMO campo con menos
pixeles), los nucleos de las segundas miden 0.62 veces menos y el modelo los
confunde (pequeno = estroma / P4). Este script crea una copia de la carpeta con
todas las imagenes a la MISMA escala de pixel:

    Output_CD16/            (originales: no se tocan)
    Output_CD16_Ajustada/   (copias estandarizadas: con ESTA trabajas despues)
        ajuste_tamano_Output_CD16.csv   registro: tamano original, nuevo, factor, motivo

Como decide el tamano:
  * Tamano de referencia = el MAS GRANDE de los tamanos frecuentes de la carpeta
    (>= 5 % de las imagenes; p. ej. 2592 x 1944): las pequenas se agrandan y las
    grandes nunca pierden detalle. O el que pidas con --ancho 2592.
  * NOMBRES: cada imagen conserva EXACTAMENTE su nombre (codigo de arreglo,
    paciente, comas, espacios, "norm_", extension) y su subcarpeta. El script
    no renombra ni borra nada: ni en la carpeta original ni en la _Ajustada.
  * Imagen con la MISMA proporcion (4:3) pero otro tamano  -> es el mismo campo
    con otra resolucion: se reescala al tamano de referencia.
  * Si el nombre trae el aumento (_10X_, _20X_, _40X_) y difiere del mas comun,
    se corrige (un campo a 20X se reduce a la mitad para quedar a la escala de 10X).
  * Imagen con OTRA proporcion (posible recorte): se estima la escala por el
    tamano tipico de los nucleos y se avisa en el registro para que la revises.
  * Las que ya tienen el tamano correcto se copian tal cual (rapido).
  * Laminas completas (.svs, .ndpi, .mrxs, .vsi, .czi...) se copian sin cambios
    (QuPath ya conoce su tamano de pixel).
  * Se conserva el nombre, la extension y la subcarpeta. Si la imagen trae
    resolucion (dpi) se actualiza para que QuPath siga midiendo bien en micras.
  * Incremental: si vuelves a correrlo, solo procesa imagenes nuevas o cambiadas.

Uso:
    python 000_estandarizar_tamano.py --marcador CD16
    python 000_estandarizar_tamano.py --marcador CD16 --ancho 2592     (fija el ancho de referencia)
    python 000_estandarizar_tamano.py --marcador CD16 --simular        (solo muestra que haria)
Despues:
    python 00a_seleccionar_cohortes.py --marcador CD16   (usa sola la carpeta _Ajustada si existe)
"""
import argparse
import glob
import importlib
import importlib.util
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime

DEPENDENCIAS = [("numpy", "numpy"), ("pandas", "pandas"), ("scipy", "scipy"), ("PIL", "pillow")]


def asegurar_dependencias(deps=DEPENDENCIAS):
    faltan = [pip for mod, pip in deps if importlib.util.find_spec(mod) is None]
    if not faltan:
        return
    print(f"[000] Faltan paquetes: {', '.join(faltan)} -> instalando (solo esta vez)...", flush=True)
    if importlib.util.find_spec("pip") is None:
        subprocess.call([sys.executable, "-m", "ensurepip", "--upgrade"])
    base = [sys.executable, "-m", "pip", "install", "--disable-pip-version-check"]
    rc = subprocess.call(base + faltan)
    if rc != 0:
        rc = subprocess.call(base + ["--user"] + faltan)
    importlib.invalidate_caches()
    if rc != 0 or [p for m, p in deps if importlib.util.find_spec(m) is None]:
        sys.exit(f'[000] No se pudieron instalar. A mano: & "{sys.executable}" -m pip install {" ".join(faltan)}')


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entorno_mv13  # noqa: E402  mismas versiones de paquetes que el modelo en todas las PCs
entorno_mv13.preparar()

asegurar_dependencias()

import numpy as np
import pandas as pd
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# =====================================================================================
# MV12.3 (marcadores nuevos). Con el boton > se usan estas lineas.
NORMALIZAR = "auto"        # "auto": inmune -> Macenko con Referencia_<MARCADOR>; molecular -> nunca
                           # "si" / "no" para forzarlo
ESCALA_COMO_CD16 = True    # el tamano de referencia se toma de Output_CD16_Ajustada (si existe)
PERFIL_PRELIMINAR = True   # perfil por pixeles de cada imagen (orientativo)
AJUSTE_NUCLEAR = False     # True = imagenes de OTRO tamano (p. ej. 1600x1200) cuyos nucleos no miden como los
                           # de CD16 (+-10 %) se corrigen con el tamano nuclear. Apagado por defecto: el tamano
                           # nuclear tambien cambia con la biologia (tumor de nucleos grandes) y con la nitidez;
                           # en la prueba MV12.3 dos medidas distintas no coincidieron. Solo se AVISA.
# =====================================================================================

RASTER = (".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp")
LAMINAS = (".svs", ".ndpi", ".mrxs", ".scn", ".czi", ".vsi", ".qptiff", ".bif", ".ome.tif", ".ome.tiff")
EXCLUIR_DIRS = {"cohorte de entrenamiento", "cohorte de validación", "cohorte de validacion", "imagenes por perfil"}
SUFIJO = "_Ajustada"
# MV13_5P: CD16 de EVALUACION = marcador CD16EVAL, tratado como CUALQUIER otro marcador inmune (su Macenko,
# sus vectores en el preset CD16EVAL del 00/06, su calibracion). Carpeta Output_CD16EVAL (o Output_CD16_Evaluación)
# -> Output_CD16EVAL_Ajustada. Nada del entrenamiento (Output_CD16_Ajustada, preset CD16) se modifica.
# DAB de Referencia_CD16EVAL; si no existe, de Referencia_CD16 (mismo anticuerpo).
MARCADOR_CD16_EVALUACION = "CD16EVAL"


def _norm_carpeta(n):
    import unicodedata
    n = unicodedata.normalize("NFKD", str(n)).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z0-9]+", " ", n).strip()


def es_cd16_evaluacion(origen):
    """Output_CD16EVAL / Output_CD16_Evaluación (con o sin acento)."""
    return re.fullmatch(r"output cd16 ?(eval|evaluacion)",
                        _norm_carpeta(os.path.basename(str(origen).rstrip("/\\")))) is not None


PATRON_AUMENTO = re.compile(r"(?<![0-9])(4|5|10|20|40|60)[xX](?![a-zA-Z])")
TOL_PROPORCION = 0.02        # 2 %: misma proporcion = mismo campo
TOL_FACTOR = 0.01            # cambios < 1 % no se reescalan

# =====================================================================================================
# MV13_5P: NORMALIZACION MACENKO QUE CONSERVA LA DAB (v2)
# =====================================================================================================
# Problema de la version anterior: si la hematoxilina de la imagen era de otro color (p. ej. cian en PD1)
# y se apartaba > 25 grados de la de CD16, se usaba el vector FIJO de CD16 para separar los colores; la
# separacion salia mal y la DAB debil se restaba (las celulas positivas debiles desaparecian).
# Ahora, en CADA imagen:
#   1) Hematoxilina PROPIA: se estima con los pixeles donde domina la hematoxilina (promedio, no extremos).
#   2) DAB PROPIA si hay suficiente DAB para estimarla; si no (casi siempre en marcadores inmunes: pocas
#      celulas positivas) se usa el color estandar de la DAB. Asi el "color" de la DAB nunca sale del ruido.
#   3) Se prueban varias separaciones y se queda la que mejor explica los pixeles (menor error).
#   4) La concentracion de DAB de cada pixel se COPIA tal cual; solo se cambia la hematoxilina (color e
#      intensidad de CD16). Si escalar la hematoxilina satura pixeles oscuros, se reduce el escalado.
#   5) VERIFICACION sobre el archivo YA GUARDADO (incluye la compresion JPEG): la DAB que leera QuPath con los
#      vectores del PRESET se compara pixel a pixel con la DAB original -> % perdida y % ganada.
#   6) Ademas se mide que tan confiable es la DAB de la imagen: error de la separacion y cuanto cambian los
#      pixeles DAB+ si se usan otros vectores razonables (sensibilidad).
#   Todo va al reporte  reporte_normalizacion_<MARCADOR>.csv  y, las que fallan o tienen aviso, a
#   imagenes_con_fallas_normalizacion_<MARCADOR>.txt  y a  revision_normalizacion/  (imagen de comparacion).
MACENKO_VERSION = "v2_conserva_dab"
VECTOR_H_CD16 = (0.685, 0.701, 0.2)
VECTOR_DAB_CD16 = (0.229, 0.551, 0.803)
FONDO_CD16 = (239.0, 232.0, 232.0)
ANG_MAX_H = 45.0            # hematoxilina propia aceptada hasta 45 grados de la de CD16 (PD1 cian: 28)
ANG_MAX_DAB = 25.0          # DAB propia aceptada hasta 25 grados del color estandar
OD_TEJIDO = 0.15            # OD total minima para considerar un pixel como tejido
UMBRAL_DAB_PIXEL = 0.15     # OD de DAB a partir de la cual un pixel cuenta como DAB+ en la verificacion
MIN_PIX_DAB = 300           # pixeles con DAB clara necesarios para estimar el color propio de la DAB
FACTOR_H_LIMITES = (0.2, 5.0)
# criterios del reporte
TOL_PERDIDA = 5.0           # % de pixeles DAB+ originales que dejan de serlo        -> FALLA si se supera
TOL_GANANCIA = 5.0          # % de pixeles DAB+ nuevos (respecto a los originales)   -> FALLA si se supera
TOL_INTENSIDAD = 10.0       # % de cambio de la intensidad media de DAB en los pixeles DAB+ -> FALLA
ERR_SEP_AVISO = 15.0        # % de error mediano de la separacion de colores          -> AVISO
SENSIBILIDAD_AVISO = 20.0   # % de pixeles DAB+ que cambian con otros vectores razonables -> AVISO
MAX_PIX_ANALISIS = 600_000  # pixeles usados para estimar y verificar (submuestra regular)
CAMBIO_MIN_DAB = 0.02       # un pixel solo cuenta como perdido / generado si su DAB cambia > 0.02 de OD
CALIDAD_JPG_NORMALIZADA = 98  # las JPG normalizadas se guardan con mas calidad (la compresion borra DAB debil)


def _suavizar(m, k=3):
    """Promedio k x k (la DAB se evalua a escala de celula, como la mide QuPath, no pixel por pixel)."""
    p = k // 2
    q = np.pad(m, p, mode="edge")
    c = np.cumsum(np.cumsum(q, 0), 1)
    c = np.pad(c, ((1, 0), (1, 0)))
    return (c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]) / (k * k)


def _unit(v):
    v = np.asarray(v, float)
    return v / max(np.linalg.norm(v), 1e-12)


def _ang(a, b):
    return float(np.degrees(np.arccos(np.clip(abs(_unit(a) @ _unit(b)), -1, 1))))


def _leer_rgb(ruta):
    with Image.open(ruta) as im:
        return np.asarray(im.convert("RGB"))


def _fondo(rgb):
    s = rgb.astype(np.float32).sum(2)
    bg = rgb[s >= np.percentile(s, 97)].reshape(-1, 3).astype(np.float64).mean(0)
    return np.maximum(bg, 1.0)


def _submuestra(rgb, maximo=MAX_PIX_ANALISIS):
    paso = max(1, int(np.ceil(np.sqrt(rgb.shape[0] * rgb.shape[1] / maximo))))
    return rgb[::paso, ::paso], paso


def _od(pix, bg):
    return np.clip(-np.log10(np.maximum(pix.reshape(-1, 3).astype(np.float64), 1.0) / bg), 0, None)


def _separar(od, h, d):
    """Concentraciones (n x 2, sin recortar) y error relativo de reconstruccion por pixel."""
    M = np.vstack([_unit(h), _unit(d)])
    C = od @ M.T @ np.linalg.inv(M @ M.T)
    res = np.linalg.norm(od - C @ M, axis=1) / np.maximum(np.linalg.norm(od, axis=1), 1e-9)
    return C, res


def _extremos_macenko(x):
    w, V = np.linalg.eigh(np.cov(x.T))
    V = V[:, np.argsort(w)[::-1][:2]]
    V *= np.sign(V.sum(0))
    a = np.arctan2(x @ V[:, 1], x @ V[:, 0])
    a1, a2 = np.percentile(a, [1, 99])
    return _unit(np.abs(V @ [np.cos(a1), np.sin(a1)])), _unit(np.abs(V @ [np.cos(a2), np.sin(a2)]))


def estimar_vectores(rgb, ref_h=VECTOR_H_CD16, ref_d=VECTOR_DAB_CD16):
    """Vectores propios de UNA imagen (hematoxilina y DAB), su fondo, intensidad de H (p99) y calidad."""
    H0, D0 = _unit(ref_h), _unit(ref_d)
    sub, _ = _submuestra(rgb)
    bg = _fondo(sub)
    od = _od(sub, bg)
    x = od[od.sum(1) > OD_TEJIDO]
    avisos = []
    if len(x) < 500:
        C, res = _separar(x if len(x) else np.zeros((1, 3)), H0, D0)
        return {"h": H0, "d": D0, "bg": bg, "max_h": 1.0, "metodo_h": "CD16 (poco tejido)",
                "metodo_d": "estandar (poco tejido)", "n_dab": 0, "err_sep": float(np.median(res) * 100),
                "avisos": ["poco tejido: vectores de referencia"], "n_tejido": len(x)}
    # --- hematoxilina: extremo de Macenko asignado con las DOS referencias, luego refinado con promedio
    v1, v2 = _extremos_macenko(x)
    he = v1 if _ang(v1, H0) + _ang(v2, D0) <= _ang(v2, H0) + _ang(v1, D0) else v2
    h, metodo_h = (he, "propia") if _ang(he, H0) <= ANG_MAX_H else (H0, "CD16")
    if metodo_h == "CD16":
        avisos.append(f"hematoxilina estimada a {_ang(he, H0):.0f} grados de CD16: se usa la de CD16")
    C, _ = _separar(x, h, D0)
    domina_h = (C[:, 0] > 0.10) & (C[:, 1] < 0.05)
    if domina_h.sum() >= 200:
        hr = _unit(x[domina_h].mean(0))
        if _ang(hr, H0) <= ANG_MAX_H:
            h, metodo_h = hr, "propia"
    # --- DAB: propia solo si hay suficientes pixeles claramente cafes
    C, _ = _separar(x, h, D0)
    rica = (C[:, 1] > 0.20) & (C[:, 1] > C[:, 0])
    n_dab = int(rica.sum())
    d, metodo_d = D0, "estandar (poca DAB para estimar su color)"
    de = D0
    if n_dab >= MIN_PIX_DAB:
        resto = x[rica] - np.outer(np.clip(C[rica, 0], 0, None), h)
        top = C[rica, 1] >= np.median(C[rica, 1])
        de = _unit(np.clip(resto[top], 0, None).mean(0))
        if _ang(de, D0) <= ANG_MAX_DAB:
            d, metodo_d = de, "propia"
        else:
            metodo_d = f"estandar (la propia salio a {_ang(de, D0):.0f} grados)"
    # --- se queda la separacion que mejor explica los pixeles
    cands = {"elegida": (h, d), "DAB estandar": (h, D0), "vectores CD16": (H0, D0)}
    errs = {k: float(np.median(_separar(x, *v)[1])) for k, v in cands.items()}
    mejor = min(errs, key=errs.get)
    if mejor != "elegida" and errs[mejor] < errs["elegida"] * 0.9:
        h, d = cands[mejor]
        if mejor == "vectores CD16":
            metodo_h = "CD16 (menor error de separacion)"
        metodo_d = "estandar (menor error de separacion)" if mejor in ("DAB estandar", "vectores CD16") else metodo_d
    C, res = _separar(x, h, d)
    # alternativa razonable de hematoxilina (para medir la sensibilidad): pixeles con H aun mas pura
    C2, _ = _separar(x, h, d)
    pura = (C2[:, 0] > 0.20) & (C2[:, 1] < 0.02)
    h_alt = _unit(x[pura].mean(0)) if pura.sum() >= 200 else h
    d_alt = D0 if metodo_d == "propia" else (de if n_dab >= MIN_PIX_DAB and _ang(de, D0) <= ANG_MAX_DAB else D0)
    return {"h": _unit(h), "d": _unit(d), "bg": bg, "max_h": float(max(np.percentile(np.clip(C[:, 0], 0, None), 99), 1e-3)),
            "metodo_h": metodo_h, "metodo_d": metodo_d, "n_dab": n_dab, "err_sep": float(np.median(res) * 100),
            "avisos": avisos, "n_tejido": len(x), "_h_alt": h_alt, "_d_alt": d_alt}


def objetivo_macenko(rutas_h, rutas_dab):
    """Hematoxilina (vector, intensidad, fondo) = mediana de las imagenes de CD16;
    color de la DAB = el de Referencia_<MARCADOR> si ahi hay DAB suficiente; si no, el estandar."""
    eh = [estimar_vectores(_leer_rgb(r)) for r in rutas_h]
    ed = [estimar_vectores(_leer_rgb(r)) for r in rutas_dab] or eh
    con_dab = [e for e in ed if e["metodo_d"] == "propia"]
    med = lambda L, k: np.median(np.array([e[k] for e in L]), axis=0)
    d = _unit(med(con_dab, "d")) if con_dab else _unit(VECTOR_DAB_CD16)
    return {"h": _unit(med(eh, "h")), "max_h": float(med(eh, "max_h")), "bg": med(eh, "bg"), "d": d,
            "max_d": 0.0, "n_h": len(eh), "n_d": len(ed),
            "dab_de": (f"{len(con_dab)} de {len(ed)} imagenes de referencia con DAB suficiente" if con_dab
                       else "color estandar (las imagenes de referencia tienen poca DAB para estimar su color)")}


def _reconstruir(C, T, bg_t):
    return np.clip(np.round(bg_t * np.power(10.0, -(C @ T))), 0, 255)


def normalizar_conservando_dab(rgb, objetivo):
    """(rgb normalizada uint8, info). La DAB de cada pixel se conserva; solo cambia la hematoxilina."""
    e = estimar_vectores(rgb)
    Ht, Dt = _unit(objetivo["h"]), _unit(objetivo["d"])
    bg_t = np.asarray(objetivo["bg"], float)
    M = np.vstack([e["h"], e["d"]])
    P = M.T @ np.linalg.inv(M @ M.T)
    fh = float(np.clip(objetivo["max_h"] / e["max_h"], *FACTOR_H_LIMITES))
    # evitar saturar (pixeles negros) por escalar la hematoxilina
    sub, _ = _submuestra(rgb)
    od_s = _od(sub, e["bg"])
    C_s = np.clip(od_s @ P, 0, None)
    sat0 = float((sub.reshape(-1, 3).min(1) <= 1).mean())
    while fh > 1.0:
        sat = float((_reconstruir(C_s, np.vstack([Ht * fh, Dt]), bg_t).min(1) <= 1).mean())
        if sat <= sat0 + 0.002:
            break
        fh = max(1.0, fh * 0.9)
    T = np.vstack([Ht * fh, Dt])
    out = np.empty(rgb.shape, np.uint8)
    for y0 in range(0, rgb.shape[0], 256):
        blk = rgb[y0:y0 + 256]
        C = np.clip(_od(blk, e["bg"]) @ P, 0, None)
        out[y0:y0 + 256] = _reconstruir(C, T, bg_t).reshape(blk.shape).astype(np.uint8)
    info = {"factor_h": round(fh, 3), "ang_h": round(_ang(e["h"], Ht), 1), "ang_dab": round(_ang(e["d"], Dt), 1),
            "metodo_h": e["metodo_h"], "metodo_d": e["metodo_d"], "err_sep": e["err_sep"], "avisos": e["avisos"],
            "_e": e}
    return out, info


def verificar_dab(rgb_orig, rgb_guardada, e, objetivo):
    """Compara la DAB original (vectores propios) con la que leera QuPath en la imagen GUARDADA (vectores del
    PRESET = objetivo), pixel a pixel. Tambien mide la confiabilidad de la DAB original."""
    a, paso = _submuestra(rgb_orig)
    b = rgb_guardada[::paso, ::paso][:a.shape[0], :a.shape[1]]
    od_a = _od(a, e["bg"])
    tejido = od_a.sum(1) > OD_TEJIDO
    Ca, res = _separar(od_a, e["h"], e["d"])
    Cb, _ = _separar(_od(b, np.asarray(objetivo["bg"], float)), objetivo["h"], objetivo["d"])
    forma = a.shape[:2]
    suave = lambda c: _suavizar(np.clip(c, 0, None).reshape(forma)).ravel()   # escala de celula, no de pixel
    da, db = suave(Ca[:, 1]), suave(Cb[:, 1])
    pos_a, pos_b = (da > UMBRAL_DAB_PIXEL) & tejido, (db > UMBRAL_DAB_PIXEL) & tejido
    n_a, n_tej = int(pos_a.sum()), max(int(tejido.sum()), 1)
    perdida = 100 * float((pos_a & ~pos_b & (da - db > CAMBIO_MIN_DAB)).sum()) / max(n_a, 1)
    ganancia = 100 * float((~pos_a & pos_b & (db - da > CAMBIO_MIN_DAB)).sum()) / max(n_a, 1)
    inten = 100 * (float(db[pos_a].mean()) / float(da[pos_a].mean()) - 1) if n_a else 0.0
    # sensibilidad: pixeles DAB+ que cambian con otros vectores razonables (H de Macenko, DAB estandar)
    sens = 0.0
    for h2, d2 in ((e["h"], e.get("_d_alt", e["d"])), (e.get("_h_alt", e["h"]), e["d"])):
        if _ang(h2, e["h"]) < 0.5 and _ang(d2, e["d"]) < 0.5:
            continue
        C2, _ = _separar(od_a, h2, d2)
        d2s = suave(C2[:, 1])
        p2 = (d2s > UMBRAL_DAB_PIXEL) & tejido
        sens = max(sens, 100 * float(((p2 != pos_a) & (np.abs(d2s - da) > CAMBIO_MIN_DAB)).sum()) / max(n_a, 1))
    err_dab = float(np.median(res[pos_a]) * 100) if n_a else float("nan")
    mapa = np.full(forma + (3,), 255, np.uint8)                  # para la imagen de revision
    pa, pb = pos_a.reshape(forma), pos_b.reshape(forma)
    perd = (pos_a & ~pos_b & (da - db > CAMBIO_MIN_DAB)).reshape(forma)
    gan = (~pos_a & pos_b & (db - da > CAMBIO_MIN_DAB)).reshape(forma)
    mapa[pa | pb] = (150, 110, 60)        # DAB conservada (cafe)
    mapa[perd] = (230, 30, 30)            # DAB perdida (rojo)
    mapa[gan] = (30, 170, 30)             # DAB generada (verde)
    return {"dab_original_pct_tejido": round(100 * n_a / n_tej, 3),
            "dab_normalizada_pct_tejido": round(100 * float(pos_b.sum()) / n_tej, 3),
            "dab_perdida_pct": round(perdida, 2), "dab_generada_pct": round(ganancia, 2),
            "cambio_intensidad_dab_pct": round(inten, 2), "error_separacion_pct": round(e["err_sep"], 1),
            "error_separacion_en_dab_pct": round(err_dab, 1) if np.isfinite(err_dab) else "",
            "sensibilidad_dab_pct": round(sens, 1), "_mapa": mapa, "_a": a, "_b": b, "_n_a": n_a}


def estado_normalizacion(v, info):
    fallas, avisos = [], []
    n_a = v["_n_a"]
    if n_a >= 50:
        if v["dab_perdida_pct"] > TOL_PERDIDA:
            fallas.append(f"pierde {v['dab_perdida_pct']:.1f} % de los pixeles DAB+")
        if v["dab_generada_pct"] > TOL_GANANCIA:
            fallas.append(f"genera {v['dab_generada_pct']:.1f} % de pixeles DAB+ nuevos")
        if abs(v["cambio_intensidad_dab_pct"]) > TOL_INTENSIDAD:
            fallas.append(f"la intensidad de la DAB cambia {v['cambio_intensidad_dab_pct']:+.1f} %")
        if v["sensibilidad_dab_pct"] > SENSIBILIDAD_AVISO:
            avisos.append(f"la DAB depende de los vectores: {v['sensibilidad_dab_pct']:.0f} % de los pixeles DAB+ "
                          f"cambia con otros vectores razonables")
    elif v["dab_normalizada_pct_tejido"] - v["dab_original_pct_tejido"] > 0.5:
        fallas.append("aparece DAB donde casi no habia")
    if v["error_separacion_pct"] > ERR_SEP_AVISO:
        avisos.append(f"separacion de colores con {v['error_separacion_pct']:.0f} % de error (hay un tercer color: "
                      f"pigmento, restos, otra tincion?)")
    if info["metodo_h"].startswith("CD16"):
        avisos.append("no se pudo estimar su hematoxilina (se uso la de CD16)")
    if info["factor_h"] in FACTOR_H_LIMITES:
        avisos.append(f"ajuste de hematoxilina en el limite (x{info['factor_h']})")
    avisos += info.get("avisos", [])
    estado = "FALLA" if fallas else ("AVISO" if avisos else "OK")
    return estado, "; ".join(fallas + avisos)


def imagen_revision(v, ruta_png, titulo):
    """original | normalizada | mapa (cafe = DAB conservada, rojo = perdida, verde = generada)."""
    try:
        from PIL import ImageDraw
        tiras = [v["_a"], v["_b"], v["_mapa"]]
        h = min(t.shape[0] for t in tiras)
        img = Image.fromarray(np.hstack([t[:h] for t in tiras]).astype(np.uint8))
        if img.width > 2400:
            img = img.resize((2400, int(img.height * 2400 / img.width)))
        lienzo = Image.new("RGB", (img.width, img.height + 22), "white")
        lienzo.paste(img, (0, 22))
        ImageDraw.Draw(lienzo).text((4, 4), titulo + "   |  original  |  normalizada  |  mapa: cafe = DAB conservada, "
                                    "rojo = perdida, verde = generada", fill=(0, 0, 0))
        os.makedirs(os.path.dirname(ruta_png), exist_ok=True)
        lienzo.save(ruta_png)
    except Exception as ex:
        print(f"[000]   (no se pudo guardar la imagen de revision: {ex})")



def es_lamina(nombre):
    n = nombre.lower()
    if n.endswith((".ome.tif", ".ome.tiff")):
        return True
    return n.endswith(LAMINAS)


def es_imagen(nombre):
    n = nombre.lower()
    if n.startswith(".") or "__contexto_ds" in n:
        return False
    raiz = os.path.splitext(n)[0]
    if raiz.endswith(("_thumbnail", "_macro", "_label", "_overview")):
        return False
    return es_lamina(n) or n.endswith(RASTER)


def buscar_origen(args):
    if args.origen:
        if not os.path.isdir(args.origen):
            sys.exit(f"[000] No existe la carpeta {args.origen}")
        return os.path.abspath(args.origen)
    bases = [os.getcwd(), os.path.dirname(os.getcwd()), os.path.dirname(os.path.abspath(__file__)),
             os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
    cand = []
    for b in dict.fromkeys(bases):
        for prof in ("Output_*", os.path.join("*", "Output_*")):
            cand += [c for c in glob.glob(os.path.join(b, prof)) if os.path.isdir(c)]
    cand = sorted(dict.fromkeys(os.path.abspath(c) for c in cand if not c.rstrip("/\\").endswith(SUFIJO)))
    if args.marcador:
        hall = [c for c in cand if os.path.basename(c).lower() == f"output_{args.marcador}".lower()] or \
               [c for c in cand if _norm_carpeta(os.path.basename(c)) == _norm_carpeta(f"output_{args.marcador}")]
        if not hall:
            sys.exit(f"[000] No encontre Output_{args.marcador}. Usa --origen \"ruta\". "
                     f"Encontradas: {[os.path.basename(c) for c in cand]}")
        return hall[0]
    if not cand:
        sys.exit("[000] No encontre carpetas Output_* aqui. Usa --origen \"ruta\" o --marcador CD16.")
    if len(cand) == 1:
        return cand[0]
    print("[000] Carpetas encontradas:")
    for k, c in enumerate(cand, 1):
        print(f"   {k}) {c}")
    r = input("[000] Numero de la carpeta a usar: ").strip()
    if not r.isdigit() or not 1 <= int(r) <= len(cand):
        sys.exit("[000] Opcion no valida.")
    return cand[int(r) - 1]


def listar(origen):
    out = []
    for raiz, dirs, archivos in os.walk(origen):
        dirs[:] = [d for d in dirs if d.lower() not in EXCLUIR_DIRS and not d.lower().endswith("_files")
                   and not d.startswith(".")]
        out += [os.path.join(raiz, a) for a in sorted(archivos) if es_imagen(a)]
    return sorted(out)


def aumento_de(nombre):
    m = PATRON_AUMENTO.search(os.path.basename(nombre))
    return int(m.group(1)) if m else None


def tamano(ruta):
    try:
        with Image.open(ruta) as im:
            return im.size
    except Exception:
        return None


def escala_nuclear(ruta):
    """Tamano tipico de los nucleos (px), estable ante el aumento (LoG de la hematoxilina)."""
    try:
        import ts_common as tc
        with Image.open(ruta) as im:
            rgb = np.asarray(im.convert("RGB"))
        return float(tc.escala_nuclear_px(rgb))
    except Exception:
        return float("nan")


def acompanantes(ruta):
    base = os.path.splitext(ruta)[0]
    return [c for c in (base, base + "_files",
                        os.path.join(os.path.dirname(ruta), "_" + os.path.basename(base) + "_"))
            if os.path.isdir(c)]


def guardar(im, dst, info, factor, calidad_jpg=95):
    ext = os.path.splitext(dst)[1].lower()
    kw = {}
    dpi = info.get("dpi")
    if dpi:
        try:
            kw["dpi"] = (float(dpi[0]) * factor, float(dpi[1]) * factor)   # mas pixeles en el mismo campo
        except Exception:
            pass
    if ext in (".jpg", ".jpeg"):
        kw.update(quality=calidad_jpg, subsampling=0)
        im = im.convert("RGB")
    elif ext in (".tif", ".tiff"):
        kw["compression"] = "tiff_lzw"
    elif ext == ".png":
        kw["compress_level"] = 6
    im.save(dst, **kw)


def nombre_marcador(origen, args):
    """MV13_5P_Inmunes: nombre canonico (Lag-3 -> LAG3, FoxP3 -> FOXP3, CD279 -> PD1), el mismo que usan 00/04m/06."""
    import ts_common as tc
    canon = getattr(tc, "canonizar_marcador", lambda m: str(m).strip().upper().replace("-", ""))
    reconocer = getattr(tc, "reconocer_marcador", lambda n: None)
    if es_cd16_evaluacion(origen):          # MV13_5P: Output_CD16EVAL / Output_CD16_Evaluación -> CD16EVAL
        return MARCADOR_CD16_EVALUACION
    if args.marcador:
        return canon(args.marcador)
    b = os.path.basename(origen.rstrip("/\\"))
    return reconocer(b) or (b.split("_", 1)[-1].upper().replace("-", "") if "_" in b else b.upper())


def tipo_de(marcador, forzado=None):
    import ts_common as tc
    if forzado and forzado != "auto":
        return "molecular" if forzado in ("molecular", "tumoral") else forzado
    t = tc.CATALOGO_MARCADORES.get(marcador)
    if t == "inmune":
        return "inmune"
    if t == "tumoral":
        return "molecular"
    return "desconocido"


def buscar_carpeta(nombre, origen):
    """Carpeta 'nombre' (sin distinguir mayusculas) junto a Output_X, dentro, o en la de scripts."""
    bases = [os.path.dirname(origen.rstrip("/\\")), origen, os.getcwd(), os.path.dirname(os.path.abspath(__file__)),
             os.path.dirname(os.path.dirname(origen.rstrip("/\\")))]
    for b in dict.fromkeys(bases):
        try:
            for d in os.listdir(b):
                if d.lower() == nombre.lower() and os.path.isdir(os.path.join(b, d)):
                    return os.path.join(b, d)
        except Exception:
            pass
    # MV13_5P_Inmunes: Referencia_Lag-3 / Referencia_FoxP3 valen para LAG3 / FOXP3 (mismo marcador escrito distinto)
    if nombre.lower().startswith("referencia_"):
        import ts_common as tc
        if not hasattr(tc, "canonizar_marcador"):
            return None
        mk = tc.canonizar_marcador(nombre.split("_", 1)[1])
        for b in dict.fromkeys(bases):
            try:
                for d in os.listdir(b):
                    if (d.lower().startswith("referencia") and os.path.isdir(os.path.join(b, d))
                            and tc.reconocer_marcador(d[len("referencia"):]) == mk):
                        return os.path.join(b, d)
            except Exception:
                pass
    return None


def imagenes_de(carpeta, maximo=8):
    out = []
    for raiz, dirs, archivos in os.walk(carpeta):
        dirs[:] = [d for d in dirs if not d.startswith(".") and not d.lower().startswith("qupath")]
        out += [os.path.join(raiz, a) for a in sorted(archivos) if es_imagen(a) and not es_lamina(a)]
    if len(out) > maximo:                       # muestra repartida, reproducible
        idx = np.linspace(0, len(out) - 1, maximo).round().astype(int)
        out = [out[i] for i in idx]
    return out


def referencia_cd16(origen):
    """(ancho_ref, alto_ref, aumento, carpeta) del 000 de CD16, o None."""
    c = buscar_carpeta("Output_CD16" + SUFIJO, origen)
    if not c:
        return None
    regs = glob.glob(os.path.join(c, "ajuste_tamano_*.csv"))
    try:
        R = pd.read_csv(regs[0], encoding="utf-8-sig") if regs else None
    except Exception:
        R = None
    if R is not None and "ancho_ref" in R:
        w = int(pd.to_numeric(R["ancho_ref"], errors="coerce").dropna().iloc[0])
        hs = pd.to_numeric(R.get("alto_nuevo"), errors="coerce").dropna() if "alto_nuevo" in R else pd.Series(dtype=float)
        ws = pd.to_numeric(R.get("ancho_nuevo"), errors="coerce").dropna() if "ancho_nuevo" in R else pd.Series(dtype=float)
        h = int(hs[ws == w].mode().iloc[0]) if len(hs[ws == w]) else None
        auns = [aumento_de(x) for x in R["imagen"].astype(str) if aumento_de(x)]
        return w, h, (Counter(auns).most_common(1)[0][0] if auns else None), c
    ims = imagenes_de(c, 20)
    if ims:
        t = Counter(tamano(r) for r in ims).most_common(1)[0][0]
        return t[0], t[1], None, c
    return None


def preparar_macenko(origen, marcador):
    """Objetivo de normalizacion o (None, motivo)."""
    import ts_common as tc
    ref_m = buscar_carpeta(f"Referencia_{marcador}", origen)
    if not ref_m:
        return None, (f"no encontre la carpeta Referencia_{marcador} (junto a {os.path.basename(origen)}). "
                      f"Crea esa carpeta con 1-3 imagenes de referencia de {marcador}.")
    rut_d = imagenes_de(ref_m, 5)
    if not rut_d:
        return None, f"la carpeta {ref_m} no tiene imagenes"
    ref_h = buscar_carpeta("Referencia_CD16", origen)
    rut_h = imagenes_de(ref_h, 5) if ref_h else []
    fuente_h = f"Referencia_CD16 ({len(rut_h)} imagenes)"
    if not rut_h:
        c16 = buscar_carpeta("Output_CD16" + SUFIJO, origen)
        rut_h = imagenes_de(c16, 8) if c16 else []
        fuente_h = f"Output_CD16{SUFIJO} ({len(rut_h)} imagenes)"
    if not rut_h:
        rut_h = rut_d
        fuente_h = (f"Referencia_{marcador} (AVISO: no encontre Referencia_CD16 ni Output_CD16{SUFIJO}; la "
                    f"hematoxilina no queda igualada a la de CD16)")
    obj = objetivo_macenko(rut_h, rut_d)
    obj["fuente_h"] = fuente_h
    obj["fuente_dab"] = f"{os.path.basename(ref_m)} ({len(rut_d)} imagenes): {obj['dab_de']}"
    return obj, ""


def normalizar_archivo(ruta, objetivo, carpeta_revision=None, nombre_rel=""):
    """Normaliza la imagen (ya reescalada) conservando la DAB y VERIFICA el archivo guardado."""
    with Image.open(ruta) as im:
        info = dict(im.info)
        rgb = np.asarray(im.convert("RGB"))
    out, inf = normalizar_conservando_dab(rgb, objetivo)
    guardar(Image.fromarray(out), ruta, info, 1.0, calidad_jpg=CALIDAD_JPG_NORMALIZADA)
    v = verificar_dab(rgb, _leer_rgb(ruta), inf["_e"], objetivo)      # lo que realmente quedo en disco
    estado, motivo = estado_normalizacion(v, inf)
    fila = {"macenko": "si", "macenko_version": objetivo.get("version", MACENKO_VERSION), "normalizacion_estado": estado,
            "normalizacion_motivo": motivo, "macenko_factor_h": inf["factor_h"], "macenko_ang_h": inf["ang_h"],
            "macenko_ang_dab": inf["ang_dab"], "hematoxilina_usada": inf["metodo_h"], "dab_usada": inf["metodo_d"],
            "macenko_aviso": "; ".join(inf["avisos"])}
    fila.update({k: x for k, x in v.items() if not k.startswith("_")})
    if estado != "OK" and carpeta_revision:
        png = os.path.join(carpeta_revision, re.sub(r"[\\/:]+", "__", os.path.splitext(nombre_rel)[0]) + ".png")
        imagen_revision(v, png, f"{nombre_rel}  [{estado}] {motivo[:150]}")
        fila["imagen_revision"] = os.path.relpath(png, os.path.dirname(carpeta_revision))
    return fila


def reporte_normalizacion(R, destino, marcador):
    """reporte_normalizacion_<M>.csv (todas) + imagenes_con_fallas_normalizacion_<M>.txt (FALLA / AVISO)."""
    cols = ["imagen", "subcarpeta", "normalizacion_estado", "normalizacion_motivo", "dab_perdida_pct",
            "dab_generada_pct", "cambio_intensidad_dab_pct", "dab_original_pct_tejido", "dab_normalizada_pct_tejido",
            "error_separacion_pct", "error_separacion_en_dab_pct", "sensibilidad_dab_pct", "hematoxilina_usada",
            "dab_usada", "macenko_factor_h", "macenko_ang_h", "macenko_ang_dab", "imagen_revision"]
    N = R[R.get("macenko", pd.Series(dtype=str)).astype(str) == "si"].copy()
    if N.empty:
        return
    for c in cols:
        if c not in N:
            N[c] = ""
    orden = {"FALLA": 0, "AVISO": 1, "OK": 2}
    N["_o"] = N["normalizacion_estado"].map(orden).fillna(3)
    N["_p"] = pd.to_numeric(N["dab_perdida_pct"], errors="coerce").fillna(0) + \
        pd.to_numeric(N["dab_generada_pct"], errors="coerce").fillna(0)
    N = N.sort_values(["_o", "_p"], ascending=[True, False])
    f_csv = os.path.join(destino, f"reporte_normalizacion_{marcador}.csv")
    N[cols].to_csv(f_csv, index=False, encoding="utf-8-sig")
    cuenta = N["normalizacion_estado"].value_counts()
    num = lambda c: pd.to_numeric(N[c], errors="coerce")
    lineas = [f"Normalizacion Macenko ({MACENKO_VERSION}) - {marcador} - {datetime.now():%Y-%m-%d %H:%M}",
              f"Imagenes normalizadas: {len(N)}  |  OK {cuenta.get('OK', 0)}  |  AVISO {cuenta.get('AVISO', 0)}  |  "
              f"FALLA {cuenta.get('FALLA', 0)}",
              f"DAB perdida: mediana {num('dab_perdida_pct').median():.2f} %, maxima {num('dab_perdida_pct').max():.2f} %  |  "
              f"DAB generada: mediana {num('dab_generada_pct').median():.2f} %, maxima {num('dab_generada_pct').max():.2f} %",
              "",
              "Que significa cada columna:",
              "  dab_perdida_pct      % de los pixeles DAB+ de la imagen original que dejan de serlo en la normalizada",
              "  dab_generada_pct     pixeles DAB+ nuevos en la normalizada (en % de los DAB+ originales)",
              "  cambio_intensidad    cambio de la intensidad media de la DAB en los pixeles DAB+ originales",
              "  error_separacion     que tan bien explican 'hematoxilina + DAB' los colores de la imagen",
              "                       (alto = hay un tercer color: pigmento, restos, otra tincion)",
              "  sensibilidad_dab     % de pixeles DAB+ que cambian si se usan otros vectores razonables",
              "                       (alto = la DAB de esa imagen es incierta incluso SIN normalizar)",
              f"  FALLA: perdida > {TOL_PERDIDA} %, generada > {TOL_GANANCIA} % o intensidad +-{TOL_INTENSIDAD} %",
              f"  AVISO: error de separacion > {ERR_SEP_AVISO} %, sensibilidad > {SENSIBILIDAD_AVISO} %, hematoxilina no",
              "         estimable o ajuste de hematoxilina en el limite",
              "  Las imagenes con FALLA o AVISO tienen una imagen de comparacion en revision_normalizacion/",
              "  (original | normalizada | mapa: cafe = DAB conservada, rojo = perdida, verde = generada).", ""]
    malas = N[N["normalizacion_estado"] != "OK"]
    if malas.empty:
        lineas.append("Ninguna imagen con falla ni aviso.")
    for _, x in malas.iterrows():
        lineas.append(f"[{x['normalizacion_estado']}] {os.path.join(str(x['subcarpeta']), str(x['imagen'])).lstrip(os.sep)}")
        lineas.append(f"     DAB perdida {x['dab_perdida_pct']} % | generada {x['dab_generada_pct']} % | intensidad "
                      f"{x['cambio_intensidad_dab_pct']} % | error separacion {x['error_separacion_pct']} % | "
                      f"sensibilidad {x['sensibilidad_dab_pct']} %")
        lineas.append(f"     {x['normalizacion_motivo']}")
    f_txt = os.path.join(destino, f"imagenes_con_fallas_normalizacion_{marcador}.txt")
    with open(f_txt, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lineas) + "\n")
    print(f"[000] Normalizacion: OK {cuenta.get('OK', 0)} | AVISO {cuenta.get('AVISO', 0)} | FALLA {cuenta.get('FALLA', 0)}"
          f"  ->  {os.path.basename(f_txt)} y {os.path.basename(f_csv)}")


def correccion_nuclear(validas, w_ref, h_ref, origen, tol=0.10, maximo=6):
    """{(w, h): factor extra} para los tamanos distintos al nativo, igualando el tamano nuclear a CD16."""
    import ts_common as tc
    c16 = buscar_carpeta("Output_CD16" + SUFIJO, origen)
    if not c16:
        return {}
    def esc(r):
        try:
            with Image.open(r) as im:
                return float(tc.escala_nuclear_px(np.asarray(im.convert("RGB"))))
        except Exception:
            return np.nan
    s16 = [esc(r) for r in imagenes_de(c16, maximo)]
    s16 = float(np.nanmedian(s16)) if np.isfinite(s16).any() else np.nan
    if not np.isfinite(s16):
        return {}
    out = {}
    grupos = {}
    for r, t in validas.items():
        if t != (w_ref, h_ref) and abs((t[0] / t[1]) / (w_ref / h_ref) - 1) <= TOL_PROPORCION:
            grupos.setdefault(t, []).append(r)
    for t, rs in grupos.items():
        idx = np.linspace(0, len(rs) - 1, min(maximo, len(rs))).round().astype(int)
        v = [esc(rs[i]) * (w_ref / t[0]) for i in idx]
        v = [x for x in v if np.isfinite(x)]
        if not v:
            continue
        q = float(np.median(v)) / s16
        print(f"[000] Tamano {t[0]}x{t[1]} llevado a {w_ref} px: nucleos {q:.2f} veces los de CD16")
        if abs(q - 1) > tol:
            out[t] = float(np.clip(1.0 / q, 0.5, 2.0))
            print(f"[000]   -> se corrige el factor x{out[t]:.3f} (el campo no era el mismo; ancho final "
                  f"~{int(round(t[0] * w_ref / t[0] * out[t]))} px). Apagar: AJUSTE_NUCLEAR = False")
    return out


def comparar_escala_cd16(destino, origen):
    """Tamano nuclear tipico (px) de este marcador vs CD16 ajustada."""
    import ts_common as tc
    c16 = buscar_carpeta("Output_CD16" + SUFIJO, origen)
    if not c16 or os.path.abspath(c16) == os.path.abspath(destino):
        return None
    def med(rutas):
        v = []
        for r in rutas:
            try:
                with Image.open(r) as im:
                    v.append(float(tc.escala_nuclear_px(np.asarray(im.convert("RGB")))))
            except Exception:
                pass
        v = [x for x in v if np.isfinite(x)]
        return float(np.median(v)) if v else np.nan
    a, b = med(imagenes_de(destino, 6)), med(imagenes_de(c16, 6))
    return a, b


def perfiles_preliminares(destino, w_ref, marcador):
    import ts_common as tc
    ims = imagenes_de(destino, 10 ** 9)
    f = tc.PERFIL_PX_ANCHO_REF / float(w_ref) if w_ref else None
    filas = []
    for k, r in enumerate(ims, 1):
        try:
            res = tc.perfil_por_pixeles(r, factor=f)
        except Exception as e:
            res = {"perfil": "indeterminado", "motivo": f"error {type(e).__name__}"}
        filas.append({"imagen": os.path.basename(r), "perfil_preliminar": res.get("perfil"),
                      "confianza": res.get("confianza", np.nan), "subcarpeta": os.path.relpath(os.path.dirname(r), destino)})
        if k % 10 == 0 or k == len(ims):
            print(f"[000]   perfil preliminar {k}/{len(ims)}", flush=True)
    T = pd.DataFrame(filas)
    f_out = os.path.join(destino, f"perfiles_preliminares_{marcador}.csv")
    T.to_csv(f_out, index=False, encoding="utf-8-sig")
    return T, f_out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--origen", default=None, help="carpeta Output_XXX (ruta completa)")
    ap.add_argument("--marcador", default=None, help="CD16, CD56... (busca Output_<marcador>)")
    ap.add_argument("--ancho", type=int, default=None, help="ancho de referencia en px (default: el mas comun)")
    ap.add_argument("--aumento", type=int, default=None, help="aumento de referencia (default: el mas comun en los nombres)")
    ap.add_argument("--destino", default=None, help="carpeta de salida (default: Output_XXX_Ajustada al lado)")
    ap.add_argument("--simular", action="store_true", help="solo muestra que haria")
    ap.add_argument("--rehacer", action="store_true", help="vuelve a procesar todo")
    ap.add_argument("--tipo", choices=["auto", "inmune", "molecular"], default="auto",
                    help="tipo del marcador (auto: por su nombre)")
    ap.add_argument("--normalizar", choices=["auto", "si", "no"], default=NORMALIZAR)
    ap.add_argument("--sin-escala-cd16", action="store_true", help="no tomar el tamano de CD16")
    ap.add_argument("--sin-perfil", action="store_true", help="sin perfil preliminar")
    args = ap.parse_args()

    origen = buscar_origen(args)
    destino = os.path.abspath(args.destino) if args.destino else origen.rstrip("/\\") + SUFIJO
    imagenes = listar(origen)
    print(f"[000] Origen : {origen}\n[000] Destino: {destino}\n[000] Imagenes: {len(imagenes)}")
    if not imagenes:
        sys.exit("[000] No hay imagenes.")
    marcador = nombre_marcador(origen, args)
    eval16 = es_cd16_evaluacion(origen)     # MV13_5P: CD16 de evaluacion (el entrenamiento no se toca)
    if eval16:
        if _norm_carpeta(os.path.basename(destino)) == "output cd16 ajustada":
            sys.exit("[000] El destino seria Output_CD16_Ajustada (ENTRENAMIENTO): no se escribe ahi. "
                     "Quita --destino para usar la carpeta _Ajustada de la evaluacion.")
        print(f"[000] CD16 de EVALUACION -> marcador {MARCADOR_CD16_EVALUACION}: se trata como cualquier marcador inmune "
              f"(su Macenko y su preset {MARCADOR_CD16_EVALUACION}). El entrenamiento de CD16 no se modifica.")
    tipo = tipo_de(marcador, args.tipo)
    if tipo == "desconocido":
        print(f"[000] AVISO: no conozco el marcador '{marcador}' (CATALOGO_MARCADORES de ts_common). Lo trato como "
              f"MOLECULAR (sin normalizar). Si es inmune: --tipo inmune.")
        tipo = "molecular"
    normalizar = (args.normalizar == "si") or (args.normalizar == "auto" and tipo == "inmune" and marcador != "CD16")
    if args.normalizar == "si" and tipo == "molecular":
        print("[000] AVISO: normalizar un marcador MOLECULAR aplana 1+/2+/3+. Se hace porque lo pediste (--normalizar si).")
    print(f"[000] Marcador: {marcador} | tipo: {tipo} | normalizacion Macenko: {'SI' if normalizar else 'no'}")
    objetivo = None
    if normalizar:
        objetivo, motivo = preparar_macenko(origen, marcador)
        if objetivo is None and eval16 and buscar_carpeta("Referencia_CD16", origen):
            print(f"[000] No hay Referencia_{marcador}: la DAB se toma de Referencia_CD16 (mismo anticuerpo).")
            objetivo, motivo = preparar_macenko(origen, "CD16")
        if objetivo is not None and eval16:      # version propia: rehace lo que hicieron las pruebas anteriores
            objetivo["version"] = MACENKO_VERSION + "_" + MARCADOR_CD16_EVALUACION
        if objetivo is None:
            sys.exit(f"[000] Normalizacion: {motivo}")
        print(f"[000] Macenko | hematoxilina de {objetivo['fuente_h']} | DAB de {objetivo['fuente_dab']}")
    ref16 = None
    if marcador != "CD16" and ESCALA_COMO_CD16 and not args.sin_escala_cd16 and not args.ancho:
        ref16 = referencia_cd16(origen)
        if ref16:
            print(f"[000] Escala como CD16: ancho de referencia {ref16[0]} px"
                  + (f", aumento {ref16[2]}X" if ref16[2] else "") + f" (de {ref16[3]})")
        else:
            print(f"[000] AVISO: no encontre Output_CD16{SUFIJO} junto a {os.path.basename(origen)}: el tamano de "
                  f"referencia sale de estas imagenes. Si tu campo es igual al de CD16 da igual; si no, usa --ancho.")

    tam = {r: tamano(r) for r in imagenes if not es_lamina(r)}
    validas = {r: t for r, t in tam.items() if t}
    if not validas:
        sys.exit("[000] Ninguna imagen se pudo abrir (solo laminas completas?).")
    # referencia: tamano mas comun (y su proporcion)
    cnt = Counter(validas.values())
    frecuentes = [t for t, n in cnt.items() if n >= max(1, 0.05 * len(validas))] or list(cnt)
    w_ref, h_ref = max(frecuentes, key=lambda t: (t[0] * t[1], cnt[t]))
    if args.ancho:
        h_ref = int(round(args.ancho * h_ref / w_ref)); w_ref = args.ancho
    elif ref16:
        h_ref = int(round(ref16[0] * h_ref / w_ref)); w_ref = ref16[0]
    prop_ref = w_ref / h_ref
    aumentos = [aumento_de(r) for r in validas if aumento_de(r)]
    aum_ref = args.aumento or (ref16[2] if ref16 and ref16[2] else None) or \
        (Counter(aumentos).most_common(1)[0][0] if aumentos else None)
    print(f"[000] Tamano de referencia: {w_ref} x {h_ref}" + (f" | aumento de referencia: {aum_ref}X" if aum_ref else ""))
    cuenta = Counter(validas.values())
    print("[000] Tamanos encontrados: " + ", ".join(f"{w}x{h} ({n})" for (w, h), n in cuenta.most_common()))

    corr_nuc = {}
    if marcador != "CD16" and AJUSTE_NUCLEAR and not args.ancho and ref16:
        corr_nuc = correccion_nuclear(validas, w_ref, h_ref, origen)
    # escala nuclear tipica de las imagenes que YA estan a la referencia (para las de otra proporcion)
    sig_ref = None
    raras = [r for r, (w, h) in validas.items() if abs((w / h) / prop_ref - 1) > TOL_PROPORCION]
    if raras:
        muestras = [r for r, t in validas.items() if t == (w_ref, h_ref)][:8]
        s = [escala_nuclear(r) for r in muestras]
        s = [x for x in s if np.isfinite(x)]
        sig_ref = float(np.median(s)) if s else None

    reg_f = os.path.join(destino, f"ajuste_tamano_{os.path.basename(origen)}.csv")
    previo = {}
    if os.path.exists(reg_f) and not args.rehacer:
        try:
            P = pd.read_csv(reg_f, encoding="utf-8-sig")
            previo = {str(r["ruta_original"]): r for _, r in P.iterrows()}
        except Exception:
            previo = {}

    filas, n_hechas, n_igual, n_salto = [], 0, 0, 0
    for k, r in enumerate(imagenes, 1):
        rel = os.path.relpath(r, origen)
        dst = os.path.join(destino, rel)
        fila = {"imagen": os.path.basename(r), "subcarpeta": os.path.dirname(rel), "ruta_original": r,
                "ruta_ajustada": dst, "tamano_bytes": os.path.getsize(r), "mtime": int(os.path.getmtime(r))}
        p = previo.get(r)
        if p is not None and os.path.exists(dst) and int(p["tamano_bytes"]) == fila["tamano_bytes"] \
                and int(p["mtime"]) == fila["mtime"] and int(p.get("ancho_ref", -1)) == w_ref \
                and str(p.get("macenko", "no")) == ("si" if normalizar else "no") \
                and (not normalizar or str(p.get("macenko_version", "")) == objetivo.get("version", MACENKO_VERSION)):
            filas.append(p.to_dict()); n_salto += 1
            continue
        if es_lamina(r):
            fila.update(ancho_original="", alto_original="", ancho_nuevo="", alto_nuevo="", factor=1.0,
                        motivo="lamina completa: copiada sin cambios", aviso="")
            if not args.simular:
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(r, dst)
                for ex in acompanantes(r):
                    dex = os.path.join(os.path.dirname(dst), os.path.basename(ex))
                    if not os.path.exists(dex):
                        shutil.copytree(ex, dex)
            filas.append({**fila, "ancho_ref": w_ref}); n_igual += 1
            continue
        t = validas.get(r)
        if t is None:
            fila.update(motivo="no se pudo abrir", aviso="REVISAR: archivo danado o formato raro", factor=np.nan)
            filas.append({**fila, "ancho_ref": w_ref})
            continue
        w, h = t
        aviso = ""
        if abs((w / h) / prop_ref - 1) <= TOL_PROPORCION:
            factor = w_ref / w; motivo = "mismo campo, otra resolucion" if abs(factor - 1) > TOL_FACTOR else "ya estaba a la referencia"
            if (w, h) in corr_nuc:
                factor *= corr_nuc[(w, h)]; motivo = f"otra resolucion + tamano nuclear como CD16 (x{corr_nuc[(w, h)]:.3f})"
        else:
            s = escala_nuclear(r)
            if sig_ref and np.isfinite(s) and s > 0:
                factor = float(np.clip(sig_ref / s, 0.25, 4.0)); motivo = "otra proporcion: escala por tamano nuclear"
            else:
                factor = 1.0; motivo = "otra proporcion: sin cambio"
            aviso = "REVISAR: proporcion distinta (posible recorte)"
        a = aumento_de(r)
        if aum_ref and a and a != aum_ref:
            factor *= aum_ref / a
            motivo += f" + aumento {a}X -> {aum_ref}X"
        nw, nh = max(1, int(round(w * factor))), max(1, int(round(h * factor)))
        fila.update(ancho_original=w, alto_original=h, ancho_nuevo=nw, alto_nuevo=nh, factor=round(factor, 4),
                    motivo=motivo, aviso=aviso, ancho_ref=w_ref)
        if not args.simular:
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if abs(factor - 1) <= TOL_FACTOR:
                shutil.copy2(r, dst); n_igual += 1
            else:
                with Image.open(r) as im:
                    info = dict(im.info)
                    if im.mode not in ("RGB", "RGBA", "L", "I;16", "I"):
                        im = im.convert("RGB")
                    filtro = Image.LANCZOS
                    nueva = im.resize((nw, nh), filtro)
                    guardar(nueva, dst, info, factor)
                n_hechas += 1
                print(f"[000]   {k}/{len(imagenes)} {rel}: {w}x{h} -> {nw}x{nh}  ({motivo})", flush=True)
            fila["macenko"] = "no"
            if normalizar:
                fila.update(normalizar_archivo(dst, objetivo, os.path.join(destino, "revision_normalizacion"), rel))
                print(f"[000]   {k}/{len(imagenes)} {rel}: Macenko [{fila['normalizacion_estado']}] "
                      f"DAB perdida {fila['dab_perdida_pct']} % / generada {fila['dab_generada_pct']} % | "
                      f"H {fila['hematoxilina_usada']} x{fila['macenko_factor_h']}, DAB {fila['dab_usada']}"
                      + (f" | {fila['normalizacion_motivo']}" if fila['normalizacion_estado'] != "OK" else ""),
                      flush=True)
        else:
            n_hechas += abs(factor - 1) > TOL_FACTOR
            if abs(factor - 1) > TOL_FACTOR or aviso:
                print(f"[000]   {rel}: {w}x{h} -> {nw}x{nh}  ({motivo}) {aviso}")
        filas.append(fila)

    if args.simular:
        print(f"\n[000] --simular: se reescalarian {int(n_hechas)} imagen(es); nada se escribio.")
        return
    os.makedirs(destino, exist_ok=True)
    R = pd.DataFrame(filas)
    R.to_csv(reg_f, index=False, encoding="utf-8-sig")
    print(f"\n[000] Reescaladas: {n_hechas} | copiadas sin cambio: {n_igual} | ya estaban hechas: {n_salto}")
    # verificacion: cada imagen original tiene su copia con el MISMO nombre y subcarpeta
    faltan = [os.path.relpath(r, origen) for r in imagenes
              if not os.path.exists(os.path.join(destino, os.path.relpath(r, origen)))]
    if faltan:
        print(f"[000] AVISO: {len(faltan)} imagen(es) sin copia en la carpeta ajustada: " + ", ".join(faltan[:10]))
    else:
        print(f"[000] Nombres verificados: las {len(imagenes)} imagenes estan en la carpeta ajustada con su "
              f"nombre original exacto (no se renombro ni se borro nada).")
    rev = R[R.get("aviso", pd.Series(dtype=str)).astype(str).str.startswith("REVISAR")] if "aviso" in R else []
    if len(rev):
        print(f"[000] {len(rev)} imagen(es) para revisar (ver columna 'aviso' del registro):")
        for _, x in rev.head(15).iterrows():
            print(f"         {x['imagen']}: {x['aviso']} ({x['motivo']})")
    print(f"[000] Registro: {reg_f}")
    if normalizar and "normalizacion_estado" in R:
        reporte_normalizacion(R, destino, marcador)
    if normalizar and objetivo is not None:
        import json
        h, d, bg = objetivo["h"], objetivo["d"], objetivo["bg"]
        js = {"marcador": marcador, "h": [round(float(x), 4) for x in h], "d": [round(float(x), 4) for x in d],
              "bg": [int(round(float(x))) for x in bg], "max_h": objetivo["max_h"], "max_d": objetivo["max_d"],
              "fuente_h": objetivo["fuente_h"], "fuente_dab": objetivo["fuente_dab"]}
        with open(os.path.join(destino, f"objetivo_macenko_{marcador}.json"), "w", encoding="utf-8") as fh:
            json.dump(js, fh, indent=1, ensure_ascii=False)
        print(f"[000] VECTORES de las imagenes normalizadas (ponlos en el PRESET '{marcador}' del 00 y del 06):\n"
              f"      h: {js['h']}, d: {js['d']}, bg: {js['bg']}\n"
              f"      (o estimalos en QuPath sobre una imagen de {os.path.basename(destino)}: deben salir casi iguales)"
              + (f"\n      El preset 'CD16' (entrenamiento) NO se toca." if eval16 else ""))
    if marcador != "CD16":
        try:
            r = comparar_escala_cd16(destino, origen)
        except Exception:
            r = None
        if r and np.isfinite(r[0]) and np.isfinite(r[1]) and r[1] > 0:
            q = r[0] / r[1]
            print(f"[000] Tamano nuclear tipico: {marcador} {r[0]:.2f} px | CD16 {r[1]:.2f} px (cociente {q:.2f})")
            if not 0.80 <= q <= 1.25:
                print(f"[000] AVISO: los nucleos de {marcador} miden {q:.2f} veces los de CD16 (lo normal entre "
                      f"imagenes es +-20 %). Puede ser biologia (tumor de nucleos grandes) o un aumento distinto. "
                      f"La medida fiable es la de los LINFOCITOS que imprime el 04m: si ahi tambien difiere > 15 %, "
                      f"revisa el aumento o usa --ancho {int(round(w_ref / q))}.")
    if PERFIL_PRELIMINAR and not args.sin_perfil:
        print("[000] Perfil preliminar por pixeles (orientativo; el definitivo lo da el 04m)...")
        T, f_out = perfiles_preliminares(destino, w_ref, marcador)
        print("[000] " + ", ".join(f"{p}: {n}" for p, n in T["perfil_preliminar"].astype(str).value_counts().sort_index().items()))
        print(f"[000] Perfiles preliminares: {f_out}")
    if eval16:
        print(f"[000] Listo (CD16 de EVALUACION = {marcador}). Trabaja desde ahora con {destino}\n"
              f"      Siguiente: proyecto de QuPath DENTRO de esa carpeta -> 00 (PRESET = '{marcador}') -> 01 -> 02 -> 04m\n"
              f"      -> 05 -> 06 (MARCADOR = '{marcador}') -> 07. NO uses 00a/00e (son del ENTRENAMIENTO de CD16).")
    elif marcador == "CD16":
        print(f"[000] Listo. Trabaja desde ahora con {destino}\n"
              f"      Siguiente: python 00a_seleccionar_cohortes.py --marcador CD16 (toma sola la carpeta {SUFIJO})")
    else:
        print(f"[000] Listo. Trabaja desde ahora con {destino}\n"
              f"      Siguiente: proyecto de QuPath con estas imagenes -> 00 (PRESET = '{marcador}') -> 01 -> 02 -> 04m")


if __name__ == "__main__":
    main()
