# -*- coding: utf-8 -*-
"""
04m_aplicar_marcador.py   (MV13_5P - el modelo de CD16 aplicado a un marcador NUEVO, sin ROIs)
=================================================================================================
Un marcador nuevo (MICA, PODN, LAG3, FOXP3, CD8...) se trata como una COHORTE DE VALIDACION
ESPECIAL: no hace falta dibujar ROIs Tumor/Stroma. Va despues de:
    000 (escala como CD16; Macenko solo inmunes) -> QuPath 00 (PRESET del marcador) -> 01 -> 02

Que hace, solo y en orden:
  1. Busca el modelo de CD16 (cohorte de entrenamiento de Output_CD16...) y la tabla del marcador.
  1b. Usa el modelo TRANSFERIBLE de CD16: el mismo entrenamiento (tus ROIs de CD16, perfiles,
     especialistas) pero SIN las variables que dependen del tono de la tincion (contexto de pixel
     y, en moleculares, la hematoxilina). Lo crea solo la primera vez, junto al modelo de CD16.
  2. ALINEACION (capas 1 y 2, solo si el modelo usa hematoxilina): prueba en una muestra de imagenes
       - la hematoxilina medida en cada espacio que trae el 00 v11.3 (control / imagen / CD16)
       - y el ajuste de escala con los NUCLEOS ANCLA (linfocitos: H_ref de CD16 / H_ref de la imagen)
     y se queda con la version cuyas variables se parecen MAS a las del entrenamiento de CD16
     (corrimiento ponderado por importancia, como el 14). Si nada mejora, la tabla queda tal cual.
  3. Aplica el modelo de CD16 con el 04 (perfil P1-P5 automatico de cada imagen, su especialista,
     filtro de tamano, detector de linfocitos, infiltrantes...). Las predicciones quedan en
     predicciones\\ -> el 05 las importa a QuPath como siempre.
  4. CONTROL DE CALIDAD SIN ROIs: % incierto, nucleos grandes agrupados llamados Estroma (en CD16 ~2 %),
     corrimiento, anclas, INVARIANCIA A LA DAB (moleculares:
     dentro de los nidos la clase no debe depender de 0/1+/2+/3+) y CONCORDANCIA con CD16 de la
     misma paciente (perfil).
  5. AUTOADAPTACION (capa 3, si hace falta): entrena "CD16 + <marcador>" con tus etiquetas de CD16
     + pseudoetiquetas de alta certeza del marcador (equilibradas por imagen, perfil y nivel de DAB).
     Solo se acepta si mejora el control de calidad; si no, se queda el modelo de CD16.
  5b. MV13_5P_T (SOLO en transferencia, el modelo de CD16 no cambia): con vt_transferencia.py
     - retira las detecciones del FONDO que hayan quedado (red de seguridad del 00f): clase "Fondo",
       el 05 las borra de QuPath;
     - VERIFICACION TUMOR/ESTROMA en las dos direcciones: grupos cohesivos de celulas pequenas
       que el modelo dejo como Estroma -> Tumor (por grupo, con la regla de los linfocitos de la imagen,
       la coherencia de fibras y el empaquetamiento), Infiltrantes DAB- con aspecto tumoral dentro del nido
       -> Tumor, y grupitos Tumor de aspecto estromal -> Estroma.
       Con ROIs de verificacion solo se acepta si la BACC no baja.
     Figuras de revision: verificacion_transferencia\\<imagen>__verificacion.png
  6. Informe: informe_04m_<MARCADOR>.xlsx (+ figura de invariancia).
Si dibujaste ROIs de verificacion (opcional), tambien calcula sensibilidad / especificidad /
BACC sin usarlas para predecir, y la sensibilidad por nivel de DAB.

Uso: boton > (busca solo la tabla y el modelo), o
    python 04m_aplicar_marcador.py --tabla "...\\tabla_features.parquet" [--modelo "...\\modelo_ts_v10.joblib"]
"""
import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entorno_mv13  # noqa: E402  mismas versiones de paquetes que el modelo en todas las PCs
entorno_mv13.preparar()

import joblib
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts_common as tc

# =====================================================================================
MARCADOR = "auto"       # "auto" = del nombre de las imagenes (CD8, MICA...); o escribelo
VERSION_MODELO = "auto" # "auto" = la de DEFECTO_POR_TIPO (abajo); "transferible" o "completo" para forzarla.
                        #   transferible = CD16 sin las variables que dependen del tono de la tincion
                        #   (se crea solo la primera vez en modelos_transferibles\); completo = el normal.
# Version y opciones del 04 por tipo de marcador SIN ROIs (probado en MICA, PODN, LAG3 y FOXP3, ver LEEME 25).
# Con ROIs de verificacion el 04m prueba transferible/completo x con/sin filtro de tamano y elige.
# MV13_5P: verificacion morfologica al pasar el modelo a otro marcador (inmune o molecular): las celulas Tumor
# fusiformes, pequenas y oscuras o muy oscuras frente al tumor de su imagen pasan a Stroma (o Infiltrante en nido).
# Con ROIs, el 04m mide la mejor combinacion CON y SIN verificacion y se queda con la de mejor BACC.
VERIFICACION_MORFOLOGICA = True
# MV13_5P_T: pasos que SOLO corren al transferir a otro marcador (ver vt_transferencia.py)
VERIFICACION_TRANSFERENCIA = True   # segunda opinion tumor/estroma (S->T en nidos de celulas pequenas, T->S)
FONDO_TRANSFERENCIA = True          # red de seguridad del 00f: retira detecciones en el vidrio / fragmentos sueltos
FIGURAS_VERIFICACION = True         # una figura por imagen con los cambios (para revisar rapido)
DEFECTO_POR_TIPO = {
    "molecular": ("transferible", []),       # con filtro de tamano: las celulas del tamano de un linfocito
    "inmune": ("completo", []),              # no quedan como Tumor (MICA: mismo BACC, 8-19 % menos falsos tumor)
}
MODO_PERFIL = "mixto"   # perfil de cada paciente: "mixto" (consenso de sus imagenes, recomendado), "imagen" o
                        #   "paciente" (ver el 04). Con 2-4 imagenes por paciente evita que UN campo con pocos
                        #   nidos (p. ej. P4) le quite los infiltrantes a una paciente P1.
ROIS_SOLO_MEDIR = False # con ROIs de verificacion: False = el 04m prueba 4 combinaciones y elige la mejor con esas
                        #   ROIs (bueno para TRABAJAR, pero sus metricas salen optimistas porque eligio con ellas);
                        #   True = usa la combinacion por defecto del tipo de marcador (fijada de antemano) y las ROIs
                        #   SOLO miden -> metricas HONESTAS para el articulo (las lee el 15 con COHORTE = "marcador").
ALINEAR = "auto"        # "auto" = prueba las variantes y se queda con la mas parecida a CD16; "no"
ADAPTAR = "no"          # autoadaptacion con pseudoetiquetas: "no" (defecto) | "auto" (si el control de calidad
                        #   lo pide) | "si". En la prueba MV12.3 bajo el % Incierto pero no subio la exactitud
                        #   (MICA 0.881 -> 0.868; LAG3 0.792 -> 0.794): queda como opcion, no por defecto.
NUCLEOS = "auto"              # <-- "auto" = todos los de la PC menos uno (version estandar);
#                                   o escribe un numero, p. ej. NUCLEOS = 4
MUESTRA_IMAGENES = 12   # imagenes para elegir la alineacion (luego se aplica a todas)
# Niveles de DAB para el informe de invariancia (los MISMOS umbrales y compartimento del 06)
NIVELES_DAB = {
    "MICA":    ("citoplasma", [0.02, 0.05, 0.10]),
    "PODN":    ("celula", [0.07, 0.10, 0.14]),
    "IL22RA2": ("celula", [0.07, 0.10, 0.14]),
    "S100B":   ("celula", [0.07, 0.10, 0.14]),
    "FOXP3":   ("nucleo", [0.10]),
}
NIVELES_DAB_INMUNE = ("celula", [0.10])      # inmunes sin entrada propia: positiva / negativa
NIVELES_DAB_MOLECULAR = ("celula", [0.07, 0.10, 0.14])
# Metas del control de calidad (semaforo)
META_CORRIMIENTO = 0.30
META_INCIERTO = 5.0          # %
META_INVARIANCIA = 0.05      # caida maxima de % tumor en nidos entre niveles de DAB
META_GRANDES = 10.0          # % maximo de nucleos grandes agrupados (aspecto tumoral) llamados Estroma
# =====================================================================================

warnings.filterwarnings("ignore")
AQUI = os.path.dirname(os.path.abspath(__file__))
COL_COMP = {"nucleo": ["dab_media", "Nucleus: DAB: Mean"], "celula": ["dab_cel_media", "Cell: DAB: Mean"],
            "citoplasma": ["Cytoplasm: DAB: Mean", "Cytoplasm: DAB OD mean"],
            "membrana": ["Membrane: DAB: Mean"]}
ESPACIOS = ("control", "imagen", "CD16")


def p(msg):
    print(f"[04m] {msg}", flush=True)


# ------------------------------------------------------------------ busquedas
def buscar_modelo(tabla):
    m, por_que = tc.buscar_modelo_entrenamiento(tabla)
    if m:
        return m, por_que
    base = os.path.dirname(os.path.abspath(tabla))
    for sube in range(1, 5):                      # carpetas Output_CD16* hermanas o de mas arriba
        raiz = os.path.abspath(os.path.join(base, *([os.pardir] * sube)))
        try:
            hijos = [os.path.join(raiz, d) for d in os.listdir(raiz)]
        except Exception:
            continue
        cands = []
        for h in hijos:
            # MV13_5P: Output_CD16_Evaluación(_Ajustada) es de EVALUACION: el modelo nunca se busca ahi
            if os.path.isdir(h) and "cd16" in os.path.basename(h).lower() \
                    and "evaluaci" not in tc._norm_nombre_carpeta(os.path.basename(h)) \
                    and not tc.es_carpeta_cd16_evaluacion(h):
                for rt, dirs, fs in os.walk(h):
                    if rt[len(h):].count(os.sep) >= 4:
                        dirs[:] = []
                    cands += [os.path.join(rt, f) for f in fs if f.startswith("modelo") and f.endswith(".joblib")
                              and "adaptado" not in f and "transferible" not in f.lower()]
        if cands:
            ent = [c for c in cands if "entrenamiento" in c.lower()] or cands
            return max(ent, key=os.path.getmtime), f"carpeta de CD16 ({os.path.dirname(max(ent, key=os.path.getmtime))})"
    return None, ""


def buscar_tabla_entrenamiento(modelo):
    d = os.path.dirname(os.path.abspath(modelo))
    c = sorted(glob.glob(os.path.join(d, "tabla_features*.parquet")) + glob.glob(os.path.join(d, "tabla_features*.csv")))
    return c[0] if c else None


def cargar(ruta):
    return pd.read_parquet(ruta) if ruta.lower().endswith(".parquet") else pd.read_csv(ruta, low_memory=False)


def guardar(df, ruta):
    if ruta.lower().endswith(".parquet"):
        df.to_parquet(ruta, index=False)
    else:
        df.to_csv(ruta, index=False)


# ------------------------------------------------------------------ alineacion
def espacios_disponibles(df):
    return [k for k in ESPACIOS if f"Nucleus: Hematoxylin ({k}): Mean" in df.columns]


def espacio_principal(df):
    if "Hematoxilina: espacio" not in df.columns:
        return "control"
    v = pd.to_numeric(df["Hematoxilina: espacio"], errors="coerce").dropna()
    return {0: "control", 1: "CD16", 2: "imagen"}.get(int(v.mode().iloc[0]) if len(v) else 0, "control")


def con_espacio(df, k):
    """Copia con la hematoxilina 'cruda' tomada del espacio k (columnas '(k)' del 00 v11.3)."""
    d = df.copy()
    mapa = {"hema_media": f"Nucleus: Hematoxylin ({k}): Mean", "hema_std": f"Nucleus: Hematoxylin ({k}): Std.Dev.",
            "hema_max": f"Nucleus: Hematoxylin ({k}): Max", "hema_min": f"Nucleus: Hematoxylin ({k}): Min",
            "cito_hema_media": f"Cytoplasm: Hematoxylin ({k}): Mean"}
    for canon, col in mapa.items():
        if col in d.columns and canon in d.columns:
            d[canon] = pd.to_numeric(d[col], errors="coerce")
    return d


def con_anclas(df, h_obj):
    """Copia con la hematoxilina de cada imagen reescalada para que sus anclas midan h_obj."""
    d = df.copy()
    fac = {}
    for im, g in d.groupby("imagen", sort=False):
        h, _, n = tc.h_ref_anclas(g)
        f = float(np.clip(h_obj / h, 1 / tc.ANCLA_FACTOR_MAX, tc.ANCLA_FACTOR_MAX)) if np.isfinite(h) and h > 0 else 1.0
        fac[im] = f
        idx = g.index
        for c in tc.COLS_HEMA_RAW:
            if c in d.columns:
                d.loc[idx, c] = pd.to_numeric(d.loc[idx, c], errors="coerce") * f
    return d, fac


def reconstruir(df, n_jobs):
    """Recalcula las variables (sin contexto de pixel: no dependen de la hematoxilina medida)."""
    px = [c for c in df.columns if c.startswith(tc.PREFIJO_PIXEL)]
    out = tc.construir_features(df, dir_contexto=None, reportar=False, n_jobs=n_jobs)
    for c in px:
        if c not in out.columns:
            out[c] = df[c]
    return out


def h_obj_cd16(bundle, tabla_ent):
    A = bundle.get("anclas_entrenamiento")
    if isinstance(A, pd.DataFrame) and len(A):
        return float(np.nanmedian(A["h_ref_anclas"])), "modelo"
    if tabla_ent:
        try:
            cols = ["imagen", "area", "hema_media", "dab_cel_media", "dab_media"]
            T = pd.read_parquet(tabla_ent, columns=None)
            T = T[[c for c in cols if c in T.columns]]
            A = tc.anclas_hematoxilina(T)
            return float(np.nanmedian(A["h_ref_anclas"])), os.path.basename(tabla_ent)
        except Exception:
            pass
    return np.nan, ""


# ------------------------------------------------------------------ 04 / 03
def correr(script, args_):
    cmd = [sys.executable, os.path.join(AQUI, script)] + [str(a) for a in args_]
    p("   > " + " ".join([script] + [str(a) for a in args_]))
    r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    log = (r.stdout or "") + (r.stderr or "")
    if r.returncode != 0:
        print(log[-4000:])
        sys.exit(f"[04m] {script} termino con error ({r.returncode}).")
    return log


MODO_PERFIL_04 = MODO_PERFIL
PERFILES_04 = None


def buscar_perfiles_tuyos(proyecto, dado=None):
    """Tus perfiles para este marcador: el CSV que indicas, las correcciones del 04b
    (revision_perfiles\\perfiles_revision.csv, columna perfil_correcto) o perfiles_imagen.csv del proyecto."""
    if dado:
        return os.path.abspath(dado) if os.path.isfile(dado) else None
    for c in (os.path.join(proyecto, "revision_perfiles", "perfiles_revision.csv"),
              os.path.join(proyecto, "perfiles_imagen.csv")):
        if os.path.isfile(c):
            try:
                t = pd.read_csv(c, encoding="utf-8-sig")
                col = "perfil_correcto" if "perfil_correcto" in t else "perfil"
                if col in t and t[col].map(lambda v: tc.normalizar_perfil(v) is not None).any():
                    return c
            except Exception:
                pass
    return None


def correr_04(tabla, modelo, carpeta, marcador, n_jobs, extra=()):
    os.makedirs(carpeta, exist_ok=True)
    extra = [e for e in extra if e != "--sin-verificacion-morfologica"] + \
        (["--verificacion-morfologica"] if VERIFICACION_MORFOLOGICA and "--sin-verificacion-morfologica" not in extra
         and "--verificacion-morfologica" not in extra else [])
    log = correr("04_inferir_lote.py", ["--tabla", tabla, "--modelo", modelo, "--marcador", marcador,
                                        "--salida-pred", os.path.join(carpeta, "predicciones"),
                                        "--salida-resumen", os.path.join(carpeta, "resumen_cohorte.csv"),
                                        "--ignorar-anotaciones", "--n-jobs", n_jobs, "--sin-resumen",
                                        "--modo-perfil", MODO_PERFIL_04,
                                        *(["--perfiles", PERFILES_04] if PERFILES_04 else []), *extra])
    with open(os.path.join(carpeta, "log_04.txt"), "w", encoding="utf-8") as fh:
        fh.write(log)
    return leer_pred(os.path.join(carpeta, "predicciones"))


def leer_pred(carpeta):
    fs = sorted(glob.glob(os.path.join(carpeta, "*__pred.csv")))
    if not fs:
        return pd.DataFrame()
    return pd.concat([pd.read_csv(f, low_memory=False) for f in fs], ignore_index=True)


# ------------------------------------------------------------------ control de calidad
def niveles_dab(df, marcador, tipo):
    comp, umb = NIVELES_DAB.get(marcador, NIVELES_DAB_INMUNE if tipo == "inmune" else NIVELES_DAB_MOLECULAR)
    col = next((c for c in COL_COMP[comp] if c in df.columns), None)
    if col is None:
        return None, comp, umb
    v = pd.to_numeric(df[col], errors="coerce").fillna(0).to_numpy(float)
    return np.searchsorted(np.asarray(umb), v, side="right"), comp, umb


def vecinos_tumor(df, clase, k=10):
    from scipy.spatial import cKDTree
    out = np.full(len(df), np.nan)
    for im, idx in df.groupby("imagen", sort=False).indices.items():
        xy = df[["centroid_x", "centroid_y"]].to_numpy(float)[idx]
        if len(idx) <= k:
            continue
        _, nb = cKDTree(xy).query(xy, k=k + 1)
        out[idx] = (clase[idx][nb[:, 1:]] == tc.CLASE_TUMOR).mean(1)
    return out


def _ids_unicos(df):
    """MV13_5P: ids de celula repetidos. Si TODAS las celulas de una imagen tienen el mismo id, el export
    venia con las columnas corridas (coma en el nombre de la imagen): esa imagen se EXCLUYE (sus datos estan
    desplazados). Otros repetidos se hacen unicos para no detener el 04m."""
    ids = df["id"].astype(str)
    dup = ids.duplicated(keep=False)
    if not dup.any():
        return df
    g = pd.DataFrame({"imagen": df["imagen"].astype(str), "id": ids})
    por_img = g.groupby("imagen")["id"].agg(["size", "nunique"])
    con_dup = set(g.loc[dup.to_numpy(), "imagen"])
    corridas = [im for im in por_img[(por_img["size"] > 1) & (por_img["nunique"] == 1)].index if im in con_dup]
    if corridas:
        p(f"AVISO: {len(corridas)} imagenes con TODAS sus celulas con el mismo id (columnas corridas en el export, "
          f"casi siempre por comas en el nombre): se EXCLUYEN: {corridas}")
        p("        Corre el 02 actualizado (salta o repara esos exports) y luego otra vez el 04m.")
        df = df[~df["imagen"].astype(str).isin(corridas)].reset_index(drop=True)
        ids = df["id"].astype(str)
        dup = ids.duplicated(keep=False)
    if dup.any():
        imgs = df.loc[dup, "imagen"].astype(str).unique().tolist()
        p(f"AVISO: {int(dup.sum()):,} celulas con id repetido en {len(imgs)} imagenes {imgs[:6]}: "
          f"se les da un id unico para seguir (exports duplicados? revisa export_celulas).")
        df = df.copy()
        df["id"] = ids
        sufijo = df.loc[dup].groupby("id").cumcount().astype(str)
        df.loc[dup, "id"] = df.loc[dup, "id"] + "__dup" + sufijo
    return df


def control_calidad(df, pred, bundle, marcador, tipo, nombre):
    """Indicadores sin ROIs (y con ROIs si las hay). df y pred alineados por 'id'."""
    pr = pred.drop_duplicates("id").set_index("id").reindex(df["id"])
    clase = pr["clase_predicha"].astype(str).to_numpy()
    prob = pd.to_numeric(pr["prob_tumor"], errors="coerce").to_numpy(float)
    filas = []
    corr, _, _ = tc.corrimiento_features(bundle, df)
    res = {"variante": nombre, "corrimiento": corr, "pct_incierto": 100 * float((clase == tc.CLASE_INCIERTO).mean()),
           "pct_tumor": 100 * float((clase == tc.CLASE_TUMOR).mean())}
    # nucleos grandes agrupados (aspecto tumoral) que el modelo llama Estroma: en CD16 ~2 %
    if {"c_area_rel", "v_grande_s3"} <= set(df.columns):
        gr = (pd.to_numeric(df["c_area_rel"], errors="coerce").to_numpy(float) >= 2.5) & \
             (pd.to_numeric(df["v_grande_s3"], errors="coerce").to_numpy(float) >= 0.5)
        if gr.sum() >= 30:
            res["pct_grandes_a_estroma"] = 100 * float((clase[gr] == tc.CLASE_ESTROMA).mean())
    niv, comp, umb = niveles_dab(df, marcador, tipo)
    inv = pd.DataFrame()
    if niv is not None:
        vt = vecinos_tumor(df, clase)
        nido = vt >= 0.8
        t = pd.DataFrame({"nivel": niv[nido], "tumor": clase[nido] == tc.CLASE_TUMOR, "prob": prob[nido]})
        inv = t.groupby("nivel").agg(n=("tumor", "size"), pct_tumor=("tumor", "mean"), prob_media=("prob", "mean"))
        inv = inv[inv["n"] >= 30]
        inv.index = [("0" if i == 0 else (f"{i}+" if len(umb) > 1 else "positiva")) for i in inv.index]
        if tipo != "inmune" and len(inv) >= 2:
            base_ = inv["pct_tumor"].iloc[:2].max()
            res["caida_invariancia"] = float(base_ - inv["pct_tumor"].iloc[-1])
    # con ROIs (opcional): metricas honestas (el 04 corrio con --ignorar-anotaciones)
    if "label" in df.columns:
        y = df["label"].astype(str).to_numpy()
        m = np.isin(y, [tc.CLASE_TUMOR, tc.CLASE_ESTROMA])
        if m.sum() >= 50 and (y[m] == tc.CLASE_TUMOR).sum() >= 20 and (y[m] == tc.CLASE_ESTROMA).sum() >= 20:
            # IGUAL que el 15 (EXCLUIR_REASIGNADAS): positivo = region tumoral (Tumor o Infiltrante); de tus ROIs
            # Tumor no se califican las celulas que una REGLA del modelo paso a Infiltrante o a Estroma (filtro de
            # tamano, estroma limitrofe, linfocito, correccion por perfil). Asi el 04m elige con la misma medida
            # que despues reporta el 15.
            reg_t = np.isin(clase, [tc.CLASE_TUMOR, tc.CLASE_INFILTRANTE])

            def _flag(c):
                return (pd.to_numeric(pr[c], errors="coerce").fillna(0).to_numpy() > 0) if c in pr.columns \
                    else np.zeros(len(pr), bool)
            regla = (clase == tc.CLASE_INFILTRANTE) | ((clase == tc.CLASE_ESTROMA) & (
                _flag("pequena_no_tumoral") | _flag("estroma_limitrofe") | _flag("linfocito_reclasificado") |
                ((pr["correccion_perfil"].astype(str).to_numpy() == "T->S") if "correccion_perfil" in pr.columns
                 else np.zeros(len(pr), bool))))
            noinf = ~((y == tc.CLASE_TUMOR) & regla)
            sens = float(reg_t[m & noinf & (y == tc.CLASE_TUMOR)].mean())
            esp = float((~reg_t)[m & (y == tc.CLASE_ESTROMA)].mean())
            res.update({"roi_celulas": int(m.sum()), "sensibilidad": sens, "especificidad": esp,
                        "bacc": (sens + esp) / 2})
            try:
                from sklearn.metrics import roc_auc_score
                ok = m & np.isfinite(prob)
                res["auc"] = float(roc_auc_score(y[ok] == tc.CLASE_TUMOR, prob[ok]))
            except Exception:
                pass
            if niv is not None:
                mt = m & noinf & (y == tc.CLASE_TUMOR)
                s = pd.DataFrame({"nivel": niv[mt], "ok": reg_t[mt]}).groupby("nivel")["ok"].agg(["size", "mean"])
                s = s[s["size"] >= 20]
                for i, r_ in s.iterrows():
                    res[f"sens_nivel_{i}"] = float(r_["mean"])
    # por imagen
    for im, idx in df.groupby("imagen", sort=False).indices.items():
        c = clase[idx]
        h, a, n = tc.h_ref_anclas(df.iloc[idx])
        fila = {"imagen": im, "paciente": tc.extraer_paciente(im), "n_celulas": len(idx),
                "pct_tumor": round(100 * float((c == tc.CLASE_TUMOR).mean()), 1),
                "pct_estroma": round(100 * float((c == tc.CLASE_ESTROMA).mean()), 1),
                "pct_infiltrante": round(100 * float((c == tc.CLASE_INFILTRANTE).mean()), 1),
                "pct_incierto": round(100 * float((c == tc.CLASE_INCIERTO).mean()), 1),
                "h_ref_anclas": round(h, 4) if np.isfinite(h) else np.nan,
                "a_ref_anclas_px2": round(a, 1) if np.isfinite(a) else np.nan}
        if "perfil_img" in pr.columns:
            fila["perfil"] = str(pr["perfil_img"].iloc[idx[0]])
        filas.append(fila)
    return res, pd.DataFrame(filas), inv


def puntaje(res):
    """Menor = mejor. Combina incierto, nucleos grandes llamados Estroma e invariancia (sin usar ROIs)."""
    s = res.get("pct_incierto", 0) / META_INCIERTO + res.get("pct_grandes_a_estroma", 0) / META_GRANDES
    if np.isfinite(res.get("caida_invariancia", np.nan)):
        s += max(0.0, res["caida_invariancia"]) / META_INVARIANCIA
    return float(s)


# ------------------------------------------------------------------ autoadaptacion
def pseudo_etiquetas(df, pred, marcador, tipo, max_por_clase=500, semilla=0):
    rng = np.random.default_rng(semilla)
    pr = pred.drop_duplicates("id").set_index("id").reindex(df["id"])
    clase = pr["clase_predicha"].astype(str).to_numpy()
    prob = pd.to_numeric(pr["prob_tumor"], errors="coerce").fillna(0.5).to_numpy(float)
    vt = vecinos_tumor(df, clase)
    area = pd.to_numeric(df.get("c_area_rel", pd.Series(np.nan, index=df.index)), errors="coerce").to_numpy(float)
    niv, _, _ = niveles_dab(df, marcador, tipo)
    if niv is None or tipo == "inmune":
        niv = np.zeros(len(df), int)
    # Tumor seguro: muy probable y rodeado de tumor; o centro de nido (contexto) aunque la DAB lo
    # haya hecho dudar (asi el modelo adaptado aprende tambien tumor 3+). Nunca linfocitos chicos.
    T = (((prob >= 0.85) & (vt >= 0.7)) | ((vt >= 0.9) & (np.nan_to_num(area, nan=0) >= 1.8))) \
        & (clase != tc.CLASE_INFILTRANTE)
    S = (prob <= 0.15) & (vt <= 0.2) & np.isin(clase, [tc.CLASE_ESTROMA])
    lab = np.array([None] * len(df), dtype=object)
    for im, idx in df.groupby("imagen", sort=False).indices.items():
        it = idx[T[idx]]
        if len(it):
            niveles = np.unique(niv[it])
            cuota = max(1, max_por_clase // len(niveles))
            for nv in niveles:                         # equilibrado por nivel de DAB
                c_ = it[niv[it] == nv]
                lab[rng.choice(c_, min(len(c_), cuota), replace=False)] = tc.CLASE_TUMOR
        is_ = idx[S[idx]]
        if len(is_):
            lab[rng.choice(is_, min(len(is_), max_por_clase), replace=False)] = tc.CLASE_ESTROMA
    return lab


def adaptar(df, pred, perfiles, bundle, tabla_ent, carpeta, marcador, tipo, n_jobs, arboles, nivel=None):
    lab = pseudo_etiquetas(df, pred, marcador, tipo)
    n_t, n_s = int((lab == tc.CLASE_TUMOR).sum()), int((lab == tc.CLASE_ESTROMA).sum())
    p(f"   Pseudoetiquetas de alta certeza: Tumor {n_t:,} | Stroma {n_s:,} (equilibradas por imagen y nivel de DAB)")
    if n_t < 200 or n_s < 200:
        p("   Muy pocas pseudoetiquetas: no se adapta.")
        return None
    D = df.copy()
    D["label"] = lab
    D["es_correccion"] = 0
    D["origen_etiqueta"] = "pseudo_" + marcador
    # perfil de cada imagen (del 04) como prefijo P#_ (asi el 03 lo toma) + los de CD16
    pm = dict(zip(perfiles["imagen"].astype(str), perfiles["perfil"].astype(str))) if len(perfiles) else {}
    cod = lambda per: (tc.PERFIL_CODIGO.get(tc.normalizar_perfil(per)) if tc.normalizar_perfil(per) else None)
    nuevo = {im: (f"P{cod(pm[im])}_{im}" if im in pm and cod(pm[im]) else im) for im in D["imagen"].astype(str).unique()}
    D["imagen"] = D["imagen"].astype(str).map(nuevo)
    os.makedirs(carpeta, exist_ok=True)
    t_pseudo = os.path.join(carpeta, f"tabla_pseudo_{marcador}.parquet")
    guardar(D, t_pseudo)
    filas = [{"imagen": nuevo[im], "perfil": tc.normalizar_perfil(per)} for im, per in pm.items()
             if im in nuevo and tc.normalizar_perfil(per)]
    Dent = (bundle.get("perfiles") or {}).get("entrenamiento")
    if isinstance(Dent, pd.DataFrame) and len(Dent) and "perfil" in Dent:
        filas += [{"imagen": str(r_["imagen"]), "perfil": r_["perfil"]} for _, r_ in Dent.iterrows()]
    ruta_p = os.path.join(carpeta, "perfiles_adaptacion.csv")
    pd.DataFrame(filas).to_csv(ruta_p, index=False, encoding="utf-8-sig")
    salida = os.path.join(carpeta, f"modelo_{marcador}_adaptado.joblib")
    tr = ["--transferible", "inmune" if nivel == "pixel" else "molecular"] if nivel else []
    log = correr("03_entrenar_modelo.py", ["--tabla", tabla_ent, "--extra", t_pseudo, "--salida", salida,
                                           "--perfiles", ruta_p, "--sin-cv", "--arboles", arboles, "--n-jobs", n_jobs, *tr])
    with open(os.path.join(carpeta, "log_03_adaptado.txt"), "w", encoding="utf-8") as fh:
        fh.write(log)
    return salida


# ------------------------------------------------------------------ concordancia con CD16
def concordancia_cd16(perfiles, modelo):
    """Perfil de la misma paciente en CD16 (perfiles del entrenamiento y de otras cohortes de CD16)."""
    raiz = os.path.dirname(os.path.dirname(os.path.abspath(modelo)))
    csvs = []
    for rt, dirs, fs in os.walk(raiz):
        if rt[len(raiz):].count(os.sep) >= 3:
            dirs[:] = []
        csvs += [os.path.join(rt, f) for f in fs if f in ("perfiles_imagen.csv", "perfiles_por_imagen.csv")]
    ref = {}
    for c in csvs:
        try:
            T = pd.read_csv(c, encoding="utf-8-sig")
        except Exception:
            continue
        if "perfil" not in T or "imagen" not in T:
            continue
        for _, r_ in T.iterrows():
            pn = tc.normalizar_perfil(r_["perfil"])
            if pn:
                ref.setdefault(tc.extraer_paciente(str(r_["imagen"])), []).append(pn)
    if not ref or not len(perfiles):
        return pd.DataFrame()
    filas = []
    for pac, g in perfiles.assign(paciente=perfiles["imagen"].astype(str).map(tc.extraer_paciente)).groupby("paciente"):
        if pac in ref:
            pm = pd.Series([tc.normalizar_perfil(x) for x in g["perfil"]]).mode()
            pc = pd.Series(ref[pac]).mode()
            filas.append({"paciente": pac, "perfil_marcador": pm.iloc[0] if len(pm) else "",
                          "perfil_CD16": pc.iloc[0] if len(pc) else "",
                          "coincide": bool(len(pm) and len(pc) and pm.iloc[0] == pc.iloc[0])})
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ modelo transferible
def ruta_transferible(modelo, tipo):
    """modelos_transferibles/modelo_MV13_5P_Transferible[_inmune].joblib junto al modelo de CD16
    (acepta tambien los nombres de MV12.3)."""
    suf = "_inmune" if tipo == "inmune" else ""
    d = os.path.dirname(os.path.abspath(modelo))
    for c in (os.path.join(d, "modelos_transferibles", f"modelo_MV13_5P_Transferible{suf}.joblib"),
              os.path.join(d, "modelos_transferibles", f"modelo_ts_v10_transferible{suf}.joblib"),
              os.path.join(d, f"modelo_ts_v10_transferible{suf}.joblib")):
        if os.path.exists(c):
            return c
    return os.path.join(d, "modelos_transferibles", f"modelo_MV13_5P_Transferible{suf}.joblib")


def asegurar_transferible(modelo, tipo, tabla_ent, n_jobs, arboles):
    """Ruta del modelo transferible de CD16 (lo entrena UNA vez junto al modelo de CD16 si no existe)."""
    r = ruta_transferible(modelo, tipo)
    if os.path.exists(r):
        return r
    if not tabla_ent:
        p("No encontre la tabla de entrenamiento de CD16 junto al modelo: no puedo crear el modelo transferible.")
        return None
    p(f"Creando (una sola vez) el modelo TRANSFERIBLE de CD16 para marcadores {tipo}s: "
      f"{'sin contexto de pixel' if tipo == 'inmune' else 'sin contexto de pixel ni hematoxilina'} "
      f"(puede tardar como un 03 sin validacion cruzada)...")
    ent = os.path.dirname(os.path.abspath(tabla_ent))
    pf = os.path.join(os.path.dirname(ent), "perfiles_imagen.csv")
    extra = ["--perfiles", pf] if os.path.exists(pf) else []
    os.makedirs(os.path.dirname(r), exist_ok=True)
    log = correr("03_entrenar_modelo.py", ["--tabla", tabla_ent, "--transferible", tipo, "--salida", r, "--sin-cv",
                                           "--arboles", arboles, "--n-jobs", n_jobs, *extra])
    with open(r.replace(".joblib", "_log03.txt"), "w", encoding="utf-8") as fh:
        fh.write(log)
    return r if os.path.exists(r) else None


def usa_hematoxilina(bundle):
    return any(("hema" in f or "hfondo" in f) for f in (bundle.get("features1") or []))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabla", default=None, help="tabla_features del marcador nuevo (salida del 02)")
    ap.add_argument("--modelo", default=None, help="modelo de CD16 (default: se busca solo)")
    ap.add_argument("--marcador", default=MARCADOR)
    ap.add_argument("--version-modelo", choices=["auto", "transferible", "completo"], default=VERSION_MODELO)
    ap.add_argument("--alinear", choices=["auto", "no"], default=ALINEAR)
    ap.add_argument("--adaptar", choices=["auto", "si", "no"], default=ADAPTAR)
    ap.add_argument("--n-jobs", type=str, default=NUCLEOS)
    ap.add_argument("--arboles", type=int, default=300, help="arboles de los modelos que crea el 04m")
    ap.add_argument("--modo-perfil", choices=["auto", "imagen", "paciente", "mixto"], default=MODO_PERFIL)
    ap.add_argument("--perfiles", default=None,
                    help="tus perfiles (perfiles_imagen.csv o revision_perfiles\\perfiles_revision.csv del 04b). "
                         "Default: se buscan solos en la carpeta del proyecto")
    ap.add_argument("--sin-verificacion-morfologica", action="store_true",
                    help="MV13_5P: no hacer la verificacion morfologica (fusiformes / pequenas oscuras -> Stroma)")
    ap.add_argument("--sin-verificacion-transferencia", action="store_true",
                    help="MV13_5P_T: no hacer la verificacion tumor/estroma de transferencia")
    ap.add_argument("--sin-fondo", action="store_true",
                    help="MV13_5P_T: no retirar detecciones del fondo en el 04m")
    ap.add_argument("--rois-solo-medir", action="store_true",
                    help="no usar tus ROIs para elegir version/opciones (solo para medir lo que da el 04m sin ROIs)")
    ap.add_argument("--sin-calibrar-inmune", action="store_true",
                    help="MV13_5P: NO calibrar el umbral de positividad inmune del 06 con el control negativo")
    args = ap.parse_args()
    args.rois_solo_medir = args.rois_solo_medir or bool(ROIS_SOLO_MEDIR)
    global MODO_PERFIL_04
    MODO_PERFIL_04 = args.modo_perfil
    p(f"Perfil de las pacientes: {MODO_PERFIL_04.upper()}")

    if args.tabla is None:
        args.tabla = tc.elegir_tabla("cohorte", prefijo="[04m]")
        if args.tabla is None:
            sys.exit("[04m] No encontre la tabla del marcador nuevo: usa --tabla \"ruta\".")
    args.tabla = os.path.abspath(args.tabla)
    # la tabla buena es la del 02 (QuPath_<M>\tabla_features.parquet), no las intermedias del propio 04m
    carp_ = os.path.dirname(args.tabla)
    while os.path.basename(carp_).lower() in ("aplicacion_04m", "eleccion", "adaptado", "transferible", "completo"):
        carp_ = os.path.dirname(carp_)
    if carp_ != os.path.dirname(args.tabla):
        buena = os.path.join(carp_, "tabla_features.parquet")
        if not os.path.exists(buena):
            sys.exit(f"[04m] Elegiste una tabla intermedia del 04m ({args.tabla}). Usa la del 02: "
                     f"QuPath_<MARCADOR>\\tabla_features.parquet")
        p(f"AVISO: elegiste una tabla intermedia del 04m; uso la del 02: {buena}")
        args.tabla = buena
    global PERFILES_04
    PERFILES_04 = buscar_perfiles_tuyos(os.path.dirname(args.tabla), args.perfiles)
    if PERFILES_04:
        p(f"Tus perfiles (mandan sobre el automatico): {PERFILES_04}")
    if args.modelo is None:
        args.modelo, por_que = buscar_modelo(args.tabla)
        if not args.modelo:
            sys.exit("[04m] No encontre el modelo de CD16. Copia modelo_ts_v10.joblib junto a la tabla o usa --modelo.")
        p(f"Modelo de CD16 ({por_que}): {args.modelo}")
    n_jobs = tc.nucleos_validos(args.n_jobs)
    tabla_ent = buscar_tabla_entrenamiento(args.modelo)
    df = cargar(args.tabla).reset_index(drop=True)
    if "id" not in df.columns:
        df["id"] = [f"c{i}" for i in range(len(df))]
    df = _ids_unicos(df)
    # MV13_5P: proyecto dentro de Output_CD16EVAL / Output_CD16_Evaluación -> marcador CD16EVAL (no CD16)
    if args.marcador == "auto" and getattr(tc, "es_carpeta_cd16_evaluacion", lambda r: False)(args.tabla):
        args.marcador = tc.MARCADOR_CD16_EVALUACION
        p(f"Proyecto de CD16 de EVALUACION (por la carpeta): marcador {args.marcador}, distinto del CD16 de entrenamiento")
    tipo, nombre_m, motivo = tc.resolver_marcador(df["imagen"].astype(str).unique(),
                                                   None if args.marcador == "auto" else args.marcador)
    global VERIFICACION_MORFOLOGICA
    if args.sin_verificacion_morfologica:
        VERIFICACION_MORFOLOGICA = False
    marcador = nombre_m or (args.marcador if args.marcador != "auto" else "NUEVO")
    tipo = "inmune" if tipo == "inmune" else "molecular"
    # ---- MV13_5P: umbral de POSITIVIDAD inmune calibrado con el control negativo (solo lo usa el 06) ----
    proyecto_ = os.path.dirname(os.path.abspath(args.tabla))
    f_umb = os.path.join(proyecto_, tc.ARCHIVO_UMBRAL_INMUNE.format(m=marcador))
    if tipo == "inmune" and args.sin_calibrar_inmune:
        p(f"Umbral inmune (positividad del 06): FIJO {tc.UMBRAL_POSITIVIDAD_INMUNE.get(marcador, tc.UMBRAL_POSITIVIDAD_INMUNE_DEF)} (--sin-calibrar-inmune)")
        if os.path.exists(f_umb):
            p(f"   OJO: existe {os.path.basename(f_umb)}; el 06 lo usaria. Borralo o pon USAR_UMBRAL_INMUNE_CALIBRADO = false en el 06.")
    elif tipo == "inmune":
        info = tc.calibrar_umbral_inmune(os.path.join(proyecto_, "export_celulas"), marcador,
                                         nombres=df["imagen"].astype(str).unique(), prefijo="[04m]")
        if info:
            ruta_u = tc.guardar_umbral_inmune(info, proyecto_)
            r_ = info["umbral"] / max(info["umbral_fijo"], 1e-9)
            p(f"Umbral de POSITIVIDAD inmune calibrado (solo para el 06): {info['umbral']} (p{info['percentil']:g} del control, {info['compartimento']}; "
              f"{info['n_celulas_control']} celulas; fijo {info['umbral_fijo']} -> x{r_:.2f})")
            p(f"   control: {info['fuente']}")
            p(f"   la clasificacion (Tumor / Estroma / Infiltrante) NO cambia: el modelo sigue con el umbral fijo "
              f"{info['umbral_fijo']}; el 06 cuenta positiva >= {info['umbral']}")
            if r_ > 2.5 or r_ < 0.4:
                p(f"   AVISO: el umbral calibrado es {r_:.1f} veces el fijo: revisa el control (normalizacion, tincion, "
                  f"que sea de verdad negativo) antes de confiar en el.")
            p(f"   -> {ruta_u}")
        elif os.path.exists(f_umb):
            os.rename(f_umb, f_umb + ".anterior")
            p(f"Umbral inmune: sin control en esta corrida; el archivo anterior se renombro a {os.path.basename(f_umb)}.anterior (queda el fijo).")
    salida = os.path.join(os.path.dirname(args.tabla), "aplicacion_04m")
    os.makedirs(salida, exist_ok=True)
    p(f"Marcador: {marcador} ({tipo}; {motivo}) | {df['imagen'].nunique()} imagenes, {len(df):,} celulas")
    hay_roi = "label" in df.columns and df["label"].isin([tc.CLASE_TUMOR, tc.CLASE_ESTROMA]).sum() >= 50
    if hay_roi:
        p("Tienes ROIs de verificacion: se usan SOLO para medir (no para predecir).")

    # ---------------- 1) version del modelo de CD16 y opciones del 04 ----------------
    v_def, o_def = DEFECTO_POR_TIPO[tipo]
    if args.version_modelo != "auto":
        v_def = args.version_modelo
    configs = [(v_def, tuple(o_def))]
    if hay_roi and args.version_modelo == "auto" and not args.rois_solo_medir:   # con ROIs: se prueban y se elige
        configs = [(v, tuple(o)) for v in ("transferible", "completo") for o in ([], ["--sin-filtro-tamano"])]
    rutas = {}
    for v in sorted({c[0] for c in configs}):
        r_ = asegurar_transferible(args.modelo, tipo, tabla_ent, n_jobs, args.arboles) if v == "transferible" else args.modelo
        if r_:
            rutas[v] = r_
    configs = [c for c in configs if c[0] in rutas] or [("completo", ())]
    rutas.setdefault("completo", args.modelo)

    # ---------------- 2) alineacion de la hematoxilina (solo si el modelo la usa) ----------------
    tablas, info_al = {}, {}
    for nom_m in sorted({c[0] for c in configs}):
        ruta_m = rutas[nom_m]
        b_ = tc.cargar_modelo(ruta_m)
        tc.ajustar_nucleos(b_, n_jobs)
        elegido, fac, variantes = "tal cual", {}, []
        if args.alinear == "auto" and usa_hematoxilina(b_):
            elegido, fac, variantes = alinear(df, b_, tabla_ent, n_jobs)
        else:
            p(f"   [{nom_m}] el modelo no usa hematoxilina: no hace falta alinearla")
        df_al = df
        if elegido != "tal cual":
            base_raw = df if not elegido.startswith("espacio") else con_espacio(df, elegido.split()[1])
            if "anclas" in elegido:
                base_raw, fac = con_anclas(base_raw, h_obj_cd16(b_, tabla_ent)[0])
            df_al = reconstruir(base_raw, n_jobs)
        t_al = os.path.join(salida, f"tabla_features_{marcador}_{nom_m}.parquet")
        guardar(df_al.drop(columns=["label"]) if "label" in df_al.columns else df_al, t_al)
        tablas[nom_m] = (t_al, df_al, b_, ruta_m)
        info_al[nom_m] = {"variante": elegido, "factores": fac, "variantes": variantes}

    # ---------------- 3) con ROIs: elegir version y opciones en las imagenes con ROIs ----------------
    evaluacion = []
    if len(configs) > 1:
        imgs_roi = df.loc[df["label"].isin([tc.CLASE_TUMOR, tc.CLASE_ESTROMA]), "imagen"].value_counts()
        imgs_roi = set(imgs_roi[imgs_roi >= 20].index)
        p(f"Eligiendo version y opciones con tus ROIs ({len(imgs_roi)} imagen(es)): {len(configs)} combinaciones...")
        for v, o in configs:
            t_al, df_al, b_, ruta_m = tablas[v]
            m_ = df_al["imagen"].isin(imgs_roi).to_numpy()
            d_sub = df_al.loc[m_]
            t_sub = os.path.join(salida, "eleccion", f"tabla_{v}.parquet")
            os.makedirs(os.path.dirname(t_sub), exist_ok=True)
            if not os.path.exists(t_sub):
                guardar(d_sub.drop(columns=["label"]) if "label" in d_sub.columns else d_sub, t_sub)
            nombre = v + ("" if not o else " " + " ".join(o))
            pr_ = correr_04(t_sub, ruta_m, os.path.join(salida, "eleccion", nombre.replace(" ", "_")), marcador, n_jobs, o)
            r_, _, _ = control_calidad(d_sub.assign(label=df.loc[m_, "label"].to_numpy()), pr_, b_, marcador, tipo, nombre)
            p(_linea(r_))
            evaluacion.append({**r_, "version": v, "opciones": " ".join(o)})
        mejor = max(evaluacion, key=lambda r_: r_.get("bacc", -1))
        if VERIFICACION_MORFOLOGICA:                 # MV13_5P: la misma combinacion SIN verificacion morfologica
            v, o = mejor["version"], tuple(mejor["opciones"].split()) + ("--sin-verificacion-morfologica",)
            t_al, df_al, b_, ruta_m = tablas[v]
            m_ = df_al["imagen"].isin(imgs_roi).to_numpy(); d_sub = df_al.loc[m_]
            nombre = v + " " + " ".join(o)
            pr_ = correr_04(os.path.join(salida, "eleccion", f"tabla_{v}.parquet"), ruta_m,
                            os.path.join(salida, "eleccion", nombre.replace(" ", "_")), marcador, n_jobs, o)
            r_, _, _ = control_calidad(d_sub.assign(label=df.loc[m_, "label"].to_numpy()), pr_, b_, marcador, tipo, nombre)
            p(_linea(r_))
            evaluacion.append({**r_, "version": v, "opciones": " ".join(o)})
            p(f"   Verificacion morfologica en tus ROIs: BACC con {mejor.get('bacc', float('nan')):.3f} | "
              f"sin {r_.get('bacc', float('nan')):.3f}")
            if r_.get("bacc", -1) > mejor.get("bacc", -1):
                mejor = evaluacion[-1]
        configs = [(mejor["version"], tuple(mejor["opciones"].split()))]
        p(f"-> Con tus ROIs se elige: {mejor['version']} {mejor['opciones'] or '(sin opciones)'} "
          f"(BACC {mejor.get('bacc', float('nan')):.3f})")

    # ---------------- 4) aplicar a TODAS las imagenes ----------------
    final, opciones = configs[0]
    version_base = final
    t_al, df_al, b_, ruta_m = tablas[final]
    p(f"Aplicando el modelo {final} {' '.join(opciones) or ''} a todas las imagenes (04: perfil automatico + "
      f"especialista de cada perfil)...")
    pred = correr_04(t_al, ruta_m, os.path.join(salida, final), marcador, n_jobs, opciones)
    d_eval = df_al.assign(label=df["label"]) if hay_roi else df_al
    res, img, inv = control_calidad(d_eval, pred, b_, marcador, tipo, (final + " " + " ".join(opciones)).strip())
    p(_linea(res))
    resultados = {final: dict(res=res, img=img, inv=inv, pred=pred, carpeta=os.path.join(salida, final),
                              modelo=ruta_m, df=df_al, bundle=b_, tabla=t_al)}
    R = resultados[final]

    # ---------------- 5) autoadaptacion ----------------
    r0 = R["res"]
    hace_falta = (r0["pct_incierto"] > META_INCIERTO or r0.get("pct_grandes_a_estroma", 0) > META_GRANDES
                  or r0.get("caida_invariancia", 0) > META_INVARIANCIA)
    if args.adaptar == "si" or (args.adaptar == "auto" and hace_falta):
        if not tabla_ent:
            p("Autoadaptacion: no encontre la tabla de entrenamiento de CD16 junto al modelo; se omite.")
        else:
            p("Autoadaptacion: CD16 (tus etiquetas) + pseudoetiquetas de alta certeza del marcador...")
            perf = leer_perfiles(R["carpeta"])
            nivel = R["bundle"].get("transferible") or None
            m_ad = adaptar(R["df"], R["pred"], perf, R["bundle"], tabla_ent, os.path.join(salida, "adaptado"),
                           marcador, tipo, n_jobs, args.arboles, nivel)
            if m_ad:
                b_a = tc.cargar_modelo(m_ad)
                pred_a = correr_04(R["tabla"], m_ad, os.path.join(salida, "adaptado"), marcador, n_jobs, opciones)
                d_eval = R["df"].assign(label=df["label"]) if hay_roi else R["df"]
                res_a, img_a, inv_a = control_calidad(d_eval, pred_a, b_a, marcador, tipo, "adaptado")
                p(_linea(res_a))
                mejor = (res_a.get("bacc", 0) > r0.get("bacc", 0) + 0.01) if (hay_roi and not args.rois_solo_medir) \
                    else (puntaje(res_a) < puntaje(r0) - 0.05)
                if mejor:
                    resultados["adaptado"] = dict(res=res_a, img=img_a, inv=inv_a, pred=pred_a,
                                                  carpeta=os.path.join(salida, "adaptado"), modelo=m_ad,
                                                  df=R["df"], bundle=b_a, tabla=R["tabla"])
                    final = "adaptado"
                    R = resultados[final]
                    p("-> Se ACEPTA el modelo adaptado.")
                else:
                    p("-> Se queda el modelo sin adaptar (la adaptacion no mejoro).")
    elif args.adaptar == "auto":
        p("Autoadaptacion: no hace falta (control de calidad dentro de las metas).")
    elif hace_falta:
        p("Control de calidad fuera de meta: revisa esas imagenes en QuPath (05)."
          + ("" if hay_roi else " Opciones: ROIs de verificacion en 3-5 imagenes (el 04m elige solo la mejor "
                                "combinacion y te da metricas reales) o --adaptar si."))

    # ---------------- 5b) MV13_5P_T: fondo + verificacion tumor/estroma (solo transferencia) ----------------
    pred_v, diag_v = None, pd.DataFrame()
    if (VERIFICACION_TRANSFERENCIA and not args.sin_verificacion_transferencia) or (FONDO_TRANSFERENCIA and not args.sin_fondo):
        try:
            import vt_transferencia as vt
            dir_ctx = buscar_dir_contexto(args.tabla)
            p("Verificacion de transferencia (fondo + tumor/estroma)" +
              (f" | contexto: {dir_ctx}" if dir_ctx else " | AVISO: sin imagenes de contexto del 01 (solo reglas de vecindad)"))
            cfg_v = {"verif": VERIFICACION_TRANSFERENCIA and not args.sin_verificacion_transferencia,
                     "fondo": FONDO_TRANSFERENCIA and not args.sin_fondo}
            pv, dv = vt.aplicar(R["df"], R["pred"], dir_ctx, cfg=cfg_v, prefijo="[04m]")
            d_eval = R["df"].assign(label=df["label"]) if hay_roi else R["df"]
            res_v, img_v, inv_v = control_calidad(d_eval, pv, R["bundle"], marcador, tipo, (R["res"]["variante"] + " + verificacion"))
            p(_linea(res_v))
            acepta = True
            if hay_roi and not args.rois_solo_medir and "bacc" in R["res"] and "bacc" in res_v:
                acepta = res_v["bacc"] >= R["res"]["bacc"] - 0.005
                p(f"   Con tus ROIs: BACC sin verificacion {R['res']['bacc']:.3f} | con {res_v['bacc']:.3f} -> "
                  + ("se ACEPTA" if acepta else "NO se aplica (bajaria la BACC)"))
            if acepta:
                pred_v, diag_v = pv, dv
                resultados[final + " + verificacion"] = dict(res=res_v, img=img_v, inv=inv_v, pred=pv,
                                                             carpeta=R["carpeta"], modelo=R["modelo"], df=R["df"],
                                                             bundle=R["bundle"], tabla=R["tabla"])
                R = dict(R, res=res_v, img=img_v, inv=inv_v, pred=pv)
                if FIGURAS_VERIFICACION and dir_ctx:
                    nf = vt.guardar_figuras(pv, dir_ctx, os.path.join(os.path.dirname(args.tabla), "verificacion_transferencia"))
                    p(f"   Figuras de revision ({nf}): verificacion_transferencia\\<imagen>__verificacion.png "
                      "(rojo = paso a Tumor, verde = paso a Estroma, amarillo = fondo retirado)")
        except Exception as e:
            p(f"AVISO: la verificacion de transferencia fallo ({type(e).__name__}: {e}); se quedan las predicciones del modelo.")
            pred_v = None

    # ---------------- predicciones finales donde las busca el 05 ----------------
    destino = os.path.join(os.path.dirname(args.tabla), "predicciones")
    if os.path.isdir(destino):
        shutil.rmtree(destino)
    shutil.copytree(os.path.join(R["carpeta"], "predicciones"), destino)
    for f in ("resumen_cohorte.csv", "perfiles_por_imagen.csv", "perfiles_por_paciente.csv", "diagnostico_filtro_tamano.csv"):
        if os.path.exists(os.path.join(R["carpeta"], f)):
            shutil.copy2(os.path.join(R["carpeta"], f), os.path.join(os.path.dirname(args.tabla), f))
    if pred_v is not None:                       # MV13_5P_T: predicciones verificadas (mismas columnas + las nuevas)
        for img_, g_ in pred_v.groupby("imagen", sort=False):
            g_.to_csv(os.path.join(destino, f"{img_}__pred.csv"), index=False)
        diag_v.to_csv(os.path.join(os.path.dirname(args.tabla), "verificacion_transferencia.csv"), index=False,
                      encoding="utf-8-sig")
        rev_ = diag_v[diag_v.get("motivo", pd.Series("", index=diag_v.index)).astype(str).str.startswith("REVISAR")] \
            if len(diag_v) else diag_v
        for _, f_ in rev_.iterrows():
            p(f"   REVISAR {f_['imagen']}: {f_['motivo']}")
    try:                                         # MV13_5P: que hizo el perfil por paciente
        PF_ = pd.read_csv(os.path.join(os.path.dirname(args.tabla), "perfiles_por_imagen.csv"))
        if "motivo_perfil" in PF_:
            mov_ = PF_[PF_["motivo_perfil"].astype(str).str.contains("->", regex=False)]
            het_ = PF_[PF_["motivo_perfil"].astype(str).str.contains("REVISAR", regex=False)]
            p(f"Perfil por paciente ({MODO_PERFIL_04}): {len(mov_)} imagen(es) tomaron el perfil de su paciente, "
              f"{len(het_)} conservaron un perfil distinto (revisar)")
            for _, f_ in pd.concat([mov_, het_]).iterrows():
                p(f"   {str(f_['imagen'])[:45]:<45s} {f_['motivo_perfil']}")
    except Exception:
        pass

    # ---------------- escala: linfocitos (anclas) del marcador vs los de CD16 ----------------
    A16 = tc.cargar_modelo(args.modelo).get("anclas_entrenamiento")
    if isinstance(A16, pd.DataFrame) and len(A16) and "a_ref_anclas_px2" in R["img"]:
        q = float(np.sqrt(np.nanmedian(R["img"]["a_ref_anclas_px2"]) / np.nanmedian(A16["a_ref_anclas"])))
        p(f"Escala: los linfocitos de {marcador} miden {q:.2f} veces (diametro) los de CD16"
          + ("" if 0.85 <= q <= 1.18 else " -> AVISO: revisa el aumento / el 000 (--ancho): el modelo mide en pixeles"))

    # ---------------- 4/6) informe ----------------
    conc = concordancia_cd16(leer_perfiles(R["carpeta"]), args.modelo)
    if len(conc):
        p(f"Perfil igual al de CD16 en la misma paciente: {int(conc['coincide'].sum())} de {len(conc)} pacientes")
    img_f = R["img"]
    fac = info_al.get(version_base, {}).get("factores") or {}
    if fac:
        img_f["factor_anclas"] = img_f["imagen"].map(fac)
    resumen = pd.DataFrame([{**v["res"], "modelo": k} for k, v in resultados.items()])
    ruta_x = os.path.join(os.path.dirname(args.tabla), f"informe_04m_{marcador}.xlsx")
    try:
        with pd.ExcelWriter(ruta_x) as xw:
            pd.DataFrame([{"marcador": marcador, "tipo": tipo, "imagenes": df["imagen"].nunique(),
                           "version_final": final, "opciones_04": " ".join(opciones),
                           "modelo": os.path.basename(R["modelo"]),
                           "alineacion": info_al.get(version_base, {}).get("variante", "")}]
                         ).to_excel(xw, sheet_name="resumen", index=False)
            resumen.round(4).to_excel(xw, sheet_name="control_calidad", index=False)
            if evaluacion:
                pd.DataFrame(evaluacion).round(4).to_excel(xw, sheet_name="eleccion_con_ROIs", index=False)
            V = pd.concat([pd.DataFrame(v["variantes"]).assign(modelo=k) for k, v in info_al.items() if v["variantes"]]) \
                if any(v["variantes"] for v in info_al.values()) else pd.DataFrame()
            if len(V):
                V.round(4).to_excel(xw, sheet_name="alineacion", index=False)
            img_f.to_excel(xw, sheet_name="por_imagen", index=False)
            if len(R["inv"]):
                R["inv"].round(4).to_excel(xw, sheet_name="invariancia_DAB")
            if len(conc):
                conc.to_excel(xw, sheet_name="concordancia_CD16", index=False)
            if len(diag_v):
                diag_v.to_excel(xw, sheet_name="verificacion_T_E", index=False)
    except Exception as e:
        p(f"(no se pudo escribir el Excel: {e})")
    figura_invariancia(R["inv"], None, marcador, os.path.join(os.path.dirname(args.tabla), f"invariancia_DAB_{marcador}.png"))
    with open(os.path.join(salida, "resumen_04m.json"), "w", encoding="utf-8") as fh:
        json.dump({"marcador": marcador, "tipo": tipo, "version_final": final, "modelo": R["modelo"],
                   "opciones_04": " ".join(opciones), "hay_rois": bool(hay_roi),
                   "eleccion_con_rois": bool(evaluacion), "rois_solo_medir": bool(args.rois_solo_medir),
                   "alineacion": info_al.get(version_base, {}).get("variante", ""),
                   "resultados": {k: {kk: (None if (isinstance(vv, float) and not np.isfinite(vv)) else vv)
                                      for kk, vv in v["res"].items()} for k, v in resultados.items()}},
                  fh, indent=1, default=str)
    _semaforo(R["res"], tipo)
    p(f"Modelo final: {final} ({os.path.basename(R['modelo'])})")
    p(f"Predicciones: {destino}  (importalas con el 05)")
    p(f"Informe: {ruta_x}")
    if hay_roi:
        p("Metricas formales (IC 95 %, ROC, por perfil): 15_reporte_desempeno.py con COHORTE = \"marcador\""
          + ("" if args.rois_solo_medir else " | OJO: la combinacion se ELIGIO con estas ROIs -> metricas optimistas; "
             "para el articulo vuelve a correr con ROIS_SOLO_MEDIR = True"))
    p("Siguiente: 05 (reimportar en QuPath) -> 06 (MARCADOR = '" + marcador + "') -> 07 / 08")


def buscar_dir_contexto(tabla):
    """export_celulas\\contexto del proyecto del marcador (lo escribe el 01)."""
    base = os.path.dirname(os.path.abspath(tabla))
    for c in (os.path.join(base, "export_celulas", "contexto"), os.path.join(base, "contexto")):
        if os.path.isdir(c):
            return c
    for rt, dirs, fs in os.walk(base):
        if rt[len(base):].count(os.sep) >= 3:
            dirs[:] = []
        if os.path.basename(rt).lower() == "contexto" and any(f.endswith(".png") for f in fs):
            return rt
    return None


def leer_perfiles(carpeta):
    f = os.path.join(carpeta, "perfiles_por_imagen.csv")
    return pd.read_csv(f) if os.path.exists(f) else pd.DataFrame()


def alinear(df, bundle, tabla_ent, n_jobs):
    """(variante elegida, factores de anclas, tabla de variantes) en una muestra de imagenes."""
    imgs = df["imagen"].unique()
    dm = df[df["imagen"].isin(pd.Series(imgs).sample(MUESTRA_IMAGENES, random_state=0))].copy() \
        if len(imgs) > MUESTRA_IMAGENES else df.copy()
    principal = espacio_principal(df)
    h_obj, fuente_h = h_obj_cd16(bundle, tabla_ent)
    p(f"Alineacion de la hematoxilina: principal = {principal}; espacios en la tabla: "
      f"{espacios_disponibles(df) or ['(solo el principal; 00 anterior a v11.3)']}; "
      f"H_ref de las anclas de CD16 = {h_obj:.4f} ({fuente_h or 'no disponible'})")
    cands = [("tal cual", dm)]
    for k in espacios_disponibles(df):
        if k != principal:
            cands.append((f"espacio {k}", reconstruir(con_espacio(dm, k), n_jobs)))
    if np.isfinite(h_obj):
        for nm, _ in list(cands):
            base_raw = dm if nm == "tal cual" else con_espacio(dm, nm.split()[-1])
            d_a, _ = con_anclas(base_raw, h_obj)
            cands.append((nm + " + anclas", reconstruir(d_a, n_jobs)))
    variantes = []
    for nm, d_ in cands:
        c, f, _ = tc.corrimiento_features(bundle, d_)
        variantes.append({"variante": nm, "corrimiento": c, "fuera_1_99": f})
        p(f"   {nm:<24s} corrimiento {c:.3f} IQR | fuera del rango 1-99 %: {100 * f:.1f} %")
    V = pd.DataFrame(variantes)
    elegido = "tal cual"
    if V["corrimiento"].notna().any():
        b = V.loc[V["corrimiento"].idxmin()]
        c0 = float(V.loc[V["variante"] == "tal cual", "corrimiento"].iloc[0])
        if b["variante"] != "tal cual" and b["corrimiento"] <= 0.95 * c0:
            elegido = b["variante"]
    p(f"   -> variante elegida: {elegido}")
    return elegido, {}, variantes


def _linea(r):
    s = (f"   [{r['variante']}] incierto {r['pct_incierto']:.1f} % | tumor {r['pct_tumor']:.1f} % | "
         f"corrimiento {r['corrimiento']:.3f} | grandes->Estroma {r.get('pct_grandes_a_estroma', np.nan):.1f} %")
    if np.isfinite(r.get("caida_invariancia", np.nan)):
        s += f" | caida de % tumor en nidos 3+ vs 0/1+: {100 * r['caida_invariancia']:.1f} puntos"
    if "bacc" in r:
        s += f" | ROIs: sens {r['sensibilidad']:.3f} espec {r['especificidad']:.3f} BACC {r['bacc']:.3f}"
        if "auc" in r:
            s += f" AUC {r['auc']:.3f}"
    return s


def _semaforo(r, tipo):
    def luz(ok, cerca):
        return "VERDE" if ok else ("AMBAR" if cerca else "ROJO")
    p("Control de calidad (sin ROIs):")
    c = r.get("corrimiento", np.nan)
    if np.isfinite(c):
        p(f"   corrimiento {c:.2f} IQR ............ {luz(c <= META_CORRIMIENTO, c <= 2 * META_CORRIMIENTO)}")
    p(f"   incierto {r['pct_incierto']:.1f} % ............... {luz(r['pct_incierto'] <= META_INCIERTO, r['pct_incierto'] <= 2 * META_INCIERTO)}")
    g = r.get("pct_grandes_a_estroma", np.nan)
    if np.isfinite(g):
        p(f"   nucleos grandes agrupados llamados Estroma {g:.1f} % ... {luz(g <= META_GRANDES, g <= 2 * META_GRANDES)}")
    ci = r.get("caida_invariancia", np.nan)
    if tipo != "inmune" and np.isfinite(ci):
        p(f"   invariancia a la DAB {100 * ci:.1f} puntos .. {luz(ci <= META_INVARIANCIA, ci <= 2 * META_INVARIANCIA)}")
    if "bacc" in r:
        p(f"   ROIs: BACC {r['bacc']:.3f} ............... {luz(r['bacc'] >= 0.90, r['bacc'] >= 0.85)}")


def figura_invariancia(inv_b, inv_a, marcador, ruta):
    if inv_b is None or not len(inv_b):
        return
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5.2, 3.4), dpi=150)
        x = np.arange(len(inv_b))
        w = 0.38 if inv_a is not None and len(inv_a) else 0.6
        ax.bar(x - (w / 2 if inv_a is not None and len(inv_a) else 0), 100 * inv_b["pct_tumor"], w,
               color="#4a6fa5", label="modelo CD16")
        if inv_a is not None and len(inv_a):
            ax.bar(x + w / 2, 100 * inv_a["pct_tumor"].reindex(inv_b.index), w, color="#c9733a", label="adaptado")
        ax.set_xticks(x, inv_b.index)
        ax.set_ylim(0, 100)
        ax.set_xlabel(f"Nivel de DAB ({marcador})")
        ax.set_ylabel("% clasificado Tumor\n(celulas en el centro de nidos)")
        ax.set_title("Invariancia a la tincion: las barras deben ser iguales", fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(ruta)
        plt.close(fig)
    except Exception:
        pass


if __name__ == "__main__":
    main()
