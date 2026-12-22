# -*- coding: utf-8 -*-
"""
03_entrenar_modelo.py   (MV12.2 - perfiles + especialistas + infiltrantes por nido + correccion por perfil + multimarcador)
=========================================================================================
MV12.1:
  * PERFIL POR NOMBRE: una imagen que empieza con P1_..P4_ (lo pone el 00a en
    las carpetas por perfil) se entrena con ese perfil. Orden de prioridad:
    --perfiles CSV  >  prefijo del nombre  >  automatico.
  * CORRECCION POR PERFIL despues de la decision de los bosques: un modelo
    logistico por perfil (pesos interpretables) revisa Tumor/Estroma/Incierto
    con las caracteristicas que mas separan tumor de estroma EN ESE PERFIL.
    Salida: pesos_correccion_por_perfil.csv. Desactivar: --sin-correccion.
MV12:
  * PERFIL de cada imagen de entrenamiento (P1 nidos cohesivos, P2 nidos
    pequenos/cordones, P3 solido mixto, P4 celulas pequenas dispersas) a partir
    de SUS celulas tumorales. Automatico (reglas) o tuyo: --perfiles
    perfiles_imagen.csv (columnas imagen, perfil; vale "P1".."P4"). Lo que no
    pongas en el CSV se asigna solo. Salida: perfiles_entrenamiento.csv.
  * un modelo ESPECIALISTA por perfil (mismo modelo, peso x5 a sus imagenes).
  * en la validacion cruzada, el perfil de las imagenes de prueba se predice
    FUERA DE PLIEGUE (sin ver al paciente): cv_perfiles_por_imagen.csv.
  --sin-perfiles      modelo MV11 (sin perfiles ni especialistas)
  --sin-especialistas perfiles (para infiltrantes y el reporte) pero un solo modelo
MV11:
  --etiquetas export_celulas : toma las etiquetas NUEVAS de los CSV de 01 (tu
      revision de las ROIs Propuesta) sin tener que rehacer 02 (las features no
      dependen de las etiquetas). Recomendado tras 12_evaluar_revision.py.
  --max-por-clase 800 (default): submuestreo espacial de etiquetas por
      (imagen, clase). Misma exactitud, 3-7 veces mas rapido. 0 = todas.
  Las celulas de ROIs Propuesta aceptadas pesan PESO_PROPUESTA (ts_common, 1.0).

Entrena:
  * MODELO DE REGION (Tumor vs Estroma): etapa 1 (celula + vecindario +
    arquitectura de nido + pixel) y etapa 2 (auto-contexto, solo con >= 3
    pacientes etiquetados). En prediccion se recalibra el corte por imagen.
  * MODELO DE TIPO celular (tumoral vs estromal/inmune) con la morfologia
    PROPIA de la celula: es el que reconoce a los Infiltrantes dentro de nidos.
Etiquetas aceptadas: Tumor, Stroma, Infiltrante (Infiltrante cuenta como
region tumoral y como tipo estromal). DAB nunca es feature.

Validacion: GroupKFold POR PACIENTE (externo) con OOF interno. Reporta la
exactitud por imagen (la que importa) y el % de infiltrantes por imagen.

Uso:
    python 03_entrenar_modelo.py --tabla ./tabla_features.parquet
    python 03_entrenar_modelo.py --tabla ./tabla_features.parquet --extra ../otro_marcador/tabla_features.parquet
    python 03_entrenar_modelo.py --sin-cv
"""

import argparse
import glob
import os
import sys
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entorno_mv13  # noqa: E402  mismas versiones de paquetes que el modelo en todas las PCs
entorno_mv13.preparar()

import numpy as np
import pandas as pd
import joblib

from sklearn.model_selection import GroupKFold
from sklearn.metrics import balanced_accuracy_score, roc_auc_score, confusion_matrix

import ts_common as tc

# =====================================================================================
# INTERRUPTOR (lo decides tu): perfil POR IMAGEN o POR PACIENTE
#   "imagen"   cada imagen tiene su propio perfil (una paciente puede tener campos P1 y P3)
#   "paciente" todas las imagenes de una paciente reciben UN solo perfil
MODO_PERFIL = "imagen"        # <-- escribe aqui: "imagen" o "paciente"
#   (tambien puedes usar --modo-perfil en la terminal; la terminal manda sobre esta linea)
# =====================================================================================

# =====================================================================================
# MODELO A ENTRENAR (MV13_5P)
#   None        -> modelo COMPLETO de CD16 (modelo_ts_v10.joblib). El mejor para CD16.
#   "molecular" -> MV13_5P_Transferible: sin contexto de pixel ni hematoxilina (otros marcadores; articulo)
#   "inmune"    -> MV13_5P_Transferible_inmune: sin contexto de pixel (inmunes normalizados con Macenko)
#   Los transferibles se guardan en modelos_transferibles\ (no pisan los archivos del completo).
TRANSFERIBLE = None           # <-- None, "molecular" o "inmune"
# =====================================================================================

# =====================================================================================
# NUCLEOS DEL PROCESADOR (lo decides tu). Mas nucleos = mas rapido y EL MISMO resultado.
NUCLEOS = 18                  # <-- escribe aqui cuantos nucleos usar (si tu PC tiene menos, usa los que tenga)
# =====================================================================================
import warnings
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)


def _cargar(ruta):
    if ruta.lower().endswith(".parquet"):
        return pd.read_parquet(ruta)
    return pd.read_csv(ruta, low_memory=False)


def refrescar_etiquetas(df, carpeta):
    """Reemplaza label / es_correccion / origen_etiqueta con las del export de 01."""
    archivos = [a for a in glob.glob(os.path.join(carpeta, "*.csv")) if tc._es_csv_export(a)]
    partes = []
    for a in archivos:
        cab = pd.read_csv(a, nrows=0).columns
        cols = [c for c in ("id", "imagen", "label", "es_correccion", "origen_etiqueta") if c in cab]
        if "id" not in cols or "label" not in cols:
            continue
        e = pd.read_csv(a, usecols=cols, dtype={"id": str, "label": str}, low_memory=False)
        if "imagen" not in e.columns:
            e["imagen"] = os.path.splitext(os.path.basename(a))[0]
        e["imagen"] = e["imagen"].astype(str)
        partes.append(e)
    if not partes:
        sys.exit(f"[03] No encontre CSV de export con 'id' y 'label' en {carpeta}.")
    E = pd.concat(partes, ignore_index=True).drop_duplicates(["imagen", "id"], keep="last")
    E["label"] = E["label"].astype(str).str.strip()
    E["label"] = E["label"].where(E["label"].isin(tc.ETIQUETAS_VALIDAS))
    nuevas = set(E["imagen"]) - set(df["imagen"])
    if nuevas:
        print(f"[03] AVISO: {len(nuevas)} imagen(es) del export no estan en la tabla (corre 02 para "
              f"incluirlas): {sorted(nuevas)[:5]}")
    df = df.copy()
    df["id"] = df["id"].astype(str)
    df = df.drop(columns=[c for c in ("label", "es_correccion", "origen_etiqueta") if c in df.columns])
    df = df.merge(E, on=["imagen", "id"], how="left")
    print(f"[03] Etiquetas tomadas de {carpeta}: {int(df['label'].notna().sum()):,} celulas etiquetadas")
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tabla", default=None)
    ap.add_argument("--extra", nargs="*", default=[],
                    help="Tablas de features de OTROS proyectos/marcadores para entrenar juntos "
                         "(la region Tumor/Estroma no depende del marcador: mas pacientes = mejor)")
    ap.add_argument("--salida", default=None)
    ap.add_argument("--dir", default=None)
    ap.add_argument("--arboles", type=int, default=400, help="arboles por bosque (RF y ET)")
    ap.add_argument("--min-samples-leaf", type=int, default=3)
    ap.add_argument("--n-jobs", type=str, default=NUCLEOS,
                    help="nucleos del procesador (default: la linea NUCLEOS al inicio del script; mismo resultado)")
    ap.add_argument("--folds", type=int, default=5, help="pliegues externos (por paciente)")
    ap.add_argument("--folds-oof", type=int, default=3, help="pliegues internos para p1 OOF")
    ap.add_argument("--peso-correccion", type=float, default=2.0)
    ap.add_argument("--sin-etapa2", action="store_true")
    ap.add_argument("--sin-cv", action="store_true")
    ap.add_argument("--umbrales-auto", action="store_true",
                    help="guarda en el modelo la banda Incierto sugerida (~90%% precision)")
    ap.add_argument("--precision-objetivo", type=float, default=0.90)
    ap.add_argument("--etiquetas", default=None,
                    help="carpeta export_celulas de 01: usa sus etiquetas (sin rehacer 02)")
    ap.add_argument("--max-por-clase", type=int, default=800,
                    help="max. celulas etiquetadas por (imagen, clase) para entrenar; 0 = todas")
    ap.add_argument("--perfiles", default=None,
                    help="MV12: CSV con columnas imagen,perfil (P1..P4) para fijar el perfil de imagenes de entrenamiento")
    ap.add_argument("--sin-perfiles", action="store_true", help="MV12 desactivado: modelo MV11")
    ap.add_argument("--sin-especialistas", action="store_true", help="perfiles sin modelos especialistas")
    ap.add_argument("--sin-correccion", action="store_true",
                    help="MV12.1: sin la correccion por perfil despues de los bosques")
    ap.add_argument("--modo-perfil", choices=["imagen", "paciente"], default=MODO_PERFIL,
                    help="MV12.2: perfil POR IMAGEN (cada campo el suyo) o POR PACIENTE (uno solo para todas sus "
                         "imagenes). Default: la linea MODO_PERFIL al inicio de este script. Se guarda en el modelo")
    ap.add_argument("--marcador", default=None,
                    help="MV12.2: auto (default: por el nombre de las imagenes), inmune, tumoral, ninguno o el "
                         "nombre (CD16, HER2...). Solo afecta las reglas de DAB de la validacion")
    ap.add_argument("--transferible", nargs="?", const="molecular", default=TRANSFERIBLE, choices=["molecular", "inmune"],
                    help="MV12.3: modelo para OTROS marcadores (lo usa el 04m). molecular = sin variables de "
                         "tincion (pixel y hematoxilina); inmune = sin pixel (la hematoxilina ya viene igualada "
                         "por Macenko). Se guarda como modelos_transferibles\\modelo_MV13_5P_Transferible[_inmune].joblib")
    args = ap.parse_args()
    if args.transferible:
        tc.SIN_TINCION = "tincion" if args.transferible == "molecular" else "pixel"
        print(f"[03] MODELO TRANSFERIBLE ({args.transferible}): sin "
              f"{'contexto de pixel ni hematoxilina' if args.transferible == 'molecular' else 'contexto de pixel'}. "
              f"Para aplicar el modelo de CD16 a otros marcadores con el 04m.")
    if args.marcador:
        tc.MARCADOR_TIPO = tc.resolver_marcador([], args.marcador)[0]
    if args.modo_perfil:
        tc.MODO_PERFIL = args.modo_perfil
    print(f"[03] Modo de perfil: POR {tc.modo_perfil_activo().upper()} (cambiar: --modo-perfil imagen|paciente)")
    args.n_jobs = tc.nucleos_validos(args.n_jobs)
    tc.NUCLEOS = args.n_jobs
    print(f"[03] Nucleos del procesador: {args.n_jobs}", flush=True)
    print(f"[03] ts_common: {os.path.abspath(tc.__file__)} | {tc.VERSION_MODELO} | filtro de tamano "
          f"{tc.FILTRO_TAMANO_VERSION} | perfilador {tc.PERFIL_HIBRIDO_VERSION}", flush=True)
    if args.sin_correccion:
        tc.CORRECCION_HABILITADA = False

    if args.tabla is None:
        args.tabla = tc.elegir_tabla("entrenamiento", extra_dirs=[args.dir] if args.dir else None, prefijo="[03]")
        if args.tabla is None:
            sys.exit("[03] No encontre la tabla de features. Corre 02 o pasa --tabla.")
    print(f"[03] Tabla: {args.tabla}")
    if args.salida is None:
        # MV12.3: el transferible va a su propia subcarpeta para no pisar los archivos del modelo normal
        # (perfiles_entrenamiento.csv, pesos_correccion_por_perfil.csv, cv_*.csv)
        args.salida = os.path.join(os.path.dirname(os.path.abspath(args.tabla)),
                                   *(["modelos_transferibles"] if args.transferible else []),
                                   {None: "modelo_ts_v10.joblib", "molecular": "modelo_MV13_5P_Transferible.joblib",
                                    "inmune": "modelo_MV13_5P_Transferible_inmune.joblib"}[args.transferible])
    os.makedirs(os.path.dirname(os.path.abspath(args.salida)), exist_ok=True)

    principal = _cargar(args.tabla)
    base_tabla = os.path.dirname(os.path.abspath(args.tabla))
    if args.etiquetas and not os.path.isdir(args.etiquetas):      # ruta relativa a la carpeta de la tabla
        alt = os.path.join(base_tabla, args.etiquetas)
        if os.path.isdir(alt):
            args.etiquetas = alt
        else:
            sys.exit(f"[03] No existe la carpeta de etiquetas '{args.etiquetas}' (ni en {base_tabla}).")
    tiene = "label" in principal.columns and principal["label"].isin(tc.ETIQUETAS_VALIDAS).any()
    if not args.etiquetas and not tiene:
        # MV11: la tabla de 02 se hizo ANTES de revisar las ROIs -> tomar las etiquetas del export de 01
        exp = tc.buscar_carpeta_export(extra_dirs=[base_tabla] + ([args.dir] if args.dir else []))
        if exp:
            print(f"[03] La tabla no tiene etiquetas: las tomo del export de 01 ({exp}).")
            args.etiquetas = exp
    if args.etiquetas:
        principal = refrescar_etiquetas(principal, args.etiquetas)
    partes = [principal] + [_cargar(e) for e in args.extra]
    if args.extra:
        print(f"[03] Tablas extra: {len(args.extra)} (se entrenan juntas)")
    # MV12.2: marcador de cada tabla (la parte tumor/estroma no usa DAB: se pueden mezclar marcadores)
    marc_tablas = []
    for nom_t, t in zip([args.tabla] + list(args.extra), partes):
        tp_, nm_, mot_ = tc.resolver_marcador(t["imagen"].astype(str).unique(), args.marcador)
        marc_tablas.append({"tabla": os.path.basename(str(nom_t)), "nombre": nm_, "tipo": tp_,
                            "imagenes": int(t["imagen"].nunique())})
        print(f"[03] Marcador de {os.path.basename(str(nom_t))}: {nm_ or '?'} -> tipo {tp_} ({mot_})")
    if len({m["nombre"] for m in marc_tablas}) > 1:
        print("[03] Entrenamiento MULTIMARCADOR: mas variedad de tincion = modelo mas transferible a marcadores nuevos")
    df = pd.concat(partes, ignore_index=True)
    if "label" not in df.columns:
        sys.exit("[03] La tabla no tiene 'label'.")
    df["label"] = df["label"].where(df["label"].isin(tc.ETIQUETAS_VALIDAS))
    df["paciente"] = df["imagen"].map(tc.extraer_paciente)
    lab = df["label"].notna().to_numpy()
    if lab.sum() == 0:
        sys.exit("[03] No hay celulas etiquetadas Tumor/Stroma/Infiltrante.")
    df = df[df["imagen"].isin(set(df.loc[lab, "imagen"]))].reset_index(drop=True)
    lab = df["label"].notna().to_numpy()
    y = (tc.etiqueta_region(df["label"].to_numpy()) > 0.5)
    if "origen_etiqueta" in df.columns:
        og = df.loc[lab, "origen_etiqueta"].fillna("").replace("", "manual").value_counts().to_dict()
        print(f"[03] Origen de las etiquetas: {og}")
    label_completa = df["label"].copy()          # para evaluar (13) con TODAS las etiquetas
    if args.max_por_clase and args.max_por_clase > 0:
        n0 = int(lab.sum())
        df["label"] = tc.submuestrear_etiquetas(df, args.max_por_clase)
        print(f"[03] Submuestreo espacial: {n0:,} -> {int(df['label'].notna().sum()):,} celulas para entrenar "
              f"(max {args.max_por_clase} por imagen y clase; la validacion usa TODAS)")

    feats1 = tc.columnas_feature(df, etapa=1)
    if any(tc.es_columna_tincion(c) for c in feats1):
        sys.exit("[03] ERROR: columnas de tincion dentro de las features.")
    cuenta = df.loc[lab, "label"].value_counts().to_dict()
    n_pac = df.loc[lab, "paciente"].nunique()
    print(f"[03] {tc.VERSION_MODELO} | etiquetas {cuenta} | imagenes {df['imagen'].nunique()} | pacientes {n_pac}")
    print(f"[03] Features region etapa 1: {len(feats1)} | tipo celular: {len(tc.columnas_tipo(df))}")
    if n_pac < 3:
        print(f"[03] AVISO: solo {n_pac} paciente(s) con etiquetas. Sin validacion cruzada no hay forma de "
              f"saber si el modelo generaliza; la etapa 2 se desactiva. Anota >= 3 pacientes.")
    if (df["label"] == tc.CLASE_INFILTRANTE).sum() == 0:
        print("[03] (sin etiquetas 'Infiltrante': el modelo de tipo aprende de Stroma vs Tumor y limpia "
              "automaticamente las celulas estromales dentro de las regiones Tumor)")

    fab = lambda: tc.ConsensoBosques(n_estimators=args.arboles, n_jobs=args.n_jobs,
                                     min_samples_leaf=args.min_samples_leaf)
    perfiles_usuario = {}
    if not args.perfiles and not args.sin_perfiles:      # MV12.2: TUS perfiles (00e/00d/00a), se buscan solos
        imgs_t = df["imagen"].astype(str).unique()
        c, n_c = tc.buscar_perfiles_usuario(imgs_t, [base_tabla, os.getcwd(), os.path.dirname(os.path.abspath(__file__))])
        if c and n_c:
            args.perfiles = c
            print(f"[03] Tus perfiles encontrados solos: {c} ({n_c} de {len(imgs_t)} imagenes; otro archivo: --perfiles)")
    if args.perfiles:
        ruta_p = args.perfiles if os.path.isfile(args.perfiles) else os.path.join(base_tabla, args.perfiles)
        tp = pd.read_csv(ruta_p, encoding="utf-8-sig")
        crudo = {}
        for _, rr in tp.iterrows():
            pn = tc.normalizar_perfil(rr.get("perfil"))
            if pn:
                crudo[str(rr["imagen"])] = pn
                if "imagen_original" in tp and pd.notna(rr.get("imagen_original")):
                    crudo.setdefault(str(rr["imagen_original"]), pn)
        # empareja con o sin extension y con o sin prefijo P#_ (MV12.1)
        perfiles_usuario = tc.emparejar_nombres(crudo, df["imagen"].astype(str).unique())
        print(f"[03] Perfiles fijados por ti: {len(perfiles_usuario)} imagen(es) de la tabla ({ruta_p})")
    n_pref = len(tc.perfiles_por_nombre(df["imagen"].astype(str).unique()))
    if n_pref and not args.sin_perfiles:
        print(f"[03] Perfil por prefijo del nombre (P1_..P4_, del 00a): {n_pref} imagen(es)")
    if not args.sin_perfiles and tc.modo_perfil_activo() == "paciente":
        base_p = {**tc.perfiles_por_nombre(df["imagen"].astype(str).unique()), **perfiles_usuario}
        perfiles_usuario, cambios_p = tc.unificar_perfiles_paciente(base_p)
        for pac_, antes_, despues_, emp_ in cambios_p:
            print(f"[03] Modo POR PACIENTE: {pac_} tenia imagenes {'/'.join(antes_)} -> todas {despues_}"
                  + ("  (EMPATE: decide tu en perfiles_imagen.csv)" if emp_ else ""))
    n_img = df["imagen"].nunique()
    sin_tuyo = n_img - len(set(perfiles_usuario) | set(tc.perfiles_por_nombre(df["imagen"].astype(str).unique())))
    if not args.sin_perfiles and sin_tuyo > 0:
        aviso = (f"[03] ATENCION: {sin_tuyo} de {n_img} imagenes NO tienen TU perfil (ni en perfiles_imagen.csv ni "
                 f"en el prefijo P#_ del nombre):\n"
                 f"     su perfil de entrenamiento sera AUTOMATICO y el perfilador v2 no las usara como referencia.\n"
                 f"     Pon perfiles_imagen.csv junto a la tabla ({base_tabla})\n"
                 f"     o corre: python 03_entrenar_modelo.py --tabla \"<tabla>\" --perfiles \"<ruta>\\perfiles_imagen.csv\"")
        print("\n" + "!" * 100 + "\n" + aviso + "\n" + "!" * 100 + "\n")
    if args.sin_perfiles:
        tc.PERFIL_HABILITADO = False

    def entrenar(d, verbose):
        if args.sin_perfiles:
            return tc.entrenar_v10(d, args.peso_correccion, args.folds_oof, fab, etapa2, verbose=verbose)
        return tc.entrenar_mv12(d, args.peso_correccion, args.folds_oof, fab, etapa2, verbose=verbose,
                                perfiles_usuario=perfiles_usuario, especialistas=not args.sin_especialistas)
    etapa2 = not args.sin_etapa2
    umbral_inf, umbral_sup = tc.UMBRAL_INF, tc.UMBRAL_SUP

    pac = df["paciente"].to_numpy()
    upac = np.unique(pac[lab])
    perf_oof_tabla = None
    if not args.sin_cv and len(upac) >= 2:
        k = min(args.folds, len(upac))
        print(f"\n[03] Validacion cruzada por paciente: {k} pliegues. Usa --sin-cv para saltarla.")
        P = np.full(len(df), np.nan); IND = P.copy(); CLS = np.array([""] * len(df), dtype=object)
        PT = P.copy(); P1 = P.copy(); FOLD = np.zeros(len(df), int); INDI = P.copy()
        UBI = np.array([""] * len(df), dtype=object); perf_oof = []
        CORR = np.array([""] * len(df), dtype=object)
        PEQ = np.zeros(len(df)); LIM = np.zeros(len(df)); LREC = np.zeros(len(df))   # reasignadas por reglas
        t0 = time.time()
        for f, (_, te_p) in enumerate(GroupKFold(n_splits=k).split(upac, groups=upac), 1):
            te = np.isin(pac, upac[te_p])
            b = entrenar(df[~te].reset_index(drop=True), verbose=False)
            # sin etiquetas del paciente de prueba (ni para recalibrar ni para respetar anotaciones)
            tc.PERFIL_USAR_PREFIJO = False      # MV12.2: el perfil del paciente de prueba lo decide el modelo
            tc.PERFIL_V2_EXCLUIR_PACIENTES = set(upac[te_p])   # ... sin compararlo con sus propias imagenes
            try:
                r = tc.predecir_completo(b, df[te].drop(columns=["label"]).reset_index(drop=True))
            finally:
                tc.PERFIL_USAR_PREFIJO = True
                tc.PERFIL_V2_EXCLUIR_PACIENTES = set()
            P[te], IND[te], CLS[te] = r["prob_region"], r["indice"], r["clase"]
            PT[te], P1[te], FOLD[te] = r["prob_tipo_estromal"], r["p1"], f
            INDI[te] = r.get("indice_infiltrantes", r["indice"])
            UBI[te] = r.get("ubicacion_infiltrante", np.array([""] * int(te.sum()), dtype=object))
            CORR[te] = r.get("correccion", np.array([""] * int(te.sum()), dtype=object))
            nte = int(te.sum())
            PEQ[te] = np.asarray(r.get("pequena_no_tumoral", np.zeros(nte, bool)), float)
            LIM[te] = np.asarray(r.get("estroma_limitrofe", np.zeros(nte, bool)), float)
            LREC[te] = np.asarray(r.get("linfocito_reclasificado", np.zeros(nte, bool)), float)
            if len(r.get("diag_perfiles", [])):
                perf_oof.append(r["diag_perfiles"].assign(pliegue=f))
            m = te & lab
            ba = balanced_accuracy_score(y[m], P[m] >= .5) if len(set(y[m])) > 1 else np.nan
            print(f"[03]   pliegue {f}/{k}: bacc region={ba:.3f} ({', '.join(upac[te_p][:4])}) "
                  f"[{time.time() - t0:.0f}s]")
        print("\n[03] === Fuera-de-pliegue (region Tumor vs Estroma) ===")
        print(f"[03] bacc global={balanced_accuracy_score(y[lab], P[lab] >= .5):.3f}  "
              f"AUC={roc_auc_score(y[lab], P[lab]):.3f}")
        filas = []
        for img, g in df.groupby("imagen", sort=False):
            idx = g.index.to_numpy(); m = idx[lab[idx]]
            yy, pp = y[m], P[m]
            I = float(np.nanmean(IND[idx]))
            fila = {"imagen": img, "n_etiq": len(m),
                    "bacc": balanced_accuracy_score(yy, pp >= .5) if len(set(yy)) > 1 else np.nan,
                    "recall_T": (pp[yy] >= .5).mean() if yy.any() else np.nan,
                    "recall_S": (pp[~yy] < .5).mean() if (~yy).any() else np.nan,
                    "indice_anidamiento": round(I, 3), "patron": tc.patron_por_indice(I)}
            fila.update(tc.metricas_infiltrantes(CLS[idx], float(np.nanmean(INDI[idx]))))
            fila["n_infiltrante_periferia"] = int((UBI[idx] == "periferia").sum())
            fila["n_corregidas_perfil"] = int((CORR[idx] != "").sum())
            filas.append(fila)
        rep = pd.DataFrame(filas)
        if perf_oof:
            po = pd.concat(perf_oof, ignore_index=True); perf_oof_tabla = po
            rep = rep.merge(po[["imagen", "perfil", "confianza", "imagen_afin"]].rename(
                columns={"perfil": "perfil_oof", "confianza": "conf_perfil_oof"}), on="imagen", how="left")
        print(rep.round(3).to_string(index=False))
        print(f"[03] bacc media por imagen: {rep['bacc'].mean():.3f}")
        if "origen_etiqueta" in df.columns and (df.loc[lab, "origen_etiqueta"] == "propuesta").mean() > 0.5:
            print("[03] OJO: la mayoria de las etiquetas son ROIs Propuesta (zonas faciles por diseno): esta "
                  "validacion sale optimista (~0.99). La prueba real es tu revision (12) y ver el resultado de "
                  "04/05 en imagenes NO seleccionadas. Validado en las imagenes de prueba: ~0.90-0.95.")
        rep.to_csv(os.path.join(os.path.dirname(os.path.abspath(args.salida)), "cv_por_imagen_v10.csv"), index=False)
        # predicciones fuera-de-pliegue por celula (las usa 13_evaluar_modelo.py)
        oof = pd.DataFrame({"id": df["id"].astype(str) if "id" in df else np.arange(len(df)),
                            "imagen": df["imagen"], "paciente": df["paciente"],
                            "label": label_completa.values, "prob_tumor": P, "prob_tumor_etapa1": P1,
                            "prob_tipo_estromal": PT, "clase_predicha": CLS, "indice_anidamiento": IND,
                            "pliegue": FOLD, "ubicacion_infiltrante": UBI, "correccion_perfil": CORR,
                            "pequena_no_tumoral": PEQ, "estroma_limitrofe": LIM, "linfocito_reclasificado": LREC,
                            "origen_etiqueta": df["origen_etiqueta"].values if "origen_etiqueta" in df else ""})
        # MV13_5P: TODAS las celulas (anotadas o no) fuera de pliegue -> % de celulas por clase y % CD16+
        # por paciente sin que el modelo haya visto a esa paciente (lo usa 16_comparar_patologos.py)
        try:
            extra_cols = [c for c in ("centroid_x", "centroid_y", "dab_media", "dab_cel_media", "Cytoplasm: DAB: Mean",
                                      "Cell: DAB: Mean", "Nucleus: DAB: Mean") if c in df.columns]
            todas = oof.assign(**{c: df[c].values for c in extra_cols})
            todas.to_parquet(os.path.join(os.path.dirname(os.path.abspath(args.salida)), "cv_predicciones_oof_todas.parquet"),
                             index=False)
        except Exception as e:
            print(f"[03] (no se guardo cv_predicciones_oof_todas.parquet: {e})")
        oof = oof[oof["label"].notna()]
        ruta_oof = os.path.join(os.path.dirname(os.path.abspath(args.salida)), "cv_predicciones_oof.csv")
        oof.to_csv(ruta_oof, index=False)
        print(f"[03] Predicciones fuera-de-pliegue por celula -> {ruta_oof}  (evalua con 13_evaluar_modelo.py)")
        print(f"[03] Matriz de confusion region (filas=real, cols=pred) [Stroma, Tumor]:\n"
              f"{confusion_matrix(y[lab], (P[lab] >= .5))}")
        for obj in (0.90, 0.95):
            ui, us = tc.sugerir_umbrales(y[lab].astype(int), P[lab], objetivo_precision=obj)
            print(f"[03] Banda sugerida para ~{int(obj * 100)}% precision: inf={ui} sup={us} "
                  f"-> Incierto {100 * tc.fraccion_incierto(P[lab], ui, us):.1f}%")
            if args.umbrales_auto and abs(obj - args.precision_objetivo) < 1e-9:
                umbral_inf, umbral_sup = ui, us
    elif not args.sin_cv:
        print("\n[03] (un solo paciente: no hay validacion cruzada posible)")

    print("\n[03] Entrenando modelo final con todas las imagenes...")
    bundle = entrenar(df, verbose=True)
    dir_sal = os.path.dirname(os.path.abspath(args.salida))
    if bundle.get("perfiles"):
        Dp = bundle["perfiles"]["entrenamiento"]
        Dp.round(4).to_csv(os.path.join(dir_sal, "perfiles_entrenamiento.csv"), index=False)
        print(f"[03] Perfiles de entrenamiento -> {os.path.join(dir_sal, 'perfiles_entrenamiento.csv')} "
              f"(para corregir: copia imagen,perfil a perfiles_imagen.csv y usa --perfiles)")
        print(f"[03] Especialistas entrenados: {sorted(bundle.get('especialistas', {}))}")
    corr = bundle.get("corrector")
    if corr is not None:
        tp_ = corr.tabla_pesos()
        tp_.to_csv(os.path.join(dir_sal, "pesos_correccion_por_perfil.csv"), index=False)
        print("\n[03] CORRECCION POR PERFIL (despues de los bosques). Caracteristicas con mas peso para "
              "separar tumor de estroma en cada perfil (+ empuja a Tumor, - a Estroma):")
        for nombre, g in tp_.groupby("perfil", sort=False):
            top = g.head(6)
            print(f"   {nombre[:32]:32s} " + ", ".join(f"{r.caracteristica} {r.peso:+.2f}" for r in top.itertuples()))
        print(f"[03] Tabla completa -> {os.path.join(dir_sal, 'pesos_correccion_por_perfil.csv')}  "
              f"(sin correccion: --sin-correccion)")
    elif not args.sin_perfiles and not args.sin_correccion:
        print("[03] (correccion por perfil: no hubo suficientes celulas etiquetadas para entrenarla)")
    if not args.sin_cv and perf_oof_tabla is not None and bundle.get("perfiles"):
        Dp = bundle["perfiles"]["entrenamiento"]
        cols_ = ["imagen", "perfil"] + (["origen_perfil"] if "origen_perfil" in Dp else [])
        cmp_ = perf_oof_tabla.merge(Dp[cols_].rename(columns={"perfil": "perfil_tuyo", "origen_perfil": "origen_tuyo"}),
                                    on="imagen", how="left")
        cmp_["coincide"] = cmp_["perfil"] == cmp_["perfil_tuyo"]
        cmp_.to_csv(os.path.join(dir_sal, "cv_perfiles_por_imagen.csv"), index=False)
        tuyos = cmp_[cmp_["origen_tuyo"].astype(str) != "automatico"] if "origen_tuyo" in cmp_ else cmp_
        if len(tuyos):
            print(f"[03] Perfil AUTOMATICO fuera de pliegue (sin ver a la paciente ni su prefijo) vs TU perfil: "
                  f"{int(tuyos['coincide'].sum())}/{len(tuyos)} coinciden -> cv_perfiles_por_imagen.csv")
            for _, rr in tuyos[~tuyos["coincide"]].iterrows():
                print(f"[03]   no coincide: {rr['imagen']}  tu {str(rr['perfil_tuyo'])[:2]} | modelo "
                      f"{str(rr['perfil'])[:2]} (confianza {rr['confianza']})")
        else:
            print("[03] (no hay perfiles tuyos con que comparar el perfil automatico)")
    if perf_oof_tabla is not None and bundle.get("perfiles") and "c_t_area_p90_rel" in perf_oof_tabla:
        try:                                     # MV12.2 v2.3: vista FUERA DE PLIEGUE de tus imagenes como referencia
            Dp = bundle["perfiles"]["entrenamiento"]
            tuyo = Dp[Dp["origen_perfil"].astype(str) != "automatico"] if "origen_perfil" in Dp else Dp
            pm = dict(zip(tuyo["imagen"].astype(str), tuyo["perfil"]))
            O = perf_oof_tabla.drop_duplicates("imagen").copy()
            O["_tuyo"] = O["imagen"].astype(str).map(pm)
            O = O[O["_tuyo"].notna()]
            O = O[["imagen"] + [c for c in tc.PERFIL_V23_COLS if c in O]].assign(
                perfil=O["_tuyo"].values, paciente=O["imagen"].map(tc.extraer_paciente).values,
                origen="entrenamiento (fuera de pliegue)")
            RV = bundle["perfiles"].get("referencias_v23")
            bundle["perfiles"]["referencias_v23"] = (pd.concat([RV, O], ignore_index=True) if RV is not None
                                                     and len(RV) else O.reset_index(drop=True))
            print(f"[03] Perfilador v2.3: {len(O)} imagen(es) de entrenamiento agregadas tambien como referencia "
                  f"FUERA DE PLIEGUE (como se ven las imagenes nuevas)")
        except Exception as e:
            print(f"[03] (referencias fuera de pliegue no agregadas: {e})")
    imp = None
    try:
        imp = pd.Series(bundle["modelo1"].feature_importances_, index=bundle["features1"]).sort_values(ascending=False)
        print("\n[03] Top 15 features REGION (etapa 1):")
        for nm, v in imp.head(15).items():
            print(f"        {nm:<30s} {v:.4f}")
        if bundle.get("tipo"):
            it = pd.Series(bundle["tipo"]["modelo"].feature_importances_,
                           index=bundle["tipo"]["features"]).sort_values(ascending=False)
            print("[03] Top 8 features TIPO celular: " + ", ".join(f"{k}={v:.2f}" for k, v in it.head(8).items()))
    except Exception:
        pass
    bundle.update({"umbral_inf": umbral_inf, "umbral_sup": umbral_sup, "importancias": imp,
                   "tipo_modelo": "consenso_rf_et", "arboles": args.arboles})
    bundle["modelo"] = bundle["modelo1"]; bundle["features"] = bundle["features1"]
    # MV12.2: con que marcador(es) se entreno y como se veian sus features (para 14_verificar_transferencia)
    bundle["marcador_entrenamiento"] = {**marc_tablas[0], "tablas": marc_tablas}
    bundle["modo_perfil"] = tc.modo_perfil_activo()
    bundle["transferible"] = tc.SIN_TINCION
    try:
        bundle["ref_stats"] = tc.estadisticas_referencia(df, bundle["features1"])
    except Exception as e:
        print(f"[03] (no se guardaron estadisticas de referencia: {e})")
    try:      # MV12.3: escala de hematoxilina de los nucleos ancla (linfocitos) por imagen, para el 04m
        bundle["anclas_entrenamiento"] = tc.anclas_hematoxilina(df)
    except Exception as e:
        print(f"[03] (no se guardaron las anclas de hematoxilina: {e})")
    bundle["entorno"] = entorno_mv13.versiones_actuales()      # versiones con que se entreno (todas las PCs)
    joblib.dump(bundle, args.salida, compress=3)   # MV12: los especialistas multiplican el tamano
    print(f"\n[03] Modelo guardado en {args.salida}")
    e_ = entorno_mv13.registrar(junto_a=args.salida)
    print("[03] Versiones del modelo (las demas PCs usaran las mismas): "
          + ", ".join(f"{k} {v}" for k, v in e_["paquetes"].items() if v) + f" | Python {e_['python']}")


if __name__ == "__main__":
    main()
