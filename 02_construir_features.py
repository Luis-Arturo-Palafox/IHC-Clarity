# -*- coding: utf-8 -*-
"""
02_construir_features.py   (MV12.2 - contexto espacial + infiltrantes + resumen ligero para perfiles)
=====================================================
Lee los CSV exportados por 01_qupath_extraer_celulas.groovy (uno por imagen),
homologa los nombres de medidas (Watershed o StarDist), construye las
features v10 POR IMAGEN y guarda la tabla maestra.

Familias de features (ver ts_common.py):
  c_*  celula relativa a la poblacion de referencia (A_ref, d_ref, H_ref)
  v_*  vecindario multiescala gaussiano (1.5/3/6/12 d_ref) + orden nematico
  r_*  contraste celula - vecindario
  k_*  distancias a k vecinos
  a_*  arquitectura de nido (grafo de nucleos grandes, cobertura angular)
  px_* contexto de pixel (si 01 exporto <imagen>__contexto_ds<D>.png)
DAB nunca es feature (solo se conserva 'dab_media' para el ajuste post-modelo).

MV12.2: al final escribe tambien resumen_para_perfil.zip (lo que antes hacia el 02a, sin DAB,
unos MB). El 04 lo vuelve a escribir agregando la clase de cada celula y los descriptores del perfil.

Uso:
    python 02_construir_features.py --entrada ./export_celulas
    (la imagen de contexto se busca en ./export_celulas/contexto)
"""

import argparse
import csv
import glob
import io
import json
import os
import re
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entorno_mv13  # noqa: E402  mismas versiones de paquetes que el modelo en todas las PCs
entorno_mv13.preparar()

import pandas as pd

import ts_common as tc

# =====================================================================================
# NUCLEOS DEL PROCESADOR (lo decides tu). Mas nucleos = mas rapido y EL MISMO resultado.
NUCLEOS = 18                  # <-- escribe aqui cuantos nucleos usar (si tu PC tiene menos, usa los que tenga)
# =====================================================================================


def _reparar_comas(ruta: str, sep: str):
    """MV13_5P: si el nombre de la imagen trae comas ("A2, CD161.jpg") el 01 lo escribe sin comillas y las
    filas quedan con MAS campos que la cabecera: pandas toma la 1a columna como indice y todo se corre
    (el id de todas las celulas queda igual a "A2"). Aqui se vuelve a unir el nombre. None si no hace falta."""
    with open(ruta, encoding="utf-8", newline="") as fh:
        r = csv.reader(fh, delimiter=sep)
        cab = next(r, None)
        prim = next(r, None)
        if not cab or prim is None or len(prim) <= len(cab) or "imagen" not in cab:
            return None
        i = cab.index("imagen")
        out = io.StringIO()
        w = csv.writer(out, delimiter=sep)
        w.writerow(cab)
        for x in [prim] + list(r):
            k = len(x) - len(cab)
            if k > 0:
                x = x[:i] + [sep.join(x[i:i + k + 1])] + x[i + k + 1:]
            w.writerow(x)
    out.seek(0)
    return pd.read_csv(out, sep=sep, low_memory=False)


def _nombres_proyecto(carpeta_export: str):
    """Nombres de las imagenes del proyecto de QuPath donde esta export_celulas (como los escribe el 01).
    None si no hay project.qpproj junto a la carpeta."""
    ruta = os.path.join(os.path.dirname(os.path.abspath(carpeta_export)), "project.qpproj")
    try:
        with open(ruta, encoding="utf-8") as fh:
            J = json.load(fh)
    except Exception:
        return None
    nombres = {re.sub(r'[\\/:*?"<>|]', "_", str(im.get("imageName", ""))) for im in J.get("images", [])}
    return nombres or None


def _leer_archivo(ruta: str) -> pd.DataFrame:
    sep = "\t" if ruta.lower().endswith((".tsv", ".txt")) else ","
    df = _reparar_comas(ruta, sep)
    if df is not None:
        print(f"[02] AVISO: {os.path.basename(ruta)}: el nombre de la imagen trae comas y las columnas venian "
              f"corridas; se reparo al leer. Mejor renombra la imagen (reetiquetar_imagenes.py).")
    else:
        df = pd.read_csv(ruta, sep=sep, encoding="utf-8", low_memory=False)
    if "imagen" not in df.columns:
        df["imagen"] = os.path.splitext(os.path.basename(ruta))[0]
    df["imagen"] = df["imagen"].astype(str)
    # etiquetas vacias -> NaN (no "")
    if "label" in df.columns:
        df["label"] = df["label"].astype(str).str.strip()
        df["label"] = df["label"].where(df["label"].isin(tc.ETIQUETAS_VALIDAS))
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--entrada", default=None, help="Carpeta con los CSV de 01")
    ap.add_argument("--salida", default=None, help="Tabla maestra (.parquet o .csv)")
    ap.add_argument("--contexto", default=None,
                    help="Carpeta de imagenes de contexto (default: <entrada>/contexto)")
    ap.add_argument("--sin-pixel", action="store_true",
                    help="No usar contexto de pixel aunque existan las imagenes")
    ap.add_argument("--con-contexto-imagen", action="store_true",
                    help="Anade las ctx_* de composicion (NO recomendado, ver ts_common)")
    ap.add_argument("--dir", default=None, help="Directorio extra donde buscar")
    ap.add_argument("--n-jobs", type=str, default=NUCLEOS,
                    help="imagenes en paralelo (default: la linea NUCLEOS al inicio del script; mismo resultado)")
    ap.add_argument("--incluir-fuera-del-proyecto", action="store_true",
                    help="MV13_5P: incluir tambien exports de imagenes que ya no estan en el project.qpproj")
    ap.add_argument("--sin-resumen", action="store_true",
                    help="MV12.2: no escribir resumen_para_perfil.zip (version ligera para perfiles)")
    args = ap.parse_args()

    if args.entrada is None:
        args.entrada = tc.elegir_export() or tc.buscar_carpeta_export(extra_dirs=args.dir)
        if args.entrada is None:
            sys.exit("[02] No encontre la carpeta de export de QuPath. Pasa --entrada.")
        print(f"[02] Carpeta de export encontrada: {args.entrada}")
    if args.salida is None:
        args.salida = os.path.join(os.path.dirname(os.path.abspath(args.entrada)),
                                   "tabla_features.parquet")
        print(f"[02] Tabla de salida (derivada): {args.salida}")
    os.makedirs(os.path.dirname(os.path.abspath(args.salida)), exist_ok=True)
    if args.contexto is None:
        args.contexto = os.path.join(args.entrada, "contexto")
    if args.sin_pixel or not os.path.isdir(args.contexto):
        if not args.sin_pixel:
            print(f"[02] AVISO: no existe {args.contexto}: se entrena SIN contexto de pixel "
                  f"(exporta con 01 v10 para activarlo).")
        args.contexto = None

    archivos = sorted({a for p in ("*.csv", "*.tsv", "*.txt")
                       for a in glob.glob(os.path.join(args.entrada, p))})
    archivos = [a for a in archivos if tc._es_csv_export(a)]
    if not archivos:
        sys.exit(f"[02] No hay CSV de export en {args.entrada}")
    # MV13_5P: exports de imagenes que YA NO estan en el proyecto (renombradas o quitadas) -> se saltan
    if not args.incluir_fuera_del_proyecto:
        en_proy = _nombres_proyecto(args.entrada)
        if en_proy:
            fuera = [a for a in archivos if os.path.splitext(os.path.basename(a))[0] not in en_proy]
            if fuera and len(fuera) < len(archivos):
                print(f"[02] AVISO: {len(fuera)} exports son de imagenes que ya NO estan en el proyecto "
                      f"(renombradas o quitadas); se SALTAN (no se borran):")
                for a in fuera[:20]:
                    print(f"        - {os.path.basename(a)}")
                if len(fuera) > 20:
                    print(f"        ... y {len(fuera) - 20} mas")
                print("     Para incluirlas de todos modos: --incluir-fuera-del-proyecto")
                archivos = [a for a in archivos if a not in fuera]
            elif fuera:
                print("[02] AVISO: ningun export coincide con las imagenes del proyecto; se usan todos.")

    print(f"[02] Leyendo {len(archivos)} archivos...")
    df = pd.concat([_leer_archivo(a) for a in archivos], axis=0, ignore_index=True)
    df = tc.homologar_columnas(df)
    df["paciente"] = df["imagen"].map(tc.extraer_paciente)
    print(f"[02] Celulas: {len(df):,} | imagenes: {df['imagen'].nunique()} | "
          f"pacientes: {df['paciente'].nunique()}")

    # DAB solo para el ajuste post-modelo (normalizado por imagen)
    df, col_dab = tc.detectar_columna_dab(df)
    if col_dab:
        df = tc.normalizar_por_imagen(df, [col_dab])

    audit = tc.auditar_escalas(df)
    ruta_audit = os.path.join(os.path.dirname(os.path.abspath(args.salida)), "escalas_por_imagen.csv")
    audit.to_csv(ruta_audit, index=False)
    print(f"[02] Escalas de referencia por imagen -> {ruta_audit}")

    print("[02] Calculando features v10 por imagen...")
    args.n_jobs = tc.nucleos_validos(args.n_jobs)
    print(f"[02] Nucleos del procesador: {args.n_jobs}", flush=True)
    df = tc.construir_features(df, dir_contexto=args.contexto, reportar=True, n_jobs=args.n_jobs)
    if args.con_contexto_imagen:
        df = tc.features_contexto_imagen(df)

    if args.salida.lower().endswith(".parquet"):
        try:
            df.to_parquet(args.salida, index=False)
        except Exception:
            args.salida = args.salida.rsplit(".", 1)[0] + ".csv"
            df.to_csv(args.salida, index=False)
            print(f"[02] (sin soporte parquet) guardado como {args.salida}")
    else:
        df.to_csv(args.salida, index=False)

    f1 = tc.columnas_feature(df, etapa=1)
    fam = pd.Series([c.split("_")[0] for c in f1]).value_counts().to_dict()
    print(f"[02] Tabla maestra: {args.salida}")
    print(f"[02] Features etapa 1: {len(f1)}  por familia: {fam}")
    print(f"[02] Celulas etiquetadas: {df['label'].notna().sum():,} "
          f"(Tumor {int((df['label'] == tc.CLASE_TUMOR).sum()):,} / "
          f"Stroma {int((df['label'] == tc.CLASE_ESTROMA).sum()):,} / "
          f"Infiltrante {int((df['label'] == tc.CLASE_INFILTRANTE).sum()):,}) en "
          f"{df.loc[df['label'].notna(), 'paciente'].nunique()} paciente(s)")
    if df.loc[df['label'].notna(), 'paciente'].nunique() < 3:
        print("[02] AVISO: anota al menos 3 pacientes distintos para poder validar y usar la etapa 2.")
    if not args.sin_resumen:          # MV12.2: lo que antes hacia el 02a (el 04 lo completa con la clase)
        try:
            base = os.path.dirname(os.path.abspath(args.salida))
            perf = next((c for c in (os.path.join(base, "perfiles_imagen.csv"),
                                     os.path.join(os.path.dirname(base), "perfiles_imagen.csv")) if os.path.exists(c)), None)
            tc.exportar_resumen_perfil(df, base, perfiles_csv=perf, prefijo="[02]")
        except Exception as e:
            print(f"[02] (no se escribio el resumen para perfiles: {e})")


if __name__ == "__main__":
    main()
