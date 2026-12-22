# -*- coding: utf-8 -*-
"""
04_inferir_lote.py   (MV12.1)
============================
MV12.1: el prefijo P1_..P4_ del nombre (00a) fija el perfil; --perfiles CSV
      manda sobre el prefijo (empareja con o sin extension / prefijo).
MV12.1: CORRECCION POR PERFIL despues de los bosques (columnas
      correccion_perfil = T->S, S->T, T->I, S->I, I->T, I->S y prob_juez_perfil;
      conteos corr_* en el resumen). --sin-correccion para no aplicarla.
MV12: PERFIL MORFOLOGICO por imagen (P1 nidos cohesivos, P2 nidos pequenos /
      cordones, P3 solido mixto, P4 celulas pequenas dispersas): se reconoce por
      sus celulas tumorales comparandola con las imagenes de entrenamiento
      ("imagen_afin") + reglas, y se aplica el ESPECIALISTA de ese perfil y su
      configuracion de infiltrantes. perfiles_por_imagen.csv lo explica imagen
      por imagen. Corregir a mano: --perfiles perfiles_forzados.csv (imagen,perfil).
MV12: INFILTRANTES POR NIDO: celulas pequenas, de morfologia estromal,
      fusiformes o DAB+ DENTRO del nido o en su PERIFERIA inmediata ->
      Infiltrante (columna ubicacion_infiltrante = interior / periferia).
      nidos_por_imagen.csv: nidos y conteos por imagen.
MV11: con marcador inmune cada Infiltrante (linaje estromal/inmune dentro de
      un nido, detectado por morfologia, por ser linfocito o por DAB) queda
      como "inmune infiltrante positiva" o "inmune infiltrante NEGATIVA" segun
      la DAB de la celula (--umbral-dab-infiltrante, default 0.10 = umbral CD16
      de 06). Columna infiltrante_dab en predicciones y conteos en el resumen.
MV11.1: LINFOCITOS DENTRO DEL NIDO: celulas pequenas, redondas y de nucleo
      oscuro rodeadas por celulas tumorales (que antes quedaban como Tumor)
      pasan a Infiltrante (motivo "linfocito en nido"); si son DAB- quedan como
      "inmune infiltrante negativa". Columna linfocito_en_nido y conteos
      n_linfocitos_en_nido, n_infiltrante_inmune_negativa,
      infiltrantes_neg_por_100_tumorales en el resumen.
MV11: --ajuste-local  adapta el modelo a CADA imagen con parches automaticos
      de alta confianza (los mismos criterios que 10) + tus anotaciones de
      esa imagen. Se aplica solo si hay >= 3 zonas seguras por clase.
      Resultado por imagen en ajuste_local_por_imagen.csv.

Aplica el modelo v10.2 a TODAS las imagenes de la tabla de 02 y escribe:
  - predicciones/<imagen>__pred.csv  (para 05_qupath_reimportar.groovy)
  - resumen_cohorte.csv               (por imagen: % Tumor/Estroma/Infiltrante/Incierto,
                                       patron arquitectural y metricas de infiltrantes)
  - recalibracion_por_imagen.csv      (auditoria del corte por imagen)

Clases: Tumor (rojo), Stroma (verde), Infiltrante (cafe: celula estromal/inmune
en el interior de un nido tumoral cohesivo), Incierto (gris).

Metricas de infiltrantes (solo si el perfil es de nidos cohesivos; si no, "no aplica"):
  pct_infiltrante_linaje_estromal = Infiltrante / (Estroma + Infiltrante) x 100
  infiltrantes_por_100_tumorales  = Infiltrante / Tumor x 100

Uso:
    python 04_inferir_lote.py --tabla ./tabla_features.parquet --modelo ./modelo_ts_v10.joblib
"""

import argparse
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entorno_mv13  # noqa: E402  mismas versiones de paquetes que el modelo en todas las PCs
entorno_mv13.preparar()

import numpy as np
import pandas as pd
import joblib

import ts_common as tc

# =====================================================================================
# INTERRUPTOR (lo decides tu): perfil POR IMAGEN, POR PACIENTE o MIXTO
#   "mixto"    (recomendado) cada paciente toma el perfil del CONSENSO de sus imagenes (pesado por sus
#              celulas tumorales; empate -> su perfil en CD16). Una imagen distinta solo conserva su perfil
#              si su evidencia es muy fuerte, y queda marcada para revisar. Tus perfiles siempre mandan.
#   "imagen"   cada imagen tiene su propio perfil (una paciente puede tener campos P1 y P4)
#   "paciente" todas las imagenes de una paciente reciben UN solo perfil (sin excepciones)
#   "auto"     el mismo con que se entreno el modelo
MODO_PERFIL = "mixto"       # <-- escribe aqui: "mixto", "imagen", "paciente" o "auto"
#   (tambien puedes usar --modo-perfil en la terminal; la terminal manda sobre esta linea)
# =====================================================================================

# =====================================================================================
# NUCLEOS DEL PROCESADOR (version ESTANDAR: se adapta a cualquier PC). Mismo resultado con cualquier numero.
NUCLEOS = "auto"              # <-- "auto" = todos los de la PC menos uno (version estandar);
#                                   o escribe un numero, p. ej. NUCLEOS = 4
# =====================================================================================
import warnings
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)


def _cargar(ruta):
    if ruta.lower().endswith(".parquet"):
        return pd.read_parquet(ruta)
    return pd.read_csv(ruta, low_memory=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tabla", default=None)
    ap.add_argument("--modelo", default=None)
    ap.add_argument("--salida-pred", default=None)
    ap.add_argument("--salida-resumen", default=None)
    ap.add_argument("--dir", default=None)
    ap.add_argument("--sin-recalibrar", action="store_true", help="no recalibra el corte por imagen")
    ap.add_argument("--recal-mezcla", choices=["auto", "si", "no"], default="auto",
                    help="MV12.2: recalibracion NO supervisada por imagen. auto = apagada si el modelo se "
                         "entreno con otro marcador (la supervisada con tus ROIs sigue activa)")
    ap.add_argument("--sin-infiltrantes", action="store_true")
    ap.add_argument("--con-dab", action="store_true",
                    help="(v9.6) ajuste DAB post-modelo por direccion; NO usar con CD16")
    ap.add_argument("--marcador", default=None,
                    help="MV12.2: auto (default: por el nombre de las imagenes), inmune, tumoral, ninguno o el nombre (CD16, HER2...)")
    ap.add_argument("--variante", choices=["auto", "siempre", "nunca"], default=None,
                    help="variante 'celula pequena' (sin tamano nuclear). Default: auto (decide por imagen)")
    ap.add_argument("--ignorar-anotaciones", action="store_true",
                    help="no fuerza la clase de las celulas dentro de tus ROIs")
    ap.add_argument("--solo-etapa1", action="store_true")
    ap.add_argument("--umbral-dab-infiltrante", type=float, default=None,
                    help="DAB media de la celula para 'inmune infiltrante positiva' (default 0.10 = umbral CD16 de 06)")
    ap.add_argument("--dab-compartimento", choices=["celula", "nucleo"], default=None,
                    help="donde medir la DAB del infiltrante: celula (CD16, CD8...) o nucleo (FOXP3)")
    ap.add_argument("--ajuste-local", action="store_true",
                    help="MV11: adapta el modelo a cada imagen con sus zonas de alta confianza")
    ap.add_argument("--sin-perfiles", action="store_true", help="MV12: no usar perfiles/especialistas")
    ap.add_argument("--perfiles", default=None,
                    help="MV12: CSV imagen,perfil para FORZAR el perfil de algunas imagenes")
    ap.add_argument("--sin-conocidas", action="store_true",
                    help="MV12.2: NO reconocer imagenes que ya perfilaste (entrenamiento/paquete): todas se perfilan solas")
    ap.add_argument("--sin-correccion", action="store_true",
                    help="MV12.1: no aplicar la correccion por perfil despues de los bosques")
    ap.add_argument("--n-jobs", type=str, default=NUCLEOS,
                    help="nucleos del procesador (default: la linea NUCLEOS al inicio del script; mismo resultado)")
    ap.add_argument("--verificacion-morfologica", action="store_true",
                    help="MV13_5P: ultimo paso; Tumor fusiforme / pequena y oscura / muy oscura frente al tumor de "
                         "su imagen -> Stroma (o Infiltrante en nido). El 04m la usa siempre.")
    ap.add_argument("--sin-filtro-tamano", action="store_true",
                    help="MV12.1: no aplicar el filtro de tamano (celulas pequenas -> Infiltrante/Stroma)")
    ap.add_argument("--sin-detector-linfocitos", action="store_true",
                    help="MV12.2: no usar el detector de linfocitos entrenado con tus anotaciones (filtro v3.5)")
    ap.add_argument("--sin-estroma-limitrofe", action="store_true",
                    help="MV12.1: no pasar a Stroma las celulas del borde del nido parecidas al estroma")
    ap.add_argument("--entrenamiento", default=None,
                    help="MV12.2: carpeta de la cohorte de ENTRENAMIENTO (o el .joblib). Default: se busca sola "
                         "(carpeta con 'entrenamiento' en el nombre junto a esta cohorte)")
    ap.add_argument("--modo-perfil", choices=["auto", "imagen", "paciente", "mixto"], default=MODO_PERFIL,
                    help="MV12.2: perfil POR IMAGEN o POR PACIENTE. auto = el mismo con el que se entreno el modelo")
    ap.add_argument("--perfil-por-paciente", action="store_true", help="(igual que --modo-perfil paciente)")
    ap.add_argument("--sin-resumen", action="store_true", help="MV12.2: no escribir resumen_para_perfil.zip")
    ap.add_argument("--perfil-misma-paciente", choices=["auto", "si", "no"], default="auto",
                    help="MV12.2: usar el perfil que la MISMA paciente tiene en el marcador del modelo como "
                         "opinion previa. auto = si el modelo es de otro marcador")
    ap.add_argument("--perfiles-otro-marcador", nargs="*", default=[],
                    help="MV12.2: CSV de perfiles de esas pacientes en el otro marcador (perfiles_imagen.csv o "
                         "perfiles_por_imagen.csv de su validacion/problema) ademas de los del modelo")
    ap.add_argument("--peso-misma-paciente", type=float, default=None,
                    help="MV12.2: peso de esa opinion previa (default 0.35)")
    ap.add_argument("--perfil-prefijo", choices=["auto", "si", "no"], default="auto",
                    help="MV12.2: usar el prefijo P#_ del nombre como perfil. auto = si en la cohorte de "
                         "entrenamiento; NO en validacion/problema (ahi el perfil lo decide el modelo; "
                         "el prefijo del 00a solo se compara)")
    args = ap.parse_args()
    if args.sin_estroma_limitrofe:
        tc.ESTROMA_LIMITROFE_HABILITADO = False
    if args.sin_filtro_tamano:
        tc.FILTRO_TAMANO_HABILITADO = False
    tc.VERIF_MORF_HABILITADA = bool(args.verificacion_morfologica)
    if args.sin_detector_linfocitos:
        tc.LINFOCITOS_HABILITADO = False

    if args.tabla is None:
        args.tabla = tc.elegir_tabla("cohorte", extra_dirs=[args.dir] if args.dir else None, prefijo="[04]")
        if args.tabla is None:
            sys.exit("[04] No encontre la tabla de features.")
    if args.modelo is None and args.entrenamiento:
        if args.entrenamiento.lower().endswith(".joblib"):
            args.modelo = args.entrenamiento
        else:
            mods = [os.path.join(rt, f) for rt, _, fs in os.walk(args.entrenamiento) for f in fs
                    if f.startswith("modelo") and f.endswith(".joblib")]
            args.modelo = max(mods, key=os.path.getmtime) if mods else None
            if args.modelo is None:
                sys.exit(f"[04] No hay modelo .joblib en {args.entrenamiento}: corre ahi el 03.")
        print(f"[04] Modelo de la cohorte de entrenamiento indicada: {args.modelo}")
    if args.modelo is None:            # MV12.2: junto a la tabla o en la cohorte de ENTRENAMIENTO del proyecto
        args.modelo, por_que = tc.buscar_modelo_entrenamiento(args.tabla)
        if args.modelo:
            print(f"[04] Modelo encontrado ({por_que}): {args.modelo}")
        else:
            args.modelo = tc.buscar_archivo(["modelo_ts_v10*.joblib", "modelo_ts*.joblib"], extra_dirs=args.dir)
        if args.modelo is None:
            sys.exit("[04] No encontre el modelo .joblib: corre el 03 en la cohorte de entrenamiento o usa "
                     "--entrenamiento \"carpeta\" / --modelo \"archivo\".")
    base = os.path.dirname(os.path.abspath(args.tabla))
    # MV12.2: en validacion/problema el perfil lo decide el modelo (el prefijo del 00a era solo una propuesta)
    misma_cohorte = os.path.dirname(os.path.abspath(args.modelo)) == base or any(
        os.path.abspath(base).startswith(os.path.abspath(c)) for c in tc.carpetas_cohorte(base, subir=2, bajar=0))
    tc.PERFIL_USAR_PREFIJO = (args.perfil_prefijo == "si") or (args.perfil_prefijo == "auto" and misma_cohorte)
    if not tc.PERFIL_USAR_PREFIJO:
        print("[04] Perfil: AUTOMATICO (cohorte distinta a la de entrenamiento); el prefijo P#_ del "
              "nombre solo se compara. Tu decision manual: --perfiles CSV. Usar el prefijo: --perfil-prefijo si")
    args.salida_pred = args.salida_pred or os.path.join(base, "predicciones")
    args.salida_resumen = args.salida_resumen or os.path.join(base, "resumen_cohorte.csv")
    print(f"[04] Tabla: {args.tabla}\n[04] Modelo: {args.modelo}")

    bundle = tc.cargar_modelo(args.modelo)
    if args.perfil_por_paciente:
        args.modo_perfil = "paciente"
    tc.MODO_PERFIL = bundle.get("modo_perfil", tc.MODO_PERFIL) if args.modo_perfil == "auto" else args.modo_perfil
    print(f"[04] Modo de perfil: POR {tc.modo_perfil_activo().upper()}"
          f"{' (el del entrenamiento)' if args.modo_perfil == 'auto' and 'modo_perfil' in bundle else ''}"
          f" | cambiar: MODO_PERFIL (arriba) o --modo-perfil imagen|paciente|mixto")
    args.n_jobs = tc.nucleos_validos(args.n_jobs)
    tc.NUCLEOS = args.n_jobs
    n_b = tc.ajustar_nucleos(bundle, args.n_jobs)
    print(f"[04] Nucleos del procesador: {args.n_jobs} ({n_b} bosques/modelos ajustados)", flush=True)
    if not str(bundle.get("version", "")).startswith(("MV10.2", "MV10.3", "MV10.4", "MV10.5", "MV11", "MV12", "MV13")):
        sys.exit("[04] Este modelo no es v10.2+: reentrena con 03.")
    if args.solo_etapa1:
        bundle = dict(bundle, modelo2=None)
    if bundle.get("tipo") is None and not args.sin_infiltrantes:
        print("[04] AVISO: el modelo no tiene modelo de tipo celular: no se detectan infiltrantes.")
    ui = bundle.get("umbral_inf", tc.UMBRAL_INF); us = bundle.get("umbral_sup", tc.UMBRAL_SUP)

    df = _cargar(args.tabla).reset_index(drop=True)
    faltan = [f for f in bundle["features1"] if f not in df.columns]
    if faltan:
        print(f"[04] AVISO: faltan {len(faltan)} features (se rellenan con 0): {faltan[:6]}... "
              f"Reconstruye la tabla con el MISMO 02 del entrenamiento.")

    forz = {}
    if not args.perfiles and not args.sin_perfiles:      # MV12.2 v2.3: tus correcciones del 04b se usan solas
        rev = os.path.join(os.path.dirname(os.path.abspath(args.tabla)), "revision_perfiles", "perfiles_revision.csv")
        if os.path.exists(rev):
            try:
                tr_ = pd.read_csv(rev, encoding="utf-8-sig")
                if "perfil_correcto" in tr_ and tr_["perfil_correcto"].map(lambda v: tc.normalizar_perfil(v) is not None).any():
                    args.perfiles = rev
                    print(f"[04] Uso tus correcciones del 04b: {rev}")
            except Exception as e:
                print(f"[04] (no pude leer {rev}: {e})")
    if args.perfiles:
        tp = pd.read_csv(args.perfiles, encoding="utf-8-sig")
        if "perfil_correcto" in tp.columns:          # MV12.2: CSV de revision del 04b (solo lo que corregiste)
            tp = tp[tp["perfil_correcto"].map(lambda v: tc.normalizar_perfil(v) is not None)].copy()
            tp["perfil"] = tp["perfil_correcto"]
        crudo = {str(a): b for a, b in zip(tp["imagen"], tp["perfil"]) if tc.normalizar_perfil(b)}
        if "imagen_original" in tp:
            for a, b in zip(tp["imagen_original"], tp["perfil"]):
                if pd.notna(a) and tc.normalizar_perfil(b):
                    crudo.setdefault(str(a), b)
        forz = tc.emparejar_nombres(crudo, df["imagen"].astype(str).unique())   # con/sin extension o prefijo P#_
        print(f"[04] Perfiles forzados por ti: {len(forz)} imagen(es) de la tabla")
    # MV12.2: en validacion/analisis/cohorte completa, las imagenes que TU perfilaste en la cohorte de
    # entrenamiento conservan TU perfil (guardado en el modelo); las demas se perfilan solas (v2)
    #        Tambien las de tu perfiles_imagen.csv de entrenamiento (como esta HOY) y las referencias del paquete.
    conocidas = {}
    if not misma_cohorte and not args.sin_perfiles and not args.sin_conocidas:
        K = tc.perfiles_conocidos(args.tabla, bundle)
        emp = tc.emparejar_nombres({k: v for k, v in K.items()}, df["imagen"].astype(str).unique())
        conocidas = {im: v for im, v in emp.items() if im not in forz}
        if conocidas:
            forz.update({im: v[0] for im, v in conocidas.items()})
            print(f"[04] {len(conocidas)} imagen(es) de esta cohorte YA tienen tu perfil (las reconoce por su nombre): "
                  f"lo conservan; las demas se perfilan automaticamente.")
            for im, (p_, o_) in sorted(conocidas.items()):
                print(f"[04]    {im:<45} {p_:<32} {o_}")
    n_pref = len(tc.perfiles_por_nombre(df["imagen"].astype(str).unique()))
    if n_pref and bundle.get("perfiles") and not args.sin_perfiles:
        print(f"[04] Perfil por prefijo del nombre (P1_..P4_, del 00a): {n_pref} imagen(es)")
    if not bundle.get("perfiles") and not args.sin_perfiles:
        print("[04] (modelo sin perfiles MV12: se usa la compuerta de anidamiento MV11 para infiltrantes)")
    marcador, nombre_marc, motivo_marc = tc.resolver_marcador(df["imagen"].astype(str).unique(), args.marcador)
    me = bundle.get("marcador_entrenamiento") or {}
    print(f"[04] Marcador: {nombre_marc or '?'} -> tipo {marcador} ({motivo_marc})")
    if me.get("nombre") and nombre_marc and nombre_marc not in {m.get("nombre") for m in (me.get("tablas") or [me])}:
        print(f"[04] Modelo entrenado con {me['nombre']} ({me.get('tipo')}), aplicado a {nombre_marc} ({marcador}): "
              f"tumor/estroma es morfologico (sin DAB); las reglas de DAB usan el tipo de {nombre_marc}. "
              f"Verifica con 14_verificar_transferencia.py")
    marcs_modelo = {m.get("nombre") for m in (me.get("tablas") or [me]) if m.get("nombre")}
    otro_marcador = bool(nombre_marc and marcs_modelo and nombre_marc not in marcs_modelo)
    tc.RECAL_MEZCLA_HABILITADA = (args.recal_mezcla == "si") or (args.recal_mezcla == "auto" and not otro_marcador)
    if otro_marcador and args.recal_mezcla == "auto":
        print(f"[04] Recalibracion no supervisada APAGADA (modelo de {', '.join(sorted(marcs_modelo))}, imagenes de "
              f"{nombre_marc}); la supervisada con tus ROIs sigue. Forzar: --recal-mezcla si")
    usar_prior = args.perfil_misma_paciente == "si" or (args.perfil_misma_paciente == "auto" and otro_marcador)
    if usar_prior:
        if args.peso_misma_paciente is not None:
            tc.PERFIL_PESO_PRIOR = args.peso_misma_paciente
        extra_csv = list(args.perfiles_otro_marcador)
        if not extra_csv and otro_marcador:    # perfiles ya calculados en el proyecto del otro marcador
            raiz_otro = os.path.dirname(os.path.dirname(os.path.abspath(args.modelo)))
            for rt, dirs, fs in os.walk(raiz_otro):
                if rt[len(raiz_otro):].count(os.sep) >= 3:
                    dirs[:] = []
                extra_csv += [os.path.join(rt, f) for f in fs if f in ("perfiles_imagen.csv", "perfiles_por_imagen.csv")]
            if extra_csv:
                print(f"[04] Perfiles del otro marcador encontrados: {len(extra_csv)} archivo(s) en {raiz_otro}")
        tc.PERFIL_PRIOR_PACIENTE = tc.prior_pacientes(bundle, extra_csv)
        pacs = set(df["imagen"].map(tc.extraer_paciente))
        n_c = len(pacs & set(tc.PERFIL_PRIOR_PACIENTE))
        print(f"[04] Perfil de la MISMA paciente en {', '.join(sorted(marcs_modelo)) or 'el otro marcador'}: "
              f"{n_c} de {len(pacs)} pacientes de esta cohorte (peso {tc.PERFIL_PESO_PRIOR:g}; columna "
              f"perfil_otro_marcador). Agrega mas con --perfiles-otro-marcador; apagar: --perfil-misma-paciente no")
    print(f"[04] Tipo de marcador: {marcador} | respetar anotaciones: {not args.ignorar_anotaciones} | "
          f"ajuste local: {args.ajuste_local}")
    D_ent = (bundle.get("perfiles") or {}).get("entrenamiento")
    pac_ent_modelo = set(D_ent["imagen"].astype(str).map(tc.extraer_paciente)) if D_ent is not None and len(D_ent) else set()
    if not misma_cohorte and pac_ent_modelo:
        comun = sorted(set(df["imagen"].astype(str).map(tc.extraer_paciente)) & pac_ent_modelo)
        if comun:
            print(f"[04] AVISO: {len(comun)} paciente(s) de esta cohorte se usaron para ENTRENAR el modelo "
                  f"({', '.join(comun[:10])}{'...' if len(comun) > 10 else ''}). En validacion eso infla el acierto: "
                  f"arma las cohortes con el 00e.")
        else:
            print(f"[04] Ninguna paciente de esta cohorte esta en el entrenamiento del modelo "
                  f"({len(pac_ent_modelo)} pacientes de entrenamiento).")
    tc.FILTRO_TAMANO_DIAG.clear()
    tc.VERIF_MORF_DIAG.clear()
    print(f"[04] ts_common: {os.path.abspath(tc.__file__)} | filtro de tamano "
          f"{getattr(tc, 'FILTRO_TAMANO_VERSION', 'v1/v2 (VIEJO)')} "
          f"{'ACTIVO' if tc.FILTRO_TAMANO_HABILITADO else 'APAGADO'} | perfiles: {args.perfiles or 'automaticos (sin --perfiles)'}")
    _linf = bundle.get("linfocitos")
    if not getattr(tc, "LINFOCITOS_HABILITADO", False):
        print("[04] Detector de linfocitos: APAGADO (--sin-detector-linfocitos)")
    elif _linf is None:
        print("[04] Detector de linfocitos: el modelo NO lo trae (entrenalo con el 03 de MV12.2 con filtro v3.5 "
              "y tus anotaciones Infiltrante/Stroma); se usa el filtro sin el")
    else:
        print(f"[04] Detector de linfocitos {_linf.get('version', '')}: entrenado con {_linf.get('n_infiltrante', 0):,} "
              f"Infiltrante + {_linf.get('n_stroma', 0):,} Stroma pequenas vs {_linf.get('n_tumor', 0):,} Tumor")
    r = tc.predecir_completo(bundle, df, recalibrar=not args.sin_recalibrar,
                             infiltrantes=not args.sin_infiltrantes, umbral_inf=ui, umbral_sup=us,
                             respetar_anotaciones=not args.ignorar_anotaciones, marcador=marcador,
                             variante=args.variante, ajuste_local=args.ajuste_local,
                             perfiles=not args.sin_perfiles, perfil_forzado=forz,
                             correccion=not args.sin_correccion)
    prob = r["prob_region"]
    if args.con_dab:
        df, col_dab = tc.detectar_columna_dab(df)
        prob, diag_dab, _ = tc.calcular_prob_final(
            df, prob, dab_kwargs={"columna_dab": col_dab or "dab_media", "habilitado": True},
            vecindad_kwargs={"habilitado": False})
        clase = tc.aplicar_umbral_incierto(prob, ui, us).astype(object)
        clase[r["infiltrante"]] = tc.CLASE_INFILTRANTE
        r["clase"] = clase

    df["prob_tumor_etapa1"] = r["p1"]
    df["prob_tumor_modelo"] = r["prob_modelo"]
    df["prob_tumor"] = prob
    df["prob_tipo_estromal"] = r["prob_tipo_estromal"]
    df["clase_predicha"] = r["clase"]
    df["pred_modelo"] = df["clase_predicha"].map({tc.CLASE_TUMOR: 1.0, tc.CLASE_ESTROMA: 0.0,
                                                  tc.CLASE_INCIERTO: 0.5, tc.CLASE_INFILTRANTE: 0.5})
    df["pred_infiltrante"] = (df["clase_predicha"] == tc.CLASE_INFILTRANTE).astype(float)
    df["motivo_infiltrante"] = r["motivo_infiltrante"]
    df["dab_positiva"] = r["dab_positiva"].astype(float)
    df["agregado_linfoide"] = r["linfoide"].astype(float)
    df["clase_por_anotacion"] = (r["origen_clase"] == "anotacion").astype(float)
    df["linfocito_reclasificado"] = r["linfocito_reclasificado"].astype(float)
    df["estroma_en_nido"] = r.get("estroma_en_nido", np.zeros(len(df), bool)).astype(float)
    df["linfocito_en_nido"] = r.get("linfocito_en_nido", np.zeros(len(df), bool)).astype(float)
    df["zona_revisar"] = r.get("zona_revisar", np.zeros(len(df), int))
    est = tc.estado_dab_infiltrantes(df, df["clase_predicha"].to_numpy() == tc.CLASE_INFILTRANTE, marcador,
                                     args.umbral_dab_infiltrante, args.dab_compartimento)
    df["infiltrante_dab"] = np.where(est == "positiva", "inmune infiltrante positiva",
                                     np.where(est == "negativa", "inmune infiltrante negativa", ""))
    df["infiltrante_dab_positiva"] = np.where(est == "positiva", 1.0, np.where(est == "negativa", 0.0, np.nan))
    mv = dict(zip(r["diag_variante"]["imagen"], r["diag_variante"]["modelo_aplicado"]))
    df["variante_celula_pequena"] = (df["imagen"].map(mv) == "variante celula pequena").astype(float)
    df["indice_anidamiento_img"] = r["indice"]
    df["infiltrantes_evaluable_img"] = r["infiltrantes_evaluable"].astype(float)
    df["perfil_img"] = r["perfil"]
    df["perfil_codigo_img"] = pd.Series(r["perfil"]).map(tc.PERFIL_CODIGO).fillna(0).to_numpy(float)
    dp_ = r.get("diag_perfiles", pd.DataFrame())
    df["perfil_confianza_img"] = (df["imagen"].map(dict(zip(dp_["imagen"], dp_["confianza"]))).astype(float)
                                  if len(dp_) else np.nan)
    df["peso_especialista"] = r["peso_especialista"]
    df["ubicacion_infiltrante"] = r["ubicacion_infiltrante"]
    df["infiltrante_periferia"] = (r["ubicacion_infiltrante"] == "periferia").astype(float)
    df["infiltrante_nido_geo"] = r["infiltrante_nido_geo"].astype(float)
    df["recal_umbral_logit"] = r["umbral_recal"]
    df["correccion_perfil"] = r.get("correccion", np.array([""] * len(df), dtype=object))
    df["prob_juez_perfil"] = r.get("p_juez", np.full(len(df), np.nan))
    df["estroma_limitrofe"] = np.asarray(r.get("estroma_limitrofe", np.zeros(len(df), bool))).astype(float)
    df["sim_estroma"] = r.get("sim_estroma", np.full(len(df), np.nan))
    df["pequena_no_tumoral"] = np.asarray(r.get("pequena_no_tumoral", np.zeros(len(df), bool))).astype(float)
    df["verificacion_morfologica"] = r.get("verificacion_morfologica", np.array([""] * len(df), dtype=object))
    df["verif_morf_codigo"] = np.asarray(r.get("verif_morf_codigo", np.zeros(len(df))), float)

    os.makedirs(args.salida_pred, exist_ok=True)
    cols = ["id", "imagen", "centroid_x", "centroid_y", "clase_predicha", "prob_tumor",
            "prob_tumor_modelo", "prob_tumor_etapa1", "prob_tipo_estromal", "pred_modelo",
            "pred_infiltrante", "motivo_infiltrante", "dab_positiva", "agregado_linfoide",
            "clase_por_anotacion", "linfocito_reclasificado", "variante_celula_pequena",
            "estroma_en_nido", "linfocito_en_nido", "zona_revisar", "infiltrante_dab", "infiltrante_dab_positiva",
            "indice_anidamiento_img", "recal_umbral_logit", "infiltrantes_evaluable_img", "perfil_img",
            "perfil_codigo_img", "perfil_confianza_img", "peso_especialista", "ubicacion_infiltrante",
            "infiltrante_periferia", "infiltrante_nido_geo", "correccion_perfil", "prob_juez_perfil",
            "estroma_limitrofe", "sim_estroma", "pequena_no_tumoral",
            "verificacion_morfologica", "verif_morf_codigo"]
    cols = [c for c in cols if c in df.columns]
    filas = []
    for img, g in df.groupby("imagen", sort=False):
        g[cols].to_csv(os.path.join(args.salida_pred, f"{img}__pred.csv"), index=False)
        n = len(g); c = g["clase_predicha"].to_numpy()
        I = float(g["indice_anidamiento_img"].iloc[0])
        fila = {"imagen": img, "paciente": tc.extraer_paciente(img), "n_celulas": n}
        for nom, cl in (("tumor", tc.CLASE_TUMOR), ("stroma", tc.CLASE_ESTROMA),
                        ("infiltrante", tc.CLASE_INFILTRANTE), ("incierto", tc.CLASE_INCIERTO)):
            k = int((c == cl).sum()); fila[f"n_{nom}"] = k; fila[f"pct_{nom}"] = round(100 * k / n, 2)
        fila.update({"indice_anidamiento": round(I, 3), "patron": tc.patron_por_indice(I)})
        fila["perfil"] = g["perfil_img"].iloc[0] or "sin perfil"
        fila["perfil_confianza"] = g["perfil_confianza_img"].iloc[0]
        fila.update(tc.metricas_infiltrantes(c, tc.INFILTRANTE_INDICE_MIN if g["infiltrantes_evaluable_img"].iloc[0] > 0
                                             else 0.0))
        fila["n_infiltrante_interior"] = int((g["ubicacion_infiltrante"] == "interior").sum())
        fila["n_infiltrante_periferia"] = int((g["ubicacion_infiltrante"] == "periferia").sum())
        mot = g["motivo_infiltrante"].to_numpy()
        fila["n_infiltrante_por_morfologia"] = int(np.isin(mot, ["morfologia", "morfologia+dab"]).sum())
        fila["n_infiltrante_solo_dab"] = int(pd.Series(mot).astype(str).str.startswith("dab").sum())
        fila["n_dab_positivas"] = int(g["dab_positiva"].sum())
        fila["n_celulas_anotadas"] = int(g["clase_por_anotacion"].sum())
        fila["n_linfocitos_reclasificados"] = int(g["linfocito_reclasificado"].sum())
        fila["n_estroma_en_nido_a_infiltrante"] = int(g["estroma_en_nido"].sum())
        fila["n_infiltrante_inmune_positiva"] = int((g["infiltrante_dab"] == "inmune infiltrante positiva").sum())
        fila["n_infiltrante_inmune_negativa"] = int((g["infiltrante_dab"] == "inmune infiltrante negativa").sum())
        fila["n_linfocitos_en_nido"] = int(g["linfocito_en_nido"].sum())
        n_t = fila["n_tumor"]; n_i = fila["n_infiltrante"]
        aplica = fila.get("infiltrantes_aplica") == "si"
        fila["infiltrantes_neg_por_100_tumorales"] = (round(100 * fila["n_infiltrante_inmune_negativa"] / n_t, 2)
                                                      if aplica and n_t and marcador == "inmune" else None)
        fila["infiltrantes_pos_por_100_tumorales"] = (round(100 * fila["n_infiltrante_inmune_positiva"] / n_t, 2)
                                                      if aplica and n_t and marcador == "inmune" else None)
        fila["pct_infiltrantes_negativos"] = (round(100 * fila["n_infiltrante_inmune_negativa"] / n_i, 2)
                                              if aplica and n_i and marcador == "inmune" else None)
        fila["n_zonas_revisar"] = int(g["zona_revisar"].max())
        fila["pct_incierto_en_zonas_revisar"] = round(100 * float((g["zona_revisar"] > 0).sum()) /
                                                      max(1, int((c == tc.CLASE_INCIERTO).sum())), 1)
        fila["modelo_aplicado"] = mv.get(img, "principal")
        cp = g["correccion_perfil"].astype(str).to_numpy()
        fila["n_corregidas_perfil"] = int((cp != "").sum())
        fila["n_estroma_limitrofe"] = int(g["estroma_limitrofe"].sum())
        pq_ = g["pequena_no_tumoral"].to_numpy() > 0
        fila["n_pequenas_a_infiltrante"] = int((pq_ & (g["clase_predicha"].to_numpy() == tc.CLASE_INFILTRANTE)).sum())
        fila["n_pequenas_a_stroma"] = int((pq_ & (g["clase_predicha"].to_numpy() == tc.CLASE_ESTROMA)).sum())
        vm_ = g["verif_morf_codigo"].to_numpy() > 0 if "verif_morf_codigo" in g else np.zeros(len(g), bool)
        fila["n_verif_morf_a_stroma"] = int((vm_ & (g["clase_predicha"].to_numpy() == tc.CLASE_ESTROMA)).sum())
        fila["n_verif_morf_a_infiltrante"] = int((vm_ & (g["clase_predicha"].to_numpy() == tc.CLASE_INFILTRANTE)).sum())
        for cod in ("T->S", "S->T", "T->I", "S->I", "I->T", "I->S"):
            fila[f"corr_{cod.replace('->', 'a')}"] = int((cp == cod).sum())
        filas.append(fila)
    res = pd.DataFrame(filas)
    res.to_csv(args.salida_resumen, index=False)
    if len(r["diag_recal"]):
        r["diag_recal"].to_csv(os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)),
                                            "recalibracion_por_imagen.csv"), index=False)

    print(f"[04] Imagenes: {df['imagen'].nunique()} | celulas: {len(df):,} | banda Incierto [{ui}, {us}]")
    if len(r["diag_recal"]):
        print("[04] Recalibracion por imagen: " + ", ".join(
            f"{a[:25]}={m}" for a, m in zip(r["diag_recal"]["imagen"], r["diag_recal"]["modo"])))
    pd.set_option("display.width", 220)
    if len(r.get("diag_ajuste_local", [])):
        dl = r["diag_ajuste_local"]
        dl.to_csv(os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)),
                               "ajuste_local_por_imagen.csv"), index=False)
        print(f"[04] Ajuste local aplicado en {int(dl['ajuste_local'].sum())} de {len(dl)} imagenes "
              f"(las demas: < 3 zonas seguras por clase, se usa el modelo global)")
    dpf = r.get("diag_perfiles", pd.DataFrame())
    if len(dpf) and conocidas and "origen_perfil" in dpf.columns:      # de donde viene tu perfil
        m_ = dpf["imagen"].astype(str).isin(conocidas) & (dpf["origen_perfil"].astype(str) == "tu perfil (CSV o entrenamiento)")
        dpf.loc[m_, "origen_perfil"] = dpf.loc[m_, "imagen"].astype(str).map(lambda i: conocidas[i][1])
    if len(dpf):
        ruta_pf = os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)), "perfiles_por_imagen.csv")
        dpf.round(4).to_csv(ruta_pf, index=False)
        print("[04] Perfil por imagen (imagen_afin = imagen de entrenamiento mas parecida):")
        print(dpf[[c for c in ("imagen", "perfil", "confianza", "margen", "dudoso", "perfil_por_imagen", "origen_perfil",
                               "perfil_otro_marcador", "perfil_misma_paciente", "perfil_reglas", "perfil_vecinos",
                               "segundo_perfil", "imagen_afin")
                   if c in dpf.columns]].to_string(index=False))
        if "motivo_perfil" in dpf.columns:       # MV13_5P: modo mixto
            mov = dpf[dpf["motivo_perfil"].astype(str).str.contains("->", regex=False)]
            het = dpf[dpf["motivo_perfil"].astype(str).str.contains("REVISAR", regex=False)]
            print(f"[04] Perfil MIXTO (por paciente): {len(mov)} imagen(es) tomaron el perfil de su paciente; "
                  f"{len(het)} con un campo distinto conservado (revisar)")
            for _, f_ in mov.iterrows():
                print(f"[04]   {str(f_['imagen'])[:45]:<45s} {f_['motivo_perfil']}")
            for _, f_ in het.iterrows():
                print(f"[04]   REVISAR {str(f_['imagen'])[:45]:<45s} {f_['motivo_perfil']}")
        if "aviso_perfil" in dpf.columns:
            for _, ra in dpf[dpf["aviso_perfil"].fillna("").astype(str) != ""].iterrows():
                print(f"[04]   AVISO {ra['imagen']}: {ra['aviso_perfil']}")
        if "origen_perfil" in dpf.columns:
            auto = dpf[dpf["origen_perfil"].astype(str).str.startswith("automatico")]
            if len(auto):
                dud = (auto[auto["dudoso"].astype(bool)] if "dudoso" in auto.columns
                       else auto[pd.to_numeric(auto["confianza"], errors="coerce") < 0.6])
                print(f"[04] Perfil automatico ({tc.PERFIL_HIBRIDO_VERSION}): {len(auto)} imagenes "
                      f"{auto['perfil'].astype(str).str[:2].value_counts().sort_index().to_dict()}")
                if "perfil_prefijo" in auto.columns and (auto["perfil_prefijo"].astype(str) != "").any():
                    cmp_ = auto[auto["perfil_prefijo"].astype(str) != ""]
                    ok_ = (cmp_["perfil"].astype(str).str[:2] == cmp_["perfil_prefijo"].astype(str).str[:2]).sum()
                    print(f"[04] Coincide con el prefijo P#_ del nombre (propuesta del 00a): {ok_}/{len(cmp_)}")
                for _, f in dud.iterrows():
                    seg = f" o {str(f['segundo_perfil'])[:2]}" if "segundo_perfil" in f and str(f["segundo_perfil"]) else ""
                    print(f"[04]   DUDOSA: {f['imagen']} -> {str(f['perfil'])[:2]}{seg} (confianza {f['confianza']}); "
                          f"revisala con el 04b")
                print(f"[04] REVISAR CON EL 04b: {len(dud)} de {len(dpf)} imagenes (las demas: perfil seguro o tuyo). "
                      f"Lo que corrijas en perfiles_revision.csv se usa solo al volver a correr el 04 y se aprende.")
        try:                                       # MV12.2 v2.3: biblioteca de tus perfiles (aprende de ti)
            org_ = dpf["origen_perfil"].astype(str) if "origen_perfil" in dpf else pd.Series("", index=dpf.index)
            mias_ = set(forz) - set(conocidas)          # las que TU fijaste en esta cohorte (CSV / 04b)
            tuyos_ = dpf[(dpf["imagen"].astype(str).isin(mias_) & org_.str.startswith("tu perfil")) |
                         org_.str.startswith("prefijo")]
            if len(tuyos_) and tc.PERFIL_V23_HABILITADO and not misma_cohorte:
                tc.guardar_biblioteca(tuyos_, cohorte=os.path.basename(base), marcador=nombre_marc or "")
        except Exception as e:
            print(f"[04] (biblioteca de perfiles no actualizada: {e})")
        # MV12.2: perfiles por PACIENTE (el perfil de cada una de sus imagenes)
        try:
            Q = dpf.assign(paciente=dpf["imagen"].astype(str).map(tc.extraer_paciente),
                           _p=dpf["perfil"].astype(str).str[:2], _c=pd.to_numeric(dpf["confianza"], errors="coerce"))
            filas_p = []
            for pac, g in Q.groupby("paciente"):
                cnt = g["_p"].value_counts()
                f_ = {"paciente": pac, "n_imagenes": len(g),
                      "perfil_predominante": cnt.idxmax() if len(cnt) else "",
                      "perfil_paciente": (str(g["perfil_paciente"].astype(str).replace("", np.nan).dropna().iloc[0])[:2]
                                          if "perfil_paciente" in g and g["perfil_paciente"].astype(str).ne("").any()
                                          else (cnt.idxmax() if len(cnt) else "")),
                      "perfil_por_imagen_original": ("; ".join(str(x)[:2] for x in g["perfil_por_imagen"])
                                                     if "perfil_por_imagen" in g else ""),
                      "perfiles_imagenes": "; ".join(f"{str(i)[:40]}={p_}" for i, p_ in zip(g["imagen"], g["_p"])),
                      "confianza_media": round(float(g["_c"].mean()), 3),
                      "n_dudosas": int(g["dudoso"].astype(bool).sum()) if "dudoso" in g else int((g["_c"] < 0.6).sum()),
                      "en_entrenamiento": pac in pac_ent_modelo}
                f_.update({f"n_{k.split('_')[0]}": int(cnt.get(k.split('_')[0], 0)) for k in tc.PERFILES})
                filas_p.append(f_)
            PP = pd.DataFrame(filas_p)
            ruta_pp = os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)), "perfiles_por_paciente.csv")
            PP.to_csv(ruta_pp, index=False, encoding="utf-8-sig")
            mixtas = PP[PP[[f"n_{k.split('_')[0]}" for k in tc.PERFILES]].gt(0).sum(axis=1) > 1]
            print(f"[04] Perfiles por paciente: {len(PP)} pacientes; predominante "
                  f"{PP['perfil_predominante'].value_counts().sort_index().to_dict()}; "
                  f"{len(mixtas)} con imagenes de mas de un perfil -> {ruta_pp}")
        except Exception as e:
            print(f"[04] (sin tabla por paciente: {e})")
        print("[04] distancia_relativa <= 0.6: la imagen afin manda (campo parecido / mismo paciente); >= 0.9: "
              "imagen nueva para el modelo, deciden las reglas del perfil.")
        print(f"[04] -> {ruta_pf}")
    if len(r.get("diag_nidos", [])):
        r["diag_nidos"].to_csv(os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)),
                                            "nidos_por_imagen.csv"), index=False)
    r["diag_variante"].to_csv(os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)),
                                           "variante_por_imagen.csv"), index=False)
    if tc.VERIF_MORF_HABILITADA and tc.VERIF_MORF_DIAG:
        dvm = pd.DataFrame(tc.VERIF_MORF_DIAG).drop_duplicates("imagen", keep="last")
        ruta_vm = os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)),
                               "diagnostico_verificacion_morfologica.csv")
        dvm.to_csv(ruta_vm, index=False)
        ap_ = dvm[dvm["aplica"].astype(bool)]
        print(f"[04] Verificacion morfologica {tc.VERIF_MORF_VERSION}: revisada en {len(ap_)} de {len(dvm)} imagenes | "
              f"Tumor -> Stroma {int(dvm.get('n_a_stroma', pd.Series(dtype=float)).sum()):,}, -> Infiltrante "
              f"{int(dvm.get('n_a_infiltrante', pd.Series(dtype=float)).sum()):,} (fusiformes "
              f"{int(dvm.get('n_fusiforme', pd.Series(dtype=float)).sum()):,}, pequenas oscuras "
              f"{int(dvm.get('n_pequena_oscura', pd.Series(dtype=float)).sum()):,}, muy oscuras "
              f"{int(dvm.get('n_muy_oscura', pd.Series(dtype=float)).sum()):,}) -> {ruta_vm}")
        for _, f_ in dvm[~dvm["aplica"].astype(bool)].iterrows():
            print(f"[04]   sin verificacion: {f_['imagen']} ({f_['motivo']})")
    if tc.FILTRO_TAMANO_DIAG:
        dft = pd.DataFrame(tc.FILTRO_TAMANO_DIAG).drop_duplicates("imagen", keep="last")
        ruta_ft = os.path.join(os.path.dirname(os.path.abspath(args.salida_resumen)), "diagnostico_filtro_tamano.csv")
        dft.to_csv(ruta_ft, index=False)
        no = dft[~dft["aplica"].astype(bool)]
        print(dft[[c for c in ("imagen", "perfil", "a_ref", "t_ref", "contraste", "contraste_min", "aplica",
                               "n_a_infiltrante", "n_a_stroma", "n_nivel2", "n_parecida_estroma", "n_contexto",
                               "n_linfocito_sup") if c in dft.columns]].to_string(index=False))
        print(f"[04] Filtro de tamano: aplicado en {len(dft) - len(no)} de {len(dft)} imagenes -> {ruta_ft}")
        for _, f in no.iterrows():
            extra = (f" (contraste {f['contraste']} < {f['contraste_min']})"
                     if pd.notna(f.get("contraste", np.nan)) else "")
            print(f"[04]   sin filtro: {f['imagen']} [{f['perfil']}] {f['motivo']}{extra}")
    print(res[["imagen", "perfil", "modelo_aplicado", "pct_tumor", "pct_stroma", "pct_infiltrante", "pct_incierto",
               "n_infiltrante_inmune_positiva", "n_infiltrante_inmune_negativa", "n_linfocitos_en_nido",
               "n_infiltrante_periferia", "n_zonas_revisar", "pct_infiltrante_linaje_estromal"]].to_string(index=False))
    if res["n_corregidas_perfil"].sum():
        tot = res[[c for c in res.columns if c.startswith("corr_")]].sum()
        print(f"[04] Correccion por perfil (despues de los bosques): {int(res['n_corregidas_perfil'].sum()):,} "
              f"celulas cambiadas ({100 * res['n_corregidas_perfil'].sum() / max(1, len(df)):.1f}%): " +
              ", ".join(f"{k[5:].replace('a', '->', 1)}={int(v):,}" for k, v in tot.items() if v) +
              "  | columna correccion_perfil en las predicciones; desactivar: --sin-correccion")
    if "n_estroma_limitrofe" in res and res["n_estroma_limitrofe"].sum():
        print(f"[04] Estroma limitrofe: {int(res['n_estroma_limitrofe'].sum()):,} celulas del borde de los nidos "
              "pasaron de Tumor a Stroma por parecerse al estroma de su imagen (columna estroma_limitrofe)")
    if "n_pequenas_a_infiltrante" in res and (res["n_pequenas_a_infiltrante"].sum() + res["n_pequenas_a_stroma"].sum()):
        print(f"[04] Filtro de tamano: {int(res['n_pequenas_a_infiltrante'].sum()):,} celulas pequenas dentro del nido -> "
              f"Infiltrante y {int(res['n_pequenas_a_stroma'].sum()):,} fuera -> Stroma (columna pequena_no_tumoral; "
              "desactivar: --sin-filtro-tamano)")
    if bundle.get("corrector") is None and not args.sin_correccion:
        print("[04] (modelo sin correccion por perfil: entrenalo con el 03 de MV12.1)")
    sin = res[res["infiltrantes_aplica"] != "si"]
    if len(sin):
        print(f"[04] Infiltrantes NO evaluados en {len(sin)} imagenes (perfil sin nidos definidos): " +
              ", ".join(f"{a[:25]} ({p})" for a, p in zip(sin["imagen"], sin["perfil"])))
    if marcador == "inmune":
        u = args.umbral_dab_infiltrante if args.umbral_dab_infiltrante is not None else tc.DAB_INFILTRANTE_POSITIVO
        comp = args.dab_compartimento or tc.DAB_INFILTRANTE_COMPARTIMENTO
        print(f"[04] Infiltrantes: 'inmune infiltrante positiva' si DAB media del/la {comp} >= {u}; si no, "
              f"'inmune infiltrante negativa' (05 las colorea distinto).")
    print("[04] Zonas 'Revisar': 05 las dibuja en QuPath. Cambia su clase a Tumor o Stroma (o borralas / "
          "recortalas) y vuelve a correr 01 -> 02 -> 03: es la forma mas eficiente de bajar el Incierto.")
    if not args.sin_resumen:               # MV12.2: resumen ligero con la clase de cada celula (para perfiles)
        try:
            ruta_perf = args.perfiles if args.perfiles and os.path.exists(str(args.perfiles)) else None
            if ruta_perf is None:
                cand = os.path.join(base, "perfiles_imagen.csv")
                ruta_perf = cand if os.path.exists(cand) else None
            desc = dpf[[c for c in dpf.columns if c in ("imagen", "paciente", "perfil", "confianza", "origen_perfil")
                        or c in tc.PERFIL_V2_FEATS or c in getattr(tc, "PERFIL_V23_COLS", ())
                        or c in ("margen", "dudoso", "aviso_perfil") or c.startswith("prob_")]] if len(dpf) else None
            tc.exportar_resumen_perfil(df, base, clase=df["clase_predicha"].to_numpy(), perfiles_csv=ruta_perf,
                                       descriptores=desc, prefijo="[04]")
        except Exception as e:
            print(f"[04] (no se escribio el resumen para perfiles: {e})")
    print(f"[04] Predicciones: {args.salida_pred}/ | Resumen: {args.salida_resumen}")


if __name__ == "__main__":
    main()
