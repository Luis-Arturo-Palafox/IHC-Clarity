import re
import os as _os_e
import sys as _sys_e
_sys_e.path.insert(0, _os_e.path.dirname(_os_e.path.abspath(__file__)))
import entorno_mv13 as _ent
_ent.preparar()
import numpy as np
import pandas as pd
import os as _os_w
import warnings as _warnings

_warnings.filterwarnings("ignore", message=r".*sklearn\.utils\.parallel\.delayed.*", category=UserWarning)
try:
    import sklearn.utils.parallel as _skp

    class _AvisosSinDelayed:
        def __getattr__(self, nombre):
            return getattr(_warnings, nombre)

        def warn(self, message, *a, **k):
            if "sklearn.utils.parallel.delayed" in str(message):
                return None
            return _warnings.warn(message, *a, **k)

    if hasattr(_skp, "warnings"):
        _skp.warnings = _AvisosSinDelayed()

    from sklearn._config import get_config as _skl_get_config
    _FILTROS_BASE = list(_warnings.filters) or [("ignore", None, DeprecationWarning, None, 0)]
    _FW = getattr(_skp, "_FuncWrapper", None)
    if _FW is not None and not getattr(_FW, "_mv12_parcheado", False):
        _llamada_original = _FW.__call__

        def _llamada_con_config(self, *a, **k):
            if not getattr(self, "config", None):
                self.config = _skl_get_config()
            if not getattr(self, "warning_filters", None):
                self.warning_filters = list(_FILTROS_BASE)
            return _llamada_original(self, *a, **k)

        _FW.__call__ = _llamada_con_config
        _FW._mv12_parcheado = True
except Exception:
    pass
_pw = _os_w.environ.get("PYTHONWARNINGS", "")
if "sklearn.utils.parallel" not in _pw:
    _os_w.environ["PYTHONWARNINGS"] = ",".join(x for x in (_pw, "ignore::UserWarning:sklearn.utils.parallel") if x)
from scipy.spatial import cKDTree
from scipy import sparse

VERSION_MODELO = "MV13_5P_multimarcador_perfil_v2.3"

PATRON_PACIENTE = re.compile(r"(BC\d{3,})", re.IGNORECASE)

CLASE_TUMOR = "Tumor"
CLASE_ESTROMA = "Stroma"
CLASE_INCIERTO = "Incierto"
CLASE_INFILTRANTE = "Infiltrante"
ETIQUETAS_REGION_TUMOR = (CLASE_TUMOR, CLASE_INFILTRANTE)
ETIQUETAS_VALIDAS = (CLASE_TUMOR, CLASE_ESTROMA, CLASE_INFILTRANTE)

UMBRAL_INF = 0.40
UMBRAL_SUP = 0.60

COLS_META = {
    "id", "imagen", "paciente", "centroid_x", "centroid_y",
    "label", "etiqueta", "es_correccion", "clase_predicha", "prob_tumor",
    "_d_ref", "_a_ref", "_h_ref", "_radio_anillo1", "_radio_anillo2",
    "_radio_anillo3", "_d_base",
    "prob_tumor_modelo", "prob_tumor_etapa1", "pred_modelo", "dab_ajustado",
    "pred_infiltrante", "prob_tipo_estromal", "prob_region_tumor", "recal_umbral_logit",
    "dab_positiva", "agregado_linfoide", "clase_por_anotacion", "linfocito_reclasificado",
    "variante_celula_pequena",
    "StarDist: probabilidad", "StarDist: rescatada 2a pasada", "Rescatada DAB",
    "vecindad_ajustada", "indice_anidamiento_img",
    "es_tumor", "membrana_positiva", "membrana_cobertura",
    "citoplasma_positividad", "nucleo_positividad",
    "contraste_nucleo", "Citoplasma real (1) o aproximado (0)",
    "nuc_orient_deg",
    "origen_etiqueta", "infiltrante_dab_positiva",
    "Fragmentos fusionados", "Hematoxilina: fraccion del nucleo",
    "infiltrantes_evaluable_img", "perfil_codigo_img", "perfil_confianza_img", "peso_especialista",
    "infiltrante_periferia", "infiltrante_nido_geo", "linfocito_en_nido", "estroma_en_nido", "zona_revisar",
}

SUBCADENAS_TINCION_EXCLUIR = ("DAB", "Eosin", "Residual")

SIGMAS_VECINDARIO = (1.5, 3.0, 6.0, 12.0)
FACTOR_GRANDE = 1.8
ENLACE_NIDO = 3.5
RADIO_COBERTURA = 4.0
SIGMAS_PIXEL = (1.5, 3.0, 6.0, 12.0)
SIGMAS_ETAPA2 = (1.5, 3.0, 6.0)

PREFIJO_ETAPA2 = "a2_"
COMPUERTA_ANIDAMIENTO = (0.40, 0.70)

RECAL_HABILITADA = True
RECAL_MEZCLA_HABILITADA = True
RECAL_SIGMA = 2.0
RECAL_SEPARACION_MIN = 2.0
RECAL_PESO_MIN = 0.05
RECAL_MIN_ANOTADAS = 30
RECAL_MIN_FRAC_CLASE = 0.03
RECAL_MAX_LOGIT = 2.0

LINFOIDE_HABILITADO = True
LINFOIDE_MAX_GRANDES = 0.20
LINFOIDE_MIN_DENSIDAD = 0.18
LINFOIDE_MAX_LOG_AREA = 0.35
LINFOIDE_EMPUJE_LOGIT = 3.0

VARIANTE_MODO = "auto"
VARIANTE_P90_MAX = 2.8
VARIANTE_FG_MIN = 0.36
VARIANTE_FG_MAX = 0.52
VARIANTE_D_MIN = 1.5
VARIANTE_PESO = 0.75
VARIANTE_COLS = ("v_densidad_s6", "v_densidad_s12", "px_nucleo_frac_s6", "px_nucleo_frac_s12")
VARIANTE_COLS_LOCAL = ("v_densidad_s3", "v_densidad_s6", "px_nucleo_frac_s3", "px_nucleo_frac_s6")
VARIANTE_PESO_LOCAL = 0.35
VARIANTE_FORZAR = {}

LINFOCITO_HABILITADO = True
LINFOCITO_AREA_MAX = 1.3
LINFOCITO_CIRC_MIN = 0.85
LINFOCITO_TUMOR_AREA_MIN = 1.8
LINFOCITO_OSCURO_Z = 1.0

NIDO_ESTROMA_HABILITADO = True
NIDO_RADIO = 4.0
NIDO_COBERTURA_MIN = 0.5
NIDO_FRAC_MIN = 0.4
NIDO_MIN_VECINOS = 4

LINF_NIDO_HABILITADO = True
LINF_NIDO_AREA_MAX = 2.0
LINF_NIDO_AREA_MAX_OSC = 3.0
LINF_NIDO_FRAC_AREA = 0.55
LINF_NIDO_FRAC_AREA_OSC = 0.90
LINF_NIDO_Z_OSCURA = 0.5
LINF_NIDO_Z_MUY_OSCURA = 3.0
LINF_NIDO_PCTL_H_ESTROMA = 70
LINF_NIDO_CIRC_MIN = 0.70
LINF_NIDO_RADIO_ESPACIADO = 2.5
LINF_NIDO_MIN_VECINOS_T = 3
LINF_NIDO_COBERTURA_MIN = 0.5
LINF_NIDO_FRAC_VECINOS_T = 0.5

REVISAR_ENLACE = 3.0
REVISAR_MIN_CELULAS = 15
REVISAR_MAX_ZONAS = 15

RESPETAR_ANOTACIONES = True

ETAPA2_MIN_PACIENTES = 3

INFILTRANTE_HABILITADO = True
INFILTRANTE_INDICE_MIN = 0.55
INFILTRANTE_RADIO = 4.5
INFILTRANTE_FRAC_VECINOS_T = 0.50
INFILTRANTE_COBERTURA_MIN = 0.625
INFILTRANTE_MIN_VECINOS_T = 4
INFILTRANTE_K_AREA = 2.0
INFILTRANTE_K_HEMA = 1.5
INFILTRANTE_OSCURA_ZA_MIN = 0.0
INFILTRANTE_K_HEMA_MUY = 2.5
INFILTRANTE_MUY_OSCURA_ZA_MIN = -1.5
INFILTRANTE_P_TIPO_ALTA = 0.75
INFILTRANTE_INCLUIR_RESCATADAS_DAB = True
MARCADOR_TIPO = "auto"
CATALOGO_MARCADORES = {
    **{m: "inmune" for m in ("CD16", "CD56", "CD161", "CD3", "CD4", "CD8", "CD20", "CD45", "CD57", "CD68",
                             "CD163", "CD11C", "FOXP3", "LAG3", "TIM3", "CTLA4", "PD1", "GZMB", "NKP46",
                             "NKG2D", "TIGIT", "CD206", "CD28", "CD25",
                             "CD16EVAL")},
    **{m: "tumoral" for m in ("PODN", "IL22RA2", "MICA", "MICB", "S100B", "HER2", "ER", "PR", "KI67", "PDL1",
                              "CK", "CK5", "CK7", "PANCK", "EGFR", "AR", "P53", "ECAD", "GATA3", "TROP2",
                              "ULBP", "HLA")},
}
TIPOS_MARCADOR = ("inmune", "tumoral", "ninguno")
_CACHE_MARCADOR = {}


def _marcador_en_nombre(nombre):
    toks = re.split(r"[_\s.()\[\]]+", str(nombre).upper().replace("-", ""))
    for t in toks:
        if t in CATALOGO_MARCADORES:
            return t
    return None


MARCADOR_CD16_EVALUACION = "CD16EVAL"


def es_carpeta_cd16_evaluacion(ruta):
    for parte in re.split(r"[\\/]+", str(ruta or "")):
        n = _norm_nombre_carpeta(parte)
        if re.fullmatch(r"output cd16 ?(eval|evaluacion)( ajustada)?", n):
            return True
    return False


def resolver_marcador(nombres, forzado=None):
    f = None if forzado is None else str(forzado).strip()
    if f and f.lower() in TIPOS_MARCADOR:
        return f.lower(), "", "indicado por ti"
    if f and f.lower() != "auto":
        k = f.upper().replace("-", "")
        if k in CATALOGO_MARCADORES:
            return CATALOGO_MARCADORES[k], k, "indicado por ti"
        return "ninguno", k, f"'{f}' no esta en CATALOGO_MARCADORES: el DAB no decide linaje (usa --marcador inmune si lo es)"
    nombres = [str(x) for x in pd.unique(pd.Series(list(nombres), dtype=object))]
    clave = (tuple(nombres[:50]), len(nombres))
    if clave in _CACHE_MARCADOR:
        return _CACHE_MARCADOR[clave]
    hall = pd.Series([_marcador_en_nombre(x) for x in nombres], dtype=object).dropna()
    if hall.empty:
        out = ("ninguno", "", "no reconozco el marcador en los nombres de imagen: el DAB no decide linaje "
                              "(si es inmune usa --marcador inmune o --marcador <NOMBRE>)")
    else:
        mk = hall.value_counts().index[0]
        tipos = hall.map(CATALOGO_MARCADORES).value_counts()
        motivo = f"nombre de las imagenes ({int((hall == mk).sum())}/{len(nombres)} con '{mk}')"
        if len(tipos) > 1:
            motivo += f" | AVISO: mezcla de tipos {tipos.to_dict()}: se usa el mayoritario"
        out = (CATALOGO_MARCADORES[mk], mk, motivo)
    _CACHE_MARCADOR[clave] = out
    return out


def estadisticas_referencia(df, feats, n_max=200000, semilla=0):
    d = df.sample(n_max, random_state=semilla) if len(df) > n_max else df
    qs = (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)
    Q = d[list(feats)].apply(pd.to_numeric, errors="coerce").quantile(qs).T
    Q.columns = [f"q{int(round(q * 100)):02d}" for q in qs]
    out = {"cuantiles": Q, "n_celulas": int(len(df)), "n_imagenes": int(df["imagen"].nunique())}
    if "label" in df.columns:
        y = df["label"].dropna()
        out["frac_tumor_etiquetas"] = float((y == CLASE_TUMOR).mean()) if len(y) else np.nan
    return out


def tipo_marcador(marcador, df=None):
    m = MARCADOR_TIPO if marcador is None else marcador
    if str(m).lower() in TIPOS_MARCADOR:
        return str(m).lower()
    nombres = df["imagen"].astype(str).unique() if (df is not None and "imagen" in df.columns) else []
    return resolver_marcador(nombres, None if str(m).lower() == "auto" else m)[0]
DAB_INMUNE_POSITIVO = 0.20
DAB_INMUNE_BAJO = 0.08
UMBRAL_POSITIVIDAD_INMUNE = {
    "CD16": 0.10, "CD56": 0.10, "CD161": 0.10, "CD4": 0.10, "CD8": 0.10, "LAG3": 0.10,
    "TIM3": 0.10, "FOXP3": 0.10, "CTLA4": 0.10, "PD1": 0.10, "CD28": 0.10, "CD25": 0.10, "CD16EVAL": 0.10,
}
UMBRAL_POSITIVIDAD_INMUNE_DEF = 0.10
ARCHIVO_UMBRAL_INMUNE = "umbral_inmune_{m}_calibrado.txt"
PERCENTIL_UMBRAL_INMUNE = 99.5
UMBRAL_INMUNE_MODO = "cada_negativo"
MIN_CEL_NEGATIVO_IMAGEN = 200
MIN_CEL_CONTROL_INMUNE = 300
COMPARTIMENTO_INMUNE = {}
COMPARTIMENTO_INMUNE_DEF = "celula"
USAR_ROI_NEGATIVO_INMUNE = "si_no_hay_imagen"
PATRON_CONTROL_NEGATIVO = re.compile(r"(?i)(control[_\- ]?n(eg(ativo)?)?|negativo|ctrl[_\- ]?neg)(?![a-z])")
DAB_INMUNE_PESO_LOGIT = 3.0
INFILTRANTE_DAB_COBERTURA_MIN = 0.375
TIPO_LIMPIEZA_UMBRAL = 0.25
PREFIJO_CONTEXTO = "ctx_"
PREFIJO_PIXEL = "px_"

VECTOR_H_DEF = (0.6928628971050609, 0.6806998417331629, 0.23788386090617594)
VECTOR_DAB_DEF = (0.3908890251417602, 0.6403535370061664, 0.661175557372939)


def extraer_paciente(nombre_imagen: str) -> str:
    if nombre_imagen is None:
        return "DESCONOCIDO"
    m = PATRON_PACIENTE.search(str(nombre_imagen))
    return m.group(1).upper() if m else str(nombre_imagen)


def es_columna_tincion(nombre_col: str) -> bool:
    n = nombre_col.lower()
    return any(s.lower() in n for s in SUBCADENAS_TINCION_EXCLUIR)


_OD = r"(\s*od)?\s*:?\s*"
PATRONES_MEDIDAS = [
    ("area",            [r"^nucleus:\s*area(\s*(µm|um|μm|px).*)?$"]),
    ("perimeter",       [r"^nucleus:\s*(perimeter|length)(\s*(µm|um|μm|px).*)?$"]),
    ("circularity",     [r"^nucleus:\s*circularity$"]),
    ("solidity",        [r"^nucleus:\s*solidity$"]),
    ("max_caliper",     [r"^nucleus:\s*max\s*(caliper|diameter)(\s*(µm|um|μm|px).*)?$"]),
    ("min_caliper",     [r"^nucleus:\s*min\s*(caliper|diameter)(\s*(µm|um|μm|px).*)?$"]),
    ("eccentricity",    [r"^nucleus:\s*eccentricity$"]),
    ("hema_media",      [r"^nucleus:\s*hematoxylin" + _OD + r"mean$"]),
    ("hema_std",        [r"^nucleus:\s*hematoxylin" + _OD + r"(std\.?\s*dev\.?|std)$"]),
    ("hema_max",        [r"^nucleus:\s*hematoxylin" + _OD + r"max$"]),
    ("hema_min",        [r"^nucleus:\s*hematoxylin" + _OD + r"min$"]),
    ("cito_hema_media", [r"^cytoplasm:\s*hematoxylin" + _OD + r"mean$"]),
    ("cel_area",        [r"^cell:\s*area(\s*(µm|um|μm|px).*)?$"]),
    ("nc_ratio",        [r"^nucleus/cell\s*area\s*ratio$"]),
    ("dab_media",       [r"^nucleus:\s*dab" + _OD + r"mean$", r"^cell:\s*dab" + _OD + r"mean$"]),
    ("dab_cel_media",   [r"^cell:\s*dab" + _OD + r"mean$"]),
]


def homologar_columnas(df: pd.DataFrame, verbose=True) -> pd.DataFrame:
    df = df.copy()
    ren = {}
    usadas = set()
    for canon, pats in PATRONES_MEDIDAS:
        if canon in df.columns:
            continue
        hallada = None
        for p in pats:
            rx = re.compile(p, re.IGNORECASE)
            for c in df.columns:
                if c in usadas:
                    continue
                if rx.match(c.strip()):
                    hallada = c
                    break
            if hallada:
                break
        if hallada:
            ren[hallada] = canon
            usadas.add(hallada)
    df = df.rename(columns=ren)
    if "nuc_elong" not in df.columns:
        if "eccentricity" in df.columns:
            df["nuc_elong"] = df["eccentricity"]
        elif {"max_caliper", "min_caliper"} <= set(df.columns):
            r = (df["min_caliper"] / df["max_caliper"].replace(0, np.nan)).clip(0, 1)
            df["nuc_elong"] = np.sqrt(1 - r ** 2)
    if "eccentricity" not in df.columns and "nuc_elong" in df.columns:
        df["eccentricity"] = df["nuc_elong"]
    if "circularity" not in df.columns and {"area", "perimeter"} <= set(df.columns):
        df["circularity"] = (4 * np.pi * df["area"] / df["perimeter"].replace(0, np.nan) ** 2).clip(0, 1)
    if verbose:
        faltan = [c for c in ("area", "hema_media", "circularity") if c not in df.columns]
        if faltan:
            print(f"[homologar] AVISO: no encontre {faltan} en el export. "
                  f"Revisa los nombres de medidas de QuPath.")
    return df


def escala_referencia(area, hema=None, frac=0.30):
    a = np.asarray(area, float)
    ok = np.isfinite(a) & (a > 0)
    if ok.sum() < 5:
        return 50.0, 2 * np.sqrt(50.0 / np.pi), 1.0
    orden = np.argsort(np.where(ok, a, np.inf))[:max(5, int(ok.sum() * frac))]
    a_ref = float(np.median(a[orden]))
    d_ref = float(2 * np.sqrt(a_ref / np.pi))
    h_ref = 1.0
    if hema is not None:
        h = np.asarray(hema, float)[orden]
        h = h[np.isfinite(h)]
        if h.size and np.median(h) > 1e-6:
            h_ref = float(np.median(h))
    return a_ref, d_ref, h_ref


def _pares(coords, rmax):
    tree = cKDTree(coords)
    M = tree.sparse_distance_matrix(tree, rmax, output_type="coo_matrix")
    m = M.row != M.col
    return M.row[m], M.col[m], M.data[m].astype(np.float32)


def _media_ponderada(i, j, w, n, valores):
    W = sparse.csr_matrix((w, (i, j)), shape=(n, n))
    s = np.asarray(W.sum(axis=1)).ravel()
    num = W @ valores
    with np.errstate(invalid="ignore", divide="ignore"):
        if num.ndim == 1:
            out = np.where(s > 0, num / s, np.nan)
        else:
            out = np.where(s[:, None] > 0, num / s[:, None], np.nan)
    return out, s


def _rellenar(v, defecto=0.0):
    v = np.asarray(v, float)
    if np.all(~np.isfinite(v)):
        return np.full_like(v, defecto)
    med = np.nanmedian(v)
    return np.where(np.isfinite(v), v, med)


def _features_una_imagen(g: pd.DataFrame, sigmas=SIGMAS_VECINDARIO):
    n = len(g)
    coords = g[["centroid_x", "centroid_y"]].to_numpy(float)
    area = _rellenar(g["area"].to_numpy(float)) if "area" in g else np.full(n, 50.0)
    hema = _rellenar(g["hema_media"].to_numpy(float)) if "hema_media" in g else np.ones(n)
    a_ref, d_ref, h_ref = escala_referencia(area, hema)
    out = {"_a_ref": np.full(n, a_ref), "_d_ref": np.full(n, d_ref), "_h_ref": np.full(n, h_ref)}

    area_rel = area / a_ref
    out["c_area_rel"] = area_rel
    out["c_log_area_rel"] = np.log(np.clip(area_rel, 1e-3, None))
    if "perimeter" in g:
        out["c_perim_rel"] = _rellenar(g["perimeter"].to_numpy(float)) / d_ref
    for c in ("circularity", "solidity"):
        if c in g:
            out[f"c_{c}"] = _rellenar(g[c].to_numpy(float))
    elong = _rellenar(g["nuc_elong"].to_numpy(float)) if "nuc_elong" in g else np.zeros(n)
    out["c_elong"] = elong
    if {"max_caliper", "min_caliper"} <= set(g.columns):
        mx = _rellenar(g["max_caliper"].to_numpy(float))
        mn = _rellenar(g["min_caliper"].to_numpy(float))
        out["c_calibre_max_rel"] = mx / d_ref
        out["c_calibre_ratio"] = np.where(mx > 0, mn / np.maximum(mx, 1e-6), 1.0)
    out["c_hema_dif"] = hema - h_ref
    for c, nm in (("hema_max", "c_hema_max_dif"), ("hema_min", "c_hema_min_dif"),
                  ("cito_hema_media", "c_cito_hema_dif")):
        if c in g:
            out[nm] = _rellenar(g[c].to_numpy(float)) - h_ref
    if "hema_std" in g:
        out["c_hema_std"] = _rellenar(g["hema_std"].to_numpy(float))
    if "cel_area" in g:
        out["c_cel_area_rel"] = _rellenar(g["cel_area"].to_numpy(float)) / a_ref
    if "nc_ratio" in g:
        out["c_nc_ratio"] = _rellenar(g["nc_ratio"].to_numpy(float))
    grande = (area_rel >= FACTOR_GRANDE).astype(float)
    out["c_es_grande"] = grande

    if n < 10:
        return out, {"a_ref": a_ref, "d_ref": d_ref, "h_ref": h_ref, "n": n}

    rmax = 2.5 * max(sigmas) * d_ref
    i, j, d = _pares(coords, rmax)
    th = np.radians(_rellenar(g["nuc_orient_deg"].to_numpy(float))) if "nuc_orient_deg" in g else None
    base_vars = {"log_area": out["c_log_area_rel"], "hema": out["c_hema_dif"],
                 "elong": elong, "grande": grande}
    if "c_circularity" in out:
        base_vars["circ"] = out["c_circularity"]
    if "c_cito_hema_dif" in out:
        base_vars["cito_hema"] = out["c_cito_hema_dif"]
    V = np.column_stack(list(base_vars.values()))
    for s in sigmas:
        sig = s * d_ref
        m = d <= 2.5 * sig
        w = np.exp(-0.5 * (d[m] / sig) ** 2).astype(np.float32)
        med, sw = _media_ponderada(i[m], j[m], w, n, V)
        tag = f"s{s:g}".replace(".", "p")
        for k, nm in enumerate(base_vars):
            out[f"v_{nm}_{tag}"] = _rellenar(med[:, k], 0.0)
        out[f"v_densidad_{tag}"] = sw / (2 * np.pi * s ** 2)
        if th is not None:
            we = w * elong[j[m]]
            c2 = sparse.csr_matrix((we * np.cos(2 * th[j[m]]), (i[m], j[m])), shape=(n, n)).sum(1)
            s2 = sparse.csr_matrix((we * np.sin(2 * th[j[m]]), (i[m], j[m])), shape=(n, n)).sum(1)
            den = sparse.csr_matrix((we, (i[m], j[m])), shape=(n, n)).sum(1)
            c2, s2, den = (np.asarray(x).ravel() for x in (c2, s2, den))
            with np.errstate(invalid="ignore", divide="ignore"):
                out[f"v_nematico_{tag}"] = np.where(den > 1e-6, np.hypot(c2, s2) / den, 0.0)
            ang_dom = 0.5 * np.arctan2(s2, c2)
            out[f"v_alineacion_{tag}"] = elong * np.cos(2 * (th - ang_dom)) * out[f"v_nematico_{tag}"]
        la = out["c_log_area_rel"]
        med2, _ = _media_ponderada(i[m], j[m], w, n, la ** 2)
        var = np.clip(_rellenar(med2) - out[f"v_log_area_{tag}"] ** 2, 0, None)
        out[f"v_log_area_sd_{tag}"] = np.sqrt(var)
    out["r_log_area_vs_s3"] = out["c_log_area_rel"] - out["v_log_area_s3"]
    out["r_hema_vs_s3"] = out["c_hema_dif"] - out["v_hema_s3"]
    out["r_grande_vs_s6"] = grande - out["v_grande_s6"]

    tree = cKDTree(coords)
    dk, ik = tree.query(coords, k=min(7, n))
    for k in (1, 3, 6):
        if dk.shape[1] > k:
            out[f"k_dist_nn{k}_rel"] = dk[:, 1:k + 1].mean(1) / d_ref

    idx_g = np.where(grande > 0)[0]
    comp_size = np.zeros(n)
    if len(idx_g) >= 2:
        L = ENLACE_NIDO * d_ref
        pares = cKDTree(coords[idx_g]).query_pairs(L, output_type="ndarray")
        from scipy.sparse.csgraph import connected_components
        A = sparse.coo_matrix((np.ones(len(pares)), (pares[:, 0], pares[:, 1])),
                              shape=(len(idx_g), len(idx_g)))
        _, lab = connected_components(A, directed=False)
        tam = np.bincount(lab)
        comp_size[idx_g] = tam[lab]
        nido = idx_g[tam[lab] >= 5]
    else:
        nido = np.array([], int)
    out["a_nido_log_tam"] = np.log1p(comp_size)
    if len(nido):
        dn, _ = cKDTree(coords[nido]).query(coords, k=1)
        if len(nido) > 1:
            dn2, _ = cKDTree(coords[nido]).query(coords[nido], k=2)
            dn[nido] = dn2[:, 1] * 0.0
        out["a_dist_nido_rel"] = np.clip(dn / d_ref, 0, 40)
    else:
        out["a_dist_nido_rel"] = np.full(n, 40.0)
    R = RADIO_COBERTURA * d_ref
    m = d <= R
    ii, jj = i[m], j[m]
    sel = grande[jj] > 0
    ii, jj = ii[sel], jj[sel]
    dx = coords[jj, 0] - coords[ii, 0]; dy = coords[jj, 1] - coords[ii, 1]
    sector = ((np.arctan2(dy, dx) + np.pi) / (np.pi / 4)).astype(int) % 8
    ocup = np.zeros((n, 8), bool)
    ocup[ii, sector] = True
    out["a_cobertura_grandes"] = ocup.sum(1) / 8.0
    ii, jj = i[m], j[m]
    dx = coords[jj, 0] - coords[ii, 0]; dy = coords[jj, 1] - coords[ii, 1]
    sector = ((np.arctan2(dy, dx) + np.pi) / (np.pi / 4)).astype(int) % 8
    ocup = np.zeros((n, 8), bool)
    ocup[ii, sector] = True
    out["a_cobertura_todos"] = ocup.sum(1) / 8.0
    return out, {"a_ref": a_ref, "d_ref": d_ref, "h_ref": h_ref, "n": n}


def buscar_imagen_contexto(dir_contexto, imagen):
    import glob, os
    if not dir_contexto:
        return None, None
    cands = glob.glob(os.path.join(dir_contexto, f"{glob.escape(imagen)}__contexto_ds*.png"))
    if not cands:
        return None, None
    m = re.search(r"__contexto_ds([\d.]+)\.png$", cands[0])
    return cands[0], float(m.group(1)) if m else None


def _estimar_h(od, ref_h=VECTOR_H_DEF, ref_d=VECTOR_DAB_DEF, max_ang=20.0):
    rh = np.asarray(ref_h, float); rh /= np.linalg.norm(rh)
    rd = np.asarray(ref_d, float); rd /= np.linalg.norm(rd)
    x = od.reshape(-1, 3)
    x = x[np.all((x > 0.05) & (x < 1.5), axis=1)]
    if len(x) < 500:
        return rh, rd
    w, V = np.linalg.eigh(np.cov(x.T))
    V = V[:, np.argsort(w)[::-1][:2]]
    V *= np.sign(V.sum(0))
    ang = np.arctan2(x @ V[:, 1], x @ V[:, 0])
    a1, a2 = np.percentile(ang, [1, 99])
    v1 = np.abs(V @ [np.cos(a1), np.sin(a1)]); v2 = np.abs(V @ [np.cos(a2), np.sin(a2)])
    v1 /= np.linalg.norm(v1); v2 /= np.linalg.norm(v2)
    h, dd = (v1, v2) if abs(v1 @ rh) >= abs(v2 @ rh) else (v2, v1)
    if np.degrees(np.arccos(np.clip(dd @ rd, -1, 1))) > max_ang:
        return rh, rd
    return h, dd


def _mapas_pixel(rgb, d_ref_ds, sigmas=SIGMAS_PIXEL):
    from scipy import ndimage as ndi
    rgb = rgb.astype(np.float32)
    s = rgb.sum(2)
    bg = rgb[s >= np.percentile(s, 97)].mean(0)
    bg = np.maximum(bg, 1.0)
    od = -np.log10(np.clip(rgb, 1, None) / bg)
    od = np.clip(od, 0, None)
    h, dab = _estimar_h(od)
    r = np.cross(h, dab); r /= np.linalg.norm(r)
    Minv = np.linalg.inv(np.vstack([h, dab, r]))
    H = np.clip((od.reshape(-1, 3) @ Minv)[:, 0].reshape(od.shape[:2]), 0, None)
    tot = od.sum(2)
    tejido = (tot > 0.06).astype(np.float32)
    ht = H[tejido > 0]
    h95 = float(np.percentile(ht, 95)) if ht.size > 100 else 1.0
    nuc = (H > 0.45 * h95).astype(np.float32)
    fondo = tejido * (1 - nuc)
    Hs = ndi.gaussian_filter(H, 1.0)
    gx = ndi.sobel(Hs, 1); gy = ndi.sobel(Hs, 0)
    mapas = {}
    for sg in sigmas:
        sp = max(0.8, sg * d_ref_ds)
        tag = f"s{sg:g}".replace(".", "p")
        t = ndi.gaussian_filter(tejido, sp)
        mapas[f"px_tejido_{tag}"] = t
        with np.errstate(invalid="ignore", divide="ignore"):
            mapas[f"px_nucleo_frac_{tag}"] = ndi.gaussian_filter(nuc, sp) / np.maximum(t, 1e-3)
            mapas[f"px_hfondo_rel_{tag}"] = (ndi.gaussian_filter(H * fondo, sp) /
                                           np.maximum(ndi.gaussian_filter(fondo, sp), 1e-3)) / h95
        jxx = ndi.gaussian_filter(gx * gx, sp); jyy = ndi.gaussian_filter(gy * gy, sp)
        jxy = ndi.gaussian_filter(gx * gy, sp)
        with np.errstate(invalid="ignore", divide="ignore"):
            coh = np.sqrt((jxx - jyy) ** 2 + 4 * jxy ** 2) / np.maximum(jxx + jyy, 1e-9)
        mapas[f"px_coherencia_{tag}"] = np.nan_to_num(coh)
    return mapas


def features_pixel_imagen(g, ruta, ds, d_ref):
    from PIL import Image
    rgb = np.asarray(Image.open(ruta).convert("RGB"))
    mapas = _mapas_pixel(rgb, d_ref / ds)
    xs = np.clip(np.round(g["centroid_x"].to_numpy(float) / ds).astype(int), 0, rgb.shape[1] - 1)
    ys = np.clip(np.round(g["centroid_y"].to_numpy(float) / ds).astype(int), 0, rgb.shape[0] - 1)
    return {k: np.nan_to_num(v[ys, xs].astype(float)) for k, v in mapas.items()}


def _procesar_una_imagen(imagen, g, dir_contexto, reportar):
    feats, info = _features_una_imagen(g)
    ruta, ds = buscar_imagen_contexto(dir_contexto, imagen)
    npx = 0
    if ruta is not None and ds:
        try:
            px = features_pixel_imagen(g, ruta, ds, info["d_ref"])
            feats.update(px); npx = len(px)
        except Exception as e:
            print(f"    [{imagen}] AVISO contexto de pixel fallo: {e}")
    gf = g.copy()
    nuevas = pd.DataFrame(feats, index=g.index)
    gf = pd.concat([gf.drop(columns=[c for c in nuevas.columns if c in gf.columns]), nuevas], axis=1)
    if reportar:
        print(f"    [{imagen}] n={info['n']} A_ref={info['a_ref']:.1f}px2 d_ref={info['d_ref']:.1f}px "
              f"H_ref={info['h_ref']:.3f} | contexto de pixel: {'si' if npx else 'NO'}")
    return gf


def construir_features(df: pd.DataFrame, dir_contexto=None, reportar=False, n_jobs=1):
    grupos = list(df.groupby("imagen", sort=False))
    if n_jobs == 1:
        partes = [_procesar_una_imagen(im, g, dir_contexto, reportar) for im, g in grupos]
    else:
        from joblib import Parallel, delayed
        partes = Parallel(n_jobs=n_jobs, prefer="processes")(
            delayed(_procesar_una_imagen)(im, g, dir_contexto, reportar) for im, g in grupos)
    out = pd.concat(partes, axis=0).loc[df.index]
    cols_px = [c for c in out.columns if c.startswith(PREFIJO_PIXEL)]
    if cols_px:
        falt = out.groupby("imagen")[cols_px[0]].apply(lambda s: s.isna().all())
        if falt.any():
            print(f"[features] AVISO: {int(falt.sum())} imagen(es) sin imagen de contexto: "
                  f"{list(falt[falt].index)[:5]}... se rellenan con la mediana global. "
                  f"Vuelve a exportar con 01 v10 (EXPORTAR_CONTEXTO=true).")
            for c in cols_px:
                out[c] = out[c].fillna(out[c].median())
    return out


def auditar_escalas(df: pd.DataFrame) -> pd.DataFrame:
    filas = []
    for imagen, g in df.groupby("imagen", sort=False):
        a_ref, d_ref, h_ref = escala_referencia(g["area"].to_numpy(float) if "area" in g else [],
                                                g["hema_media"].to_numpy(float) if "hema_media" in g else None)
        fila = {"imagen": imagen, "paciente": extraer_paciente(imagen), "n_celulas": len(g),
                "A_ref_px2": round(a_ref, 2), "d_ref_px": round(d_ref, 2), "H_ref": round(h_ref, 4)}
        if "label" in g and "area" in g:
            for cl in (CLASE_TUMOR, CLASE_ESTROMA):
                s = g.loc[g["label"] == cl, "area"]
                if len(s) >= 5:
                    fila[f"area_{cl}_rel"] = round(float(s.median() / a_ref), 2)
        filas.append(fila)
    return pd.DataFrame(filas)


def features_contexto_imagen(df):
    df = df.copy()
    g = df.groupby("imagen")
    ctx = pd.DataFrame(index=df["imagen"].unique())
    for c, nm in (("c_log_area_rel", "ctx_log_area_med"), ("c_elong", "ctx_elong_med"),
                  ("v_densidad_s3", "ctx_dens_med"), ("c_es_grande", "ctx_frac_grandes")):
        if c in df:
            ctx[nm] = g[c].median() if nm != "ctx_frac_grandes" else g[c].mean()
    return df.merge(ctx, left_on="imagen", right_index=True, how="left")


SIN_TINCION = False


def es_feature_tincion(c, nivel=None):
    nivel = SIN_TINCION if nivel is None else nivel
    c = str(c)
    if not nivel:
        return False
    if c.startswith(PREFIJO_PIXEL):
        return True
    return nivel != "pixel" and ("hema" in c or "hfondo" in c)


def columnas_feature(df: pd.DataFrame, incluir_tincion=False, etapa=1):
    prefijos = ("c_", "v_", "r_", "k_", "a_", PREFIJO_PIXEL, PREFIJO_CONTEXTO)
    if etapa == 2:
        prefijos = prefijos + (PREFIJO_ETAPA2,)
    cols = []
    for c in df.columns:
        if c in COLS_META or not c.startswith(prefijos):
            continue
        if etapa == 1 and c.startswith(PREFIJO_ETAPA2):
            continue
        if not pd.api.types.is_numeric_dtype(df[c]):
            continue
        if (not incluir_tincion) and es_columna_tincion(c):
            continue
        if SIN_TINCION and es_feature_tincion(c):
            continue
        cols.append(c)
    return cols


def normalizar_por_imagen(df: pd.DataFrame, cols) -> pd.DataFrame:
    df = df.copy()
    for c in cols:
        if c not in df.columns:
            continue
        grp = df.groupby("imagen", sort=False)[c]
        med = grp.transform("median")
        q1 = grp.transform(lambda s: s.quantile(0.25))
        q3 = grp.transform(lambda s: s.quantile(0.75))
        std = grp.transform("std")
        iqr = q3 - q1
        escala = iqr.where(iqr > 1e-9, std)
        escala = escala.where(escala > 1e-9, 1.0)
        df[c + "_z"] = (df[c] - med) / escala
    return df


def aplicar_umbral_incierto(prob_tumor, umbral_inf=None, umbral_sup=None):
    ui = UMBRAL_INF if umbral_inf is None else umbral_inf
    us = UMBRAL_SUP if umbral_sup is None else umbral_sup
    prob_tumor = np.asarray(prob_tumor, dtype=float)
    return np.where(prob_tumor >= us, CLASE_TUMOR,
                    np.where(prob_tumor <= ui, CLASE_ESTROMA, CLASE_INCIERTO))


def fraccion_incierto(prob_tumor, umbral_inf=None, umbral_sup=None):
    ui = UMBRAL_INF if umbral_inf is None else umbral_inf
    us = UMBRAL_SUP if umbral_sup is None else umbral_sup
    prob_tumor = np.asarray(prob_tumor, dtype=float)
    return float(np.mean((prob_tumor > ui) & (prob_tumor < us)))


def sugerir_umbrales(y_true, prob_tumor, objetivo_precision=0.90, paso=0.01,
                     min_muestras=20):
    y_true = np.asarray(y_true)
    prob_tumor = np.asarray(prob_tumor, dtype=float)
    umbral_sup = UMBRAL_SUP
    for u in np.arange(0.5, 0.99, paso):
        sel = prob_tumor >= u
        if sel.sum() < min_muestras:
            break
        if y_true[sel].mean() >= objetivo_precision:
            umbral_sup = float(round(u, 3))
            break
    umbral_inf = UMBRAL_INF
    for u in np.arange(0.5, 0.01, -paso):
        sel = prob_tumor <= u
        if sel.sum() < min_muestras:
            break
        if (1 - y_true[sel]).mean() >= objetivo_precision:
            umbral_inf = float(round(u, 3))
            break
    return umbral_inf, umbral_sup


DAB_HABILITADO = False

DAB_PESO_BASE = 0.6

DAB_AJUSTE_MAX_LOGIT = 1.5

DAB_MIN_CELULAS_CONFIABLES = 30

DAB_REF_CONFIANZA_TUMOR = 0.75
DAB_REF_CONFIANZA_ESTROMA = 0.25

DAB_AUC_MARGEN_MIN = 0.10

DAB_UMBRAL_POSITIVO = 0.07
DAB_MIN_FRAC_POSITIVAS = 0.05

ALIAS_DAB_MEDIA = [
    "dab_media", "Nucleus: DAB OD mean", "Cell: DAB OD mean",
    "Cytoplasm: DAB OD mean", "DAB OD mean", "DAB: Nucleus: Mean",
    "Nucleus: DAB OD mean (normalized)",
]


def detectar_columna_dab(df: pd.DataFrame, alias=ALIAS_DAB_MEDIA):
    df = df.copy()
    if "dab_media" in df.columns:
        return df, "dab_media"

    for a in alias:
        if a == "dab_media":
            continue
        if a in df.columns:
            df = df.rename(columns={a: "dab_media"})
            print(f"[DAB] Columna '{a}' detectada por alias -> 'dab_media'.")
            return df, "dab_media"

    candidatas = [c for c in df.columns
                  if "dab" in c.lower() and pd.api.types.is_numeric_dtype(df[c])]
    if not candidatas:
        print("[DAB] Aviso: no se encontro ninguna columna con 'DAB' en el "
              "nombre. El ajuste DAB quedara desactivado (no hay con que).")
        return df, None

    claves_media = ("mean", "media", "average", "avg", "promedio")
    claves_evitar = ("std", "dev", "sd", "max", "min", "median_abs")
    preferidas = [c for c in candidatas if any(k in c.lower() for k in claves_media)]
    if not preferidas:
        no_evitar = [c for c in candidatas if not any(k in c.lower() for k in claves_evitar)]
        preferidas = no_evitar if no_evitar else candidatas
    elegida = preferidas[0]
    df = df.rename(columns={elegida: "dab_media"})
    print(f"[DAB] Auto-deteccion: usando '{elegida}' como 'dab_media' "
          f"(de {len(candidatas)} columna(s) candidata(s) con 'DAB' en el nombre).")
    return df, "dab_media"


def _logit(p, eps=1e-6):
    p = np.clip(np.asarray(p, dtype=float), eps, 1.0 - eps)
    return np.log(p / (1.0 - p))


def _sigmoid(x):
    x = np.asarray(x, dtype=float)
    return 1.0 / (1.0 + np.exp(-x))


def _direccion_y_peso_dab(dab_z, prob_tumor,
                          min_confiables=DAB_MIN_CELULAS_CONFIABLES,
                          ref_tumor=DAB_REF_CONFIANZA_TUMOR,
                          ref_estroma=DAB_REF_CONFIANZA_ESTROMA,
                          auc_margen_min=DAB_AUC_MARGEN_MIN,
                          peso_base=DAB_PESO_BASE):
    from sklearn.metrics import roc_auc_score

    prob_tumor = np.asarray(prob_tumor, dtype=float)
    dab_z = np.asarray(dab_z, dtype=float)

    m_tumor = prob_tumor >= ref_tumor
    m_estroma = prob_tumor <= ref_estroma
    n_t, n_e = int(m_tumor.sum()), int(m_estroma.sum())

    base = {"direccion": 0, "peso_efectivo": 0.0, "auc": np.nan,
            "n_conf_tumor": n_t, "n_conf_estroma": n_e, "aplicado": False}

    if n_t < min_confiables or n_e < min_confiables:
        base["motivo"] = (f"pocas celulas confiables para estimar direccion "
                          f"(tumor={n_t}, estroma={n_e}, minimo={min_confiables})")
        return base

    y = np.concatenate([np.ones(n_t), np.zeros(n_e)])
    x = np.concatenate([dab_z[m_tumor], dab_z[m_estroma]])
    valido = np.isfinite(x)
    if valido.sum() < (n_t + n_e) * 0.5:
        base["motivo"] = "demasiados valores DAB no finitos en esta imagen"
        return base
    try:
        auc = roc_auc_score(y[valido], x[valido])
    except Exception as e:
        base["motivo"] = f"no se pudo calcular AUC ({e})"
        return base

    base["auc"] = round(float(auc), 4)
    margen = auc - 0.5
    if abs(margen) < auc_margen_min:
        base["motivo"] = (f"DAB no discrimina lo suficiente en esta imagen "
                          f"(AUC={auc:.3f}, margen minimo={auc_margen_min})")
        return base

    direccion = 1 if margen > 0 else -1
    peso_efectivo = float(peso_base * min(1.0, 2.0 * abs(margen)))
    base.update({"direccion": direccion, "peso_efectivo": peso_efectivo,
                "aplicado": True,
                "motivo": (f"DAB {'tumor' if direccion > 0 else 'estroma'}-"
                          f"preferente (AUC={auc:.3f})")})
    return base


def _ajuste_dab_delta(df: pd.DataFrame, prob_base,
                      columna_dab="dab_media",
                      habilitado=DAB_HABILITADO,
                      peso_base=DAB_PESO_BASE,
                      ajuste_max_logit=DAB_AJUSTE_MAX_LOGIT,
                      min_confiables=DAB_MIN_CELULAS_CONFIABLES,
                      ref_tumor=DAB_REF_CONFIANZA_TUMOR,
                      ref_estroma=DAB_REF_CONFIANZA_ESTROMA,
                      auc_margen_min=DAB_AUC_MARGEN_MIN):
    prob_base = np.asarray(prob_base, dtype=float)
    n = len(prob_base)
    cols_diag = ["imagen", "auc", "direccion", "peso_efectivo",
                 "n_conf_tumor", "n_conf_estroma", "aplicado", "motivo"]

    if len(df) != n:
        raise ValueError(f"[DAB] df tiene {len(df)} filas pero prob_base "
                         f"tiene {n} valores; deben venir alineados 1:1.")

    if not habilitado:
        return np.zeros(n), pd.DataFrame(columns=cols_diag)

    if columna_dab not in df.columns:
        print(f"[DAB] Aviso: no existe la columna '{columna_dab}' en la tabla; "
              f"el ajuste DAB queda desactivado para toda la corrida.")
        return np.zeros(n), pd.DataFrame(columns=cols_diag)

    col_z = columna_dab + "_z"
    if col_z in df.columns:
        dab_z_completo = df[col_z].to_numpy(dtype=float)
    else:
        tmp = normalizar_por_imagen(df[["imagen", columna_dab]].copy(), [columna_dab])
        dab_z_completo = tmp[col_z].to_numpy(dtype=float)

    dab_z_completo = np.clip(np.nan_to_num(dab_z_completo, nan=0.0), -3.0, 3.0)

    delta = np.zeros(n)
    filas_diag = []
    imagenes = df["imagen"].to_numpy()
    col_pos = "dab_cel_media" if "dab_cel_media" in df.columns else columna_dab
    dab_crudo = df[col_pos].to_numpy(dtype=float)
    for imagen in pd.unique(imagenes):
        m_img = imagenes == imagen
        frac_pos = float(np.nanmean(dab_crudo[m_img] >= DAB_UMBRAL_POSITIVO))
        if frac_pos < DAB_MIN_FRAC_POSITIVAS:
            filas_diag.append({"imagen": imagen, "auc": np.nan, "direccion": 0, "peso_efectivo": 0.0,
                               "n_conf_tumor": 0, "n_conf_estroma": 0, "aplicado": False,
                               "motivo": f"imagen DAB-negativa ({100 * frac_pos:.1f}% celulas >= "
                                         f"{DAB_UMBRAL_POSITIVO} en {col_pos})"})
            continue
        info = _direccion_y_peso_dab(
            dab_z_completo[m_img], prob_base[m_img],
            min_confiables=min_confiables, ref_tumor=ref_tumor,
            ref_estroma=ref_estroma, auc_margen_min=auc_margen_min,
            peso_base=peso_base)
        info["imagen"] = imagen
        filas_diag.append(info)

        if info["aplicado"]:
            ajuste = info["direccion"] * info["peso_efectivo"] * dab_z_completo[m_img]
            delta[m_img] = np.clip(ajuste, -ajuste_max_logit, ajuste_max_logit)

    diag = pd.DataFrame(filas_diag)[cols_diag] if filas_diag else pd.DataFrame(columns=cols_diag)
    return delta, diag


def calcular_ajuste_dab(df: pd.DataFrame, prob_tumor, **kwargs):
    prob_tumor = np.asarray(prob_tumor, dtype=float)
    delta, diag = _ajuste_dab_delta(df, prob_tumor, **kwargs)
    return _sigmoid(_logit(prob_tumor) + delta), diag


VECINDAD_HABILITADO = False

VECINDAD_PESO_BASE = 0.5

VECINDAD_AJUSTE_MAX_LOGIT = 0.5

VECINDAD_MIN_VECINOS = 4

VECINDAD_REF_CONFIANZA_TUMOR = 0.75
VECINDAD_REF_CONFIANZA_ESTROMA = 0.25

VECINDAD_RADIO_COLUMNA = "_radio_anillo2"

AJUSTE_TOTAL_MAX_LOGIT = 2.0


def _ajuste_vecindad_delta(df: pd.DataFrame, prob_base,
                           radio_columna=VECINDAD_RADIO_COLUMNA,
                           habilitado=VECINDAD_HABILITADO,
                           peso_base=VECINDAD_PESO_BASE,
                           ajuste_max_logit=VECINDAD_AJUSTE_MAX_LOGIT,
                           min_vecinos=VECINDAD_MIN_VECINOS,
                           ref_tumor=VECINDAD_REF_CONFIANZA_TUMOR,
                           ref_estroma=VECINDAD_REF_CONFIANZA_ESTROMA):
    prob_base = np.asarray(prob_base, dtype=float)
    n = len(prob_base)
    cols_diag = ["imagen", "n_celulas", "radio_usado",
                 "n_con_vecinos_suficientes", "aplicado"]

    if not habilitado:
        return np.zeros(n), pd.DataFrame(columns=cols_diag)

    faltan = [c for c in ("centroid_x", "centroid_y", "imagen") if c not in df.columns]
    if faltan:
        print(f"[VECINDAD] Aviso: faltan columnas {faltan} en la tabla; "
              f"ajuste de consenso espacial desactivado.")
        return np.zeros(n), pd.DataFrame(columns=cols_diag)

    if len(df) != n:
        raise ValueError(f"[VECINDAD] df tiene {len(df)} filas pero prob_base "
                         f"tiene {n} valores; deben venir alineados 1:1.")

    delta = np.zeros(n)
    filas_diag = []

    imagenes = df["imagen"].to_numpy()
    coords_todas = df[["centroid_x", "centroid_y"]].to_numpy(dtype=float)
    tiene_radio_col = radio_columna in df.columns
    radios_todas = df[radio_columna].to_numpy(dtype=float) if tiene_radio_col else None

    es_conf_tumor = prob_base >= ref_tumor
    es_conf_estroma = prob_base <= ref_estroma

    for imagen in pd.unique(imagenes):
        m_img = imagenes == imagen
        idx_img = np.where(m_img)[0]
        coords = coords_todas[m_img]
        n_img = len(idx_img)

        r = np.nan
        if tiene_radio_col:
            vals = radios_todas[m_img]
            vals = vals[np.isfinite(vals)]
            if vals.size:
                r = float(np.median(vals))
        if not np.isfinite(r) or r <= 0:
            if n_img >= 2:
                dd, _ = cKDTree(coords).query(coords, k=2)
                nn = dd[:, 1]
                nn = nn[np.isfinite(nn) & (nn > 0)]
                r = float(np.median(nn)) * 2.0 if nn.size else 1.0
            else:
                r = 1.0

        n_con_vecinos = 0
        if n_img >= 2 and r > 0:
            tree = cKDTree(coords)
            vecinos_idx = tree.query_ball_point(coords, r)
            ct_img = es_conf_tumor[idx_img]
            ce_img = es_conf_estroma[idx_img]
            for local_i, vecs in enumerate(vecinos_idx):
                if len(vecs) <= 1:
                    continue
                vecs_arr = np.asarray([v for v in vecs if v != local_i])
                if len(vecs_arr) < min_vecinos:
                    continue
                n_t = int(ct_img[vecs_arr].sum())
                n_e = int(ce_img[vecs_arr].sum())
                consenso_neto = (n_t - n_e) / len(vecs_arr)
                ajuste = float(np.clip(peso_base * consenso_neto,
                                       -ajuste_max_logit, ajuste_max_logit))
                delta[idx_img[local_i]] = ajuste
                n_con_vecinos += 1

        filas_diag.append({"imagen": imagen, "n_celulas": n_img,
                           "radio_usado": round(float(r), 2) if np.isfinite(r) else None,
                           "n_con_vecinos_suficientes": n_con_vecinos,
                           "aplicado": n_con_vecinos > 0})

    diag = pd.DataFrame(filas_diag)[cols_diag] if filas_diag else pd.DataFrame(columns=cols_diag)
    return delta, diag


def calcular_ajuste_vecindad(df: pd.DataFrame, prob_tumor, **kwargs):
    prob_tumor = np.asarray(prob_tumor, dtype=float)
    delta, diag = _ajuste_vecindad_delta(df, prob_tumor, **kwargs)
    return _sigmoid(_logit(prob_tumor) + delta), diag


def calcular_prob_final(df: pd.DataFrame, prob_tumor_modelo,
                        dab_kwargs=None, vecindad_kwargs=None,
                        ajuste_total_max_logit=AJUSTE_TOTAL_MAX_LOGIT):
    prob_tumor_modelo = np.asarray(prob_tumor_modelo, dtype=float)
    dab_kwargs = dab_kwargs or {}
    vecindad_kwargs = vecindad_kwargs or {}

    delta_dab, diag_dab = _ajuste_dab_delta(df, prob_tumor_modelo, **dab_kwargs)
    delta_vec, diag_vec = _ajuste_vecindad_delta(df, prob_tumor_modelo, **vecindad_kwargs)

    delta_total = np.clip(delta_dab + delta_vec,
                          -ajuste_total_max_logit, ajuste_total_max_logit)
    prob_final = _sigmoid(_logit(prob_tumor_modelo) + delta_total)
    return prob_final, diag_dab, diag_vec


import os as _os_n
NUCLEOS = max(1, (_os_n.cpu_count() or 2) - 1)


def nucleos_validos(n, tope_auto=None):
    total = _os_n.cpu_count() or 2
    if str(n).strip().lower() in ("auto", "", "none"):
        n = max(1, total - 1)
        if tope_auto:
            n = min(n, tope_auto)
    try:
        n = int(n)
    except Exception:
        n = NUCLEOS
    return max(1, min(n, total))


def ajustar_nucleos(obj, n, _vistos=None):
    _vistos = set() if _vistos is None else _vistos
    if obj is None or id(obj) in _vistos:
        return 0
    _vistos.add(id(obj))
    k = 0
    if isinstance(obj, dict):
        for v in obj.values():
            k += ajustar_nucleos(v, n, _vistos)
        return k
    if isinstance(obj, (list, tuple)):
        for v in obj:
            k += ajustar_nucleos(v, n, _vistos)
        return k
    if hasattr(obj, "n_jobs") and hasattr(obj, "fit"):
        try:
            obj.n_jobs = n; k += 1
        except Exception:
            pass
    if isinstance(obj, ConsensoBosques):
        obj.params["n_jobs"] = n
        k += ajustar_nucleos(getattr(obj, "rf_", None), n, _vistos)
        k += ajustar_nucleos(getattr(obj, "et_", None), n, _vistos)
    if hasattr(obj, "steps"):
        for _, st in obj.steps:
            k += ajustar_nucleos(st, n, _vistos)
    return k


class ConsensoBosques:

    def __init__(self, n_estimators=400, min_samples_leaf=3, max_features="sqrt",
                 n_jobs=None, random_state=42, class_weight="balanced_subsample"):
        n_jobs = NUCLEOS if n_jobs is None else n_jobs
        self.params = dict(n_estimators=n_estimators, min_samples_leaf=min_samples_leaf,
                           max_features=max_features, n_jobs=n_jobs,
                           random_state=random_state, class_weight=class_weight)

    def fit(self, X, y, sample_weight=None):
        from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier
        self.rf_ = RandomForestClassifier(**self.params).fit(X, y, sample_weight=sample_weight)
        self.et_ = ExtraTreesClassifier(**self.params).fit(X, y, sample_weight=sample_weight)
        self.classes_ = self.rf_.classes_
        return self

    def predict_proba(self, X):
        return 0.5 * (self.rf_.predict_proba(X) + self.et_.predict_proba(X))

    @property
    def feature_importances_(self):
        return 0.5 * (self.rf_.feature_importances_ + self.et_.feature_importances_)


def etiqueta_region(label):
    lab = pd.Series(label)
    return np.where(lab.isin(ETIQUETAS_REGION_TUMOR), 1.0,
                    np.where(lab == CLASE_ESTROMA, 0.0, np.nan))


def pesos_muestra(df_lab: pd.DataFrame, peso_correccion=2.0, y=None):
    if y is None:
        y = etiqueta_region(df_lab["label"].to_numpy()) > 0.5
    y = np.asarray(y).astype(bool)
    key = df_lab["imagen"].astype(str).to_numpy() + "|" + y.astype(str)
    key = pd.Series(key)
    n = key.map(key.value_counts()).to_numpy(float)
    w = 1.0 / np.sqrt(n)
    for cl in (True, False):
        m = y == cl
        if m.any():
            w[m] *= (len(w) / 2.0) / w[m].sum()
    if "es_correccion" in df_lab.columns:
        w[pd.to_numeric(df_lab["es_correccion"], errors="coerce").fillna(0).astype(bool).to_numpy()] *= peso_correccion
    if "origen_etiqueta" in df_lab.columns and PESO_PROPUESTA != 1.0:
        w[(df_lab["origen_etiqueta"].astype(str) == "propuesta").to_numpy()] *= PESO_PROPUESTA
    return w


def matriz(df, feats):
    X = df.reindex(columns=feats).to_numpy(dtype=float)
    return np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)


def indice_anidamiento(coords, grande, d_ref, enlace=ENLACE_NIDO, min_nido=5):
    idx = np.where(np.asarray(grande) > 0)[0]
    if len(idx) < min_nido:
        return 0.0
    from scipy.sparse.csgraph import connected_components
    pr = cKDTree(coords[idx]).query_pairs(enlace * d_ref, output_type="ndarray")
    A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(idx), len(idx)))
    _, lab = connected_components(A, directed=False)
    tam = np.bincount(lab)
    return float((tam[lab] >= min_nido).mean())


def indice_moran(coords, x, d_ref, sigma=3.0):
    n = len(x)
    if n < 20:
        return 0.0
    i, j, d = _pares(coords, 2.5 * sigma * d_ref)
    w = np.exp(-0.5 * (d / (sigma * d_ref)) ** 2)
    z = x - x.mean()
    den = (z ** 2).sum()
    if den <= 1e-12 or w.sum() <= 0:
        return 0.0
    return float((n / w.sum()) * (w * z[i] * z[j]).sum() / den)


def features_etapa2(df: pd.DataFrame, p1, sigmas=SIGMAS_ETAPA2):
    p1 = np.asarray(p1, float)
    lg = np.log(np.clip(p1, 1e-4, 1 - 1e-4) / (1 - np.clip(p1, 1e-4, 1 - 1e-4)))
    imgs = df["imagen"].to_numpy()
    buf = {}
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        g = df.iloc[m]
        coords = g[["centroid_x", "centroid_y"]].to_numpy(float)
        d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
        p = p1[m]
        f = {"a2_p1_logit": lg[m]}
        if len(m) >= 10:
            i, j, d = _pares(coords, 2.5 * max(sigmas) * d_ref)
            for s in sigmas:
                sig = s * d_ref
                k = d <= 2.5 * sig
                w = np.exp(-0.5 * (d[k] / sig) ** 2).astype(np.float32)
                V = np.column_stack([p, (p >= 0.5).astype(float), (p >= 0.8).astype(float),
                                     (p <= 0.2).astype(float)])
                med, sw = _media_ponderada(i[k], j[k], w, len(m), V)
                tag = f"s{s:g}".replace(".", "p")
                f[f"a2_p1_vec_{tag}"] = _rellenar(med[:, 0], 0.5)
                f[f"a2_frac_t_{tag}"] = _rellenar(med[:, 1], 0.5)
                f[f"a2_frac_tconf_{tag}"] = _rellenar(med[:, 2], 0.0)
                f[f"a2_frac_econf_{tag}"] = _rellenar(med[:, 3], 0.0)
                f[f"a2_dif_{tag}"] = p - f[f"a2_p1_vec_{tag}"]
            if "c_es_grande" in g:
                grande = g["c_es_grande"].to_numpy() > 0
                idx_g = np.where(grande)[0]
                voto = np.full(len(m), np.nan)
                if len(idx_g) >= 2:
                    from scipy.sparse.csgraph import connected_components
                    pr = cKDTree(coords[idx_g]).query_pairs(ENLACE_NIDO * d_ref, output_type="ndarray")
                    A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])),
                                          shape=(len(idx_g), len(idx_g)))
                    _, lab = connected_components(A, directed=False)
                    media = np.bincount(lab, weights=p[idx_g]) / np.bincount(lab)
                    voto[idx_g] = media[lab]
                if len(idx_g):
                    dn, jn = cKDTree(coords[idx_g]).query(coords, k=1)
                    lejos = ~grande & (dn <= 2 * ENLACE_NIDO * d_ref)
                    voto[lejos] = voto[idx_g][jn[lejos]]
                f["a2_voto_nido"] = np.where(np.isfinite(voto), voto, 0.5)
            I = indice_anidamiento(coords, g["c_es_grande"].to_numpy(), d_ref) if "c_es_grande" in g else 0.0
        else:
            I = 0.0
        f["a2_indice_anidamiento"] = np.full(len(m), I)
        buf[img] = (m, f)
    nombres = sorted({k for _, f in buf.values() for k in f})
    A = np.full((len(df), len(nombres)), np.nan)
    for m, f in buf.values():
        for c, nm in enumerate(nombres):
            if nm in f:
                A[m, c] = f[nm]
    res = pd.DataFrame(A, index=df.index, columns=nombres)
    return res.fillna(res.median())


def p1_fuera_de_pliegue(df_all, lab_mask, y, pesos, feats1, grupos, n_splits=5,
                        fabrica=None, verbose=True):
    from sklearn.model_selection import GroupKFold
    fabrica = fabrica or (lambda: ConsensoBosques())
    pac = np.asarray(grupos)
    upac = np.unique(pac)
    k = min(n_splits, len(upac))
    p1 = np.full(len(df_all), np.nan)
    X = matriz(df_all, feats1)
    if k < 2:
        mdl = fabrica().fit(X[lab_mask], y, sample_weight=pesos)
        return mdl.predict_proba(X)[:, 1]
    gkf = GroupKFold(n_splits=k)
    for f, (_, te_p) in enumerate(gkf.split(upac, groups=upac)):
        pac_te = set(upac[te_p])
        te = np.isin(pac, list(pac_te))
        tr = lab_mask & ~te
        mdl = fabrica().fit(X[tr], _y_de(df_all, tr), sample_weight=_w_de(pesos, lab_mask, tr))
        p1[te] = mdl.predict_proba(X[te])[:, 1]
        if verbose:
            print(f"      [OOF etapa1] pliegue {f + 1}/{k}: pacientes {sorted(pac_te)[:3]}...")
    return p1


def _y_de(df_all, mask):
    return (etiqueta_region(df_all.loc[mask, "label"].to_numpy()) > 0.5).astype(int)


def _w_de(pesos_lab, lab_mask, sub_mask):
    full = np.zeros(len(lab_mask))
    full[lab_mask] = pesos_lab
    return full[sub_mask]


def columnas_tipo(df):
    return [c for c in columnas_feature(df, etapa=1) if c.startswith("c_")]


def entrenar_tipo(df_all, fabrica=None, verbose=True, peso_imagen=None):
    from sklearn.model_selection import GroupKFold, KFold
    fabrica = fabrica or (lambda: ConsensoBosques(n_estimators=300))
    lab = df_all["label"].isin(ETIQUETAS_VALIDAS).to_numpy()
    d = df_all.loc[lab].reset_index(drop=True)
    y = d["label"].isin([CLASE_ESTROMA, CLASE_INFILTRANTE]).to_numpy().astype(int)
    if y.min() == y.max():
        return None
    feats = columnas_tipo(d)
    X = matriz(d, feats)
    w = pesos_muestra(d, y=y)
    fac = (d["imagen"].astype(str).map(peso_imagen).fillna(1.0).to_numpy(float) if peso_imagen
           else np.ones(len(d)))
    w = w * fac
    grupos = d["paciente"].to_numpy() if "paciente" in d else d["imagen"].to_numpy()
    ug = np.unique(grupos)
    oof = np.full(len(d), np.nan)
    if len(ug) >= 2:
        splits = GroupKFold(n_splits=min(4, len(ug))).split(X, y, grupos)
    else:
        splits = KFold(3, shuffle=True, random_state=0).split(X)
    for tr, te in splits:
        if len(np.unique(y[tr])) < 2:
            continue
        oof[te] = fabrica().fit(X[tr], y[tr], sample_weight=w[tr]).predict_proba(X[te])[:, 1]
    sucias = (y == 0) & np.isfinite(oof) & ((1 - oof) < TIPO_LIMPIEZA_UMBRAL)
    keep = ~sucias
    m = fabrica().fit(X[keep], y[keep], sample_weight=pesos_muestra(d[keep], y=y[keep]) * fac[keep])
    if verbose:
        print(f"[v10.2] modelo de tipo: {len(feats)} features intrinsecas | estromal {int(y.sum()):,} / "
              f"tumoral {int((1 - y).sum()):,} (limpiadas {int(sucias.sum()):,} tumorales con morfologia "
              f"estromal = probables infiltrantes)")
    return {"modelo": m, "features": feats, "n_limpiadas": int(sucias.sum())}


def entrenar_v10(df_all: pd.DataFrame, peso_correccion=2.0, n_splits_oof=5,
                 fabrica=None, etapa2=True, verbose=True, tipo=True, peso_imagen=None):
    fabrica = fabrica or (lambda: ConsensoBosques())
    lab = df_all["label"].isin(ETIQUETAS_VALIDAS).to_numpy()
    feats1 = columnas_feature(df_all, etapa=1)
    w = pesos_muestra(df_all.loc[lab], peso_correccion)
    fac_img = None
    if peso_imagen:
        fac_img = df_all["imagen"].astype(str).map(peso_imagen).fillna(1.0).to_numpy(float)
        w = w * fac_img[lab]
    y = _y_de(df_all, lab)
    X1 = matriz(df_all, feats1)
    grupos = df_all["paciente"].to_numpy() if "paciente" in df_all else df_all["imagen"].to_numpy()
    n_pac = len(np.unique(grupos[lab]))
    if etapa2 and n_pac < ETAPA2_MIN_PACIENTES:
        if verbose:
            print(f"[v10.2] AVISO: solo {n_pac} paciente(s) etiquetado(s) (< {ETAPA2_MIN_PACIENTES}): "
                  f"la etapa 2 se DESACTIVA (se sobreajustaria). Anota mas pacientes.")
        etapa2 = False
    if verbose:
        print(f"[v10.2] region etapa 1: {lab.sum():,} celulas etiquetadas, {len(feats1)} features, "
              f"{n_pac} paciente(s)")
    m1 = fabrica().fit(X1[lab], y, sample_weight=w)
    bundle = {"version": VERSION_MODELO, "modelo1": m1, "features1": feats1,
              "modelo2": None, "features2": None,
              "compuerta_anidamiento": COMPUERTA_ANIDAMIENTO, "n_pacientes": n_pac}
    if etapa2:
        if verbose:
            print("[v10.2] region etapa 2: p1 fuera-de-pliegue por paciente...")
        p1 = p1_fuera_de_pliegue(df_all, lab, y, w, feats1, grupos, n_splits_oof, fabrica, verbose)
        bundle["_p1_oof"] = p1
        a2 = features_etapa2(df_all, p1)
        d2 = pd.concat([df_all, a2], axis=1)
        feats2 = columnas_feature(d2, etapa=2)
        m2 = fabrica().fit(matriz(d2, feats2)[lab], y, sample_weight=w)
        bundle.update({"modelo2": m2, "features2": feats2})
        if verbose:
            print(f"[v10.2] region etapa 2: {len(feats2)} features (incluye {a2.shape[1]} de auto-contexto)")
    if tipo:
        bundle["tipo"] = entrenar_tipo(df_all, verbose=verbose, peso_imagen=peso_imagen)
    return bundle


def _suavizar(g, x, sigma):
    c = g[["centroid_x", "centroid_y"]].to_numpy(float)
    d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
    n = len(c)
    i, j, d = _pares(c, 2.5 * sigma * d_ref)
    w = np.exp(-0.5 * (d / (sigma * d_ref)) ** 2)
    ii = np.r_[i, np.arange(n)]; jj = np.r_[j, np.arange(n)]; ww = np.r_[w, np.ones(n)]
    m, _ = _media_ponderada(ii, jj, ww, n, x)
    return m


def _umbral_mezcla(x, sep_min, peso_min):
    from sklearn.mixture import GaussianMixture
    from scipy.stats import norm
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 50:
        return 0.0, 0.0, 0.0
    gm = GaussianMixture(2, random_state=0, n_init=3).fit(x.reshape(-1, 1))
    mu = gm.means_.ravel(); sd = np.sqrt(gm.covariances_.ravel()); w = gm.weights_
    o = np.argsort(mu); mu, sd, w = mu[o], sd[o], w[o]
    D = abs(mu[1] - mu[0]) / np.sqrt((sd[0] ** 2 + sd[1] ** 2) / 2)
    if D < sep_min or w.min() < peso_min:
        return 0.0, float(D), float(w.min())
    grid = np.linspace(mu[0], mu[1], 400)
    dif = w[0] * norm.pdf(grid, mu[0], sd[0]) - w[1] * norm.pdf(grid, mu[1], sd[1])
    k = np.where(np.diff(np.sign(dif)) != 0)[0]
    return float(grid[k[0]] if len(k) else (mu[0] + mu[1]) / 2), float(D), float(w.min())


def _umbral_supervisado(L, y, cap):
    grid = np.linspace(-cap, cap, 81)
    best, bt = -1, 0.0
    for t in grid:
        pr = L > t
        ba = 0.5 * (pr[y].mean() + (~pr[~y]).mean())
        if ba > best + 1e-9 or (abs(ba - best) <= 1e-9 and abs(t) < abs(bt)):
            best, bt = ba, t
    return float(bt), float(best)


def recalibrar_por_imagen(df, p, habilitada=None, etiquetas=None):
    habilitada = RECAL_HABILITADA if habilitada is None else habilitada
    p = np.asarray(p, float)
    L = _logit(p)
    out = p.copy(); T = np.zeros(len(p)); filas = []
    imgs = df["imagen"].to_numpy()
    et = np.full(len(p), np.nan) if etiquetas is None else np.asarray(etiquetas, float)
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        t, D, wm, modo = 0.0, np.nan, np.nan, "no"
        if habilitada and len(m) >= 50:
            e = et[m]; ok = np.isfinite(e)
            if (e[ok] == 1).sum() >= RECAL_MIN_ANOTADAS and (e[ok] == 0).sum() >= RECAL_MIN_ANOTADAS:
                t, _ = _umbral_supervisado(L[m][ok], e[ok] == 1, RECAL_MAX_LOGIT)
                modo = "supervisada (anotaciones)"
            elif not RECAL_MEZCLA_HABILITADA:
                modo = "no (otro marcador: solo supervisada)"
            else:
                Ls = _suavizar(df.iloc[m], L[m], RECAL_SIGMA)
                t, D, wm = _umbral_mezcla(Ls, RECAL_SEPARACION_MIN, RECAL_PESO_MIN)
                t = float(np.clip(t, -RECAL_MAX_LOGIT, RECAL_MAX_LOGIT))
                modo = "mezcla" if t != 0 else "no (no bimodal)"
                if t != 0:
                    antes = (p[m] >= 0.5).mean(); desp = (L[m] - t > 0).mean()
                    for a0, a1 in ((antes, desp), (1 - antes, 1 - desp)):
                        if a0 >= 0.10 and a1 < RECAL_MIN_FRAC_CLASE:
                            t, modo = 0.0, "no (vaciaba una clase)"
        out[m] = _sigmoid(L[m] - t); T[m] = t
        filas.append({"imagen": img, "umbral_logit": round(t, 3), "separacion_D": D,
                      "peso_menor": wm, "aplicada": bool(t != 0.0), "modo": modo})
    return out, T, pd.DataFrame(filas)


def _zrob(x):
    x = np.asarray(x, float); m = np.nanmedian(x)
    s = np.nanmedian(np.abs(x - m)) * 1.4826 + 1e-9
    return (x - m) / s


def _score_celularidad(g, cols, sigma, linf):
    sc = np.mean([_zrob(g[c]) for c in cols], axis=0)
    scs = _suavizar(g, np.where(linf, np.nanmin(sc), sc), sigma)
    t, D, _ = _umbral_mezcla(scs, 0.0, 0.0)
    pv = _sigmoid((scs - t) / (0.25 * (float(np.nanstd(scs)) + 1e-9)))
    return sc, pv, D


def variante_celula_pequena(g):
    n = len(g)
    info = {"p90_area": np.nan, "frac_grandes_densas": np.nan, "separacion_D": np.nan}
    need = set(VARIANTE_COLS) | set(VARIANTE_COLS_LOCAL) | {"c_area_rel", "c_es_grande"}
    if n < 100 or not all(c in g.columns for c in need):
        return np.full(n, np.nan), False, info
    linf = mascara_linfoide(g)
    cols_v = tuple(c for c in VARIANTE_COLS if not (SIN_TINCION and es_feature_tincion(c)))
    sc, pr, D = _score_celularidad(g, cols_v, 2.0, linf)
    _, pl, _ = _score_celularidad(g, tuple(c for c in VARIANTE_COLS_LOCAL
                                           if not (SIN_TINCION and es_feature_tincion(c))), 1.5, linf)
    pv = _sigmoid((1 - VARIANTE_PESO_LOCAL) * _logit(pr) + VARIANTE_PESO_LOCAL * _logit(pl))
    pv[linf] = np.minimum(pv[linf], 0.1)
    base = sc[~linf] if (~linf).sum() > 20 else sc
    top = (sc >= np.quantile(base, 0.8)) & ~linf
    fg = float(g["c_es_grande"].to_numpy()[top].mean()) if top.any() else np.nan
    p90 = float(g["c_area_rel"].quantile(0.9))
    info.update({"p90_area": round(p90, 3), "frac_grandes_densas": round(fg, 3), "separacion_D": round(D, 3)})
    activa = (p90 < VARIANTE_P90_MAX) and np.isfinite(fg) and (VARIANTE_FG_MIN <= fg <= VARIANTE_FG_MAX) \
             and (D >= VARIANTE_D_MIN)
    return pv, bool(activa), info


def aplicar_variante(df, p, modo=None):
    modo = VARIANTE_MODO if modo is None else modo
    p = np.asarray(p, float).copy(); filas = []
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        g = df.iloc[m]
        pv, activa, info = variante_celula_pequena(g) if modo != "nunca" else (None, False, {})
        forz = VARIANTE_FORZAR.get(str(img))
        usar = (forz == "variante") or (forz != "principal" and (modo == "siempre" or activa))
        if usar and pv is not None and np.isfinite(pv).any():
            L = (1 - VARIANTE_PESO) * _logit(p[m]) + VARIANTE_PESO * _logit(np.nan_to_num(pv, nan=0.5))
            p[m] = _sigmoid(L)
        filas.append({"imagen": img, "modelo_aplicado": "variante celula pequena" if usar else "principal",
                      "motivo": ("forzado" if forz else ("auto" if modo == "auto" else modo)), **info})
    return p, pd.DataFrame(filas)


def reclasificar_linfocitos(df, clase, cob, indice):
    clase = np.asarray(clase, object).copy(); cambio = np.zeros(len(df), bool)
    if not LINFOCITO_HABILITADO or not all(c in df.columns for c in ("c_area_rel", "c_hema_dif")):
        return clase, cambio
    area = df["c_area_rel"].to_numpy(float); h = df["c_hema_dif"].to_numpy(float)
    circ = df["c_circularity"].to_numpy(float) if "c_circularity" in df.columns else np.ones(len(df))
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        t = m[clase[m] == CLASE_TUMOR]
        if len(t) < 30 or np.median(area[t]) < LINFOCITO_TUMOR_AREA_MIN:
            continue
        mh = np.median(h[t]); madh = np.median(np.abs(h[t] - mh)) * 1.4826 + 1e-9
        linfo = (area[t] <= LINFOCITO_AREA_MAX) & (circ[t] >= LINFOCITO_CIRC_MIN) & \
                (h[t] >= mh + LINFOCITO_OSCURO_Z * madh)
        sel = t[linfo]
        anid = np.isfinite(indice[sel]) & (indice[sel] >= INFILTRANTE_INDICE_MIN)
        dentro = anid & (np.nan_to_num(cob[sel], nan=0.0) >= INFILTRANTE_COBERTURA_MIN)
        clase[sel] = np.where(dentro, CLASE_INFILTRANTE, CLASE_ESTROMA)
        cambio[sel] = True
    return clase, cambio


def mascara_linfoide(df):
    if not LINFOIDE_HABILITADO:
        return np.zeros(len(df), bool)
    req = ("v_grande_s3", "v_densidad_s3", "v_log_area_s3")
    if not all(c in df.columns for c in req):
        return np.zeros(len(df), bool)
    return ((df["v_grande_s3"].to_numpy(float) <= LINFOIDE_MAX_GRANDES) &
            (df["v_densidad_s3"].to_numpy(float) >= LINFOIDE_MIN_DENSIDAD) &
            (df["v_log_area_s3"].to_numpy(float) <= LINFOIDE_MAX_LOG_AREA))


def nombre_marcador(marcador=None, df=None):
    m = MARCADOR_TIPO if marcador is None else marcador
    k = str(m).strip().upper().replace("-", "")
    if k in CATALOGO_MARCADORES:
        return k
    if str(m).lower() in ("auto", "none", "") or str(m).lower() in TIPOS_MARCADOR:
        nombres = df["imagen"].astype(str).unique() if (df is not None and "imagen" in df.columns) else []
        return resolver_marcador(nombres, None)[1] if len(nombres) else ""
    return k


def umbrales_dab_inmune(marcador=None, df=None):
    mk = nombre_marcador(marcador, df)
    u = UMBRAL_POSITIVIDAD_INMUNE.get(mk, UMBRAL_POSITIVIDAD_INMUNE_DEF)
    f = u / 0.10
    return DAB_INMUNE_BAJO * f, DAB_INMUNE_POSITIVO * f


def _col_dab_comp(cab, comp):
    pref = {"celula": "cell", "nucleo": "nucleus", "citoplasma": "cytoplasm"}.get(comp, "cell")
    for c in cab:
        cl = c.strip().lower()
        if cl.startswith(pref + ":") and "dab" in cl and ("mean" in cl or "media" in cl) and "std" not in cl:
            return c
    return None


def calibrar_umbral_inmune(dir_export, marcador, nombres=None, comp=None, percentil=None, min_cel=None,
                           modo_roi=None, prefijo="[ts]"):
    import glob as _gl
    comp = comp or COMPARTIMENTO_INMUNE.get(marcador, COMPARTIMENTO_INMUNE_DEF)
    percentil = PERCENTIL_UMBRAL_INMUNE if percentil is None else percentil
    min_cel = MIN_CEL_CONTROL_INMUNE if min_cel is None else min_cel
    modo_roi = modo_roi or USAR_ROI_NEGATIVO_INMUNE
    if not dir_export or not _os_e.path.isdir(dir_export):
        print(f"{prefijo} Umbral inmune: no encontre export_celulas ({dir_export}); queda el fijo.")
        return None
    nombres = None if nombres is None else {str(n) for n in nombres}
    v_img, v_roi, f_img, f_roi = [], [], [], []
    for ruta in sorted(_gl.glob(_os_e.path.join(dir_export, "*.csv"))):
        img = _os_e.path.splitext(_os_e.path.basename(ruta))[0]
        if nombres is not None and img not in nombres:
            continue
        try:
            with open(ruta, encoding="utf-8") as fh:
                cab = fh.readline().rstrip("\r\n").split(",")
        except OSError:
            continue
        col = _col_dab_comp(cab, comp)
        es_img = bool(PATRON_CONTROL_NEGATIVO.search(img))
        tiene_roi = "roi_negativo" in cab
        if col is None or not (es_img or tiene_roi):
            continue
        try:
            t = pd.read_csv(ruta, usecols=[col] + (["roi_negativo"] if tiene_roi else []), low_memory=False)
        except Exception:
            continue
        v = pd.to_numeric(t[col], errors="coerce")
        if es_img:
            v = v.dropna().to_numpy(float)
            if len(v):
                v_img.append(v); f_img.append(f"{img} ({len(v)})")
        elif tiene_roi:
            m = pd.to_numeric(t["roi_negativo"], errors="coerce").fillna(0).to_numpy() > 0.5
            v = v[m].dropna().to_numpy(float)
            if len(v):
                v_roi.append(v); f_roi.append(f"{img} [ROI Negativo] ({len(v)})")
    usar_roi = modo_roi == "siempre" or (modo_roi == "si_no_hay_imagen" and not v_img)
    partes = v_img + (v_roi if usar_roi else [])
    fuentes = f_img + (f_roi if usar_roi else [])
    if f_roi and not usar_roi:
        print(f"{prefijo} Umbral inmune: hay ROI 'Negativo' ({len(f_roi)}) pero NO se usan (hay imagen control completa).")
    fijo = UMBRAL_POSITIVIDAD_INMUNE.get(marcador, UMBRAL_POSITIVIDAD_INMUNE_DEF)
    if not partes:
        print(f"{prefijo} Umbral inmune: sin control negativo (imagen 'Negativo' o ROI 'Negativo'): queda el fijo {fijo}.")
        return None
    x = np.concatenate(partes)
    if len(x) < min_cel:
        print(f"{prefijo} Umbral inmune: el control solo tiene {len(x)} celulas (< {min_cel}): queda el fijo {fijo}.")
        return None
    u_juntos = float(np.percentile(x, percentil))
    por_img = [(fu.rsplit(" (", 1)[0], float(np.percentile(v, percentil)), len(v)) for fu, v in zip(fuentes, partes)
               if len(v) >= MIN_CEL_NEGATIVO_IMAGEN]
    if UMBRAL_INMUNE_MODO == "cada_negativo" and por_img:
        u = max(u_juntos, max(t[1] for t in por_img))
    else:
        u = u_juntos
    if not np.isfinite(u) or u <= 0:
        print(f"{prefijo} Umbral inmune: percentil invalido ({u}): queda el fijo {fijo}.")
        return None
    return {"marcador": marcador, "umbral": round(u, 4), "percentil": percentil, "compartimento": comp,
            "n_celulas_control": int(len(x)), "fuente": "; ".join(fuentes), "umbral_fijo": fijo,
            "p50_control": round(float(np.percentile(x, 50)), 4), "p95_control": round(float(np.percentile(x, 95)), 4),
            "p99_control": round(float(np.percentile(x, 99)), 4), "p99_5_control": round(float(np.percentile(x, 99.5)), 4),
            "modo": UMBRAL_INMUNE_MODO, f"p{percentil:g}_juntos": round(u_juntos, 4),
            "por_negativo": "; ".join(f"{n_}: p{percentil:g} {round(p_, 4)} ({k_} cel)" for n_, p_, k_ in por_img),
            "uso": "solo positividad (06); la clasificacion usa el umbral fijo"}


def guardar_umbral_inmune(info, carpeta):
    import datetime as _dt
    ruta = _os_e.path.join(carpeta, ARCHIVO_UMBRAL_INMUNE.format(m=info["marcador"]))
    with open(ruta, "w", encoding="utf-8") as fh:
        fh.write("# Umbral de positividad INMUNE calibrado con el control negativo (04m, antes del modelo).\n")
        fh.write("# SOLO lo usa el 06 (positiva >= umbral). La clasificacion del modelo NO lo usa. Borralo para volver al fijo.\n")
        for k, v in info.items():
            fh.write(f"{k}={v}\n")
        fh.write(f"fecha={_dt.datetime.now():%Y-%m-%d %H:%M}\n")
    return ruta


def dab_inmune(df, marcador=None):
    marcador_original = marcador
    marcador = tipo_marcador(marcador, df)
    n = len(df)
    if marcador != "inmune":
        return np.zeros(n), np.zeros(n, bool)
    cols = [c for c in ("dab_media", "dab_cel_media") if c in df.columns]
    if not cols:
        return np.zeros(n), np.zeros(n, bool)
    M = np.column_stack([pd.to_numeric(df[c], errors="coerce").to_numpy(float) for c in cols])
    v = np.max(np.nan_to_num(M, nan=-1.0), axis=1)
    v = np.where(v < -0.5, 0.0, v)
    bajo, alto = umbrales_dab_inmune(marcador_original, df)
    score = np.clip((v - bajo) / max(alto - bajo, 1e-6), 0, 1)
    pos = v >= alto
    if "Rescatada DAB" in df.columns:
        pos |= pd.to_numeric(df["Rescatada DAB"], errors="coerce").fillna(0).to_numpy() > 0.5
    return score, pos


def predecir_v10(bundle, df: pd.DataFrame, recalibrar=True):
    r = predecir_completo(bundle, df, recalibrar=recalibrar, infiltrantes=False)
    return r["prob_region"], r["p1"], r["indice"]


def _prob_region_bundle(bundle, df):
    X1 = matriz(df, bundle["features1"])
    p1 = bundle["modelo1"].predict_proba(X1)[:, 1]
    a2 = features_etapa2(df, p1)
    I = a2["a2_indice_anidamiento"].to_numpy()
    if bundle.get("modelo2") is not None:
        d2 = pd.concat([df, a2], axis=1)
        p2 = bundle["modelo2"].predict_proba(matriz(d2, bundle["features2"]))[:, 1]
        lo, hi = bundle.get("compuerta_anidamiento", COMPUERTA_ANIDAMIENTO)
        g = np.clip((I - lo) / max(hi - lo, 1e-6), 0.0, 1.0)
        p = p1 + g * (p2 - p1)
    else:
        p = p1
    return p1, p, I, X1


def predecir_completo(bundle, df: pd.DataFrame, recalibrar=True, infiltrantes=True,
                      umbral_inf=None, umbral_sup=None, respetar_anotaciones=None, marcador=None,
                      variante=None, ajuste_local=False, perfiles=True, perfil_forzado=None, correccion=True,
                      _pasada1=False):
    global SIN_TINCION
    if "transferible" in bundle:
        t_ = bundle.get("transferible")
        SIN_TINCION = ("tincion" if t_ is True else (t_ or False))
    ui = UMBRAL_INF if umbral_inf is None else umbral_inf
    us = UMBRAL_SUP if umbral_sup is None else umbral_sup
    respetar = RESPETAR_ANOTACIONES if respetar_anotaciones is None else respetar_anotaciones
    marcador = tipo_marcador(marcador, df)
    n = len(df)
    p1, p, I, X1 = _prob_region_bundle(bundle, df)
    imgs = df["imagen"].to_numpy()
    perf_df = pd.DataFrame()
    perfil_cel = np.array([""] * n, dtype=object)
    alfa = np.zeros(n)
    usar_perf = bool(perfiles) and PERFIL_HABILITADO and bool(bundle.get("perfiles"))
    if usar_perf:
        clf2 = clasificador_perfil_v2(bundle) if (PERFIL_V2_HABILITADO and not _pasada1) else None
        if clf2 is None and PERFIL_V23_HABILITADO and PERFIL_V2_HABILITADO and not _pasada1:
            clf2 = "v2.3"
        if clf2 is not None and not _todas_forzadas(df, perfil_forzado):
            r0 = predecir_completo(bundle, df, recalibrar=recalibrar, infiltrantes=infiltrantes,
                                   umbral_inf=umbral_inf, umbral_sup=umbral_sup,
                                   respetar_anotaciones=respetar_anotaciones, marcador=marcador, variante=variante,
                                   ajuste_local=ajuste_local, perfiles=True, perfil_forzado=perfil_forzado,
                                   correccion=correccion, _pasada1=True)
            perf_df = asignar_perfiles_v2(clf2, df, r0["clase"], forzar=perfil_forzado, bundle=bundle)
            v1 = r0.get("diag_perfiles", pd.DataFrame())
            if len(v1) and "perfil" in v1:
                perf_df = perf_df.merge(v1[["imagen", "perfil"]].rename(columns={"perfil": "perfil_v1"}),
                                        on="imagen", how="left")
        else:
            perf_df = asignar_perfiles(bundle, df, p1, forzar=perfil_forzado)
        for _, f in perf_df.iterrows():
            m = np.where(imgs == f["imagen"])[0]
            perfil_cel[m] = f["perfil"]
            esp = bundle.get("especialistas", {}).get(f["perfil"])
            conf = float(f["confianza"]) if np.isfinite(f["confianza"]) else 0.0
            if esp is None or conf <= 0:
                continue
            a = PERFIL_PESO_ESPECIALISTA * conf
            _, ps, _, _ = _prob_region_bundle(esp, df.iloc[m])
            p[m] = _sigmoid((1 - a) * _logit(p[m]) + a * _logit(ps))
            alfa[m] = a
    I_inf = indice_para_infiltrantes(I, df, perf_df) if usar_perf else I
    pmap_nidos = perfil_para_nidos(perf_df) if usar_perf else {}
    p_sin_recal = p.copy()
    lab = df["label"].to_numpy(object) if "label" in df.columns else np.array([None] * n, dtype=object)
    lab = np.where(pd.isna(lab), "", lab).astype(str)
    et = np.where(np.isin(lab, ETIQUETAS_REGION_TUMOR), 1.0, np.where(lab == CLASE_ESTROMA, 0.0, np.nan))
    if recalibrar:
        p, T, diag_rec = recalibrar_por_imagen(df, p, etiquetas=et)
    else:
        T = np.zeros(n); diag_rec = pd.DataFrame()
    p, diag_var = aplicar_variante(df, p, variante)
    linf = mascara_linfoide(df)
    p = np.where(linf, _sigmoid(_logit(p) - LINFOIDE_EMPUJE_LOGIT), p)
    diag_local = pd.DataFrame()
    if ajuste_local:
        r_tmp = {"prob_region": p, "prob_modelo": p_sin_recal, "linfoide": linf, "indice": I,
                 "dab_positiva": dab_inmune(df, marcador)[1], "diag_variante": diag_var}
        p, diag_local = aplicar_ajuste_local(df, r_tmp, X1, marcador)
    p_eff = p.copy()
    if respetar:
        p_eff = np.where(et == 1, 1.0, np.where(et == 0, 0.0, p_eff))
    clase = aplicar_umbral_incierto(p_eff, ui, us).astype(object)
    origen = np.where(respetar & np.isfinite(et), "anotacion", "modelo").astype(object)
    res = {"p1": p1, "prob_modelo": p_sin_recal, "prob_region": p, "indice": I, "indice_infiltrantes": I_inf,
           "umbral_recal": T, "diag_recal": diag_rec, "linfoide": linf,
           "prob_tipo_estromal": np.full(n, np.nan), "infiltrante": np.zeros(n, bool),
           "motivo_infiltrante": np.array([""] * n, dtype=object), "dab_positiva": np.zeros(n, bool),
           "diag_variante": diag_var, "linfocito_reclasificado": np.zeros(n, bool),
           "diag_ajuste_local": diag_local, "perfil": perfil_cel, "diag_perfiles": perf_df,
           "peso_especialista": alfa}
    score, dpos = dab_inmune(df, marcador)
    res["dab_positiva"] = dpos
    tipo = bundle.get("tipo")
    pt = np.full(n, np.nan)
    if tipo is not None:
        pt = tipo["modelo"].predict_proba(matriz(df, tipo["features"]))[:, 1]
        if usar_perf:
            for _, f in perf_df.iterrows():
                esp = bundle.get("especialistas", {}).get(f["perfil"])
                m = np.where(imgs == f["imagen"])[0]
                if esp is None or not esp.get("tipo") or alfa[m].max() <= 0:
                    continue
                a = float(alfa[m][0])
                pe = esp["tipo"]["modelo"].predict_proba(matriz(df.iloc[m], esp["tipo"]["features"]))[:, 1]
                pt[m] = _sigmoid((1 - a) * _logit(pt[m]) + a * _logit(pe))
        pt = _sigmoid(_logit(pt) + DAB_INMUNE_PESO_LOGIT * score)
        res["prob_tipo_estromal"] = pt
    det = None
    if infiltrantes and INFILTRANTE_HABILITADO:
        inf, det = detectar_infiltrantes(df, p_eff, pt, I_inf, dab_pos=dpos, devolver_detalle=True)
        clase[inf] = CLASE_INFILTRANTE
        mot = det["motivo"]
        cob = np.nan_to_num(det["cobertura_tumoral"], nan=0.0)
        anid = np.isfinite(I_inf) & (I_inf >= INFILTRANTE_INDICE_MIN)
        extra = dpos & ~inf & (p_eff >= us) & anid & (cob >= INFILTRANTE_DAB_COBERTURA_MIN) & (lab != CLASE_ESTROMA)
        clase[extra] = CLASE_INFILTRANTE; mot = np.where(extra, "dab (borde de nido)", mot)
        a_estroma = dpos & (clase != CLASE_INFILTRANTE)
        clase[a_estroma] = CLASE_ESTROMA
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(res["infiltrante"], mot, "").astype(object)
    if respetar:
        clase[lab == CLASE_ESTROMA] = CLASE_ESTROMA
        clase[lab == CLASE_INFILTRANTE] = CLASE_INFILTRANTE
        inf_roi = (lab == CLASE_TUMOR) & dpos & (clase != CLASE_INFILTRANTE)
        clase[inf_roi] = CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(inf_roi, "dab (ROI tumor)", res["motivo_infiltrante"])
        t_ok = (lab == CLASE_TUMOR) & (clase != CLASE_INFILTRANTE)
        clase[t_ok] = CLASE_TUMOR
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(res["infiltrante"],
                                             np.where(lab == CLASE_INFILTRANTE, "anotacion", res["motivo_infiltrante"]), "")
    if infiltrantes:
        cobx = det["cobertura_tumoral"] if det is not None else np.full(n, np.nan)
        clase, lcam = reclasificar_linfocitos(df, clase, cobx, I_inf)
        res["linfocito_reclasificado"] = lcam
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(res["infiltrante"],
                                             np.where(lcam, "linfocito", res["motivo_infiltrante"]), "")
    res["estroma_en_nido"] = np.zeros(n, bool)
    if infiltrantes and NIDO_ESTROMA_HABILITADO:
        protegidas = (lab == CLASE_ESTROMA) if respetar else np.zeros(n, bool)
        clase, cam = estroma_dentro_de_nido(df, clase, I_inf, protegidas)
        res["estroma_en_nido"] = cam
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(res["infiltrante"],
                                             np.where(cam, "estroma dentro de nido", res["motivo_infiltrante"]), "")
    res["linfocito_en_nido"] = np.zeros(n, bool)
    if infiltrantes and LINF_NIDO_HABILITADO:
        protegidas = (lab == CLASE_ESTROMA) if respetar else np.zeros(n, bool)
        clase, cam = linfocitos_en_nido(df, clase, I_inf, protegidas)
        res["linfocito_en_nido"] = cam
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["motivo_infiltrante"] = np.where(res["infiltrante"],
                                             np.where(cam, "linfocito en nido", res["motivo_infiltrante"]), "")
    res["infiltrante_nido_geo"] = np.zeros(n, bool)
    res["ubicacion_infiltrante"] = np.array([""] * n, dtype=object)
    res["diag_nidos"] = pd.DataFrame()
    if infiltrantes and NIDO_GEO_HABILITADO:
        protegidas = (lab == CLASE_ESTROMA) if respetar else np.zeros(n, bool)
        pmap = pmap_nidos
        clase, cam, ubic, dn = infiltrantes_por_nido(df, clase, pt, dpos, I_inf, pmap, protegidas, marcador,
                                                    anotadas_inf=(lab == CLASE_INFILTRANTE) if respetar else None)
        res["infiltrante_nido_geo"] = cam; res["diag_nidos"] = dn
        res["infiltrante"] = clase == CLASE_INFILTRANTE
        res["linfocito_en_nido"] = res["linfocito_en_nido"] & res["infiltrante"]
        res["estroma_en_nido"] = res["estroma_en_nido"] & res["infiltrante"]
        res["motivo_infiltrante"] = np.where(res["infiltrante"],
                                             np.where(cam, np.char.add("nido: ", ubic.astype(str)),
                                                      res["motivo_infiltrante"]), "").astype(object)
        res["ubicacion_infiltrante"] = np.where(res["infiltrante"], np.where(ubic != "", ubic, "interior"),
                                                "").astype(object)
    res["infiltrantes_evaluable"] = (np.nan_to_num(I_inf) >= INFILTRANTE_INDICE_MIN)
    res["estroma_limitrofe"] = np.zeros(n, bool); res["sim_estroma"] = np.full(n, np.nan)
    if ESTROMA_LIMITROFE_HABILITADO:
        lim, sim, peq_l = estroma_limitrofe(df, clase, p, pt, lab if respetar else np.array([""] * n, dtype=object),
                                            dpos, perfil_cel)
        res["_peq_limitrofe"] = peq_l
        clase[lim] = CLASE_ESTROMA
        res["estroma_limitrofe"] = lim; res["sim_estroma"] = sim
    res["correccion"] = np.array([""] * n, dtype=object); res["p_juez"] = np.full(n, np.nan)
    corr = bundle.get("corrector")
    if correccion and CORRECCION_HABILITADA and corr is not None:
        pj = corr.predecir(df, perfil_cel)
        intocables = (clase == CLASE_INFILTRANTE) | dpos | ((respetar) & np.isfinite(et)) | res["estroma_limitrofe"]
        res["_clase_antes_correccion"] = clase.copy(); res["_intocable_correccion"] = intocables
        clase, cod = aplicar_correccion(clase, p, pj, intocables)
        res["correccion"] = cod; res["p_juez"] = pj
    res["pequena_no_tumoral"] = np.zeros(n, bool)
    if FILTRO_TAMANO_HABILITADO:
        conf_map = (dict(zip(perf_df["imagen"], pd.to_numeric(perf_df["confianza"], errors="coerce")))
                    if len(perf_df) and "confianza" in perf_df.columns else {})
        inf_t, est_t = filtro_tamano(df, clase, perfil_cel, dpos, diag=FILTRO_TAMANO_DIAG, conf_perfil=conf_map,
                                    linf=bundle.get("linfocitos"))
        clase[inf_t] = CLASE_INFILTRANTE
        clase[est_t] = CLASE_ESTROMA
        res["pequena_no_tumoral"] = inf_t | est_t
        if inf_t.any():
            res["infiltrante"] = clase == CLASE_INFILTRANTE
            res["motivo_infiltrante"] = np.where(inf_t, "pequena en nido (tamano)",
                                                 np.where(res["infiltrante"], res["motivo_infiltrante"], "")).astype(object)
            ub = np.asarray(res.get("ubicacion_infiltrante", np.array([""] * n, dtype=object)), dtype=object)
            res["ubicacion_infiltrante"] = np.where(inf_t, "interior", np.where(res["infiltrante"], ub, "")).astype(object)
    res["verificacion_morfologica"] = np.array([""] * n, dtype=object)
    res["verif_morf_codigo"] = np.zeros(n)
    if VERIF_MORF_HABILITADA:
        prot_v = (respetar) & np.isfinite(et)
        inf_v, est_v, cod_v = verificacion_morfologica(df, clase, perfil_cel, protegidas=prot_v, diag=VERIF_MORF_DIAG)
        clase[inf_v] = CLASE_INFILTRANTE
        clase[est_v] = CLASE_ESTROMA
        res["verif_morf_codigo"] = cod_v.astype(float)
        res["verificacion_morfologica"] = np.array([VERIF_MORF_MOTIVOS.get(int(k), "") for k in cod_v], dtype=object)
        if inf_v.any():
            res["infiltrante"] = clase == CLASE_INFILTRANTE
            res["motivo_infiltrante"] = np.where(inf_v, "pequena oscura en nido (verificacion)",
                                                 np.where(res["infiltrante"], res["motivo_infiltrante"], "")).astype(object)
            ub = np.asarray(res.get("ubicacion_infiltrante", np.array([""] * n, dtype=object)), dtype=object)
            res["ubicacion_infiltrante"] = np.where(inf_v, "interior", np.where(res["infiltrante"], ub, "")).astype(object)
    res["clase"] = clase
    res["origen_clase"] = origen
    res["zona_revisar"] = zonas_revisar(df, clase)
    res["infiltrante_dab"] = estado_dab_infiltrantes(df, res["infiltrante"],
                                                     tipo_marcador(marcador, df))
    return res


DAB_INFILTRANTE_POSITIVO = 0.10
DAB_INFILTRANTE_COMPARTIMENTO = "celula"


def dab_celula(df, compartimento=None):
    compartimento = DAB_INFILTRANTE_COMPARTIMENTO if compartimento is None else compartimento
    orden = ("dab_media", "dab_cel_media") if compartimento == "nucleo" else ("dab_cel_media", "dab_media")
    for c in orden:
        if c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce").to_numpy(float)
            if np.isfinite(v).any():
                return v
    return np.full(len(df), np.nan)


def estado_dab_infiltrantes(df, es_infiltrante, marcador=None, umbral=None, compartimento=None):
    marcador = tipo_marcador(marcador, df)
    umbral = DAB_INFILTRANTE_POSITIVO if umbral is None else umbral
    inf = np.asarray(es_infiltrante, bool)
    out = np.array([""] * len(df), dtype=object)
    if marcador != "inmune" or not inf.any():
        return out
    v = dab_celula(df, compartimento)
    if not np.isfinite(v).any():
        return out
    pos = np.nan_to_num(v, nan=-1.0) >= umbral
    if "Rescatada DAB" in df.columns:
        pos |= pd.to_numeric(df["Rescatada DAB"], errors="coerce").fillna(0).to_numpy() > 0.5
    out[inf] = np.where(pos[inf], "positiva", "negativa")
    return out


def linfocitos_en_nido(df, clase, indice, protegidas=None, devolver_detalle=False):
    clase = np.asarray(clase, object).copy(); n_tot = len(df); cambio = np.zeros(n_tot, bool)
    protegidas = np.zeros(n_tot, bool) if protegidas is None else np.asarray(protegidas, bool)
    diag = []
    req = ("c_area_rel", "c_circularity", "hema_media", "centroid_x", "centroid_y")
    if not LINF_NIDO_HABILITADO or not all(c in df.columns for c in req):
        return (clase, cambio, pd.DataFrame(diag)) if devolver_detalle else (clase, cambio)
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        if len(m) < 20 or not (np.nanmean(indice[m]) >= INFILTRANTE_INDICE_MIN):
            continue
        g = df.iloc[m]; c = clase[m]; n = len(m)
        xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
        a = pd.to_numeric(g["c_area_rel"], errors="coerce").to_numpy(float)
        ci = pd.to_numeric(g["c_circularity"], errors="coerce").to_numpy(float)
        h = pd.to_numeric(g["hema_media"], errors="coerce").to_numpy(float)
        d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
        redonda = np.nan_to_num(ci, nan=0.0) >= LINF_NIDO_CIRC_MIN
        chica = np.nan_to_num(a, nan=99.0) <= LINF_NIDO_AREA_MAX
        t = (c == CLASE_TUMOR) & ~(chica & redonda) & np.isfinite(h)
        if t.sum() < 20:
            continue
        ref = (c == CLASE_ESTROMA) & chica & redonda & np.isfinite(h)
        if ref.sum() < 30:
            ref = chica & redonda & np.isfinite(h)
        h_linf = float(np.percentile(h[ref], LINF_NIDO_PCTL_H_ESTROMA)) if ref.sum() >= 10 else np.nan
        dd, _ = cKDTree(xy[t]).query(xy[t], k=2)
        esp = float(np.median(dd[:, 1]))
        R = max(INFILTRANTE_RADIO * d_ref, LINF_NIDO_RADIO_ESPACIADO * esp)
        madH = max(float(np.median(np.abs(h[t] - np.median(h[t])))) * 1.4826, 1e-6)
        cand = np.where(np.isin(c, [CLASE_TUMOR, CLASE_INCIERTO]) & redonda & ~protegidas[m] &
                        (np.nan_to_num(a, nan=99.0) <= LINF_NIDO_AREA_MAX_OSC) & np.isfinite(h))[0]
        if np.isfinite(h_linf):
            cand = cand[h[cand] >= h_linf]
        if not len(cand):
            diag.append({"imagen": img, "linfocitos_en_nido": 0, "radio_px": round(R, 1), "h_linfocito_ref": h_linf})
            continue
        arbol = cKDTree(xy)
        nuevos = 0
        for i, vec in zip(cand, arbol.query_ball_point(xy[cand], R)):
            vec = np.asarray([j for j in vec if j != i], int)
            if len(vec) == 0:
                continue
            vt = vec[t[vec]]
            if len(vt) < LINF_NIDO_MIN_VECINOS_T or len(vt) / len(vec) < LINF_NIDO_FRAC_VECINOS_T:
                continue
            sec = ((np.arctan2(xy[vt, 1] - xy[i, 1], xy[vt, 0] - xy[i, 0]) + np.pi) / (np.pi / 4)).astype(int) % 8
            if len(np.unique(sec)) / 8.0 < LINF_NIDO_COBERTURA_MIN:
                continue
            fa = a[i] / max(float(np.median(a[vt])), 1e-6)
            zh = (h[i] - float(np.median(h[vt]))) / madH
            normal = (a[i] <= LINF_NIDO_AREA_MAX) and (fa <= LINF_NIDO_FRAC_AREA) and (zh >= LINF_NIDO_Z_OSCURA)
            muy = (zh >= LINF_NIDO_Z_MUY_OSCURA) and (fa <= LINF_NIDO_FRAC_AREA_OSC)
            if normal or muy:
                clase[m[i]] = CLASE_INFILTRANTE; cambio[m[i]] = True; nuevos += 1
        diag.append({"imagen": img, "linfocitos_en_nido": nuevos, "radio_px": round(R, 1),
                     "h_linfocito_ref": round(h_linf, 4) if np.isfinite(h_linf) else np.nan})
    return (clase, cambio, pd.DataFrame(diag)) if devolver_detalle else (clase, cambio)


def estroma_dentro_de_nido(df, clase, indice, protegidas=None):
    clase = np.asarray(clase, object).copy(); cambio = np.zeros(len(df), bool)
    protegidas = np.zeros(len(df), bool) if protegidas is None else protegidas
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        if len(m) < 20 or not (np.nanmean(indice[m]) >= INFILTRANTE_INDICE_MIN):
            continue
        g = df.iloc[m]; c = clase[m]; n = len(m)
        xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
        d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
        i, j, _ = _pares(xy, NIDO_RADIO * d_ref)
        nido = np.isin(c, [CLASE_TUMOR, CLASE_INFILTRANTE])
        nv = np.bincount(i, minlength=n)
        nt = np.bincount(i, weights=nido[j].astype(float), minlength=n)
        sel = nido[j]
        dx = xy[j[sel], 0] - xy[i[sel], 0]; dy = xy[j[sel], 1] - xy[i[sel], 1]
        sec = ((np.arctan2(dy, dx) + np.pi) / (np.pi / 4)).astype(int) % 8
        oc = np.zeros((n, 8), bool); oc[i[sel], sec] = True
        dentro = (oc.sum(1) / 8.0 >= NIDO_COBERTURA_MIN) & (nt / np.maximum(nv, 1) >= NIDO_FRAC_MIN) & \
                 (nt >= NIDO_MIN_VECINOS)
        conv = dentro & (c == CLASE_ESTROMA) & ~protegidas[m]
        clase[m[conv]] = CLASE_INFILTRANTE; cambio[m[conv]] = True
    return clase, cambio


def zonas_revisar(df, clase):
    from scipy.sparse.csgraph import connected_components
    zona = np.zeros(len(df), int)
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        inc = m[np.asarray(clase)[m] == CLASE_INCIERTO]
        if len(inc) < REVISAR_MIN_CELULAS:
            continue
        g = df.iloc[inc]
        xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
        d_ref = float(df.iloc[m]["_d_ref"].iloc[0]) if "_d_ref" in df else 8.0
        pr = cKDTree(xy).query_pairs(REVISAR_ENLACE * d_ref, output_type="ndarray")
        A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(inc), len(inc)))
        _, lab = connected_components(A, directed=False)
        tam = np.bincount(lab)
        orden = [k for k in np.argsort(tam)[::-1] if tam[k] >= REVISAR_MIN_CELULAS][:REVISAR_MAX_ZONAS]
        for zid, k in enumerate(orden, 1):
            zona[inc[lab == k]] = zid
    return zona


def detectar_infiltrantes(df, p_region, p_tipo, indice, dab_pos=None, devolver_detalle=False):
    p_region = np.asarray(p_region, float); p_tipo = np.asarray(p_tipo, float)
    out = np.zeros(len(df), bool)
    det = {k: np.full(len(df), np.nan) for k in ("z_pequena", "z_oscura", "cobertura_tumoral")}
    det["motivo"] = np.array([""] * len(df), dtype=object)
    dab_pos = np.zeros(len(df), bool) if dab_pos is None else np.asarray(dab_pos, bool)
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        if len(m) < 20 or not (np.nanmean(indice[m]) >= INFILTRANTE_INDICE_MIN):
            continue
        g = df.iloc[m]
        c = g[["centroid_x", "centroid_y"]].to_numpy(float)
        d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
        la = g["c_log_area_rel"].to_numpy(float) if "c_log_area_rel" in g else np.zeros(len(m))
        h = g["c_hema_dif"].to_numpy(float) if "c_hema_dif" in g else np.zeros(len(m))
        t = (p_region[m] >= UMBRAL_SUP) & ~(np.nan_to_num(p_tipo[m], nan=0.0) >= 0.5) & ~dab_pos[m]
        if t.sum() < 20:
            continue
        mad = lambda x: max(float(np.median(np.abs(x - np.median(x)))) * 1.4826, 1e-6)
        madA, madH = mad(la[t]), mad(h[t])
        n = len(m)
        i, j, _ = _pares(c, INFILTRANTE_RADIO * d_ref)
        nv = np.bincount(i, minlength=n)
        sel = t[j]; i2, j2 = i[sel], j[sel]
        nt = np.bincount(i2, minlength=n)
        o = np.argsort(i2, kind="stable"); i2, j2 = i2[o], j2[o]
        lim = np.searchsorted(i2, np.arange(n + 1))
        mA = np.full(n, np.nan); mH = np.full(n, np.nan)
        for k in np.where(nt >= INFILTRANTE_MIN_VECINOS_T)[0]:
            js = j2[lim[k]:lim[k + 1]]
            mA[k] = np.median(la[js]); mH[k] = np.median(h[js])
        dx = c[j2, 0] - c[i2, 0]; dy = c[j2, 1] - c[i2, 1]
        sec = ((np.arctan2(dy, dx) + np.pi) / (np.pi / 4)).astype(int) % 8
        oc = np.zeros((n, 8), bool); oc[i2, sec] = True
        cob = oc.sum(1) / 8.0
        with np.errstate(invalid="ignore", divide="ignore"):
            frac = np.where(nv > 0, nt / np.maximum(nv, 1), 0.0)
            zA = (mA - la) / madA; zH = (h - mH) / madH
        interior = (nt >= INFILTRANTE_MIN_VECINOS_T) & (frac >= INFILTRANTE_FRAC_VECINOS_T) & \
                   (cob >= INFILTRANTE_COBERTURA_MIN)
        zA0 = np.nan_to_num(zA, nan=-9); zH0 = np.nan_to_num(zH, nan=-9)
        distinta = (zA0 >= INFILTRANTE_K_AREA) | \
                   ((zH0 >= INFILTRANTE_K_HEMA) & (zA0 >= INFILTRANTE_OSCURA_ZA_MIN)) | \
                   ((zH0 >= INFILTRANTE_K_HEMA_MUY) & (zA0 >= INFILTRANTE_MUY_OSCURA_ZA_MIN)) | \
                   (np.nan_to_num(p_tipo[m], nan=0) >= INFILTRANTE_P_TIPO_ALTA)
        por_dab = dab_pos[m]
        res = interior & (distinta | por_dab)
        out[m] = res
        mot = np.where(distinta & por_dab, "morfologia+dab", np.where(distinta, "morfologia", "dab"))
        det["motivo"][m] = np.where(res, mot, "")
        det["z_pequena"][m] = zA; det["z_oscura"][m] = zH; det["cobertura_tumoral"][m] = cob
    return (out, det) if devolver_detalle else out


def metricas_infiltrantes(clases, indice):
    clases = np.asarray(clases)
    nt = int((clases == CLASE_TUMOR).sum()); ne = int((clases == CLASE_ESTROMA).sum())
    ni = int((clases == CLASE_INFILTRANTE).sum())
    aplica = bool(np.isfinite(indice) and indice >= INFILTRANTE_INDICE_MIN)
    return {"n_infiltrante": ni,
            "pct_infiltrante_linaje_estromal": round(100 * ni / (ne + ni), 2) if aplica and (ne + ni) else None,
            "infiltrantes_por_100_tumorales": round(100 * ni / nt, 2) if aplica and nt else None,
            "infiltrantes_aplica": "si" if aplica else "no (perfil sin nidos definidos)"}


def patron_por_indice(I):
    if not np.isfinite(I):
        return "desconocido"
    lo, hi = COMPUERTA_ANIDAMIENTO
    if I >= 0.5 * (lo + hi):
        return "anidado/solido"
    return "mixto" if I >= lo else "disperso o poco tumor"


import os as _os
import fnmatch as _fnmatch

_IGNORAR_DIRS = {".git", "node_modules", "__pycache__", ".venv", "venv",
                 ".ipynb_checkpoints", ".idea", ".vscode"}


def _dirs_busqueda(extra=None):
    dirs = []
    cwd = _os.getcwd()
    dirs.append(cwd)
    padre = _os.path.dirname(cwd)
    if padre and padre not in dirs:
        dirs.append(padre)
    aqui = _os.path.dirname(_os.path.abspath(__file__))
    if aqui not in dirs:
        dirs.append(aqui)
    if extra:
        for e in (extra if isinstance(extra, (list, tuple)) else [extra]):
            if e and _os.path.isdir(e) and _os.path.abspath(e) not in dirs:
                dirs.append(_os.path.abspath(e))
    return dirs


def buscar_archivo(patrones, extra_dirs=None, max_depth=3):
    if isinstance(patrones, str):
        patrones = [patrones]
    hallados = []
    for base in _dirs_busqueda(extra_dirs):
        base = _os.path.abspath(base)
        for root, dnames, fnames in _os.walk(base):
            prof = root[len(base):].count(_os.sep)
            if prof > max_depth:
                dnames[:] = []
                continue
            dnames[:] = [d for d in dnames if d not in _IGNORAR_DIRS]
            for nm in fnames:
                if any(_fnmatch.fnmatch(nm, p) for p in patrones):
                    hallados.append(_os.path.join(root, nm))
    hallados = [h for h in dict.fromkeys(hallados) if _os.path.isfile(h)]
    if not hallados:
        return None
    return max(hallados, key=lambda h: _os.path.getmtime(h))


def _es_csv_export(path):
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as f:
            cab = f.readline().lower()
        return ("centroid_x" in cab and "centroid_y" in cab
                and "clase_predicha" not in cab)
    except Exception:
        return False


def buscar_carpeta_export(extra_dirs=None, max_depth=4):
    carpetas = {}
    for base in _dirs_busqueda(extra_dirs):
        base = _os.path.abspath(base)
        for root, dnames, fnames in _os.walk(base):
            prof = root[len(base):].count(_os.sep)
            if prof > max_depth:
                dnames[:] = []
                continue
            dnames[:] = [d for d in dnames if d not in _IGNORAR_DIRS]
            exp = [_os.path.join(root, f) for f in fnames
                   if f.lower().endswith((".csv", ".tsv", ".txt"))
                   and _es_csv_export(_os.path.join(root, f))]
            if exp:
                bonus = 1000 if _os.path.basename(root).lower().startswith("export") else 0
                carpetas[root] = (len(exp) + bonus, max(_os.path.getmtime(c) for c in exp))
    if not carpetas:
        return None
    return max(carpetas.items(), key=lambda kv: (kv[1][0], kv[1][1]))[0]


PESO_PROPUESTA = 1.0

PROP_MAX_PARCHES = 6
PROP_K_VECINOS = 25
PROP_SEPARACION = 15.0
PROP_MIN_CELULAS = 12
PROP_CUANTIL = 0.30
PROP_P_TUMOR = 0.70
PROP_P_ESTROMA = 0.30
PROP_HOMOGENEIDAD = 0.85
PROP_HOMOG_POLIGONO = 0.90
PROP_FRAC_CLASE_MIN = 0.10
PROP_TOP_DISPERSION = 0.30
PROP_ASIMETRIA_MAX = 0.30
PROP_RADIO_MAX_REL = 2.0
PROP_REDONDEZ_MIN = 0.35
PROP_SUAVIZADO = 2.0
PROP_MARGEN_POLIGONO = 0.4
PROP_MIN_PARCHES_OK = 3
PROP_CONSENSO = True

SELECCION_PCT = 0.05
SELECCION_MIN = 6
SELECCION_MIN_CELULAS = 300
SELECCION_COLS = ("log_a_ref", "log_d_ref", "h_ref", "frac_tumor", "indice_anidamiento",
                  "frac_linfoide", "frac_dab", "variante")

AJUSTE_LOCAL_PESO = 0.5
AJUSTE_LOCAL_MIN_PARCHES = 3
AJUSTE_LOCAL_ARBOLES = 200
AJUSTE_LOCAL_EN_VARIANTE = False

CLASE_PROP_TUMOR = "Propuesta Tumor"
CLASE_PROP_ESTROMA = "Propuesta Stroma"


def _rango(x):
    from scipy.stats import rankdata
    x = np.nan_to_num(np.asarray(x, float))
    return (rankdata(x) - 0.5) / max(len(x), 1)


def puntajes_propuesta(g, p_final, p_modelo, variante_activa):
    sm = lambda x: _suavizar(g, np.asarray(x, float), PROP_SUAVIZADO)
    Ls = sm(_logit(p_final))
    ps = _sigmoid(Ls)
    R = _rango(Ls)
    if (not variante_activa) and all(c in g.columns for c in ("v_log_area_s6", "v_grande_s6")):
        R = (2 * R + _rango(sm(g["v_log_area_s6"])) + _rango(sm(g["v_grande_s6"]))) / 4
    if variante_activa or not PROP_CONSENSO:
        pc = ps
    else:
        pc = _sigmoid(sm(_logit(p_modelo)))
    return ps, R, pc


def _poligono_convexo(pts, margen):
    from scipy.spatial import ConvexHull
    try:
        h = ConvexHull(pts)
    except Exception:
        return None
    v = pts[h.vertices]
    c = v.mean(0)
    d = v - c
    nr = np.linalg.norm(d, axis=1, keepdims=True) + 1e-9
    return v + d / nr * margen


def _dentro_convexo(P, poly):
    ok = np.ones(len(P), bool)
    lo, hi = poly.min(0), poly.max(0)
    ok &= (P[:, 0] >= lo[0]) & (P[:, 0] <= hi[0]) & (P[:, 1] >= lo[1]) & (P[:, 1] <= hi[1])
    idx = np.where(ok)[0]
    Q = P[idx]
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        cr = (b[0] - a[0]) * (Q[:, 1] - a[1]) - (b[1] - a[1]) * (Q[:, 0] - a[0])
        keep = cr >= 0
        Q, idx = Q[keep], idx[keep]
    out = np.zeros(len(P), bool)
    out[idx] = True
    return out


def proponer_sitios(g, ps, R, pc, veto_tumor, excluir=None, max_parches=None, permitir_T=None, permitir_S=None):
    from sklearn.cluster import KMeans
    max_parches = PROP_MAX_PARCHES if max_parches is None else max_parches
    n = len(g)
    info = {"frac_tumor_pred": float((ps >= 0.5).mean()) if n else np.nan}
    k = min(PROP_K_VECINOS, n)
    if n < 4 * PROP_K_VECINOS:
        info["motivo"] = "muy pocas celulas"
        return [], info
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    dr = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
    dd, nb = cKDTree(xy).query(xy, k=k)
    asim = np.linalg.norm(xy[nb].mean(1) - xy, axis=1) / np.maximum(dd[:, -1], 1e-9)
    denso = dd[:, -1] <= PROP_RADIO_MAX_REL * np.median(dd[:, -1])
    veto_tumor = np.asarray(veto_tumor, bool)
    ocupadas = np.zeros(n, bool) if excluir is None else np.asarray(excluir, bool).copy()
    parches = []
    q = PROP_CUANTIL
    for cl in (CLASE_TUMOR, CLASE_ESTROMA):
        if cl == CLASE_TUMOR:
            misma = (ps >= 0.5) & ~veto_tumor
            ok = (R >= 1 - q) & (ps >= PROP_P_TUMOR) & (pc >= PROP_P_TUMOR) & ~veto_tumor
            conf = ps
        else:
            misma = ps < 0.5
            ok = (R <= q) & (ps <= PROP_P_ESTROMA) & (pc <= PROP_P_ESTROMA)
            conf = 1 - ps
        frac_cl = float(misma.mean())
        info[f"frac_{cl}"] = round(frac_cl, 3)
        if frac_cl < PROP_FRAC_CLASE_MIN:
            info[f"motivo_{cl}"] = f"clase escasa en la imagen ({100 * frac_cl:.0f}%)"
            continue
        permitir = permitir_T if cl == CLASE_TUMOR else permitir_S
        if permitir is not None:
            ok = ok & np.asarray(permitir, bool)
        frac = misma[nb].mean(1)
        cand = np.where(ok & (frac >= PROP_HOMOGENEIDAD) & (asim <= PROP_ASIMETRIA_MAX) & denso & ~ocupadas)[0]
        if len(cand) == 0:
            info[f"motivo_{cl}"] = "sin zonas de alta confianza"
            continue
        sc = conf[cand] + frac[cand]
        orden = []
        cs = cand[sc >= np.quantile(sc, 1 - PROP_TOP_DISPERSION)]
        kk = min(max_parches, len(cs))
        if kk > 1:
            lab = KMeans(kk, n_init=3, random_state=0).fit_predict(xy[cs])
            scs = conf[cs] + frac[cs]
            for j in range(kk):
                m = np.where(lab == j)[0]
                orden.append(cs[m[np.argmax(scs[m])]])
        orden += list(cand[np.argsort(-sc)])
        centros, vistos = [], set()
        for c in orden:
            if c in vistos:
                continue
            vistos.add(c)
            if centros and np.min(np.hypot(*(xy[centros] - xy[c]).T)) < PROP_SEPARACION * dr:
                continue
            cel = nb[c][misma[nb[c]]]
            if len(cel) < PROP_MIN_CELULAS:
                continue
            ev = np.linalg.eigvalsh(np.cov(xy[cel].T))
            if np.sqrt(max(ev[0], 0) / max(ev[1], 1e-9)) < PROP_REDONDEZ_MIN:
                continue
            poly = _poligono_convexo(xy[cel], PROP_MARGEN_POLIGONO * dr)
            if poly is None:
                continue
            dentro = np.where(_dentro_convexo(xy, poly))[0]
            if len(dentro) < PROP_MIN_CELULAS or misma[dentro].mean() < PROP_HOMOG_POLIGONO \
                    or ocupadas[dentro].any():
                continue
            ocupadas[dentro] = True
            centros.append(c)
            parches.append({"clase": cl, "celulas": dentro, "confianza": float(conf[dentro].mean()),
                            "poligono": poly})
            if len(centros) >= max_parches:
                break
        if len(centros) < PROP_MIN_PARCHES_OK and f"motivo_{cl}" not in info:
            info[f"motivo_{cl}"] = f"solo {len(centros)} zona(s) segura(s): dibuja 2-3 tu"
    info["parches_T"] = sum(p["clase"] == CLASE_TUMOR for p in parches)
    info["parches_S"] = sum(p["clase"] == CLASE_ESTROMA for p in parches)
    return parches, info


def propuestas_desde_prediccion(df, r, marcador=None, excluir_etiquetadas=True, imagenes=None):
    marcador = tipo_marcador(marcador, df)
    imgs = df["imagen"].to_numpy()
    act = {}
    if isinstance(r.get("diag_variante"), pd.DataFrame) and len(r["diag_variante"]):
        act = dict(zip(r["diag_variante"]["imagen"],
                       r["diag_variante"]["modelo_aplicado"] == "variante celula pequena"))
    lab = df["label"].isin(ETIQUETAS_VALIDAS).to_numpy() if "label" in df.columns else np.zeros(len(df), bool)
    veto = np.asarray(r["linfoide"], bool) | (np.asarray(r["dab_positiva"], bool) if marcador == "inmune"
                                              else np.zeros(len(df), bool))
    out = {}
    for img in pd.unique(imgs):
        if imagenes is not None and img not in imagenes:
            continue
        m = np.where(imgs == img)[0]
        g = df.iloc[m]
        ps, R, pc = puntajes_propuesta(g, r["prob_region"][m], r["prob_modelo"][m], bool(act.get(img, False)))
        pT = r["permitir_T"][m] if r.get("permitir_T") is not None else None
        pS = r["permitir_S"][m] if r.get("permitir_S") is not None else None
        par, info = proponer_sitios(g, ps, R, pc, veto[m], excluir=lab[m] if excluir_etiquetadas else None,
                                    permitir_T=pT, permitir_S=pS)
        info["variante"] = int(bool(act.get(img, False)))
        if r.get("motivo_semilla"):
            for cl, k in ((CLASE_TUMOR, "T"), (CLASE_ESTROMA, "S")):
                mot = r["motivo_semilla"].get((img, k))
                if mot:
                    info[f"motivo_{cl}"] = mot
        out[img] = (par, info, m)
    return out


def ajuste_local_imagen(X, p, idx_t, idx_s, peso=None, semilla=0):
    from sklearn.ensemble import RandomForestClassifier
    peso = AJUSTE_LOCAL_PESO if peso is None else peso
    L = _logit(p)
    Z = np.c_[L, X]
    ent = np.r_[idx_t, idx_s].astype(int)
    ye = np.r_[np.ones(len(idx_t)), np.zeros(len(idx_s))]
    m = RandomForestClassifier(AJUSTE_LOCAL_ARBOLES, min_samples_leaf=3, class_weight="balanced",
                               n_jobs=NUCLEOS, random_state=semilla).fit(Z[ent], ye)
    pl = np.clip(m.predict_proba(Z)[:, 1], 1e-3, 1 - 1e-3)
    return _sigmoid((1 - peso) * L + peso * _logit(pl))


def aplicar_ajuste_local(df, r, X, marcador=None):
    p = np.asarray(r["prob_region"], float).copy()
    props = propuestas_desde_prediccion(df, r, marcador, excluir_etiquetadas=False)
    lab = df["label"].to_numpy(object) if "label" in df.columns else np.array([None] * len(df), object)
    et = etiqueta_region(lab)
    filas = []
    for img, (par, info, m) in props.items():
        t = [m[pp["celulas"]] for pp in par if pp["clase"] == CLASE_TUMOR]
        s = [m[pp["celulas"]] for pp in par if pp["clase"] == CLASE_ESTROMA]
        at = m[et[m] == 1]; as_ = m[et[m] == 0]
        n_t = len(t) + (1 if len(at) >= 25 else 0) * AJUSTE_LOCAL_MIN_PARCHES
        n_s = len(s) + (1 if len(as_) >= 25 else 0) * AJUSTE_LOCAL_MIN_PARCHES
        aplicado = n_t >= AJUSTE_LOCAL_MIN_PARCHES and n_s >= AJUSTE_LOCAL_MIN_PARCHES
        motivo = "aplicado" if aplicado else "menos de 3 zonas seguras por clase"
        if aplicado and info.get("variante", 0) and not AJUSTE_LOCAL_EN_VARIANTE:
            aplicado, motivo = False, "variante celula pequena (validado: no mejora)"
        if aplicado:
            it = np.unique(np.r_[np.concatenate(t) if t else [], at]).astype(int)
            is_ = np.unique(np.r_[np.concatenate(s) if s else [], as_]).astype(int)
            is_ = np.setdiff1d(is_, it)
            pos = {v: k for k, v in enumerate(m)}
            p[m] = ajuste_local_imagen(X[m], p[m], [pos[i] for i in it], [pos[i] for i in is_])
        filas.append({"imagen": img, "ajuste_local": aplicado, "motivo": motivo, "parches_T": len(t), "parches_S": len(s),
                      "anotadas_T": len(at), "anotadas_S": len(as_)})
    return p, pd.DataFrame(filas)


def descriptores_imagen(df, r, props):
    imgs = df["imagen"].to_numpy()
    filas = []
    for img, (par, info, m) in props.items():
        g = df.iloc[m]
        p = np.asarray(r["prob_region"], float)[m]
        filas.append({
            "imagen": img, "paciente": extraer_paciente(img), "n_celulas": len(m),
            "log_a_ref": float(np.log(g["_a_ref"].iloc[0])) if "_a_ref" in g else np.nan,
            "log_d_ref": float(np.log(g["_d_ref"].iloc[0])) if "_d_ref" in g else np.nan,
            "h_ref": float(g["_h_ref"].iloc[0]) if "_h_ref" in g else np.nan,
            "frac_tumor": float((p >= 0.5).mean()),
            "indice_anidamiento": float(np.nanmean(np.asarray(r["indice"], float)[m])),
            "frac_linfoide": float(np.asarray(r["linfoide"], bool)[m].mean()),
            "frac_dab": float(np.asarray(r["dab_positiva"], bool)[m].mean()),
            "variante": info.get("variante", 0),
            "confianza": float(np.mean(np.abs(2 * p - 1))),
            "parches_T": info.get("parches_T", 0), "parches_S": info.get("parches_S", 0),
            "motivo_T": info.get(f"motivo_{CLASE_TUMOR}", ""), "motivo_S": info.get(f"motivo_{CLASE_ESTROMA}", ""),
        })
    return pd.DataFrame(filas)


def numero_a_seleccionar(n_imagenes, pct=None, minimo=None, maximo=None):
    pct = SELECCION_PCT if pct is None else pct
    minimo = SELECCION_MIN if minimo is None else minimo
    k = max(int(np.ceil(pct * n_imagenes)), minimo)
    if maximo:
        k = min(k, maximo)
    return min(k, n_imagenes)


def seleccionar_imagenes(desc, n_sel, incluir=(), excluir=(), semilla=0):
    from sklearn.cluster import KMeans
    d = desc.copy().reset_index(drop=True)
    d["calidad"] = (0.5 * d["confianza"] + 0.25 * np.minimum(d["parches_T"], PROP_MAX_PARCHES) / PROP_MAX_PARCHES
                    + 0.25 * np.minimum(d["parches_S"], PROP_MAX_PARCHES) / PROP_MAX_PARCHES).round(3)
    def _z(x):
        x = np.asarray(x, float); m = np.nanmedian(x)
        sd = np.nanmedian(np.abs(x - m)) * 1.4826
        if not sd > 1e-6:
            sd = np.nanstd(x)
        return (x - m) / (sd + 1e-9) if sd > 1e-6 else np.zeros(len(x))
    Z = np.column_stack([_z(d[c]) for c in SELECCION_COLS])
    Z = np.clip(np.nan_to_num(Z), -3, 3)
    incl = d["imagen"].isin(set(incluir)).to_numpy()
    excl = d["imagen"].isin(set(excluir)).to_numpy()
    base_ok = (d["n_celulas"] >= SELECCION_MIN_CELULAS).to_numpy() & ~excl
    for minp in (PROP_MIN_PARCHES_OK, 2, 1):
        eleg = base_ok & (d["parches_T"] >= minp).to_numpy() & (d["parches_S"] >= minp).to_numpy()
        if eleg.sum() + incl.sum() >= n_sel:
            break
    d["elegible"] = eleg | incl
    d["seleccionada"] = incl.copy()
    d["grupo"] = -1
    d["motivo"] = np.where(incl, "incluida por ti", "")
    libres = n_sel - int(incl.sum())
    pool = np.where(eleg & ~incl)[0]
    if libres > 0 and len(pool):
        k = min(libres, len(pool))
        grp = KMeans(k, n_init=10, random_state=semilla).fit_predict(Z[pool]) if k > 1 else np.zeros(len(pool), int)
        d.loc[pool, "grupo"] = grp
        usados = set(d.loc[d["seleccionada"], "paciente"])
        tam = pd.Series(grp).value_counts()
        for gi in tam.index:
            miembros = pool[grp == gi]
            miembros = miembros[np.argsort(-d.loc[miembros, "calidad"].to_numpy())]
            nuevos = [i for i in miembros if d.at[i, "paciente"] not in usados]
            elegido = nuevos[0] if nuevos else miembros[0]
            d.at[elegido, "seleccionada"] = True
            d.at[elegido, "motivo"] = f"mejor calidad del grupo {gi} ({len(miembros)} imagenes parecidas)"
            usados.add(d.at[elegido, "paciente"])
        faltan = n_sel - int(d["seleccionada"].sum())
        if faltan > 0:
            resto = [i for i in pool[np.argsort(-d.loc[pool, "calidad"].to_numpy())] if not d.at[i, "seleccionada"]]
            resto = [i for i in resto if d.at[i, "paciente"] not in usados] + \
                    [i for i in resto if d.at[i, "paciente"] in usados]
            for i in resto[:faltan]:
                d.at[i, "seleccionada"] = True
                d.at[i, "motivo"] = "relleno por calidad"
    for i in range(len(d)):
        if d.at[i, "seleccionada"] or d.at[i, "motivo"]:
            continue
        if excl[i]:
            d.at[i, "motivo"] = "excluida por ti"
        elif d.at[i, "n_celulas"] < SELECCION_MIN_CELULAS:
            d.at[i, "motivo"] = "pocas celulas"
        elif not d.at[i, "elegible"]:
            d.at[i, "motivo"] = "no elegible: " + "; ".join(
                x for x in (d.at[i, "motivo_T"], d.at[i, "motivo_S"]) if x)
        else:
            d.at[i, "motivo"] = "representada por otra imagen de su grupo"
    sel = d["seleccionada"].to_numpy()
    if sel.any():
        D = np.sqrt(((Z[:, None, :] - Z[None, sel, :]) ** 2).sum(-1)).min(1)
        d["distancia_a_seleccion"] = D.round(2)
        ref = np.median(D[~sel]) if (~sel).any() else 0.0
        d["atipica"] = (~sel) & (D > max(2.5 * ref, 2.0))
    else:
        d["distancia_a_seleccion"] = np.nan
        d["atipica"] = False
    d["usar"] = d["seleccionada"].astype(int)
    return d


def submuestrear_etiquetas(df, maximo=800, semilla=0):
    if not maximo or maximo <= 0 or "label" not in df.columns:
        return df["label"].copy()
    rng = np.random.default_rng(semilla)
    lab = df["label"].copy()
    corr = pd.to_numeric(df.get("es_correccion", pd.Series(0, index=df.index)), errors="coerce").fillna(0) > 0
    ok = lab.isin(ETIQUETAS_VALIDAS) & ~corr
    for (img, cl), g in df[ok].groupby(["imagen", "label"]):
        if len(g) <= maximo:
            continue
        ii = g.index.to_numpy()
        xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
        lado = np.sqrt((np.ptp(xy[:, 0]) * np.ptp(xy[:, 1]) + 1.0) / maximo)
        celda = (xy // max(lado, 1e-6)).astype(np.int64)
        clave = celda[:, 0] * 1_000_003 + celda[:, 1]
        o = rng.permutation(len(ii))
        _, prim = np.unique(clave[o], return_index=True)
        sel = ii[o][prim]
        if len(sel) < maximo:
            resto = np.setdiff1d(ii, sel)
            sel = np.r_[sel, rng.choice(resto, maximo - len(sel), replace=False)]
        quitar = np.setdiff1d(ii, sel[:maximo])
        lab.loc[quitar] = np.nan
    return lab


SEMILLA_COLS = ("v_log_area_s3", "v_log_area_s6", "v_grande_s3", "v_grande_s6",
                "a_cobertura_grandes", "a_nido_log_tam")
SEMILLA_EST_GRANDE_MAX = 0.22
SEMILLA_EST_LOGAREA_MAX = 0.38
SEMILLA_TUM_GRANDE_MIN = 0.50
SEMILLA_TUM_LOGAREA_MIN = 0.60
SEMILLA_TUM_GRANDE_MIN_VARIANTE = 0.30
SEMILLA_FRAC_ESTROMA_MIN = 0.06
SEMILLA_FRAC_TUMOR_MIN = 0.03
SEMILLA_PESO_VARIANTE = 0.5


def _z_img(x):
    x = np.asarray(x, float)
    m = np.nanmedian(x)
    sd = np.nanmedian(np.abs(x - m)) * 1.4826
    if not sd > 1e-6:
        sd = np.nanstd(x) + 1e-9
    return np.clip(np.nan_to_num((x - m) / sd), -5, 5)


def prediccion_semilla(df, marcador=None, variante=None):
    marcador = tipo_marcador(marcador, df)
    modo_var = VARIANTE_MODO if variante is None else variante
    n = len(df)
    faltan = [c for c in SEMILLA_COLS if c not in df.columns]
    if faltan:
        raise ValueError(f"faltan features para la semilla: {faltan} (corre 02 de MV10+)")
    p = np.full(n, 0.5); pT = np.zeros(n, bool); pS = np.zeros(n, bool)
    linf = mascara_linfoide(df)
    filas, motivos = [], {}
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        g = df.iloc[m]
        lf = linf[m]
        A = np.mean([_z_img(g[c]) for c in SEMILLA_COLS], axis=0)
        As = _suavizar(g, np.where(lf, np.min(A), A), 2.0)
        t, D, _ = _umbral_mezcla(As, 0.0, 0.0)
        pa = _sigmoid((As - t) / (0.25 * (np.std(As) + 1e-9)))
        pv, activa, info = variante_celula_pequena(g) if modo_var != "nunca" else (None, False, {})
        forz = VARIANTE_FORZAR.get(str(img))
        usar_v = (forz == "variante") or (forz != "principal" and (modo_var == "siempre" or activa))
        if usar_v and pv is not None and np.isfinite(pv).any():
            pa = _sigmoid((1 - SEMILLA_PESO_VARIANTE) * _logit(pa) + SEMILLA_PESO_VARIANTE * _logit(np.nan_to_num(pv, nan=0.5)))
        p[m] = pa
        sm = lambda x: _suavizar(g, np.asarray(x, float), PROP_SUAVIZADO)
        gs, la = sm(g["v_grande_s6"]), sm(g["v_log_area_s6"])
        s_ok = (gs <= SEMILLA_EST_GRANDE_MAX) & (la <= SEMILLA_EST_LOGAREA_MAX)
        t_ok = (gs >= SEMILLA_TUM_GRANDE_MIN_VARIANTE) if usar_v else \
            ((gs >= SEMILLA_TUM_GRANDE_MIN) & (la >= SEMILLA_TUM_LOGAREA_MIN))
        fs, ft = float(s_ok.mean()), float(t_ok.mean())
        if fs < SEMILLA_FRAC_ESTROMA_MIN:
            s_ok[:] = False
            motivos[(img, "S")] = f"sin estroma claro ({100 * fs:.0f}% con nucleos pequenos alrededor): dibuja tu 2-3 ROIs Stroma si hay"
        if ft < SEMILLA_FRAC_TUMOR_MIN:
            t_ok[:] = False
            motivos[(img, "T")] = f"sin tumor claro ({100 * ft:.0f}% con nucleos grandes alrededor): dibuja tu 2-3 ROIs Tumor si hay"
        pT[m], pS[m] = t_ok, s_ok
        filas.append({"imagen": img, "modelo_aplicado": "variante celula pequena" if usar_v else "principal",
                      "motivo": "semilla", "separacion_D": round(float(D), 2), "frac_aspecto_estroma": round(fs, 3),
                      "frac_aspecto_tumor": round(ft, 3), **{k: v for k, v in info.items() if k != "separacion_D"}})
    p = np.where(linf, _sigmoid(_logit(p) - LINFOIDE_EMPUJE_LOGIT), p)
    I = features_etapa2(df, p)["a2_indice_anidamiento"].to_numpy()
    _, dpos = dab_inmune(df, marcador)
    return {"p1": p, "prob_modelo": p, "prob_region": p, "indice": I, "linfoide": linf, "dab_positiva": dpos,
            "diag_variante": pd.DataFrame(filas), "permitir_T": pT, "permitir_S": pS, "motivo_semilla": motivos}


from scipy import ndimage as _ndi

PERFIL_HABILITADO = True
P1, P2, P3, P4 = ("P1_nidos_cohesivos", "P2_nidos_pequenos_cordones",
                  "P3_solido_mixto", "P4_celulas_pequenas_dispersas")
P5 = "P5_celulas_grandes_dispersas"
PERFILES = (P1, P2, P3, P4, P5)
PERFIL_INDETERMINADO = "indeterminado"
PERFIL_CODIGO = {P1: 1, P2: 2, P3: 3, P4: 4, P5: 5, PERFIL_INDETERMINADO: 0}
PERFIL_DESCRIPCION = {
    P1: "nidos cohesivos de celulas medianas-grandes, estroma separado (linfocitos dentro de nidos)",
    P2: "nidos pequenos-medianos, cordones o hilos, separados por estroma",
    P3: "celulas medianas-grandes en lamina continua mezcladas con estroma",
    P4: "celulas tumorales pequenas dispersas / en hilos entre el estroma",
    P5: "celulas tumorales grandes aisladas o en grupos muy pequenos (discohesivas) en estroma",
}
PERFIL_CONFIG = {
    P1: {"infiltrantes": "nido+periferia", "candidatas": "todas", "nido_min_celulas": 12, "periferia_banda": 1.0},
    P2: {"infiltrantes": "nido+periferia", "candidatas": "todas", "nido_min_celulas": 5, "periferia_banda": 0.75},
    P3: {"infiltrantes": "nido", "candidatas": "linfoides", "nido_min_celulas": 30, "periferia_banda": 0.0},
    P4: {"infiltrantes": "no", "candidatas": "linfoides", "nido_min_celulas": 30, "periferia_banda": 0.0},
    P5: {"infiltrantes": "no", "candidatas": "linfoides", "nido_min_celulas": 30, "periferia_banda": 0.0},
}
NIDO_GEO_CONFIG_DEFECTO = {"infiltrantes": "nido+periferia", "candidatas": "todas",
                           "nido_min_celulas": 12, "periferia_banda": 0.75}
PERFIL_FORZAR = {}

PERFIL_DESCRIPTORES = {
    "frac_tumor": 0.08,
    "log_t_vs_s": 0.10,
    "t_iqr_log_area": 0.08,
    "t_espaciado": 0.15,
    "homofilia": 0.02,
    "mezcla": 0.03,
    "frac_nido_grande": 0.10,
    "frac_aisladas": 0.03,
    "log_tam_nido": 0.40,
    "elong_nidos": 0.05,
    "frac_interior": 0.04,
    "t_nematico": 0.04,
    "t_circ": 0.02,
    "frac_grandes_t": 0.05,
    "densidad": 0.006,
}
PERFIL_MIN_TUMOR = 30
PERFIL_K_VECINOS = 3
PERFIL_PESO_VECINOS = 0.65
PERFIL_AFIN_CERCA = 0.60
PERFIL_AFIN_LEJOS = 0.90
PERFIL_PESO_ESPECIALISTA = 0.7
PERFIL_PESO_PROPIO = 5.0
PERFIL_MIN_CELULAS_ETIQ = 60
PERFIL_ESPECIALISTA_ETAPA2 = True


def normalizar_perfil(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return None
    t = str(v).strip().lower()
    if not t or t in ("nan", "none"):
        return None
    for p in PERFILES:
        k = p.split("_")[0].lower()
        if t == k or t == k[1:] or t.startswith(k + "_") or t.startswith(k + " ") or t == p.lower():
            return p
    claves = {P1: "cohesiv", P2: "cordon", P3: "mixto", P5: "grandes_disp", P4: "dispers"}
    for p, k in claves.items():
        if k in t.replace(" ", "_"):
            return p
    return None


def _rampa(x, lo, hi):
    return float(np.clip((x - lo) / (hi - lo), 0.0, 1.0)) if np.isfinite(x) else 0.0


def descriptores_perfil(g, es_t):
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    a = np.clip(pd.to_numeric(g["c_area_rel"], errors="coerce").to_numpy(float), 1e-3, None)
    d_ref = float(g["_d_ref"].iloc[0]) if "_d_ref" in g else escala_referencia(g["area"])[1]
    es_t = np.asarray(es_t, bool)
    T = np.where(es_t)[0]; S = np.where(~es_t)[0]
    out = {k: np.nan for k in PERFIL_DESCRIPTORES}
    out["n_tumor"] = int(len(T))
    if len(T) < PERFIL_MIN_TUMOR or len(g) < 50:
        return out
    la = np.log(a)
    out["frac_tumor"] = float(es_t.mean())
    out["log_t_vs_s"] = float(np.median(la[T]) - (np.median(la[S]) if len(S) >= 10 else 0.0))
    out["t_iqr_log_area"] = float(np.subtract(*np.percentile(la[T], [75, 25])))
    dd, _ = cKDTree(xy[T]).query(xy[T], k=2)
    s = float(np.median(dd[:, 1]))
    out["t_espaciado"] = s / d_ref
    _, nn = cKDTree(xy).query(xy, k=min(9, len(xy)))
    nn = nn[:, 1:]
    out["homofilia"] = float(es_t[nn[T]].mean())
    out["mezcla"] = float((es_t[nn[S]].mean(1) >= 0.5).mean()) if len(S) else 0.0
    from scipy.sparse.csgraph import connected_components
    pr = cKDTree(xy[T]).query_pairs(1.8 * s, output_type="ndarray")
    A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(T), len(T)))
    _, lab = connected_components(A, directed=False)
    tam = np.bincount(lab); tc_ = tam[lab]
    out["frac_nido_grande"] = float((tc_ >= 40).mean())
    out["frac_aisladas"] = float((tc_ < 4).mean())
    out["log_tam_nido"] = float(np.log(np.median(tc_)))
    el, w = [], []
    for k in np.where(tam >= 6)[0]:
        P = xy[T][lab == k]
        ev = np.linalg.eigvalsh(np.cov(P.T))
        el.append(1 - np.sqrt(max(ev[0], 0) / max(ev[1], 1e-9))); w.append(tam[k])
    out["elong_nidos"] = float(np.average(el, weights=w)) if el else 0.0
    i, j, _ = _pares(xy[T], 2.5 * s)
    sec = ((np.arctan2(xy[T][j, 1] - xy[T][i, 1], xy[T][j, 0] - xy[T][i, 0]) + np.pi) / (np.pi / 4)).astype(int) % 8
    oc = np.zeros((len(T), 8), bool); oc[i, sec] = True
    out["frac_interior"] = float((oc.sum(1) >= 7).mean())
    out["t_nematico"] = float(g["v_nematico_s3"].to_numpy(float)[T].mean()) if "v_nematico_s3" in g else 0.0
    out["t_circ"] = float(np.median(g["c_circularity"].to_numpy(float)[T])) if "c_circularity" in g else 0.0
    out["frac_grandes_t"] = float((a[T] >= FACTOR_GRANDE).mean())
    out["densidad"] = float(np.median(g["v_densidad_s3"].to_numpy(float))) if "v_densidad_s3" in g else 0.0
    return out


def tabla_descriptores_perfil(df, p_tumor):
    es_t = (np.asarray(p_tumor, float) >= 0.5) & ~mascara_linfoide(df)
    imgs = df["imagen"].to_numpy()
    filas = []
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        filas.append({"imagen": img, "paciente": extraer_paciente(img),
                      **descriptores_perfil(df.iloc[m], es_t[m])})
    return pd.DataFrame(filas)


def puntajes_perfil_reglas(d):
    g = lambda k: float(d.get(k, np.nan)) if d.get(k, None) is not None else np.nan
    grande = _rampa(g("log_t_vs_s"), 0.45, 0.75)
    lamina = _rampa(g("log_tam_nido"), 4.8, 5.8) * _rampa(g("frac_tumor"), 0.60, 0.80)
    nidos_def = _rampa(g("frac_nido_grande"), 0.30, 0.60) * (1 - _rampa(g("mezcla"), 0.08, 0.15))
    denso_mezcl = _rampa(g("frac_tumor"), 0.55, 0.70) * (1 - lamina)
    pequeno = 1 - grande
    s = {P1: grande * (1 - lamina) * (0.3 + 0.7 * nidos_def),
         P2: pequeno * (1 - lamina) * (1 - denso_mezcl),
         P3: lamina,
         P4: pequeno * denso_mezcl}
    v = np.array([s[p] + 0.02 if p in s else 0.0 for p in PERFILES])
    return dict(zip(PERFILES, v / v.sum()))


class ClasificadorPerfil:

    def fit(self, D, perfiles):
        self.cols = list(PERFIL_DESCRIPTORES)
        X = D[self.cols].to_numpy(float)
        ok = np.isfinite(X).all(1) & pd.Series(perfiles).isin(PERFILES).to_numpy()
        X = X[ok]
        self.imagenes = D["imagen"].to_numpy()[ok]
        self.pacientes = np.array([extraer_paciente(i) for i in self.imagenes])
        self.perfiles = np.asarray(perfiles, object)[ok]
        self.centro = np.median(X, 0) if len(X) else np.zeros(len(self.cols))
        sd = X.std(0) if len(X) > 1 else np.zeros(len(self.cols))
        self.escala = np.maximum(sd, np.array([PERFIL_DESCRIPTORES[c] for c in self.cols]))
        self.Z = (X - self.centro) / self.escala
        dt = []
        for k in range(len(self.Z)):
            o = self.pacientes != self.pacientes[k]
            if o.any():
                dt.append(np.sqrt(((self.Z[o] - self.Z[k]) ** 2).mean(1)).min())
        self.d_tipica = float(np.median(dt)) if dt else 1.0
        return self

    def predecir(self, D):
        filas = []
        for _, r in D.iterrows():
            x = r.reindex(self.cols).to_numpy(float)
            base = {"imagen": r["imagen"]}
            if not np.isfinite(x).all():
                filas.append({**base, "perfil": PERFIL_INDETERMINADO, "confianza": np.nan,
                              "perfil_reglas": "", "perfil_vecinos": "", "imagen_afin": "",
                              "distancia_afin": np.nan, "atipica": True})
                continue
            pr = puntajes_perfil_reglas(r)
            pv = dict.fromkeys(PERFILES, 0.0)
            afin, dmin, atip, rel = "", np.nan, True, np.nan
            if len(self.Z):
                z = (x - self.centro) / self.escala
                d = np.sqrt(((self.Z - z) ** 2).mean(1))
                o = np.argsort(d)[:min(PERFIL_K_VECINOS, len(d))]
                for k in o:
                    pv[self.perfiles[k]] += 1.0 / (d[k] + 0.05)
                tot = sum(pv.values()); pv = {k: v / tot for k, v in pv.items()}
                afin, dmin = self.imagenes[o[0]], float(d[o[0]])
                rel = dmin / max(self.d_tipica, 0.25)
                atip = rel >= PERFIL_AFIN_LEJOS
            wv = 0.0 if not len(self.Z) else PERFIL_PESO_VECINOS * float(np.clip(
                (PERFIL_AFIN_LEJOS - rel) / (PERFIL_AFIN_LEJOS - PERFIL_AFIN_CERCA), 0.0, 1.0))
            prob = {p: wv * pv[p] + (1 - wv) * pr[p] for p in PERFILES}
            mejor = max(prob, key=prob.get)
            filas.append({**base, "perfil": mejor, "confianza": round(prob[mejor], 3),
                          "perfil_reglas": max(pr, key=pr.get),
                          "perfil_vecinos": max(pv, key=pv.get) if len(self.Z) else "",
                          "imagen_afin": afin, "distancia_afin": round(dmin, 3) if np.isfinite(dmin) else np.nan,
                          "distancia_relativa": round(rel, 3) if len(self.Z) else np.nan,
                          "peso_vecinos": round(wv, 3), "atipica": bool(atip),
                          **{f"prob_{p.split('_')[0]}": round(prob[p], 3) for p in PERFILES}})
        return pd.DataFrame(filas)


def asignar_perfiles(bundle, df, p1, forzar=None):
    D = tabla_descriptores_perfil(df, p1)
    clf = bundle["perfiles"]["clasificador"]
    R = clf.predecir(D)
    forz = perfiles_por_nombre(D["imagen"])
    forz.update(PERFIL_FORZAR); forz.update(forzar or {})
    R["origen_perfil"] = "automatico (v1)"
    for img, v in forz.items():
        pn = normalizar_perfil(v)
        if pn and (R["imagen"] == img).any():
            R.loc[R["imagen"] == img, ["perfil", "confianza"]] = [pn, 1.0]
            et = ("prefijo del nombre" if img not in (forzar or {}) and img not in PERFIL_FORZAR
                  else "tu perfil (CSV o entrenamiento)")
            R.loc[R["imagen"] == img, ["perfil_reglas", "origen_perfil"]] = [et, et]
    R = aplicar_modo_perfil(R)
    return R.merge(D, on="imagen", how="left")


PERFIL_V2_HABILITADO = True
MODO_PERFIL = "imagen"
PERFIL_POR_PACIENTE = False
PERFIL_MIXTO_CONF_PROPIA = 0.85
PERFIL_MIXTO_MARGEN_PROPIO = 0.40
PERFIL_MIXTO_EMPATE = 0.05
PERFIL_MIXTO_DEBIL = 0.20
PERFIL_V2_FEATS = {
    "t_frac": 0.05, "t_area_rel": 0.25, "t_area_p90_rel": 0.4, "t_log_nido_pond": 0.5,
    "t_frac_nido_grande": 0.08, "t_frac_nido_chico": 0.08, "t_nidos_por_100": 1.0,
    "t_borde": 0.08, "t_cobertura": 0.08, "t_cohesion": 0.05,
}
PERFIL_V2_EXCLUIR_PACIENTES = set()
PERFIL_V2_VERSION = "v2.1"
PERFIL_V2_ENLACES = (1.6, 1.8, 2.0, 2.2)
REF_PERFIL_TUMORAL = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "referencias_perfil_tumoral.csv")


def descriptores_perfil_tumoral(g, es_t):
    from scipy.sparse.csgraph import connected_components
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    a = pd.to_numeric(g["area"], errors="coerce").to_numpy(float)
    ok = np.isfinite(a) & (a > 0)
    F = {k: np.nan for k in PERFIL_V2_FEATS}
    F["n_tumor"] = int((np.asarray(es_t, bool) & ok).sum())
    if ok.sum() < 50:
        return F
    aref = float(np.median(np.sort(a[ok])[:max(5, int(0.3 * ok.sum()))]))
    dref = 2 * np.sqrt(aref / np.pi)
    T = np.asarray(es_t, bool) & ok
    F["t_frac"] = float(T.sum() / ok.sum())
    if T.sum() < PERFIL_MIN_TUMOR:
        return F
    F["t_area_rel"] = float(np.median(a[T]) / aref)
    F["t_area_p90_rel"] = float(np.percentile(a[T], 90) / aref)
    xt = xy[T]
    dt, _ = cKDTree(xt).query(xt, k=2)
    s = float(np.median(dt[:, 1]))
    arbol = cKDTree(xt)
    acum = {"t_log_nido_pond": [], "t_frac_nido_grande": [], "t_frac_nido_chico": [], "t_nidos_por_100": []}
    for f_enl in PERFIL_V2_ENLACES:
        pr = arbol.query_pairs(f_enl * s, output_type="ndarray")
        A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(xt),) * 2)
        _, lab = connected_components(A, directed=False)
        sz = np.bincount(lab); t = sz[lab]
        acum["t_log_nido_pond"].append(np.log(np.average(sz, weights=sz)))
        acum["t_frac_nido_grande"].append((t >= 100).mean())
        acum["t_frac_nido_chico"].append((t <= 10).mean())
        acum["t_nidos_por_100"].append(100 * (sz >= 4).sum() / len(xt))
    for k_, v_ in acum.items():
        F[k_] = float(np.mean(v_))
    k = min(9, len(xy))
    _, nn = cKDTree(xy[ok]).query(xt, k=k)
    fr = T[ok][nn[:, 1:]].mean(1)
    F["t_cohesion"] = float(fr.mean()); F["t_borde"] = float((fr < 0.67).mean())
    b = 4 * dref
    ix = (xy[ok, 0] // b).astype(np.int64); iy = (xy[ok, 1] // b).astype(np.int64)
    F["t_cobertura"] = float(len(set(zip(ix[T[ok]], iy[T[ok]]))) / max(len(set(zip(ix, iy))), 1))
    return F


def tabla_descriptores_perfil_tumoral(df, clase):
    es_t = np.asarray(clase, object) == CLASE_TUMOR
    imgs = df["imagen"].to_numpy()
    filas = []
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        filas.append({"imagen": img, "paciente": extraer_paciente(img),
                      **descriptores_perfil_tumoral(df.iloc[m], es_t[m])})
    return pd.DataFrame(filas)


def puntajes_perfil_reglas_v2(d):
    g = lambda k: float(d.get(k, np.nan)) if d.get(k, None) is not None else np.nan
    p90 = g("t_area_p90_rel")
    grande = _rampa(p90, 6.0, 7.0)
    pequena = 1 - _rampa(p90, 4.6, 5.4)
    parches = max(_rampa(g("t_frac_nido_grande"), 0.70, 0.85),
                  _rampa(g("t_cobertura"), 0.50, 0.56) * _rampa(g("t_cohesion"), 0.68, 0.74))
    lamina = _rampa(g("t_frac"), 0.38, 0.46) * parches
    grupos_peq = _rampa(g("t_frac_nido_grande"), 0.30, 0.45) * (1 - _rampa(p90, 5.6, 6.2))
    p4 = max(pequena, grupos_peq)
    s = {P1: (1 - lamina) * grande, P2: (1 - lamina) * (1 - grande) * (1 - p4),
         P3: lamina, P4: (1 - lamina) * (1 - grande) * p4}
    v = np.array([s[p] + 0.02 if p in s else 0.0 for p in PERFILES])
    return dict(zip(PERFILES, v / v.sum()))


def _clave_imagen(nombre):
    n = _os.path.basename(str(nombre)).lower()
    n = re.sub(r"^(?:norm_)?p[0-5]_", "", n)
    return _os.path.splitext(n)[0]


def referencias_perfil_tumoral():
    if not _os.path.exists(REF_PERFIL_TUMORAL):
        return pd.DataFrame(columns=["imagen", "paciente", "perfil", *PERFIL_V2_FEATS])
    R = pd.read_csv(REF_PERFIL_TUMORAL, encoding="utf-8-sig")
    R["perfil"] = R["perfil"].map(normalizar_perfil)
    return R[R["perfil"].isin(PERFILES)].reset_index(drop=True)


class ClasificadorPerfilV2:
    version = "v2"

    def fit(self, D=None, perfiles=None, incluir_paquete=True):
        self.cols = list(PERFIL_V2_FEATS)
        self.desc_version = PERFIL_V2_VERSION
        partes = []
        if D is not None and len(D):
            X = D[["imagen", *self.cols]].copy()
            X["paciente"] = D["imagen"].map(extraer_paciente)
            X["perfil"] = [normalizar_perfil(p) for p in perfiles]
            X["origen"] = "entrenamiento"
            partes.append(X)
        if incluir_paquete:
            Rp = referencias_perfil_tumoral()
            if partes:
                con_perfil = partes[0][partes[0]["perfil"].isin(PERFILES)]
                ya = {_clave_imagen(i) for i in con_perfil["imagen"]}
                Rp = Rp[~Rp["imagen"].map(_clave_imagen).isin(ya)]
            Rp = Rp.assign(origen="paquete")
            partes.append(Rp[["imagen", "paciente", "perfil", "origen", *self.cols]])
        R = pd.concat(partes, ignore_index=True) if partes else pd.DataFrame(columns=["imagen", "perfil", *self.cols])
        R = R[R["perfil"].isin(PERFILES)]
        R = R[np.isfinite(R[self.cols].to_numpy(float)).all(1)].reset_index(drop=True)
        self.ref = R
        X = R[self.cols].to_numpy(float)
        self.centro = np.median(X, 0) if len(X) else np.zeros(len(self.cols))
        sd = X.std(0) if len(X) > 1 else np.zeros(len(self.cols))
        self.escala = np.maximum(sd, np.array([PERFIL_V2_FEATS[c] for c in self.cols]))
        self.Z = (X - self.centro) / self.escala
        self.imagenes = R["imagen"].to_numpy(); self.perfiles = R["perfil"].to_numpy()
        self.pacientes = R["paciente"].astype(str).to_numpy()
        dt = []
        for k in range(len(self.Z)):
            o = self.pacientes != self.pacientes[k]
            if o.any():
                dt.append(np.sqrt(((self.Z[o] - self.Z[k]) ** 2).mean(1)).min())
        self.d_tipica = float(np.median(dt)) if dt else 1.0
        return self

    def resumen(self):
        return self.ref.groupby(["origen", "perfil"]).size().to_dict() if len(self.ref) else {}

    def predecir(self, D):
        filas = []
        for _, r in D.iterrows():
            x = r.reindex(self.cols).to_numpy(float)
            base = {"imagen": r["imagen"]}
            if not np.isfinite(x).all():
                filas.append({**base, "perfil": PERFIL_INDETERMINADO, "confianza": np.nan, "perfil_reglas": "",
                              "perfil_vecinos": "", "imagen_afin": "", "distancia_relativa": np.nan,
                              "peso_vecinos": np.nan, "atipica": True})
                continue
            pr = puntajes_perfil_reglas_v2(r)
            pv = dict.fromkeys(PERFILES, 0.0); afin, rel = "", np.nan
            if len(self.Z):
                z = (x - self.centro) / self.escala
                d = np.sqrt(((self.Z - z) ** 2).mean(1))
                propio = np.array([_clave_imagen(i) == _clave_imagen(r["imagen"]) for i in self.imagenes])
                if PERFIL_V2_EXCLUIR_PACIENTES:
                    propio |= np.isin(self.pacientes, list(PERFIL_V2_EXCLUIR_PACIENTES))
                d = np.where(propio, np.inf, d)
                o = [k for k in np.argsort(d)[:PERFIL_K_VECINOS] if np.isfinite(d[k])]
                for k in o:
                    pv[self.perfiles[k]] += 1.0 / (d[k] + 0.05)
                tot = sum(pv.values()) or 1.0
                pv = {k: v / tot for k, v in pv.items()}
                if o:
                    afin = self.imagenes[o[0]]; rel = float(d[o[0]]) / max(self.d_tipica, 0.25)
            wv = 0.0 if not np.isfinite(rel) else PERFIL_PESO_VECINOS * float(np.clip(
                (PERFIL_AFIN_LEJOS - rel) / (PERFIL_AFIN_LEJOS - PERFIL_AFIN_CERCA), 0.0, 1.0))
            wv = max(wv, 0.35) if np.isfinite(rel) else 0.0
            prob = {p: wv * pv[p] + (1 - wv) * pr[p] for p in PERFILES}
            mejor = max(prob, key=prob.get)
            filas.append({**base, "perfil": mejor, "confianza": round(prob[mejor], 3),
                          "perfil_reglas": max(pr, key=pr.get),
                          "perfil_vecinos": max(pv, key=pv.get) if len(self.Z) else "",
                          "imagen_afin": afin, "distancia_relativa": round(rel, 3) if np.isfinite(rel) else np.nan,
                          "peso_vecinos": round(wv, 3), "atipica": bool(np.isfinite(rel) and rel >= PERFIL_AFIN_LEJOS),
                          **{f"prob_{p.split('_')[0]}": round(prob[p], 3) for p in PERFILES}})
        return pd.DataFrame(filas)


_CLF_V2_PAQUETE = None


def clasificador_perfil_v2(bundle):
    global _CLF_V2_PAQUETE
    c = (bundle.get("perfiles") or {}).get("clasificador_v2")
    if c is not None and getattr(c, "desc_version", "") == PERFIL_V2_VERSION:
        return c
    if c is not None and not getattr(clasificador_perfil_v2, "_avisado", False):
        print(f"[perfil] El perfilador del modelo es de otra version ({getattr(c, 'desc_version', 'v2.0')}): "
              f"uso las referencias del paquete. Reentrena con el 03 para usar tambien tu cohorte de entrenamiento.")
        clasificador_perfil_v2._avisado = True
    if _CLF_V2_PAQUETE is None:
        _CLF_V2_PAQUETE = ClasificadorPerfilV2().fit(None, None)
    return _CLF_V2_PAQUETE if len(_CLF_V2_PAQUETE.ref) else None


PERFIL_HIBRIDO_HABILITADO = True
PERFIL_HIBRIDO_VERSION = "v2.3"
PERFIL_LIBRE_COLS = ["l_dens", "l_nn_grandes", "l_lamina_grandes"]
PERFIL_LIBRE_K = 7
REF_PERFIL_LIBRE = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "referencias_perfil_libre.csv")


def descriptores_libres(g):
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse import coo_matrix
    from scipy.spatial import cKDTree as _KD
    F = {"l_dens": np.nan, "l_nn_grandes": np.nan, "l_lamina_grandes": np.nan,
         "l_frac_grandes": np.nan, "l_area_p90": np.nan, "l_aisl_grandes": np.nan}
    a = pd.to_numeric(g["area"], errors="coerce").to_numpy(float)
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    ok = np.isfinite(a) & (a > 0) & np.isfinite(xy).all(1)
    if ok.sum() < 200:
        return F
    a, xy = a[ok], xy[ok]
    aref = float(np.median(np.sort(a)[:max(5, int(0.3 * len(a)))]))
    L = np.sqrt(aref)
    ar = a / aref
    c = 6 * L
    celdas = pd.Series(1, index=pd.MultiIndex.from_arrays(np.floor(xy / c).astype(int).T)).groupby(level=[0, 1]).size()
    F["l_dens"] = len(a) / (len(celdas) * c * c) * aref * 100
    big = ar >= 2.5
    F["l_frac_grandes"] = float(big.mean()); F["l_area_p90"] = float(np.percentile(ar, 90))
    if big.sum() > 10:
        _, nn8 = _KD(xy).query(xy, k=min(9, len(xy)))
        F["l_aisl_grandes"] = float((big[nn8[big][:, 1:]].mean(1) <= 1 / 8 + 1e-9).mean())
    xb = xy[big]
    if len(xb) > 10:
        d, _ = _KD(xb).query(xb, k=2)
        F["l_nn_grandes"] = float(np.median(d[:, 1]) / L)
        pares = _KD(xb).query_pairs(5.5 * L, output_type="ndarray")
        if len(pares):
            m = coo_matrix((np.ones(len(pares)), (pares[:, 0], pares[:, 1])), shape=(len(xb), len(xb)))
            lab = connected_components(m, directed=False)[1]
            F["l_lamina_grandes"] = float(np.bincount(lab).max() / len(xb))
        else:
            F["l_lamina_grandes"] = 1.0 / len(xb)
    return F


def tabla_descriptores_libres(df):
    filas = []
    imgs = df["imagen"].astype(str).to_numpy()
    for img in pd.unique(imgs):
        filas.append({"imagen": img, **descriptores_libres(df.iloc[np.where(imgs == img)[0]])})
    return pd.DataFrame(filas)


def referencias_perfil_libre(clf=None):
    partes = []
    R0 = getattr(clf, "ref_libre", None) if clf is not None else None
    if R0 is not None and len(R0):
        partes.append(R0.assign(origen="entrenamiento"))
    if _os.path.exists(REF_PERFIL_LIBRE):
        Rp = pd.read_csv(REF_PERFIL_LIBRE, encoding="utf-8-sig")
        if partes:
            ya = {_clave_imagen(i) for i in partes[0]["imagen"]}
            Rp = Rp[~Rp["imagen"].map(_clave_imagen).isin(ya)]
        partes.append(Rp.assign(origen="paquete"))
    if not partes:
        return pd.DataFrame(columns=["imagen", "perfil", *PERFIL_LIBRE_COLS])
    R = pd.concat(partes, ignore_index=True)
    R["perfil"] = R["perfil"].map(normalizar_perfil)
    R = R[R["perfil"].isin(PERFILES)]
    return R[np.isfinite(R[PERFIL_LIBRE_COLS].to_numpy(float)).all(1)].reset_index(drop=True)


def _probs_libres(R, DL):
    out = {}
    if R is None or len(R) < 8:
        return out
    X = R[PERFIL_LIBRE_COLS].to_numpy(float)
    mu, sd = X.mean(0), np.maximum(X.std(0), 1e-6)
    Z = (X - mu) / sd
    claves = R["imagen"].map(_clave_imagen).to_numpy()
    pacs = R["imagen"].map(extraer_paciente).astype(str).to_numpy()
    for _, r in DL.iterrows():
        x = r.reindex(PERFIL_LIBRE_COLS).to_numpy(float)
        if not np.isfinite(x).all():
            continue
        d = np.sqrt((((Z - (x - mu) / sd)) ** 2).sum(1))
        fuera = claves == _clave_imagen(r["imagen"])
        if PERFIL_V2_EXCLUIR_PACIENTES:
            fuera |= np.isin(pacs, list(PERFIL_V2_EXCLUIR_PACIENTES))
        d = np.where(fuera, np.inf, d)
        o = [k for k in np.argsort(d)[:PERFIL_LIBRE_K] if np.isfinite(d[k])]
        q = dict.fromkeys(PERFILES, 0.0)
        for k in o:
            q[R["perfil"].iat[k]] += 1.0 / (d[k] + 0.1)
        t = sum(q.values()) or 1.0
        out[r["imagen"]] = {p: v / t for p, v in q.items()}
    return out


def combinar_perfil_hibrido(R, D, DL, Rlib):
    if not len(R) or not all(f"prob_{p.split('_')[0]}" in R for p in PERFILES):
        return R
    Q = _probs_libres(Rlib, DL)
    Dm = D.set_index("imagen"); Lm = DL.set_index("imagen")
    R = R.copy()
    for col in ("perfil_v2_solo", "perfil_libre", "aviso_perfil"):
        R[col] = pd.Series([""] * len(R), index=R.index, dtype=object)
    R["peso_libre"] = np.nan
    for col in ("perfil", "origen_perfil"):
        R[col] = R[col].astype(object)
    for k in PERFILES:
        R[f"prob_{k.split('_')[0]}"] = pd.to_numeric(R[f"prob_{k.split('_')[0]}"], errors="coerce").astype(float)
    R["confianza"] = pd.to_numeric(R["confianza"], errors="coerce").astype(float)
    for i, r in R.iterrows():
        img = r["imagen"]
        if r.get("perfil") == PERFIL_INDETERMINADO or img not in Lm.index:
            continue
        p = {k: float(r[f"prob_{k.split('_')[0]}"]) for k in PERFILES}
        tf = float(Dm.at[img, "t_frac"]) if img in Dm.index else np.nan
        p90 = float(Dm.at[img, "t_area_p90_rel"]) if img in Dm.index else np.nan
        dens = float(Lm.at[img, "l_dens"])
        q = Q.get(img)
        contradiccion = _rampa(dens, 8.5, 9.5) * (1 - _rampa(tf, 0.30, 0.45)) if np.isfinite(tf) else 0.0
        w = (0.15 + 0.60 * contradiccion) if q else 0.0
        f = {k: max(p[k], 0.01) ** (1 - w) * (max(q[k], 0.02) ** w if q else 1.0) for k in PERFILES}
        if np.isfinite(dens):
            f[PERFILES[1]] *= 1 - 0.9 * _rampa(dens, 8.5, 9.5)
        if np.isfinite(p90):
            f[PERFILES[0]] *= 0.3 + 0.7 * _rampa(p90, 5.5, 6.5)
        tot = sum(f.values()) or 1.0
        f = {k: v / tot for k, v in f.items()}
        mejor = max(f, key=f.get); conf = f[mejor]
        aviso = ""
        if np.isfinite(tf) and tf < 0.10 and contradiccion >= 0.5:
            conf = min(conf, 0.5)
            aviso = f"el modelo vio muy poco tumor ({tf:.0%}): revisa la imagen y su clasificacion"
        R.at[i, "perfil_v2_solo"] = r["perfil"]
        R.at[i, "perfil_libre"] = max(q, key=q.get) if q else ""
        R.at[i, "peso_libre"] = round(w, 2)
        R.at[i, "aviso_perfil"] = aviso
        R.at[i, "perfil"] = mejor
        R.at[i, "confianza"] = round(conf, 3)
        for k in PERFILES:
            R.at[i, f"prob_{k.split('_')[0]}"] = round(f[k], 3)
    R["origen_perfil"] = np.where(R["origen_perfil"].astype(str) == "automatico (v2)", "automatico (v2.2 hibrido)",
                                  R["origen_perfil"])
    return R


def asignar_perfiles_v2(clf, df, clase, forzar=None, bundle=None):
    D = tabla_descriptores_perfil_tumoral(df, clase)
    DL = None
    if PERFIL_V23_HABILITADO:
        R, X, _ = perfilar_v23(bundle, df, clase, D)
        D = X
        try:
            Rr = referencias_v23(bundle)
            Rr = Rr[Rr["_fuente"].isin(["biblioteca", "paquete"])] if "_fuente" in Rr else Rr.iloc[:0]
            if PERFIL_V2_EXCLUIR_PACIENTES:
                Rr = Rr[~Rr["paciente"].isin([str(x) for x in PERFIL_V2_EXCLUIR_PACIENTES])]
            ya = dict(zip(Rr["_clave"], zip(Rr["perfil"], Rr["_fuente"])))
            for i, img in R["imagen"].items():
                v = ya.get(_clave_imagen(img))
                if v and not (forzar and img in forzar):
                    R.at[i, "perfil"] = v[0]; R.at[i, "confianza"] = 1.0; R.at[i, "margen"] = 1.0
                    R.at[i, "dudoso"] = False
                    R.at[i, "origen_perfil"] = f"tu perfil ({v[1]} de referencias)"
        except Exception as e:
            print(f"[perfil] (no pude revisar la biblioteca: {e})")
    else:
        R = clf.predecir(D)
        R["origen_perfil"] = "automatico (v2)"
    if PERFIL_HIBRIDO_HABILITADO and not PERFIL_V23_HABILITADO:
        try:
            DL = tabla_descriptores_libres(df)
            R = combinar_perfil_hibrido(R, D, DL, referencias_perfil_libre(clf))
        except Exception as e:
            print(f"[perfil] (hibrido v2.2 no aplicado: {e}; queda el v2)")
            DL = None
    pref = perfiles_por_nombre(D["imagen"], forzar_lectura=True)
    if pref:
        R["perfil_prefijo"] = R["imagen"].map(pref).fillna("")
    if PERFIL_PRIOR_PACIENTE and len(R):
        R = _aplicar_prior_paciente(R)
    forz = perfiles_por_nombre(D["imagen"])
    forz.update(PERFIL_FORZAR); forz.update(forzar or {})
    for img, v in forz.items():
        pn = normalizar_perfil(v)
        if pn and (R["imagen"] == img).any():
            m = R["imagen"] == img
            R.loc[m, ["perfil", "confianza"]] = [pn, 1.0]
            if "margen" in R:
                R.loc[m, "margen"] = 1.0
            R.loc[m, "origen_perfil"] = ("prefijo del nombre" if img not in (forzar or {})
                                         and img not in PERFIL_FORZAR else "tu perfil (CSV o entrenamiento)")
            R.loc[m, "perfil_reglas"] = R.loc[m, "origen_perfil"]
    if PERFIL_V23_HABILITADO and modo_perfil_activo() != "paciente":
        conocidos = biblioteca_pacientes(referencias_v23(bundle))
        org = R["origen_perfil"].astype(str)
        for img, p_ in zip(R.loc[~org.str.startswith("automatico"), "imagen"],
                           R.loc[~org.str.startswith("automatico"), "perfil"]):
            conocidos.setdefault(extraer_paciente(img), {})[_clave_imagen(img)] = p_
        if PERFIL_V2_EXCLUIR_PACIENTES:
            for pac in PERFIL_V2_EXCLUIR_PACIENTES:
                conocidos.pop(str(pac), None)
        R = _propagar_misma_paciente(R, conocidos)
    if "dudoso" in R:
        R["dudoso"] = R["dudoso"].astype(object).where(R["origen_perfil"].astype(str).str.startswith("automatico"),
                                                       False).astype(bool)
    pesos_ = dict(zip(D["imagen"], D["n_tumor"])) if (D is not None and "n_tumor" in D) else None
    R = aplicar_modo_perfil(R, pesos_)
    R = R.merge(D.drop(columns=[c for c in D.columns if c in R.columns and c != "imagen"]), on="imagen", how="left")
    if DL is not None and len(DL):
        R = R.merge(DL.drop(columns=[c for c in DL.columns if c in R.columns and c != "imagen"]), on="imagen", how="left")
    return R


PERFIL_V23_HABILITADO = True
PERFIL_NUCLEO_AR = 2.0
PERFIL_V23_COLS = ["c_t_frac", "c_t_area_rel", "c_t_area_p90_rel", "c_t_log_nido_pond", "c_t_frac_nido_grande",
                   "c_t_frac_nido_chico", "c_t_nidos_por_100", "c_t_borde", "c_t_cobertura", "c_t_cohesion",
                   "l_dens", "l_lamina_grandes", "l_aisl_grandes"]
PERFIL_V23_ESCALA = {**{"c_" + k: v for k, v in PERFIL_V2_FEATS.items()},
                     "l_dens": 1.0, "l_lamina_grandes": 0.1, "l_aisl_grandes": 0.08}
PERFIL_V23_K = 3
PERFIL_V23_PESO_KNN = (0.25, 0.50)
PERFIL_V23_DUDA_CONF = 0.60
PERFIL_V23_DUDA_MARGEN = 0.20
PERFIL_V23_MIN_PAC_AUTO = {P5: 3}
PERFIL_PESO_MISMA_PACIENTE = 0.4
PERFIL_V23_CORTES = {"p4_p90": (5.0, 5.5), "p2_ng": (0.15, 0.30), "p2_nidos": (4.6, 5.6),
                     "p3_ng": (0.80, 0.88), "p3_tf": (0.33, 0.40), "p3_dens": (9.7, 10.2),
                     "p3_cob": (0.37, 0.45), "p3_lam": (0.35, 0.45),
                     "p5_aisl": (0.40, 0.50), "p5_p90": (5.3, 5.8), "p5_tf": (0.08, 0.14)}
REF_PERFIL_V23 = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "referencias_perfil_v23.csv")
REF_PERFIL_USUARIO = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "referencias_perfil_usuario.csv")


def tabla_descriptores_nucleo(df, clase):
    es_t = np.asarray(clase, object) == CLASE_TUMOR
    area = _area_nuclear(df)
    imgs = df["imagen"].to_numpy()
    filas = []
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        a = area[m] if area is not None else np.full(len(m), np.nan)
        aref = _aref_imagen(a)
        nucleo = es_t[m] & np.isfinite(a) & (a > PERFIL_NUCLEO_AR * aref) if np.isfinite(aref) else es_t[m]
        F = descriptores_perfil_tumoral(df.iloc[m], nucleo)
        filas.append({"imagen": img, **{"c_" + k: v for k, v in F.items()}})
    return pd.DataFrame(filas)


def _leer_refs(ruta, origen):
    if not _os.path.exists(ruta):
        return pd.DataFrame()
    try:
        R = pd.read_csv(ruta, encoding="utf-8-sig")
    except Exception as e:
        print(f"[perfil] no pude leer {ruta}: {e}")
        return pd.DataFrame()
    if "origen" not in R:
        R["origen"] = origen
    R["origen"] = R["origen"].fillna(origen)
    R["_fuente"] = origen
    return R


def referencias_v23(bundle=None):
    partes = []
    B = _leer_refs(REF_PERFIL_USUARIO, "biblioteca")
    if len(B):
        partes.append(B.assign(_prio=0))
    Rm = ((bundle or {}).get("perfiles") or {}).get("referencias_v23")
    if Rm is not None and len(Rm):
        partes.append(Rm.assign(_fuente="entrenamiento", _prio=1))
    Pq = _leer_refs(REF_PERFIL_V23, "paquete")
    if len(Pq):
        partes.append(Pq.assign(_prio=2))
    if not partes:
        return pd.DataFrame(columns=["imagen", "paciente", "perfil", "_fuente", "_clave", *PERFIL_V23_COLS])
    R = pd.concat(partes, ignore_index=True)
    R["perfil"] = R["perfil"].map(normalizar_perfil)
    R = R[R["perfil"].isin(PERFILES)].copy()
    R["_clave"] = R["imagen"].map(_clave_imagen)
    if "paciente" not in R or R["paciente"].isna().any():
        R["paciente"] = R["imagen"].map(extraer_paciente)
    R["paciente"] = R["paciente"].astype(str)
    mejor = R.groupby("_clave")["_prio"].transform("min")
    R = R[R["_prio"] == mejor]
    for c in PERFIL_V23_COLS:
        if c not in R:
            R[c] = np.nan
    R = R[np.isfinite(R[[c for c in PERFIL_V23_COLS if c != "l_aisl_grandes"]].to_numpy(float)).all(1)]
    return R.reset_index(drop=True)


def _pacientes_por_perfil(R):
    return R.groupby("perfil")["paciente"].nunique().to_dict() if len(R) else {}


def _corte_aprendido(R, col, pos, negs, defecto, menor=True, ancho_min=0.1, limites=None):
    if not len(R) or col not in R:
        return defecto
    x = R[R["perfil"].isin([pos, *negs])].groupby(["paciente", "perfil"])[col].median().reset_index()
    a = x.loc[x["perfil"] == pos, col].dropna().to_numpy(float)
    b = x.loc[x["perfil"] != pos, col].dropna().to_numpy(float)
    if len(a) < 2 or len(b) < 2:
        return defecto
    if not menor:
        a, b = -a, -b
    if a.max() < b.min():
        c = (a.max() + b.min()) / 2; w = max(b.min() - a.max(), ancho_min)
    else:
        cand = np.unique(np.r_[a, b])
        err = [0.5 * ((a > t).mean() + (b <= t).mean()) for t in cand]
        c = float(cand[int(np.argmin(err))]); w = max(min(a.max() - b.min(), 3 * ancho_min), ancho_min)
    lo, hi = c - w / 2, c + w / 2
    if not menor:
        lo, hi = -hi, -lo
    if limites:
        lo = float(np.clip(lo, *limites)); hi = float(np.clip(hi, *limites))
        if hi <= lo:
            return defecto
    return (round(lo, 3), round(hi, 3))


def calibrar_cortes_v23(R):
    k = dict(PERFIL_V23_CORTES)
    otros = [p for p in PERFILES if p != P4]
    k["p4_p90"] = _corte_aprendido(R, "c_t_area_p90_rel", P4, otros, k["p4_p90"], True, 0.3, (4.2, 6.2))
    k["p2_ng"] = _corte_aprendido(R, "c_t_frac_nido_grande", P2, [P1, P3], k["p2_ng"], True, 0.08, (0.05, 0.45))
    if _pacientes_por_perfil(R).get(P5, 0) >= 2:
        o5 = [P1, P2, P3]
        k["p5_aisl"] = _corte_aprendido(R, "l_aisl_grandes", P5, o5, k["p5_aisl"], False, 0.05, (0.25, 0.70))
        k["p5_tf"] = _corte_aprendido(R, "c_t_frac", P5, o5, k["p5_tf"], True, 0.03, (0.03, 0.25))
        k["p5_p90"] = _corte_aprendido(R, "c_t_area_p90_rel", P4, [P5], k["p5_p90"], True, 0.3, (4.6, 6.4))
    return k


def reglas_v23(r, k, p5_activo):
    g = lambda c: float(r.get(c, np.nan)) if r.get(c, None) is not None else np.nan
    p90, ng, tf = g("c_t_area_p90_rel"), g("c_t_frac_nido_grande"), g("c_t_frac")
    rmp = lambda x, lohi: _rampa(x, *lohi) if np.isfinite(x) else 0.5
    p5 = rmp(g("l_aisl_grandes"), k["p5_aisl"]) * rmp(p90, k["p5_p90"]) * (1 - rmp(tf, k["p5_tf"]))
    peq = 1 - rmp(p90, k["p4_p90"])
    chicos = (1 - rmp(ng, k["p2_ng"])) * rmp(g("c_t_nidos_por_100"), k["p2_nidos"])
    lamina = max(rmp(ng, k["p3_ng"]), rmp(tf, k["p3_tf"]), rmp(g("l_dens"), k["p3_dens"]),
                 rmp(g("c_t_cobertura"), k["p3_cob"]), rmp(g("l_lamina_grandes"), k["p3_lam"]))
    q5 = p5 if p5_activo else 0.0
    s = {P5: q5, P4: (1 - q5) * peq, P2: (1 - q5) * (1 - peq) * chicos,
         P1: (1 - q5) * (1 - peq) * (1 - chicos) * (1 - lamina), P3: (1 - q5) * (1 - peq) * (1 - chicos) * lamina}
    v = np.array([s[p] + (0.03 if (p != P5 or p5_activo) else 0.0) for p in PERFILES])
    return dict(zip(PERFILES, v / v.sum())), p5


class PerfiladorV23:

    def __init__(self, R):
        self.R = R.reset_index(drop=True)
        if "_clave" not in self.R:
            self.R["_clave"] = self.R["imagen"].map(_clave_imagen)
        if "paciente" not in self.R:
            self.R["paciente"] = self.R["imagen"].map(extraer_paciente)
        self.R["paciente"] = self.R["paciente"].astype(str)
        for c in PERFIL_V23_COLS:
            if c not in self.R:
                self.R[c] = np.nan
        self.n_pac = _pacientes_por_perfil(self.R)
        self.activos = [p for p in PERFILES if self.n_pac.get(p, 0) >= PERFIL_V23_MIN_PAC_AUTO.get(p, 1)]
        self.p5_activo = P5 in self.activos
        self.cortes = calibrar_cortes_v23(self.R)
        X = self.R[PERFIL_V23_COLS].to_numpy(float)
        self.centro = np.nanmedian(X, 0) if len(X) else np.zeros(len(PERFIL_V23_COLS))
        sd = np.nanstd(X, 0) if len(X) > 1 else np.zeros(len(PERFIL_V23_COLS))
        self.escala = np.maximum(np.nan_to_num(sd), [PERFIL_V23_ESCALA[c] for c in PERFIL_V23_COLS])
        self.Z = (X - self.centro) / self.escala
        med = np.median(list(self.n_pac.get(p, 0) for p in PERFILES if p != P5)) if self.n_pac else 0
        lo, hi = PERFIL_V23_PESO_KNN
        self.w_knn = float(lo + (hi - lo) * np.clip((med - 3) / 3, 0, 1))
        dt = []
        pac = self.R["paciente"].to_numpy()
        for i in range(len(self.Z)):
            o = pac != pac[i]
            if o.any():
                dt.append(np.nanmin(np.sqrt(np.nanmean((self.Z[o] - self.Z[i]) ** 2, 1))))
        self.d_tipica = float(np.median(dt)) if dt else 1.0

    def resumen(self):
        return {p[:2]: int(self.n_pac.get(p, 0)) for p in PERFILES}

    def _knn(self, r):
        if len(self.Z) < 4:
            return None, "", np.nan
        x = np.array([float(r.get(c, np.nan)) for c in PERFIL_V23_COLS])
        z = (x - self.centro) / self.escala
        ok = np.isfinite(z)
        if ok.sum() < 8:
            return None, "", np.nan
        d = np.sqrt(np.nanmean((self.Z[:, ok] - z[ok]) ** 2, 1))
        fuera = (self.R["_clave"].to_numpy() == _clave_imagen(r["imagen"]))
        if PERFIL_V2_EXCLUIR_PACIENTES:
            fuera |= self.R["paciente"].isin([str(x) for x in PERFIL_V2_EXCLUIR_PACIENTES]).to_numpy()
        fuera |= ~self.R["perfil"].isin(self.activos).to_numpy()
        d = np.where(fuera | ~np.isfinite(d), np.inf, d)
        if not np.isfinite(d).any():
            return None, "", np.nan
        T = pd.DataFrame({"pac": self.R["paciente"], "perfil": self.R["perfil"], "d": d, "img": self.R["imagen"]})
        T = T[np.isfinite(T["d"])].sort_values("d").drop_duplicates(["pac", "perfil"]).head(PERFIL_V23_K)
        q = dict.fromkeys(PERFILES, 0.0)
        for _, t in T.iterrows():
            q[t["perfil"]] += 1.0 / (t["d"] + 0.05)
        tot = sum(q.values()) or 1.0
        return {p: v / tot for p, v in q.items()}, T["img"].iat[0], float(T["d"].iat[0]) / max(self.d_tipica, 0.25)

    def predecir(self, D):
        filas = []
        for _, r in D.iterrows():
            base = {"imagen": r["imagen"]}
            if not np.isfinite(float(r.get("c_t_area_p90_rel", np.nan))):
                filas.append({**base, "perfil": PERFIL_INDETERMINADO, "confianza": np.nan, "margen": np.nan,
                              "dudoso": True, "aviso_perfil": "muy pocas celulas tumorales para perfilar"})
                continue
            pr, p5 = reglas_v23(r, self.cortes, self.p5_activo)
            pk, afin, rel = self._knn(r)
            w = self.w_knn if pk else 0.0
            if pk and np.isfinite(rel) and rel >= 1.5:
                w = min(w, 0.15)
            f = {p: (max(pr[p], 1e-3) ** (1 - w)) * ((max(pk[p], 0.02) if pk else 1.0) ** w)
                 if (p != P5 or self.p5_activo) else 0.0 for p in PERFILES}
            t = sum(f.values()) or 1.0
            f = {p: v / t for p, v in f.items()}
            orden = sorted(f, key=f.get, reverse=True)
            mejor, seg = orden[0], orden[1]
            conf, margen = f[mejor], f[mejor] - f[seg]
            aviso = ""
            if not self.p5_activo and p5 >= 0.5:
                aviso = ("posible P5 (celulas tumorales grandes aisladas): revisala; con 3 pacientes P5 en tus "
                         "referencias se asigna sola")
            dud = bool(conf < PERFIL_V23_DUDA_CONF or margen < PERFIL_V23_DUDA_MARGEN or aviso)
            tf = float(r.get("t_frac", np.nan))
            if np.isfinite(tf) and tf < 0.05:
                aviso = (aviso + "; " if aviso else "") + f"el modelo vio muy poco tumor ({tf:.0%})"
                dud = True
            filas.append({**base, "perfil": mejor, "confianza": round(conf, 3), "margen": round(margen, 3),
                          "dudoso": dud, "segundo_perfil": seg, "perfil_reglas": max(pr, key=pr.get),
                          "perfil_vecinos": max(pk, key=pk.get) if pk else "", "imagen_afin": afin,
                          "distancia_relativa": round(rel, 3) if np.isfinite(rel) else np.nan,
                          "peso_vecinos": round(w, 2), "atipica": bool(np.isfinite(rel) and rel >= 1.5),
                          "puntaje_P5": round(p5, 3), "aviso_perfil": aviso,
                          **{f"prob_{p.split('_')[0]}": round(f[p], 3) for p in PERFILES}})
        return pd.DataFrame(filas)


def biblioteca_pacientes(R=None):
    R = referencias_v23() if R is None else R
    out = {}
    for img, pac, p in zip(R.get("imagen", []), R.get("paciente", []), R.get("perfil", [])):
        out.setdefault(str(pac), {})[_clave_imagen(img)] = p
    return out


def _propagar_misma_paciente(R, conocidos):
    w = float(PERFIL_PESO_MISMA_PACIENTE)
    pc = {p: f"prob_{p.split('_')[0]}" for p in PERFILES}
    if w <= 0 or not conocidos or not all(c in R for c in pc.values()):
        return R
    R = R.copy()
    for c in pc.values():
        R[c] = pd.to_numeric(R[c], errors="coerce").astype(float)
    for c in ("confianza", "margen"):
        if c in R:
            R[c] = pd.to_numeric(R[c], errors="coerce").astype(float)
    for c in ("perfil", "origen_perfil"):
        R[c] = R[c].astype(object)
    if "perfil_misma_paciente" not in R:
        R["perfil_misma_paciente"] = ""
    R["perfil_misma_paciente"] = R["perfil_misma_paciente"].astype(object)
    for i, r in R.iterrows():
        if not str(r.get("origen_perfil", "")).startswith("automatico"):
            continue
        otras = {c: p for c, p in (conocidos.get(extraer_paciente(r["imagen"])) or {}).items()
                 if c != _clave_imagen(r["imagen"])}
        if not otras:
            continue
        k = {}
        for p in otras.values():
            k[p] = k.get(p, 0) + 1
        tot = sum(k.values())
        dist = {p: k.get(p, 0) / tot for p in PERFILES}
        propia = {p: float(r[pc[p]]) if np.isfinite(r[pc[p]]) else 0.0 for p in PERFILES}
        nueva = {p: (1 - w) * propia[p] + w * dist[p] for p in PERFILES}
        orden = sorted(nueva, key=nueva.get, reverse=True)
        conflicto = orden[0] != max(propia, key=propia.get) and max(propia.values()) >= PERFIL_V23_DUDA_CONF
        for p in PERFILES:
            R.at[i, pc[p]] = round(nueva[p], 3)
        R.at[i, "perfil"] = orden[0]; R.at[i, "confianza"] = round(nueva[orden[0]], 3)
        if "margen" in R:
            R.at[i, "margen"] = round(nueva[orden[0]] - nueva[orden[1]], 3)
        if "dudoso" in R:
            R.at[i, "dudoso"] = bool(nueva[orden[0]] < PERFIL_V23_DUDA_CONF or conflicto or
                                     nueva[orden[0]] - nueva[orden[1]] < PERFIL_V23_DUDA_MARGEN)
        R.at[i, "perfil_misma_paciente"] = ", ".join(f"{p[:2]} x{n}" for p, n in k.items())
        R.at[i, "origen_perfil"] = "automatico (v2.3 + tu perfil de la misma paciente)"
    return R


def perfilar_v23(bundle, df, clase, D=None):
    D = tabla_descriptores_perfil_tumoral(df, clase) if D is None else D
    Dc = tabla_descriptores_nucleo(df, clase)
    DL = tabla_descriptores_libres(df)
    X = D.merge(Dc, on="imagen", how="left").merge(DL, on="imagen", how="left")
    R = referencias_v23(bundle)
    perf = PerfiladorV23(R)
    Rp = perf.predecir(X)
    Rp["origen_perfil"] = "automatico (v2.3)"
    return Rp, X, perf


def guardar_biblioteca(filas, cohorte="", marcador="", verbose=True):
    if filas is None or not len(filas):
        return 0
    F = filas.copy()
    F["perfil"] = F["perfil"].map(normalizar_perfil)
    F = F[F["perfil"].isin(PERFILES)]
    cols = [c for c in PERFIL_V23_COLS if c in F]
    F = F[np.isfinite(F[[c for c in cols if c != "l_aisl_grandes"]].to_numpy(float)).all(1)] if cols else F.iloc[:0]
    if not len(F):
        return 0
    import datetime as _dt
    nuevo = pd.DataFrame({"imagen": F["imagen"].astype(str), "paciente": F["imagen"].astype(str).map(extraer_paciente),
                          "perfil": F["perfil"].map(lambda p: p.split("_")[0]), "origen": f"biblioteca: {cohorte}",
                          "marcador": marcador or "", "fecha": f"{_dt.datetime.now():%Y-%m-%d %H:%M}",
                          "version": f"{PERFIL_HIBRIDO_VERSION}/{FILTRO_TAMANO_VERSION}"})
    for c in PERFIL_V23_COLS:
        nuevo[c] = pd.to_numeric(F[c], errors="coerce").round(5).to_numpy() if c in F else np.nan
    viejo = _leer_refs(REF_PERFIL_USUARIO, "biblioteca").drop(columns=["_fuente"], errors="ignore")
    if len(viejo):
        claves = set(nuevo["imagen"].map(_clave_imagen))
        viejo = viejo[~viejo["imagen"].map(_clave_imagen).isin(claves)]
    T = pd.concat([viejo, nuevo], ignore_index=True)
    try:
        T.to_csv(REF_PERFIL_USUARIO, index=False, encoding="utf-8-sig")
    except Exception as e:
        print(f"[perfil] no pude escribir la biblioteca {REF_PERFIL_USUARIO}: {e}")
        return 0
    if verbose:
        print(f"[perfil] Biblioteca de tus perfiles: +{len(nuevo)} imagen(es) -> {len(T)} en total "
              f"({REF_PERFIL_USUARIO})")
    return len(nuevo)


def perfil_para_nidos(perf_df):
    if perf_df is None or not len(perf_df):
        return {}
    out = {}
    for _, r in perf_df.iterrows():
        p = r["perfil"]
        cfg = PERFIL_CONFIG.get(p)
        if cfg and cfg["infiltrantes"] == "no" and bool(r.get("dudoso", False)):
            p = None
        out[r["imagen"]] = p
    return out


PERFIL_PRIOR_PACIENTE = {}
PERFIL_PESO_PRIOR = 0.35


def prior_pacientes(bundle=None, csvs=(), incluir_automaticos=True):
    filas = []
    if bundle is not None:
        D = (bundle.get("perfiles") or {}).get("entrenamiento")
        if D is not None and len(D):
            ok = D["origen_perfil"].astype(str) != "automatico" if "origen_perfil" in D else np.ones(len(D), bool)
            filas += [(extraer_paciente(i), p) for i, p in zip(D.loc[ok, "imagen"], D.loc[ok, "perfil"])]
    for c in csvs or ():
        try:
            T = pd.read_csv(c, encoding="utf-8-sig")
        except Exception as e:
            print(f"[perfil] no pude leer {c}: {e}"); continue
        if "perfil" not in T or "imagen" not in T:
            continue
        if not incluir_automaticos and "confianza" in T:
            T = T[pd.to_numeric(T["confianza"], errors="coerce") >= 0.6]
        filas += [(extraer_paciente(i), p) for i, p in zip(T["imagen"], T["perfil"])]
    out = {}
    for pac, p in filas:
        pn = normalizar_perfil(p)
        if pn and pac and pac != "DESCONOCIDO":
            out.setdefault(pac, {}).setdefault(pn, 0)
            out[pac][pn] += 1
    return {k: {p: n / sum(v.values()) for p, n in v.items()} for k, v in out.items()}


def _aplicar_prior_paciente(R):
    pc = {p: f"prob_{p.split('_')[0]}" for p in PERFILES}
    if not all(c in R.columns for c in pc.values()):
        return R
    R = R.copy()
    R["perfil_otro_marcador"] = ""
    w = float(PERFIL_PESO_PRIOR)
    for k, r in R.iterrows():
        pri = PERFIL_PRIOR_PACIENTE.get(extraer_paciente(r["imagen"]))
        if not pri or str(r["perfil"]) == PERFIL_INDETERMINADO:
            continue
        nueva = {p: (1 - w) * float(r[pc[p]]) + w * pri.get(p, 0.0) for p in PERFILES}
        mejor = max(nueva, key=nueva.get)
        for p in PERFILES:
            R.at[k, pc[p]] = round(nueva[p], 3)
        R.at[k, "perfil"] = mejor; R.at[k, "confianza"] = round(nueva[mejor], 3)
        R.at[k, "perfil_otro_marcador"] = ", ".join(f"{p[:2]} {v:.0%}" for p, v in
                                                    sorted(pri.items(), key=lambda x: -x[1]))
        R.at[k, "origen_perfil"] = "automatico (v2 + misma paciente en otro marcador)"
    return R


def modo_perfil_activo():
    if MODO_PERFIL == "mixto":
        return "mixto"
    return "paciente" if (MODO_PERFIL == "paciente" or PERFIL_POR_PACIENTE) else "imagen"


def _mayoria(perfiles, desempate=None):
    cnt = pd.Series([p for p in perfiles if p in PERFILES]).value_counts()
    if not len(cnt):
        return None, False
    top = list(cnt[cnt == cnt.max()].index)
    if len(top) == 1:
        return top[0], False
    if desempate:
        return max(top, key=lambda p: desempate.get(p, 0)), True
    return sorted(top, key=PERFILES.index)[0], True


def _peso_imagen(n_tumor):
    try:
        n = float(n_tumor)
    except Exception:
        return 1.0
    if not np.isfinite(n):
        return 1.0
    return max(max(n, 0.0) * (0.25 if n < PERFIL_MIN_TUMOR else 1.0), 1e-3)


def _modo_mixto(R, pesos=None):
    pc = {p: f"prob_{p.split('_')[0]}" for p in PERFILES}
    con_prob = all(c in R.columns for c in pc.values())
    for c in ("origen_perfil", "motivo_perfil", "perfil_paciente"):
        if c not in R:
            R[c] = ""
    for c in ("perfil", "origen_perfil", "motivo_perfil", "perfil_paciente"):
        R[c] = R[c].astype(object)
    R["confianza_paciente"] = np.nan
    if "dudoso" not in R:
        R["dudoso"] = False
    R["dudoso"] = R["dudoso"].astype(object)
    org = R["origen_perfil"].astype(str)
    tuyo = ~org.str.startswith("automatico")
    R["_pac"] = R["imagen"].astype(str).map(extraer_paciente)
    for pac, g in R.groupby("_pac"):
        if len(g) < 2 or str(pac) in ("", "DESCONOCIDO"):
            R.loc[g.index, "motivo_perfil"] = "unica imagen de la paciente (perfil por imagen)"
            R.loc[g.index, "perfil_paciente"] = g["perfil"].astype(str)
            continue
        empate = debil = False
        if tuyo.loc[g.index].any():
            cons, empate = _mayoria(R.loc[g.index[tuyo.loc[g.index].to_numpy()], "perfil"].tolist())
            conf_c, fuente = 1.0, "tu perfil de la paciente"
        elif con_prob:
            w = np.array([_peso_imagen((pesos or {}).get(i)) for i in g["imagen"]])
            P = g[[pc[p] for p in PERFILES]].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(float)
            pool = (w[:, None] * P).sum(0) / max(w.sum(), 1e-9)
            pool = pool / max(pool.sum(), 1e-9)
            orden = np.argsort(-pool)
            cons = PERFILES[orden[0]]
            conf_c = float(pool[orden[0]])
            fuente = "consenso de sus imagenes"
            debil = bool(pool[orden[0]] - pool[orden[1]] < PERFIL_MIXTO_DEBIL)
            if pool[orden[0]] - pool[orden[1]] < PERFIL_MIXTO_EMPATE:
                pri = (globals().get("PERFIL_PRIOR_PACIENTE") or {}).get(pac) or {}
                a, b = PERFILES[orden[0]], PERFILES[orden[1]]
                if pri and pri.get(a, 0) != pri.get(b, 0):
                    cons = a if pri.get(a, 0) > pri.get(b, 0) else b
                    fuente = "empate: decide su perfil en CD16"
                else:
                    empate = True
                    pesada = str(g["perfil"].iloc[int(np.argmax(w))])
                    if pesada in (a, b):
                        cons = pesada
                    fuente = "empate: decide la imagen con mas celulas tumorales"
        else:
            cons, empate = _mayoria(g["perfil"].tolist())
            conf_c = float(pd.to_numeric(g["confianza"], errors="coerce").mean())
            fuente = "mayoria de sus imagenes"
        if cons is None:
            continue
        for i, r in g.iterrows():
            R.at[i, "perfil_paciente"] = cons
            R.at[i, "confianza_paciente"] = round(conf_c, 3)
            if tuyo.loc[i]:
                R.at[i, "motivo_perfil"] = "tu perfil"
                continue
            if str(r["perfil"]) == cons:
                R.at[i, "motivo_perfil"] = f"coincide con su paciente ({fuente})"
                if empate:
                    R.at[i, "dudoso"] = True
                continue
            c_ = pd.to_numeric(pd.Series([r.get("confianza")]), errors="coerce").iloc[0]
            m_ = pd.to_numeric(pd.Series([r.get("margen")]), errors="coerce").iloc[0]
            if np.isfinite(c_) and np.isfinite(m_) and c_ >= PERFIL_MIXTO_CONF_PROPIA and m_ >= PERFIL_MIXTO_MARGEN_PROPIO:
                R.at[i, "motivo_perfil"] = (f"campo distinto a su paciente ({cons[:2]}) con evidencia fuerte: conserva "
                                            f"{str(r['perfil'])[:2]} - REVISAR (paciente heterogenea)")
                R.at[i, "dudoso"] = True
                continue
            R.at[i, "motivo_perfil"] = (f"{str(r['perfil'])[:2]} -> {cons[:2]} ({fuente})"
                                        + (" - consenso debil: revisar" if (debil and not empate) else ""))
            R.at[i, "perfil"] = cons
            R.at[i, "confianza"] = round(conf_c, 3)
            R.at[i, "dudoso"] = bool(empate or debil)
            R.at[i, "origen_perfil"] = "automatico (mixto: perfil de su paciente)"
    R["dudoso"] = R["dudoso"].fillna(False).astype(bool)
    return R.drop(columns="_pac")


def aplicar_modo_perfil(R, pesos=None):
    R = R.copy()
    R["perfil_por_imagen"] = R["perfil"]
    if modo_perfil_activo() == "mixto" and len(R):
        return _modo_mixto(R, pesos)
    if modo_perfil_activo() != "paciente" or not len(R):
        return R
    pc = {p: f"prob_{p.split('_')[0]}" for p in PERFILES}
    con_prob = all(c in R.columns for c in pc.values())
    org = R["origen_perfil"].astype(str) if "origen_perfil" in R else pd.Series([""] * len(R), index=R.index)
    R["_pac"] = R["imagen"].astype(str).map(extraer_paciente)
    for pac, g in R.groupby("_pac"):
        if len(g) < 2:
            continue
        suma = {p: float(pd.to_numeric(g[pc[p]], errors="coerce").fillna(0).sum()) for p in PERFILES} if con_prob else None
        tuyas = g[~org.loc[g.index].str.startswith("automatico")]
        if len(tuyas):
            mejor, empate = _mayoria(tuyas["perfil"].tolist(), suma)
            conf, origen = 1.0, "tu perfil (por paciente)"
        elif con_prob:
            mejor = max(suma, key=suma.get); empate = False
            conf, origen = round(suma[mejor] / max(sum(suma.values()), 1e-9), 3), "automatico (por paciente)"
        else:
            mejor, empate = _mayoria(g["perfil"].tolist())
            conf = round(float(pd.to_numeric(g["confianza"], errors="coerce").mean()), 3)
            origen = "automatico (por paciente)"
        if mejor is None:
            continue
        R.loc[g.index, "perfil"] = mejor
        R.loc[g.index, "confianza"] = conf
        R.loc[g.index, "origen_perfil"] = origen + (" - empate" if empate else "")
    return R.drop(columns="_pac")


def unificar_perfiles_paciente(perfiles_img):
    por_pac = {}
    for im, p in perfiles_img.items():
        por_pac.setdefault(extraer_paciente(im), []).append((im, normalizar_perfil(p)))
    nuevo, cambios = {}, []
    for pac, lst in por_pac.items():
        mejor, empate = _mayoria([p for _, p in lst])
        for im, p in lst:
            nuevo[im] = mejor or p
        if len({p for _, p in lst}) > 1:
            cambios.append((pac, sorted({str(p)[:2] for _, p in lst}), str(mejor)[:2], empate))
    return nuevo, cambios


def _todas_forzadas(df, forzar=None):
    imgs = set(pd.unique(df["imagen"]))
    f = set(perfiles_por_nombre(list(imgs))) | set(PERFIL_FORZAR) | set(forzar or {})
    return imgs <= f


def entrenar_mv12(df_all, peso_correccion=2.0, n_splits_oof=5, fabrica=None, etapa2=True,
                  verbose=True, perfiles_usuario=None, especialistas=True):
    b = entrenar_v10(df_all, peso_correccion, n_splits_oof, fabrica, etapa2, verbose)
    p1 = b.pop("_p1_oof", None)
    try:
        b["linfocitos"] = entrenar_linfocitos(df_all, verbose=verbose)
    except Exception as e:
        b["linfocitos"] = None
        if verbose:
            print(f"[MV12.2] (detector de linfocitos no entrenado: {e})")
    if not PERFIL_HABILITADO:
        return b
    if p1 is None:
        p1 = b["modelo1"].predict_proba(matriz(df_all, b["features1"]))[:, 1]
    D = tabla_descriptores_perfil(df_all, p1)
    reg = [puntajes_perfil_reglas(r) for _, r in D.iterrows()]
    D["perfil_auto"] = [max(x, key=x.get) if np.isfinite(D.loc[k, list(PERFIL_DESCRIPTORES)].to_numpy(float)).all()
                        else PERFIL_INDETERMINADO for k, x in enumerate(reg)]
    for p in PERFILES:
        D[f"reglas_{p.split('_')[0]}"] = [round(x[p], 3) for x in reg]
    usu = dict(perfiles_por_nombre(D["imagen"]))
    usu.update({str(k): normalizar_perfil(v) for k, v in (perfiles_usuario or {}).items()})
    D["perfil"] = [usu.get(i) or a for i, a in zip(D["imagen"], D["perfil_auto"])]
    D["origen_perfil"] = [("tu (perfiles_imagen.csv)" if str(i) in (perfiles_usuario or {}) else "prefijo del nombre")
                          if usu.get(i) else "automatico" for i in D["imagen"]]
    clf = ClasificadorPerfil().fit(D, D["perfil"].to_numpy())
    b["perfiles"] = {"clasificador": clf, "entrenamiento": D, "config": {k: dict(v) for k, v in PERFIL_CONFIG.items()}}
    b["corrector"] = entrenar_corrector(df_all, dict(zip(D["imagen"].astype(str), D["perfil"])),
                                        peso_correccion, verbose=verbose)
    b["especialistas"] = {}
    if verbose:
        print("[MV12] perfiles de las imagenes de entrenamiento:")
        for _, r in D.iterrows():
            print(f"        {str(r['imagen'])[:40]:<40s} {r['perfil']:<32s} ({r['origen_perfil']}; reglas: {r['perfil_auto']})")
        pacs = D.assign(_pac=D["imagen"].astype(str).map(extraer_paciente)).groupby("_pac")["perfil"].nunique()
        mixtas = pacs[pacs > 1]
        if len(mixtas):
            print(f"[MV12] pacientes con imagenes de mas de un perfil: {', '.join(mixtas.index)} "
                  f"(si no es intencional, corrige perfiles_imagen.csv)")
        n_auto = int((D["origen_perfil"] == "automatico").sum())
        if n_auto:
            print(f"[MV12] ATENCION: {n_auto} imagen(es) con perfil AUTOMATICO en el entrenamiento (no encontre el tuyo).")
    if especialistas:
        _entrenar_especialistas(b, df_all, D, peso_correccion, n_splits_oof, fabrica, etapa2, verbose)
    if PERFIL_V2_HABILITADO:
        try:
            sin_lab = df_all.drop(columns=["label"]) if "label" in df_all.columns else df_all
            r0 = predecir_completo(b, sin_lab, respetar_anotaciones=False, _pasada1=True,
                                   perfil_forzado=dict(zip(D["imagen"].astype(str), D["perfil"])))
            D2 = tabla_descriptores_perfil_tumoral(df_all, r0["clase"])
            usu_ok = D["origen_perfil"].astype(str) != "automatico"
            pmap = dict(zip(D.loc[usu_ok, "imagen"].astype(str), D.loc[usu_ok, "perfil"]))
            D2["perfil"] = D2["imagen"].astype(str).map(pmap)
            clf2 = ClasificadorPerfilV2().fit(D2, D2["perfil"].to_numpy())
            try:
                DL2 = tabla_descriptores_libres(df_all)
                DL2["perfil"] = DL2["imagen"].astype(str).map(pmap)
                clf2.ref_libre = DL2[DL2["perfil"].map(normalizar_perfil).isin(PERFILES)].reset_index(drop=True)
            except Exception as e:
                if verbose:
                    print(f"[MV12.2] (referencias libres no calculadas: {e})")
            b["perfiles"]["clasificador_v2"] = clf2
            b["perfiles"]["entrenamiento_v2"] = D2
            try:
                Xv = tabla_descriptores_nucleo(df_all, r0["clase"]).merge(tabla_descriptores_libres(df_all),
                                                                          on="imagen", how="left")
                Xv["perfil"] = Xv["imagen"].astype(str).map(pmap)
                Xv = Xv[Xv["perfil"].map(normalizar_perfil).isin(PERFILES)].copy()
                Xv["paciente"] = Xv["imagen"].map(extraer_paciente); Xv["origen"] = "entrenamiento"
                b["perfiles"]["referencias_v23"] = Xv[["imagen", "paciente", "perfil", "origen",
                                                       *[c for c in PERFIL_V23_COLS if c in Xv]]].reset_index(drop=True)
                if verbose:
                    pv = PerfiladorV23(referencias_v23(b))
                    print(f"[MV12.2] perfilador v2.3: pacientes de referencia por perfil {pv.resumen()} "
                          f"(entrenamiento + biblioteca + paquete); cortes P4 {pv.cortes['p4_p90']}, "
                          f"P2 {pv.cortes['p2_ng']}; P5 {'ACTIVO' if pv.p5_activo else 'solo aviso (< 3 pacientes P5)'}")
            except Exception as e:
                if verbose:
                    print(f"[MV12.2] (referencias v2.3 no calculadas: {e})")
            if verbose:
                print(f"[MV12.2] perfilador v2: referencias {clf2.resumen()}")
        except Exception as e:
            if verbose:
                print(f"[MV12.2] (perfilador v2 no entrenado: {e}; se usaran las referencias del paquete)")
    return b


def _entrenar_especialistas(b, df_all, D, peso_correccion, n_splits_oof, fabrica, etapa2, verbose):
    lab = df_all["label"].isin(ETIQUETAS_VALIDAS).to_numpy()
    imgs_lab = set(df_all.loc[lab, "imagen"])
    for p in PERFILES:
        ip = set(D.loc[D["perfil"] == p, "imagen"])
        n_p = int((lab & df_all["imagen"].isin(ip).to_numpy()).sum())
        if n_p < PERFIL_MIN_CELULAS_ETIQ:
            if verbose and ip:
                print(f"[MV12] {p}: {n_p} celulas etiquetadas (< {PERFIL_MIN_CELULAS_ETIQ}): sin especialista, usa el global")
            continue
        if imgs_lab <= ip:
            continue
        if verbose:
            print(f"[MV12] especialista {p}: {len(ip)} imagen(es), {n_p:,} celulas etiquetadas (peso x{PERFIL_PESO_PROPIO:g})")
        e = entrenar_v10(df_all, peso_correccion, n_splits_oof, fabrica,
                         etapa2 and PERFIL_ESPECIALISTA_ETAPA2, verbose=False,
                         peso_imagen={i: PERFIL_PESO_PROPIO for i in ip})
        e.pop("_p1_oof", None)
        b["especialistas"][p] = e


NIDO_GEO_HABILITADO = True
NIDO_GEO_ENLACE = 1.8
NIDO_GEO_RADIO_DISCO = 0.6
NIDO_GEO_CIERRE = 0.5
NIDO_GEO_RADIO_COB = 2.5
NIDO_GEO_COB_INTERIOR = 0.625
NIDO_GEO_COB_PERIFERIA = 0.25
INF_NIDO_FRAC_AREA = 0.60
INF_NIDO_PEQ_TOL_HEMA = 0.5
INF_NIDO_P_TIPO = 0.50
INF_NIDO_P_TIPO_PERIFERIA = 0.60
INF_NIDO_ELONG_MIN = 0.85
INF_NIDO_FUSI_FRAC_AREA = 0.90
INF_NIDO_TUMORAL_FRAC_AREA = 0.80
INF_NIDO_LINF_Z_OSCURA = 0.5
INF_NIDO_P_TIPO_ALTA = 0.75
INF_NIDO_DAB_MIN = 0.12


def _disco(r):
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    return (xx * xx + yy * yy) <= r * r


def geometria_nidos(xy, es_t, min_celulas):
    from scipy.sparse.csgraph import connected_components
    T = np.where(np.asarray(es_t, bool))[0]
    if len(T) < max(min_celulas, 10):
        return None
    dd, _ = cKDTree(xy[T]).query(xy[T], k=2)
    s = float(np.median(dd[:, 1]))
    if not s > 0:
        return None
    L = NIDO_GEO_ENLACE * s
    pr = cKDTree(xy[T]).query_pairs(L, output_type="ndarray")
    A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(T), len(T)))
    _, lab = connected_components(A, directed=False)
    N = T[np.bincount(lab)[lab] >= min_celulas]
    if not len(N):
        return None
    paso = max(s / 3.0, 1.0)
    lo = xy.min(0) - 3 * L
    forma = (int((xy[:, 1].max() + 3 * L - lo[1]) / paso) + 2, int((xy[:, 0].max() + 3 * L - lo[0]) / paso) + 2)
    idx = lambda P: (((P[:, 1] - lo[1]) / paso).astype(int), ((P[:, 0] - lo[0]) / paso).astype(int))
    marca = np.zeros(forma, bool); marca[idx(xy[N])] = True
    mask = _ndi.distance_transform_edt(~marca) * paso <= NIDO_GEO_RADIO_DISCO * L
    mask = _ndi.binary_closing(mask, structure=_disco(max(1, int(round(NIDO_GEO_CIERRE * L / paso)))))
    mask = _ndi.binary_fill_holes(mask)
    lab_m, n_nidos = _ndi.label(mask)
    din = _ndi.distance_transform_edt(mask) * paso
    dout = _ndi.distance_transform_edt(~mask) * paso
    iy, ix = idx(xy)
    dentro = mask[iy, ix]
    prof = np.where(dentro, din[iy, ix], -dout[iy, ix]) / s
    nido_N = lab_m[idx(xy[N])]
    _, jn = cKDTree(xy[N]).query(xy, k=1)
    nido = np.where(lab_m[iy, ix] > 0, lab_m[iy, ix], nido_N[jn])
    return {"s": s, "prof": prof, "nido": nido, "n_nidos": int(n_nidos), "N": N, "nido_N": nido_N}


def infiltrantes_por_nido(df, clase, p_tipo, dab_pos, indice_inf, perfil_img=None, protegidas=None, marcador=None,
                          anotadas_inf=None):
    clase = np.asarray(clase, object).copy(); n_tot = len(df)
    cambio = np.zeros(n_tot, bool); ubic = np.array([""] * n_tot, dtype=object)
    protegidas = np.zeros(n_tot, bool) if protegidas is None else np.asarray(protegidas, bool)
    anotadas_inf = np.zeros(n_tot, bool) if anotadas_inf is None else np.asarray(anotadas_inf, bool)
    revertidas = np.zeros(n_tot, bool)
    p_tipo = np.nan_to_num(np.asarray(p_tipo, float), nan=0.0)
    dab_pos = np.zeros(n_tot, bool) if dab_pos is None else np.asarray(dab_pos, bool)
    perfil_img = perfil_img or {}
    marcador = tipo_marcador(marcador, df)
    diag = []
    req = ("c_area_rel", "c_hema_dif", "centroid_x", "centroid_y")
    if not NIDO_GEO_HABILITADO or not all(c in df.columns for c in req):
        return clase, cambio, ubic, pd.DataFrame(diag)
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        perf = perfil_img.get(img)
        cfg = PERFIL_CONFIG.get(perf, NIDO_GEO_CONFIG_DEFECTO)
        fila = {"imagen": img, "perfil": perf or "", "modo": cfg["infiltrantes"], "n_nidos": 0,
                "infiltrantes_interior": 0, "infiltrantes_periferia": 0, "espaciado_tumoral_px": np.nan}
        if cfg["infiltrantes"] == "no" or len(m) < 30 or not (np.nanmean(indice_inf[m]) >= INFILTRANTE_INDICE_MIN):
            diag.append(fila); continue
        g = df.iloc[m]; c = clase[m]
        xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
        a = pd.to_numeric(g["c_area_rel"], errors="coerce").to_numpy(float)
        h = pd.to_numeric(g["c_hema_dif"], errors="coerce").to_numpy(float)
        ci = pd.to_numeric(g["c_circularity"], errors="coerce").to_numpy(float) if "c_circularity" in g else np.ones(len(m))
        el = pd.to_numeric(g["c_elong"], errors="coerce").to_numpy(float) if "c_elong" in g else np.zeros(len(m))
        pt, dp = p_tipo[m], dab_pos[m]
        if marcador == "inmune":
            cols_d = [k for k in ("dab_media", "dab_cel_media") if k in g.columns]
            dab_v = (np.nanmax(np.column_stack([pd.to_numeric(g[k], errors="coerce").to_numpy(float)
                                                 for k in cols_d]), axis=1) if cols_d else np.zeros(len(m)))
            dab_v = np.nan_to_num(dab_v, nan=0.0)
        else:
            dab_v = np.zeros(len(m))
        tum = (c == CLASE_TUMOR) & np.isfinite(a) & np.isfinite(h)
        if tum.sum() < 20:
            diag.append(fila); continue
        a_img = float(np.median(a[tum]))
        T = tum & (a > INF_NIDO_FRAC_AREA * a_img) & (pt < INF_NIDO_P_TIPO) & ~dp
        geo = geometria_nidos(xy, T, cfg["nido_min_celulas"])
        if geo is None:
            diag.append(fila); continue
        s, prof, nid = geo["s"], geo["prof"], geo["nido"]
        aN, hN, kN = a[geo["N"]], h[geo["N"]], geo["nido_N"]
        u = np.unique(kN)
        medA = {k: np.median(aN[kN == k]) for k in u}; medH = {k: np.median(hN[kN == k]) for k in u}
        a_t = np.array([medA.get(k, a_img) for k in nid]); h_t = np.array([medH.get(k, np.median(h[T])) for k in nid])
        madH = max(float(np.median(np.abs(h[T] - np.median(h[T])))) * 1.4826, 1e-6)
        i, j, _ = _pares(xy, NIDO_GEO_RADIO_COB * s)
        sel = T[j]; i2, j2 = i[sel], j[sel]
        sec = ((np.arctan2(xy[j2, 1] - xy[i2, 1], xy[j2, 0] - xy[i2, 0]) + np.pi) / (np.pi / 4)).astype(int) % 8
        oc = np.zeros((len(m), 8), bool); oc[i2, sec] = True
        cob = oc.sum(1) / 8.0
        pequena = (np.nan_to_num(a, nan=99) <= INF_NIDO_FRAC_AREA * a_t) & \
                  (np.nan_to_num(h, nan=-9) >= h_t - INF_NIDO_PEQ_TOL_HEMA * madH)
        estromal = pt >= INF_NIDO_P_TIPO
        fusiforme = (np.nan_to_num(el) >= INF_NIDO_ELONG_MIN) & (np.nan_to_num(a, nan=99) <= INF_NIDO_FUSI_FRAC_AREA * a_t)
        dab_debil = (dab_v >= INF_NIDO_DAB_MIN) & (np.nan_to_num(a, nan=99) <= a_t)
        if cfg["candidatas"] == "linfoides":
            oscura = np.nan_to_num(h, nan=-9) >= h_t + INF_NIDO_LINF_Z_OSCURA * madH
            linf_ok = (oscura & (np.nan_to_num(ci) >= LINF_NIDO_CIRC_MIN)) | dp | dab_debil | (pt >= INF_NIDO_P_TIPO_ALTA)
            cand = (pequena & oscura & (np.nan_to_num(ci) >= LINF_NIDO_CIRC_MIN)) | dp | dab_debil
            rev = (c == CLASE_INFILTRANTE) & ~linf_ok & (prof >= 0) & ~anotadas_inf[m]
            clase[m[rev]] = CLASE_TUMOR; revertidas[m[rev]] = True
            c = clase[m]
        else:
            cand = pequena | estromal | fusiforme | dp | dab_debil
        tumoral_claro = (np.nan_to_num(a) >= INF_NIDO_TUMORAL_FRAC_AREA * a_t) & (pt < 0.25) & ~dp & ~dab_debil
        cand &= ~T & ~tumoral_claro & ~protegidas[m] & np.isin(c, [CLASE_TUMOR, CLASE_INCIERTO, CLASE_ESTROMA,
                                                                    CLASE_INFILTRANTE])
        interior = (prof >= 0) & (cob >= NIDO_GEO_COB_INTERIOR)
        periferia = ~interior & (prof >= -cfg["periferia_banda"]) & (cob >= NIDO_GEO_COB_PERIFERIA)
        if cfg["infiltrantes"] == "nido":
            periferia[:] = False
        ub = np.where(interior, "interior", np.where(periferia, "periferia", "")).astype(object)
        ubic[m] = ub
        solo_estromal_debil = estromal & (pt < INF_NIDO_P_TIPO_PERIFERIA) & ~(pequena | fusiforme | dp | dab_debil)
        conv = cand & (interior | (periferia & ~solo_estromal_debil)) & (c != CLASE_INFILTRANTE)
        clase[m[conv]] = CLASE_INFILTRANTE; cambio[m[conv]] = True
        fila["revertidas_a_tumor"] = int(revertidas[m].sum())
        fila.update({"n_nidos": geo["n_nidos"], "espaciado_tumoral_px": round(s, 1),
                     "infiltrantes_interior": int((conv & interior).sum()),
                     "infiltrantes_periferia": int((conv & periferia).sum())})
        diag.append(fila)
    return clase, cambio, ubic, pd.DataFrame(diag)


def indice_para_infiltrantes(indice, df, perfiles_df):
    I = np.asarray(indice, float).copy()
    if perfiles_df is None or not len(perfiles_df):
        return I
    imgs = df["imagen"].to_numpy()
    dud = perfiles_df["dudoso"].astype(bool) if "dudoso" in perfiles_df else pd.Series(False, index=perfiles_df.index)
    for img, p, du in zip(perfiles_df["imagen"], perfiles_df["perfil"], dud):
        cfg = PERFIL_CONFIG.get(p)
        if cfg is None or (du and cfg["infiltrantes"] == "no"):
            continue
        m = imgs == img
        I[m] = 0.0 if cfg["infiltrantes"] == "no" else np.maximum(np.nan_to_num(I[m]), INFILTRANTE_INDICE_MIN + 0.01)
    return I


import re as _re
_PATRON_PERFIL_NOMBRE = _re.compile(r"^(?:norm_)?P([1-5])_", _re.IGNORECASE)


def perfil_desde_nombre(imagen):
    m = _PATRON_PERFIL_NOMBRE.match(str(imagen))
    return PERFILES[int(m.group(1)) - 1] if m else None


PERFIL_USAR_PREFIJO = True


def perfiles_por_nombre(imagenes, forzar_lectura=False):
    out = {}
    if not (PERFIL_USAR_PREFIJO or forzar_lectura):
        return out
    for i in pd.unique(pd.Series(list(imagenes)).astype(str)):
        p = perfil_desde_nombre(i)
        if p:
            out[i] = p
    return out


CORRECCION_HABILITADA = True
CORRECCION_FEATS = (
    "c_log_area_rel", "c_nc_ratio", "c_circularity", "c_elong", "c_solidity",
    "c_hema_dif", "c_hema_std", "c_cito_hema_dif",
    "k_dist_nn3_rel", "v_log_area_s3", "v_grande_s3", "v_circ_s3",
    "v_log_area_s6", "v_grande_s6", "v_log_area_s12", "v_grande_s12", "v_circ_s6",
    "v_nematico_s6", "v_densidad_s6", "v_hema_s6",
    "px_nucleo_frac_s6", "px_hfondo_rel_s6", "a_dist_nido_rel", "a_cobertura_grandes",
)
CORRECCION_MIN_PACIENTES = 2
CORRECCION_MIN_CEL_CLASE = 150
CORRECCION_C = 0.05
CORRECCION_DUDA = 0.0
CORRECCION_RESUELVE = 0.95
CORRECCION_CAMBIO = 0.02
CORRECCION_BOSQUE_DUDOSO = 0.80


class CorrectorPerfil:

    def fit(self, df_all, lab, y, w, perfil_img, verbose=True):
        from sklearn.linear_model import LogisticRegression
        self.feats = [f for f in CORRECCION_FEATS if f in df_all.columns and not (SIN_TINCION and es_feature_tincion(f))]
        X = df_all.loc[lab, self.feats].to_numpy(float)
        self.med = np.nanmedian(X, 0)
        q75, q25 = np.nanpercentile(X, [75, 25], axis=0)
        self.esc = np.where((q75 - q25) > 1e-9, (q75 - q25) / 1.349, np.nanstd(X, 0) + 1e-9)
        Z = self._z(X)
        imgs = df_all.loc[lab, "imagen"].astype(str).to_numpy()
        pac = np.array([extraer_paciente(i) for i in imgs])
        perf = np.array([perfil_img.get(i, "") for i in imgs], dtype=object)
        self.modelos, self.info = {}, {}

        def ajustar(m):
            lr = LogisticRegression(C=CORRECCION_C, class_weight="balanced", max_iter=500)
            lr.fit(Z[m], y[m], sample_weight=w[m])
            return lr
        self.modelos["general"] = ajustar(np.ones(len(y), bool))
        self.info["general"] = {"pacientes": len(set(pac)), "celulas": int(len(y))}
        for p in PERFILES:
            m = perf == p
            n_pac = len(set(pac[m])); nT = int((y[m] == 1).sum()); nS = int((y[m] == 0).sum())
            if n_pac >= CORRECCION_MIN_PACIENTES and min(nT, nS) >= CORRECCION_MIN_CEL_CLASE:
                self.modelos[p] = ajustar(m)
                self.info[p] = {"pacientes": n_pac, "celulas": int(m.sum()), "juez": "propio"}
            else:
                self.info[p] = {"pacientes": n_pac, "celulas": int(m.sum()),
                                "juez": "general (pocos pacientes/celulas)"}
        if verbose:
            for p in PERFILES:
                print(f"[MV12.1] corrector {p}: {self.info[p]['juez']} "
                      f"({self.info[p]['pacientes']} pacientes, {self.info[p]['celulas']:,} celulas)")
        return self

    def _z(self, X):
        Z = (np.asarray(X, float) - self.med) / self.esc
        return np.clip(np.nan_to_num(Z, nan=0.0), -5, 5)

    def tabla_pesos(self):
        filas = []
        for nombre, lr in self.modelos.items():
            for f, c in zip(self.feats, lr.coef_[0]):
                filas.append({"perfil": nombre, "caracteristica": f, "peso": round(float(c), 4),
                              "empuja_a": "Tumor" if c > 0 else "Estroma"})
        T = pd.DataFrame(filas)
        T["abs"] = T["peso"].abs()
        return T.sort_values(["perfil", "abs"], ascending=[True, False]).drop(columns="abs")

    def predecir(self, df, perfil_cel):
        Z = self._z(df.reindex(columns=self.feats).to_numpy(float))
        p = self.modelos["general"].predict_proba(Z)[:, 1]
        perfil_cel = np.asarray(perfil_cel, dtype=object)
        for nombre, lr in self.modelos.items():
            if nombre == "general":
                continue
            m = perfil_cel == nombre
            if m.any():
                p[m] = lr.predict_proba(Z[m])[:, 1]
        return p


def entrenar_corrector(df_all, perfil_img, peso_correccion=2.0, verbose=True):
    if not CORRECCION_HABILITADA:
        return None
    lab = df_all["label"].isin(ETIQUETAS_VALIDAS).to_numpy()
    if lab.sum() < 2 * CORRECCION_MIN_CEL_CLASE:
        return None
    y = _y_de(df_all, lab)
    if len(np.unique(y)) < 2:
        return None
    w = pesos_muestra(df_all.loc[lab], peso_correccion)
    return CorrectorPerfil().fit(df_all, lab, y, w, perfil_img, verbose=verbose)


def aplicar_correccion(clase, p_bosque, p_juez, intocables):
    clase = np.asarray(clase, object).copy()
    pj = np.asarray(p_juez, float); pb = np.asarray(p_bosque, float)
    ok = ~np.asarray(intocables, bool) & np.isfinite(pj)
    cod = np.array([""] * len(clase), dtype=object)
    T, S, I = clase == CLASE_TUMOR, clase == CLASE_ESTROMA, clase == CLASE_INCIERTO
    t2s = ok & T & (pj <= CORRECCION_CAMBIO) & (pb < CORRECCION_BOSQUE_DUDOSO)
    s2t = ok & S & (pj >= 1 - CORRECCION_CAMBIO) & (pb > 1 - CORRECCION_BOSQUE_DUDOSO)
    t2i = ok & T & ~t2s & (pj <= CORRECCION_DUDA)
    s2i = ok & S & ~s2t & (pj >= 1 - CORRECCION_DUDA)
    i2t = ok & I & (pj >= CORRECCION_RESUELVE)
    i2s = ok & I & (pj <= 1 - CORRECCION_RESUELVE)
    for m, nueva, c in ((t2s, CLASE_ESTROMA, "T->S"), (s2t, CLASE_TUMOR, "S->T"), (t2i, CLASE_INCIERTO, "T->I"),
                        (s2i, CLASE_INCIERTO, "S->I"), (i2t, CLASE_TUMOR, "I->T"), (i2s, CLASE_ESTROMA, "I->S")):
        clase[m] = nueva; cod[m] = c
    return clase, cod


PERFIL_PX_VERSION = "px2"
PERFIL_PX_ANCHO_REF = 2592
PERFIL_PX_MAX_PIXELES = 8e6
PERFIL_PX_FEATS = ("dens", "nuc_frac", "stroma_frac", "sheet_frac", "log_comp", "log_grupo_big",
                   "aisl_big", "esp_rel")
PERFIL_PX_DESCRIPCION_FEATS = {
    "dens": "nucleos por 10,000 px2 de tejido (celularidad)",
    "nuc_frac": "fraccion del tejido cubierta por nucleo",
    "stroma_frac": "fraccion del tejido pobre en nucleos (estroma)",
    "sheet_frac": "fraccion del tejido en zonas densas (laminas/nidos)",
    "log_comp": "tamano de las zonas densas (log px2, ponderado): nidos grandes vs pequenos",
    "log_grupo_big": "tamano tipico (log n) de los grupos de nucleos grandes conectados",
    "aisl_big": "fraccion de nucleos grandes aislados (grupos < 4)",
    "esp_rel": "distancia al nucleo vecino / tamano del nucleo (dispersion)",
}
PERFIL_PX_REGLAS = {
    "disperso": {"esp_rel": (1.7, 2.0), "aisl_big": (0.40, 0.55), "log_comp": (8.3, 7.6), "log_grupo_big": (1.9, 1.3)},
    "celular": {"dens": (11.5, 14.0), "stroma_frac": (0.52, 0.38), "nuc_frac": (0.15, 0.17)},
    "pequenas": {"dens": (15.5, 18.0)},
}
PERFIL_PX_PESO_REFERENCIAS = 0.25
PERFIL_PX_PESO_REF_MAX = 0.6
PERFIL_PX_CONFIANZA_REVISAR = 0.60
PERFIL_PX_REFERENCIAS = [
    ("P1", "ref1_todo", 10.64, 0.1417, 0.5833, 0.1491, 11.47, 2.708, 0.2841, 1.573),
    ("P1", "ref1_00", 13.14, 0.173, 0.4354, 0.1984, 10.27, 2.485, 0.252, 1.462),
    ("P1", "ref1_01", 12.58, 0.1491, 0.4956, 0.1199, 8.791, 2.303, 0.3122, 1.683),
    ("P1", "ref1_10", 11.31, 0.143, 0.5846, 0.1411, 10.37, 1.946, 0.3989, 1.695),
    ("P1", "ref1_11", 11.36, 0.1703, 0.5085, 0.2364, 11.77, 5.971, 0.1696, 1.409),
    ("P1", "ref2_todo", 10.7, 0.1382, 0.5609, 0.1324, 9.78, 2.639, 0.2455, 1.56),
    ("P1", "ref2_00", 9.879, 0.09082, 0.7387, 0.04069, 8.379, 1.099, 0.6041, 1.83),
    ("P1", "ref2_01", 12.94, 0.1775, 0.3642, 0.1638, 9.477, 3.091, 0.1773, 1.444),
    ("P1", "ref2_10", 12.94, 0.1777, 0.3997, 0.1981, 10.16, 3.045, 0.2146, 1.559),
    ("P1", "ref2_11", 11.96, 0.1409, 0.5732, 0.1298, 9.776, 2.197, 0.2956, 1.626),
    ("P2", "ref3_todo", 9.467, 0.06482, 0.7886, 0.01632, 7.204, 0.6931, 0.7009, 2.509),
    ("P2", "ref3_00", 9.5, 0.06844, 0.7699, 0.01375, 6.613, 0.6931, 0.7598, 2.398),
    ("P2", "ref3_01", 6.312, 0.0489, 0.8666, 0.02648, 7.349, 0, 0.7016, 3.092),
    ("P2", "ref3_10", 12.4, 0.08073, 0.7056, 0.0166, 6.192, 0.6931, 0.7465, 2.486),
    ("P2", "ref3_11", 10.54, 0.07139, 0.7652, 0.01515, 7.415, 0.6931, 0.7224, 2.435),
    ("P2", "ref4_todo", 10.35, 0.09493, 0.6962, 0.04174, 7.303, 1.099, 0.6539, 2.145),
    ("P2", "ref4_00", 10.77, 0.08283, 0.747, 0.03863, 7.519, 0.6931, 0.7645, 2.562),
    ("P2", "ref4_01", 11.1, 0.09462, 0.6912, 0.03771, 6.919, 1.099, 0.6351, 2.12),
    ("P2", "ref4_10", 11.56, 0.1165, 0.586, 0.0564, 7.037, 1.099, 0.5516, 2.003),
    ("P2", "ref4_11", 10.26, 0.09119, 0.7237, 0.03687, 7.632, 0.6931, 0.7222, 2.19),
    ("P2", "ref5_todo", 10.45, 0.1026, 0.6767, 0.0681, 7.443, 1.099, 0.5354, 2.116),
    ("P2", "ref5_00", 11.1, 0.1067, 0.6656, 0.07167, 7.421, 1.099, 0.5151, 2.004),
    ("P2", "ref5_01", 11.11, 0.1501, 0.4695, 0.1641, 7.65, 1.386, 0.4706, 1.933),
    ("P2", "ref5_10", 8.631, 0.05431, 0.8896, 0.009588, 7.056, 0.6931, 0.7962, 3.018),
    ("P2", "ref5_11", 10.13, 0.12, 0.5955, 0.08494, 7.242, 1.386, 0.4759, 1.891),
    ("P3", "ref6_todo", 16.36, 0.2369, 0.1859, 0.3155, 10.01, 5.753, 0.04101, 1.285),
    ("P3", "ref6_00", 19.6, 0.259, 0.1504, 0.4016, 10.55, 5.645, 0.06696, 1.296),
    ("P3", "ref6_01", 18.36, 0.2553, 0.08495, 0.3326, 9.743, 6.337, 0.01995, 1.247),
    ("P3", "ref6_10", 17.08, 0.2354, 0.1617, 0.295, 8.84, 4.625, 0.06215, 1.342),
    ("P3", "ref6_11", 17.68, 0.2576, 0.1255, 0.3707, 9.586, 4.454, 0.03564, 1.286),
    ("P3", "ref7_todo", 14.03, 0.1676, 0.3595, 0.1154, 8.981, 4.007, 0.1468, 1.533),
    ("P3", "ref7_00", 19.08, 0.2095, 0.2268, 0.223, 8.875, 4.263, 0.1336, 1.471),
    ("P3", "ref7_01", 9.205, 0.0932, 0.6749, 0.02528, 6.913, 1.792, 0.345, 1.841),
    ("P3", "ref7_10", 17.52, 0.2152, 0.2014, 0.2213, 8.844, 3.332, 0.1402, 1.561),
    ("P3", "ref7_11", 14.1, 0.1507, 0.4519, 0.1211, 8.688, 2.565, 0.2157, 1.689),
    ("P4", "ref8_todo", 17.15, 0.2478, 0.2006, 0.3469, 10.13, 4.466, 0.1001, 1.335),
    ("P4", "ref8_00", 18.5, 0.2632, 0.19, 0.3869, 9.719, 3.296, 0.1365, 1.368),
    ("P4", "ref8_01", 21.79, 0.3311, 0.05953, 0.5922, 10.55, 6.295, 0.03977, 1.243),
    ("P4", "ref8_10", 16.52, 0.2236, 0.2298, 0.268, 10.29, 2.773, 0.1309, 1.362),
    ("P4", "ref8_11", 17.82, 0.2214, 0.226, 0.2645, 8.542, 2.944, 0.1917, 1.414),
    ("P4", "ref9_todo", 19.99, 0.2183, 0.1791, 0.2141, 10.83, 8.171, 0.05082, 1.374),
    ("P4", "ref9_00", 21.7, 0.246, 0.1187, 0.3044, 10.27, 6.781, 0.04647, 1.375),
    ("P4", "ref9_01", 22.68, 0.2, 0.2135, 0.1519, 9.668, 5.746, 0.1011, 1.469),
    ("P4", "ref9_10", 20.23, 0.232, 0.1333, 0.2551, 10.26, 6.799, 0.03458, 1.338),
    ("P4", "ref9_11", 20.67, 0.2341, 0.1332, 0.2456, 10.11, 7.077, 0.04153, 1.333),
]


def _otsu(x, bins=256):
    h, e = np.histogram(x, bins=bins)
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h); w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    return c[np.argmax(w0 * w1 * (m0 - m1) ** 2)]


def nucleos_por_pixeles(rgb):
    rgb = rgb.astype(np.float32)
    s = rgb.sum(2)
    bg = np.maximum(rgb[s >= np.percentile(s, 97)].mean(0), 1.0)
    od = np.clip(-np.log10(np.clip(rgb, 1, None) / bg), 0, None)
    h, dab = _estimar_h(od)
    r = np.cross(h, dab); r /= np.linalg.norm(r)
    H = np.clip((od.reshape(-1, 3) @ np.linalg.inv(np.vstack([h, dab, r])))[:, 0].reshape(od.shape[:2]), 0, None)
    tejido = od.sum(2) > 0.06
    Hs = _ndi.gaussian_filter(H, 1.0)
    thr = _otsu(Hs[tejido]) if tejido.sum() > 1000 else np.percentile(Hs, 80)
    mask = _ndi.binary_fill_holes(_ndi.binary_opening(Hs > thr, iterations=1))
    dist = _ndi.gaussian_filter(_ndi.distance_transform_edt(mask), 1.0)
    pk = (dist == _ndi.maximum_filter(dist, size=5)) & (dist >= 1.5) & mask
    lp, n = _ndi.label(pk)
    if n == 0:
        return pd.DataFrame(columns=["centroid_x", "centroid_y", "area", "hema", "ratio"])
    _, (iy, ix) = _ndi.distance_transform_edt(lp == 0, return_indices=True)
    lab = lp[iy, ix] * mask
    idx = np.arange(1, n + 1)
    uno = np.ones(H.shape, np.float32)
    area = _ndi.sum(uno, lab, idx)
    cy, cx = np.array(_ndi.center_of_mass(uno, lab, idx)).T
    yy, xx = np.indices(H.shape)
    syy = _ndi.sum(yy.astype(float) ** 2, lab, idx) / np.maximum(area, 1) - cy ** 2
    sxx = _ndi.sum(xx.astype(float) ** 2, lab, idx) / np.maximum(area, 1) - cx ** 2
    sxy = _ndi.sum((xx * yy).astype(float), lab, idx) / np.maximum(area, 1) - cx * cy
    tr = sxx + syy; det = sxx * syy - sxy ** 2
    disc = np.sqrt(np.maximum(tr ** 2 / 4 - det, 0))
    l1 = tr / 2 + disc; l2 = np.maximum(tr / 2 - disc, 1e-6)
    d = pd.DataFrame({"centroid_x": cx, "centroid_y": cy, "area": area,
                      "hema": _ndi.mean(H, lab, idx), "hema_std": _ndi.standard_deviation(H, lab, idx),
                      "ratio": np.sqrt(l2 / np.maximum(l1, 1e-6))})
    return d[d.area >= 8].reset_index(drop=True)


def _abrir_rgb(ruta, max_px=PERFIL_PX_MAX_PIXELES):
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    try:
        im = Image.open(ruta)
        im.draft("RGB", (int(np.sqrt(max_px * 4 / 3)), int(np.sqrt(max_px * 3 / 4))))
        im = im.convert("RGB")
    except Exception:
        try:
            import tifffile
            a = tifffile.imread(ruta, level=0) if False else tifffile.imread(ruta)
            if a.ndim == 3 and a.shape[0] in (3, 4) and a.shape[-1] not in (3, 4):
                a = np.moveaxis(a, 0, -1)
            im = Image.fromarray(np.asarray(a)[..., :3].astype(np.uint8))
        except Exception:
            return None
    f = min(1.0, np.sqrt(max_px / (im.width * im.height)))
    if f < 1:
        im = im.resize((max(1, int(im.width * f)), max(1, int(im.height * f))), Image.BILINEAR)
    return np.asarray(im)


def _hematoxilina_px(rgb):
    rgb = rgb.astype(np.float32)
    s = rgb.sum(2)
    bg = np.maximum(rgb[s >= np.percentile(s, 97)].mean(0), 1.0)
    od = np.clip(-np.log10(np.clip(rgb, 1, None) / bg), 0, None)
    h, dab = _estimar_h(od)
    r = np.cross(h, dab); r /= np.linalg.norm(r)
    return np.clip((od.reshape(-1, 3) @ np.linalg.inv(np.vstack([h, dab, r])))[:, 0].reshape(od.shape[:2]), 0, None)


def escala_nuclear_px(rgb, max_px=0.8e6):
    H = _hematoxilina_px(rgb)
    f = min(1.0, np.sqrt(max_px / H.size))
    if f < 1:
        H = _ndi.zoom(H, f, order=1)
    sig = np.geomspace(0.8, 20, 28)
    r = np.array([np.percentile(-s * s * _ndi.gaussian_laplace(H, s), 99) for s in sig])
    k = int(np.argmax(r))
    if 0 < k < len(sig) - 1:
        y0, y1, y2 = r[k - 1], r[k], r[k + 1]
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        ls = np.log(sig)
        s_k = float(np.exp(ls[k] + np.clip(d, -1, 1) * (ls[1] - ls[0])))
    else:
        s_k = float(sig[k])
    return s_k / f


def _rampa_px(x, lo, hi):
    if not np.isfinite(x):
        return 0.5
    return float(np.clip((x - lo) / (hi - lo), 0.0, 1.0))


def descriptores_imagen_px(rgb):
    from scipy.sparse.csgraph import connected_components
    g = nucleos_por_pixeles(rgb)
    if len(g) < 50:
        return None
    rgbf = rgb.astype(np.float32)
    s = rgbf.sum(2)
    bg = np.maximum(rgbf[s >= np.percentile(s, 97)].mean(0), 1.0)
    od = np.clip(-np.log10(np.clip(rgbf, 1, None) / bg), 0, None).sum(2)
    tej = _ndi.binary_opening(_ndi.gaussian_filter(od, 2) > 0.08, iterations=2)
    H = _hematoxilina_px(rgb)
    Hs = _ndi.gaussian_filter(H, 1.0)
    thr = _otsu(Hs[tej]) if tej.sum() > 1000 else np.percentile(Hs, 80)
    nuc = _ndi.binary_fill_holes(_ndi.binary_opening(Hs > thr, iterations=1)) & tej
    ta = max(int(tej.sum()), 1)
    a = g["area"].to_numpy(float)
    aref = float(np.median(np.sort(a)[:max(5, int(0.3 * len(a)))]))
    big = a >= FACTOR_GRANDE * aref
    loc = _ndi.gaussian_filter(nuc.astype(float), 15) / (_ndi.gaussian_filter(tej.astype(float), 15) + 1e-6)
    denso = (loc >= 0.30) & tej
    F = {"dens": 1e4 * len(g) / ta, "nuc_frac": nuc.sum() / ta,
         "stroma_frac": ((loc < 0.12) & tej).sum() / ta, "sheet_frac": denso.sum() / ta}
    lab, n = _ndi.label(denso)
    if n:
        sz = np.bincount(lab.ravel())[1:]
        F["log_comp"] = float(np.log(np.average(sz, weights=sz) + 1))
    else:
        F["log_comp"] = 0.0
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    if big.sum() > 10:
        pr = cKDTree(xy[big]).query_pairs(2.5 * 2 * np.sqrt(aref / np.pi) * 1.8, output_type="ndarray")
        A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(int(big.sum()),) * 2)
        _, l = connected_components(A, directed=False)
        t = np.bincount(l)[l]
        F["log_grupo_big"] = float(np.log(np.median(t)))
        F["aisl_big"] = float((t < 4).mean())
    else:
        F["log_grupo_big"], F["aisl_big"] = 0.0, 1.0
    d1, _ = cKDTree(xy).query(xy, k=2)
    F["esp_rel"] = float(np.median(d1[:, 1] / np.sqrt(a)))
    F["n_nucleos"] = int(len(g))
    return {k: (round(float(v), 5) if k != "n_nucleos" else v) for k, v in F.items()}


def puntajes_perfil_px(F):
    R = PERFIL_PX_REGLAS
    m = lambda grupo: float(np.mean([_rampa_px(float(F[k]), lo, hi) for k, (lo, hi) in R[grupo].items()]))
    disperso, celular, peq = m("disperso"), m("celular"), m("pequenas")
    s = {P1: (1 - disperso) * (1 - celular), P2: disperso * (1 - celular),
         P3: celular * (1 - peq), P4: celular * peq}
    v = np.array([s[p] + 0.02 if p in s else 0.0 for p in PERFILES])
    return dict(zip(PERFILES, v / v.sum()))


def tabla_referencias_px(extra=None):
    filas = [{"perfil": normalizar_perfil(r[0]), "nombre": r[1], **dict(zip(PERFIL_PX_FEATS, r[2:]))}
             for r in PERFIL_PX_REFERENCIAS]
    for p, nom, F in (extra or []):
        pn = normalizar_perfil(p)
        if pn and F is not None and all(np.isfinite(float(F.get(k, np.nan))) for k in PERFIL_PX_FEATS):
            filas.append({"perfil": pn, "nombre": nom, **{k: float(F[k]) for k in PERFIL_PX_FEATS}})
    return pd.DataFrame(filas)


def vecinos_perfil_px(F, R, k=5, excluir=None):
    if excluir is not None:
        R = R[R["nombre"] != excluir]
    X = R[list(PERFIL_PX_FEATS)].to_numpy(float)
    sd = X.std(0) + 1e-9
    z = (X - np.array([float(F[f]) for f in PERFIL_PX_FEATS])) / sd
    d = np.sqrt((z ** 2).mean(1))
    p = dict.fromkeys(PERFILES, 0.0)
    for j in np.argsort(d)[:k]:
        p[R["perfil"].iloc[j]] += 1.0 / (d[j] + 0.1)
    t = sum(p.values()) or 1.0
    return {q: v / t for q, v in p.items()}


def perfil_desde_descriptores_px(F, referencias=None):
    if F is None or not all(np.isfinite(float(F.get(k, np.nan))) for k in PERFIL_PX_FEATS):
        return {"perfil": PERFIL_INDETERMINADO, "confianza": np.nan}
    pr = puntajes_perfil_px(F)
    R = tabla_referencias_px() if referencias is None else referencias
    n_usuario = int((~R["nombre"].astype(str).str.startswith("ref")).sum())
    w = min(PERFIL_PX_PESO_REF_MAX, PERFIL_PX_PESO_REFERENCIAS + 0.01 * n_usuario)
    pv = vecinos_perfil_px(F, R)
    prob = {p: (1 - w) * pr[p] + w * pv[p] for p in PERFILES}
    mejor = max(prob, key=prob.get)
    return {"perfil": mejor, "confianza": round(float(prob[mejor]), 3),
            "perfil_reglas": max(pr, key=pr.get), "perfil_referencias": max(pv, key=pv.get),
            **{"prob_" + p.split("_")[0]: round(float(prob[p]), 3) for p in PERFILES}}


def descriptores_por_ruta_px(ruta=None, rgb=None, factor=None):
    from PIL import Image
    if rgb is None:
        rgb = _abrir_rgb(ruta)
    if rgb is None:
        return None, "no se pudo abrir (formato de lamina completa?)"
    f = float(factor) if factor else PERFIL_PX_ANCHO_REF / float(rgb.shape[1])
    if abs(f - 1) > 0.02:
        im = Image.fromarray(np.ascontiguousarray(rgb))
        rgb = np.asarray(im.resize((max(1, int(im.width * f)), max(1, int(im.height * f))), Image.BILINEAR))
    F = descriptores_imagen_px(rgb)
    return F, ("" if F is not None else "muy pocos nucleos")


def perfil_por_pixeles(ruta=None, rgb=None, referencias=None, factor=None):
    F, motivo = descriptores_por_ruta_px(ruta, rgb, factor)
    if F is None:
        return {"perfil": PERFIL_INDETERMINADO, "motivo": motivo, "version_perfil": PERFIL_PX_VERSION}
    return {**perfil_desde_descriptores_px(F, referencias), **F, "version_perfil": PERFIL_PX_VERSION}


def perfiles_conocidos(ruta_tabla, bundle=None, incluir_paquete=True):
    out = {}
    def _agregar(nombre, perfil, origen):
        p = normalizar_perfil(perfil)
        if p in PERFILES and str(nombre).strip():
            out.setdefault(str(nombre).strip(), (p, origen))
    base = _os.path.dirname(_os.path.abspath(ruta_tabla))
    vistos = set()
    for c in carpetas_cohorte(base):
        for raiz, dirs, files in _os.walk(c):
            if raiz[len(c):].count(_os.sep) >= 2:
                dirs[:] = []
            dirs[:] = [x for x in dirs if x not in _IGNORAR_DIRS and x.lower() not in ("predicciones", "export_celulas")]
            for f in files:
                fp = _os.path.abspath(_os.path.join(raiz, f))
                if f.lower().startswith("perfiles_imagen") and f.lower().endswith(".csv") and fp not in vistos:
                    vistos.add(fp)
                    try:
                        t = pd.read_csv(fp, encoding="utf-8-sig")
                    except Exception:
                        continue
                    if not {"imagen", "perfil"} <= set(t.columns):
                        continue
                    for _, r in t.iterrows():
                        _agregar(r["imagen"], r["perfil"], "tu perfil (cohorte de entrenamiento)")
                        if "imagen_original" in t.columns and pd.notna(r.get("imagen_original")):
                            _agregar(r["imagen_original"], r["perfil"], "tu perfil (cohorte de entrenamiento)")
    D = ((bundle or {}).get("perfiles") or {}).get("entrenamiento")
    if D is not None and len(D):
        ok = D["origen_perfil"].astype(str).str.startswith("automatico") == False if "origen_perfil" in D else [True] * len(D)
        for (_, r), o in zip(D.iterrows(), ok):
            if o:
                _agregar(r["imagen"], r["perfil"], "tu perfil (guardado en el modelo)")
    if incluir_paquete:
        for _, r in referencias_perfil_tumoral().iterrows():
            _agregar(r["imagen"], r["perfil"], "tu perfil (referencia del paquete)")
    return out


def emparejar_nombres(dic, imagenes):
    def claves(n):
        n = str(n).strip(); b = _os.path.basename(n)
        st = b
        for ext in (".ome.tiff", ".ome.tif"):
            if st.lower().endswith(ext):
                st = st[:-len(ext)]
        st = _os.path.splitext(st)[0] if st == b else st
        sin = _re.sub(r"^(?:norm_)?P[0-4]_", "", st, flags=_re.IGNORECASE)
        return [b.lower(), st.lower(), sin.lower()]
    idx = {}
    for k, v in dic.items():
        for c in claves(k):
            idx.setdefault(c, v)
    out = {}
    for im in pd.unique(pd.Series(list(imagenes)).astype(str)):
        for c in claves(im):
            if c in idx:
                out[im] = idx[c]; break
    return out


ESTROMA_LIMITROFE_HABILITADO = True
ESTROMA_LIM_PERFILES = (P1, P2, P3, "")
ESTROMA_LIM_FEATS = ("c_log_area_rel", "c_nc_ratio", "c_circularity", "c_elong", "c_solidity",
                     "c_hema_dif", "c_hema_std", "c_cito_hema_dif")
ESTROMA_LIM_K_ESPACIAL = 10
ESTROMA_LIM_BORDE_MIN = 0.15
ESTROMA_LIM_K = 9
ESTROMA_LIM_UMBRAL = 0.60
ESTROMA_LIM_BONO_PEQ = 0.20
ESTROMA_LIM_TAM_MAX = 1.0
ESTROMA_LIM_P_TIPO_MIN = 0.30
ESTROMA_LIM_MIN_REF = 30
ESTROMA_LIM_MAX_REF = 1500


def estroma_limitrofe(df, clase, p, pt, lab, dpos, perfil_cel):
    n = len(df)
    lim = np.zeros(n, bool); sim = np.full(n, np.nan); peq_out = np.full(n, np.nan)
    feats = [f for f in ESTROMA_LIM_FEATS if f in df.columns]
    if len(feats) < 3 or n < 50:
        return lim, sim, peq_out
    X_all = df[feats].to_numpy(float)
    imgs = df["imagen"].to_numpy()
    lab = np.asarray(lab, object); clase = np.asarray(clase, object)
    p = np.asarray(p, float); pt = np.asarray(pt, float)
    perf = np.asarray(perfil_cel, object)
    area = pd.to_numeric(df.get("c_area_rel", pd.Series(np.ones(n))), errors="coerce").to_numpy(float)
    rng = np.random.default_rng(0)
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        if len(m) < 50 or str(perf[m[0]] or "") not in ESTROMA_LIM_PERFILES:
            continue
        xy = df.iloc[m][["centroid_x", "centroid_y"]].to_numpy(float)
        k = min(ESTROMA_LIM_K_ESPACIAL + 1, len(m))
        _, nn = cKDTree(xy).query(xy, k=k)
        es_s = clase[m] == CLASE_ESTROMA
        frac_s = es_s[nn[:, 1:]].mean(1)
        X = X_all[m]
        ok = np.isfinite(X).all(1)
        ref_s = ok & ((lab[m] == CLASE_ESTROMA) | (es_s & (p[m] <= 0.20)))
        ref_t = ok & ((lab[m] == CLASE_TUMOR) | ((clase[m] == CLASE_TUMOR) & (p[m] >= 0.85) & (frac_s == 0)))
        ref_t &= ~ref_s
        if ref_s.sum() < ESTROMA_LIM_MIN_REF or ref_t.sum() < ESTROMA_LIM_MIN_REF:
            continue
        cand = ok & np.isin(clase[m], [CLASE_TUMOR, CLASE_INCIERTO]) & (lab[m] != CLASE_TUMOR) \
            & ~np.asarray(dpos, bool)[m] & (frac_s >= ESTROMA_LIM_BORDE_MIN)
        med_t = float(np.nanmedian(area[m][ref_t]))
        cand &= ~(area[m] > ESTROMA_LIM_TAM_MAX * med_t)
        if np.isfinite(pt[m]).any():
            cand &= ~(np.nan_to_num(pt[m], nan=1.0) < ESTROMA_LIM_P_TIPO_MIN)
        if not cand.any():
            continue
        i_s = np.where(ref_s)[0]; i_t = np.where(ref_t)[0]
        nref = min(len(i_s), len(i_t), ESTROMA_LIM_MAX_REF)
        i_s = rng.choice(i_s, nref, replace=False); i_t = rng.choice(i_t, nref, replace=False)
        R = np.vstack([X[i_s], X[i_t]]); y = np.r_[np.ones(nref), np.zeros(nref)]
        mu = R.mean(0); sd = R.std(0) + 1e-9
        tree = cKDTree((R - mu) / sd)
        c = np.where(cand)[0]
        _, vec = tree.query((X[c] - mu) / sd, k=min(ESTROMA_LIM_K, len(R)))
        s = y[vec].mean(1)
        a = area[m][c] / max(med_t, 1e-9)
        peq = np.clip((0.9 - a) / (0.9 - 0.5), 0.0, 1.0)
        umbral = ESTROMA_LIM_UMBRAL - ESTROMA_LIM_BONO_PEQ * peq
        sim[m[c]] = s; peq_out[m[c]] = peq
        lim[m[c[s >= umbral]]] = True
    return lim, sim, peq_out


PERFIL_CEL_FEATS = ("dens", "nuc_frac", "stroma_frac", "sheet_frac", "log_comp", "aisl_big", "elong_big", "nc_peq")
PERFIL_CEL_COLUMNAS = ("centroid_x", "centroid_y", "area", "nc_ratio", "circularity", "nuc_elong",
                       "hema_media", "cito_hema_media")


def descriptores_perfil_celulas(g, bin_px=32):
    from scipy.sparse.csgraph import connected_components
    g = g[(g["area"] > 0) & np.isfinite(g["area"])]
    if len(g) < 100:
        return None
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    a = g["area"].to_numpy(float)
    la = np.log(a)
    aref = float(np.median(np.sort(a)[:max(5, int(0.3 * len(a)))]))
    big = a >= 1.8 * aref
    d_ref = 2 * np.sqrt(aref / np.pi)
    W = int(np.ceil(xy[:, 0].max() / bin_px)) + 1; H = int(np.ceil(xy[:, 1].max() / bin_px)) + 1
    cnt = np.zeros((H, W)); area_b = np.zeros((H, W))
    ix = (xy[:, 0] // bin_px).astype(int); iy = (xy[:, 1] // bin_px).astype(int)
    np.add.at(cnt, (iy, ix), 1); np.add.at(area_b, (iy, ix), a)
    tej = _ndi.binary_closing(_ndi.gaussian_filter(cnt, 1.0) > 0.15, iterations=2)
    tej = _ndi.binary_fill_holes(tej) & (_ndi.gaussian_filter(cnt, 2.0) > 0.05)
    ta = max(tej.sum(), 1) * bin_px ** 2
    loc = _ndi.gaussian_filter(area_b, 1.5) / (bin_px ** 2)
    denso = (loc >= 0.20) & tej
    F = {"dens": 1e4 * len(g) / ta, "nuc_frac": a.sum() / ta,
         "stroma_frac": ((loc < 0.08) & tej).sum() / max(tej.sum(), 1), "sheet_frac": denso.sum() / max(tej.sum(), 1)}
    lab, n = _ndi.label(denso)
    if n:
        sz = np.bincount(lab.ravel())[1:] * bin_px ** 2
        F["log_comp"] = float(np.log(np.average(sz, weights=sz) + 1))
    else:
        F["log_comp"] = 0.0
    tree = cKDTree(xy)
    d1, nn = tree.query(xy, k=9)
    F["esp_rel"] = float(np.median(d1[:, 1] / np.sqrt(a)))
    F["frac_big"] = float(big.mean())
    F["iqr_log_area"] = float(np.subtract(*np.percentile(la, [75, 25])))
    nc = g["nc_ratio"].to_numpy(float); circ = g["circularity"].to_numpy(float)
    el = g["nuc_elong"].to_numpy(float); hm = g["hema_media"].to_numpy(float); ch = g["cito_hema_media"].to_numpy(float)
    peq = a <= np.percentile(a, 30)
    if big.sum() > 20:
        F["a_big_rel"] = float(np.median(a[big]) / aref)
        F["nc_big"] = float(np.nanmedian(nc[big])); F["circ_big"] = float(np.nanmedian(circ[big]))
        F["elong_big"] = float(np.nanmedian(el[big])); F["cito_h_big"] = float(np.nanmedian(ch[big]))
        F["h_big_vs_peq"] = float(np.nanmedian(hm[big]) / max(np.nanmedian(hm[peq]), 1e-6))
        F["homofilia_big"] = float(big[nn[big][:, 1:]].mean())
        F["mezcla"] = float((big[nn[~big][:, 1:]].mean(1) >= 0.5).mean())
        db, _ = cKDTree(xy[big]).query(xy[big], k=2)
        s = float(np.median(db[:, 1]))
        F["esp_big_rel"] = s / d_ref
        pr = cKDTree(xy[big]).query_pairs(1.6 * s, output_type="ndarray")
        A = sparse.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(int(big.sum()),) * 2)
        _, l = connected_components(A, directed=False)
        t = np.bincount(l)[l]
        F["log_grupo_big"] = float(np.log(np.median(t))); F["aisl_big"] = float((t < 4).mean())
    else:
        for k in ("a_big_rel", "nc_big", "circ_big", "elong_big", "cito_h_big", "h_big_vs_peq", "homofilia_big",
                  "mezcla", "esp_big_rel", "log_grupo_big"):
            F[k] = np.nan
        F["aisl_big"] = 1.0
    F["nc_peq"] = float(np.nanmedian(nc[peq]))
    F["n_celulas"] = int(len(g))
    return F


FILTRO_TAMANO_HABILITADO = True
FILTRO_TAMANO_VERSION = "v3.5"
_NIVEL2 = {"f_tumor2": 0.50, "f_aref2": 3.0, "z_oscura": 1.0, "ecc_huso": 0.90, "z_huso_min": -0.5}
FILTRO_TAMANO_CONFIG = {
    P1: {"f_aref": 1.4, "f_tumor": 0.45, "f_tumor_palida": 0.35, "contraste_min": 2.0, **_NIVEL2},
    P2: {"f_aref": 1.4, "f_tumor": 0.45, "f_tumor_palida": 0.35, "contraste_min": 2.0, **_NIVEL2},
    P3: {"f_aref": 1.2, "f_tumor": 0.40, "f_tumor_palida": 0.30, "contraste_min": 2.2, **_NIVEL2},
    P4: {"f_aref": 1.3, "f_tumor": 0.50, "f_tumor_palida": 0.50, "contraste_min": 2.2, **_NIVEL2,
         "f_tumor2": 0.0, "f_parecida": 1.6, "p_parecida": 0.35, "f_contexto": 1.6, "f_muy_parecida": 0.0},
    P5: {"f_aref": 1.3, "f_tumor": 0.50, "f_tumor_palida": 0.50, "contraste_min": 2.2, **_NIVEL2,
         "f_tumor2": 0.0, "f_parecida": 1.6, "p_parecida": 0.35, "f_contexto": 1.6, "f_muy_parecida": 0.0},
    "": {"f_aref": 1.2, "f_tumor": 0.40, "f_tumor_palida": 0.30, "contraste_min": 2.2, **_NIVEL2},
}
FILTRO_TAMANO_PARECIDA = True
FILTRO_TAMANO_F_PARECIDA = 1.6
FILTRO_TAMANO_PARECIDA_MIN_ACC = 0.70
FILTRO_TAMANO_F_MUY_PARECIDA = 2.0
FILTRO_TAMANO_P_MUY_PARECIDA = 0.10
FILTRO_TAMANO_CONTEXTO = True
FILTRO_TAMANO_F_CONTEXTO = 2.0
FILTRO_TAMANO_PARECIDA_COLS = ["hema_media", "hema_std", "cito_hema_media", "circularity", "solidity",
                               "nc_ratio", "nuc_elong"]
FILTRO_TAMANO_CONF_MIN = 0.6
FILTRO_TAMANO_BONO_OSCURA = 0.3
FILTRO_TAMANO_FRAC_NIDO = 0.50
FILTRO_TAMANO_K = 10
FILTRO_TAMANO_MIN_REF = 20
FILTRO_TAMANO_TRIM = 1.5
FILTRO_TAMANO_DIAG = []
FILTRO_TAMANO_CASTIGO_PALIDA = False


def _area_nuclear(df):
    for c in ("area", "Nucleus: Area", "Nucleus: Area µm^2", "Nucleus: Area um^2"):
        if c in df.columns:
            return pd.to_numeric(df[c], errors="coerce").to_numpy(float)
    if "c_area_rel" in df.columns:
        return pd.to_numeric(df["c_area_rel"], errors="coerce").to_numpy(float)
    return None


def filtro_tamano(df, clase, perfil_cel, dpos=None, diag=None, conf_perfil=None, linf=None):
    n = len(df)
    inf = np.zeros(n, bool); est = np.zeros(n, bool)
    area = _area_nuclear(df)
    if area is None or n == 0:
        return inf, est
    hema = None
    for col in ("hema_media", "Nucleus: Hematoxylin OD mean", "Nucleus: Hematoxylin: Mean"):
        if col in df.columns:
            hema = pd.to_numeric(df[col], errors="coerce").to_numpy(float); break
    ecc = None
    for col in ("nuc_elong", "eccentricity", "Nucleus: Eccentricity"):
        if col in df.columns:
            ecc = pd.to_numeric(df[col], errors="coerce").to_numpy(float); break
    if ecc is None and {"min_caliper", "max_caliper"} <= set(df.columns):
        r = (pd.to_numeric(df["min_caliper"], errors="coerce") /
             pd.to_numeric(df["max_caliper"], errors="coerce").replace(0, np.nan)).clip(0, 1).to_numpy(float)
        ecc = np.sqrt(1 - r ** 2)
    clase = np.asarray(clase, object)
    perf = np.asarray(perfil_cel, object)
    imgs = df["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        if len(m) < 30:
            continue
        cfg = FILTRO_TAMANO_CONFIG.get(str(perf[m[0]] or ""), FILTRO_TAMANO_CONFIG[""])
        conf_img = (conf_perfil or {}).get(img, np.nan)
        dudoso = bool(np.isfinite(conf_img) and conf_img < FILTRO_TAMANO_CONF_MIN)
        if dudoso and str(perf[m[0]] or "").startswith(("P4", "P5")):
            cfg = FILTRO_TAMANO_CONFIG[""]
        else:
            dudoso = False
        c = clase[m]; a = area[m]
        ok = np.isfinite(a) & (a > 0)
        es_t = (c == CLASE_TUMOR) & ok
        if es_t.sum() < FILTRO_TAMANO_MIN_REF or ok.sum() < 50:
            if diag is not None:
                diag.append({"imagen": img, "perfil": str(perf[m[0]] or ""), "aplica": False,
                             "motivo": f"pocas celulas Tumor ({int(es_t.sum())})"})
            continue
        aa = np.sort(a[ok])
        a_ref = float(np.median(aa[:max(5, int(0.3 * len(aa)))]))
        t_bruto = float(np.median(a[es_t]))
        grande = es_t & (a > FILTRO_TAMANO_TRIM * a_ref)
        t_ref = float(np.median(a[grande])) if grande.sum() >= FILTRO_TAMANO_MIN_REF else t_bruto
        contraste = t_ref / max(a_ref, 1e-9)
        d = {"imagen": img, "perfil": str(perf[m[0]] or "") or "(sin perfil)", "a_ref": round(a_ref, 1),
             "t_ref": round(t_ref, 1), "t_ref_bruto": round(t_bruto, 1), "contraste": round(contraste, 2),
             "contraste_min": cfg["contraste_min"], "aplica": contraste >= cfg["contraste_min"],
             "motivo": "perfil dudoso: configuracion neutra" if dudoso else "", "n_a_infiltrante": 0,
             "n_a_stroma": 0, "n_nivel2": 0, "n_parecida_estroma": 0, "acierto_parecida": np.nan}
        if diag is not None:
            diag.append(d)
        if contraste < cfg["contraste_min"]:
            d["motivo"] = "tumor y celulas pequenas de tamano parecido (contraste bajo)"
            continue
        f_aref = np.full(len(m), cfg["f_aref"])
        if hema is not None:
            h = hema[m]; es_s = (c == CLASE_ESTROMA) & np.isfinite(h)
            if es_s.sum() >= FILTRO_TAMANO_MIN_REF:
                oscura = np.isfinite(h) & (h >= float(np.median(h[es_s])))
                f_aref = np.where(oscura, f_aref + FILTRO_TAMANO_BONO_OSCURA, f_aref)
        tu_inc = np.isin(c, [CLASE_TUMOR, CLASE_INCIERTO]) & ok
        z = None
        if hema is not None:
            h = hema[m]; ht = h[(grande if grande.sum() >= FILTRO_TAMANO_MIN_REF else es_t) & np.isfinite(h)]
            if len(ht) >= FILTRO_TAMANO_MIN_REF:
                med = float(np.median(ht)); de = 1.4826 * float(np.median(np.abs(ht - med)))
                z = (h - med) / max(de, 1e-6)
        f_t = np.full(len(m), cfg["f_tumor"])
        if z is not None and FILTRO_TAMANO_CASTIGO_PALIDA:
            f_t = np.where(np.isfinite(z) & (z < 0), cfg.get("f_tumor_palida", cfg["f_tumor"]), f_t)
        cand = tu_inc & (a <= f_aref * a_ref) & (a <= f_t * t_ref)
        f2 = float(cfg.get("f_tumor2", 0) or 0)
        if f2 > 0 and z is not None:
            rasgo = np.isfinite(z) & (z >= cfg["z_oscura"])
            if ecc is not None:
                e = ecc[m]
                rasgo |= np.isfinite(e) & (e >= cfg["ecc_huso"]) & np.isfinite(z) & (z >= cfg["z_huso_min"])
            cand2 = tu_inc & ~cand & rasgo & (a <= f2 * t_ref) & (a <= cfg["f_aref2"] * a_ref)
            d["n_nivel2"] = int(cand2.sum())
            cand |= cand2
        if FILTRO_TAMANO_PARECIDA:
            cols = [k for k in FILTRO_TAMANO_PARECIDA_COLS if k in df.columns]
            fp = float(cfg.get("f_parecida", FILTRO_TAMANO_F_PARECIDA))
            if len(cols) >= 4:
                Xp = df.iloc[m][cols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
                okp = np.isfinite(Xp).all(1) & ok
                ref_s = okp & np.isin(c, [CLASE_ESTROMA, CLASE_INFILTRANTE]) & (a < 1.8 * a_ref)
                ref_t = okp & (c == CLASE_TUMOR) & ~cand & (a > 2.2 * a_ref)
                cand3 = tu_inc & ~cand & okp & (a <= fp * a_ref) & (a <= 0.6 * t_ref)
                if ref_s.sum() >= 30 and ref_t.sum() >= 30 and cand3.any():
                    mu = Xp[ref_s | ref_t].mean(0); sd = Xp[ref_s | ref_t].std(0) + 1e-9
                    Zs, Zt = (Xp[ref_s] - mu) / sd, (Xp[ref_t] - mu) / sd
                    S = np.cov(np.r_[Zs - Zs.mean(0), Zt - Zt.mean(0)].T) + 0.05 * np.eye(len(cols))
                    w = np.linalg.solve(S, Zt.mean(0) - Zs.mean(0))
                    b = -0.5 * w @ (Zt.mean(0) + Zs.mean(0))
                    sc = lambda Z: Z @ w + b
                    acc = 0.5 * ((sc(Zs) < 0).mean() + (sc(Zt) >= 0).mean())
                    d["acierto_parecida"] = round(float(acc), 3)
                    if acc >= FILTRO_TAMANO_PARECIDA_MIN_ACC:
                        p_lim = float(cfg.get("p_parecida", 0.5))
                        logit = np.log(p_lim / (1 - p_lim))
                        idx3 = np.where(cand3)[0]
                        par = sc((Xp[idx3] - mu) / sd) < logit
                        cand[idx3[par]] = True
                        n_par = int(par.sum())
                        fm = float(cfg.get("f_muy_parecida", FILTRO_TAMANO_F_MUY_PARECIDA) or 0)
                        if fm > 0:
                            cand4 = tu_inc & ~cand & okp & (a <= fm * a_ref) & (a <= 0.65 * t_ref)
                            idx4 = np.where(cand4)[0]
                            lg4 = np.log(FILTRO_TAMANO_P_MUY_PARECIDA / (1 - FILTRO_TAMANO_P_MUY_PARECIDA))
                            par4 = sc((Xp[idx4] - mu) / sd) < lg4
                            cand[idx4[par4]] = True
                            n_par += int(par4.sum())
                        d["n_parecida_estroma"] = n_par
        xy = df.iloc[m][["centroid_x", "centroid_y"]].to_numpy(float)
        d["n_contexto"] = 0
        if FILTRO_TAMANO_CONTEXTO and len(m) > 9:
            fc = float(cfg.get("f_contexto", FILTRO_TAMANO_F_CONTEXTO))
            _, nn9 = cKDTree(xy).query(xy, k=9)
            nn9 = nn9[:, 1:]
            grande_t = (c == CLASE_TUMOR) & ok & (a > 2.2 * a_ref)
            f_big = grande_t[nn9].mean(1)
            f_no = np.isin(c, [CLASE_ESTROMA, CLASE_INFILTRANTE])[nn9].mean(1)
            cand5 = tu_inc & ~cand & ok & (a <= fc * a_ref) & (a <= 0.6 * t_ref) & (f_big < 0.15) & (f_no >= 0.6)
            cand |= cand5
            d["n_contexto"] = int(cand5.sum())
        d["n_linfocito_sup"] = 0
        clave_p = "" if dudoso else str(perf[m[0]] or "")[:2]
        if linf is not None and LINFOCITOS_HABILITADO:
            lc = LINFOCITOS_CONFIG.get({"P1": P1, "P2": P2, "P3": P3, "P4": P4, "P5": P5}.get(clave_p, ""),
                                       LINFOCITOS_CONFIG[""])
            ref = (c == CLASE_TUMOR) & ok & ~cand & (a > LINFOCITOS_AR_TUMOR_REF * a_ref)
            cand6 = tu_inc & ~cand & ok & (a <= lc["f_aref"] * a_ref) & (a <= LINFOCITOS_F_TUMOR * t_ref)
            if ref.sum() >= LINFOCITOS_MIN_REF and cand6.any():
                try:
                    i6 = np.where(cand6)[0]
                    pl = prob_linfocito(linf, df.iloc[m], a, a_ref, ref, solo=i6)
                    s6 = i6[np.isfinite(pl) & (pl >= lc["p_min"])]
                    cand[s6] = True
                    d["n_linfocito_sup"] = int(len(s6))
                except Exception as e:
                    d["motivo"] = (d["motivo"] + "; " if d["motivo"] else "") + f"detector de linfocitos: {e}"
        if not cand.any():
            continue
        k = min(FILTRO_TAMANO_K + 1, len(m))
        _, nn = cKDTree(xy).query(xy[cand], k=k)
        tumor_vec = (c == CLASE_TUMOR) & ~cand
        frac = tumor_vec[nn[:, 1:]].mean(1)
        idx = m[np.where(cand)[0]]
        dentro = frac >= FILTRO_TAMANO_FRAC_NIDO
        if LINFOCITOS_P4_A_STROMA and clave_p in ("P4", "P5"):
            dentro = np.zeros(len(idx), bool)
        inf[idx[dentro]] = True
        est[idx[~dentro]] = True
        d["n_a_infiltrante"] = int(dentro.sum()); d["n_a_stroma"] = int((~dentro).sum())
    return inf, est


LINFOCITOS_HABILITADO = True
LINFOCITOS_VERSION = "v1"
LINFOCITOS_COLS = ["hema_media", "hema_std", "cito_hema_media", "circularity", "solidity", "nc_ratio", "nuc_elong"]
LINFOCITOS_CRUDAS = ["circularity", "nc_ratio", "nuc_elong"]
LINFOCITOS_AR_TUMOR_REF = 2.2
LINFOCITOS_AR_ESTROMA = 2.2
LINFOCITOS_PESO_INFILTRANTE = 5.0
LINFOCITOS_MIN_POS = 30
LINFOCITOS_MIN_REF = 20
LINFOCITOS_F_TUMOR = 0.6
LINFOCITOS_CONFIG = {
    P1: {"p_min": 0.55, "f_aref": 2.0},
    P2: {"p_min": 0.55, "f_aref": 2.0},
    P3: {"p_min": 0.60, "f_aref": 2.0},
    P4: {"p_min": 0.70, "f_aref": 1.6},
    P5: {"p_min": 0.70, "f_aref": 1.6},
    "": {"p_min": 0.60, "f_aref": 2.0},
}
LINFOCITOS_P4_A_STROMA = True


def _x_linfocitos(g, a, a_ref, ref):
    X = [np.log(np.clip(a / max(a_ref, 1e-9), 1e-6, None))]
    for col in LINFOCITOS_COLS:
        v = pd.to_numeric(g[col], errors="coerce").to_numpy(float) if col in g.columns else np.full(len(g), np.nan)
        vr = v[ref & np.isfinite(v)]
        if len(vr) < 3:
            X.append(np.full(len(g), np.nan)); continue
        X.append((v - np.median(vr)) / (np.std(vr, ddof=1) + 1e-9))
    for col in LINFOCITOS_CRUDAS:
        X.append(pd.to_numeric(g[col], errors="coerce").to_numpy(float) if col in g.columns
                 else np.full(len(g), np.nan))
    return np.column_stack(X)


def _aref_imagen(a):
    ok = np.isfinite(a) & (a > 0)
    aa = np.sort(a[ok])
    return float(np.median(aa[:max(5, int(0.3 * len(aa)))])) if len(aa) else np.nan


def entrenar_linfocitos(df_all, verbose=True):
    if not LINFOCITOS_HABILITADO or "label" not in df_all.columns:
        return None
    from sklearn.ensemble import RandomForestClassifier
    area = _area_nuclear(df_all)
    if area is None:
        return None
    lab = df_all["label"].to_numpy(object)
    Xs, ys, ws = [], [], []
    imgs = df_all["imagen"].to_numpy()
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        a = area[m]; a_ref = _aref_imagen(a)
        if not np.isfinite(a_ref):
            continue
        ar = a / a_ref; L = lab[m]
        ref = (L == CLASE_TUMOR) & np.isfinite(a) & (ar > LINFOCITOS_AR_TUMOR_REF)
        if ref.sum() < LINFOCITOS_MIN_REF:
            continue
        pos = (L == CLASE_INFILTRANTE) | ((L == CLASE_ESTROMA) & (ar < LINFOCITOS_AR_ESTROMA))
        neg = L == CLASE_TUMOR
        sel = pos | neg
        if not sel.any():
            continue
        X = _x_linfocitos(df_all.iloc[m], a, a_ref, ref)[sel]
        ok = np.isfinite(X).all(1)
        Xs.append(X[ok]); ys.append(pos[sel][ok].astype(int))
        ws.append(np.where(L[sel][ok] == CLASE_INFILTRANTE, LINFOCITOS_PESO_INFILTRANTE, 1.0))
    if not Xs:
        return None
    X = np.vstack(Xs); y = np.concatenate(ys); w = np.concatenate(ws)
    n_inf = int((w > 1).sum()); n_pos = int(y.sum())
    if n_pos < LINFOCITOS_MIN_POS or (len(y) - n_pos) < LINFOCITOS_MIN_POS:
        if verbose:
            print(f"[MV12.2] detector de linfocitos: pocas celulas ({n_pos} positivas); no se entrena")
        return None
    m = RandomForestClassifier(n_estimators=300, min_samples_leaf=5, class_weight="balanced",
                               n_jobs=NUCLEOS, random_state=0).fit(X, y, sample_weight=w)
    if verbose:
        print(f"[MV12.2] detector de linfocitos {LINFOCITOS_VERSION}: {n_inf:,} Infiltrante + "
              f"{n_pos - n_inf:,} Stroma pequenas (positivas) vs {len(y) - n_pos:,} Tumor")
    return {"modelo": m, "version": LINFOCITOS_VERSION, "n_infiltrante": n_inf,
            "n_stroma": n_pos - n_inf, "n_tumor": int(len(y) - n_pos)}


def prob_linfocito(linf, g, a, a_ref, ref, solo=None):
    X = _x_linfocitos(g, a, a_ref, ref)
    if solo is not None:
        X = X[solo]
    p = np.full(len(X), np.nan)
    ok = np.isfinite(X).all(1)
    if ok.any():
        mod = linf["modelo"]
        k = list(mod.classes_).index(1)
        p[ok] = mod.predict_proba(X[ok])[:, k]
    return p


RESUMEN_CELULA = ["centroid_x", "centroid_y", "area", "perimeter", "circularity", "solidity", "max_caliper",
                  "min_caliper", "cel_area", "nc_ratio", "hema_media", "hema_std", "cito_hema_media", "nuc_elong"]
_RES_ETIQ = {CLASE_ESTROMA: 0, CLASE_TUMOR: 1, CLASE_INFILTRANTE: 2}
_RES_CLASE = {CLASE_ESTROMA: 0, CLASE_TUMOR: 1, CLASE_INFILTRANTE: 2, CLASE_INCIERTO: 3}
_RES_EXCLUIR = ("dab", "rescatada", "es_correccion", "origen", "prob_", "pred_", "clase")


def exportar_resumen_perfil(df, carpeta, clase=None, perfiles_csv=None, descriptores=None, muestra=1.0,
                            verbose=True, prefijo="[resumen]"):
    import zipfile
    import shutil
    salida = _os.path.join(carpeta, "resumen_para_perfil")
    _os.makedirs(salida, exist_ok=True)
    d = df
    cl = None if clase is None else pd.Series(np.asarray(clase, object), index=df.index)
    if muestra < 1:
        d = df.groupby("imagen").sample(frac=muestra, random_state=0)
        cl = None if cl is None else cl.loc[d.index]
    imgs = pd.unique(d["imagen"].astype(str))
    idx = {im: k for k, im in enumerate(imgs)}
    C = pd.DataFrame({"img": d["imagen"].astype(str).map(idx).astype("int16").values})
    for c in RESUMEN_CELULA:
        if c in d.columns:
            C[c] = pd.to_numeric(d[c], errors="coerce").round(1 if c.startswith("centroid") else 4).astype("float32").values
    if "label" in d.columns:
        C["label"] = d["label"].map(_RES_ETIQ).fillna(-1).astype("int8").values
    if cl is not None:
        C["clase"] = cl.map(_RES_CLASE).fillna(-1).astype("int8").values
    f1 = _os.path.join(salida, "celulas_minimas.parquet")
    C.to_parquet(f1, index=False, compression="zstd")
    num = [c for c in d.columns if c not in ("imagen", "paciente", "label", "id", "centroid_x", "centroid_y")
           and not c.startswith("_") and not any(e in c.lower() for e in _RES_EXCLUIR)
           and pd.api.types.is_numeric_dtype(d[c])]
    g = d.groupby(d["imagen"].astype(str))
    R = pd.DataFrame({"imagen": g.size().index, "n_celulas": g.size().values})
    R.insert(0, "img", R["imagen"].map(idx))
    q = g[num].quantile([0.1, 0.5, 0.9]).unstack()
    q.columns = [f"{c}__p{int(p * 100)}" for c, p in q.columns]
    R = R.merge(q.reset_index(names="imagen").round(5), on="imagen", how="left")
    f2 = _os.path.join(salida, "imagenes.csv")
    R.to_csv(f2, index=False, encoding="utf-8-sig")
    extra = []
    if perfiles_csv and _os.path.exists(perfiles_csv):
        f3 = _os.path.join(salida, "perfiles_imagen.csv")
        if _os.path.abspath(perfiles_csv) != _os.path.abspath(f3):
            shutil.copy2(perfiles_csv, f3)
        extra.append(f3)
    if descriptores is not None and len(descriptores):
        f4 = _os.path.join(salida, "descriptores_perfil_tumoral.csv")
        descriptores.round(5).to_csv(f4, index=False, encoding="utf-8-sig")
        extra.append(f4)
    z = salida + ".zip"
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in [f1, f2, *extra]:
            zf.write(f, _os.path.basename(f))
    if verbose:
        mb = _os.path.getsize(z) / 1e6
        print(f"{prefijo} Resumen para perfiles: {z} ({mb:.1f} MB; {len(imgs)} imagenes"
              f"{', con la clase de cada celula' if cl is not None else ''}"
              f"{', con tus perfiles' if any(e.endswith('perfiles_imagen.csv') for e in extra) else ''})")
    return z


def _norm_nombre_carpeta(n):
    import unicodedata
    n = unicodedata.normalize("NFKD", str(n)).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z0-9]+", " ", n).strip()


def carpetas_cohorte(ruta, clave=("entrenamiento", "training"), subir=3, bajar=2):
    hall, vistos = [], set()
    base = _os.path.abspath(ruta if _os.path.isdir(ruta) else _os.path.dirname(ruta))
    actual = base
    for _ in range(subir + 1):
        if any(k in _norm_nombre_carpeta(_os.path.basename(actual)) for k in clave):
            hall.append(actual)
        for root, dirs, _f in _os.walk(actual):
            prof = root[len(actual):].count(_os.sep)
            if prof >= bajar:
                dirs[:] = []
            dirs[:] = [x for x in dirs if x not in _IGNORAR_DIRS and not x.startswith(".")]
            for x in dirs:
                p = _os.path.join(root, x)
                if p not in vistos and any(k in _norm_nombre_carpeta(x) for k in clave):
                    vistos.add(p); hall.append(p)
        padre = _os.path.dirname(actual)
        if padre == actual:
            break
        actual = padre
    return list(dict.fromkeys(hall))


def buscar_modelo_entrenamiento(ruta_tabla, patrones=("modelo_ts*.joblib", "modelo*.joblib")):
    import glob as _glob
    base = _os.path.dirname(_os.path.abspath(ruta_tabla))
    def _en(carp, prof=3):
        out = []
        for root, dirs, files in _os.walk(carp):
            if root[len(carp):].count(_os.sep) >= prof:
                dirs[:] = []
            dirs[:] = [x for x in dirs if x not in _IGNORAR_DIRS]
            out += [_os.path.join(root, f) for f in files if any(_fnmatch.fnmatch(f, p) for p in patrones)]
        return out
    def _std(lista):
        L = [f for f in lista if not any(k in _os.path.basename(f).lower() for k in ("transferible", "adaptado"))]
        return L or lista
    local = _std([f for p in patrones for f in _glob.glob(_os.path.join(base, p))])
    if local:
        return max(local, key=_os.path.getmtime), "junto a la tabla"
    cands = []
    for c in carpetas_cohorte(base):
        cands += _en(c)
    cands = _std(list(dict.fromkeys(cands)))
    if cands:
        mk = _marcador_en_nombre(_os.path.basename(_os.path.dirname(base))) or \
             _marcador_en_nombre(_os.path.basename(base))
        def _mk(ruta):
            return next((x for x in (_marcador_en_nombre(p) for p in ruta.split(_os.sep)) if x), None)
        mismo = [c for c in cands if mk and _mk(c) == mk]
        m = max(mismo or cands, key=_os.path.getmtime)
        otro = _mk(m)
        txt = f"cohorte de entrenamiento ({_os.path.dirname(m)})"
        if mk and otro and otro != mk:
            txt += f" | modelo de {otro} para imagenes de {mk}"
        return m, txt
    return None, ""


def buscar_perfiles_usuario(imagenes, bases, max_prof=3):
    claves = {_clave_imagen(i) for i in imagenes}
    vistos, cands = set(), []
    raices = []
    for b in bases:
        if not b:
            continue
        b = _os.path.abspath(b)
        raices += [b, _os.path.dirname(b), _os.path.dirname(_os.path.dirname(b))]
    for r in dict.fromkeys(raices):
        if not _os.path.isdir(r):
            continue
        for raiz, dirs, files in _os.walk(r):
            if raiz[len(r):].count(_os.sep) >= max_prof:
                dirs[:] = []
            dirs[:] = [d for d in dirs if d not in _IGNORAR_DIRS and not d.startswith(".") and d.lower() not in
                       ("export_celulas", "predicciones", "resumen_para_perfil", "revision_perfiles", "positividad",
                        "evaluacion_modelo", "contexto", "data", "classifiers")]
            for f in files:
                if f.lower() == "perfiles_imagen.csv":
                    ruta = _os.path.join(raiz, f)
                    if ruta not in vistos:
                        vistos.add(ruta); cands.append(ruta)
    mejor, n_mejor = None, 0
    for c in cands:
        try:
            T = pd.read_csv(c, encoding="utf-8-sig")
        except Exception:
            continue
        nombres = list(T.get("imagen", [])) + list(T.get("imagen_original", []))
        n = len({_clave_imagen(x) for x in nombres if isinstance(x, str)} & claves)
        if n > n_mejor or (n == n_mejor and n and _os.path.getmtime(c) > _os.path.getmtime(mejor)):
            mejor, n_mejor = c, n
    return mejor, n_mejor


def cohorte_de_ruta(ruta):
    partes = [_norm_nombre_carpeta(x) for x in _os.path.abspath(ruta).split(_os.sep)[-4:]]
    for claves, nombre in ((("entrenamiento", "training"), "ENTRENAMIENTO"), (("validacion",), "VALIDACION"),
                           (("analisis", "problema"), "ANALISIS"), (("completa",), "COMPLETA")):
        if any(k in p for p in partes for k in claves):
            return nombre
    return "otra"


def elegir_tabla(proposito="entrenamiento", extra_dirs=None, prefijo="[tabla]"):
    t = _os_e.environ.get("MV13_TABLA_ELEGIDA")
    if t and _os_e.path.isfile(t):
        print(f"{prefijo} Tabla (la que elegiste antes de igualar los paquetes): {t}")
        return t
    t = _elegir_tabla(proposito, extra_dirs, prefijo)
    if t:
        _ent.recordar_tabla(_os_e.path.abspath(t))
    return t


def cargar_modelo(ruta):
    import joblib as _jl
    ruta = str(ruta)
    side = _ent.leer_referencia(_os_e.path.splitext(ruta)[0] + ".entorno.json")
    if side:
        pin = {k: v for k, v in side["paquetes"].items() if k in _ent.CRITICOS and v}
        dif = _ent._distintos(pin)
        if dif:
            _ent.reiniciar_con(pin, "el modelo se entreno con " + ", ".join(
                f"{k} {v[0]} (esta PC: {v[1] or 'no instalado'})" for k, v in dif.items()), ruta)
    try:
        from sklearn.exceptions import InconsistentVersionWarning as _IVW
    except Exception:
        _IVW = None
    for intento in range(2):
        with _warnings.catch_warnings(record=True) as avisos:
            _warnings.simplefilter("always")
            try:
                b, err = _jl.load(ruta), None
            except Exception as e:
                b, err = None, e
        orig = sorted({str(getattr(w.message, "original_sklearn_version", "")) for w in avisos
                       if _IVW is not None and isinstance(w.message, _IVW)} - {""})
        if orig:
            _ent.reiniciar_con({"scikit-learn": orig[-1]}, f"el modelo se hizo con scikit-learn {orig[-1]} y esta PC "
                               f"tiene {_ent.version('scikit-learn')}", ruta)
        for w in avisos:
            if not (_IVW is not None and isinstance(w.message, _IVW)):
                _warnings.showwarning(w.message, w.category, w.filename, w.lineno)
        if err is None:
            break
        if isinstance(err, ModuleNotFoundError) and err.name and intento == 0:
            mod = err.name.split(".")[0]
            pipn = dict(_ent.BASE).get(mod, mod)
            import importlib.util as _iu
            if _iu.find_spec(mod) is None:
                _ent.p(f"Para abrir el modelo falta el paquete {pipn}: instalando...")
                if _ent._pip([pipn]) != 0:
                    _ent._pip(["--user", pipn])
                import importlib as _il
                _il.invalidate_caches()
                continue
            _ent.reiniciar_con({pipn: None}, f"el modelo necesita otra version de {pipn}", ruta)
        _ent.p(f"No pude abrir el modelo ({type(err).__name__}: {err}). Casi siempre es porque esta PC tiene otras "
               "versiones de paquetes que la PC donde se entreno. En ESA PC corre (en la carpeta de los scripts):")
        _ent.p("    python entorno_mv13.py --registrar")
        _ent.p("y copia el entorno_modelo.json que crea junto a los scripts de esta PC; luego vuelve a correr este script.")
        raise err
    ent_b = b.get("entorno") if isinstance(b, dict) else None
    if not side and isinstance(ent_b, dict):
        pin = {k: v for k, v in ent_b.items() if k in _ent.CRITICOS and v}
        if _ent._distintos(pin):
            _ent.reiniciar_con(pin, "el modelo se entreno con otras versiones de paquetes", ruta)
    return b


def _elegir_tabla(proposito="entrenamiento", extra_dirs=None, prefijo="[tabla]"):
    import sys as _sys
    import time as _time
    aqui = _os.path.dirname(_os.path.abspath(__file__))
    raices = []
    for b in [_os.getcwd(), aqui] + list(extra_dirs or []):
        if b:
            b = _os.path.abspath(b)
            raices += [b, _os.path.dirname(b), _os.path.dirname(_os.path.dirname(b))]
    cands = []
    for r in dict.fromkeys(raices):
        if not _os.path.isdir(r):
            continue
        for raiz, dirs, files in _os.walk(r):
            if raiz[len(r):].count(_os.sep) >= 4:
                dirs[:] = []
            dirs[:] = [d for d in dirs if d not in _IGNORAR_DIRS and not d.startswith(".") and d.lower() not in
                       ("export_celulas", "predicciones", "resumen_para_perfil", "revision_perfiles", "positividad",
                        "evaluacion_modelo", "contexto", "data", "classifiers", "appdata", "programs",
                        "aplicacion_04m", "eleccion", "adaptado", "_04_sin_anotaciones", "modelos_transferibles")
                       and not d.lower().startswith("evaluacion_desempeno")]
            for f in files:
                fl = f.lower()
                if fl.startswith("tabla_features") and fl.endswith((".parquet", ".csv")):
                    cands.append(_os.path.abspath(_os.path.join(raiz, f)))
    cands = sorted(dict.fromkeys(cands), key=_os.path.getmtime, reverse=True)
    if not cands:
        return None
    es_ent = lambda c: any(k in _norm_nombre_carpeta(x) for x in _os.path.dirname(c).split(_os.sep)[-3:]
                           for k in ("entrenamiento", "training"))
    if proposito == "entrenamiento" and any(es_ent(c) for c in cands):
        pref = [c for c in cands if es_ent(c)]
    elif proposito != "entrenamiento" and any(not es_ent(c) for c in cands):
        pref = [c for c in cands if not es_ent(c)]
    else:
        pref = cands
    if len(cands) == 1:
        print(f"{prefijo} Tabla encontrada (cohorte {cohorte_de_ruta(cands[0])}): {cands[0]}")
        return cands[0]
    print(f"{prefijo} Encontre {len(cands)} tablas de features. ELIGE LA COHORTE que quieres correr:")
    for k, c in enumerate(cands, 1):
        marca = "  <- sugerida" if c == pref[0] else ""
        print(f"   {k}) {cohorte_de_ruta(c):<13} {c}   [{_time.strftime('%Y-%m-%d %H:%M', _time.localtime(_os.path.getmtime(c)))}]{marca}")
    try:
        if _sys.stdin and _sys.stdin.isatty():
            r = input(f"{prefijo} Numero de la tabla (Enter = la sugerida): ").strip()
            if r.isdigit() and 1 <= int(r) <= len(cands):
                return cands[int(r) - 1]
    except Exception:
        pass
    print(f"{prefijo} Uso la sugerida: {pref[0]}")
    return pref[0]


def elegir_export(prefijo="[02]"):
    import sys as _sys
    import time as _time
    aqui = _os.path.dirname(_os.path.abspath(__file__))
    raices = []
    for b in (_os.getcwd(), aqui):
        b = _os.path.abspath(b)
        raices += [b, _os.path.dirname(b), _os.path.dirname(_os.path.dirname(b))]
    cands = []
    for r in dict.fromkeys(raices):
        if not _os.path.isdir(r):
            continue
        for raiz, dirs, files in _os.walk(r):
            if raiz[len(r):].count(_os.sep) >= 4:
                dirs[:] = []
            dirs[:] = [d for d in dirs if d not in _IGNORAR_DIRS and not d.startswith(".") and d.lower() not in
                       ("predicciones", "resumen_para_perfil", "revision_perfiles", "contexto", "data", "appdata")]
            if _os.path.basename(raiz).lower().startswith("export") and any(
                    f.lower().endswith(".csv") and _es_csv_export(_os.path.join(raiz, f)) for f in files[:50]):
                cands.append(_os.path.abspath(raiz))
    cands = sorted(dict.fromkeys(cands), key=_os.path.getmtime, reverse=True)
    if not cands:
        return None
    if len(cands) == 1:
        print(f"{prefijo} Export encontrado (cohorte {cohorte_de_ruta(cands[0])}): {cands[0]}")
        return cands[0]
    print(f"{prefijo} Encontre {len(cands)} carpetas export_celulas. ELIGE LA COHORTE que quieres correr:")
    for k, c in enumerate(cands, 1):
        print(f"   {k}) {cohorte_de_ruta(c):<13} {c}   [{_time.strftime('%Y-%m-%d %H:%M', _time.localtime(_os.path.getmtime(c)))}]"
              + ("  <- la mas reciente" if k == 1 else ""))
    try:
        if _sys.stdin and _sys.stdin.isatty():
            r = input(f"{prefijo} Numero (Enter = la mas reciente): ").strip()
            if r.isdigit() and 1 <= int(r) <= len(cands):
                return cands[int(r) - 1]
    except Exception:
        pass
    return cands[0]


VECTOR_H_CD16 = (0.685, 0.701, 0.2)
VECTOR_DAB_CD16 = (0.229, 0.551, 0.803)
FONDO_CD16 = (239, 232, 232)
MACENKO_ESCALAR_DAB = False
MACENKO_FACTOR_H = (0.2, 5.0)
MACENKO_ANGULO_MAX = 25.0
MACENKO_OD_TEJIDO = 0.15


def _unit(v):
    v = np.asarray(v, float)
    return v / max(np.linalg.norm(v), 1e-12)


def _ang(a, b):
    return float(np.degrees(np.arccos(np.clip(abs(_unit(a) @ _unit(b)), -1, 1))))


def fondo_vidrio_rgb(rgb):
    s = rgb.astype(np.float32).sum(2)
    return np.maximum(rgb[s >= np.percentile(s, 97)].reshape(-1, 3).astype(np.float64).mean(0), 1.0)


def macenko_estimar(rgb, ref_h=VECTOR_H_CD16, ref_d=VECTOR_DAB_CD16, max_ang=MACENKO_ANGULO_MAX, submuestra=4):
    rgb = np.asarray(rgb)[..., :3]
    bg = fondo_vidrio_rgb(rgb)
    peq = rgb[::submuestra, ::submuestra].reshape(-1, 3).astype(np.float64)
    od = np.clip(-np.log10(np.maximum(peq, 1.0) / bg), 0, None)
    x = od[od.sum(1) > MACENKO_OD_TEJIDO]
    h, d = _unit(ref_h), _unit(ref_d)
    aviso = []
    if len(x) >= 500:
        w, V = np.linalg.eigh(np.cov(x.T))
        V = V[:, np.argsort(w)[::-1][:2]]
        V *= np.sign(V.sum(0))
        a = np.arctan2(x @ V[:, 1], x @ V[:, 0])
        a1, a2 = np.percentile(a, [1, 99])
        v1 = _unit(np.abs(V @ [np.cos(a1), np.sin(a1)])); v2 = _unit(np.abs(V @ [np.cos(a2), np.sin(a2)]))
        he, de = (v1, v2) if abs(v1 @ _unit(ref_h)) >= abs(v2 @ _unit(ref_h)) else (v2, v1)
        if _ang(he, ref_h) <= max_ang: h = he
        else: aviso.append(f"H estimado a {_ang(he, ref_h):.0f} grados: se usa el de referencia")
        if _ang(de, ref_d) <= max_ang: d = de
        else: aviso.append(f"DAB estimado a {_ang(de, ref_d):.0f} grados: se usa el de referencia")
    else:
        aviso.append("poco tejido: vectores de referencia")
    M = np.vstack([h, d])
    C = x @ M.T @ np.linalg.inv(M @ M.T) if len(x) else np.zeros((1, 2))
    maxc = np.percentile(C, 99, axis=0) if len(C) > 50 else np.array([1.0, 1.0])
    return {"h": h, "d": d, "max_h": float(max(maxc[0], 1e-3)), "max_d": float(max(maxc[1], 1e-3)),
            "bg": bg, "aviso": "; ".join(aviso)}


def macenko_objetivo(rutas_h, rutas_dab, ref_d=VECTOR_DAB_CD16):
    from PIL import Image
    def _leer(r):
        with Image.open(r) as im:
            return np.asarray(im.convert("RGB"))
    eh = [macenko_estimar(_leer(r), ref_d=ref_d) for r in rutas_h]
    ed = [macenko_estimar(_leer(r), ref_d=ref_d) for r in rutas_dab] or eh
    med = lambda L, k: np.median(np.array([e[k] for e in L]), axis=0)
    return {"h": _unit(med(eh, "h")), "max_h": float(med(eh, "max_h")), "bg": med(eh, "bg"),
            "d": _unit(med(ed, "d")), "max_d": float(med(ed, "max_d")),
            "n_h": len(eh), "n_d": len(ed)}


def macenko_normalizar(rgb, objetivo, escalar_dab=None, ref_d=None):
    escalar_dab = MACENKO_ESCALAR_DAB if escalar_dab is None else escalar_dab
    rgb = np.asarray(rgb)[..., :3]
    e = macenko_estimar(rgb, ref_h=objetivo["h"], ref_d=objetivo["d"] if ref_d is None else ref_d)
    M = np.vstack([e["h"], e["d"]])
    P = M.T @ np.linalg.inv(M @ M.T)
    fh = float(np.clip(objetivo["max_h"] / e["max_h"], *MACENKO_FACTOR_H))
    fd = float(np.clip(objetivo["max_d"] / e["max_d"], 0.5, 2.0)) if escalar_dab else 1.0
    out = np.empty(rgb.shape, np.uint8)
    T = np.vstack([objetivo["h"] * fh, objetivo["d"] * fd])
    bg_t = np.asarray(objetivo["bg"], float)
    paso = 256
    for y0 in range(0, rgb.shape[0], paso):
        blk = rgb[y0:y0 + paso].reshape(-1, 3).astype(np.float64)
        od = np.clip(-np.log10(np.maximum(blk, 1.0) / e["bg"]), 0, None)
        C = np.clip(od @ P, 0, None)
        I = bg_t * np.power(10.0, -(C @ T))
        out[y0:y0 + paso] = np.clip(np.round(I), 0, 255).reshape(-1, rgb.shape[1], 3).astype(np.uint8)
    info = {"factor_h": round(fh, 3), "factor_dab": round(fd, 3), "ang_h": round(_ang(e["h"], objetivo["h"]), 1),
            "ang_dab": round(_ang(e["d"], objetivo["d"]), 1), "aviso": e["aviso"]}
    return out, info


ANCLA_DAB_EXCLUIR = 0.10
ANCLA_FACTOR_MAX = 2.0
COLS_HEMA_RAW = ("hema_media", "hema_std", "hema_max", "hema_min", "cito_hema_media")


def h_ref_anclas(g):
    a = pd.to_numeric(g["area"], errors="coerce").to_numpy(float) if "area" in g else np.array([])
    h = pd.to_numeric(g["hema_media"], errors="coerce").to_numpy(float) if "hema_media" in g else None
    if h is None or len(a) < 20:
        return np.nan, np.nan, 0
    ok = np.isfinite(a) & np.isfinite(h) & (a > 0)
    for c in ("dab_cel_media", "dab_media"):
        if c in g:
            d = pd.to_numeric(g[c], errors="coerce").to_numpy(float)
            if np.isfinite(d).sum() > 20:
                ok &= ~(d > np.nanmedian(d) + ANCLA_DAB_EXCLUIR)
            break
    if ok.sum() < 20:
        return np.nan, np.nan, 0
    a_ok, h_ok = a[ok], h[ok]
    idx = np.argsort(a_ok)[:max(5, int(0.30 * len(a_ok)))]
    return float(np.median(h_ok[idx])), float(np.median(a_ok[idx])), int(len(idx))


def anclas_hematoxilina(df):
    filas = []
    for im, g in df.groupby("imagen", sort=False):
        h, a, n = h_ref_anclas(g)
        filas.append({"imagen": im, "h_ref_anclas": h, "a_ref_anclas": a, "n_anclas": n})
    return pd.DataFrame(filas)


def corrimiento_features(bundle, df, feats=None):
    feats = list(feats or bundle.get("features1") or bundle.get("features") or [])
    ref = bundle.get("ref_stats")
    if ref is None or not feats:
        return np.nan, np.nan, None
    feats = [f for f in feats if f in df.columns]
    imp = bundle.get("importancias")
    imp = (imp.reindex(feats).fillna(0) if isinstance(imp, pd.Series) else pd.Series(1.0, index=feats))
    imp = imp / max(imp.sum(), 1e-12)
    Q = ref["cuantiles"].reindex(feats)
    X = df[feats].apply(pd.to_numeric, errors="coerce")
    iqr = (Q["q75"] - Q["q25"]).replace(0, np.nan)
    esc = iqr.fillna((Q["q95"] - Q["q05"]).replace(0, np.nan) / 3).fillna(1.0)
    z = (X.median() - Q["q50"]) / esc
    fuera = ((X.lt(Q["q01"], axis=1)) | (X.gt(Q["q99"], axis=1))).mean()
    F = pd.DataFrame({"importancia": imp, "corrimiento_IQR": z, "frac_fuera_1_99": fuera})
    F["impacto"] = F["importancia"] * F["corrimiento_IQR"].abs().clip(upper=3)
    return float((imp * z.abs().clip(upper=3)).sum()), float((imp * fuera).sum()), F.sort_values("impacto", ascending=False)


VERIF_MORF_HABILITADA = False
VERIF_MORF_VERSION = "v1"
VERIF_MORF_CONFIG = {"k": 8, "core_f_tum": 0.75, "core_f_aref": 1.5, "core_r_max": 1.8, "min_ref": 30,
                     "r_huso_min": 2.0, "r_huso_pct": 90, "z_huso": 1.5,
                     "f_peq": 0.60, "z_peq": 2.0, "z_muy": 3.0, "f_muy": 1.0,
                     "f_nido": 0.50, "z_dab_protege": 2.0}
VERIF_MORF_SIN_PEQUENA = ("P4", "P5")
VERIF_MORF_DIAG = []
VERIF_MORF_MOTIVOS = {1: "fusiforme", 2: "pequena oscura", 3: "muy oscura"}


def _col_num(df, nombres):
    for c in nombres:
        if c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce").to_numpy(float)
            if np.isfinite(v).any():
                return v
    return None


def _razon_ejes(df):
    if {"max_caliper", "min_caliper"} <= set(df.columns):
        mx = pd.to_numeric(df["max_caliper"], errors="coerce").to_numpy(float)
        mn = pd.to_numeric(df["min_caliper"], errors="coerce").to_numpy(float)
        return mx / np.where(mn > 0, mn, np.nan)
    e = _col_num(df, ("nuc_elong", "eccentricity", "Nucleus: Eccentricity"))
    if e is None:
        return None
    e = np.clip(e, 0, 0.999)
    return 1.0 / np.sqrt(1 - e ** 2)


def _z_rob(x, ref):
    ref = ref[np.isfinite(ref)]
    if len(ref) < 5:
        return np.full(len(x), np.nan)
    med = float(np.median(ref)); mad = 1.4826 * float(np.median(np.abs(ref - med)))
    return (x - med) / max(mad, 1e-9)


def verificacion_morfologica(df, clase, perfil_cel=None, protegidas=None, diag=None, cfg=None):
    cfg = cfg or VERIF_MORF_CONFIG
    n = len(df)
    a_inf = np.zeros(n, bool); a_est = np.zeros(n, bool); cod = np.zeros(n, int)
    area = _area_nuclear(df); razon = _razon_ejes(df)
    hema = _col_num(df, ("hema_media", "Nucleus: Hematoxylin OD mean", "Nucleus: Hematoxylin: Mean"))
    dabn = _col_num(df, ("dab_media", "Nucleus: DAB OD mean", "Nucleus: DAB: Mean"))
    if area is None or razon is None or hema is None or n == 0:
        if diag is not None:
            diag.append({"imagen": "(todas)", "aplica": False, "motivo": "faltan area / forma / hematoxilina"})
        return a_inf, a_est, cod
    clase = np.asarray(clase, object)
    perf = np.asarray(perfil_cel if perfil_cel is not None else [""] * n, object)
    prot = np.zeros(n, bool) if protegidas is None else np.asarray(protegidas, bool)
    imgs = df["imagen"].to_numpy()
    xy_all = df[["centroid_x", "centroid_y"]].to_numpy(float)
    for img in pd.unique(imgs):
        m = np.where(imgs == img)[0]
        d = {"imagen": img, "perfil": str(perf[m[0]] or ""), "aplica": False, "motivo": "",
             "n_tumor": 0, "n_referencia": 0, "n_fusiforme": 0, "n_pequena_oscura": 0, "n_muy_oscura": 0,
             "n_a_stroma": 0, "n_a_infiltrante": 0, "n_protegidas_dab": 0}
        if diag is not None:
            diag.append(d)
        if len(m) < 50:
            d["motivo"] = "menos de 50 celulas"; continue
        c = clase[m]; a = area[m]; r = razon[m]; h = hema[m]
        tum = (c == CLASE_TUMOR); d["n_tumor"] = int(tum.sum())
        ok = np.isfinite(a) & (a > 0) & np.isfinite(r) & np.isfinite(h)
        if (c == CLASE_ESTROMA).sum() < 10:
            d["motivo"] = "sin Stroma en la imagen"; continue
        k = min(cfg["k"] + 1, len(m))
        _, nn = cKDTree(xy_all[m]).query(xy_all[m], k=k); nn = nn[:, 1:]
        aa = np.sort(a[ok]); a_ref = float(np.median(aa[:max(5, int(0.3 * len(aa)))]))
        f_tum = tum[nn].mean(1)
        core = tum & ok & (f_tum >= cfg["core_f_tum"]) & (a >= cfg["core_f_aref"] * a_ref) & (r <= cfg["core_r_max"])
        d["n_referencia"] = int(core.sum()); d["a_ref"] = round(a_ref, 1)
        if core.sum() < cfg["min_ref"]:
            d["motivo"] = f"pocas celulas de referencia ({int(core.sum())})"; continue
        t_ref = float(np.median(a[core])); d["t_ref"] = round(t_ref, 1)
        r_lim = max(cfg["r_huso_min"], float(np.percentile(r[core], cfg["r_huso_pct"]))); d["r_huso"] = round(r_lim, 2)
        z = _z_rob(h, h[core])
        cand_base = tum & ok & ~core & ~prot[m]
        if dabn is not None:
            zd = _z_rob(dabn[m], dabn[m][core])
            osc_dab = np.isfinite(zd) & (zd >= cfg["z_dab_protege"])
            d["n_protegidas_dab"] = int((cand_base & osc_dab).sum())
            cand_base &= ~osc_dab
        fus = cand_base & (r >= r_lim) & (z >= cfg["z_huso"])
        peq = cand_base & (a <= cfg["f_peq"] * t_ref) & (z >= cfg["z_peq"])
        if str(perf[m[0]] or "")[:2] in VERIF_MORF_SIN_PEQUENA:
            peq[:] = False
        muy = cand_base & (z >= cfg["z_muy"]) & (a <= cfg["f_muy"] * t_ref)
        cand = fus | peq | muy
        d["aplica"] = True
        d["n_fusiforme"] = int(fus.sum()); d["n_pequena_oscura"] = int((peq & ~fus).sum())
        d["n_muy_oscura"] = int((muy & ~fus & ~peq).sum())
        if not cand.any():
            continue
        dentro = core[nn].mean(1) >= cfg["f_nido"]
        ai = cand & dentro & ~fus
        ae = cand & ~ai
        cc = np.where(fus, 1, np.where(peq, 2, np.where(muy, 3, 0)))
        a_inf[m[ai]] = True; a_est[m[ae]] = True; cod[m[cand]] = cc[cand]
        d["n_a_stroma"] = int(ae.sum()); d["n_a_infiltrante"] = int(ai.sum())
        d["pct_tumor_revisado"] = round(100.0 * cand.sum() / max(1, tum.sum()), 1)
    return a_inf, a_est, cod
