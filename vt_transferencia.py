import os
import glob
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy import sparse
from scipy.sparse.csgraph import connected_components

CLASE_TUMOR, CLASE_ESTROMA, CLASE_INFILTRANTE, CLASE_INCIERTO = "Tumor", "Stroma", "Infiltrante", "Incierto"
CLASE_FONDO = "Fondo"

CONFIG = {
    "fondo": True,
    "fondo_od_vidrio_max": 0.25,
    "fondo_vidrio_min_dref": 4.0,
    "fondo_min_frac_vidrio": 0.02,
    "fondo_sigma_dref": 1.0,
    "fondo_cierre_dref": 1.0,
    "fondo_margen_dref": 1.5,
    "fondo_fragmento_celulas": 15,
    "fondo_fragmento_frac": 0.01,
    "fondo_fragmento_dist_dref": 5.0,
    "fondo_aislada_factor": 4.0,
    "fondo_confirmar": True,
    "fondo_h_pct_max": 0.35, "fondo_area_aref_max": 4.0,
    "fantasma_area_aref": 6.0,
    "fantasma_h_pct": 10,
    "verif": True,
    "k": 8,
    "link_dref": 2.2,
    "min_nido": 12,
    "min_estroma_en_grupo": 6,
    "gap_max": 0.25,
    "coh_pct_estroma": 50,
    "pack_max": 2.0,
    "pack_margen": 0.10,
    "nido_area_linf_min": 1.00,
    "nido_frac_linf_max": 0.40,
    "relleno_f_tumor": 0.70,
    "respetar_filtro_tamano": True,
    "relleno_area_linf_min": 1.20,
    "relleno_area_vec_min": 0.60,
    "infiltrante_a_tumor": True,
    "inf_f_nido": 0.85, "inf_f_nido16": 0.80, "inf_f_tumor": 0.30, "inf_area_linf_min": 1.20, "inf_pasadas": 2,
    "inf_min_ref": 30,
    "inf_margen_proto": 0.90,
    "inf_fus_elong": 0.80, "inf_fus_elong2": 0.70,
    "inf_max_frac": 0.75,
    "inf_dens_factor": 1.15,
    "min_grupo_tumor": 8,
    "t_a_s_f_tumor_max": 0.25,
    "linf_area_max": 1.25, "linf_h_pct": 0.70,
    "fus_elong": 0.85, "fus_elong2": 0.75, "fus_nem": 0.40,
    "max_frac_cambios": 0.40,
}


def _col(df, nombres):
    for c in nombres:
        if c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce").to_numpy(float)
            if np.isfinite(v).any():
                return v
    return np.full(len(df), np.nan)


def _area(df):
    return _col(df, ("area", "Nucleus: Area µm^2", "Nucleus: Area um^2", "Nucleus: Area", "Nucleus: Area px^2"))


def _hema(df):
    return _col(df, ("hema_media", "Nucleus: Hematoxylin: Mean", "Nucleus: Hematoxylin OD mean"))


def _elong(df):
    e = _col(df, ("nuc_elong", "eccentricity", "Nucleus: Eccentricity"))
    if np.isfinite(e).any():
        return e
    mx, mn = _col(df, ("max_caliper", "Nucleus: Max diameter µm")), _col(df, ("min_caliper", "Nucleus: Min diameter µm"))
    r = np.clip(mn / np.where(mx > 0, mx, np.nan), 0, 1)
    return np.sqrt(1 - r ** 2)


def buscar_contexto(dir_contexto, imagen):
    if not dir_contexto or not os.path.isdir(dir_contexto):
        return None, None
    for f in glob.glob(os.path.join(dir_contexto, glob.escape(str(imagen)) + "__contexto_ds*.png")):
        try:
            return f, float(os.path.basename(f).rsplit("_ds", 1)[1].split(".")[0])
        except Exception:
            pass
    return None, None


def leer_rgb(ruta):
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    with Image.open(ruta) as im:
        return np.asarray(im.convert("RGB"))


def _escala(a):
    ok = np.isfinite(a) & (a > 0)
    if ok.sum() < 5:
        return np.nan, np.nan
    aa = np.sort(a[ok])
    aref = float(np.median(aa[:max(5, int(0.3 * len(aa)))]))
    return aref, 2.0 * np.sqrt(aref / np.pi)


def od_total(rgb):
    x = rgb.reshape(-1, 3).astype(float)
    s = x.sum(1)
    bg = x[s >= np.percentile(s, 97)].mean(0)
    bg = np.maximum(bg, 1.0)
    od = -np.log10(np.clip((rgb.astype(float) + 1) / (bg[None, None, :] + 1), 1e-3, 1)).sum(2)
    return od


def _componentes(xy, mascara, enlace):
    idx = np.where(mascara)[0]
    lab = np.full(len(xy), -1)
    if len(idx) == 0:
        return lab
    pares = cKDTree(xy[idx]).query_pairs(enlace, output_type="ndarray")
    M = sparse.coo_matrix((np.ones(len(pares)), (pares[:, 0], pares[:, 1])), shape=(len(idx), len(idx)))
    _, l = connected_components(M, directed=False)
    lab[idx] = l
    return lab


def _muestrear(m, xy, ds):
    x = np.clip((xy[:, 0] / ds).astype(int), 0, m.shape[1] - 1)
    y = np.clip((xy[:, 1] / ds).astype(int), 0, m.shape[0] - 1)
    return m[y, x]


def _cierre_disco(m, r):
    if r <= 0:
        return m
    dil = ndi.distance_transform_edt(~m) <= r
    return ndi.distance_transform_edt(dil) > r


def mascara_tejido(rgb, dref_ds, cfg=None):
    cfg = cfg or CONFIG
    od = od_total(rgb)
    ods = ndi.gaussian_filter(od, max(0.8, cfg["fondo_sigma_dref"] * dref_ds))
    gris = ndi.gaussian_filter(rgb.astype(float).mean(2), 1.0)
    sg = max(1.5, 1.5 * dref_ds)
    mu = ndi.gaussian_filter(gris, sg)
    tex = np.sqrt(np.maximum(ndi.gaussian_filter(gris ** 2, sg) - mu ** 2, 0))
    t_flat = max(3.5, 1.6 * float(np.percentile(tex, 5)))
    vidrio = (tex < t_flat) & (ods < cfg["fondo_od_vidrio_max"])
    vidrio = ndi.binary_opening(vidrio, iterations=max(1, int(round(dref_ds))))
    lab, nl = ndi.label(vidrio)
    if nl:
        areas = ndi.sum(np.ones_like(lab), lab, index=np.arange(1, nl + 1))
        chicas = np.where(areas < np.pi * (cfg["fondo_vidrio_min_dref"] * dref_ds) ** 2)[0] + 1
        vidrio[np.isin(lab, chicas)] = False
    if vidrio.mean() < cfg["fondo_min_frac_vidrio"]:
        return None, ods
    m = _cierre_disco(~vidrio, cfg["fondo_cierre_dref"] * dref_ds)
    m = ndi.binary_fill_holes(m)
    return m, ods


def detectar_fondo(g, rgb_ctx, ds, cfg=None):
    cfg = cfg or CONFIG
    n = len(g)
    es = np.zeros(n, bool); mot = np.array([""] * n, dtype=object)
    if n < 20:
        return es, mot
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    aref, dref = _escala(_area(g))
    if not np.isfinite(dref):
        dref = 8.0
    dref_ds = dref / ds
    k = min(4, n)
    dist, _ = cKDTree(xy).query(xy, k=k)
    d3 = dist[:, -1]
    tip = float(np.median(d3))
    a = _area(g); h = _hema(g)
    if np.isfinite(aref) and np.isfinite(h).any():
        fan = (a > cfg["fantasma_area_aref"] * aref) & (h < np.nanpercentile(h, cfg["fantasma_h_pct"]))
        es |= fan; mot[fan] = "fantasma"
    m, ods = (None, None)
    if rgb_ctx is not None:
        m, ods = mascara_tejido(rgb_ctx, dref_ds, cfg)
    if m is not None:
        marg = max(1, int(round(cfg["fondo_margen_dref"] * dref_ds)))
        md = ndi.binary_dilation(m, iterations=marg)
        dentro = _muestrear(md, xy, ds)
        f_ = ~dentro & ~es
        es |= f_; mot[f_] = "fuera del tejido"
        lab, nl = ndi.label(m)
        if nl > 1:
            lc = _muestrear(lab, xy, ds)
            areas = ndi.sum(np.ones_like(lab), lab, index=np.arange(1, nl + 1))
            cuenta = np.bincount(lc, minlength=nl + 1)
            princ = np.isin(lab, np.where(areas >= 0.2 * areas.max())[0] + 1)
            dist_p = ndi.distance_transform_edt(~princ)
            dmin = ndi.minimum(dist_p, lab, index=np.arange(1, nl + 1))
            for L in range(1, nl + 1):
                if cuenta[L] < cfg["fondo_fragmento_celulas"] and areas[L - 1] < cfg["fondo_fragmento_frac"] * m.size \
                        and dmin[L - 1] >= cfg["fondo_fragmento_dist_dref"] * dref_ds:
                    s = (lc == L) & ~es
                    es |= s; mot[s] = "fragmento suelto"
        od_c = _muestrear(ods, xy, ds)
        t_bajo = float(np.percentile(ods[m], 5)) if m.any() else 0.1
        ais = (d3 > cfg["fondo_aislada_factor"] * tip) & (od_c < t_bajo) & ~es
        es |= ais; mot[ais] = "aislada en el vidrio"
    if cfg.get("fondo_confirmar", True) and np.isfinite(h).any():
        hp = pd.Series(h).rank(pct=True).to_numpy()
        debil = (hp < cfg["fondo_h_pct_max"]) | (a > cfg["fondo_area_aref_max"] * aref)
        quitar = es & (mot != "fantasma") & ~debil
        es[quitar] = False; mot[quitar] = ""
    return es, mot


def mapas_pixel(rgb, dref_ds):
    g = rgb.astype(float).mean(2) / 255.0
    s = max(0.7, dref_ds / 4.0)
    gx = ndi.gaussian_filter(g, s, order=(0, 1)); gy = ndi.gaussian_filter(g, s, order=(1, 0))
    S = max(1.5, 3.0 * dref_ds)
    jxx = ndi.gaussian_filter(gx * gx, S); jyy = ndi.gaussian_filter(gy * gy, S); jxy = ndi.gaussian_filter(gx * gy, S)
    coh = np.sqrt((jxx - jyy) ** 2 + 4 * jxy ** 2) / np.maximum(jxx + jyy, 1e-12)
    od = od_total(rgb)
    vid = od < np.percentile(od, 5) + 0.08
    gap = ndi.uniform_filter(vid.astype(float), max(3, int(3 * dref_ds) | 1))
    return coh, gap


def rasgos_celula(g, rgb_ctx=None, ds=None, cfg=None):
    cfg = cfg or CONFIG
    n = len(g)
    a = _area(g); h = _hema(g); el = _elong(g)
    circ = _col(g, ("circularity", "Nucleus: Circularity"))
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    aref, dref = _escala(a)
    ok = np.isfinite(a) & (a > 0)
    peq = ok & (a <= np.nanpercentile(a[ok], 30))
    l0 = peq & (np.nan_to_num(circ, nan=1) >= 0.85) & (h >= np.nanmedian(h[peq]))
    if l0.sum() < 10:
        l0 = peq
    A_l = float(np.nanmedian(a[l0])); H_l = float(np.nanmedian(h[l0]))
    k = min(cfg["k"] + 1, n)
    _, nn = cKDTree(xy).query(xy, k=k)
    th = np.deg2rad(_col(g, ("nuc_orient_deg",))); w = np.nan_to_num(el)
    c2 = np.nan_to_num(np.cos(2 * th)) * w; s2 = np.nan_to_num(np.sin(2 * th)) * w
    nem = np.sqrt(c2[nn].mean(1) ** 2 + s2[nn].mean(1) ** 2)
    dist, _ = cKDTree(xy).query(xy, k=min(7, n))
    dn = 2.0 * np.sqrt(np.where(ok, a, aref) / np.pi)
    hp = pd.Series(h).rank(pct=True).to_numpy()
    R = pd.DataFrame({"area_linf": a / A_l, "h_linf": h / H_l, "elong": el, "nem": nem, "circ": circ, "h_pct": hp,
                      "pack": dist[:, 1:].mean(1) / dn, "dens": dist[:, 1:].mean(1) / dref})
    hsd = _col(g, ("hema_std", "Nucleus: Hematoxylin: Std.Dev.", "Nucleus: Hematoxylin OD std dev"))
    R["hema_cv"] = hsd / np.where(h > 0, h, np.nan)
    if rgb_ctx is not None and ds:
        coh, gap = mapas_pixel(rgb_ctx, dref / ds)
        R["coh"] = _muestrear(coh, xy, ds); R["gap"] = _muestrear(gap, xy, ds)
    else:
        R["coh"] = np.nan; R["gap"] = np.nan
    R.loc[~np.isfinite(R["coh"]), "coh"] = np.nan
    esc = {"a_ref": aref, "d_ref": dref, "A_linf": A_l, "H_linf": H_l}
    return R, esc, nn


def verificar_imagen(g, clase, protegidas=None, rgb_ctx=None, ds=None, cfg=None, dab_pos=None, prot_inf=None,
                     periferia=None, prob=None, pequenas=None):
    cfg = cfg or CONFIG
    n = len(g)
    clase = np.asarray(clase, dtype=object).copy()
    nueva = clase.copy(); cod = np.zeros(n, int)
    d = {"aplica": False, "motivo": "", "s_a_t_nido": 0, "s_a_t_relleno": 0, "t_a_s": 0, "grupos_nido": 0}
    if n < 50:
        d["motivo"] = "menos de 50 celulas"; return nueva, cod, d
    prot = np.zeros(n, bool) if protegidas is None else np.asarray(protegidas, bool)
    R, esc, nn = rasgos_celula(g, rgb_ctx, ds, cfg)
    d.update({k_: round(v_, 3) for k_, v_ in esc.items() if np.isfinite(v_)})
    xy = g[["centroid_x", "centroid_y"]].to_numpy(float)
    al, hl, el, nem, coh, gap, pk, circ, hp = (R[c].to_numpy(float) for c in
                                               ("area_linf", "h_linf", "elong", "nem", "coh", "gap", "pack", "circ", "h_pct"))
    linf = (al <= cfg["linf_area_max"]) & (np.nan_to_num(circ, nan=1) >= 0.85) & (el <= 0.65) & (hp >= cfg["linf_h_pct"])
    fus = (el >= cfg["fus_elong"]) | ((el >= cfg["fus_elong2"]) & (nem >= cfg["fus_nem"]))
    enlace = cfg["link_dref"] * esc["d_ref"]
    libre = ~prot & ~np.isin(clase, [CLASE_INFILTRANTE, CLASE_FONDO])
    dab_pos = None if dab_pos is None else np.asarray(dab_pos, bool)
    peq = np.zeros(n, bool) if (pequenas is None or not cfg.get("respetar_filtro_tamano", True)) \
        else np.asarray(pequenas, bool)
    d["pequenas_protegidas"] = int(peq.sum())

    def _area_vecinas_tumor(es_t_):
        A = al[nn[:, 1:]]
        return np.nanmedian(np.where(es_t_[nn[:, 1:]], A, np.nan), axis=1) if es_t_.any() else np.full(n, np.nan)

    def _tamano_tumoral(es_t_):
        mv = _area_vecinas_tumor(es_t_)
        rel_ok = ~np.isfinite(mv) | (al >= cfg.get("relleno_area_vec_min", 0.60) * mv)
        return ~peq & (al >= cfg.get("relleno_area_linf_min", 1.20)) & rel_ok

    sref = (clase == CLASE_ESTROMA) & fus & libre
    if np.isfinite(coh).any():
        cthr = float(np.nanpercentile(coh[sref], cfg["coh_pct_estroma"])) if sref.sum() >= 20 \
            else float(np.nanpercentile(coh, 50))
    else:
        cthr = np.inf
    pthr = cfg["pack_max"]
    if sref.sum() >= 20:
        pthr = min(pthr, float(np.nanmedian(pk[sref])) - cfg["pack_margen"])
    d["coh_umbral"] = round(cthr, 3) if np.isfinite(cthr) else None
    d["pack_umbral"] = round(pthr, 3)
    tt = (clase == CLASE_TUMOR) & np.isfinite(gap)
    gthr = max(cfg["gap_max"], float(np.nanpercentile(gap[tt], 75))) if tt.sum() >= 30 else cfg["gap_max"]
    d["gap_umbral"] = round(gthr, 3)
    nido = (pk <= pthr) & (np.nan_to_num(coh, nan=0) < cthr) & (np.nan_to_num(gap, nan=0) < gthr) & ~fus
    lab = _componentes(xy, nido | (clase == CLASE_TUMOR), enlace)
    el_ref = float(np.nanmedian(el[sref])) if sref.sum() >= 20 else 0.8
    for L in np.unique(lab[lab >= 0]):
        m = lab == L
        st = m & (clase == CLASE_ESTROMA) & libre & nido
        if m.sum() < cfg["min_nido"] or st.sum() < cfg["min_estroma_en_grupo"]:
            continue
        f_linf = float(linf[m].mean())
        ok = (f_linf < cfg["nido_frac_linf_max"]) and (np.nanmedian(el[m]) < el_ref) and \
             (np.nanmedian(al[m]) >= cfg["nido_area_linf_min"])
        if ok:
            tam_ok = _tamano_tumoral(clase == CLASE_TUMOR)
            d["nido_pequenas_excluidas"] = d.get("nido_pequenas_excluidas", 0) + int((st & ~linf & ~tam_ok).sum())
            sel = st & ~linf & tam_ok
            nueva[sel] = CLASE_TUMOR; cod[sel] = 1; d["grupos_nido"] += 1
    d["aplica"] = True

    if cfg.get("infiltrante_a_tumor", True) and dab_pos is not None:
        prot_i = np.zeros(n, bool) if prot_inf is None else np.asarray(prot_inf, bool)
        dens = R["dens"].to_numpy(float)
        es_t0 = clase == CLASE_TUMOR
        k16 = min(17, n)
        _, nn16 = cKDTree(xy).query(xy, k=k16)
        f_t16 = es_t0[nn16[:, 1:]].mean(1)
        core = es_t0 & (f_t16 >= 0.6) & ~linf & ~fus
        if prob is not None:
            core &= np.nan_to_num(np.asarray(prob, float), nan=0) >= 0.8
        es_inf = clase == CLASE_INFILTRANTE
        d["inf_tumor_ref"] = int(core.sum())
        lref = linf & ~es_t0
        fus_e = (el >= cfg["inf_fus_elong"]) | ((el >= cfg["inf_fus_elong2"]) & (nem >= cfg["fus_nem"]))
        sref_i = (clase == CLASE_ESTROMA) & fus_e
        if core.sum() >= cfg["inf_min_ref"] and es_inf.any():
            hs = R["hema_cv"].to_numpy(float)
            Xf = np.column_stack([el, np.nan_to_num(circ, nan=0.9), hs, hp])
            Xl = np.column_stack([np.log(np.clip(al, 1e-3, None)), hp, el, np.nan_to_num(circ, nan=0.9), hs])
            def _dist(X, ref):
                if ref.sum() < 10:
                    return np.full(n, np.inf), np.inf
                Xr = X[ref]; med = np.nanmedian(Xr, 0)
                mad = 1.4826 * np.nanmedian(np.abs(Xr - med), 0); mad = np.where(mad > 1e-6, mad, np.nanstd(Xr, 0) + 1e-6)
                dd = np.nanmean(np.abs((X - med) / mad), 1)
                return dd, float(np.nanpercentile(dd[ref], 90))
            dT, lim_T = _dist(Xf, core)
            dS, _ = _dist(Xf, sref_i)
            dL, lim_L = _dist(Xl, lref)
            proto = (dT <= lim_T) & (dT < cfg["inf_margen_proto"] * dS) & (dL > lim_L)
            d["inf_proto"] = int((proto & es_inf).sum())
            tt = es_t0
            dthr = cfg["inf_dens_factor"] * float(np.nanmedian(dens[tt]))
            nid0 = np.isin(clase, [CLASE_TUMOR, CLASE_INFILTRANTE])
            f_n16 = nid0[nn16[:, 1:]].mean(1)
            sin_estroma = ((clase == CLASE_ESTROMA)[nn[:, 1:]].sum(1) == 0)
            perif = np.zeros(n, bool) if periferia is None else np.asarray(periferia, bool)
            base_i = es_inf & ~prot & ~prot_i & ~dab_pos & ~linf & ~fus_e & (al >= cfg["inf_area_linf_min"]) \
                & (dens <= dthr) & proto & sin_estroma & (f_n16 >= cfg["inf_f_nido16"]) & ~perif
            d["inf_candidatas"] = int(base_i.sum()); d["inf_total"] = int(es_inf.sum())
            cambio = np.zeros(n, bool)
            nueva_i = nueva.copy()
            for _ in range(cfg["inf_pasadas"]):
                nid = np.isin(nueva_i, [CLASE_TUMOR, CLASE_INFILTRANTE])
                f_nido = nid[nn[:, 1:]].mean(1); f_t0 = (nueva_i == CLASE_TUMOR)[nn[:, 1:]].mean(1)
                cand = base_i & ~cambio & (f_nido >= cfg["inf_f_nido"]) & (f_t0 >= cfg["inf_f_tumor"])
                nueva_i[cand] = CLASE_TUMOR; cambio |= cand
            frac_i = cambio.sum() / max(1, es_inf.sum())
            d["inf_pct_convertidas"] = round(100 * frac_i, 1)
            if frac_i > cfg["inf_max_frac"]:
                d["inf_motivo"] = f"REVISAR infiltrantes: cambiaria {100 * frac_i:.0f} % (no se aplica)"
            else:
                nueva[cambio] = CLASE_TUMOR; cod[cambio] = 4
        else:
            d["inf_motivo"] = "pocas celulas de tumor seguro: no se revisan infiltrantes"

    es_t = nueva == CLASE_TUMOR
    f_t = es_t[nn[:, 1:]].mean(1)
    rel = (nueva == CLASE_ESTROMA) & libre & (f_t >= cfg["relleno_f_tumor"]) & ~linf & ~fus
    tam_ok = _tamano_tumoral(es_t)
    d["relleno_pequenas_excluidas"] = int((rel & ~tam_ok).sum())
    rel &= tam_ok
    nueva[rel] = CLASE_TUMOR; cod[rel] = 2

    es_t = nueva == CLASE_TUMOR
    f_t = es_t[nn[:, 1:]].mean(1)
    labt = _componentes(xy, es_t, enlace)
    if (labt >= 0).any():
        cnt = np.bincount(labt[labt >= 0])
        fibr = (np.nan_to_num(coh, nan=0) >= np.nanmedian(coh)) if np.isfinite(coh).any() else np.ones(n, bool)
        for L in np.where(cnt < cfg["min_grupo_tumor"])[0]:
            m = (labt == L) & libre & (cod == 0)
            if not m.any():
                continue
            estromal = ((fus[m] | linf[m]).mean() >= 0.6 and fibr[m].mean() >= 0.5
                        and f_t[m].mean() <= cfg["t_a_s_f_tumor_max"])
            if estromal:
                nueva[m] = CLASE_ESTROMA; cod[m] = 3
    d["inf_a_t"] = int((cod == 4).sum())
    d["s_a_t_nido"] = int((cod == 1).sum()); d["s_a_t_relleno"] = int((cod == 2).sum()); d["t_a_s"] = int((cod == 3).sum())
    frac = float((cod > 0).mean())
    d["pct_cambios"] = round(100 * frac, 1)
    if frac > cfg["max_frac_cambios"]:
        d["motivo"] = f"REVISAR: cambiaria {100 * frac:.0f} % de las celulas (no se aplica)"
        return clase.copy(), np.zeros(n, int), d
    return nueva, cod, d


MOTIVOS = {0: "", 1: "S->T nido cohesivo", 2: "S->T rodeada de tumor", 3: "T->S grupo estromal",
           4: "I->T tumoral chica en nido", 9: "fondo"}


def aplicar(df, pred, dir_contexto=None, cfg=None, protegidas_cols=("clase_por_anotacion",), prefijo="[vt]"):
    cfg = {**CONFIG, **(cfg or {})}
    pr = pred.copy()
    base = df[[c for c in df.columns if c != "clase_predicha"]].copy()
    if "id" in base.columns and "id" in pr.columns:
        base = base.drop_duplicates("id").set_index("id").reindex(pr["id"]).reset_index()
    for c in ("centroid_x", "centroid_y", "imagen"):
        if c in pr.columns:
            base[c] = pr[c].to_numpy()
    pr["clase_modelo"] = pr["clase_predicha"].astype(str)
    pr["verif_ts_codigo"] = 0.0; pr["verif_ts_motivo"] = ""; pr["es_fondo"] = 0.0
    filas = []
    for img, idx in pr.groupby("imagen", sort=False).indices.items():
        g = base.iloc[idx]
        clase = pr["clase_predicha"].astype(str).to_numpy(object)[idx]
        ruta, ds = buscar_contexto(dir_contexto, img)
        rgb = leer_rgb(ruta) if ruta else None
        fila = {"imagen": img, "contexto": bool(ruta)}
        nueva = clase.copy(); cod = np.zeros(len(idx), int)
        if cfg["fondo"] and rgb is not None:
            es, mot = detectar_fondo(g, rgb, ds, cfg)
            nueva[es] = CLASE_FONDO; cod[es] = 9
            fila["fondo"] = int(es.sum())
            for mm in ("fuera del tejido", "fragmento suelto", "aislada en el vidrio", "fantasma"):
                fila["fondo_" + mm.split()[0]] = int((mot == mm).sum())
        if cfg["verif"]:
            prot = np.zeros(len(idx), bool)
            for c in protegidas_cols:
                if c in pr.columns:
                    prot |= pd.to_numeric(pr[c], errors="coerce").fillna(0).to_numpy()[idx] > 0
            vivas = cod != 9
            dpos = np.zeros(len(idx), bool)
            if "infiltrante_dab_positiva" in pr.columns:
                dpos |= pd.to_numeric(pr["infiltrante_dab_positiva"], errors="coerce").fillna(0).to_numpy()[idx] > 0
            if "dab_positiva" in pr.columns:
                dpos |= pd.to_numeric(pr["dab_positiva"], errors="coerce").fillna(0).to_numpy()[idx] > 0
            pinf = np.zeros(len(idx), bool)
            for c in ("linfocito_en_nido", "agregado_linfoide", "linfocito_reclasificado"):
                if c in pr.columns:
                    pinf |= pd.to_numeric(pr[c], errors="coerce").fillna(0).to_numpy()[idx] > 0
            if "motivo_infiltrante" in pr.columns:
                pinf |= pr["motivo_infiltrante"].astype(str).str.contains("linfocito", case=False).to_numpy()[idx]
            peri = (pr["ubicacion_infiltrante"].astype(str).to_numpy()[idx] == "periferia") \
                if "ubicacion_infiltrante" in pr.columns else np.zeros(len(idx), bool)
            prb = pd.to_numeric(pr["prob_tumor"], errors="coerce").to_numpy()[idx] if "prob_tumor" in pr.columns else None
            peq = pd.to_numeric(pr["pequena_no_tumoral"], errors="coerce").fillna(0).to_numpy()[idx] > 0 \
                if "pequena_no_tumoral" in pr.columns else np.zeros(len(idx), bool)
            nv, cv, dv = verificar_imagen(g.iloc[np.where(vivas)[0]], nueva[vivas], prot[vivas], rgb, ds, cfg,
                                          dab_pos=dpos[vivas], prot_inf=pinf[vivas], periferia=peri[vivas],
                                          prob=None if prb is None else prb[vivas], pequenas=peq[vivas])
            nueva[vivas] = nv; cod[vivas] = np.where(cv > 0, cv, cod[vivas])
            fila.update(dv)
        pr.loc[pr.index[idx], "clase_predicha"] = nueva
        pr.loc[pr.index[idx], "verif_ts_codigo"] = cod.astype(float)
        pr.loc[pr.index[idx], "verif_ts_motivo"] = [MOTIVOS[c] for c in cod]
        pr.loc[pr.index[idx], "es_fondo"] = (cod == 9).astype(float)
        fila["n_celulas"] = len(idx)
        fila["pct_tumor_antes"] = round(100 * float((clase == CLASE_TUMOR).mean()), 1)
        fila["pct_tumor_despues"] = round(100 * float((nueva == CLASE_TUMOR).mean()), 1)
        filas.append(fila)
    if "pred_modelo" in pr.columns:
        mapa = {CLASE_TUMOR: 1.0, CLASE_ESTROMA: 0.0, CLASE_INCIERTO: 0.5, CLASE_INFILTRANTE: 0.5}
        cambio = pr["verif_ts_codigo"].to_numpy() > 0
        pr.loc[cambio, "pred_modelo"] = pr.loc[cambio, "clase_predicha"].map(mapa).to_numpy()
    D = pd.DataFrame(filas)
    if len(D):
        print(f"{prefijo} fondo retirado: {int(D.get('fondo', pd.Series(dtype=float)).fillna(0).sum()):,} celulas | "
              f"S->T nido {int(D.get('s_a_t_nido', pd.Series(dtype=float)).fillna(0).sum()):,} | "
              f"S->T relleno {int(D.get('s_a_t_relleno', pd.Series(dtype=float)).fillna(0).sum()):,} "
              f"(pequenas que se quedan Estroma: {int(D.get('relleno_pequenas_excluidas', pd.Series(dtype=float)).fillna(0).sum() + D.get('nido_pequenas_excluidas', pd.Series(dtype=float)).fillna(0).sum()):,}) | "
              f"T->S {int(D.get('t_a_s', pd.Series(dtype=float)).fillna(0).sum()):,} | "
              f"Infiltrante->T {int(D.get('inf_a_t', pd.Series(dtype=float)).fillna(0).sum()):,} | "
              f"imagenes sin aplicar (revisar): {int(D['motivo'].astype(str).str.startswith('REVISAR').sum()) if 'motivo' in D else 0}",
              flush=True)
    return pr, D


def guardar_figuras(pred, dir_contexto, carpeta, max_imagenes=None):
    from PIL import Image, ImageDraw
    os.makedirs(carpeta, exist_ok=True)
    col = {1: (255, 0, 0), 2: (255, 110, 110), 3: (0, 150, 120), 9: (255, 190, 0)}
    n = 0
    for img, g in pred.groupby("imagen", sort=False):
        c = pd.to_numeric(g["verif_ts_codigo"], errors="coerce").fillna(0).astype(int).to_numpy()
        if not (c > 0).any():
            continue
        ruta, ds = buscar_contexto(dir_contexto, img)
        if not ruta:
            continue
        im = Image.fromarray(leer_rgb(ruta)); dr = ImageDraw.Draw(im)
        for x, y, k in zip(g["centroid_x"].to_numpy(float) / ds, g["centroid_y"].to_numpy(float) / ds, c):
            if k > 0:
                dr.ellipse([x - 2, y - 2, x + 2, y + 2], fill=col.get(k, (0, 0, 0)))
        im.save(os.path.join(carpeta, f"{img}__verificacion.png"))
        n += 1
        if max_imagenes and n >= max_imagenes:
            break
    return n
