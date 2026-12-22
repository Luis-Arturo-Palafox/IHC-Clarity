/**
 * 01_qupath_extraer_celulas.groovy   (QuPath 0.7.0 | MV12.1)
 * ========================================================
 * Exporta, por imagen:
 *   1) export_celulas/<imagen>.csv : id, centroide, etiqueta (Tumor/Stroma por
 *      contencion del centroide en tus anotaciones), es_correccion,
 *      nuc_orient_deg / nuc_elong (NUEVO v10: orientacion y elongacion del
 *      nucleo por momentos del poligono -> orden nematico del estroma) y TODAS
 *      las medidas numericas.
 *   2) export_celulas/contexto/<imagen>__contexto_ds<D>.png (NUEVO v10): la
 *      imagen reducida para el contexto de pixel de 02 (tejido/luz, fondo de
 *      hematoxilina, coherencia de fibras).
 *
 * Correcciones por celula (sin depender de umbrales): si 05 guardo
 * 'pred_modelo' (1 Tumor / 0 Stroma / 0.5 Incierto) y tu cambiaste la clase
 * de la celula, cuenta como correccion. Si coincide con el modelo NO se usa
 * como etiqueta (evita entrenar con las propias predicciones).
 *
 * v10.2: acepta la clase "Infiltrante" (celula estromal/inmune dentro de un
 * nido). Puedes marcarla con anotaciones de clase Infiltrante (pequenas, sobre
 * las celulas) o cambiando la clase de la celula en QuPath. Las anotaciones
 * Infiltrante tienen prioridad sobre la region Tumor que las contiene.
 *
 * MV11: acepta las ROIs "Propuesta Tumor" / "Propuesta Stroma" que dibujo 11
 * (las que dejaste tras revisar) como etiquetas Tumor / Stroma. La columna
 * origen_etiqueta dice de donde viene cada etiqueta: manual | propuesta |
 * correccion (12_evaluar_revision.py la usa para medir tu revision). Si una
 * ROI tuya se superpone con una Propuesta, manda la tuya.
 *
 * MV12.1: (a) dentro de un mismo tipo de ROI manda la MAS PEQUENA (un trazo Stroma
 *   sobre el borde gana a la ROI Tumor que lo rodea); (b) una celula a la que le
 *   pones clase a mano (Stroma/Tumor/Infiltrante) es etiqueta aunque aun no haya
 *   modelo, y pesa como correccion.
 *
 * Uso: Run -> Run for project.
 */
import qupath.lib.common.GeneralTools
import qupath.lib.regions.RegionRequest

// ----------------------- CONFIGURACION -----------------------
def RUTA_SALIDA = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "export_celulas")
def MAPA_CLASES = ["tumor": "Tumor", "tumour": "Tumor", "tumoral": "Tumor",
                   "stroma": "Stroma", "estroma": "Stroma", "stromal": "Stroma", "estromal": "Stroma",
                   "infiltrante": "Infiltrante", "infiltrantes": "Infiltrante", "infiltrado": "Infiltrante",
                   "infiltrados": "Infiltrante", "til": "Infiltrante", "tils": "Infiltrante",
                   "infiltrating": "Infiltrante", "linfocito": "Infiltrante", "linfocitos": "Infiltrante",
                   "lymphocyte": "Infiltrante", "lymphocytes": "Infiltrante", "inmune": "Infiltrante",
                   "immune": "Infiltrante", "immune cells": "Infiltrante",
                   "propuesta tumor": "Tumor", "propuesta stroma": "Stroma", "propuesta estroma": "Stroma"]
def MARCA_CORRECCION = "correc"
boolean EXPORTAR_CONTEXTO = true
double DS_MIN = 4.0              // downsample de la imagen de contexto
int LADO_MAX_CONTEXTO = 4000     // si la imagen es enorme, se sube el downsample
// MV12.1: CLASE PUESTA A MANO EN UNA CELULA = etiqueta (aunque aun no haya modelo).
// Sirve para el borde mezclado del nido: dibujas la ROI Tumor siguiendo el nido y
// cambias a "Stroma" solo las celulas pequenas de estroma que quedaron dentro.
// Si mas del 30 % de las celulas de la imagen ya trae clase (p. ej. de otro
// clasificador), NO se usan (para no entrenar con clases automaticas).
boolean ETIQUETA_POR_CELULA = true
double MAX_FRAC_CELULAS_CON_CLASE = 0.30
// Respaldo si la celula trae prob_tumor pero no pred_modelo (exports viejos):
double UMBRAL_INF = 0.40, UMBRAL_SUP = 0.60
// -------------------------------------------------------------

mkdirs(RUTA_SALIDA)
def imageData = getCurrentImageData()
if (imageData == null) { print "Sin imagen activa."; return }
def server = getCurrentServer()
def entry = getProjectEntry()
def nombreImg = entry != null ? entry.getImageName() : GeneralTools.stripExtension(server.getMetadata().getName())
nombreImg = nombreImg.replaceAll("[\\\\/:*?\"<>|]", "_")

def celulas = getCellObjects()
if (celulas.isEmpty()) { print "No hay celulas en ${nombreImg}: corre 00_deteccion_celular_v10 primero."; return }

def leerClase = { obj ->
    def c
    try { c = obj.getClassification() } catch (ignored) { c = obj.getPathClass()?.getName() }
    if (c == null) return null
    // minusculas y sin acentos ("Infiltración" -> "infiltracion")
    c = java.text.Normalizer.normalize(c.toString(), java.text.Normalizer.Form.NFD).replaceAll("\\p{M}", "")
    return c.toLowerCase().trim()
}
// "Infiltrante: Negativa" -> "infiltrante" (clase derivada) si la completa no esta en el mapa
def claseBase = { String k -> k == null ? null : (MAPA_CLASES.containsKey(k) ? k : k.split(":")[0].trim()) }

// Anotaciones de etiqueta
def anot = []
def ignoradas = [:]
// MV13_5P (opcion A): anotaciones "Negativo" (nombre o clase) = control negativo -> columna roi_negativo
def PATRON_ROI_NEG = ~/(?i)(control[_\- ]?n(eg(ativo)?)?|negativo|ctrl[_\- ]?neg)(?![a-z])/
def roisNeg = getAnnotationObjects().findAll { a -> a.getROI() != null && a.getROI().isArea() &&
        (((a.getName() ?: '') =~ PATRON_ROI_NEG).find() || (((a.getPathClass()?.toString()) ?: '') =~ PATRON_ROI_NEG).find()) }
for (ann in getAnnotationObjects()) {
    if (ann in roisNeg) continue
    def k = claseBase(leerClase(ann))
    if (k != null && !MAPA_CLASES.containsKey(k) && !(k in ["revisar", "region*", "ignore*", "ignore"]))
        ignoradas[k] = (ignoradas[k] ?: 0) + 1
    if (k != null && MAPA_CLASES.containsKey(k)) {
        def esCorr = (ann.getName() ?: "").toLowerCase().contains(MARCA_CORRECCION) ? 1 : 0
        anot << [roi: ann.getROI(), label: MAPA_CLASES[k], corr: esCorr,
                 origen: k.startsWith("propuesta") ? "propuesta" : "manual"]
    }
}
// Infiltrante primero, luego tus ROIs, al final las Propuesta; dentro de cada grupo
// MANDA LA ROI MAS PEQUENA (MV12.1): un trazo de pincel "Stroma" sobre el borde del
// nido gana sobre la ROI Tumor grande que lo contiene.
def prioridad = { a -> a.label == "Infiltrante" ? 0 : (a.origen == "manual" ? 1 : 2) }
anot = anot.sort { x, y -> (prioridad(x) <=> prioridad(y)) ?: (x.roi.getArea() <=> y.roi.getArea()) }
if (roisNeg) print "ROI 'Negativo' (control negativo): ${roisNeg.size()} anotacion(es) -> columna roi_negativo"
print "Anotaciones de etiqueta: ${anot.size()} (" + anot.countBy { it.label } + ") | origen " + anot.countBy { it.origen }
if (ignoradas)
    print "AVISO: anotaciones con clase NO reconocida (no se exportan como etiqueta): ${ignoradas}. " +
          "Usa Tumor, Stroma o Infiltrante (tambien valen Infiltrado, Linfocito, TIL, Estroma)."

// Orientacion (grados) y elongacion por momentos de area del poligono
def momentos = { roi ->
    try {
        def g = roi.getGeometry()
        if (g.getNumGeometries() > 1) {
            def mejor = null
            for (int k = 0; k < g.getNumGeometries(); k++) { def gk = g.getGeometryN(k); if (mejor == null || gk.getArea() > mejor.getArea()) mejor = gk }
            g = mejor
        }
        def cs = (g instanceof org.locationtech.jts.geom.Polygon) ? g.getExteriorRing().getCoordinates() : g.getCoordinates()
        double A = 0, cx = 0, cy = 0, Ixx = 0, Iyy = 0, Ixy = 0
        for (int k = 0; k < cs.length - 1; k++) {
            double x0 = cs[k].x, y0 = cs[k].y, x1 = cs[k + 1].x, y1 = cs[k + 1].y
            double c = x0 * y1 - x1 * y0
            A += c; cx += (x0 + x1) * c; cy += (y0 + y1) * c
            Ixx += (x0 * x0 + x0 * x1 + x1 * x1) * c
            Iyy += (y0 * y0 + y0 * y1 + y1 * y1) * c
            Ixy += (x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * c
        }
        A /= 2.0
        if (Math.abs(A) < 1e-9) return [Double.NaN, Double.NaN]
        cx /= (6 * A); cy /= (6 * A)
        double sxx = (Ixx / 12.0) / A - cx * cx, syy = (Iyy / 12.0) / A - cy * cy, sxy = (Ixy / 24.0) / A - cx * cy
        double ang = 0.5 * Math.toDegrees(Math.atan2(2 * sxy, sxx - syy))
        double tr = sxx + syy, det = sxx * syy - sxy * sxy, disc = Math.sqrt(Math.max(tr * tr / 4 - det, 0))
        double l1 = tr / 2 + disc, l2 = Math.max(tr / 2 - disc, 1e-9)
        return [ang, Math.sqrt(Math.max(0.0d, 1 - l2 / l1))]
    } catch (Exception e) { return [Double.NaN, Double.NaN] }
}

def nombresMedidas = new LinkedHashSet()
celulas.each { nombresMedidas.addAll(it.getMeasurementList().getNames()) }
nombresMedidas = new ArrayList(nombresMedidas)

// clases puestas a mano en celulas (sin prediccion del modelo guardada)
int nConClase = celulas.count { c -> def k = leerClase(c)?.split(":")?.getAt(0)?.trim(); k != null && MAPA_CLASES.containsKey(k) &&
        c.getMeasurementList().get("pred_modelo") == null && c.getMeasurementList().get("prob_tumor") == null }
boolean usarClaseCelula = ETIQUETA_POR_CELULA && nConClase > 0 && nConClase <= MAX_FRAC_CELULAS_CON_CLASE * celulas.size()
if (ETIQUETA_POR_CELULA && nConClase > 0 && !usarClaseCelula)
    print "AVISO: ${nConClase} celulas (${(int) (100 * nConClase / celulas.size())}%) ya traen clase sin prediccion del modelo: parecen de otro clasificador, NO se usan como etiqueta"
int nCelMano = 0
def archivo = new File(buildFilePath(RUTA_SALIDA, nombreImg + ".csv"))
int n = 0, nCorrCel = 0, nCorrReg = 0, nEtiq = 0, nProp = 0
archivo.withWriter("UTF-8") { w ->
    def cab = ["id", "imagen", "centroid_x", "centroid_y", "label", "es_correccion", "origen_etiqueta", "nuc_orient_deg", "nuc_elong"]
    cab.addAll(nombresMedidas.collect { it.replaceAll(",", ";") })
    cab << "roi_negativo"
    w.writeLine(cab.join(","))
    for (cell in celulas) {
        def roi = cell.getROI()
        double cx = roi.getCentroidX(), cy = roi.getCentroidY()
        def ml = cell.getMeasurementList()
        def label = ""; def esCorr = 0; def origen = ""
        for (a in anot) { if (a.roi.contains(cx, cy)) { label = a.label; esCorr = a.corr; origen = a.origen; break } }
        if (label != "" && esCorr == 1) nCorrReg++
        // correccion a nivel de celula
        def claseCel = leerClase(cell)?.split(":")?.getAt(0)?.trim()   // "Infiltrante: Negativa" -> "infiltrante"
        if (claseCel != null && MAPA_CLASES.containsKey(claseCel)) {
            def claseModelo = null
            def pm = ml.get("pred_modelo")
            def pinf = ml.get("pred_infiltrante")
            if (pinf != null && !Double.isNaN(pinf) && pinf >= 0.5) claseModelo = "infiltrante"
            else if (pm != null && !Double.isNaN(pm)) claseModelo = pm >= 0.75 ? "tumor" : (pm <= 0.25 ? "stroma" : "incierto")
            else {
                def pt = ml.get("prob_tumor")
                if (pt != null && !Double.isNaN(pt)) claseModelo = pt >= UMBRAL_SUP ? "tumor" : (pt <= UMBRAL_INF ? "stroma" : "incierto")
            }
            if (claseModelo != null && MAPA_CLASES[claseCel].toLowerCase() != claseModelo) {
                label = MAPA_CLASES[claseCel]; esCorr = 1; origen = "correccion"; nCorrCel++
            } else if (claseModelo == null && usarClaseCelula) {      // MV12.1: clase a mano, sin modelo aun
                label = MAPA_CLASES[claseCel]; esCorr = 1; origen = "correccion"; nCelMano++
            }
        }
        if (label != "") { nEtiq++; if (origen == "propuesta") nProp++ }
        if (esCorr == 1 && origen == "manual") origen = "correccion"
        def nroi = cell.getNucleusROI() ?: roi
        def mo = momentos(nroi)
        def fila = [cell.getID().toString(), nombreImg, cx, cy, label, esCorr, origen,
                    Double.isNaN(mo[0]) ? "" : mo[0], Double.isNaN(mo[1]) ? "" : mo[1]]
        for (m in nombresMedidas) { def v = ml.get(m); fila << (v == null || Double.isNaN(v) ? "" : v) }
        fila << (roisNeg.any { it.getROI().contains(cx, cy) } ? 1 : 0)
        w.writeLine(fila.join(","))
        n++
    }
}
print "Exportadas ${n} celulas (${nEtiq} etiquetadas, ${nProp} de ROIs Propuesta; correcciones celula=${nCorrCel} region=${nCorrReg}; clase a mano en celulas=${nCelMano}) -> ${archivo}"

if (EXPORTAR_CONTEXTO) {
    def dirCtx = buildFilePath(RUTA_SALIDA, "contexto"); mkdirs(dirCtx)
    int lado = Math.max(server.getWidth(), server.getHeight())
    double ds = Math.max(DS_MIN, Math.ceil(lado / (double) LADO_MAX_CONTEXTO))
    if (ds > 8) print "AVISO: imagen grande (ds=${ds}); el contexto de pixel fino pierde resolucion."
    def req = RegionRequest.createInstance(server.getPath(), ds, 0, 0, server.getWidth(), server.getHeight())
    def ruta = buildFilePath(dirCtx, nombreImg + "__contexto_ds" + ((int) ds) + ".png")
    writeImageRegion(server, req, ruta)
    print "Imagen de contexto -> ${ruta}"
}
