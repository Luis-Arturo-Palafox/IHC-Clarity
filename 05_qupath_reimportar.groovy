/**
 * 05_qupath_reimportar.groovy   (QuPath 0.7.0 | MV12)
 * ===================================================
 * MV12: guarda tambien en cada celula
 *   perfil_codigo_img (1 P1 nidos cohesivos | 2 P2 nidos pequenos/cordones |
 *   3 P3 solido mixto | 4 P4 celulas pequenas dispersas | 0 sin perfil),
 *   perfil_confianza_img, infiltrantes_evaluable_img (1/0: lo usa el 06 en
 *   lugar del indice de anidamiento), infiltrante_periferia (1 = infiltrante
 *   de la periferia del nido, 0 = interior), infiltrante_nido_geo, linfocito_en_nido.
 *
 * Reimporta predicciones de 04_inferir_lote.py v10.5: colorea Tumor (rojo #FF0000) / Stroma (verde azulado
 * #00A88A) / Infiltrante (violeta #7B00D4) / Incierto (gris) y guarda en cada celula:
 *   prob_tumor, prob_tumor_modelo (etapa 2 sin DAB), prob_tumor_etapa1,
 *   pred_modelo (1/0/0.5 -> 01 detecta tus correcciones sin umbrales),
 *   dab_ajustado, indice_anidamiento_img.
 * Todas estan en COLS_META de ts_common: si re-exportas con 01 NO entran como
 * features (evita que el modelo aprenda a copiarse).
 *
 * v10.5: dibuja las ZONAS PARA REVISAR (grupos de celulas Incierto) como
 * anotaciones de clase "Revisar" (amarillo). Cambia su clase a Tumor o Stroma
 * (o borralas / recortalas) y vuelve a correr 01: asi entrenas justo donde el
 * modelo duda. Cada corrida de 05 borra las zonas "Revisar" viejas que sigan
 * con clase Revisar (las que ya reclasificaste se conservan).
 *
 * MV11: con marcador inmune, los Infiltrantes se separan en
 *   "Infiltrante: Positiva" (violeta #7B00D4)        = inmune infiltrante positiva (DAB+)
 *   "Infiltrante: Negativa" (violeta claro #BE96EB)  = inmune infiltrante NEGATIVA (DAB-)
 * Las dos siguen siendo clase base "Infiltrante" para 06/07/08.
 *
 * MV13_5P_T (solo transferencia, lo escribe el 04m con vt_transferencia.py):
 *   - celulas con clase "Fondo" (detecciones en el vidrio / fragmentos sueltos) se BORRAN
 *     (BORRAR_FONDO = false -> se dejan con clase Fondo, amarillo, para revisarlas)
 *   - guarda verif_ts_codigo (0 sin cambio, 1 S->T nido cohesivo, 2 S->T rodeada de tumor,
 *     3 T->S grupo estromal, 4 Infiltrante DAB- -> Tumor) y es_fondo. La clase que se pinta ya es la verificada; la del modelo
 *     queda en el CSV (columna clase_modelo).
 *
 * Uso: Run -> Run for project.
 */
import qupath.lib.objects.classes.PathClass
import qupath.lib.common.ColorTools
import qupath.lib.common.GeneralTools

def RUTA_PRED = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "predicciones")
double DIST_MAX_FALLBACK = 5.0

// MV13_5P: colores de clase (rojo puro / verde azulado / violeta), los mismos del 00b y de las guias
def CLASES = ["Tumor"   : PathClass.fromString("Tumor", ColorTools.packRGB(255, 0, 0)),
              "Stroma"  : PathClass.fromString("Stroma", ColorTools.packRGB(0, 168, 138)),
              "Incierto": PathClass.fromString("Incierto", ColorTools.packRGB(150, 150, 150)),
              "Infiltrante": PathClass.fromString("Infiltrante", ColorTools.packRGB(123, 0, 212))]
def C_INF_POS = PathClass.fromString("Infiltrante: Positiva", ColorTools.packRGB(123, 0, 212))
def C_INF_NEG = PathClass.fromString("Infiltrante: Negativa", ColorTools.packRGB(190, 150, 235))
// si la clase ya existia en el proyecto con otro color, se le pone el color nuevo
[[CLASES["Tumor"], [255, 0, 0]], [CLASES["Stroma"], [0, 168, 138]], [CLASES["Incierto"], [150, 150, 150]],
 [CLASES["Infiltrante"], [123, 0, 212]], [C_INF_POS, [123, 0, 212]], [C_INF_NEG, [190, 150, 235]]].each { pc, c ->
    try { pc.setColor(ColorTools.packRGB(c[0], c[1], c[2])) } catch (Throwable e) {}
}
boolean BORRAR_FONDO = true            // MV13_5P_T: borra las celulas que el 04m marco como Fondo
def C_FONDO = PathClass.fromString("Fondo", ColorTools.packRGB(255, 200, 0))
boolean DIBUJAR_ZONAS_REVISAR = true   // dibuja las zonas dudosas (grupos de Incierto) como anotaciones "Revisar"
def C_REVISAR = PathClass.fromString("Revisar", ColorTools.packRGB(240, 200, 0))
def NUMERICAS = ["prob_tumor", "prob_tumor_modelo", "prob_tumor_etapa1", "pred_modelo", "indice_anidamiento_img",
                 "prob_tipo_estromal", "pred_infiltrante", "recal_umbral_logit",
                 "dab_positiva", "agregado_linfoide", "clase_por_anotacion",
                 "linfocito_reclasificado", "variante_celula_pequena", "estroma_en_nido", "zona_revisar",
                 "infiltrante_dab_positiva", "linfocito_en_nido",
                 // MV12
                 "infiltrantes_evaluable_img", "perfil_codigo_img", "perfil_confianza_img", "peso_especialista",
                 "infiltrante_periferia", "infiltrante_nido_geo",
                 // MV13_5P: verificacion morfologica (1 fusiforme, 2 pequena oscura, 3 muy oscura -> ya no es Tumor)
                 "verif_morf_codigo",
                 // MV13_5P_T: verificacion de transferencia
                 "verif_ts_codigo", "es_fondo"]
def NOMBRES_PERFIL = [0: "sin perfil", 1: "P1 nidos cohesivos", 2: "P2 nidos pequenos/cordones",
                      3: "P3 solido mixto", 4: "P4 celulas pequenas dispersas", 5: "P5 celulas grandes dispersas"]
def BOOLEANAS = ["dab_ajustado", "vecindad_ajustada"]

def server = getCurrentServer()
def entry = getProjectEntry()
def nombreImg = entry != null ? entry.getImageName() : GeneralTools.stripExtension(server.getMetadata().getName())
nombreImg = nombreImg.replaceAll("[\\\\/:*?\"<>|]", "_")
def archivo = new File(buildFilePath(RUTA_PRED, nombreImg + "__pred.csv"))
if (!archivo.exists()) { print "No existe: ${archivo}"; return }
def celulas = getCellObjects()
if (celulas.isEmpty()) { print "No hay celulas en ${nombreImg}."; return }

def porId = [:]; celulas.each { porId[it.getID().toString()] = it }
// indice espacial simple (rejilla) para el respaldo por centroide
double TAM = 20.0
def rejilla = [:]
celulas.each { c ->
    def k = [(int) (c.getROI().getCentroidX() / TAM), (int) (c.getROI().getCentroidY() / TAM)]
    rejilla.computeIfAbsent(k) { [] } << c
}
def buscarCercana = { double x, double y ->
    int gx = (int) (x / TAM), gy = (int) (y / TAM); def mejor = null; double dm = DIST_MAX_FALLBACK
    for (int dx = -1; dx <= 1; dx++) for (int dy = -1; dy <= 1; dy++) {
        for (c in rejilla.get([gx + dx, gy + dy]) ?: []) {
            double d = Math.hypot(c.getROI().getCentroidX() - x, c.getROI().getCentroidY() - y)
            if (d <= dm) { dm = d; mejor = c }
        }
    }
    return mejor
}

def lineas = archivo.readLines("UTF-8")
def cab = lineas[0].split(",", -1) as List
int iId = cab.indexOf("id"), iX = cab.indexOf("centroid_x"), iY = cab.indexOf("centroid_y"), iC = cab.indexOf("clase_predicha")
int iDab = cab.indexOf("infiltrante_dab")
int nInfPos = 0, nInfNeg = 0
int asignadas = 0, porCentroide = 0, sinPar = 0
def fondo = []
for (int k = 1; k < lineas.size(); k++) {
    def f = lineas[k].split(",", -1)
    if (f.length <= iC) continue
    def pc = CLASES[f[iC].trim()]
    boolean esFondo = f[iC].trim() == "Fondo"
    if (esFondo) pc = C_FONDO
    if (pc == null) continue
    def cell = iId >= 0 ? porId[f[iId].trim()] : null
    if (cell == null && iX >= 0 && iY >= 0) {
        cell = buscarCercana(f[iX] as double, f[iY] as double)
        if (cell != null) porCentroide++
    }
    if (cell == null) { sinPar++; continue }
    if (esFondo) { fondo << cell; if (BORRAR_FONDO) { asignadas++; continue } }
    if (f[iC].trim() == "Infiltrante" && iDab >= 0 && iDab < f.length && f[iDab].trim()) {
        def est = f[iDab].trim().toLowerCase()
        if (est.endsWith("negativa")) { pc = C_INF_NEG; nInfNeg++ }
        else if (est.endsWith("positiva")) { pc = C_INF_POS; nInfPos++ }
    }
    cell.setPathClass(pc)
    def ml = cell.getMeasurementList()
    for (nm in NUMERICAS) {
        int i = cab.indexOf(nm)
        if (i >= 0 && i < f.length && f[i]?.trim() && f[i].trim().toLowerCase() != "nan") ml.put(nm, f[i] as double)
    }
    for (nm in BOOLEANAS) {
        int i = cab.indexOf(nm)
        if (i >= 0 && i < f.length && f[i]?.trim()) {
            def t = f[i].trim().toLowerCase(); ml.put(nm, (t == "true" || t == "1") ? 1.0d : 0.0d)
        }
    }
    asignadas++
}
// ---------------- MV13_5P_T: fondo ----------------
if (BORRAR_FONDO && !fondo.isEmpty()) removeObjects(fondo, true)
// ---------------- zonas para revisar ----------------
int nZonas = 0
if (DIBUJAR_ZONAS_REVISAR) {
    def viejas = getAnnotationObjects().findAll { it.getPathClass() == C_REVISAR }
    if (!viejas.isEmpty()) removeObjects(viejas, true)
    def porZona = [:]
    getCellObjects().each { c ->
        def z = c.getMeasurementList().get("zona_revisar")
        if (z != null && !Double.isNaN(z) && z > 0) porZona.computeIfAbsent((int) z) { [] } << c
    }
    def nuevas = []
    porZona.each { zid, cels ->
        try {
            double b = 6.0
            def geoms = cels.collect { it.getROI().getGeometry().buffer(b) }
            def u = org.locationtech.jts.operation.union.UnaryUnionOp.union(geoms).buffer(-b / 2.0)
            u = org.locationtech.jts.simplify.TopologyPreservingSimplifier.simplify(u, 1.5)
            if (u != null && !u.isEmpty()) {
                def roiZ = qupath.lib.roi.GeometryTools.geometryToROI(u, cels[0].getROI().getImagePlane())
                def a = qupath.lib.objects.PathObjects.createAnnotationObject(roiZ, C_REVISAR)
                a.setName("Revisar " + zid + " (" + cels.size() + " celulas Incierto)")
                nuevas << a
            }
        } catch (Exception e) { print "  zona ${zid}: ${e.message}" }
    }
    addObjects(nuevas); nZonas = nuevas.size()
}
fireHierarchyUpdate()
def cuenta = getCellObjects().countBy { it.getPathClass()?.toString() }
// MV12: perfil de la imagen (el mismo en todas sus celulas)
def codigos = getCellObjects().collect { it.getMeasurementList().get("perfil_codigo_img") }.findAll { it != null && !Double.isNaN(it) }
if (!codigos.isEmpty()) {
    int cod = (int) Math.round(codigos.sort()[(int) (codigos.size() / 2)])
    def ev = getCellObjects().collect { it.getMeasurementList().get("infiltrantes_evaluable_img") }.findAll { it != null && !Double.isNaN(it) }
    int nPer = getCellObjects().count { def v = it.getMeasurementList().get("infiltrante_periferia"); v != null && v > 0.5 }
    print "[${nombreImg}] perfil: ${NOMBRES_PERFIL[cod] ?: cod} | infiltrantes evaluables: " +
          "${ev.isEmpty() ? '?' : (ev.sum() / ev.size() >= 0.5 ? 'si' : 'no')} | infiltrantes de periferia: ${nPer}"
}
if (!fondo.isEmpty()) print "[${nombreImg}] fondo: ${fondo.size()} celulas " + (BORRAR_FONDO ? "borradas" : "marcadas como Fondo (amarillo)")
print "[${nombreImg}] ${cuenta} | zonas Revisar=${nZonas} | asignadas=${asignadas} (por centroide=${porCentroide}, sin pareja=${sinPar})" +
      ((nInfPos + nInfNeg) > 0 ? " | inmunes infiltrantes: positivas=${nInfPos} negativas=${nInfNeg}" : "")
