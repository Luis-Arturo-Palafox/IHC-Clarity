import qupath.lib.objects.classes.PathClass
import qupath.lib.common.ColorTools
import qupath.lib.common.GeneralTools

def RUTA_PRED = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "predicciones")
double DIST_MAX_FALLBACK = 5.0

def CLASES = ["Tumor"   : PathClass.fromString("Tumor", ColorTools.packRGB(255, 0, 0)),
              "Stroma"  : PathClass.fromString("Stroma", ColorTools.packRGB(0, 168, 138)),
              "Incierto": PathClass.fromString("Incierto", ColorTools.packRGB(150, 150, 150)),
              "Infiltrante": PathClass.fromString("Infiltrante", ColorTools.packRGB(123, 0, 212))]
def C_INF_POS = PathClass.fromString("Infiltrante: Positiva", ColorTools.packRGB(123, 0, 212))
def C_INF_NEG = PathClass.fromString("Infiltrante: Negativa", ColorTools.packRGB(190, 150, 235))
[[CLASES["Tumor"], [255, 0, 0]], [CLASES["Stroma"], [0, 168, 138]], [CLASES["Incierto"], [150, 150, 150]],
 [CLASES["Infiltrante"], [123, 0, 212]], [C_INF_POS, [123, 0, 212]], [C_INF_NEG, [190, 150, 235]]].each { pc, c ->
    try { pc.setColor(ColorTools.packRGB(c[0], c[1], c[2])) } catch (Throwable e) {}
}
boolean BORRAR_FONDO = true
def C_FONDO = PathClass.fromString("Fondo", ColorTools.packRGB(255, 200, 0))
boolean DIBUJAR_ZONAS_REVISAR = true
def C_REVISAR = PathClass.fromString("Revisar", ColorTools.packRGB(240, 200, 0))
def NUMERICAS = ["prob_tumor", "prob_tumor_modelo", "prob_tumor_etapa1", "pred_modelo", "indice_anidamiento_img",
                 "prob_tipo_estromal", "pred_infiltrante", "recal_umbral_logit",
                 "dab_positiva", "agregado_linfoide", "clase_por_anotacion",
                 "linfocito_reclasificado", "variante_celula_pequena", "estroma_en_nido", "zona_revisar",
                 "infiltrante_dab_positiva", "linfocito_en_nido",
                 "infiltrantes_evaluable_img", "perfil_codigo_img", "perfil_confianza_img", "peso_especialista",
                 "infiltrante_periferia", "infiltrante_nido_geo",
                 "verif_morf_codigo",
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
if (BORRAR_FONDO && !fondo.isEmpty()) removeObjects(fondo, true)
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
