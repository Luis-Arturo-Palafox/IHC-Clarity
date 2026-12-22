/**
 * ======================================================================
 *  2A_Eliminar_Celulas_en_Artefactos.groovy            QuPath 0.7.0
 * ----------------------------------------------------------------------
 *  Elimina las detecciones (células) que caen dentro de los ROIs de clase
 *  "Artefacto" que quedaron después de la revisión manual del 1A.
 *
 *  Flujo (MV13_5P):
 *    1) 00 (detección celular) -> 00f (fondo, opcional)
 *    2) 1A_Marcar_Artefactos.groovy   -> ROIs naranjas
 *    3) Revisión: seleccionar ROI + Supr para quitar los que sean tejido válido
 *    4) ESTE SCRIPT                    -> borra las células dentro de los ROIs restantes
 *    5) 01 (exportar) -> 02 -> 04m -> 05 -> 06 -> 07
 *       (si ya habías corrido el 01 o el 04m, vuelve a correrlos: las células del pliegue seguían en la tabla)
 *
 *  Si vuelves a correr la detección celular después de este script, las
 *  células de las zonas de artefacto reaparecen: vuelve a correr este script.
 *  Se puede usar con "Run for project".
 * ======================================================================
 */

import org.locationtech.jts.geom.Coordinate
import org.locationtech.jts.geom.prep.PreparedGeometryFactory
import qupath.lib.objects.classes.PathClass
import qupath.lib.roi.GeometryTools

// ======================= PARÁMETROS =======================
def CLASE_ARTEFACTO       = "Artefacto"
def MODO                  = "centroide"   // "centroide": se borra si el centro de la célula cae en el ROI
                                          // "toca"     : se borra si cualquier parte de la célula toca el ROI
boolean BORRAR_ROIS_AL_FINAL = false      // true = también elimina los ROIs naranjas tras limpiar
boolean GUARDAR_REGISTRO     = true       // CSV en la carpeta del proyecto: Artefactos_registro.csv
// ==========================================================

def imageData = getCurrentImageData()
def hierarchy = imageData.getHierarchy()
def server    = imageData.getServer()
def nombre    = getProjectEntry()?.getImageName() ?: server.getMetadata().getName()

def pc   = PathClass.fromString(CLASE_ARTEFACTO)
def arts = hierarchy.getAnnotationObjects().findAll { it.getPathClass() == pc }
def dets = hierarchy.getDetectionObjects()
int antes = dets.size()

def quitar = []
double areaArt = 0
if (!arts.isEmpty() && !dets.isEmpty()) {
    def geom  = GeometryTools.union(arts.collect { it.getROI().getGeometry() })
    areaArt   = geom.getArea()
    def prep  = PreparedGeometryFactory.prepare(geom)
    def gf    = GeometryTools.getDefaultFactory()
    quitar = dets.findAll { d ->
        def r = d.getROI()
        if (MODO == "toca")
            return prep.intersects(r.getGeometry())
        return prep.contains(gf.createPoint(new Coordinate(r.getCentroidX(), r.getCentroidY())))
    }
    hierarchy.removeObjects(quitar, true)
} else if (!arts.isEmpty()) {
    areaArt = GeometryTools.union(arts.collect { it.getROI().getGeometry() }).getArea()
}

int nArts = arts.size()
if (BORRAR_ROIS_AL_FINAL && !arts.isEmpty()) hierarchy.removeObjects(arts, true)
hierarchy.fireHierarchyChangedEvent(this)

double pct = antes > 0 ? 100.0d * quitar.size() / antes : 0d
println String.format("%s | ROIs artefacto: %d | células antes: %d | eliminadas: %d (%.1f%%) | quedan: %d",
        nombre, nArts, antes, quitar.size(), pct, antes - quitar.size())
if (arts.isEmpty()) println "  (sin ROIs '${CLASE_ARTEFACTO}' en esta imagen: no se eliminó nada)"
if (antes == 0)     println "  (no hay detecciones: corre primero la detección celular)"

// ---------- registro CSV (una fila por imagen; se reemplaza al re-ejecutar) ----------
if (GUARDAR_REGISTRO && getProject() != null) {
    def f = new File(buildFilePath(PROJECT_BASE_DIR, "Artefactos_registro.csv"))
    def header = "Imagen,ROIs_artefacto,Area_artefacto_px2,Celulas_antes,Celulas_eliminadas,Pct_eliminadas,Celulas_finales"
    def fila = String.format(Locale.US, "%s,%d,%.0f,%d,%d,%.2f,%d",
            nombre, nArts, areaArt, antes, quitar.size(), pct, antes - quitar.size())
    synchronized (PathClass.class) {
        def lineas = f.exists() ? f.readLines().findAll { it.trim() } : []
        if (lineas.isEmpty() || lineas[0] != header) lineas = [header] + lineas.findAll { it != header }
        boolean yaRegistrada = lineas.drop(1).any { it.startsWith(nombre + ",") }
        // Si se re-ejecuta sin nada nuevo que borrar, se conserva la fila original
        // (para no perder el conteo de células antes de la limpieza)
        if (!(yaRegistrada && quitar.isEmpty())) {
            lineas = [lineas[0]] + lineas.drop(1).findAll { !it.startsWith(nombre + ",") } + [fila]
            f.text = lineas.join(System.lineSeparator()) + System.lineSeparator()
        }
    }
}
