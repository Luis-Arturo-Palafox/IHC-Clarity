import qupath.ext.stardist.StarDist2D
import qupath.lib.images.servers.ColorTransforms
import qupath.lib.objects.PathObjects
import qupath.lib.roi.GeometryTools
import qupath.lib.regions.RegionRequest
import qupath.lib.analysis.features.ObjectMeasurements
import qupath.lib.images.servers.TransformedServerBuilder
import qupath.lib.analysis.algorithms.EstimateStainVectors
import qupath.lib.color.StainVector
import qupath.lib.color.ColorDeconvolutionStains

def RUTA_MODELO = 'C:/Users/Grupo Inmuno Cibo/OneDrive/Escritorio/QuPath-v0.7.0-Windows/CQuPathmodels/dsb2018_heavy_augment.pb'

def PRESET = 'CD25'
def PRESETS = [
    'PODN'    : [tipo: 'molecular', h: [0.728, 0.627, 0.276],
                 d: [0.25, 0.471, 0.846],
                 bg: [233, 232, 238]],
    'IL22RA2' : [tipo: 'molecular', h: [0.6928628971050609, 0.6806998417331629, 0.23788386090617594],
                 d: [0.39088902514176027, 0.6403535370061665, 0.6611755573729391],
                 bg: [183, 173, 200]],
    'CD16'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'CD56'    : [tipo: 'inmune', h: [0.714, 0.679, 0.168], d: [0.248, 0.608, 0.754], bg: [240, 231, 218]],
    'CD161'   : [tipo: 'inmune', h: [0.711, 0.668, 0.22], d: [0.442, 0.687, 0.576], bg: [233, 222, 229]],
    'CD4'     : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'CD8'     : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'LAG3'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'TIM3'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'FOXP3'   : [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.2116, 0.5824, 0.7848], bg: [247, 242, 243]],
    'CTLA4'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'PD1'     : [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.2289, 0.5508, 0.8027], bg: [247, 242, 243]],
    'CD28'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232]],
    'CD25'    : [tipo: 'inmune', h: [0.6386, 0.7042, 0.3103], d: [0.1199, 0.4636, 0.8779], bg: [253, 252, 252]],
    'CD16EVAL': [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.209, 0.5533, 0.8063], bg: [247, 242, 243]],
    'MICA'    : [tipo: 'molecular', h: [0.943, 0.301, 0.139], d: [0.31, 0.472, 0.825], bg: [226, 220, 205]],
    'S100B'   : [tipo: 'molecular', h: [0.651, 0.701, 0.290], d: [0.269, 0.568, 0.778], bg: [255, 255, 255]],
]
def esCarpetaCD16Eval = { String ruta ->
    (ruta ?: '').split(/[\\\/]+/).any { String parte ->
        String n = java.text.Normalizer.normalize(parte, java.text.Normalizer.Form.NFD).replaceAll(/\p{M}/, '')
        n = n.toLowerCase().replaceAll(/[^a-z0-9]+/, ' ').trim()
        n ==~ /output cd16 ?(eval|evaluacion)( ajustada)?/
    }
}
def rutasEval = []
try { rutasEval << (getProject()?.getPath()?.toString() ?: '') } catch (Throwable ignore) {}
try { rutasEval += getCurrentServer().getURIs().collect { it.getPath() ?: '' } } catch (Throwable ignore) {}
boolean ES_CD16EVAL = rutasEval.any { esCarpetaCD16Eval(it as String) }
if (ES_CD16EVAL && PRESET != 'CD16EVAL') {
    println 'AVISO: este proyecto es de CD16 de EVALUACION (carpeta Output_CD16EVAL / Output_CD16_Evaluacion): ' +
            'se usa el PRESET CD16EVAL en lugar de ' + PRESET + ' (el preset CD16 es el del entrenamiento).'
    PRESET = 'CD16EVAL'
}
boolean PRESET_NUEVO = false
if (!PRESETS.containsKey(PRESET)) {
    println 'AVISO: PRESET ' + PRESET + ' no existe (opciones: ' + PRESETS.keySet() + '). Se detecta con vectores ' +
            'de CD16 como punto de partida + estimacion por imagen (tolerancia 35 grados).'
    PRESETS[PRESET] = PRESETS['CD16']; PRESET_NUEVO = true
}

def TIPO_MARCADOR = 'auto'
String TIPO = (TIPO_MARCADOR != 'auto') ? TIPO_MARCADOR : (PRESET_NUEVO ? 'molecular' : (PRESETS[PRESET].tipo ?: 'inmune'))
if (PRESET_NUEVO && TIPO_MARCADOR == 'auto')
    println 'AVISO: marcador nuevo sin TIPO: se trata como molecular (sin normalizar, vectores por imagen). ' +
            "Si es inmune escribe TIPO_MARCADOR = 'inmune'."
println '   Marcador ' + PRESET + ' | tipo: ' + TIPO
def H_CD16 = [0.685, 0.701, 0.2]
def VECTORES_RASGOS = 'auto'

boolean FORZAR_REDETECCION = true

double PROB_UMBRAL = 0.40
boolean SEGUNDA_PASADA = true
double PROB_UMBRAL_2 = 0.20
double AREA_MIN_REL_2 = 1.3
double SOLAPE_MAX_2 = 0.15
boolean RESCATE_DAB = false
double RESCATE_DAB_UMBRAL = 0.30
double RESCATE_AREA_MIN_REL = 0.5
double RESCATE_AREA_MAX_REL = 4.0
boolean FUSIONAR_FRAGMENTOS = true
boolean REEMPLAZAR_FRAGMENTOS = true
double SOLIDEZ_FUSION = 0.92
double CUELLO_FUSION = 0.60
double AREA_MAX_FUSION = 6.0
double ALARGAMIENTO_MIN = 0.35
double JUNTA_MIN = 1.00
double CIERRE_FUSION_PX = 1.5
boolean FUSIONAR_CASQUETES = true
double CASQUETE_AREA_REL = 0.8
double CASQUETE_REDONDEZ_MAX = 0.6
boolean NORMALIZACION_GLOBAL = false
double PROB_PROTEGIDA = 0.60
boolean MODO_DIAGNOSTICO = false
double NORM_MIN = 1.0, NORM_MAX = 99.0
double ENVOLVENTE_MAX = 20.0
double LIMITE_ESCALA = 2.0

def ESTIMAR_VECTORES_MODO = 'auto'
boolean ESTIMAR_VECTORES = (ESTIMAR_VECTORES_MODO == 'auto') ? (TIPO == 'molecular') : (ESTIMAR_VECTORES_MODO.toString() == 'true')
double EST_DOWNSAMPLE = 8.0
double EST_ANGULO_MAX = 20.0
if (PRESET_NUEVO) EST_ANGULO_MAX = 35.0

boolean CITOPLASMA_ADAPTATIVO = true
double CITO_MIN_REL = 0.4
double CITO_MAX_REL = 1.6
double CITO_TAMANO_GRANDE = 2.5
double EXPANSION_CITO = 4.0
double REDONDEO_PX = 1.0

double AREA_MIN_NUCLEO_PX = 30
boolean EXIGIR_HEMATOXILINA = true
double FRACCION_HEMATOX_MIN = 0.25
double ABS_HEMATOX_MIN = 0.03
double FRACCION_PIXELES_H_MIN = 0.30
boolean EXIGIR_CONTRASTE_H = false
double CONTRASTE_H_MIN = 0.0
boolean CONSERVAR_DAB_SIN_HEMATOXILINA = false
double DAB_ARTEFACTO = 0.10
boolean FILTRAR_NUCLEOS_BLANCOS = true
double MARGEN_CONTRASTE_NUCLEO = 0.0

def imageData = getCurrentImageData()
def server = imageData.getServer()
def nombre = server.getMetadata().getName()
println '>>> 00_deteccion_v11.1: ' + nombre
long tIni = System.currentTimeMillis()

if (!getCellObjects().isEmpty() && !FORZAR_REDETECCION) {
    println '   Ya hay ' + getCellObjects().size() + ' celulas: no se re-detecta (FORZAR_REDETECCION=false).'
    return
}
def fModelo = new File(RUTA_MODELO)
if (!fModelo.exists() || fModelo.length() < 1_000_000L) {
    println 'ERROR: modelo StarDist no encontrado o corrupto: ' + RUTA_MODELO
    return
}

def geoReparar = { g ->
    if (g == null) return null
    try { if (g.isValid()) return g } catch (Throwable e) {}
    try { return org.locationtech.jts.geom.util.GeometryFixer.fix(g) } catch (Throwable e) {}
    try { return g.buffer(0.0d) } catch (Throwable e) {}
    return g
}
def geoRedondear = { g ->
    try { return org.locationtech.jts.precision.GeometryPrecisionReducer.reduce(g, new org.locationtech.jts.geom.PrecisionModel(100.0d)) }
    catch (Throwable e) { return g }
}
def unionSegura = { List gs ->
    def lista = gs.findAll { it != null && !it.isEmpty() }
    if (lista.isEmpty()) return null
    try { return org.locationtech.jts.operation.union.UnaryUnionOp.union(lista) } catch (Throwable e) {}
    try { return org.locationtech.jts.operation.union.UnaryUnionOp.union(lista.collect { geoReparar(it) }) } catch (Throwable e) {}
    try { return org.locationtech.jts.operation.union.UnaryUnionOp.union(lista.collect { geoRedondear(geoReparar(it)) }) } catch (Throwable e) {}
    try { return org.locationtech.jts.operation.union.UnaryUnionOp.union(lista.collect { geoReparar(it).buffer(0.05d) }) } catch (Throwable e) {}
    return null
}
int nUnionFallida = 0

def P = PRESETS[PRESET]
def jsonStains = { String nom, List h, List d, List bg ->
    String.format(Locale.US, '{"Name" : "%s", "Stain 1" : "Hematoxylin", "Values 1" : "%.10f %.10f %.10f", ' +
        '"Stain 2" : "DAB", "Values 2" : "%.10f %.10f %.10f", "Background" : " %d %d %d"}',
        nom, h[0], h[1], h[2], d[0], d[1], d[2], (int) bg[0], (int) bg[1], (int) bg[2])
}
setImageType('BRIGHTFIELD_H_DAB')
setColorDeconvolutionStains(jsonStains('H-DAB ' + PRESET + ' control', P.h, P.d, P.bg))
imageData = getCurrentImageData(); server = imageData.getServer()
def stainsControl = imageData.getColorDeconvolutionStains()

def cal = server.getPixelCalibration()
if (cal.getPixelWidthMicrons() == null || Double.isNaN(cal.getPixelWidthMicrons())) {
    setPixelSizeMicrons(1.0, 1.0)
    imageData = getCurrentImageData(); server = imageData.getServer(); cal = server.getPixelCalibration()
}

def reqEst = RegionRequest.createInstance(server.getPath(), EST_DOWNSAMPLE, 0, 0, server.getWidth(), server.getHeight())
def imgEst = server.readRegion(reqEst)
int[] px = imgEst.getRGB(0, 0, imgEst.getWidth(), imgEst.getHeight(), null, 0, imgEst.getWidth())
int[] suma = new int[px.length]
for (int k = 0; k < px.length; k++) { int p = px[k]; suma[k] = ((p >> 16) & 255) + ((p >> 8) & 255) + (p & 255) }
int[] ord = suma.clone(); java.util.Arrays.sort(ord)
int corte = ord[(int) (0.97 * (ord.length - 1))]
double sr = 0, sg = 0, sb = 0; int nb = 0
for (int k = 0; k < px.length; k++) if (suma[k] >= corte) {
    int p = px[k]; sr += (p >> 16) & 255; sg += (p >> 8) & 255; sb += p & 255; nb++
}
def bgVidrio = [Math.round(sr / nb), Math.round(sg / nb), Math.round(sb / nb)]
println '   Fondo del vidrio estimado (RGB): ' + bgVidrio
def stainsDet = ColorDeconvolutionStains.parseColorDeconvolutionStainsArg(
        jsonStains('deteccion', P.h, P.d, bgVidrio))
if (ESTIMAR_VECTORES) {
    try {
        def est = EstimateStainVectors.estimateStains(imgEst, stainsDet, 0.05, 1.0, 1.0, true)
        def ang = { StainVector a, StainVector b ->
            double[] u = a.getArray(), v = b.getArray()
            double dd = u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
            double nu = Math.sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), nv = Math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
            return Math.toDegrees(Math.acos(Math.max(-1.0d, Math.min(1.0d, dd / (nu * nv)))))
        }
        double aD = ang(est.getStain(2), stainsDet.getStain(2))
        if (aD <= EST_ANGULO_MAX) { stainsDet = est; println String.format('   Vectores de deteccion estimados (dDAB=%.1f grados)', aD) }
        else println String.format('   Estimacion descartada (dDAB=%.1f > %.0f): se detecta con el control + fondo del vidrio', aD, EST_ANGULO_MAX)
    } catch (Exception e) { println '   Estimacion fallo (' + e.getMessage() + '): control + fondo del vidrio' }
}
imageData.setColorDeconvolutionStains(stainsDet)

int nAnotAntes = getAnnotationObjects().size()
int nDetAntes = getDetectionObjects().size()
def restos = getAnnotationObjects().findAll { it.getName() == '__temporal_deteccion_v10__' }
if (!restos.isEmpty()) removeObjects(restos, false)
clearDetections()
println String.format('   Limpieza: -%d detecciones anteriores | anotaciones conservadas: %d',
        nDetAntes, getAnnotationObjects().size())
def anotUsuario = new ArrayList(getAnnotationObjects())
def restaurarAnotaciones = {
    def presentes = java.util.Collections.newSetFromMap(new java.util.IdentityHashMap())
    presentes.addAll(getAnnotationObjects())
    def perdidas = anotUsuario.findAll { !presentes.contains(it) }
    if (!perdidas.isEmpty()) {
        addObjects(perdidas)
        println '   PROTECCION: se repusieron ' + perdidas.size() + ' anotaciones tuyas que habian quedado fuera'
    }
    return perdidas.size()
}
def temporal = PathObjects.createAnnotationObject(
        qupath.lib.roi.ROIs.createRectangleROI(0, 0, server.getWidth(), server.getHeight(), getCurrentViewer()?.getImagePlane() ?: qupath.lib.regions.ImagePlane.getDefaultPlane()))
temporal.setName('__temporal_deteccion_v10__')
try { getCurrentHierarchy().addObjectBelowParent(getCurrentHierarchy().getRootObject(), temporal, false) }
catch (Throwable e) { addObject(temporal) }
def anotAdoptadas = temporal.getChildObjects().findAll { it.isAnnotation() }
if (!anotAdoptadas.isEmpty()) {
    temporal.removeChildObjects(anotAdoptadas)
    getCurrentHierarchy().getRootObject().addChildObjects(anotAdoptadas)
}
boolean terminado = false
try {

def construirStarDist = { double umbral ->
    def b = StarDist2D.builder(RUTA_MODELO)
            .threshold(umbral)
            .channels(ColorTransforms.createColorDeconvolvedChannel(stainsDet, 1))
            .cellExpansion(ENVOLVENTE_MAX)
            .cellConstrainScale(LIMITE_ESCALA)
            .includeProbability(true)
    boolean global = false
    if (NORMALIZACION_GLOBAL) {
        try {
            b = b.preprocess(StarDist2D.imageNormalizationBuilder().maxDimension(4096)
                    .percentiles(NORM_MIN, NORM_MAX).build())
            global = true
        } catch (Throwable e) {
            println '   AVISO: normalizacion global no disponible en esta version (' + e.getMessage() + '): se usa por mosaico'
        }
    }
    if (!global) b = b.normalizePercentiles(NORM_MIN, NORM_MAX)
    return b.build()
}
def stardist = construirStarDist(PROB_UMBRAL)
stardist.detectObjects(imageData, [temporal])
stardist.close()
def celulas = new ArrayList(temporal.getChildObjects().findAll { it.isCell() })
println '   StarDist 1a pasada: ' + celulas.size() + ' nucleos'
def redondearG = { g, double r ->
    if (r <= 0 || g == null || g.isEmpty()) return g
    try { def g2 = g.buffer(r).buffer(-2.0d * r).buffer(r); return (g2 != null && !g2.isEmpty()) ? g2 : g } catch (Exception e) { return g }
}
def probDe = { c -> def v = c.getMeasurementList().get('Detection probability'); (v == null || Double.isNaN(v)) ? 1.0d : v }
def rescatadas = new HashSet()
def rescatadasDAB = new HashSet()
def fusionN = [:]
def medianaArea = {
    def a = celulas.collect { it.getNucleusROI()?.getArea() ?: 0 }.sort()
    a.isEmpty() ? 50.0d : (double) a[(int) (a.size() / 2)]
}

if (SEGUNDA_PASADA && !celulas.isEmpty()) {
    double medA = medianaArea()
    def arbol = new org.locationtech.jts.index.strtree.STRtree()
    celulas.each { c -> def g = c.getNucleusROI()?.getGeometry(); if (g != null) arbol.insert(g.getEnvelopeInternal(), [c, g]) }
    arbol.build()
    def sd2 = construirStarDist(PROB_UMBRAL_2)
    sd2.detectObjects(imageData, [temporal])
    sd2.close()
    int nRes = 0, nReemp = 0, nTrozos = 0
    def quitar = new HashSet()
    def aceptadas2 = []
    def cand2 = temporal.getChildObjects().findAll { c ->
        c.isCell() && c.getNucleusROI() != null && c.getNucleusROI().getArea() >= AREA_MIN_REL_2 * medA
    }.sort { -probDe(it) }
    for (c in cand2) {
        def g = c.getNucleusROI().getGeometry()
        boolean choca = false
        for (def o : aceptadas2) {
            if (!o.getEnvelopeInternal().intersects(g.getEnvelopeInternal())) continue
            try { if (g.intersection(o).getArea() > SOLAPE_MAX_2 * Math.min(g.getArea(), o.getArea())) { choca = true; break } } catch (Exception e) {}
        }
        if (choca) continue
        double pisado = 0; def dentro = []
        for (def par : arbol.query(g.getEnvelopeInternal())) {
            double inter = 0
            try { inter = g.intersection(par[1]).getArea() } catch (Exception e) {}
            pisado += inter
            if (inter >= 0.7 * par[1].getArea()) dentro << par
        }
        if (pisado / g.getArea() <= SOLAPE_MAX_2) { celulas << c; rescatadas.add(c); aceptadas2 << g; nRes++; continue }
        if (REEMPLAZAR_FRAGMENTOS && dentro.size() >= 2 && g.getArea() <= AREA_MAX_FUSION * medA) {
            double sol = g.getArea() / Math.max(g.convexHull().getArea(), 1e-9)
            double sumF = dentro.sum { it[1].getArea() }
            double maxF = dentro.collect { it[1].getArea() }.max()
            boolean libres = dentro.every { !quitar.contains(it[0]) }
            if (sol >= SOLIDEZ_FUSION && maxF <= 0.6 * g.getArea() && sumF >= 0.6 * g.getArea() && libres) {
                dentro.each { quitar.add(it[0]) }
                celulas << c; rescatadas.add(c); aceptadas2 << g; fusionN[c] = dentro.size()
                nReemp++; nTrozos += dentro.size()
            }
        }
    }
    if (!quitar.isEmpty()) celulas.removeAll(quitar)
    println String.format('   StarDist 2a pasada (umbral %.2f): +%d nucleos grandes rescatados | %d nucleos enteros reemplazan %d trozos',
            PROB_UMBRAL_2, nRes, nReemp, nTrozos)
}

if (RESCATE_DAB && !celulas.isEmpty()) {
    double medA = medianaArea()
    double DSd = 2.0
    def reqD = RegionRequest.createInstance(server.getPath(), DSd, 0, 0, server.getWidth(), server.getHeight())
    def imD = server.readRegion(reqD)
    int wd = imD.getWidth(), hd = imD.getHeight()
    int[] pxd = imD.getRGB(0, 0, wd, hd, null, 0, wd)
    double[][] inv = stainsControl.getMatrixInverse()
    double[] lr = new double[256], lg = new double[256], lb = new double[256]
    for (int v = 0; v < 256; v++) {
        lr[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxRed())
        lg[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxGreen())
        lb[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxBlue())
    }
    float[] dab = new float[wd * hd]
    for (int k = 0; k < pxd.length; k++) {
        int p = pxd[k]
        dab[k] = (float) (lr[(p >> 16) & 255] * inv[0][1] + lg[(p >> 8) & 255] * inv[1][1] + lb[p & 255] * inv[2][1])
    }
    def fp = new ij.process.FloatProcessor(wd, hd, dab, null)
    new ij.plugin.filter.GaussianBlur().blurFloat(fp, 1.5d / DSd, 1.5d / DSd, 0.002d)
    def roiDab = qupath.lib.analysis.images.ContourTracing.createTracedROI(
            qupath.lib.analysis.images.SimpleImages.createFloatImage((float[]) fp.getPixels(), wd, hd),
            RESCATE_DAB_UMBRAL, Double.MAX_VALUE, reqD)
    int nDab = 0, nCum = 0
    if (roiDab != null && !roiDab.isEmpty()) {
        def arbolR = new org.locationtech.jts.index.strtree.STRtree()
        celulas.each { c -> def g = c.getNucleusROI()?.getGeometry(); if (g != null) arbolR.insert(g.getEnvelopeInternal(), g) }
        arbolR.build()
        def gD = roiDab.getGeometry()
        for (int k = 0; k < gD.getNumGeometries(); k++) {
            def g = gD.getGeometryN(k)
            double a = g.getArea()
            if (a < RESCATE_AREA_MIN_REL * medA) continue
            if (a > RESCATE_AREA_MAX_REL * medA) { nCum++; continue }
            double pisado = 0
            for (def o : arbolR.query(g.getEnvelopeInternal())) { try { pisado += g.intersection(o).getArea() } catch (Exception e) {} }
            if (pisado / a > SOLAPE_MAX_2) continue
            def gNuc = redondearG(g, 1.0d)
            def c = PathObjects.createCellObject(GeometryTools.geometryToROI(gNuc.buffer(EXPANSION_CITO), temporal.getROI().getImagePlane()),
                    GeometryTools.geometryToROI(gNuc, temporal.getROI().getImagePlane()), null, null)
            celulas << c; rescatadas.add(c); rescatadasDAB.add(c); nDab++
        }
    }
    println String.format('   Rescate DAB (OD>=%.2f): +%d celulas positivas sin nucleo visible (%d cumulos/manchas grandes omitidos)',
            RESCATE_DAB_UMBRAL, nDab, nCum)
}

if (FUSIONAR_FRAGMENTOS && celulas.size() > 1) {
    double medA = medianaArea()
    double[][] invH = stainsControl.getMatrixInverse()
    double[] hr = new double[256], hg = new double[256], hb = new double[256]
    for (int v = 0; v < 256; v++) {
        hr[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxRed())
        hg[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxGreen())
        hb[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxBlue())
    }
    def fabG = new org.locationtech.jts.geom.GeometryFactory()
    def cerrar = { geo -> try { return geo.buffer(CIERRE_FUSION_PX).buffer(-CIERRE_FUSION_PX) } catch (Exception e) { return geo } }
    def mediana = { List v -> if (v.isEmpty()) return Double.NaN; def s = v.sort(false); return s[(int) (s.size() / 2)] as double }
    def muestrear = { java.awt.image.BufferedImage im, int ox, int oy, geo, boolean borde ->
        def vals = []
        if (geo == null || geo.isEmpty()) return vals
        def env = geo.getEnvelopeInternal()
        def prep = org.locationtech.jts.geom.prep.PreparedGeometryFactory.prepare(borde ? geo.buffer(0.75d) : geo)
        for (int y = (int) Math.floor(env.getMinY()); y <= (int) Math.ceil(env.getMaxY()); y++) {
            for (int x = (int) Math.floor(env.getMinX()); x <= (int) Math.ceil(env.getMaxX()); x++) {
                int ix = x - ox, iy = y - oy
                if (ix < 0 || iy < 0 || ix >= im.getWidth() || iy >= im.getHeight()) continue
                if (!prep.contains(fabG.createPoint(new org.locationtech.jts.geom.Coordinate(x + 0.5d, y + 0.5d)))) continue
                int p = im.getRGB(ix, iy)
                vals << (hr[(p >> 16) & 255] * invH[0][0] + hg[(p >> 8) & 255] * invH[1][0] + hb[p & 255] * invH[2][0])
            }
        }
        return vals
    }
    def junta = { a, b, U ->
        try {
            def env = U.buffer(4.0d).getEnvelopeInternal()
            int ox = Math.max(0, (int) Math.floor(env.getMinX())), oy = Math.max(0, (int) Math.floor(env.getMinY()))
            int w = Math.min(server.getWidth() - ox, (int) Math.ceil(env.getWidth()) + 1)
            int h = Math.min(server.getHeight() - oy, (int) Math.ceil(env.getHeight()) + 1)
            if (w < 3 || h < 3) return Double.NaN
            def im = server.readRegion(RegionRequest.createInstance(server.getPath(), 1.0d, ox, oy, w, h))
            def linea = a.getBoundary().intersection(b.buffer(1.0d)).union(b.getBoundary().intersection(a.buffer(1.0d)))
            double hj = mediana(muestrear(im, ox, oy, linea, true))
            def inA = a.buffer(-1.5d), inB = b.buffer(-1.5d)
            double hin = 0.5d * (mediana(muestrear(im, ox, oy, inA.isEmpty() ? a : inA, false)) +
                                 mediana(muestrear(im, ox, oy, inB.isEmpty() ? b : inB, false)))
            double hfo = mediana(muestrear(im, ox, oy, U.buffer(3.0d).difference(U.buffer(1.0d)), false))
            if (Double.isNaN(hj) || Double.isNaN(hin) || Double.isNaN(hfo) || hin - hfo < 1e-4) return Double.NaN
            return (hj - hfo) / (hin - hfo)
        } catch (Exception e) { return Double.NaN }
    }
    def formaOk = { U ->
        if (U == null || U.isEmpty() || U.getNumGeometries() > 1) return false
        double aU = U.getArea()
        if (aU > AREA_MAX_FUSION * medA) return false
        if (aU / Math.max(U.convexHull().getArea(), 1e-9) < SOLIDEZ_FUSION) return false
        try {
            def cs = new org.locationtech.jts.algorithm.MinimumDiameter(U).getMinimumRectangle().getCoordinates()
            if (cs.length >= 4) {
                double l1 = cs[0].distance(cs[1]), l2 = cs[1].distance(cs[2])
                if (Math.min(l1, l2) / Math.max(Math.max(l1, l2), 1e-9) < ALARGAMIENTO_MIN) return false
            }
        } catch (Exception e) {}
        return true
    }
    def areasF = celulas.collect { it.getNucleusROI()?.getArea() ?: 0.0d }.findAll { it >= AREA_MIN_NUCLEO_PX }.sort()
    def refsF = areasF.subList(0, Math.min(areasF.size(), Math.max(5, (int) (0.3 * areasF.size()))))
    double aRefF = refsF.isEmpty() ? 50.0d : (refsF[(int) (refsF.size() / 2)] as double)
    def redondez = { g ->
        try {
            def cs = new org.locationtech.jts.algorithm.MinimumDiameter(g).getMinimumRectangle().getCoordinates()
            if (cs.length >= 4) { double l1 = cs[0].distance(cs[1]), l2 = cs[1].distance(cs[2]); return Math.min(l1, l2) / Math.max(Math.max(l1, l2), 1e-9) }
        } catch (Exception e) {}
        return 1.0d
    }
    int nCasq = 0
    int n = celulas.size()
    def geoms = celulas.collect { it.getNucleusROI()?.getGeometry() }
    int[] padre = new int[n]
    for (int i = 0; i < n; i++) padre[i] = i
    def raiz = { int i -> while (padre[i] != i) { padre[i] = padre[padre[i]]; i = padre[i] }; return i }
    def arbolF = new org.locationtech.jts.index.strtree.STRtree()
    for (int i = 0; i < n; i++) if (geoms[i] != null && !rescatadasDAB.contains(celulas[i])) arbolF.insert(geoms[i].getEnvelopeInternal(), i)
    arbolF.build()
    int nParesOk = 0
    for (int i = 0; i < n; i++) {
        def a = geoms[i]
        if (a == null || rescatadasDAB.contains(celulas[i])) continue
        for (def jo : arbolF.query(a.buffer(1.5d).getEnvelopeInternal())) {
            int j = (int) jo
            if (j <= i) continue
            def b = geoms[j]
            if (a.distance(b) > 1.0d) continue
            def U0 = unionSegura([a, b])
            if (U0 == null) { nUnionFallida++; continue }
            def U = cerrar(U0)
            if (!formaOk(U)) continue
            double contacto
            try { contacto = geoReparar(a.buffer(1.5d)).intersection(geoReparar(b.buffer(1.5d))).getArea() / 3.0d }
            catch (Throwable e) { nUnionFallida++; continue }
            double dmin = 2.0d * Math.sqrt(Math.min(a.getArea(), b.getArea()) / Math.PI)
            if (contacto / Math.max(dmin, 1e-9) < CUELLO_FUSION) continue
            def peq = a.getArea() <= b.getArea() ? a : b
            double aMin = Math.min(a.getArea(), b.getArea()), aMax = Math.max(a.getArea(), b.getArea())
            boolean casquete = FUSIONAR_CASQUETES && aMin <= CASQUETE_AREA_REL * aRefF && aMin <= 0.35d * aMax &&
                    redondez(peq) < CASQUETE_REDONDEZ_MAX
            if (!casquete) {
                double jn = junta(a, b, U)
                if (Double.isNaN(jn) || jn < JUNTA_MIN) continue
            } else nCasq++
            padre[raiz(i)] = raiz(j); nParesOk++
        }
    }
    def grupos = [:]
    for (int i = 0; i < n; i++) grupos.computeIfAbsent(raiz(i)) { [] } << i
    def quitarF = new HashSet(); def nuevasF = []; int nGr = 0, nTr = 0
    grupos.each { r, idx ->
        if (idx.size() < 2) return
        def U0 = unionSegura(idx.collect { geoms[it] })
        if (U0 == null) { nUnionFallida++; return }
        def U = cerrar(U0)
        if (!formaOk(U)) return
        def gCel = unionSegura(idx.collect { celulas[it].getROI().getGeometry() } + [U])
        if (gCel == null) { nUnionFallida++; return }
        def pl = celulas[idx[0]].getROI().getImagePlane()
        def nc = PathObjects.createCellObject(GeometryTools.geometryToROI(gCel, pl), GeometryTools.geometryToROI(U, pl), null, null)
        nc.getMeasurementList().put('Detection probability', idx.collect { probDe(celulas[it]) }.max() as double)
        fusionN[nc] = idx.sum { fusionN.getOrDefault(celulas[it], 1) } as int
        if (idx.any { rescatadas.contains(celulas[it]) }) rescatadas.add(nc)
        idx.each { quitarF.add(celulas[it]) }
        nuevasF << nc; nGr++; nTr += idx.size()
    }
    celulas.removeAll(quitarF); celulas.addAll(nuevasF)
    println String.format('   Fusion de trozos: %d nucleos rearmados a partir de %d detecciones (%d pares compatibles, %d casquetes)', nGr, nTr, nParesOk, nCasq)
    if (nUnionFallida > 0)
        println String.format('   (geometria: %d union(es) imposibles reparadas o saltadas; esos trozos quedan como estaban)', nUnionFallida)
}

def plane = temporal.getROI().getImagePlane()
def areasN = celulas.collect { it.getNucleusROI()?.getArea() ?: 0.0d }.findAll { it >= AREA_MIN_NUCLEO_PX }.sort()
int nRef = Math.min(areasN.size(), Math.max(5, (int) (0.3 * areasN.size())))
def refsA = areasN.subList(0, nRef)
double A_REF = refsA.isEmpty() ? 50.0d : (refsA[(int) (refsA.size() / 2)] as double)
double R_REF = Math.sqrt(A_REF / Math.PI)
def expansionDe = { g ->
    if (!CITOPLASMA_ADAPTATIVO) return EXPANSION_CITO
    double s = g.getArea() / A_REF
    double t = Math.max(0.0d, Math.min(1.0d, (s - 1.0d) / Math.max(CITO_TAMANO_GRANDE - 1.0d, 1e-6)))
    double el = 1.0d
    try {
        def cs = new org.locationtech.jts.algorithm.MinimumDiameter(g).getMinimumRectangle().getCoordinates()
        if (cs.length >= 4) {
            double l1 = cs[0].distance(cs[1]), l2 = cs[1].distance(cs[2])
            el = Math.max(0.5d, Math.min(1.0d, (Math.min(l1, l2) / Math.max(Math.max(l1, l2), 1e-9)) / 0.5d))
        }
    } catch (Exception e) {}
    return R_REF * (CITO_MIN_REL + (CITO_MAX_REL - CITO_MIN_REL) * t) * el
}
if (CITOPLASMA_ADAPTATIVO)
    println String.format('   Citoplasma adaptativo: A_ref=%.1f px2 (radio %.1f px) -> anillo %.1f a %.1f px',
            A_REF, R_REF, R_REF * CITO_MIN_REL, R_REF * CITO_MAX_REL)
def redondear = { g, double r ->
    if (r <= 0 || g == null || g.isEmpty()) return g
    try { def g2 = g.buffer(r).buffer(-2.0d * r).buffer(r); return (g2 != null && !g2.isEmpty()) ? g2 : g } catch (Exception e) { return g }
}
def nuevas = []
int nDet = 0
def arbolN = new org.locationtech.jts.index.strtree.STRtree()
celulas.each { c -> def g = c.getNucleusROI()?.getGeometry(); if (g != null) arbolN.insert(g.getEnvelopeInternal(), [c, g]) }
arbolN.build()
celulas.each { c ->
    def nr = c.getNucleusROI()
    if (nr == null) return
    if (nr.getArea() < AREA_MIN_NUCLEO_PX) { nDet++; return }
    def gN = nr.getGeometry(), gE = c.getROI().getGeometry()
    def gC = gN
    try {
        gC = redondear(gN.buffer(expansionDe(gN)), REDONDEO_PX).intersection(gE)
        if (rescatadas.contains(c)) {
            for (def par : arbolN.query(gC.getEnvelopeInternal())) if (par[0] != c) gC = gC.difference(par[1])
        }
        gC = gC.union(gN)
    } catch (Exception e) {}
    def nueva = PathObjects.createCellObject(GeometryTools.geometryToROI(gC, plane), nr, null, null)
    nueva.getMeasurementList().put('StarDist: probabilidad', probDe(c))
    nueva.getMeasurementList().put('StarDist: rescatada 2a pasada', (rescatadas.contains(c) && !rescatadasDAB.contains(c)) ? 1.0d : 0.0d)
    nueva.getMeasurementList().put('Rescatada DAB', rescatadasDAB.contains(c) ? 1.0d : 0.0d)
    nueva.getMeasurementList().put('Fragmentos fusionados', (double) fusionN.getOrDefault(c, 0))
    if (MODO_DIAGNOSTICO && fusionN.getOrDefault(c, 0) > 0)
        nueva.setPathClass(qupath.lib.objects.classes.PathClass.fromString('Fusionada'))
    nuevas << nueva
}
temporal.clearChildObjects()
removeObject(temporal, false)
restaurarAnotaciones()
addObjects(nuevas)
celulas = getCellObjects()
println '   Filtro detritos: -' + nDet + ' -> ' + celulas.size()

imageData.setColorDeconvolutionStains(stainsControl)
def sDec = new TransformedServerBuilder(server).deconvolveStains(stainsControl).build()
def meas = [ObjectMeasurements.Measurements.MEAN, ObjectMeasurements.Measurements.STD_DEV,
            ObjectMeasurements.Measurements.MIN, ObjectMeasurements.Measurements.MAX]
def comps = ObjectMeasurements.Compartments.values() as List
celulas.each { c ->
    try {
        ObjectMeasurements.addIntensityMeasurements(sDec, c, 1.0, meas, comps)
        ObjectMeasurements.addShapeMeasurements(c, cal, ObjectMeasurements.ShapeFeatures.values())
    } catch (Exception e) {}
}
def protegida = { c -> def v = c.getMeasurementList().get('StarDist: probabilidad'); v != null && v >= PROB_PROTEGIDA }
def descartar = { List lista, String motivo ->
    if (lista.isEmpty()) return
    if (MODO_DIAGNOSTICO) {
        def pc = qupath.lib.objects.classes.PathClass.fromString('Descartada: ' + motivo)
        lista.each { it.setPathClass(pc) }
    } else removeObjects(lista, true)
}
def vivas = { getCellObjects().findAll { !(it.getPathClass()?.toString()?.startsWith('Descartada')) } }
def leer = { obj, List nombres ->
    for (n in nombres) { def v = obj.getMeasurementList().get(n); if (v != null && !Double.isNaN(v)) return v }
    return Double.NaN
}

if (EXIGIR_HEMATOXILINA && !celulas.isEmpty()) {
    def hv = celulas.collect { leer(it, ['Nucleus: Hematoxylin: Mean', 'Nucleus: Hematoxylin OD mean']) }.findAll { !Double.isNaN(it) }.sort()
    double medH = hv.isEmpty() ? 0.0d : hv[(int) (hv.size() / 2)]
    double H_THR = Math.max(medH * FRACCION_HEMATOX_MIN, ABS_HEMATOX_MIN)
    double DSh = Math.max(1.0d, Math.ceil(Math.sqrt(server.getWidth() * (double) server.getHeight() / 25.0e6)))
    def reqH = RegionRequest.createInstance(server.getPath(), DSh, 0, 0, server.getWidth(), server.getHeight())
    def imH = server.readRegion(reqH)
    int wh = imH.getWidth(), hh = imH.getHeight()
    int[] pxh = imH.getRGB(0, 0, wh, hh, null, 0, wh)
    double[][] invC = stainsControl.getMatrixInverse()
    double[] cr = new double[256], cg = new double[256], cb = new double[256]
    for (int v = 0; v < 256; v++) {
        cr[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxRed())
        cg[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxGreen())
        cb[v] = -Math.log10(Math.max(1, v) / stainsControl.getMaxBlue())
    }
    def lista = new ArrayList(celulas)
    int nL = lista.size()
    def lab = new java.awt.image.BufferedImage(wh, hh, java.awt.image.BufferedImage.TYPE_INT_RGB)
    def gl = lab.createGraphics()
    gl.setRenderingHint(java.awt.RenderingHints.KEY_ANTIALIASING, java.awt.RenderingHints.VALUE_ANTIALIAS_OFF)
    gl.scale(1.0d / DSh, 1.0d / DSh)
    for (int i = 0; i < nL; i++) {
        def r = lista[i].getNucleusROI()
        if (r == null) continue
        gl.setColor(new java.awt.Color(i + 1))
        gl.fill(r.getShape())
    }
    gl.dispose()
    int[] lbl = ((java.awt.image.DataBufferInt) lab.getRaster().getDataBuffer()).getData()
    int[] nTot = new int[nL + 1], nCon = new int[nL + 1]
    for (int k = 0; k < lbl.length; k++) {
        int l = lbl[k] & 0xFFFFFF
        if (l == 0 || l > nL) continue
        int p = pxh[k]
        double hO = cr[(p >> 16) & 255] * invC[0][0] + cg[(p >> 8) & 255] * invC[1][0] + cb[p & 255] * invC[2][0]
        nTot[l]++
        if (hO >= H_THR) nCon[l]++
    }
    pxh = null; lbl = null; lab = null
    int nSinMedia = 0, nSinFrac = 0, nSinContr = 0, nDabSalvadas = 0
    def fuera = []
    for (int i = 0; i < nL; i++) {
        def c = lista[i]
        double hN = leer(c, ['Nucleus: Hematoxylin: Mean', 'Nucleus: Hematoxylin OD mean'])
        double hC = leer(c, ['Cytoplasm: Hematoxylin: Mean', 'Cytoplasm: Hematoxylin OD mean'])
        double fr = nTot[i + 1] > 0 ? nCon[i + 1] / (double) nTot[i + 1] : Double.NaN
        c.getMeasurementList().put('Hematoxilina: fraccion del nucleo', fr)
        boolean okMedia = !Double.isNaN(hN) && hN >= H_THR
        boolean okFrac = Double.isNaN(fr) || fr >= FRACCION_PIXELES_H_MIN
        boolean okContr = !EXIGIR_CONTRASTE_H || Double.isNaN(hC) || Double.isNaN(hN) || hN >= hC + CONTRASTE_H_MIN
        if (okMedia && okFrac && okContr) continue
        if (CONSERVAR_DAB_SIN_HEMATOXILINA) {
            double dN = leer(c, ['Nucleus: DAB: Mean', 'Nucleus: DAB OD mean'])
            double dC = leer(c, ['Cytoplasm: DAB: Mean', 'Cytoplasm: DAB OD mean'])
            if ((!Double.isNaN(dN) && dN >= DAB_ARTEFACTO) || (!Double.isNaN(dC) && dC >= DAB_ARTEFACTO)) { nDabSalvadas++; continue }
        }
        if (!okMedia) nSinMedia++
        else if (!okFrac) nSinFrac++
        else nSinContr++
        fuera << c
    }
    descartar(fuera, 'sin hematoxilina'); celulas = vivas()
    println String.format('   Filtro hematoxilina nuclear: -%d artefactos (H media baja %d | pocos pixeles con H %d | sin contraste %d)%s -> %d celulas  [H_umbral=%.4f OD, escala 1/%.0f]',
            fuera.size(), nSinMedia, nSinFrac, nSinContr,
            CONSERVAR_DAB_SIN_HEMATOXILINA ? String.format(' | DAB+ sin H conservadas %d', nDabSalvadas) : '',
            celulas.size(), H_THR, DSh)
}

if (FILTRAR_NUCLEOS_BLANCOS) {
    double DS = 2.0
    def req2 = RegionRequest.createInstance(server.getPath(), DS, 0, 0, server.getWidth(), server.getHeight())
    def im2 = server.readRegion(req2)
    int w = im2.getWidth(), h = im2.getHeight()
    int[] rgb = im2.getRGB(0, 0, w, h, null, 0, w)
    def mImg = new java.awt.image.BufferedImage(w, h, java.awt.image.BufferedImage.TYPE_BYTE_GRAY)
    def g2d = mImg.createGraphics()
    g2d.scale(1.0d / DS, 1.0d / DS); g2d.setColor(java.awt.Color.WHITE)
    celulas.each { c -> def r = c.getNucleusROI(); if (r != null) g2d.fill(r.getShape()) }
    g2d.dispose()
    byte[] mk = ((java.awt.image.DataBufferByte) mImg.getRaster().getDataBuffer()).getData()
    int W1 = w + 1
    double[] iDn = new double[W1 * (h + 1)], iCn = new double[W1 * (h + 1)]
    double[] iDu = new double[W1 * (h + 1)], iCu = new double[W1 * (h + 1)]
    for (int yy = 0; yy < h; yy++) {
        double fdn = 0, fcn = 0, fdu = 0, fcu = 0
        for (int xx = 0; xx < w; xx++) {
            int p = rgb[yy * w + xx]
            double o = (255.0 - Math.min((p >> 16) & 255, Math.min((p >> 8) & 255, p & 255))) / 255.0
            if (mk[yy * w + xx] != 0) { fdn += o; fcn += 1 } else { fdu += o; fcu += 1 }
            int k = (yy + 1) * W1 + xx + 1, ka = yy * W1 + xx + 1
            iDn[k] = iDn[ka] + fdn; iCn[k] = iCn[ka] + fcn; iDu[k] = iDu[ka] + fdu; iCu[k] = iCu[ka] + fcu
        }
    }
    def caja = { double[] I, int x0, int y0, int x1, int y1 ->
        x0 = Math.max(0, x0); y0 = Math.max(0, y0); x1 = Math.min(w, x1); y1 = Math.min(h, y1)
        if (x1 <= x0 || y1 <= y0) return 0.0d
        return I[y1 * W1 + x1] - I[y0 * W1 + x1] - I[y1 * W1 + x0] + I[y0 * W1 + x0]
    }
    def fuera2 = celulas.findAll { c ->
        def r = c.getNucleusROI(); if (r == null) return true
        if (protegida(c)) return false
        int nx0 = (int) Math.floor(r.getBoundsX() / DS), ny0 = (int) Math.floor(r.getBoundsY() / DS)
        int nx1 = (int) Math.ceil((r.getBoundsX() + r.getBoundsWidth()) / DS), ny1 = (int) Math.ceil((r.getBoundsY() + r.getBoundsHeight()) / DS)
        int mw = Math.max(1, nx1 - nx0), mh = Math.max(1, ny1 - ny0)
        double cN = caja(iCn, nx0, ny0, nx1, ny1)
        if (cN < 1) return true
        double nS = caja(iDn, nx0, ny0, nx1, ny1) / cN
        double cU = caja(iCu, nx0 - mw, ny0 - mh, nx1 + mw, ny1 + mh)
        if (cU < 4) return false
        double eS = caja(iDu, nx0 - mw, ny0 - mh, nx1 + mw, ny1 + mh) / cU
        return (nS - eS) < MARGEN_CONTRASTE_NUCLEO
    }
    descartar(fuera2, 'contraste'); celulas = vivas()
    println '   Filtro nucleos vacios (contraste): -' + fuera2.size() + ' -> ' + celulas.size()
}

celulas = vivas()
def jsonH = { String nomH, List h, List d, List bg ->
    String.format(Locale.US, '{"Name" : "rasgos", "Stain 1" : "%s", "Values 1" : "%.10f %.10f %.10f", ' +
        '"Stain 2" : "DAB", "Values 2" : "%.10f %.10f %.10f", "Background" : " %d %d %d"}',
        nomH, h[0], h[1], h[2], d[0], d[1], d[2], (int) bg[0], (int) bg[1], (int) bg[2])
}
double[] hDet = stainsDet.getStain(1).getArray(), dDet = stainsDet.getStain(2).getArray()
double[] bgDet = [stainsDet.getMaxRed(), stainsDet.getMaxGreen(), stainsDet.getMaxBlue()] as double[]
def espacios = [
    'control': [P.h, P.d, P.bg],
    'imagen' : [[hDet[0], hDet[1], hDet[2]], [dDet[0], dDet[1], dDet[2]], [bgDet[0], bgDet[1], bgDet[2]]],
    'CD16'   : [H_CD16, [dDet[0], dDet[1], dDet[2]], [bgDet[0], bgDet[1], bgDet[2]]],
]
String RASGO = (VECTORES_RASGOS == 'auto') ? (TIPO == 'molecular' ? 'imagen' : 'control') : VECTORES_RASGOS
if (!espacios.containsKey(RASGO)) RASGO = 'control'
espacios.each { nom, v ->
    def st = ColorDeconvolutionStains.parseColorDeconvolutionStainsArg(jsonH('Hematoxylin (' + nom + ')', v[0], v[1], v[2]))
    def srv = new TransformedServerBuilder(server).deconvolveStains(st, 1).build()
    celulas.each { c -> try { ObjectMeasurements.addIntensityMeasurements(srv, c, 1.0, meas, comps) } catch (Exception e) {} }
}
if (RASGO != 'control') {
    def v = espacios[RASGO]
    def st = ColorDeconvolutionStains.parseColorDeconvolutionStainsArg(jsonH('Hematoxylin', v[0], v[1], v[2]))
    def srv = new TransformedServerBuilder(server).deconvolveStains(st, 1).build()
    celulas.each { c -> try { ObjectMeasurements.addIntensityMeasurements(srv, c, 1.0, meas, comps) } catch (Exception e) {} }
}
celulas.each { it.getMeasurementList().put('Hematoxilina: espacio', ['control': 0, 'CD16': 1, 'imagen': 2][RASGO]) }
println '   Hematoxilina del modelo: espacio ' + RASGO + ' (guardados los 3: control, imagen, CD16) | DAB: control ' + PRESET

restaurarAnotaciones()
int nAnotDespues = getAnnotationObjects().size()
if (nAnotDespues != nAnotAntes - restos.size())
    println "   AVISO: el numero de anotaciones cambio (${nAnotAntes - restos.size()} -> ${nAnotDespues}). Revisa tus ROIs."
else
    println "   Tus anotaciones / ROIs: ${nAnotDespues} antes y ${nAnotDespues} despues (ninguna borrada)"
resolveHierarchy()
fireHierarchyUpdate()
println String.format('   LISTO: %d celulas en %.1f s (vectores de medicion: %s, tipo %s)%s',
        celulas.size(), (System.currentTimeMillis() - tIni) / 1000.0, PRESET, TIPO,
        MODO_DIAGNOSTICO ? ' | MODO_DIAGNOSTICO: las descartadas siguen en la imagen con clase Descartada:*' : '')
terminado = true
} finally {
    try {
        if (!terminado) {
            def hier = getCurrentHierarchy()
            if (hier.getAnnotationObjects().contains(temporal)) { temporal.clearChildObjects(); hier.removeObject(temporal, false) }
            restaurarAnotaciones()
            println '   El script se interrumpio: se quito la anotacion temporal y se conservaron tus anotaciones.'
        }
    } catch (Throwable e2) { println '   AVISO en la limpieza final: ' + e2.getMessage() }
}
