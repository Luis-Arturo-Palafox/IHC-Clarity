import ij.plugin.filter.GaussianBlur
import ij.plugin.filter.RankFilters
import ij.plugin.filter.ThresholdToSelection
import ij.process.FloatProcessor
import ij.process.ImageProcessor
import qupath.imagej.tools.IJTools
import qupath.lib.common.ColorTools
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.regions.ImagePlane
import qupath.lib.regions.RegionRequest

import java.awt.image.BufferedImage

def CLASE_ARTEFACTO   = "Artefacto"
def COLOR_ARTEFACTO   = ColorTools.packRGB(255, 140, 0)

def P = new Params()
P.ladoTrabajo        = 1000
P.ladoNitidez        = 4000
P.tejidoAdaptativo   = true
P.umbralTejidoRel    = 0.10
P.umbralTejido       = 0.25
P.detectarGruesos    = true
P.umbralGrueso       = 2.5
P.pesoNitidez        = 0.7
P.areaMinGrueso      = 0.006
P.areaMinGruesoAlarg = 0.0015
P.elongGrueso        = 3.5
P.detectarDelgados   = true
P.umbralCresta       = 3.0
P.longMinDelgado     = 0.05
P.elongMinDelgado    = 4.0
P.colorMin           = 0.85
P.colorMinBorroso    = 0.70
P.validar            = true
P.factorOD           = 1.4
P.factorODconRojo    = 1.3
P.factorRojo         = 1.25
P.factorODDelgado    = 1.4
P.factorRojoDelgado  = 1.5
P.factorExtremo      = 2.5
P.crecer             = true
P.factorCrecer       = 1.3
P.factorCrecerMed    = 1.5
P.distCrecer         = 0.10
P.buscarSimilares    = true
P.factorSimilarMed   = 1.5
P.factorSimilarGris  = 1.8
P.fracSimilarPliegue = 0.5
P.areaMinSimilar     = 0.004
P.longMinSimilar     = 0.15
P.factorSimilarZona  = 2.5
P.azulMaxSimilar     = 0.35
P.usarResiduo        = true
P.factorResiduoCandidato = 1.8
P.factorResiduoZona  = 2.5
P.factorResiduoGris  = 3.0
P.factorResiduoGrisLinea = 2.0
P.firmaOD            = 1.25
P.firmaRojo          = 1.15
P.firmaResiduo       = 2.4
P.factorResiduoExtremo = 2.5
P.pliegueHematoxilina = true
P.hemaOD             = 1.5
P.hemaRojo           = 1.3
P.hemaProporcionRojo = 0.7
P.hemaElong          = 2.5
P.hemaNitidezMax     = 0.0
P.pliegueDAB         = true
P.tipoMarcador       = "auto"
P.dabFactor          = 1.6
P.dabOD              = 1.4
P.dabRojo            = 1.15
P.dabBandaElong      = 3.5
P.dabBandaRojo       = 1.05
P.dabBandaComp       = 3.0
P.dabSimilarOD       = 4.0
P.dabSimilarAzul     = 0.20
P.dabSimilarFactor   = 1.4
P.bandaLarga         = true
P.bandaLargo         = 0.30
P.bandaElong         = 5.0
P.bandaOD            = 1.3
P.bandaRojo          = 1.15
P.celulasApiladas    = true
P.apiladoOD          = 1.15
P.apiladoAreaMin     = 0.002
P.apiladoNucleo      = 0.87
P.apiladoZona        = 0.76
P.areaGrande         = 0.05
P.factorODGrande     = 1.6
P.fracCrecerPliegue  = 0.5
P.fracCrecerBorroso  = 0.3
P.distCerca          = 0.01
P.nitidezCrecer      = 0.0
P.huecoMax           = 0.03
P.rellenarHuecos     = true
P.detectarGris       = true
P.factorGris         = 1.6
P.areaMinGris        = 0.002
P.longMinGris        = 0.08
P.diagnostico        = true
P.areaMinROI         = 0.0

long t0 = System.currentTimeMillis()
def imageData = getCurrentImageData()
def server    = imageData.getServer()
def hierarchy = imageData.getHierarchy()
def nombre    = getProjectEntry()?.getImageName() ?: server.getMetadata().getName()
int W0 = server.getWidth(), H0 = server.getHeight()

double ds = Math.max(1.0d, Math.max(W0, H0) / (double) P.ladoTrabajo)
BufferedImage img = server.readRegion(RegionRequest.createInstance(server, ds))
int w = img.getWidth(), h = img.getHeight()
int[] rgb = img.getRGB(0, 0, w, h, null, 0, w)

double dsF = Math.max(1.0d, Math.max(W0, H0) / (double) P.ladoNitidez)
BufferedImage imgF = server.readRegion(RegionRequest.createInstance(server, dsF))
float[] sharp = Ops.sharpness(imgF, w, h)

try {
    def stains = imageData.getColorDeconvolutionStains()
    if (stains != null && imageData.isBrightfield()) {
        P.vH = stains.getStain(1).getArray() as double[]; P.vD = stains.getStain(2).getArray() as double[]
        println String.format(Locale.US, "Vectores de tincion: %s (%.3f,%.3f,%.3f) | %s (%.3f,%.3f,%.3f)", stains.getStain(1).getName(), P.vH[0], P.vH[1], P.vH[2],
                stains.getStain(2).getName(), P.vD[0], P.vD[1], P.vD[2])
    }
} catch (Throwable e) { println "AVISO: uso vectores H-DAB estandar (" + e.getMessage() + ")" }
if (P.celulasApiladas) { P.hiHem = Ops.hematoxilinaAlta(imgF, P.vH, P.vD); P.hiW = imgF.getWidth(); P.hiAlto = imgF.getHeight() }
imgF = null
def INMUNES_1A = ["CD16", "CD56", "CD161", "CD3", "CD4", "CD8", "CD20", "CD45", "CD57", "CD68", "CD163", "CD11C", "FOXP3",
                  "LAG3", "TIM3", "CTLA4", "PD1", "GZMB", "NKP46", "NKG2D", "TIGIT", "CD206", "CD28", "CD25", "CD16EVAL"]
def MOLECULARES_1A = ["PODN", "IL22RA2", "MICA", "MICB", "S100B", "HER2", "ER", "PR", "KI67", "PDL1", "CK", "PANCK", "EGFR"]
String tipoM = P.tipoMarcador
if (tipoM == "auto") {
    def toks = nombre.toUpperCase().replace("-", "").split(/[_\s.()\[\],]+/) as List
    tipoM = toks.any { it in MOLECULARES_1A } ? "molecular" : (toks.any { it in INMUNES_1A } ? "inmune" : "desconocido")
}
P.esInmune = (tipoM == "inmune")
println "Tipo de marcador (por el nombre): ${tipoM}" + (P.esInmune && P.pliegueDAB ? " -> se buscan pliegues con DAB acumulado" : "")
def res = Ops.detect(rgb, sharp, w, h, P)
int[] lab   = (int[]) res.lab
int nLab    = (int) res.n
int[] tipo  = (int[]) res.tipo
long[] area = (long[]) res.area
long areaTejido = (long) res.areaTejido

def pc = PathClass.fromString(CLASE_ARTEFACTO, COLOR_ARTEFACTO)
pc.setColor(COLOR_ARTEFACTO)
try {
    def gui = qupath.lib.gui.QuPathGUI.getInstance()
    if (gui != null && !gui.getAvailablePathClasses().contains(pc))
        javafx.application.Platform.runLater { gui.getAvailablePathClasses().add(pc) }
} catch (Throwable ignored) { }

def previos = hierarchy.getAnnotationObjects().findAll { it.getPathClass() == pc }
if (!previos.isEmpty()) hierarchy.removeObjects(previos, true)

float[] labF = new float[lab.length]
for (int i = 0; i < lab.length; i++) labF[i] = (float) lab[i]
def fpLab = new FloatProcessor(w, h, labF)
def tts = new ThresholdToSelection()
def plane = ImagePlane.getDefaultPlane()
def nuevos = []
int nGr = 0, nDel = 0, nGri = 0
for (int l = 1; l <= nLab; l++) {
    if (P.areaMinROI > 0 && area[l] < P.areaMinROI * areaTejido) continue
    fpLab.setThreshold(l - 0.5d, l + 0.5d, ImageProcessor.NO_LUT_UPDATE)
    def roiIJ = tts.convert(fpLab)
    if (roiIJ == null) continue
    def roi = IJTools.convertToROI(roiIJ, 0, 0, ds, plane)
    def ann = PathObjects.createAnnotationObject(roi, pc)
    ann.setName(tipo[l] == 1 ? "Pliegue" : tipo[l] == 3 ? "Pliegue gris / arruga" : "Pliegue delgado")
    ann.getMeasurementList().put("Artefacto % del tejido", 100.0d * area[l] / Math.max(1L, areaTejido))
    nuevos << ann
    if (tipo[l] == 1) nGr++ else if (tipo[l] == 3) nGri++ else nDel++
}

if (!nuevos.isEmpty()) hierarchy.getRootObject().addChildObjects(nuevos)
hierarchy.fireHierarchyChangedEvent(this)

if (P.diagnostico) ((List) res.diag).each { println it }
long totArt = 0
for (int l = 1; l <= nLab; l++) totArt += area[l]
println String.format("%s | ROIs: %d (gruesos %d, delgados %d, grises %d) | %.1f%% del tejido | %.1f s",
        nombre, nuevos.size(), nGr, nDel, nGri, 100.0d * totArt / Math.max(1L, areaTejido),
        (System.currentTimeMillis() - t0) / 1000.0d)


class Params {
    int ladoTrabajo, ladoNitidez
    double umbralTejido, umbralTejidoRel
    boolean tejidoAdaptativo
    boolean detectarGruesos, detectarDelgados
    double umbralGrueso, pesoNitidez, areaMinGrueso, areaMinGruesoAlarg, elongGrueso
    double umbralCresta, longMinDelgado, elongMinDelgado, colorMin, colorMinBorroso
    double areaMinROI
    boolean validar, diagnostico
    double factorOD, factorODconRojo, factorRojo, factorODDelgado, factorRojoDelgado, factorExtremo
    boolean crecer, detectarGris
    double factorCrecer, factorCrecerMed, distCrecer, factorGris, areaMinGris, longMinGris
    boolean buscarSimilares, usarResiduo
    double firmaOD, firmaRojo, firmaResiduo, factorResiduoCandidato, factorResiduoZona, factorResiduoGris, factorResiduoGrisLinea, factorResiduoExtremo
    double[] vH = [0.651d, 0.701d, 0.290d] as double[], vD = [0.269d, 0.568d, 0.778d] as double[]
    double factorSimilarMed, factorSimilarGris, fracSimilarPliegue, areaMinSimilar, longMinSimilar, factorSimilarZona, azulMaxSimilar
    boolean rellenarHuecos
    double areaGrande, factorODGrande, fracCrecerPliegue, fracCrecerBorroso, nitidezCrecer, distCerca, huecoMax
    boolean pliegueHematoxilina
    double hemaOD, hemaRojo, hemaProporcionRojo, hemaNitidezMax, hemaElong
    boolean pliegueDAB, esInmune
    String tipoMarcador
    double dabFactor, dabOD, dabRojo, dabSimilarOD, dabSimilarAzul, dabSimilarFactor
    double dabBandaElong, dabBandaRojo, dabBandaComp
    boolean bandaLarga
    double bandaLargo, bandaElong, bandaOD, bandaRojo
    boolean celulasApiladas
    double apiladoOD, apiladoNucleo, apiladoZona, apiladoAreaMin
    float[] hiHem
    int hiW, hiAlto
}

@groovy.transform.CompileStatic
class Ops {

    static float[] gauss(float[] a, int w, int h, double s) {
        FloatProcessor fp = new FloatProcessor(w, h, (float[]) a.clone())
        new GaussianBlur().blurGaussian(fp, s, s, 0.002d)
        return (float[]) fp.getPixels()
    }

    static float[] rank(float[] a, int w, int h, double r, int type) {
        FloatProcessor fp = new FloatProcessor(w, h, (float[]) a.clone())
        new RankFilters().rank(fp, r, type)
        return (float[]) fp.getPixels()
    }

    static boolean[] morph(boolean[] m, int w, int h, double r, int type) {
        float[] f = new float[m.length]
        for (int i = 0; i < m.length; i++) f[i] = m[i] ? 1f : 0f
        float[] g = rank(f, w, h, r, type)
        boolean[] o = new boolean[m.length]
        for (int i = 0; i < m.length; i++) o[i] = g[i] > 0.5f
        return o
    }
    static boolean[] dilate(boolean[] m, int w, int h, double r) { return morph(m, w, h, r, RankFilters.MAX) }
    static boolean[] erode(boolean[] m, int w, int h, double r)  { return morph(m, w, h, r, RankFilters.MIN) }

    static boolean[] and(boolean[] a, boolean[] b) {
        boolean[] o = new boolean[a.length]
        for (int i = 0; i < a.length; i++) o[i] = a[i] && b[i]
        return o
    }

    static double median(float[] a, boolean[] m) {
        int c = 0
        for (int i = 0; i < a.length; i++) if (m[i]) c++
        if (c == 0) return 0d
        float[] v = new float[c]
        int k = 0
        for (int i = 0; i < a.length; i++) if (m[i]) v[k++] = a[i]
        Arrays.sort(v)
        return (c % 2 == 1) ? v[c >> 1] : (v[(c >> 1) - 1] + v[c >> 1]) / 2.0d
    }

    static double pctl(float[] a, boolean[] m, double q) {
        int c = 0
        for (int i = 0; i < a.length; i++) if (m[i]) c++
        if (c == 0) return 0d
        float[] v = new float[c]; int k = 0
        for (int i = 0; i < a.length; i++) if (m[i]) v[k++] = a[i]
        Arrays.sort(v)
        return v[(int) Math.min(c - 1, Math.floor(q * (c - 1)))]
    }

    static float[] hematoxilinaAlta(BufferedImage im, double[] vH, double[] vD) {
        int W = im.getWidth(), H = im.getHeight()
        int[] p = im.getRGB(0, 0, W, H, null, 0, W)
        double[] a = unit(vH), b = unit(vD)
        double[] c = unit([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] as double[])
        double[][] Mi = inv3([a, b, c] as double[][])
        float[] out = new float[p.length]
        for (int i = 0; i < p.length; i++) {
            int q = p[i]
            double r = Math.max(-Math.log10((((q >> 16) & 0xff) + 1d) / 256d), 0d)
            double g = Math.max(-Math.log10((((q >> 8) & 0xff) + 1d) / 256d), 0d)
            double bb = Math.max(-Math.log10(((q & 0xff) + 1d) / 256d), 0d)
            out[i] = (float) Math.max(r * Mi[0][0] + g * Mi[1][0] + bb * Mi[2][0], 0d)
        }
        return out
    }

    static double pctlArr(float[] v, int n, double q) {
        if (n <= 0) return 0d
        float[] c = Arrays.copyOf(v, n); Arrays.sort(c)
        return c[(int) Math.min(n - 1, Math.max(0, Math.round(q * (n - 1))))]
    }

    static double otsu(float[] v, int n) {
        if (n <= 0) return 0d
        double mx = pctlArr(v, n, 0.999d); if (mx <= 0) return 0d
        int B = 256; double[] hist = new double[B]
        for (int i = 0; i < n; i++) { int k = (int) Math.min(B - 1, Math.max(0, v[i] / mx * (B - 1))); hist[k]++ }
        double tot = n, sum = 0; for (int k = 0; k < B; k++) sum += k * hist[k]
        double sB = 0, wB = 0, best = -1, thr = 0
        for (int k = 0; k < B; k++) {
            wB += hist[k]; if (wB == 0) continue
            double wF = tot - wB; if (wF == 0) break
            sB += k * hist[k]
            double mB = sB / wB, mF = (sum - sB) / wF, bt = wB * wF * (mB - mF) * (mB - mF)
            if (bt > best) { best = bt; thr = k }
        }
        return (thr + 0.5d) / (B - 1) * mx
    }

    static float[] hemaBajo(Params P, int[] px, int w, int h, int paso) {
        int hw = P.hiW, hh = P.hiAlto
        double fx = hw / (double) w, fy = hh / (double) h
        int cap = 0
        for (int q : px) cap += (int) (Math.ceil(fx) * Math.ceil(fy))
        float[] out = new float[Math.max(1, cap / paso + 16)]
        int n = 0, cont = 0
        for (int q : px) {
            int x0 = q % w, y0 = Math.floorDiv(q, w)
            int X0 = (int) Math.floor(x0 * fx), X1 = Math.min(hw, (int) Math.floor((x0 + 1) * fx))
            int Y0 = (int) Math.floor(y0 * fy), Y1 = Math.min(hh, (int) Math.floor((y0 + 1) * fy))
            for (int Y = Y0; Y < Y1; Y++) for (int X = X0; X < X1; X++) {
                if ((cont++ % paso) != 0) continue
                if (n >= out.length) out = Arrays.copyOf(out, out.length * 2)
                out[n++] = P.hiHem[Y * hw + X]
            }
        }
        return Arrays.copyOf(out, n)
    }

    static List labelNucleos(float[] hem, int W, int H, double thr) {
        int N = W * H
        int[] labN = new int[N]
        int[] q = new int[N]
        int[] sizes = new int[1024]
        int n = 0
        for (int i = 0; i < N; i++) {
            if (labN[i] != 0 || hem[i] <= thr) continue
            n++
            if (n >= sizes.length) sizes = Arrays.copyOf(sizes, sizes.length * 2)
            int head = 0, tail = 0
            q[tail++] = i; labN[i] = n
            while (head < tail) {
                int p = q[head++]; int x = p % W, y = Math.floorDiv(p, W)
                if (x > 0 && labN[p - 1] == 0 && hem[p - 1] > thr) { labN[p - 1] = n; q[tail++] = p - 1 }
                if (x < W - 1 && labN[p + 1] == 0 && hem[p + 1] > thr) { labN[p + 1] = n; q[tail++] = p + 1 }
                if (y > 0 && labN[p - W] == 0 && hem[p - W] > thr) { labN[p - W] = n; q[tail++] = p - W }
                if (y < H - 1 && labN[p + W] == 0 && hem[p + W] > thr) { labN[p + W] = n; q[tail++] = p + W }
            }
            sizes[n] = tail
        }
        return [labN, Arrays.copyOf(sizes, n + 1)]
    }

    static double confluencia(Params P, int[] labN, int[] sizes, int[] px, int w, int h, double tipico, double fTam) {
        int hw = P.hiW, hh = P.hiAlto
        double fx = hw / (double) w, fy = hh / (double) h
        long nuc = 0, conf = 0
        for (int qq : px) {
            int x0 = qq % w, y0 = Math.floorDiv(qq, w)
            int X0 = (int) Math.floor(x0 * fx), X1 = Math.min(hw, (int) Math.floor((x0 + 1) * fx))
            int Y0 = (int) Math.floor(y0 * fy), Y1 = Math.min(hh, (int) Math.floor((y0 + 1) * fy))
            for (int Y = Y0; Y < Y1; Y++) for (int X = X0; X < X1; X++) {
                int L = labN[Y * hw + X]
                if (L == 0) continue
                nuc++
                if (sizes[L] > fTam * tipico) conf++
            }
        }
        return nuc > 0 ? conf / (double) nuc : 0d
    }

    static double[][] inv3(double[][] m) {
        double a = m[0][0], b = m[0][1], c = m[0][2], d = m[1][0], e = m[1][1], f = m[1][2], g = m[2][0], h = m[2][1], k = m[2][2]
        double det = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g)
        if (Math.abs(det) < 1e-12d) det = 1e-12d
        return [[(e * k - f * h) / det, (c * h - b * k) / det, (b * f - c * e) / det],
                [(f * g - d * k) / det, (a * k - c * g) / det, (c * d - a * f) / det],
                [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det]] as double[][]
    }

    static double[] unit(double[] v) {
        double n = Math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
        return n < 1e-9 ? ([0.577d, 0.577d, 0.577d] as double[]) : ([v[0] / n, v[1] / n, v[2] / n] as double[])
    }

    static double pctlIdx(float[] a, int[] idx, double q) {
        if (idx.length == 0) return 0d
        float[] v = new float[idx.length]
        for (int k = 0; k < idx.length; k++) v[k] = a[idx[k]]
        Arrays.sort(v)
        return v[(int) Math.min(v.length - 1, Math.floor(q * v.length))]
    }

    static double medianIdx(float[] a, int[] idx) {
        if (idx.length == 0) return 0d
        float[] v = new float[idx.length]
        for (int i = 0; i < idx.length; i++) v[i] = a[idx[i]]
        Arrays.sort(v)
        int c = v.length
        return (c % 2 == 1) ? v[c >> 1] : (v[(c >> 1) - 1] + v[c >> 1]) / 2.0d
    }

    static float[] z(float[] a, boolean[] m) {
        double med = median(a, m)
        float[] dev = new float[a.length]
        for (int i = 0; i < a.length; i++) dev[i] = (float) Math.abs(a[i] - med)
        double mad = median(dev, m) * 1.4826d + 1e-6d
        float[] o = new float[a.length]
        for (int i = 0; i < a.length; i++) o[i] = (float) ((a[i] - med) / mad)
        return o
    }

    static int label(boolean[] m, int w, int h, int[] lab, boolean conn8) {
        Arrays.fill(lab, 0)
        int n = 0
        int[] stack = new int[m.length]
        for (int i = 0; i < m.length; i++) {
            if (!m[i] || lab[i] != 0) continue
            n++
            int sp = 0
            stack[sp++] = i
            lab[i] = n
            while (sp > 0) {
                int p = stack[--sp]
                int x = p % w
                int y = Math.floorDiv(p, w)
                for (int dy = -1; dy <= 1; dy++) {
                    for (int dx = -1; dx <= 1; dx++) {
                        if (dx == 0 && dy == 0) continue
                        if (!conn8 && dx != 0 && dy != 0) continue
                        int xx = x + dx, yy = y + dy
                        if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue
                        int q = yy * w + xx
                        if (m[q] && lab[q] == 0) { lab[q] = n; stack[sp++] = q }
                    }
                }
            }
        }
        return n
    }

    static double[][] stats(int[] lab, int n, int w) {
        double[][] s = new double[n + 1][6]
        for (int i = 0; i < lab.length; i++) {
            int l = lab[i]
            if (l == 0) continue
            double x = i % w, y = Math.floorDiv(i, w)
            s[l][0] += 1; s[l][1] += x; s[l][2] += y
            s[l][3] += x * x; s[l][4] += y * y; s[l][5] += x * y
        }
        return s
    }

    static double[] axes(double[] s) {
        double a = s[0]
        double mx = s[1] / a, my = s[2] / a
        double cxx = s[3] / a - mx * mx, cyy = s[4] / a - my * my, cxy = s[5] / a - mx * my
        double tr = (cxx + cyy) / 2d
        double d = Math.sqrt(Math.max(0d, ((cxx - cyy) / 2d) * ((cxx - cyy) / 2d) + cxy * cxy))
        double l1 = tr + d, l2 = Math.max(tr - d, 0d)
        return [4d * Math.sqrt(l1), 4d * Math.sqrt(l2)] as double[]
    }

    static int[][] pixelLists(int[] lab, int n) {
        int[] cnt = new int[n + 1]
        for (int i = 0; i < lab.length; i++) cnt[lab[i]]++
        int[][] out = new int[n + 1][]
        for (int l = 1; l <= n; l++) out[l] = new int[cnt[l]]
        int[] k = new int[n + 1]
        for (int i = 0; i < lab.length; i++) { int l = lab[i]; if (l > 0) out[l][k[l]++] = i }
        return out
    }

    static boolean[] removeSmall(boolean[] m, int w, int h, int minArea) {
        int[] lab = new int[m.length]
        int n = label(m, w, h, lab, true)
        int[] cnt = new int[n + 1]
        for (int i = 0; i < lab.length; i++) cnt[lab[i]]++
        boolean[] o = new boolean[m.length]
        for (int i = 0; i < m.length; i++) o[i] = lab[i] > 0 && cnt[lab[i]] >= minArea
        return o
    }

    static boolean[] fillHoles(boolean[] m, int w, int h) {
        boolean[] bg = new boolean[m.length]
        for (int i = 0; i < m.length; i++) bg[i] = !m[i]
        int[] lab = new int[m.length]
        int n = label(bg, w, h, lab, false)
        boolean[] borde = new boolean[n + 1]
        for (int x = 0; x < w; x++) { borde[lab[x]] = true; borde[lab[(h - 1) * w + x]] = true }
        for (int y = 0; y < h; y++) { borde[lab[y * w]] = true; borde[lab[y * w + w - 1]] = true }
        boolean[] o = new boolean[m.length]
        for (int i = 0; i < m.length; i++) o[i] = m[i] || (lab[i] > 0 && !borde[lab[i]])
        return o
    }

    static float[] sato(float[] a, int w, int h, double[] sigmas) {
        float[] R = new float[a.length]
        for (double s : sigmas) {
            float[] G = gauss(a, w, h, s)
            for (int y = 1; y < h - 1; y++) {
                for (int x = 1; x < w - 1; x++) {
                    int i = y * w + x
                    double dxx = G[i + 1] - 2d * G[i] + G[i - 1]
                    double dyy = G[i + w] - 2d * G[i] + G[i - w]
                    double dxy = (G[i + w + 1] - G[i + w - 1] - G[i - w + 1] + G[i - w - 1]) / 4d
                    double hd = (dxx - dyy) / 2d
                    double lmin = (dxx + dyy) / 2d - Math.sqrt(hd * hd + dxy * dxy)
                    double v = Math.max(-lmin, 0d) * s * s
                    if (v > R[i]) R[i] = (float) v
                }
            }
        }
        return R
    }

    static float[] sharpness(BufferedImage imgF, int w, int h) {
        int wF = imgF.getWidth(), hF = imgF.getHeight()
        int[] p = imgF.getRGB(0, 0, wF, hF, null, 0, wF)
        float[] g = new float[p.length]
        for (int i = 0; i < p.length; i++) {
            int c = p[i]
            g[i] = (float) (0.299d * ((c >> 16) & 0xff) + 0.587d * ((c >> 8) & 0xff) + 0.114d * (c & 0xff))
        }
        FloatProcessor fp = new FloatProcessor(wF, hF, g)
        fp.convolve([0f, 1f, 0f, 1f, -4f, 1f, 0f, 1f, 0f] as float[], 3, 3)
        fp.abs()
        fp.setInterpolationMethod(ImageProcessor.BILINEAR)
        FloatProcessor small = (FloatProcessor) fp.resize(w, h, true)
        return rank((float[]) small.getPixels(), w, h, 7d, RankFilters.MEAN)
    }

    static Map detect(int[] rgb, float[] sharp, int w, int h, Params P) {
        int N = w * h
        float[] odB = new float[N], tot = new float[N], odR = new float[N], odG = new float[N]
        for (int i = 0; i < N; i++) {
            int c = rgb[i]
            double r = -Math.log((((c >> 16) & 0xff) + 1d) / 256d)
            double gg = -Math.log((((c >> 8) & 0xff) + 1d) / 256d)
            double b = -Math.log(((c & 0xff) + 1d) / 256d)
            odB[i] = (float) b
            odR[i] = (float) r
            odG[i] = (float) gg
            tot[i] = (float) (r + gg + b)
        }

        float[] tg = gauss(tot, w, h, 2d)
        boolean[] t = new boolean[N]
        double[] vid = [0d, 0d, 0d] as double[]
        if (P.tejidoAdaptativo) {
            float[] t2 = new float[N]
            for (int i = 0; i < N; i++) t2[i] = tot[i] * tot[i]
            float[] mu = rank(tot, w, h, 3d, RankFilters.MEAN), mu2 = rank(t2, w, h, 3d, RankFilters.MEAN)
            float[] sd = new float[N]
            for (int i = 0; i < N; i++) sd[i] = (float) Math.sqrt(Math.max(mu2[i] - mu[i] * mu[i], 0f))
            boolean[] todo = new boolean[N]; Arrays.fill(todo, true)
            double p30 = pctl(tg, todo, 0.30d)
            boolean[] bajo = new boolean[N]
            for (int i = 0; i < N; i++) bajo[i] = tg[i] <= p30
            double sdMed = median(sd, bajo)
            boolean[] liso = new boolean[N]
            for (int i = 0; i < N; i++) liso[i] = bajo[i] && sd[i] <= sdMed
            vid[0] = median(odR, liso); vid[1] = median(odG, liso); vid[2] = median(odB, liso)
            float[] dist = new float[N]
            for (int i = 0; i < N; i++) {
                double a = odR[i] - vid[0], b = odG[i] - vid[1], c = odB[i] - vid[2]
                dist[i] = (float) Math.sqrt(a * a + b * b + c * c)
            }
            float[] dg = gauss(dist, w, h, 2d)
            for (int i = 0; i < N; i++) t[i] = dg[i] > P.umbralTejidoRel
        } else {
            for (int i = 0; i < N; i++) t[i] = tg[i] > P.umbralTejido
        }
        t = removeSmall(t, w, h, 500)
        t = erode(dilate(t, w, h, 5d), w, h, 5d)
        t = fillHoles(t, w, h)
        long A = 0
        for (int i = 0; i < N; i++) if (t[i]) A++
        List diag0 = []
        diag0 << String.format(Locale.US, "    vidrio de esta imagen: OD R %.3f G %.3f B %.3f | tejido %.0f%% de la imagen", vid[0], vid[1], vid[2], 100d * A / N)

        float[] resD = new float[N]
        double medRes = 1e-4d
        if (true) {
            boolean[] noTr = new boolean[N]
            for (int i = 0; i < N; i++) noTr[i] = !t[i]
            double gR = median(odR, noTr), gG = median(odG, noTr), gB = median(odB, noTr)
            double[] a = unit(P.vH), b = unit(P.vD)
            double[] nr = unit([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] as double[])
            float[] rs = new float[N]
            for (int i = 0; i < N; i++)
                rs[i] = (float) Math.abs(Math.max(odR[i] - gR, 0d) * nr[0] + Math.max(odG[i] - gG, 0d) * nr[1] + Math.max(odB[i] - gB, 0d) * nr[2])
            resD = rank(rs, w, h, 3d, RankFilters.MEDIAN)
            medRes = Math.max(median(resD, t), 1e-4d)
        }
        if (!P.usarResiduo) { Arrays.fill(resD, 1e6f) }

        float[] diff = rank(tot, w, h, 7d, RankFilters.MEDIAN)
        float[] zd = z(diff, t)
        float[] zs = z(sharp, t)
        int[] lab = new int[N]

        boolean[] thick = new boolean[N]
        if (P.detectarGruesos && A > 0) {
            float[] S = new float[N]
            for (int i = 0; i < N; i++) S[i] = (float) (zd[i] - P.pesoNitidez * zs[i])
            S = gauss(S, w, h, 3d)
            boolean[] m = new boolean[N]
            for (int i = 0; i < N; i++) m[i] = t[i] && S[i] > P.umbralGrueso
            int n = label(m, w, h, lab, true)
            double[][] st = stats(lab, n, w)
            boolean[] ok = new boolean[n + 1]
            for (int l = 1; l <= n; l++) {
                double[] ax = axes(st[l])
                double el = ax[0] / Math.max(ax[1], 1d)
                ok[l] = st[l][0] >= P.areaMinGrueso * A || (el > P.elongGrueso && st[l][0] >= P.areaMinGruesoAlarg * A)
            }
            for (int i = 0; i < N; i++) thick[i] = lab[i] > 0 && ok[lab[i]]
            thick = and(dilate(thick, w, h, 4d), t)
        }

        boolean[] thin = new boolean[N]
        boolean[] thinCore = new boolean[N]
        if (P.detectarDelgados && A > 0) {
            float[] R = sato(rank(tot, w, h, 1d, RankFilters.MEDIAN), w, h, [2d, 3d, 4d] as double[])
            boolean[] tin = erode(t, w, h, 6d)
            float[] Rz = z(R, tin)
            boolean[] ridge = new boolean[N]
            for (int i = 0; i < N; i++) ridge[i] = tin[i] && Rz[i] > P.umbralCresta && zd[i] > 0.5f
            ridge = removeSmall(ridge, w, h, 20)
            ridge = erode(dilate(ridge, w, h, 3d), w, h, 3d)

            float[] brown = new float[N]
            for (int i = 0; i < N; i++) brown[i] = (float) (odB[i] / (tot[i] + 1e-6d))
            double ref = Math.max(median(brown, t), 1e-6d)

            int n = label(ridge, w, h, lab, true)
            double[][] st = stats(lab, n, w)
            int[][] px = pixelLists(lab, n)
            boolean[] ok = new boolean[n + 1]
            double Lmin = P.longMinDelgado * Math.max(w, h)
            for (int l = 1; l <= n; l++) {
                double[] ax = axes(st[l])
                double el = ax[0] / Math.max(ax[1], 1d)
                if (ax[0] < Lmin || el < P.elongMinDelgado) continue
                double rb = medianIdx(brown, px[l]) / ref
                double zsh = medianIdx(zs, px[l])
                ok[l] = rb > P.colorMin || (rb > P.colorMinBorroso && zsh < -0.5d)
            }
            for (int i = 0; i < N; i++) { thin[i] = lab[i] > 0 && ok[lab[i]]; thinCore[i] = thin[i] }
            thin = and(dilate(thin, w, h, 5d), t)
        }

        boolean[] fin = new boolean[N]
        for (int i = 0; i < N; i++) fin[i] = thick[i] || thin[i]

        List diag = []
        diag.addAll(diag0)
        if (P.validar) {
            boolean[] noT = new boolean[N]
            for (int i = 0; i < N; i++) noT[i] = !t[i]
            double vidT = median(tot, noT), vidR = median(odR, noT)
            float[] totN = new float[N], redN = new float[N]
            for (int i = 0; i < N; i++) { totN[i] = (float) Math.max(tot[i] - vidT, 0d); redN[i] = (float) Math.max(odR[i] - vidR, 0d) }
            float[] totD = rank(totN, w, h, 3d, RankFilters.MEDIAN), redD = rank(redN, w, h, 3d, RankFilters.MEDIAN)
            boolean[] normal = new boolean[N]
            boolean[] finD = dilate(fin, w, h, 6d)
            for (int i = 0; i < N; i++) normal[i] = t[i] && !finD[i]
            double refT = Math.max(pctl(totD, normal, 0.90d), 1e-4d), refR = Math.max(pctl(redD, normal, 0.90d), 1e-4d)
            float[] hemD = new float[N], dabD = new float[N]
            double refH = 1e-4d, refDab = 1e-4d, compRef = 1d
            if (P.pliegueHematoxilina) {
                double gR2 = median(odR, noT), gG2 = median(odG, noT), gB2 = median(odB, noT)
                double[] a2 = unit(P.vH), b2 = unit(P.vD)
                double[] c2 = unit([a2[1] * b2[2] - a2[2] * b2[1], a2[2] * b2[0] - a2[0] * b2[2], a2[0] * b2[1] - a2[1] * b2[0]] as double[])
                double[][] Mi = inv3([a2, b2, c2] as double[][])
                float[] hh = new float[N], dd = new float[N]
                for (int i = 0; i < N; i++) {
                    double x = Math.max(odR[i] - gR2, 0d), y = Math.max(odG[i] - gG2, 0d), zz = Math.max(odB[i] - gB2, 0d)
                    hh[i] = (float) Math.max(x * Mi[0][0] + y * Mi[1][0] + zz * Mi[2][0], 0d)
                    dd[i] = (float) Math.max(x * Mi[0][1] + y * Mi[1][1] + zz * Mi[2][1], 0d)
                }
                hemD = rank(hh, w, h, 3d, RankFilters.MEDIAN); dabD = rank(dd, w, h, 3d, RankFilters.MEDIAN)
                refH = Math.max(pctl(hemD, normal, 0.90d), 1e-4d); refDab = Math.max(pctl(dabD, normal, 0.90d), 1e-4d)
                double mH = Math.max(median(hemD, normal), 1e-4d), mD = Math.max(median(dabD, normal), 1e-5d)
                compRef = mD / mH
            }
            int nC = label(fin, w, h, lab, true)
            int[][] pxC = pixelLists(lab, nC)
            double[][] stC = stats(lab, nC, w)
            double apiP90 = 0d, apiNuc = 0d, apiT = 0d, apiTipico = 0d, apiIso95 = 0d
            int[] apiLab = null, apiSizes = null
            if (P.celulasApiladas && P.hiHem != null) {
                int nn = 0; for (int i = 0; i < N; i++) if (normal[i]) nn++
                int[] pxN = new int[nn]; int k2 = 0; for (int i = 0; i < N; i++) if (normal[i]) pxN[k2++] = i
                float[] vN = hemaBajo(P, pxN, w, h, 7)
                apiP90 = pctlArr(vN, vN.length, 0.90d); apiT = otsu(vN, vN.length)
                int nq = 0; float[] nucV = new float[vN.length]; for (float x : vN) if (x > apiT) nucV[nq++] = x
                apiNuc = pctlArr(nucV, nq, 0.50d)
                List ln = labelNucleos(P.hiHem, P.hiW, P.hiAlto, apiT)
                apiLab = (int[]) ln[0]; apiSizes = (int[]) ln[1]
                double fx2 = P.hiW / (double) w, fy2 = P.hiAlto / (double) h
                float[] tam = new float[Math.min(apiSizes.length, 200000)]; int nt = 0
                for (int Y = 0; Y < P.hiAlto; Y += 3) for (int X = 0; X < P.hiW; X += 3) {
                    int L = apiLab[Y * P.hiW + X]
                    if (L == 0 || apiSizes[L] < 15) continue
                    int qw = Math.min(h - 1, (int) (Y / fy2)) * w + Math.min(w - 1, (int) (X / fx2))
                    if (!normal[qw] || nt >= tam.length) continue
                    tam[nt++] = (float) apiSizes[L]
                }
                apiTipico = Math.max(pctlArr(tam, nt, 0.50d), 10d)
                double[] sumL = new double[apiSizes.length]
                for (int i = 0; i < apiLab.length; i++) { int L = apiLab[i]; if (L > 0) sumL[L] += P.hiHem[i] }
                boolean[] enNormal = new boolean[apiSizes.length]
                for (int Y = 0; Y < P.hiAlto; Y += 2) for (int X = 0; X < P.hiW; X += 2) {
                    int L = apiLab[Y * P.hiW + X]; if (L == 0) continue
                    int qw = Math.min(h - 1, (int) (Y / fy2)) * w + Math.min(w - 1, (int) (X / fx2))
                    if (normal[qw]) enNormal[L] = true
                }
                float[] medias = new float[apiSizes.length]; int nm = 0
                for (int L = 1; L < apiSizes.length; L++)
                    if (enNormal[L] && apiSizes[L] >= 0.5d * apiTipico && apiSizes[L] <= 2d * apiTipico) medias[nm++] = (float) (sumL[L] / apiSizes[L])
                apiIso95 = pctlArr(medias, nm, 0.95d)
            }
            boolean[] okC = new boolean[nC + 1]
            for (int l = 1; l <= nC; l++) {
                boolean esGrueso = false
                for (int q : pxC[l]) if (thick[q]) { esGrueso = true; break }
                int[] px = pxC[l]
                double rT = medianIdx(totD, px) / refT, rR = medianIdx(redD, px) / refR
                double cx = 0, cy = 0; for (int q : pxC[l]) { cx += q % w; cy += Math.floorDiv(q, w) }
                cx /= pxC[l].length; cy /= pxC[l].length
                double rRes = medianIdx(resD, px) / medRes
                boolean grande = px.length >= P.areaGrande * A
                boolean firma = esGrueso && rT >= P.firmaOD && rR >= P.firmaRojo && rRes >= P.firmaResiduo
                double rH = P.pliegueHematoxilina ? medianIdx(hemD, px) / refH : 0d
                double rDab = P.pliegueHematoxilina ? medianIdx(dabD, px) / refDab : 99d
                double zsC = medianIdx(zs, px)
                double[] axC = axes(stC[l]); double elC = axC[0] / Math.max(axC[1], 1d)
                double rComp = P.pliegueHematoxilina ? (medianIdx(dabD, px) / Math.max(medianIdx(hemD, px), 1e-4d)) / Math.max(compRef, 1e-6d) : 99d
                boolean hema = P.pliegueHematoxilina && esGrueso && rT >= P.hemaOD && rR >= P.hemaRojo &&
                        rR >= P.hemaProporcionRojo * rT && (elC >= P.hemaElong || zsC <= P.hemaNitidezMax)
                boolean dabAc = P.pliegueDAB && P.esInmune && P.pliegueHematoxilina && esGrueso && !hema && !firma &&
                        rT >= P.dabOD && rDab >= P.dabFactor && (rR >= P.dabRojo ||
                        (elC >= P.dabBandaElong && rR >= P.dabBandaRojo && rComp <= P.dabBandaComp))
                double rApiP90 = 0d, rApiNuc = 0d
                if (P.celulasApiladas && P.hiHem != null && apiP90 > 0 && esGrueso) {
                    float[] vC = hemaBajo(P, px, w, h, 3)
                    int nq = 0; float[] nucC = new float[vC.length]; for (float x : vC) if (x > apiT) nucC[nq++] = x
                    if (apiIso95 > 0) {
                        rApiNuc = nq > 0 ? pctlArr(nucC, nq, 0.50d) / apiIso95 : 0d
                        rApiP90 = pctlArr(vC, vC.length, 0.75d) / apiIso95
                    }
                }
                boolean apilado = P.celulasApiladas && esGrueso && !firma && !hema && !dabAc && rT >= P.apiladoOD &&
                        px.length >= P.apiladoAreaMin * N &&
                        rApiNuc >= P.apiladoNucleo && rApiP90 >= P.apiladoZona
                boolean banda = P.bandaLarga && esGrueso && !firma && !hema && !dabAc && axC[0] >= P.bandaLargo * Math.max(w, h) &&
                        elC >= P.bandaElong && rT >= P.bandaOD && rR >= P.bandaRojo && rR >= P.hemaProporcionRojo * rT
                okC[l] = firma || hema || dabAc || banda || apilado || (rT >= P.factorExtremo && rRes >= P.factorResiduoExtremo) ||
                        (rRes >= P.factorResiduoCandidato && (!grande || rT >= P.factorODGrande) &&
                         (esGrueso ? (rT >= P.factorOD || (rT >= P.factorODconRojo && rR >= P.factorRojo))
                                   : (rT >= P.factorODDelgado && rR >= P.factorRojoDelgado)))
                diag << String.format(Locale.US, "    candidato %d (%s, %d px, centro %.2f,%.2f): OD x%.2f, rojo x%.2f, residuo x%.2f, H x%.2f, DAB x%.2f, DAB/H x%.2f, nitidez z %.2f, elong %.1f, apilado: nucleos x%.2f zona x%.2f del nucleo mas oscuro -> %s", l, esGrueso ? "grueso" : "delgado",
                        pxC[l].length, cx / w, cy / h, rT, rR, rRes, rH, rDab, rComp, zsC, elC, rApiNuc, rApiP90, okC[l] ? (hema && !firma ? "ARTEFACTO (pliegue de hematoxilina)" : dabAc ? (rR >= P.dabRojo ? "ARTEFACTO (pliegue con DAB acumulado)" : "ARTEFACTO (borde enrollado con DAB)") : banda ? "ARTEFACTO (banda larga plegada)" : apilado ? "ARTEFACTO (celulas apiladas)" : "ARTEFACTO") : (grande && rT < P.factorODGrande && rRes >= P.factorResiduoCandidato ? String.format(Locale.US, "descartado (zona grande %.0f%% del tejido apenas mas oscura: tejido denso, no pliegue)", 100d * px.length / A) : rRes < P.factorResiduoCandidato ? "descartado (color de tincion H/DAB: tejido positivo, no pliegue)" : "descartado (tejido mas cafe, no mas grueso)"))
            }
            for (int i = 0; i < N; i++) {
                boolean k = lab[i] > 0 && okC[lab[i]]
                fin[i] = k; if (!k) { thick[i] = false; thin[i] = false }
            }
            if (P.crecer) {
                double vR0 = median(odR, noT), vG0 = median(odG, noT), vB0 = median(odB, noT)
                float[] mnC = new float[N]
                for (int i = 0; i < N; i++) mnC[i] = (float) Math.max(Math.min(odR[i] - vR0, Math.min(odG[i] - vG0, odB[i] - vB0)), 0d)
                float[] mnCD = rank(mnC, w, h, 2d, RankFilters.MEDIAN)
                boolean[] finD2 = dilate(fin, w, h, 6d)
                boolean[] norm2 = new boolean[N]
                for (int i = 0; i < N; i++) norm2[i] = t[i] && !finD2[i]
                double medT = Math.max(median(totD, norm2), 1e-4d), medG = Math.max(median(mnCD, norm2), 1e-4d)
                int dMax = (int) Math.round(P.distCrecer * Math.max(w, h))
                double odPliegue0 = 0d
                if (true) { int nf = 0; for (int i = 0; i < N; i++) if (fin[i]) nf++; if (nf > 0) odPliegue0 = median(totD, fin) }
                double minCrecer = P.fracCrecerPliegue * odPliegue0, minCrecerR = P.fracCrecerBorroso * odPliegue0
                int dCerca = (int) Math.round(P.distCerca * Math.max(w, h))
                int[] dist = new int[N]; Arrays.fill(dist, -1)
                int[] cola = new int[N]; int ini = 0, finC = 0
                for (int i = 0; i < N; i++) if (fin[i]) { dist[i] = 0; cola[finC++] = i }
                int nAgregados = 0
                while (ini < finC) {
                    int p = cola[ini++]
                    if (dist[p] >= dMax) continue
                    int x = p % w, y = Math.floorDiv(p, w)
                    for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                        int xx = x + dx, yy = y + dy
                        if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue
                        int q = yy * w + xx
                        if (dist[q] >= 0 || !t[q]) continue
                        boolean oscuro = totD[q] >= P.factorCrecer * refT ||
                                         (totD[q] >= P.factorCrecerMed * medT && mnCD[q] >= P.factorCrecerMed * medG)
                        boolean cerca = dist[p] + 1 <= dCerca
                        if (!oscuro || (!cerca && totD[q] < minCrecer && (totD[q] < minCrecerR || zs[q] > P.nitidezCrecer))) continue
                        dist[q] = dist[p] + 1; cola[finC++] = q
                        fin[q] = true; if (thick[p]) thick[q] = true; nAgregados++
                    }
                }
                if (nAgregados > 0) diag << String.format(Locale.US, "    crecimiento: +%d px de tejido vecino igual de oscuro unidos a los pliegues", nAgregados)

                if (P.buscarSimilares) {
                    int nFin = 0; for (int i = 0; i < N; i++) if (fin[i]) nFin++
                    if (nFin > 0) {
                        double plT = median(totD, fin), plG = median(mnCD, fin)
                        double umT = Math.max(P.factorSimilarMed * medT, P.fracSimilarPliegue * plT)
                        double umG = Math.max(P.factorSimilarGris * medG, P.fracSimilarPliegue * plG)
                        boolean[] sm = new boolean[N]
                        for (int i = 0; i < N; i++) sm[i] = t[i] && !fin[i] && totD[i] >= umT && mnCD[i] >= umG
                        sm = removeSmall(sm, w, h, 15)
                        sm = erode(dilate(sm, w, h, 3d), w, h, 3d)
                        int[] labS = new int[N]
                        int nS = label(sm, w, h, labS, true)
                        double[][] stS = stats(labS, nS, w)
                        double rNorm = Math.max(median(resD, norm2), 1e-4d)
                        int[][] pxS = pixelLists(labS, nS)
                        boolean[] okS = new boolean[nS + 1]
                        double LminS = P.longMinSimilar * Math.max(w, h)
                        for (int l = 1; l <= nS; l++) {
                            double[] ax = axes(stS[l])
                            double el = ax[0] / Math.max(ax[1], 1d)
                            boolean tam = stS[l][0] >= P.areaMinSimilar * A || (ax[0] >= LminS && el >= 3d)
                            if (!tam) continue
                            double odRel = medianIdx(totD, pxS[l]) / medT
                            int nAz = 0; for (int q : pxS[l]) if (odR[q] - vR0 > 1.05d * (odB[q] - vB0) && totN[q] > 0.3f) nAz++
                            double fAz = nAz / (double) pxS[l].length
                            double resRel = medianIdx(resD, pxS[l]) / rNorm
                            okS[l] = odRel >= P.factorSimilarZona && fAz <= P.azulMaxSimilar && (!P.usarResiduo || resRel >= P.factorResiduoZona)
                            double rDabS = P.pliegueHematoxilina ? medianIdx(dabD, pxS[l]) / refDab : 0d
                            boolean dabS = P.pliegueDAB && P.esInmune && !okS[l] && odRel >= P.dabSimilarOD &&
                                    fAz <= P.dabSimilarAzul && rDabS >= P.dabSimilarFactor
                            if (dabS) okS[l] = true
                            diag << String.format(Locale.US, "    similar %d (%d px, centro %.2f,%.2f, largo %.0f px): OD x%.2f, nucleos azules %.0f%%, residuo x%.2f, DAB x%.2f -> %s",
                                    l, (int) stS[l][0], stS[l][1] / stS[l][0] / w, stS[l][2] / stS[l][0] / h, ax[0],
                                    odRel, 100d * fAz, resRel, rDabS, okS[l] ? (dabS ? "ARTEFACTO (otro pliegue con DAB acumulado)" : "ARTEFACTO (segundo pliegue)") : (odRel < P.factorSimilarZona ? "descartado (poco oscuro)" :
                                    (fAz > P.azulMaxSimilar ? "descartado (nucleos visibles: tejido, no pliegue)" : "descartado (color de tincion H/DAB: tejido positivo, no pliegue)")))
                        }
                        int nSim = 0
                        for (int i = 0; i < N; i++) if (labS[i] > 0 && okS[labS[i]] && t[i]) { fin[i] = true; thick[i] = true; nSim++ }
                        diag << String.format(Locale.US, "    similares: pliegue OD %.3f gris %.3f | umbral OD %.3f gris %.3f | +%d px", plT, plG, umT, umG, nSim)
                    }
                }
            }
        }

        boolean[] gris = new boolean[N]
        if (P.detectarGris && A > 0) {
            boolean[] noT2 = new boolean[N]
            for (int i = 0; i < N; i++) noT2[i] = !t[i]
            double vR = median(odR, noT2), vG = median(odG, noT2), vB = median(odB, noT2)
            float[] mn = new float[N]
            for (int i = 0; i < N; i++) mn[i] = (float) Math.max(Math.min(odR[i] - vR, Math.min(odG[i] - vG, odB[i] - vB)), 0d)
            float[] mnD = rank(mn, w, h, 2d, RankFilters.MEDIAN)
            double refG = Math.max(pctl(mnD, t, 0.90d), 1e-4d)
            boolean[] g = new boolean[N]
            for (int i = 0; i < N; i++) g[i] = t[i] && mnD[i] >= P.factorGris * refG
            g = removeSmall(g, w, h, 15)
            g = erode(dilate(g, w, h, 2d), w, h, 2d)
            int nG = label(g, w, h, lab, true)
            double[][] stG = stats(lab, nG, w)
            int[][] pxG = pixelLists(lab, nG)
            boolean[] okG = new boolean[nG + 1]
            double LminG = P.longMinGris * Math.max(w, h)
            for (int l = 1; l <= nG; l++) {
                double[] ax = axes(stG[l])
                double el = ax[0] / Math.max(ax[1], 1d)
                boolean esLinea = ax[0] >= LminG && el >= 4d
                okG[l] = stG[l][0] >= P.areaMinGris * A || esLinea
                double gRes = medianIdx(resD, pxG[l]) / medRes
                double umRes = esLinea ? P.factorResiduoGrisLinea : P.factorResiduoGris
                if (okG[l] && gRes < umRes) {
                    diag << String.format(Locale.US, "    gris %d (%d px, centro %.2f,%.2f, %s): residuo x%.2f -> descartado (color de tincion H/DAB: tejido positivo)",
                            l, (int) stG[l][0], stG[l][1] / stG[l][0] / w, stG[l][2] / stG[l][0] / h, esLinea ? "linea" : "mancha", gRes)
                    okG[l] = false
                }
                if (okG[l]) {
                    double cx = stG[l][1] / stG[l][0], cy = stG[l][2] / stG[l][0]
                    diag << String.format(Locale.US, "    gris %d (%d px, centro %.2f,%.2f, largo %.0f px): gris x%.2f -> ARTEFACTO (pliegue gris / arruga), residuo x%.2f",
                            l, (int) stG[l][0], cx / w, cy / h, ax[0], medianIdx(mnD, pxG[l]) / refG, gRes)
                }
            }
            for (int i = 0; i < N; i++) gris[i] = lab[i] > 0 && okG[lab[i]]
            gris = and(dilate(gris, w, h, 3d), t)
            for (int i = 0; i < N; i++) if (gris[i]) fin[i] = true
        }

        if (P.rellenarHuecos) {
            boolean[] lleno = fillHoles(fin, w, h)
            boolean[] hueco = new boolean[N]
            for (int i = 0; i < N; i++) hueco[i] = lleno[i] && !fin[i]
            int[] labH = new int[N]
            int nH = label(hueco, w, h, labH, false)
            long[] aH = new long[nH + 1]
            for (int i = 0; i < N; i++) if (labH[i] > 0) aH[labH[i]]++
            for (int i = 0; i < N; i++) if (labH[i] > 0 && aH[labH[i]] <= P.huecoMax * A && t[i]) fin[i] = true
        }

        int nF = label(fin, w, h, lab, true)
        int[] tipo = new int[nF + 1]
        long[] area = new long[nF + 1]
        Arrays.fill(tipo, 2)
        for (int i = 0; i < N; i++) {
            int l = lab[i]
            if (l == 0) continue
            area[l]++
            if (thick[i]) tipo[l] = 1
            else if (gris[i] && tipo[l] != 1) tipo[l] = 3
        }
        return [lab: lab, n: nF, tipo: tipo, area: area, areaTejido: A, diag: diag]
    }
}
