import qupath.lib.common.GeneralTools
import java.util.regex.Pattern

def PATRON_PACIENTE = Pattern.compile("(BC\\d{3,})", Pattern.CASE_INSENSITIVE)
def PATRON_NEGATIVO = ~/(?i)(control[_\- ]?n(eg(ativo)?)?|negativo|ctrl[_\- ]?neg)(?![a-z])/
def BASE = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"))

def server = getCurrentServer()
def entry = getProjectEntry()
def nombreImg = (entry != null ? entry.getImageName()
                              : GeneralTools.stripExtension(server.getMetadata().getName())).replaceAll("[\\\\/:*?\"<>|]", "_")
def celulas = getCellObjects()
if (celulas.isEmpty()) { print "[${nombreImg}] sin celulas."; return }

def cfgF = new File(buildFilePath(BASE, "positividad", nombreImg + "__config.txt"))
if (!cfgF.exists()) { print "[${nombreImg}] no encuentro ${cfgF.getName()}: corre primero el 06."; return }
def cfg = [:]
cfgF.readLines("UTF-8").each { l -> int k = l.indexOf('='); if (k > 0) cfg[l.substring(0, k).trim()] = l.substring(k + 1).trim() }
def MARCADOR = cfg.marcador
boolean INMUNE = cfg.tipo == 'inmune'
boolean MEMB = cfg.membrana == 'true'
def mPac = PATRON_PACIENTE.matcher(nombreImg)
def paciente = mPac.find() ? mPac.group(1).toUpperCase() : "DESCONOCIDO"
boolean ES_NEGATIVO = (cfg.control_negativo ?: '0') == '1' || (nombreImg =~ PATRON_NEGATIVO).find()
if (ES_NEGATIVO) { paciente = "NEGATIVO"; cfg.control_negativo = '1' }

def claseDe = { c ->
    def pc = c.getPathClass()
    def n = pc == null ? null : pc.getBaseClass().getName()?.toLowerCase()
    if (n == null) return 'otros'
    if (n.startsWith('descartada')) return null
    if (n in ['tumor', 'tumour']) return 'tumor'
    if (n in ['stroma', 'estroma']) return 'estroma'
    if (n in ['infiltrante', 'til']) return 'infiltrante'
    if (n == 'incierto') return 'incierto'
    return 'otros'
}
def leerNivel = { c, String nm ->
    def v = c.getMeasurementList().get(nm)
    (v == null || Double.isNaN(v)) ? -1 : (int) Math.round(v)
}

def CLASES = ['todas', 'tumor', 'estroma', 'infiltrante', 'incierto']
def COMPS = ['principal': 'pos_nivel', 'nucleo': 'pos_nivel_nucleo', 'citoplasma': 'pos_nivel_citoplasma', 'celula': 'pos_nivel_celula']
def n = [:]; def niv = [:]; def mem = [:]
CLASES.each { cl ->
    n[cl] = 0; mem[cl] = [0, 0] as int[]
    niv[cl] = [:]; COMPS.keySet().each { k -> niv[cl][k] = [0, 0, 0, 0] as int[] }
}
int sinMedir = 0
for (c in celulas) {
    def cl = claseDe(c); if (cl == null) continue
    def destinos = (cl in CLASES) ? ['todas', cl] : ['todas']
    int p = leerNivel(c, 'pos_nivel'); if (p < 0) { sinMedir++; continue }
    destinos.each { d ->
        n[d]++
        COMPS.each { k, nm -> int v = leerNivel(c, nm); if (v >= 0 && v <= 3) niv[d][k][v]++ }
        if (MEMB) { int mp = leerNivel(c, 'pos_membrana_positiva'); if (mp >= 0) { mem[d][1]++; if (mp == 1) mem[d][0]++ } }
    }
}

def cab = ['imagen', 'paciente', 'marcador', 'tipo', 'compartimento', 'infiltrantes_evaluable', 'indice_anidamiento', 'perfil']
def fila = [nombreImg, paciente, MARCADOR, cfg.tipo, cfg.compartimento, cfg.infiltrantes_evaluable ?: '', cfg.indice_anidamiento ?: '',
            cfg.perfil ?: '']
if (INMUNE) { cab << 'umbral'; fila << (cfg.umbrales ?: '') }
else {
    ['nucleo', 'citoplasma', 'celula'].each { k -> cab << "umbrales_${k}".toString(); fila << (cfg["umbrales_" + k] ?: cfg.umbrales ?: '') }
    if (MEMB) { cab << 'memb_umbral'; fila << (cfg.memb_umbral ?: ''); cab << 'memb_cobertura'; fila << (cfg.memb_cobertura ?: '') }
    cab << 'umbrales_fuente'; fila << ((cfg.umbrales_fuente ?: 'preset').replace(',', ';'))
    cab << 'fondo'; fila << (cfg.fondo ?: ''); cab << 'fondo_fuente'; fila << ((cfg.fondo_fuente ?: '').replace(',', ';'))
    cab << 'dab_vidrio'; fila << (cfg.dab_vidrio ?: '')
    cab << 'lote'; fila << ((cfg.lote ?: '').replace(',', ';'))
    cab << 'calibracion_id'; fila << (cfg.calibracion_id ?: '')
    cab << 'fondo_lote_restado'; fila << ((cfg.fondo_lote_restado ?: '').trim().replaceAll('\\s+', ';'))
    def mlRaiz = getCurrentHierarchy().getRootObject().getMeasurementList()
    def nomComp = ['nucleo': 'nucleo', 'citoplasma': 'citoplasma', 'celula': 'celula completa', 'membrana': 'celula completa']
    String compP = nomComp[cfg.compartimento] ?: 'celula completa'
    ['todas': 'Todas', 'tumor': 'Tumor', 'estroma': 'Estroma', 'infiltrante': 'Infiltrante'].each { k, nm ->
        def v = mlRaiz.get("${MARCADOR} ${nm}: DAB neto mediana (${compP})".toString())
        cab << "dabneto_${k}".toString(); fila << ((v == null || Double.isNaN(v)) ? '' : String.format(Locale.US, '%.4f', v))
    }
}
cab << 'control_negativo'; fila << (cfg.control_negativo ?: '0')
CLASES.each { cl ->
    cab << "n_${cl}"; fila << n[cl]
    if (cl == 'incierto') return
    if (INMUNE || cl == 'infiltrante') {
        int[] pr_ = niv[cl]['principal']
        cab << "n_pos_${cl}"; fila << (pr_[1] + pr_[2] + pr_[3])
        cab << "n_neg_${cl}"; fila << pr_[0]
        if (!INMUNE && MEMB) { cab << "${cl}_mem_pos"; fila << mem[cl][0]; cab << "${cl}_mem_eval"; fila << mem[cl][1] }
    } else {
        COMPS.keySet().each { k -> (0..3).each { lv -> cab << "${cl}_${k}_n${lv}"; fila << niv[cl][k][lv] } }
        if (MEMB) { cab << "${cl}_mem_pos"; fila << mem[cl][0]; cab << "${cl}_mem_eval"; fila << mem[cl][1] }
    }
}

def csv = new File(buildFilePath(BASE, "positividad_${MARCADOR}_por_imagen.csv"))
def lock = new File(csv.getAbsolutePath() + ".lock")
def raf = new RandomAccessFile(lock, "rw"); def canal = raf.getChannel(); def candado = canal.lock()
try {
    def previas = csv.exists() ? csv.readLines("UTF-8") : []
    if (!previas.isEmpty() && previas[0] != cab.join(",")) {
        print "AVISO: la cabecera cambio (otro marcador o version): se reescribe ${csv.getName()} solo con las imagenes compatibles."
        previas = previas.findAll { it.split(",", -1).length == cab.size() }
    }
    def salida = [cab.join(",")]; boolean reemplazo = false
    for (int i = 1; i < previas.size(); i++) {
        def l = previas[i]; if (l == null || l.trim().isEmpty()) continue
        def primer = l.split(",", 2)[0]
        if (primer == 'imagen') continue
        if (primer == nombreImg) { salida << fila.join(","); reemplazo = true } else salida << l
    }
    if (!reemplazo) salida << fila.join(",")
    csv.withWriter("UTF-8") { w -> salida.each { w.writeLine(it) } }
    try {
        def dirNota = new File(System.getProperty("user.home"), ".mv13_5p"); dirNota.mkdirs()
        new File(dirNota, "ultimo_07.txt").withWriter("UTF-8") { w ->
            w.writeLine("carpeta=" + csv.getParentFile().getAbsolutePath())
            w.writeLine("csv=" + csv.getAbsolutePath())
            w.writeLine("marcador=" + MARCADOR)
            w.writeLine("fecha=" + new Date().toString())
        }
    } catch (Throwable e) { print "AVISO: no pude guardar la nota para el 08: " + e.getMessage() }
    if (ES_NEGATIVO) println "[${nombreImg}] CONTROL NEGATIVO -> paciente NEGATIVO (fuera del promedio por paciente y del 10)"
    else if (paciente == "DESCONOCIDO") println "[${nombreImg}] AVISO: sin codigo BCnnn en el nombre -> paciente DESCONOCIDO (fuera del promedio por paciente y del 10)"
    print "[${nombreImg}] ${MARCADOR} ${cfg.tipo} | tumor=${n.tumor} estroma=${n.estroma} infiltrante=${n.infiltrante} " +
          "(evaluable=${cfg.infiltrantes_evaluable}) incierto=${n.incierto}" + (sinMedir ? " | ${sinMedir} sin medir" : "") +
          " -> ${csv.getName()} [${salida.size() - 1} imagenes]"
} finally { candado.release(); canal.close(); raf.close() }
