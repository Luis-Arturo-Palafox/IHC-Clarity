/**
 * =============================================================================
 *  06_positividad.groovy   (QuPath 0.7.0 | H-DAB | MV13_5P v5.2 ROI Negativo - 06 + 06b EN UN SOLO SCRIPT)
 * =============================================================================
 *  Positividad DAB por celula, separada por clase del modelo:
 *      Tumor | Estroma | Infiltrante (de tumor) | Incierto
 *
 *  UNA SOLA LINEA para elegir el marcador:   def MARCADOR = "MICA"
 *  UN SOLO PASO:  Run -> Run for project   (ya no hay 06b aparte)
 *
 *  Dos tipos de marcador (definidos en PRESETS, abajo):
 *    - "inmune"    (CD16, CD56, CD161, CD8...): positiva / negativa con el umbral del preset.
 *    - "molecular" (PODN, MICA, IL22RA2, S100B): Negativa / 1+ / 2+ / 3+ en nucleo, citoplasma y
 *                  celula completa; el compartimento "principal" del preset colorea. Membrana opcional.
 *
 *  MOLECULARES: CALIBRACION AUTOMATICA DENTRO DEL MISMO SCRIPT
 *    En la PRIMERA imagen de "Run for project" el script:
 *      1) mide el DAB de cada celula de TODAS las imagenes del proyecto (fondo medido en el vidrio de
 *         cada imagen) y lo guarda en positividad/calibracion/<imagen>__dab_<MARCADOR>.csv,
 *      2) calibra con el CONTROL NEGATIVO (imagen con "control_N" o "Negativo" en el nombre):
 *         - FONDO POR LOTE: piso (p5) del estroma de cada lote ("NA4" en NA4_MICA_...) menos el del
 *           control; se resta a cada celula de ese lote,
 *         - 1+ = percentil 95 del control, POR CLASE (Tumor / Estroma / Infiltrante),
 *         - 2+ / 3+ = ESCALA POR POBLACIONES (por defecto): las tumorales positivas del proyecto se
 *           describen como tres poblaciones de tincion (leve, moderada, fuerte) y los cortes van donde
 *           una celula pasa a ser mas probable de la siguiente poblacion (opciones: 'rangos', 'porcentajes'),
 *         y guarda positividad/umbrales_<MARCADOR>_calibrados.txt (+ reportes de control de calidad),
 *      3) clasifica esa imagen. Las demas imagenes del lote usan esa calibracion y solo se clasifican.
 *    La calibracion se rehace SOLA si cambia algo: imagenes nuevas, celulas distintas (modelo
 *    re-aplicado), VECTORES DISTINTOS en el preset del marcador (se vuelve a medir todo el proyecto
 *    con los vectores nuevos), o borras el archivo de umbrales. Si solo corres "Run" en una imagen y no hay
 *    calibracion, tambien la hace (mide todo el proyecto: tarda).
 *    Celulas sin medicion (NaN) se excluyen. "DAB neto mediana" por clase = medida continua.
 *
 *  v5.2 -- ROI "NEGATIVO" (cuando NO tienes una imagen completa de control negativo):
 *    Dibuja en QuPath una anotacion (rectangulo, poligono o pincel) y ponle de NOMBRE o de CLASE
 *    "Negativo" (tambien sirve "Control_N" / "Ctrl neg") en cualquier imagen del proyecto, sobre tejido
 *    que sea control negativo. Puedes poner varias, en una o en varias imagenes. Guarda la imagen.
 *      - Las celulas cuyo centro cae dentro de ese ROI se usan en la calibracion EXACTAMENTE como si
 *        fueran una imagen "Negativo" (1+ = p95 por clase, piso del fondo, mediana del control).
 *      - USAR_ROI_NEGATIVO = 'si_no_hay_imagen' (por defecto): los ROI solo se usan si el proyecto NO
 *        tiene una imagen completa con "Negativo" en el nombre. 'siempre' = junta imagen(es) y ROI.
 *        'nunca' = se ignoran los ROI.
 *      - EXCLUIR_ROI_DE_RESULTADOS = true: esas celulas NO cuentan en los % de su imagen (igual que la
 *        imagen control no cuenta para la paciente); quedan en gris "Control negativo (ROI)" y el 07 las
 *        deja fuera. El resto de la imagen se mide normal y SI cuenta para su paciente.
 *      - Si agregas o cambias un ROI, la siguiente corrida lo detecta y recalibra sola. Si ya habia una
 *        calibracion vigente y el ROI esta en una imagen que se procesa tarde, pon RECALIBRAR_AHORA = true.
 *      - Marcadores INMUNES (CD161, CD16...) no se calibran con control (usan su 'umbral'): el ROI se excluye
 *        de los % y el log dice cuantas celulas del ROI salen positivas y el p95 sugerido como umbral.
 *  Escribe por imagen: medidas pos_* en cada celula, resultados "<MARCADOR> <clase>: ..." en la
 *  imagen y positividad/<imagen>__config.txt (lo usa el 07).
 *  Orden: 00 -> 01..05 (modelo) -> 06 (Run for project) -> 07 -> python 08 -> python 09
 * =============================================================================
 */
import qupath.lib.objects.classes.PathClass
import qupath.lib.objects.PathObjects
import qupath.lib.common.ColorTools
import qupath.lib.common.GeneralTools
import qupath.lib.regions.RegionRequest
import qupath.lib.roi.GeometryTools
import qupath.lib.color.ColorDeconvolutionStains
import qupath.lib.images.servers.TransformedServerBuilder
import qupath.lib.analysis.features.ObjectMeasurements
import qupath.lib.images.ImageData

// =============================================================================
//  >>> UNICA LINEA QUE CAMBIAS <<<   CD16 | CD56 | CD161 | CD4 | CD8 | LAG3 | TIM3 | FOXP3 | CTLA4 | PD1 | CD28 | CD25 | CD16EVAL | PODN | MICA | IL22RA2 | S100B
def MARCADOR = "MICA"
// =============================================================================

// -----------------------------------------------------------------------------
//  PRESETS. Para agregar un marcador: copia una linea y cambia valores.
//   tipo       : "inmune" (pos/neg) | "molecular" (0/1+/2+/3+)
//   h, d, bg   : vectores Hematoxilina / DAB y fondo RGB (MISMOS que en el 00)
//   comp       : compartimento principal: "celula" | "citoplasma" | "nucleo" | "membrana"
//   umbral     : inmune -> un valor (DAB mean >= umbral = positiva)
//   MOLECULARES: un juego de umbrales [1+, 2+, 3+] POR COMPARTIMENTO (DAB media del compartimento):
//     umbrales_nucleo     : DAB media del NUCLEO       -> pos_nivel_nucleo
//     umbrales_citoplasma : DAB media del CITOPLASMA   -> pos_nivel_citoplasma
//     umbrales_celula     : DAB media de la CELULA COMPLETA (nucleo + citoplasma) -> pos_nivel_celula
//     (el compartimento 'comp' es el PRINCIPAL: colorea la celula y va en pos_nivel)
//     (compatibilidad: si un preset trae solo 'umbrales: [..]', vale para los tres compartimentos)
//   membrana   : true = mide cobertura de membrana (positiva / negativa) y la reporta, con:
//     memb_umbral     : DAB minimo de un PIXEL del anillo de membrana para contarlo como tenido
//     memb_cobertura  : membrana+ si >= esta fraccion del anillo esta tenida (0.05 = 5 %)
//     memb_banda      : grosor del anillo de membrana en px
//   calibrado  : false = valores de partida: revisa la sugerencia Otsu del log
//   calibrar_con_control : true (por defecto en TODOS los moleculares) = fondo medido en cada imagen +
//                          umbrales calculados con la imagen
//                          "control_N" (calibracion automatica de este mismo script).
//
//  MV12.3 -- DE DONDE SALEN LOS VECTORES Y LOS UMBRALES
//   INMUNES (normalizados con Macenko por el 000): usa los vectores que imprime el 000
//     (objetivo_macenko_<MARCADOR>.json en la carpeta _Ajustada): todas las imagenes normalizadas
//     tienen esos vectores. Calibra el 'umbral' SOBRE las imagenes normalizadas. Si cambias el
//     umbral, cambialo tambien en UMBRAL_POSITIVIDAD_INMUNE de ts_common (reglas DAB del 04/04m).
//   MOLECULARES (sin normalizar): vectores de control estimados en QuPath (Analyze > Estimate
//     stain vectors) en 2-3 imagenes con 3+, los MISMOS que en el PRESET del 00. El fondo se mide en
//     cada imagen y los umbrales [1+, 2+, 3+] salen del CONTROL NEGATIVO de cada proyecto (calibracion automatica):
//     una imagen con "control_N" o "Negativo" en el nombre. Si cambias los vectores, se recalibra solo.
// -----------------------------------------------------------------------------
def PRESETS = [
    // --- inmunes (positivo / negativo) ---
    'CD16'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: true],
    'CD56'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'CD161'  : [tipo: 'inmune', h: [0.711, 0.668, 0.22], d: [0.442, 0.687, 0.576], bg: [233, 222, 229],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    // inmunes nuevos: vectores y umbral de CD16 como punto de partida (calibrado: false)
    'CD4'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'CD8'    : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'LAG3'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'TIM3'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'FOXP3'  : [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.2116, 0.5824, 0.7848], bg: [247, 242, 243],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],   // tincion NUCLEAR
    'CTLA4'  : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    // PD1: vectores que imprimio el 000 (Output_PD1_Ajustada/objetivo_macenko_PD1.json); los MISMOS que en el 00
    'PD1'    : [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.2289, 0.5508, 0.8027], bg: [247, 242, 243],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    // CD28 y CD25 (membrana/citoplasma -> celula completa): vectores de CD16 como punto de partida;
    // reemplazalos por los que imprime el 000 (los MISMOS que en el preset del 00)
    'CD28'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    'CD25'   : [tipo: 'inmune', h: [0.685, 0.701, 0.2], d: [0.229, 0.551, 0.803], bg: [239, 232, 232],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    // CD16EVAL = CD16 de EVALUACION (marcador aparte; el preset 'CD16' es el del entrenamiento y NO se toca).
    // Vectores de CD16 como punto de partida -> reemplazalos por los que imprime el 000 (los MISMOS que en el 00)
    'CD16EVAL': [tipo: 'inmune', h: [0.7119, 0.6613, 0.2364], d: [0.209, 0.5533, 0.8063], bg: [247, 242, 243],
                comp: 'celula', umbral: 0.10, membrana: false, calibrado: false],
    // --- moleculares (0 / 1+ / 2+ / 3+) ---   umbrales [1+, 2+, 3+] de DAB media por compartimento
    // TODOS con calibrar_con_control: true -> fondo propio de cada imagen + umbrales del control negativo (calibracion automatica);
    // los umbrales escritos aqui quedan solo de RESPALDO (no se usan mientras exista la calibracion)
    'PODN'   : [tipo: 'molecular', h: [0.728, 0.627, 0.276],
                d: [0.25, 0.471, 0.846], bg: [233,232, 238],
                comp: 'citoplasma',
                umbrales_nucleo:     [0.07, 0.10, 0.14],
                umbrales_citoplasma: [0.07, 0.10, 0.14],
                umbrales_celula:     [0.07, 0.10, 0.14],
                membrana: false, calibrado: false,
                calibrar_con_control: true],
    'IL22RA2': [tipo: 'molecular', h: [0.6928628971050609, 0.6806998417331629, 0.23788386090617594],
                d: [0.39088902514176027, 0.6403535370061665, 0.6611755573729391], bg: [183, 173, 200],
                comp: 'celula',
                umbrales_nucleo:     [0.07, 0.10, 0.14],
                umbrales_citoplasma: [0.07, 0.10, 0.14],
                umbrales_celula:     [0.07, 0.10, 0.14],
                membrana: false, calibrado: true,
                calibrar_con_control: true],
    // MICA: vectores y umbrales del proyecto MICA ANTERIOR (misma escala de DAB que la positividad previa)
    'MICA'   : [tipo: 'molecular', h: [0.943, 0.301, 0.139], d: [0.31, 0.472, 0.825], bg: [226, 220, 205],
                comp: 'citoplasma',
                umbrales_nucleo:     [0.0008, 0.005, 0.03],     // U_NUC_DEBIL, U_NUC_MOD, U_NUC_FUERTE
                umbrales_citoplasma: [0.0008, 0.005, 0.03],     // U_CITO_DEBIL, U_CITO_MOD, U_CITO_FUERTE
                umbrales_celula:     [0.0008, 0.005, 0.03],     // celula completa (no estaba en el script anterior)
                membrana: true, memb_umbral: 0.05, memb_cobertura: 0.05, memb_banda: 2.0,
                calibrado: true,
                calibrar_con_control: true],
    'S100B'  : [tipo: 'molecular', h: [0.651, 0.701, 0.290], d: [0.269, 0.568, 0.778], bg: [255, 255, 255],
                comp: 'celula',
                umbrales_nucleo:     [0.07, 0.10, 0.14],
                umbrales_citoplasma: [0.07, 0.10, 0.14],
                umbrales_celula:     [0.07, 0.10, 0.14],
                membrana: false, calibrado: false,
                calibrar_con_control: true],
]

// --- Membrana: valores POR DEFECTO, solo si el preset no trae memb_umbral / memb_cobertura / memb_banda ---
double BANDA_MEMB_PX = 2.0      // grosor del anillo de membrana (px)
double DAB_MEMB_THR  = 0.10     // DAB minimo de un pixel de membrana "tenido"
double COBERTURA_POS = 0.30     // membrana+ si >= 30% del anillo esta tenido
boolean DIBUJAR_MEMBRANA = false // anillos negros en membrana+ (crea muchas anotaciones)

// --- TODOS LOS MOLECULARES (calibrar_con_control: true): fondo propio + calibracion automatica ---
boolean FONDO_POR_IMAGEN     = true    // fondo (blanco) medido en el vidrio de CADA imagen (vectores: los del preset)
double  FRACCION_VIDRIO      = 0.94    // pixel = vidrio si R, G y B >= 94 % de su percentil 99
double  MIN_FRAC_VIDRIO      = 0.01    // con < 1 % de vidrio se usa el fondo que dejo el 00
boolean CALIBRAR_CON_CONTROL = true    // false = usa los umbrales escritos en el preset (sin calibrar)
boolean CALIBRAR_AUTOMATICO  = true    // mide todo el proyecto y calibra cuando falta o cambio la calibracion
boolean RECALIBRAR_AHORA     = false   // true = fuerza a medir todo y recalibrar en esta corrida (luego regresalo a false)
def PATRON_CONTROL = ~/(?i)(control[_\- ]?n(eg(ativo)?)?|negativo|ctrl[_\- ]?neg)(?![a-z])/   // CONTROL NEGATIVO: nombre con "control_N" o "Negativo" (p. ej. NA4_MICA_Negativo_BC271_10X_4.jpg)
// --- v5.2: ROI "Negativo" dentro de una imagen cualquiera ---
String  USAR_ROI_NEGATIVO        = 'si_no_hay_imagen'   // 'si_no_hay_imagen' | 'siempre' (imagen control + ROI) | 'nunca'
def     PATRON_ROI_NEGATIVO      = PATRON_CONTROL       // NOMBRE o CLASE de la anotacion: "Negativo", "Control_N", "Ctrl neg"
boolean EXCLUIR_ROI_DE_RESULTADOS = true                // celulas del ROI = control: no cuentan en los % de su imagen
// --- INMUNES: positividad con el umbral calibrado por el 04m (umbral_inmune_<MARCADOR>_calibrado.txt) ---
boolean USAR_UMBRAL_INMUNE_CALIBRADO = true             // false = siempre el 'umbral' del preset
// --- Calibracion (lo que antes hacia el 06b) ---
def CAL_CFG = [
    PERCENTIL_NEGATIVO   : 95d,           // 1+ = percentil del control negativo (99 = mas estricto)
    METODO_ESCALA        : 'poblaciones', // 'poblaciones' (por defecto) | 'rangos' | 'porcentajes'
    PERCENTIL_TOPE       : 99d,           // 'rangos': tope = p99 de las tumorales de cada lote -> mediana entre lotes
    MIN_LOTES_TOPE       : 3,
    PERCENTIL_2MAS       : 50d,           // 'porcentajes': 2+ entre las tumorales positivas
    PERCENTIL_3MAS       : 85d,           // 'porcentajes': 3+
    UMBRAL_1MAS_POR_CLASE: true,          // 1+ propio de Tumor, Estroma e Infiltrante
    MIN_CEL_CONTROL_CLASE: 150,
    CLASES_ESCALA        : ['Tumor'],     // celulas que definen 2+ y 3+
    MAX_CEL_POR_PACIENTE : 1500,          // mismo peso por paciente
    CORREGIR_FONDO_POR_LOTE: true,
    CUANTIL_FONDO        : 5d,            // percentil del estroma = piso del lote
    MIN_CEL_ESTROMA_LOTE : 500,
    PATRON_LOTE          : '^([A-Za-z]+[0-9]+)[_ -]',   // lote = inicio del nombre (NA4_, NA12_); sin lote reconocible -> no se corrige
    PATRON_PACIENTE      : ~/(?i)(BC\d{3,})/,           // el mismo del 07
    MIN_TUMOR_IMAGEN     : 200,
    DISCREPANCIA_OD      : 0.03d,
    DISCREPANCIA_PCT     : 30d,
    MIN_CEL_CONTROL      : 200,
]

// --- Infiltrantes: evaluables solo en imagenes de nidos cohesivos ---
double INDICE_ANIDAMIENTO_MIN = 0.55   // igual que INFILTRANTE_INDICE_MIN de ts_common
// MV12: si 05 guardo 'infiltrantes_evaluable_img' (decidido por el PERFIL de la imagen),
// manda eso; el indice de anidamiento solo se usa con predicciones anteriores a MV12.

// --- Visual ---
boolean COLOREAR = true
// Paletas por clase: [Negativa, 1+, 2+, 3+] (inmune: Negativa = [0], Positiva = [3])
// INFILTRANTES: positiva o negativa con el umbral BAJO (1+) del compartimento principal (en inmunes, su umbral)
def COLOR_INFILTRANTE_NEG = [215, 195, 240]    // morado claro
def COLOR_INFILTRANTE_POS = [170, 0, 255]      // morado intenso y brillante
def PALETAS = [
    'Tumor'      : [[120, 120, 210], [250, 220, 70], [240, 150, 40], [214, 64, 48]],
    'Estroma'    : [[185, 225, 215], [110, 200, 175], [0, 168, 138], [0, 105, 85]],      // MV13_5P: verde azulado
    'Infiltrante': [[215, 195, 240], [175, 130, 230], [123, 0, 212], [75, 0, 135]],     // MV13_5P: violeta
    'Incierto'   : [[190, 190, 190], [170, 170, 150], [150, 150, 130], [120, 120, 110]],
]
// -----------------------------------------------------------------------------

// MV13_5P: proyecto de CD16 de EVALUACION (carpeta Output_CD16EVAL / Output_CD16_Evaluación) -> marcador CD16EVAL.
// El preset 'CD16' es el del ENTRENAMIENTO y no se usa para la evaluacion.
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
if (ES_CD16EVAL && MARCADOR != 'CD16EVAL') {
    print "AVISO: este proyecto es de CD16 de EVALUACION (carpeta Output_CD16EVAL / Output_CD16_Evaluacion): " +
          "se usa MARCADOR = CD16EVAL en lugar de ${MARCADOR} (el preset CD16 es el del entrenamiento)."
    MARCADOR = 'CD16EVAL'
}
def P = PRESETS[MARCADOR]
if (P == null) { print "ERROR: marcador '${MARCADOR}' no esta en PRESETS: ${PRESETS.keySet()}"; return }
boolean INMUNE = (P.tipo == 'inmune')
// ---- umbrales por compartimento (moleculares) y membrana del preset ----
def U = [:]
if (!INMUNE) {
    for (k in ['nucleo', 'citoplasma', 'celula']) {
        U[k] = P["umbrales_" + k] ?: P.umbrales
        if (U[k] == null || U[k].size() != 3) {
            print "ERROR: el preset '${MARCADOR}' necesita umbrales_${k}: [1+, 2+, 3+]"; return
        }
    }
    U['membrana'] = P.umbrales_membrana ?: U['celula']
}
def U_PRINC = INMUNE ? null : (U[P.comp] ?: U['celula'])
if (P.containsKey('memb_umbral')) DAB_MEMB_THR = P.memb_umbral as double
if (P.containsKey('memb_cobertura')) COBERTURA_POS = P.memb_cobertura as double
if (P.containsKey('memb_banda')) BANDA_MEMB_PX = P.memb_banda as double

// ---- imagen actual ----
def dirPosBase = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "positividad"); mkdirs(dirPosBase)
def fCal = new File(dirPosBase, "umbrales_${MARCADOR}_calibrados.txt")
boolean CALIB_MARCADOR = !INMUNE && P.calibrar_con_control != false     // todos los moleculares (salvo false explicito)
boolean USA_CAL = CALIB_MARCADOR && CALIBRAR_CON_CONTROL
String umbralesFuente = 'preset'
// ---- umbral de positividad inmune calibrado por el 04m con el control negativo (solo positividad) ----
def umbralFijoPreset = P.umbral
if (INMUNE && USAR_UMBRAL_INMUNE_CALIBRADO) {
    def fU = new File(buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "umbral_inmune_${MARCADOR}_calibrado.txt"))
    if (fU.exists()) {
        def kvU = [:]
        fU.readLines("UTF-8").each { l -> if (!l.startsWith('#') && l.contains('=')) { int k = l.indexOf('='); kvU[l.substring(0, k).trim()] = l.substring(k + 1).trim() } }
        try {
            double uC = kvU.umbral as double
            if (uC > 0) {
                P = new LinkedHashMap(P); P.umbral = uC
                umbralesFuente = "calibrado 04m (p${kvU.percentil} del control negativo: ${kvU.fuente}; fijo ${umbralFijoPreset})".toString()
                if (kvU.compartimento && kvU.compartimento != P.comp)
                    print "AVISO: el umbral calibrado se calculo en '${kvU.compartimento}' y este preset cuenta en '${P.comp}': pon el mismo compartimento (COMPARTIMENTO_INMUNE de ts_common)."
            }
        } catch (Throwable e) { print "AVISO: no pude leer ${fU.getName()}: ${e.getMessage()} (queda el umbral del preset)" }
    }
}
def CAL = null                     // calibracion completa (1+ por clase, fondo por lote, medianas del control)

def imageData = getCurrentImageData()
if (imageData == null) { print "Sin imagen activa."; return }
def entry = getProjectEntry()
def nombreImg = limpiarNombre(entry != null ? entry.getImageName() : GeneralTools.stripExtension(imageData.getServer().getMetadata().getName()))
if (getCellObjects().isEmpty()) { print "[${nombreImg}] sin celulas: corre 00 y el modelo (01-05) primero."; return }
boolean ES_CONTROL = (nombreImg =~ PATRON_CONTROL).find()

def OPC = [calib: CALIB_MARCADOR, fondoPorImagen: FONDO_POR_IMAGEN, fraccionVidrio: FRACCION_VIDRIO, minFracVidrio: MIN_FRAC_VIDRIO,
           bandaMemb: BANDA_MEMB_PX, qMemb: 1.0d - COBERTURA_POS,
           patronRoi: (USAR_ROI_NEGATIVO == 'nunca' ? null : PATRON_ROI_NEGATIVO)]
long t0 = System.currentTimeMillis()
def med = medirImagen(imageData, nombreImg, P, MARCADOR, OPC)       // fija los vectores + fondo y mide DAB por celula

// ---- calibracion automatica (moleculares) ----
if (USA_CAL) {
    def dirCal = new File(dirPosBase, "calibracion"); dirCal.mkdirs()
    def fDump = new File(dirCal, "${nombreImg}__dab_${MARCADOR}.csv")
    String firmaAct = firmaCelulas(med.celulas) + firmaRoi(med)
    if (!fDump.exists() || leerFirma(fDump) != firmaAct || !mismosVectores(fDump, P) || RECALIBRAR_AHORA)
        escribirDump(fDump, nombreImg, MARCADOR, ES_CONTROL, med, P, firmaAct)
    def proyecto = getProject()
    def entradas = proyecto == null ? [] : proyecto.getImageList()
    def nombres = entradas.collect { limpiarNombre(it.getImageName()) }
    if (!nombres.contains(nombreImg)) nombres << nombreImg
    boolean vectoresCambiaron = fCal.exists() && !mismosVectores(fCal, P)
    if (vectoresCambiaron)
        print "[${MARCADOR}] Los vectores del preset CAMBIARON respecto a la calibracion anterior: se vuelve a medir todo el proyecto y a calibrar con los vectores nuevos."
    boolean vigente = !RECALIBRAR_AHORA && !vectoresCambiaron && calibracionVigente(fCal, dirCal, MARCADOR, nombres, P)
    if (!vigente && CALIBRAR_AUTOMATICO) {
        def faltan = entradas.findAll { e -> String nm = limpiarNombre(e.getImageName())
            def fd = new File(dirCal, "${nm}__dab_${MARCADOR}.csv")
            nm != nombreImg && (RECALIBRAR_AHORA || !fd.exists() || leerFirma(fd) == null || !mismosVectores(fd, P)) }     // sin firma = version anterior; otros vectores = medir de nuevo
        // v5.2: sin imagen control completa (o modo 'siempre') -> buscar anotaciones "Negativo" en las demas imagenes
        boolean hayImagenControl = nombres.any { (it =~ PATRON_CONTROL).find() }
        if (OPC.patronRoi != null && (USAR_ROI_NEGATIVO == 'siempre' || !hayImagenControl)) {
            def otras = entradas.findAll { e -> !(e in faltan) && limpiarNombre(e.getImageName()) != nombreImg }
            if (otras) print "  Buscando ROI 'Negativo' en ${otras.size()} imagen(es) ya medidas" + (hayImagenControl ? '' : ' (no hay imagen completa de control negativo)') + "..."
            int nConRoi = med.roiSig != '0' ? 1 : 0
            for (e in otras) {
                String nm = limpiarNombre(e.getImageName())
                try {
                    def hier = e.readHierarchy()
                    String sig = firmaRoiAnot(hier.getAnnotationObjects().findAll { a -> esRoiNegativo(a, OPC.patronRoi) })
                    def fd = new File(dirCal, "${nm}__dab_${MARCADOR}.csv")
                    if (sig != '0') nConRoi++
                    if (sig != (leerClave(fd, 'roi_sig') ?: '0')) { faltan << e; print "    ${nm}: ROI 'Negativo' nuevo o cambiado -> se vuelve a medir" }
                } catch (Throwable ex) { print "    ${nm}: no pude leer sus anotaciones (${ex.getMessage()})" }
            }
            if (otras) print "  Imagenes con ROI 'Negativo' (de las ya medidas + esta): ${nConRoi}"
        }
        print "================ ${MARCADOR}: CALIBRACION AUTOMATICA del proyecto ================"
        if (faltan) print "  Midiendo ${faltan.size()} imagen(es) del proyecto que aun no tienen medicion (solo una vez; puede tardar)..."
        int iF = 0
        for (e in faltan) {
            iF++
            String nm = limpiarNombre(e.getImageName())
            try {
                def d = e.readImageData()
                def cs = d.getHierarchy().getCellObjects()
                if (cs.isEmpty()) {
                    print "  (${iF}/${faltan.size()}) ${nm}: sin celulas (corre el modelo en ella); se omite"
                    escribirDump(new File(dirCal, "${nm}__dab_${MARCADOR}.csv"), nm, MARCADOR, (nm =~ PATRON_CONTROL).find(), null, P, "n=0")
                } else {
                    def m = medirImagen(d, nm, P, MARCADOR, OPC)
                    escribirDump(new File(dirCal, "${nm}__dab_${MARCADOR}.csv"), nm, MARCADOR, (nm =~ PATRON_CONTROL).find(), m, P, firmaCelulas(m.celulas) + firmaRoi(m))
                    print "  (${iF}/${faltan.size()}) ${nm}: ${m.celulas.size()} celulas"
                }
                try { d.getServer().close() } catch (Throwable ignore) {}
            } catch (Throwable ex) { print "  (${iF}/${faltan.size()}) ${nm}: ERROR al medir (${ex.getMessage()}); se omite" }
        }
        def cfg = new LinkedHashMap(CAL_CFG); cfg.PATRON_CONTROL = PATRON_CONTROL; cfg.USAR_ROI_NEGATIVO = USAR_ROI_NEGATIVO
        if (!calibrarProyecto(MARCADOR, cfg, nombres as Set, new File(dirPosBase))) {
            print "[${nombreImg}] NO se clasifica: la calibracion no se pudo hacer (revisa el mensaje de arriba)."
            return
        }
        // imagenes que ya tenian resultados con una calibracion ANTERIOR
        String idNuevo = fCal.lastModified().toString()
        def viejas = (new File(dirPosBase).listFiles() ?: []).findAll { it.getName().endsWith("__config.txt") }.findAll { f ->
            def l = f.readLines("UTF-8"); l.contains("marcador=${MARCADOR}".toString()) && !l.contains("calibracion_id=${idNuevo}".toString()) &&
            f.getName().replace("__config.txt", '') != nombreImg }.collect { it.getName().replace("__config.txt", '') }
        if (viejas) print "  AVISO: ${viejas.size()} imagen(es) tienen resultados de una calibracion anterior (p. ej. ${viejas.take(3).join(', ')}). " +
                "Las que faltan en esta corrida se actualizan solas; si alguna ya se proceso ANTES en esta misma corrida, vuelve a correr 'Run for project' al terminar."
    } else if (!vigente && !fCal.exists()) {
        print "[${nombreImg}] NO se clasifica: no hay ${fCal.getName()} y CALIBRAR_AUTOMATICO = false."
        return
    }
}

// ---- umbrales calibrados ----
if (USA_CAL && fCal.exists()) {
    try {
        // archivo de texto clave=valor (QuPath no trae groovy.json); listas separadas por ';'
        def cal = [:]
        fCal.readLines("UTF-8").each { l ->
            if (l.startsWith("#")) return
            int k = l.indexOf('='); if (k <= 0) return
            String clave = l.substring(0, k).trim(), val = l.substring(k + 1).trim()
            cal[clave] = val.contains(';') ? val.split(';').collect { it.trim() }.findAll { it } : val
        }
        ['h', 'd', 'umbrales_nucleo', 'umbrales_citoplasma', 'umbrales_celula'].each { kk ->
            if (cal[kk] instanceof String) cal[kk] = [cal[kk]]
            cal[kk] = cal[kk]?.collect { it as double }
        }
        if (cal.memb_umbral instanceof String && cal.memb_umbral) cal.memb_umbral = cal.memb_umbral as double
        else cal.memb_umbral = null
        if (cal.controles instanceof String) cal.controles = [cal.controles]
        def igual = { List a, List b -> a != null && b != null && a.size() == 3 && b.size() == 3 &&
                                        (0..2).every { Math.abs((a[it] as double) - (b[it] as double)) < 1e-6 } }
        if (!igual(P.h, cal.h) || !igual(P.d, cal.d)) {
            print "AVISO: ${fCal.getName()} se calculo con OTROS vectores que el preset: no se usa. Pon RECALIBRAR_AHORA = true y corre otra vez."
        } else {
            for (k in ['nucleo', 'citoplasma', 'celula']) U[k] = cal["umbrales_" + k].collect { it as double }
            U['membrana'] = U['celula']
            U_PRINC = U[P.comp] ?: U['celula']
            if (P.membrana && cal.memb_umbral != null) DAB_MEMB_THR = cal.memb_umbral as double
            umbralesFuente = "calibrado (control negativo: ${cal.controles?.join(', ')})".toString()
            CAL = cal
        }
    } catch (Throwable e) { print "AVISO: no pude leer ${fCal.getName()}: ${e.getMessage()}" }
}

// ---------------- 1+ por clase, fondo del lote y medianas del control (de la calibracion) ----------------
def COMPS3 = ['nucleo', 'citoplasma', 'celula']
def U1C = [:]; COMPS3.each { U1C[it] = [:] }          // comp -> clase -> 1+
def CTRL_MED = [:]; COMPS3.each { CTRL_MED[it] = [:] }
def OFF = ['nucleo': 0d, 'citoplasma': 0d, 'celula': 0d, 'membrana': 0d]
String loteImg = '', fondoLoteFuente = 'sin correccion'
def numCal = { v -> try { v == null || v.toString().trim().isEmpty() ? Double.NaN : Double.parseDouble(v.toString().trim()) } catch (Throwable e) { Double.NaN } }
if (CAL != null) {
    COMPS3.each { k -> ['Tumor', 'Estroma', 'Infiltrante'].each { c ->
        double u1 = numCal(CAL["u1_${k}_${c}".toString()]); if (!Double.isNaN(u1)) U1C[k][c] = u1
        double md = numCal(CAL["ctrl_mediana_${k}_${c}".toString()]); if (!Double.isNaN(md)) CTRL_MED[k][c] = md
    } }
    if (CAL.fondo_por_lote == 'true' && CAL.patron_lote) {
        def mL = java.util.regex.Pattern.compile(CAL.patron_lote.toString()).matcher(nombreImg)
        loteImg = mL.find() ? mL.group(1).toUpperCase() : 'SIN_LOTE'                 // misma regla que la calibracion
        if (loteImg != 'SIN_LOTE' && ((CAL.patron_paciente && loteImg ==~ java.util.regex.Pattern.compile(CAL.patron_paciente.toString()))
                || loteImg.equalsIgnoreCase(MARCADOR))) loteImg = 'SIN_LOTE'

        def fl = CAL["fondo_lote_${loteImg}".toString()]
        if (ES_CONTROL) fondoLoteFuente = 'control negativo (referencia, 0)'
        else if (fl instanceof List && fl.size() >= 4) {
            def v = fl.collect { numCal(it) }
            ['nucleo', 'citoplasma', 'celula', 'membrana'].eachWithIndex { k, i -> OFF[k] = Double.isNaN(v[i]) ? 0d : v[i] }
            fondoLoteFuente = "lote ${loteImg}".toString()
        } else {
            fondoLoteFuente = "lote ${loteImg} SIN fondo calibrado (0)".toString()
            print "AVISO: el lote '${loteImg}' no esta en ${fCal.getName()}: no se resta fondo. Pon RECALIBRAR_AHORA = true y corre otra vez."
        }
    }
}
if (P.membrana && OFF.membrana > 0) DAB_MEMB_THR = DAB_MEMB_THR + OFF.membrana     // mismo fondo restado al pixel de membrana
def corr = { double v, String k -> Double.isNaN(v) ? v : v - (OFF[k] ?: 0d) }

// ---------------- datos de la medicion ----------------
def server = imageData.getServer()
def bgUsado = med.bgUsado; String bgFuente = med.bgFuente; double fracVidrio = med.fracVidrio; double dabVidrio = med.dabVidrio
def json = med.json
def celulas = med.celulas
def membRes = med.membRes
def leer = { c, List nombres ->
    for (nm in nombres) { def v = c.getMeasurementList().get(nm); if (v != null && !Double.isNaN(v)) return (double) v }
    return Double.NaN
}
def N_NUC  = ['Nucleus: DAB: Mean', 'Nucleus: DAB OD mean']
def N_CITO = ['Cytoplasm: DAB: Mean', 'Cytoplasm: DAB OD mean']
def N_CEL  = ['Cell: DAB: Mean', 'Cell: DAB OD mean']
def N_MEM  = ['Membrane: DAB: Mean']
// ---------------- niveles ----------------
// -1 = sin medicion (NaN): no cuenta ni como positiva ni como negativa
def nivel = { double v, List u = null, String comp = null, String clase = null ->
    if (Double.isNaN(v)) return -1
    if (INMUNE) return v >= P.umbral ? 1 : 0
    def t = u ?: U_PRINC
    double t1 = (comp != null && clase != null && U1C[comp]?.get(clase) != null) ? (double) U1C[comp][clase] : (double) t[0]
    return v >= t[2] ? 3 : v >= t[1] ? 2 : v >= t1 ? 1 : 0
}
def COMP_P = P.comp in COMPS3 ? P.comp : 'celula'      // membrana como principal: fondo y 1+ de celula completa
def valorPrincipal = { c ->
    switch (P.comp) {
        case 'nucleo': return leer(c, N_NUC)
        case 'citoplasma': return leer(c, N_CITO)
        case 'membrana': return leer(c, N_MEM)
        default: return leer(c, N_CEL)
    }
}

// limpia anillos de corridas previas
def C_MEMB = PathClass.fromString("Membrana+ (negro)", ColorTools.packRGB(0, 0, 0))
def viejos = getAnnotationObjects().findAll { it.getPathClass() == C_MEMB || it.getPathClass()?.toString() == "MembranaPos_borde" }
if (!viejos.isEmpty()) removeObjects(viejos, false)

def ESTRATOS = ['Todas', 'Tumor', 'Estroma', 'Infiltrante', 'Incierto']
def cuentas = [:]; ESTRATOS.each { cuentas[it] = new int[4] }
def cuentasComp = [:]; ['nucleo', 'citoplasma', 'celula'].each { k -> cuentasComp[k] = [:]; ESTRATOS.each { cuentasComp[k][it] = new int[4] } }
def memC = [:]; ESTRATOS.each { memC[it] = new int[2] }      // [membrana+, evaluadas]
def anillos = []
def valoresPrincipal = []
def indices = []
def evalPerfil = []; def codPerfil = []
int nMemPos = 0, nSinMedir = 0
def netos = [:]; ['Todas', 'Tumor', 'Estroma', 'Infiltrante'].each { e -> netos[e] = [:]; COMPS3.each { k -> netos[e][k] = [] } }
// v5.2: celulas dentro de ROI 'Negativo'
def C_ROI_NEG = [110, 110, 110]
int nRoi = med.enRoi?.size() ?: 0, nRoiExcl = 0
def roiCrudo = [:]; ['Tumor', 'Estroma', 'Infiltrante', 'Incierto', 'Otros'].each { roiCrudo[it] = [] }   // valor principal SIN fondo de lote
for (c in celulas) {
    def est = claseDe(c)
    def ml = c.getMeasurementList()
    double vN = corr(leer(c, N_NUC), 'nucleo'), vC = corr(leer(c, N_CITO), 'citoplasma'), vT = corr(leer(c, N_CEL), 'celula')
    double vP = corr(valorPrincipal(c), COMP_P)
    boolean enRoiNeg = nRoi > 0 && med.enRoi.contains(c)
    ml.put('pos_roi_negativo', enRoiNeg ? 1.0d : 0.0d)
    if (enRoiNeg) {
        double crudo = valorPrincipal(c); if (!Double.isNaN(crudo)) (roiCrudo.containsKey(est) ? roiCrudo[est] : roiCrudo['Otros']) << crudo
        if (EXCLUIR_ROI_DE_RESULTADOS) {          // control: sin nivel (NaN) -> no cuenta aqui ni en el 07
            ['pos_nivel', 'pos_positiva', 'pos_nivel_nucleo', 'pos_nivel_citoplasma', 'pos_nivel_celula',
             'pos_membrana_q', 'pos_membrana_positiva'].each { ml.put(it, Double.NaN) }
            ml.put('pos_es_inmune', INMUNE ? 1.0d : 0.0d)
            ml.close()
            c.setName("${est == 'Otros' ? '' : est + ' '}Control negativo (ROI)".toString())
            if (COLOREAR) c.setColor(C_ROI_NEG[0], C_ROI_NEG[1], C_ROI_NEG[2])
            nRoiExcl++
            continue
        }
    }
    if (!Double.isNaN(vP)) valoresPrincipal << vP
    if (!INMUNE && CAL != null) {          // DAB neto = DAB (sin fondo del lote) - mediana del control de la misma clase
        def vals = ['nucleo': vN, 'citoplasma': vC, 'celula': vT]
        COMPS3.each { k -> double md = (CTRL_MED[k][est] ?: CTRL_MED[k]['Tumor'] ?: 0d) as double
            if (!Double.isNaN(vals[k]) && est in netos.keySet()) { netos[est][k] << vals[k] - md; netos['Todas'][k] << vals[k] - md } }
    }
    def ia = ml.get('indice_anidamiento_img'); if (ia != null && !Double.isNaN(ia)) indices << ia
    def ev = ml.get('infiltrantes_evaluable_img'); if (ev != null && !Double.isNaN(ev)) evalPerfil << ev
    def pcod = ml.get('perfil_codigo_img'); if (pcod != null && !Double.isNaN(pcod)) codPerfil << pcod
    int niv = nivel(vP, null, COMP_P, est)
    boolean rescatada = (ml.get('Rescatada DAB') ?: 0.0d) > 0.5
    if (INMUNE && rescatada) niv = 1           // DAB tan intenso que tapo el nucleo
    int memPos = -1
    if (P.membrana) {
        def r = membRes.get(c)
        if (r != null && !Double.isNaN(r[1] as double)) try {
            memPos = (r[1] as double) >= DAB_MEMB_THR ? 1 : 0     // cuantil del anillo >= corte  <=>  cobertura >= COBERTURA_POS
            ml.put('pos_membrana_q', r[1] as double); ml.put('pos_membrana_positiva', (double) memPos)
            if (memPos == 1) {
                nMemPos++
                if (DIBUJAR_MEMBRANA && r[0] != null) {
                    def a = PathObjects.createAnnotationObject(GeometryTools.geometryToROI(r[0], c.getROI().getImagePlane()), C_MEMB)
                    a.setLocked(true); anillos << a
                }
            }
        } catch (Exception e) {}
    }
    def aNum = { int x -> x < 0 ? Double.NaN : (double) x }      // NaN = sin medicion (el 07 la deja fuera)
    def nvs = INMUNE ? [:] : ['nucleo': nivel(vN, U['nucleo'], 'nucleo', est), 'citoplasma': nivel(vC, U['citoplasma'], 'citoplasma', est),
                              'celula': nivel(vT, U['celula'], 'celula', est)]
    ml.put('pos_nivel', aNum(niv))
    ml.put('pos_positiva', niv < 0 ? Double.NaN : (niv >= 1 ? 1.0d : 0.0d))
    if (!INMUNE) nvs.each { k, lv -> ml.put('pos_nivel_' + k, aNum(lv)) }
    ml.put('pos_es_inmune', INMUNE ? 1.0d : 0.0d)
    ml.close()
    if (niv >= 0) {
        cuentas['Todas'][niv]++
        if (est in ESTRATOS) cuentas[est][niv]++
    } else nSinMedir++
    nvs.each { k, lv -> if (lv >= 0) { cuentasComp[k]['Todas'][lv]++; if (est in ESTRATOS) cuentasComp[k][est][lv]++ } }
    if (P.membrana && memPos >= 0) {
        memC['Todas'][0] += memPos; memC['Todas'][1]++
        if (est in ESTRATOS) { memC[est][0] += memPos; memC[est][1]++ }
    }
    // leyenda + color
    String ley = niv < 0 ? "sin medicion" : INMUNE ? (niv >= 1 ? "${MARCADOR}+" : "${MARCADOR}-") :
                 (est == 'Infiltrante' ? (niv >= 1 ? "positiva" : "negativa") : (niv == 0 ? "Negativa" : "${niv}+"))
    c.setName("${est == 'Otros' ? '' : est + ' '}${ley}".toString())
    if (COLOREAR) {
        def pal = PALETAS[est] ?: PALETAS['Incierto']
        def col = (est == 'Infiltrante') ? (niv >= 1 ? COLOR_INFILTRANTE_POS : COLOR_INFILTRANTE_NEG) :
                  (INMUNE ? pal[niv >= 1 ? 3 : 0] : pal[Math.max(0, niv)])
        c.setColor(col[0], col[1], col[2])
    }
}
if (!anillos.isEmpty()) addObjects(anillos)
fireHierarchyUpdate()

// ---------------- infiltrantes evaluables ----------------
double indiceMed = Double.NaN
if (!indices.isEmpty()) { indices.sort(); indiceMed = indices[(int) (indices.size() / 2)] }
int nInf = cuentas['Infiltrante'].sum()
boolean evaluable
if (!evalPerfil.isEmpty())      evaluable = (evalPerfil.sum() / evalPerfil.size()) >= 0.5      // MV12: por perfil
else if (!Double.isNaN(indiceMed)) evaluable = indiceMed >= INDICE_ANIDAMIENTO_MIN           // MV11
else                            evaluable = nInf > 0
def NOMBRES_PERFIL = [0: "sin perfil", 1: "P1_nidos_cohesivos", 2: "P2_nidos_pequenos_cordones",
                      3: "P3_solido_mixto", 4: "P4_celulas_pequenas_dispersas", 5: "P5_celulas_grandes_dispersas"]
String perfilImg = codPerfil.isEmpty() ? "" : (NOMBRES_PERFIL[(int) Math.round(codPerfil.sort()[(int) (codPerfil.size() / 2)])] ?: "")

// ---------------- Otsu (sugerencia de calibracion) ----------------
double otsu = Double.NaN
if (valoresPrincipal.size() > 50) {
    def s = valoresPrincipal.sort(false)
    double lo = s[(int) (0.01 * (s.size() - 1))], hi = s[(int) (0.995 * (s.size() - 1))]
    if (hi > lo) {
        int B = 256; def hist = new double[B]
        s.each { v -> if (v >= lo && v <= hi) hist[(int) Math.min(B - 1, (v - lo) / (hi - lo) * B)]++ }
        double tot = hist.sum(), sumT = 0; for (int k = 0; k < B; k++) sumT += k * hist[k]
        double wB = 0, sumB = 0, best = -1; int kb = 0
        for (int k = 0; k < B; k++) {
            wB += hist[k]; if (wB == 0) continue
            double wF = tot - wB; if (wF == 0) break
            sumB += k * hist[k]
            double mb = sumB / wB, mf = (sumT - sumB) / wF, var = wB * wF * (mb - mf) * (mb - mf)
            if (var > best) { best = var; kb = k }
        }
        otsu = lo + (kb + 0.5) / B * (hi - lo)
    }
}

// ---------------- RESULTADOS EN LA IMAGEN (panel de medidas de la imagen en QuPath) ----------------
// Se ven con la imagen seleccionada (pestana Annotations o Hierarchy > Image, sin ninguna anotacion
// seleccionada). Se llaman "<MARCADOR> <clase>: ..." (p. ej. "MICA Tumor: H-score (citoplasma)") y se
// reemplazan en cada corrida del 06. Incierto: solo N de celulas y % del total.
// Moleculares (Todas, Tumor, Estroma, Infiltrante): N, % positivas / negativas, % 1+ / 2+ / 3+, H-score y Allred del compartimento principal
// + % positivas y H-score de nucleo, citoplasma y celula completa (+ % membrana+ si se mide).
// Inmunes: N, N positivas, % positivas y % negativas.
def metr = { int[] k ->
    int n = k[0] + k[1] + k[2] + k[3]
    if (n == 0) return null
    int npos = k[1] + k[2] + k[3]
    double p = npos / (double) n
    int ps = npos == 0 ? 0 : (p < 0.01 ? 1 : (p < 0.10 ? 2 : (p < 1 / 3d ? 3 : (p < 2 / 3d ? 4 : 5))))
    int is_ = npos == 0 ? 0 : (int) Math.max(1, Math.min(3, Math.round((k[1] + 2 * k[2] + 3 * k[3]) / (double) npos)))
    def r2 = { double x -> Math.round(x * 100) / 100.0d }
    return [n: n, npos: npos, pos: r2(100.0 * p), neg: r2(100.0 * k[0] / n), p1: r2(100.0 * k[1] / n), p2: r2(100.0 * k[2] / n),
            p3: r2(100.0 * k[3] / n), h: r2(100.0 * (k[1] + 2 * k[2] + 3 * k[3]) / n), ps: ps, ints: is_, allred: ps + is_]
}
try {
    def raiz = getCurrentHierarchy().getRootObject()
    def mlR = raiz.getMeasurementList()
    def nombresR = []
    try { nombresR = mlR.getNames() } catch (Throwable e) { try { nombresR = mlR.getMeasurementNames() } catch (Throwable e2) {} }
    def patronR = ~/^(Pos )?\S+ (Todas|Tumor|Estroma|Infiltrante|Incierto): .*/      // las de corridas anteriores del 06
    def viejasR = nombresR.findAll { it ==~ patronR } as String[]
    if (viejasR.length > 0) {
        try { mlR.removeAll(viejasR) } catch (Throwable e) {
            try { viejasR.each { mlR.remove(it) } } catch (Throwable e2) { try { mlR.removeMeasurements(viejasR) } catch (Throwable e3) {} }
        }
    }
    def NOMBRE_CLASE = ['Todas': 'Todas', 'Tumor': 'Tumor', 'Estroma': 'Estroma', 'Infiltrante': 'Infiltrante', 'Incierto': 'Incierto']
    def NOMBRE_COMP = ['nucleo': 'nucleo', 'citoplasma': 'citoplasma', 'celula': 'celula completa', 'membrana': 'membrana']
    ESTRATOS.each { e ->
        String pre = "${MARCADOR} ${NOMBRE_CLASE[e]}: "
        if (e == 'Incierto') {                  // Incierto: solo cuantas y que % del total
            int nI = cuentas['Incierto'].sum(), nTot = cuentas['Todas'].sum()
            mlR.put(pre + "N celulas", (double) nI)
            mlR.put(pre + "% del total de celulas", nTot > 0 ? Math.round(10000.0 * nI / nTot) / 100.0d : 0.0d)
            return
        }
        if (e == 'Infiltrante') mlR.put(pre + "evaluable (1 = si)", evaluable ? 1.0d : 0.0d)
        // infiltrantes: N, positivas y negativas SIEMPRE (aunque la imagen no sea evaluable; ver "evaluable")
        def m = metr(cuentas[e])
        if (m == null) { mlR.put(pre + "N celulas", 0.0d); return }
        mlR.put(pre + "N celulas", (double) m.n)
        mlR.put(pre + "N positivas", (double) m.npos)
        String cp = INMUNE ? "" : " (${NOMBRE_COMP[P.comp]})"
        mlR.put(pre + "% positivas" + cp, m.pos)
        mlR.put(pre + "% negativas" + cp, m.neg)
        if (e == 'Infiltrante' && (!INMUNE || !evaluable)) {     // infiltrantes: solo positiva / negativa (umbral bajo)
            if (P.membrana && memC[e][1] > 0)
                mlR.put(pre + "% membrana+", Math.round(10000.0 * memC[e][0] / (double) memC[e][1]) / 100.0d)
            if (!INMUNE && CAL != null && netos[e] != null) { def l = netos[e][COMP_P]; if (l.size() > 0) { l.sort()
                mlR.put(pre + "DAB neto mediana (${NOMBRE_COMP[COMP_P]})", Math.round(10000.0 * l[(int) (l.size() / 2)]) / 10000.0d) } }
            return
        }
        if (!INMUNE) {
            mlR.put(pre + "% 1+" + cp, m.p1); mlR.put(pre + "% 2+" + cp, m.p2); mlR.put(pre + "% 3+" + cp, m.p3)
            mlR.put(pre + "H-score" + cp, m.h)
            mlR.put(pre + "Allred total" + cp, (double) m.allred)
            mlR.put(pre + "Allred PS (proporcion)" + cp, (double) m.ps)
            mlR.put(pre + "Allred IS (intensidad)" + cp, (double) m.ints)
            ['nucleo', 'citoplasma', 'celula'].each { k ->
                if (k == P.comp) return
                def mk = metr(cuentasComp[k][e])
                if (mk == null) return
                mlR.put(pre + "% positivas (${NOMBRE_COMP[k]})", mk.pos)
                mlR.put(pre + "H-score (${NOMBRE_COMP[k]})", mk.h)
                mlR.put(pre + "Allred total (${NOMBRE_COMP[k]})", (double) mk.allred)
            }
        }
        if (P.membrana && memC[e][1] > 0)
            mlR.put(pre + "% membrana+", Math.round(10000.0 * memC[e][0] / (double) memC[e][1]) / 100.0d)
        if (!INMUNE && CAL != null && netos[e] != null)
            COMPS3.each { k -> def l = netos[e][k]; if (l.size() > 0) { l.sort()
                mlR.put(pre + "DAB neto mediana (${NOMBRE_COMP[k]})", Math.round(10000.0 * l[(int) (l.size() / 2)]) / 10000.0d) } }
    }
    fireHierarchyUpdate()
} catch (Throwable e) {
    print "AVISO: no pude escribir los resultados en la imagen: " + e.getMessage()
}

// ---------------- config por imagen (trazabilidad, lo usa el 07) ----------------
def dirPos = buildFilePath(PROJECT_BASE_DIR ?: System.getProperty("user.home"), "positividad"); mkdirs(dirPos)
new File(buildFilePath(dirPos, nombreImg + "__config.txt")).withWriter("UTF-8") { w ->
    w.writeLine("marcador=${MARCADOR}"); w.writeLine("tipo=${P.tipo}"); w.writeLine("compartimento=${P.comp}")
    w.writeLine("umbrales=${INMUNE ? P.umbral : U_PRINC.join(';')}"); w.writeLine("membrana=${P.membrana}")
    if (!INMUNE) {
        w.writeLine("umbrales_nucleo=${U['nucleo'].join(';')}"); w.writeLine("umbrales_citoplasma=${U['citoplasma'].join(';')}")
        w.writeLine("umbrales_celula=${U['celula'].join(';')}")
    }
    if (P.membrana) { w.writeLine("memb_umbral=${DAB_MEMB_THR}"); w.writeLine("memb_cobertura=${COBERTURA_POS}"); w.writeLine("memb_banda=${BANDA_MEMB_PX}") }
    w.writeLine("vectores=${json}"); w.writeLine("indice_anidamiento=${indiceMed}")
    w.writeLine("infiltrantes_evaluable=${evaluable ? 1 : 0}"); w.writeLine("otsu_sugerido=${otsu}")
    w.writeLine("perfil=${perfilImg}")
    w.writeLine("control_negativo=${ES_CONTROL ? 1 : 0}")
    w.writeLine("roi_negativo_celulas=${nRoi}")
    w.writeLine("roi_negativo_excluidas=${nRoiExcl}")
    w.writeLine("umbrales_fuente=${umbralesFuente}")
    if (INMUNE) w.writeLine("umbral_fijo_preset=${umbralFijoPreset}")
    if (CAL != null) {
        w.writeLine("version_calibracion=${CAL.version ?: '1'}")
        w.writeLine("calibracion_id=${fCal.lastModified()}")
        w.writeLine("umbral_1mas_por_clase=" + COMPS3.collect { k -> "${k}:" + ['Tumor', 'Estroma', 'Infiltrante'].collect { c -> "${c} ${U1C[k][c] ?: '-'}" }.join(' ') }.join(' | '))
        w.writeLine("lote=${loteImg}")
        w.writeLine("fondo_lote_fuente=${fondoLoteFuente}")
        w.writeLine(String.format(Locale.US, "fondo_lote_restado=%.4f %.4f %.4f %.4f", OFF.nucleo, OFF.citoplasma, OFF.celula, OFF.membrana))
    }
    w.writeLine("celulas_sin_medicion=${nSinMedir}")
    if (CALIB_MARCADOR) {
        w.writeLine("fondo=${bgUsado.collect { Math.round(it) }.join(' ')}"); w.writeLine("fondo_fuente=${bgFuente}")
        w.writeLine(String.format(Locale.US, "frac_vidrio=%.4f", Double.isNaN(fracVidrio) ? -1d : fracVidrio))
        w.writeLine("dab_vidrio=${Double.isNaN(dabVidrio) ? '' : String.format(Locale.US, '%.4f', dabVidrio)}")
    }
    w.writeLine("fecha=${new Date()}")
}

// ---------------- resumen en el log ----------------
def pct = { int a, int n -> n > 0 ? String.format(Locale.US, '%.1f', 100.0 * a / n) : '-' }
print "================ ${MARCADOR} (${P.tipo}, ${P.comp}) - ${nombreImg} ================"
ESTRATOS.each { e ->
    def k = cuentas[e]; int n = k.sum()
    if (e == 'Infiltrante' && !evaluable) print "  Infiltrante : NO evaluable (perfil sin nidos definidos${perfilImg ? ': ' + perfilImg : ''}); se muestran solo como referencia"
    if (e == 'Incierto') { print String.format("  %-11s: N=%5d  (%s%% del total)", e, n, pct(n, cuentas['Todas'].sum())); return }
    if (INMUNE) print String.format("  %-11s: N=%5d  Pos %5d (%s%%)  Neg %5d (%s%%)", e, n, k[1], pct(k[1], n), k[0], pct(k[0], n))
    else if (e == 'Infiltrante') {
        int np = k[1] + k[2] + k[3]
        print String.format("  %-11s: N=%5d  Pos %5d (%s%%)  Neg %5d (%s%%)   (umbral bajo %s)", e, n, np, pct(np, n), k[0], pct(k[0], n), U_PRINC[0])
    }
    else {
        double H = n > 0 ? (100.0 * (k[1] + 2 * k[2] + 3 * k[3]) / n) : 0
        print String.format("  %-11s: N=%5d  Neg %s%%  1+ %s%%  2+ %s%%  3+ %s%%  H-score %.1f", e, n,
                pct(k[0], n), pct(k[1], n), pct(k[2], n), pct(k[3], n), H)
    }
}
if (P.membrana) print "  Membrana+  : ${nMemPos} celulas (pixel tenido >= ${DAB_MEMB_THR}, cobertura >= ${COBERTURA_POS}, banda ${BANDA_MEMB_PX} px)"
if (INMUNE) {
    print String.format(Locale.US, "  Umbral actual %s (%s) | Otsu sugerido en esta imagen: %.3f", P.umbral, umbralesFuente, otsu)
    int nT_ = cuentas['Tumor'].sum()
    if (nT_ > 0) print String.format(Locale.US, "  Tumor positivas (control de coherencia; en un inmune debe ser ~0): %d de %d (%.1f %%)",
            cuentas['Tumor'][1], nT_, 100.0 * cuentas['Tumor'][1] / nT_)
}
else {
    print "  Umbrales [1+, 2+, 3+]  nucleo ${U['nucleo']} | citoplasma ${U['citoplasma']} | celula ${U['celula']}  (principal: ${P.comp})"
    print "  Umbrales: ${umbralesFuente}" + (ES_CONTROL ? "   <- ESTA IMAGEN ES EL CONTROL NEGATIVO (se excluye del promedio por paciente)" : "")
    if (CAL != null) {
        print "  1+ por clase (${P.comp}): " + ['Tumor', 'Estroma', 'Infiltrante'].collect { c -> "${c} ${U1C[COMP_P]?.get(c) ?: U_PRINC[0]}" }.join(' | ')
        print String.format(Locale.US, "  Fondo del lote restado (%s): nucleo %.4f | citoplasma %.4f | celula %.4f | membrana %.4f",
                fondoLoteFuente, OFF.nucleo, OFF.citoplasma, OFF.celula, OFF.membrana)
    }
    if (nSinMedir > 0) print "  ${nSinMedir} celula(s) sin medicion DAB: excluidas de los porcentajes"
    print String.format(Locale.US, "  Fondo %s (%s) | vidrio %.1f %% | DAB del vidrio %s", bgUsado.collect { Math.round(it) }, bgFuente,
            100 * (Double.isNaN(fracVidrio) ? 0 : fracVidrio), Double.isNaN(dabVidrio) ? '-' : String.format(Locale.US, '%.4f', dabVidrio))
    print String.format(Locale.US, "  Otsu sugerido en esta imagen (%s): %.3f%s", P.comp, otsu,
            P.calibrado ? "" : "   <- PRESET SIN CALIBRAR: revisa umbrales/vectores")
}
print "  (Otsu solo es fiable en imagenes con tincion real; en imagenes negativas cae al ruido.)"
if (nRoi > 0) {
    def todasRoi = roiCrudo.values().flatten().findAll { it != null }
    print "  ROI 'Negativo': ${nRoi} celulas en ${med.nRoiAnot} anotacion(es)" +
          (nRoiExcl > 0 ? " -> EXCLUIDAS de los % de esta imagen (gris, 'Control negativo (ROI)')" : " (EXCLUIR_ROI_DE_RESULTADOS = false: si cuentan)")
    if (INMUNE && todasRoi) {
        def sR = todasRoi.sort(false)
        double p95 = sR[(int) Math.floor(0.95d * (sR.size() - 1))]
        int sobre = sR.count { it >= (P.umbral as double) }
        print String.format(Locale.US, "    con el umbral actual %.3f salen positivas %d de %d (%.1f %%) | p99 del ROI = %.3f",
                P.umbral as double, sobre, sR.size(), 100.0 * sobre / sR.size(), sR[(int) Math.floor(0.99d * (sR.size() - 1))])
        print (umbralesFuente.startsWith('calibrado') ? "    (el umbral ya viene calibrado por el 04m con el control negativo)" :
               "    (sin umbral calibrado: corre el 04m con este ROI / imagen 'Negativo' y se calibra solo para el modelo y el 06)")
    } else if (!INMUNE && CAL != null) {
        def fp = ['Tumor', 'Estroma', 'Infiltrante'].collect { cl -> def v = roiCrudo[cl]; if (!v) return null
            double t1 = (U1C[COMP_P]?.get(cl) ?: U_PRINC[0]) as double
            String.format(Locale.US, "%s %d/%d (%.1f %%)", cl, v.count { it >= t1 }, v.size(), 100.0 * v.count { it >= t1 } / v.size()) }.findAll { it }
        if (fp) print "    sobre su 1+ (falsos +, sin restar fondo; ~5 % esperado si el ROI calibro): " + fp.join(' | ')
    }
}
print String.format("  Listo en %.1f s", (System.currentTimeMillis() - t0) / 1000.0)


// =============================================================================
//  FUNCIONES (medicion por imagen y calibracion del proyecto)
// =============================================================================
String limpiarNombre(String s) { s == null ? '' : s.replaceAll("[\\\\/:*?\"<>|]", "_") }

String claseDe(c) {
    def pc = c.getPathClass()
    def n = pc == null ? null : pc.getBaseClass().getName()?.toLowerCase()
    if (n == null) return 'Otros'
    if (n.startsWith('descartada')) return null
    if (n in ['tumor', 'tumour']) return 'Tumor'
    if (n in ['stroma', 'estroma']) return 'Estroma'
    if (n in ['infiltrante', 'til']) return 'Infiltrante'
    if (n == 'incierto') return 'Incierto'
    return 'Otros'
}

// firma de las celulas de una imagen: si cambia (modelo re-aplicado), se vuelve a medir y a calibrar
String firmaCelulas(List celulas) {
    def k = ['Tumor': 0, 'Estroma': 0, 'Infiltrante': 0, 'Incierto': 0, 'Otros': 0]
    celulas.each { c -> def e = claseDe(c); if (e != null) k[e] = k[e] + 1 }
    "n${celulas.size()}|T${k.Tumor}|E${k.Estroma}|I${k.Infiltrante}|U${k.Incierto}|O${k.Otros}".toString()
}

// vectores (h, d) con que se midio una imagen (encabezado del __dab_*.csv: "h=a b c;d=a b c") o con que se hizo
// la calibracion (umbrales_*_calibrados.txt: lineas "h=a;b;c" y "d=a;b;c"). null si no se pueden leer.
List leerVectores(File f) {
    try {
        String h = null, d = null
        if (f.getName().endsWith(".csv")) {
            String cab = f.withReader("UTF-8") { it.readLine() } ?: ''
            cab.replaceFirst('^#', '').split(';').each { kv ->
                if (kv.startsWith('h=')) h = kv.substring(2); if (kv.startsWith('d=')) d = kv.substring(2) }
        } else {
            f.readLines("UTF-8").each { l -> if (l.startsWith('h=')) h = l.substring(2); if (l.startsWith('d=')) d = l.substring(2) }
        }
        def num = { String x -> x == null ? null : x.split(/[;\s]+/).findAll { it }.collect { it as double } }
        def vh = num(h), vd = num(d)
        return (vh?.size() == 3 && vd?.size() == 3) ? [vh, vd] : null
    } catch (Throwable e) { return null }
}

// true si el archivo se hizo con los MISMOS vectores h y d del preset (tolerancia 1e-6)
boolean mismosVectores(File f, Map P) {
    def v = leerVectores(f)
    if (v == null) return false
    def igual = { List a, List b -> (0..2).every { Math.abs((a[it] as double) - (b[it] as double)) < 1e-6 } }
    return igual(v[0], P.h) && igual(v[1], P.d)
}

String leerFirma(File f) {
    try {
        String h = f.withReader("UTF-8") { it.readLine() } ?: ''
        def kv = h.replaceFirst('^#', '').split(';').find { it.startsWith('firma=') }
        return kv == null ? null : kv.substring(6)
    } catch (Throwable e) { return null }
}

// fondo propio (vidrio) + vectores del preset + DAB por celula (y cuantil del anillo de membrana)
Map medirImagen(ImageData imageData, String nombreImg, Map P, String MARCADOR, Map opc) {
    def server = imageData.getServer()
    def bgUsado = P.bg.collect { it as double }
    String bgFuente = 'preset'
    double fracVidrio = Double.NaN
    def vidrioMed = null
    if (opc.calib && opc.fondoPorImagen) {
        def st00 = imageData.getColorDeconvolutionStains()
        def bg00 = st00 == null ? null : [st00.getMaxRed(), st00.getMaxGreen(), st00.getMaxBlue()]
        double dsF = Math.max(1.0d, Math.max(server.getWidth(), server.getHeight()) / 2000.0d)
        def imgF = server.readRegion(RegionRequest.createInstance(server.getPath(), dsF, 0, 0, server.getWidth(), server.getHeight()))
        int wF = imgF.getWidth(), hF = imgF.getHeight(); long nF = (long) wF * hF
        int[] pxF = imgF.getRGB(0, 0, wF, hF, null, 0, wF)
        def percHist = { int[] hh, long tot, double q ->
            long acc = 0, lim = Math.max(1L, (long) Math.ceil(q * tot))
            for (int v = 0; v < 256; v++) { acc += hh[v]; if (acc >= lim) return v }
            return 255
        }
        def hT = [new int[256], new int[256], new int[256]]
        for (int p : pxF) { hT[0][(p >> 16) & 255]++; hT[1][(p >> 8) & 255]++; hT[2][p & 255]++ }
        def limV = (0..2).collect { (double) opc.fraccionVidrio * percHist(hT[it], nF, 0.99d) }
        def hV = [new int[256], new int[256], new int[256]]; long nV = 0
        for (int p : pxF) {
            int r = (p >> 16) & 255, g = (p >> 8) & 255, b = p & 255
            if (r >= limV[0] && g >= limV[1] && b >= limV[2]) { hV[0][r]++; hV[1][g]++; hV[2][b]++; nV++ }
        }
        fracVidrio = nV / (double) nF
        if (nV > 0) vidrioMed = (0..2).collect { (double) percHist(hV[it], nV, 0.5d) }
        if (nV >= (double) opc.minFracVidrio * nF) { bgUsado = vidrioMed; bgFuente = 'vidrio' }
        else if (bg00 != null && bg00.every { it > 0 }) { bgUsado = bg00.collect { it as double }; bgFuente = '00 (sin vidrio suficiente)' }
        else bgFuente = 'preset (sin vidrio suficiente)'
    }
    String json = String.format(Locale.US,
        '{"Name" : "H-DAB %s", "Stain 1" : "Hematoxylin", "Values 1" : "%.10f %.10f %.10f", ' +
        '"Stain 2" : "DAB", "Values 2" : "%.10f %.10f %.10f", "Background" : " %d %d %d"}',
        MARCADOR, P.h[0], P.h[1], P.h[2], P.d[0], P.d[1], P.d[2],
        (int) Math.round(bgUsado[0]), (int) Math.round(bgUsado[1]), (int) Math.round(bgUsado[2]))
    imageData.setImageType(ImageData.ImageType.BRIGHTFIELD_H_DAB)
    imageData.setColorDeconvolutionStains(ColorDeconvolutionStains.parseColorDeconvolutionStainsArg(json))
    server = imageData.getServer()
    def stains = imageData.getColorDeconvolutionStains()
    def celulas = imageData.getHierarchy().getCellObjects().findAll { claseDe(it) != null }
    // v5.2: celulas cuyo centro cae dentro de una anotacion "Negativo"
    def enRoi = Collections.newSetFromMap(new IdentityHashMap())
    def roisNeg = opc.patronRoi == null ? [] : imageData.getHierarchy().getAnnotationObjects().findAll { a -> esRoiNegativo(a, opc.patronRoi) }
    if (roisNeg) for (c in celulas) {
        double cx = c.getROI().getCentroidX(), cy = c.getROI().getCentroidY()
        if (roisNeg.any { it.getROI().contains(cx, cy) }) enRoi.add(c)
    }
    // DAB (y hematoxilina) por compartimento con los vectores del preset
    def sDec = new TransformedServerBuilder(server).deconvolveStains(stains).build()
    def meas = [ObjectMeasurements.Measurements.MEAN]
    def comps = ObjectMeasurements.Compartments.values() as List
    celulas.each { c -> try { ObjectMeasurements.addIntensityMeasurements(sDec, c, 1.0, meas, comps) } catch (Exception e) {} }
    def leer = { c, List nombres ->
        for (nm in nombres) { def v = c.getMeasurementList().get(nm); if (v != null && !Double.isNaN(v)) return (double) v }
        return Double.NaN
    }
    // anillo de membrana: cuantil (1 - cobertura) del DAB de sus pixeles (membrana+ <=> cuantil >= corte)
    double[][] inv = stains.getMatrixInverse()
    double mR = stains.getMaxRed(), mG = stains.getMaxGreen(), mB = stains.getMaxBlue()
    double[] odR = new double[256], odG = new double[256], odB = new double[256]
    for (int v = 0; v < 256; v++) {
        odR[v] = -Math.log10(Math.max(1, v) / mR); odG[v] = -Math.log10(Math.max(1, v) / mG); odB[v] = -Math.log10(Math.max(1, v) / mB)
    }
    double dabVidrio = Double.NaN
    if (vidrioMed != null)
        dabVidrio = odR[(int) vidrioMed[0]] * inv[0][1] + odG[(int) vidrioMed[1]] * inv[1][1] + odB[(int) vidrioMed[2]] * inv[2][1]
    double bandaPx = (double) opc.bandaMemb, qMemb = (double) opc.qMemb
    def anillo = { c ->
        def g = c.getROI().getGeometry()
        def ini = g.buffer(-bandaPx)
        def banda = (ini == null || ini.isEmpty()) ? g : g.difference(ini)
        def forma = GeometryTools.geometryToROI(banda, c.getROI().getImagePlane()).getShape()
        int x = Math.max(0, (int) Math.floor(c.getROI().getBoundsX())), y = Math.max(0, (int) Math.floor(c.getROI().getBoundsY()))
        int w = Math.min((int) Math.ceil(c.getROI().getBoundsWidth()) + 2, server.getWidth() - x)
        int h = Math.min((int) Math.ceil(c.getROI().getBoundsHeight()) + 2, server.getHeight() - y)
        if (w <= 0 || h <= 0) return [null, Double.NaN]
        def img = server.readRegion(RegionRequest.createInstance(server.getPath(), 1.0, x, y, w, h))
        def vals = []
        for (int j = 0; j < img.getHeight(); j++) for (int i = 0; i < img.getWidth(); i++) {
            if (!forma.contains(x + i + 0.5, y + j + 0.5)) continue
            int p = img.getRGB(i, j)
            vals << (odR[(p >> 16) & 255] * inv[0][1] + odG[(p >> 8) & 255] * inv[1][1] + odB[p & 255] * inv[2][1])
        }
        double q = Double.NaN
        if (!vals.isEmpty()) { vals.sort(); q = vals[(int) Math.floor(qMemb * (vals.size() - 1))] }
        return [banda, q]
    }
    def N_NUC = ['Nucleus: DAB: Mean', 'Nucleus: DAB OD mean'], N_CITO = ['Cytoplasm: DAB: Mean', 'Cytoplasm: DAB OD mean']
    def N_CEL = ['Cell: DAB: Mean', 'Cell: DAB OD mean']
    def N_HNUC = ['Nucleus: Hematoxylin: Mean', 'Nucleus: Hematoxylin OD mean'], N_HCITO = ['Cytoplasm: Hematoxylin: Mean', 'Cytoplasm: Hematoxylin OD mean']
    def membRes = new IdentityHashMap()
    def filas = []
    for (c in celulas) {
        double q = Double.NaN
        if (P.membrana) { try { def r = anillo(c); membRes.put(c, r); q = r[1] } catch (Exception e) {} }
        filas << [claseDe(c), leer(c, N_NUC), leer(c, N_CITO), leer(c, N_CEL), q, leer(c, N_HNUC), leer(c, N_HCITO), enRoi.contains(c) ? 1 : 0]
    }
    return [bgUsado: bgUsado, bgFuente: bgFuente, fracVidrio: fracVidrio, dabVidrio: dabVidrio, json: json, stains: stains,
            celulas: celulas, filas: filas, membRes: membRes, enRoi: enRoi, nRoiAnot: roisNeg.size(), roiSig: firmaRoiAnot(roisNeg)]
}

// v5.2: anotacion de area con NOMBRE o CLASE "Negativo" (o "Control_N", "Ctrl neg")
boolean esRoiNegativo(a, patron) {
    if (a == null || a.getROI() == null || !a.getROI().isArea()) return false
    String nm = a.getName() ?: '', cl = a.getPathClass()?.toString() ?: ''
    return (nm =~ patron).find() || (cl =~ patron).find()
}

// firma de los ROI 'Negativo' de una imagen: numero y area total (si cambian se vuelve a medir y a calibrar)
String firmaRoiAnot(List rois) {
    if (rois == null || rois.isEmpty()) return '0'
    double area = 0; rois.each { area += it.getROI().getArea() }
    return "${rois.size()}a${Math.round(area)}".toString()
}

String firmaRoi(Map m) { (m?.roiSig ?: '0') == '0' ? '' : "|R${m.roiSig}|C${m.enRoi.size()}".toString() }

// valor de una clave del encabezado de un __dab_*.csv (null si no esta)
String leerClave(File f, String clave) {
    try {
        if (!f.exists()) return null
        String h = f.withReader("UTF-8") { it.readLine() } ?: ''
        def kv = h.replaceFirst('^#', '').split(';').find { it.startsWith(clave + '=') }
        return kv == null ? null : kv.substring(clave.length() + 1)
    } catch (Throwable e) { return null }
}

// archivo de medicion por imagen (valores CRUDOS: sin restar el fondo del lote)
void escribirDump(File f, String nombreImg, String MARCADOR, boolean esCtrl, Map med, Map P, String firma) {
    def fmt = { double v -> Double.isNaN(v) ? "" : String.format(Locale.US, "%.6f", v) }
    f.getParentFile().mkdirs()
    f.withWriter("UTF-8") { w ->
        if (med == null) w.writeLine("#firma=${firma};control_negativo=${esCtrl ? 1 : 0};roi_sig=0;roi_celulas=0;h=${P.h.join(' ')};d=${P.d.join(' ')}")
        else w.writeLine(String.format(Locale.US, "#fondo=%.0f %.0f %.0f;fondo_fuente=%s;frac_vidrio=%.4f;dab_vidrio=%s;control_negativo=%d;roi_sig=%s;roi_celulas=%d;h=%s;d=%s;firma=%s",
                med.bgUsado[0], med.bgUsado[1], med.bgUsado[2], med.bgFuente, Double.isNaN(med.fracVidrio) ? -1d : med.fracVidrio, fmt(med.dabVidrio),
                esCtrl ? 1 : 0, med.roiSig ?: '0', med.enRoi?.size() ?: 0, P.h.join(' '), P.d.join(' '), firma))
        w.writeLine("imagen,marcador,control_negativo,clase,nucleo,citoplasma,celula,memb_q,hema_nucleo,hema_citoplasma")
        String nmCsv = nombreImg.replace(',', ' ')          // un nombre con comas correria las columnas
        // control_negativo POR CELULA: 1 = imagen control completa o celula dentro de un ROI "Negativo"
        if (med != null) med.filas.each { r -> w.writeLine("${nmCsv},${MARCADOR},${(esCtrl || (r.size() > 7 && r[7] == 1)) ? 1 : 0},${r[0]},${fmt(r[1])},${fmt(r[2])},${fmt(r[3])},${fmt(r[4])},${fmt(r[5])},${fmt(r[6])}") }
    }
}

// la calibracion sirve si existe, todas las imagenes del proyecto tienen medicion y ninguna medicion es mas nueva
boolean calibracionVigente(File fCal, File dirCal, String MARCADOR, List nombres, Map P) {
    if (!fCal.exists() || !mismosVectores(fCal, P)) return false
    long tCal = fCal.lastModified(); int n = 0
    for (nm in nombres) {
        def f = new File(dirCal, "${nm}__dab_${MARCADOR}.csv")
        if (!f.exists() || f.lastModified() > tCal || leerFirma(f) == null || !mismosVectores(f, P)) return false
        n++
    }
    def l = fCal.readLines("UTF-8").find { it.startsWith('n_archivos=') }
    return l != null && l.substring(11).trim().isInteger() && (l.substring(11).trim() as int) == n
}
// =============================================================================
//  CALIBRACION DEL PROYECTO (antes 06b): lee positividad/calibracion/*__dab_<MARCADOR>.csv
// =============================================================================
boolean calibrarProyecto(String MARCADOR, Map cfg, Set nombresProyecto, File dirPos) {
double PERCENTIL_NEGATIVO = cfg.PERCENTIL_NEGATIVO as double
String METODO_ESCALA = cfg.METODO_ESCALA
double PERCENTIL_TOPE = cfg.PERCENTIL_TOPE as double
int MIN_LOTES_TOPE = cfg.MIN_LOTES_TOPE as int
double PERCENTIL_2MAS = cfg.PERCENTIL_2MAS as double, PERCENTIL_3MAS = cfg.PERCENTIL_3MAS as double
boolean UMBRAL_1MAS_POR_CLASE = cfg.UMBRAL_1MAS_POR_CLASE
int MIN_CEL_CONTROL_CLASE = cfg.MIN_CEL_CONTROL_CLASE as int
def CLASES_ESCALA = cfg.CLASES_ESCALA
int MAX_CEL_POR_PACIENTE = cfg.MAX_CEL_POR_PACIENTE as int
boolean CORREGIR_FONDO_POR_LOTE = cfg.CORREGIR_FONDO_POR_LOTE
double CUANTIL_FONDO = cfg.CUANTIL_FONDO as double
int MIN_CEL_ESTROMA_LOTE = cfg.MIN_CEL_ESTROMA_LOTE as int
String PATRON_LOTE = cfg.PATRON_LOTE
def PATRON_PACIENTE = cfg.PATRON_PACIENTE
int MIN_TUMOR_IMAGEN = cfg.MIN_TUMOR_IMAGEN as int
double DISCREPANCIA_OD = cfg.DISCREPANCIA_OD as double, DISCREPANCIA_PCT = cfg.DISCREPANCIA_PCT as double
int MIN_CEL_CONTROL = cfg.MIN_CEL_CONTROL as int
def PATRON_CONTROL = cfg.PATRON_CONTROL
String USAR_ROI_NEGATIVO = cfg.USAR_ROI_NEGATIVO ?: 'si_no_hay_imagen'

def COMPS = ['nucleo', 'citoplasma', 'celula', 'memb']      // memb = cuantil del anillo de membrana
def CLASES = ['Tumor', 'Estroma', 'Infiltrante']
def dirCal = new File(dirPos, "calibracion")
def archivos = (dirCal.listFiles() ?: []).findAll { it.getName().endsWith("__dab_${MARCADOR}.csv") &&
        it.getName().replace("__dab_${MARCADOR}.csv", '') in nombresProyecto }.sort { it.getName() }
int nArchivos = archivos.size()
if (archivos.isEmpty()) { print "ERROR: no hay mediciones en ${dirCal} para ${MARCADOR}."; return false }

// ---- utilidades ----
def pctlArr = { double[] s, double p ->            // s YA ordenado
    if (s == null || s.length == 0) return Double.NaN
    double pos = (p / 100.0) * (s.length - 1)
    int i = (int) Math.floor(pos); double f = pos - i
    return i + 1 < s.length ? s[i] * (1 - f) + s[i + 1] * f : s[i]
}
def pctl = { Collection v, double p ->
    if (v == null || v.isEmpty()) return Double.NaN
    double[] s = new double[v.size()]; int j = 0
    for (x in v) s[j++] = (double) x
    Arrays.sort(s); return pctlArr(s, p)
}
def num = { String x -> (x == null || x.trim().isEmpty()) ? Double.NaN : Double.parseDouble(x) }
def r4 = { double x -> Double.isNaN(x) ? Double.NaN : Math.round(x * 10000) / 10000.0d }
def f4 = { double x -> Double.isNaN(x) ? "" : String.format(Locale.US, "%.4f", x) }
def patLote = java.util.regex.Pattern.compile(PATRON_LOTE)
String SIN_LOTE = 'SIN_LOTE'
def loteDe = { String img ->        // el 06 usa exactamente la misma regla (lee patron_lote y patron_paciente del txt)
    def m = patLote.matcher(img)
    if (!m.find()) return SIN_LOTE
    String L = m.group(1).toUpperCase()
    (L ==~ PATRON_PACIENTE || L.equalsIgnoreCase(MARCADOR)) ? SIN_LOTE : L     // nunca usar a la paciente o al marcador como lote
}

// ---- leer (por nombre de columna: sirve con archivos viejos y nuevos) ----
// por imagen: [img, esCtrl, qc, lote, paciente, clase(String[]), valores: comp -> double[], hema: [hn, hc] o null]
def porImagen = []
def controles = []
for (f in archivos) {
    def lineas = f.readLines("UTF-8")
    def qc = [:]
    if (lineas && lineas[0].startsWith("#"))
        lineas[0].substring(1).split(";").each { kv -> int k = kv.indexOf('='); if (k > 0) qc[kv.substring(0, k)] = kv.substring(k + 1) }
    def datos = lineas.findAll { !it.startsWith("#") }
    if (datos.size() < 2) continue
    def cab = datos[0].split(",", -1).collect { it.trim() }
    def col = { String nm -> cab.indexOf(nm) }
    int iImg = col('imagen'), iCtrl = col('control_negativo'), iCl = col('clase')
    def iC = ['nucleo': col('nucleo'), 'citoplasma': col('citoplasma'), 'celula': col('celula'), 'memb': col('memb_q')]
    int iHn = col('hema_nucleo'), iHc = col('hema_citoplasma')
    def filas = datos.drop(1).collect { it.split(",", -1) }.findAll { it.size() >= cab.size() }
    if (filas.isEmpty()) continue
    int n = filas.size()
    String img = filas[0][iImg]
    // imagen control completa: encabezado (o nombre); archivos viejos sin 'roi_sig': la 1a fila manda (como antes)
    boolean esCtrl = (qc.containsKey('roi_sig') ? qc.control_negativo == '1' : filas[0][iCtrl] == '1') || (img =~ PATRON_CONTROL).find()
    String[] cl = new String[n]
    def vals = [:]; COMPS.each { vals[it] = new double[n] }
    double[] hn = iHn >= 0 ? new double[n] : null, hc = iHc >= 0 ? new double[n] : null
    filas.eachWithIndex { r, j ->
        cl[j] = r[iCl]
        COMPS.each { k -> vals[k][j] = iC[k] >= 0 ? num(r[iC[k]]) : Double.NaN }
        if (hn != null) { hn[j] = num(r[iHn]); hc[j] = num(r[iHc]) }
    }
    def mp = img =~ PATRON_PACIENTE
    String pac = mp.find() ? mp.group(1).toUpperCase() : null
    // v5.2: celulas dentro de un ROI "Negativo" (control_negativo = 1 en su fila) -> control aparte
    def idxRoi = esCtrl ? [] : (0..<n).findAll { filas[it][iCtrl] == '1' }
    if (idxRoi.isEmpty()) {
        porImagen << [img: img, ctrl: esCtrl, roi: false, qc: qc, lote: loteDe(img), pac: pac, clase: cl, v: vals, hn: hn, hc: hc]
    } else {
        def enR = new boolean[n]; idxRoi.each { enR[it] = true }
        def parte = { boolean dentro ->
            def ix = (0..<n).findAll { enR[it] == dentro }
            String[] c2 = new String[ix.size()]; def v2 = [:]; COMPS.each { v2[it] = new double[ix.size()] }
            double[] hn2 = hn != null ? new double[ix.size()] : null, hc2 = hc != null ? new double[ix.size()] : null
            ix.eachWithIndex { j, t -> c2[t] = cl[j]; COMPS.each { k -> v2[k][t] = vals[k][j] }
                if (hn2 != null) { hn2[t] = hn[j]; hc2[t] = hc[j] } }
            [clase: c2, v: v2, hn: hn2, hc: hc2]
        }
        def pr = parte(true)
        porImagen << [img: img + " [ROI Negativo]", ctrl: true, roi: true, qc: qc, lote: loteDe(img), pac: pac] + pr
        if (idxRoi.size() < n) { def pf = parte(false)
            porImagen << [img: img, ctrl: false, roi: false, qc: qc, lote: loteDe(img), pac: pac] + pf }
    }
}
def ctrlCompletas = porImagen.findAll { it.ctrl && !it.roi }, ctrlRoi = porImagen.findAll { it.roi }
if (ctrlRoi && (USAR_ROI_NEGATIVO == 'nunca' || (USAR_ROI_NEGATIVO == 'si_no_hay_imagen' && ctrlCompletas))) {
    print "  ROI 'Negativo' en ${ctrlRoi.size()} imagen(es): NO se usan para calibrar (" +
          (USAR_ROI_NEGATIVO == 'nunca' ? "USAR_ROI_NEGATIVO = 'nunca'" : "hay imagen(es) control completas: ${ctrlCompletas.collect { it.img }.join(', ')}") + ")."
    porImagen.removeAll(ctrlRoi)          // sus celulas tampoco entran al fondo ni a la escala (son control, no paciente)
} else if (ctrlRoi) {
    print "  Control negativo desde ROI 'Negativo': " + ctrlRoi.collect { "${it.img} (${it.clase.length} celulas)" }.join(', ')
}
porImagen.findAll { it.ctrl }.each { controles << it.img }
if (porImagen.isEmpty()) { print "ERROR: los archivos de ${dirCal} estan vacios: pon RECALIBRAR_AHORA = true y corre otra vez."; return false }
// vectores con que se midio (los del preset del 06): todas las imagenes deben coincidir
def vecs = porImagen.collect { "${it.qc.h}|${it.qc.d}".toString() }.unique()
if (vecs.size() > 1) { print "ERROR: las imagenes se midieron con vectores distintos ${vecs}: pon RECALIBRAR_AHORA = true y corre otra vez."; return false }
def VH = (porImagen[0].qc.h ?: '').split(' ').findAll { it }.collect { it as double }
def VD = (porImagen[0].qc.d ?: '').split(' ').findAll { it }.collect { it as double }
if (VH.size() != 3 || VD.size() != 3) { print "ERROR: los archivos de calibracion no traen los vectores: pon RECALIBRAR_AHORA = true y corre otra vez."; return false }
if (controles.isEmpty()) {
    print "ERROR: ninguna imagen del proyecto es control negativo. El nombre de la imagen del control debe llevar 'control_N' o 'Negativo' (p. ej. NA4_MICA_Negativo_BC271_10X_4.jpg)."
    print "  O dibuja en cualquier imagen una anotacion con NOMBRE o CLASE 'Negativo' sobre tejido control negativo, guarda y corre otra vez (v5.2)."
    print "  Imagenes medidas (${porImagen.size()}): " + porImagen.collect { it.img }.take(40).join(', ')
    return false
}
def ctrlImgs = porImagen.findAll { it.ctrl }, proyImgs = porImagen.findAll { !it.ctrl }

// valores de un grupo de imagenes, filtrando por clase (null = todas) y restando un fondo por imagen (opcional)
def juntar = { List imgs, String comp, Collection clases, Closure offDe = null ->
    def out = new ArrayList<Double>()
    imgs.each { e ->
        double o = offDe == null ? 0d : (double) offDe(e, comp)
        double[] v = e.v[comp]; String[] c = e.clase
        for (int j = 0; j < v.length; j++)
            if (!Double.isNaN(v[j]) && (clases == null || c[j] in clases)) out << (v[j] - o)
    }
    out
}
int nCtrl = juntar(ctrlImgs, 'citoplasma', null).size()
if (nCtrl < MIN_CEL_CONTROL) print "AVISO: el control negativo solo tiene ${nCtrl} celulas medidas: el 1+ puede ser inestable (agrega otra imagen de control negativo)."

// ---- 1) fondo extra por lote ----
def refFondo = [:], refFondoTodas = [:]
COMPS.each { k ->
    def e = juntar(ctrlImgs, k, ['Estroma'])
    refFondo[k] = e.size() >= 100 ? pctl(e, CUANTIL_FONDO) : pctl(juntar(ctrlImgs, k, null), CUANTIL_FONDO)
    refFondoTodas[k] = pctl(juntar(ctrlImgs, k, null), CUANTIL_FONDO)
}
def fondoLote = [:]          // lote -> [comp: fondo restado]
def infoLote = [:]
proyImgs.groupBy { it.lote }.each { L, imgs ->
    def off = [:]; String fuente = 'estroma'
    int nEst = juntar(imgs, 'citoplasma', ['Estroma']).size()
    COMPS.each { k ->
        double o
        if (nEst >= MIN_CEL_ESTROMA_LOTE) o = pctl(juntar(imgs, k, ['Estroma']), CUANTIL_FONDO) - refFondo[k]
        else { o = pctl(juntar(imgs, k, null), CUANTIL_FONDO) - refFondoTodas[k]; fuente = 'todas (poco estroma)' }
        off[k] = (!CORREGIR_FONDO_POR_LOTE || L == SIN_LOTE || Double.isNaN(o)) ? 0d : Math.max(0d, o)
    }
    fondoLote[L] = off
    infoLote[L] = [n_img: imgs.size(), n_pac: imgs.collect { it.pac }.findAll { it }.unique().size(), n_estroma: nEst, fuente: fuente,
                   tumor_med_crudo: pctl(juntar(imgs, 'citoplasma', ['Tumor']), 50)]
}
def offDe = { e, String k -> e.ctrl ? 0d : (fondoLote[e.lote]?.get(k) ?: 0d) }

// ---- 2) 1+ por clase (control negativo) ----
def U1 = [:], U1comun = [:], ctrlMed = [:], nCtrlClase = [:]
['nucleo', 'citoplasma', 'celula'].each { k ->
    U1comun[k] = pctl(juntar(ctrlImgs, k, CLASES), PERCENTIL_NEGATIVO)
    U1[k] = [:]; ctrlMed[k] = [:]
    CLASES.each { c ->
        def v = juntar(ctrlImgs, k, [c]); nCtrlClase[c] = v.size()
        U1[k][c] = (UMBRAL_1MAS_POR_CLASE && v.size() >= MIN_CEL_CONTROL_CLASE) ? pctl(v, PERCENTIL_NEGATIVO) : U1comun[k]
        ctrlMed[k][c] = v.size() >= 20 ? pctl(v, 50) : pctl(juntar(ctrlImgs, k, CLASES), 50)
    }
}
CLASES.each { c -> if (UMBRAL_1MAS_POR_CLASE && nCtrlClase[c] < MIN_CEL_CONTROL_CLASE)
    print "AVISO: el control solo tiene ${nCtrlClase[c]} celulas ${c}: esa clase usa el 1+ comun." }

// ---- 3) 2+ / 3+ : tumorales positivas, sin fondo de lote, mismo peso por paciente ----
def rnd = new Random(13)
def U = [:]; def resumen = [:]; def TOPE = [:]; def topeFuente = [:]; def topeLote = [:]; def POBL = [:]
// mezcla de k gaussianas en 1D por EM (determinista: arranca en percentiles). Devuelve [w, mu, sd, logverosimilitud]
def mezcla = { double[] x, int k ->
    int n = x.length; double[] s = Arrays.copyOf(x, n); Arrays.sort(s)
    double[] w = new double[k], mu = new double[k], sd = new double[k]
    double sdAll = 0; double m0 = 0; for (double v : x) m0 += v; m0 /= n; for (double v : x) sdAll += (v - m0) * (v - m0); sdAll = Math.sqrt(sdAll / n)
    for (int j = 0; j < k; j++) { w[j] = 1d / k; mu[j] = pctlArr(s, k == 1 ? 50 : 15 + 70 * j / (k - 1)); sd[j] = sdAll / k }
    double ll = -Double.MAX_VALUE; double[] r = new double[k]
    for (int it = 0; it < 500; it++) {
        double[] sw = new double[k], sx = new double[k], sxx = new double[k]; double llN = 0
        for (int i = 0; i < n; i++) {
            double tot = 0
            for (int j = 0; j < k; j++) { double z = (x[i] - mu[j]) / sd[j]; r[j] = w[j] * Math.exp(-0.5 * z * z) / (sd[j] * 2.5066282746310002); tot += r[j] }
            if (tot <= 0) tot = 1e-300
            llN += Math.log(tot)
            for (int j = 0; j < k; j++) { double g = r[j] / tot; sw[j] += g; sx[j] += g * x[i]; sxx[j] += g * x[i] * x[i] }
        }
        for (int j = 0; j < k; j++) { w[j] = sw[j] / n; mu[j] = sx[j] / Math.max(sw[j], 1e-12); sd[j] = Math.sqrt(Math.max(sxx[j] / Math.max(sw[j], 1e-12) - mu[j] * mu[j], 1e-6)) }
        if (Math.abs(llN - ll) < 1e-6 * Math.abs(llN)) { ll = llN; break }
        ll = llN
    }
    Integer[] o = (0..<k).toArray(new Integer[0]); Arrays.sort(o, { a, b -> Double.compare(mu[a], mu[b]) } as Comparator)
    [o.collect { w[it] }, o.collect { mu[it] }, o.collect { sd[it] }, ll]
}
// punto donde la poblacion b pasa a ser mas probable que la a (entre sus centros); sin cruce: punto medio
def cruce = { List P, int a, int b ->
    def dens = { int j, double v -> double z = (v - P[1][j]) / P[2][j]; P[0][j] * Math.exp(-0.5 * z * z) / P[2][j] }
    double lo = P[1][a], hi = P[1][b]
    for (int i = 0; i <= 2000; i++) { double v = lo + (hi - lo) * i / 2000d; if (dens(b, v) >= dens(a, v)) return v }
    (lo + hi) / 2d
}
['nucleo', 'citoplasma', 'celula'].each { k ->
    boolean RANGOS = METODO_ESCALA == 'rangos', POBLACIONES = METODO_ESCALA == 'poblaciones'
    def porPac = [:]                 // paciente -> [[valor, lote], ...]  (rangos: todas las tumorales; porcentajes: solo positivas)
    proyImgs.each { e ->
        double o = offDe(e, k); double[] v = e.v[k]; String[] c = e.clase
        String key = e.pac ?: e.img
        def lst = porPac[key]; if (lst == null) { lst = []; porPac[key] = lst }
        for (int j = 0; j < v.length; j++) {
            if (Double.isNaN(v[j]) || !(c[j] in CLASES_ESCALA)) continue
            double x = v[j] - o
            if (RANGOS || x >= (U1[k][c[j]] ?: U1comun[k])) lst << [x, e.lote]
        }
    }
    def sel = []
    porPac.keySet().sort().each { key -> def l = porPac[key]; Collections.shuffle(l, rnd); sel.addAll(l.take(MAX_CEL_POR_PACIENTE)) }
    double u1T = U1[k]['Tumor'] ?: U1comun[k]
    double u2, u3
    double maxU1 = (U1[k].values() + [U1comun[k]]).max()
    if (RANGOS) {
        def porLote = sel.groupBy { it[1] }.findAll { L, l -> L != SIN_LOTE && l.size() >= 500 }
        double tope
        if (porLote.size() >= MIN_LOTES_TOPE) { tope = pctl(porLote.values().collect { l -> pctl(l.collect { it[0] }, PERCENTIL_TOPE) }, 50); topeFuente[k] = "mediana del p${PERCENTIL_TOPE} de ${porLote.size()} lotes".toString() }
        else { tope = pctl(sel.collect { it[0] }, PERCENTIL_TOPE); topeFuente[k] = "p${PERCENTIL_TOPE} de todas las tumorales".toString() }
        topeLote[k] = porLote.collectEntries { L, l -> [(L): pctl(l.collect { it[0] }, PERCENTIL_TOPE)] }
        if (Double.isNaN(tope) || tope <= u1T * 1.5d) { print "AVISO (${k}): el tope de intensidad (${f4(tope)}) casi no supera al 1+: escala minima 1+ x 1.5 / x 2."; tope = u1T * 3d }
        double w = (tope - u1T) / 3d
        u2 = u1T + w; u3 = u1T + 2 * w; TOPE[k] = tope
    } else if (POBLACIONES) {
        def pos = sel.collect { it[0] }.findAll { it > 0 }
        if (pos.size() < 300) { print "AVISO (${k}): solo ${pos.size()} tumorales positivas: no se pueden ajustar poblaciones; uso porcentajes."
            u2 = pctl(pos, PERCENTIL_2MAS); u3 = pctl(pos, PERCENTIL_3MAS) }
        else {
            double[] lx = new double[pos.size()]; int ii = 0; for (p in pos) lx[ii++] = Math.log((double) p)
            def P3 = mezcla(lx, 3)
            u2 = Math.exp(cruce(P3, 0, 1)); u3 = Math.exp(cruce(P3, 1, 2))
            double nn = lx.length, bic3 = -2 * P3[3] + 8 * Math.log(nn), bic4 = -2 * mezcla(lx, 4)[3] + 11 * Math.log(nn)
            POBL[k] = [centros: P3[1].collect { Math.exp(it) }, pesos: P3[0], continuo: bic4 < bic3 - 10, n: pos.size()]
        }
    } else {
        def pos = sel.collect { it[0] }
        u2 = pctl(pos, PERCENTIL_2MAS); u3 = pctl(pos, PERCENTIL_3MAS)
        if (pos.size() < 200) print "AVISO (${k}): solo ${pos.size()} celulas tumorales positivas para fijar 2+ y 3+."
    }
    if (Double.isNaN(u2) || u2 <= maxU1) u2 = maxU1 * 1.5d
    if (Double.isNaN(u3) || u3 <= u2) u3 = u2 * 1.5d
    U[k] = [r4(U1comun[k]), r4(u2), r4(u3)]
    // resumen (control y proyecto con el fondo de lote restado)
    def cT = juntar(ctrlImgs, k, CLASES)
    def pT = juntar(proyImgs, k, ['Tumor'], offDe), pE = juntar(proyImgs, k, ['Estroma'], offDe)
    def pTcrudo = juntar(proyImgs, k, ['Tumor'])
    resumen[k] = [ctrl_mediana: r4(pctl(cT, 50)), ctrl_p95: r4(pctl(cT, 95)), ctrl_p99: r4(pctl(cT, 99)), n_ctrl: cT.size(),
                  n_pacientes_escala: porPac.size(), n_celulas_escala: sel.size(),
                  pct_tumor_sobre_1mas_crudo: r4(100.0 * pTcrudo.count { it >= U1[k]['Tumor'] } / Math.max(1, pTcrudo.size())),
                  pct_tumor_sobre_1mas: r4(100.0 * pT.count { it >= U1[k]['Tumor'] } / Math.max(1, pT.size())),
                  pct_estroma_sobre_1mas: r4(100.0 * pE.count { it >= U1[k]['Estroma'] } / Math.max(1, pE.size()))]
    CLASES.each { c ->
        def vc = juntar(ctrlImgs, k, [c])
        resumen[k]["fp_control_${c}".toString()] = r4(100.0 * vc.count { it >= U1[k][c] } / Math.max(1, vc.size()))
    }
}
def memC = juntar(ctrlImgs, 'memb', null)
Double membU = memC.isEmpty() ? null : r4(pctl(memC, PERCENTIL_NEGATIVO))

// ---- 5a) diafonia hematoxilina -> DAB en el control (solo si el 06 nuevo guardo la hematoxilina) ----
def diafonia = [:]
if (ctrlImgs.every { it.hn != null }) {
    [['nucleo', 'hn'], ['citoplasma', 'hc']].each { par ->
        def xs = [], ys = []
        ctrlImgs.each { e -> double[] d = e.v[par[0]]; double[] h = e[par[1]]
            for (int j = 0; j < d.length; j++) if (!Double.isNaN(d[j]) && !Double.isNaN(h[j])) { xs << h[j]; ys << d[j] } }
        if (xs.size() > 50) {
            double mx = xs.sum() / xs.size(), my = ys.sum() / ys.size(), sxy = 0, sxx = 0, syy = 0
            for (int j = 0; j < xs.size(); j++) { double a = xs[j] - mx, b = ys[j] - my; sxy += a * b; sxx += a * a; syy += b * b }
            diafonia[par[0]] = [pendiente: r4(sxy / sxx), r: r4(sxy / Math.sqrt(sxx * syy))]
        }
    }
}

// ---- 5b) misma paciente en lotes distintos ----
def discrepancias = []
proyImgs.findAll { it.pac }.groupBy { it.pac }.each { pac, imgs ->
    def porL = imgs.groupBy { it.lote }
    if (porL.size() < 2) return
    def r = porL.collectEntries { L, li ->
        def t = juntar(li, 'citoplasma', ['Tumor'], offDe)
        [(L): [n: t.size(), med: pctl(t, 50), pos: 100.0 * t.count { it >= U1['citoplasma']['Tumor'] } / Math.max(1, t.size())]]
    }.findAll { it.value.n >= MIN_TUMOR_IMAGEN }
    if (r.size() < 2) return
    double dMed = r.values()*.med.max() - r.values()*.med.min(), dPos = r.values()*.pos.max() - r.values()*.pos.min()
    if (dMed >= DISCREPANCIA_OD || dPos >= DISCREPANCIA_PCT)
        discrepancias << "${pac}: " + r.collect { L, x -> String.format(Locale.US, "%s %.0f %% pos (mediana %.3f, n=%d)", L, x.pos, x.med, x.n) }.join(' vs ')
}

// ---- escribir umbrales (clave=valor; QuPath no trae groovy.json; listas separadas por ';') ----
def fTxt = new File(dirPos, "umbrales_${MARCADOR}_calibrados.txt")
def lst = { List v -> v.collect { (it instanceof Double && ((Double) it).isNaN()) ? '' : it.toString() }.join(';') + (v.size() == 1 ? ';' : '') }
fTxt.withWriter("UTF-8") { w ->
    w.writeLine("# Umbrales calibrados con el control negativo (calibracion automatica del 06, MV13_5P v5). Los usa el 06. No edites a mano salvo que sepas lo que haces.")
    w.writeLine("version=2")
    w.writeLine("marcador=${MARCADOR}")
    w.writeLine("fecha=${new java.text.SimpleDateFormat('yyyy-MM-dd HH:mm').format(new Date())}")
    w.writeLine("h=${lst(VH)}"); w.writeLine("d=${lst(VD)}")
    w.writeLine("controles=${lst(controles)}")
    ['nucleo', 'citoplasma', 'celula'].each { k -> w.writeLine("umbrales_${k}=${lst(U[k])}") }   // [1+ comun, 2+, 3+]
    w.writeLine("memb_umbral=${membU == null ? '' : membU}")
    w.writeLine("umbral_1mas_por_clase=${UMBRAL_1MAS_POR_CLASE}")
    ['nucleo', 'citoplasma', 'celula'].each { k -> CLASES.each { c -> w.writeLine("u1_${k}_${c}=${r4(U1[k][c])}") } }
    ['nucleo', 'citoplasma', 'celula'].each { k -> CLASES.each { c -> w.writeLine("ctrl_mediana_${k}_${c}=${r4(ctrlMed[k][c])}") } }
    w.writeLine("fondo_por_lote=${CORREGIR_FONDO_POR_LOTE}")
    w.writeLine("patron_lote=${PATRON_LOTE}")
    w.writeLine("patron_paciente=${PATRON_PACIENTE.pattern()}")
    w.writeLine("fondo_cuantil=${CUANTIL_FONDO}")
    w.writeLine("fondo_ref=${lst(COMPS.collect { f4(refFondo[it]) })}")             // nucleo;citoplasma;celula;membrana
    fondoLote.keySet().sort().each { L -> w.writeLine("fondo_lote_${L}=${lst(COMPS.collect { f4(fondoLote[L][it]) })}") }
    w.writeLine("n_imagenes=${porImagen.size()}")
    w.writeLine("n_archivos=${nArchivos}")
    w.writeLine("metodo_umbral_1mas=percentil ${PERCENTIL_NEGATIVO} del control negativo" + (UMBRAL_1MAS_POR_CLASE ? " por clase" : ""))
    w.writeLine("metodo_escala=${METODO_ESCALA}")
    if (METODO_ESCALA == 'poblaciones' && POBL) {
        w.writeLine("metodo_umbral_2mas_3mas=mezcla de 3 poblaciones (leve/moderada/fuerte) en log-DAB de las ${CLASES_ESCALA.join('+')} positivas; cortes donde cambia la poblacion mas probable; max ${MAX_CEL_POR_PACIENTE} por paciente")
        POBL.each { k, P -> w.writeLine("poblaciones_${k}_centros=${lst(P.centros.collect { f4(it) })}"); w.writeLine("poblaciones_${k}_pesos=${lst(P.pesos.collect { f4(it) })}") }
    } else if (METODO_ESCALA == 'rangos') {
        w.writeLine("metodo_umbral_2mas_3mas=tres rangos iguales de DAB entre el 1+ Tumor y el tope (${topeFuente.citoplasma}); ${CLASES_ESCALA.join('+')}; max ${MAX_CEL_POR_PACIENTE} por paciente")
        ['nucleo', 'citoplasma', 'celula'].each { k -> w.writeLine("tope_${k}=${f4(TOPE[k])}") }
    } else
        w.writeLine("metodo_umbral_2mas_3mas=percentiles ${PERCENTIL_2MAS} y ${PERCENTIL_3MAS} de las ${CLASES_ESCALA.join('+')} positivas; max ${MAX_CEL_POR_PACIENTE} por paciente")
    w.writeLine("metodo_fondo=percentil ${CUANTIL_FONDO} del estroma del lote menos el del control (se resta en el 06)")
    resumen.each { comp, r -> r.each { k, v -> w.writeLine("resumen_${comp}_${k}=${v}") } }
    diafonia.each { comp, r -> w.writeLine("diafonia_${comp}_pendiente=${r.pendiente}"); w.writeLine("diafonia_${comp}_r=${r.r}") }
}

// ---- lotes ----
def fLot = new File(dirPos, "calibracion_${MARCADOR}_lotes.csv")
fLot.withWriter("UTF-8") { w ->
    w.writeLine("lote,n_imagenes,n_pacientes,n_estroma,fuente,fondo_nucleo,fondo_citoplasma,fondo_celula,fondo_membrana,tumor_citoplasma_mediana_cruda,tumor_citoplasma_mediana_corregida")
    fondoLote.keySet().sort().each { L ->
        def i = infoLote[L]
        w.writeLine([L, i.n_img, i.n_pac, i.n_estroma, i.fuente, f4(fondoLote[L].nucleo), f4(fondoLote[L].citoplasma), f4(fondoLote[L].celula),
                     f4(fondoLote[L].memb), f4(i.tumor_med_crudo), f4(i.tumor_med_crudo - fondoLote[L].citoplasma)].join(","))
    }
}

// ---- reporte por imagen (control de calidad) ----
def fRep = new File(dirPos, "calibracion_${MARCADOR}_reporte_por_imagen.csv")
def avisos = []
fRep.withWriter("UTF-8") { w ->
    w.writeLine("imagen,control_negativo,lote,paciente,n_celulas,fondo,fondo_fuente,frac_vidrio,dab_vidrio,fondo_lote_citoplasma," +
                "citoplasma_mediana_corregida,tumor_n,tumor_pct_neg,tumor_pct_1mas,tumor_pct_2mas,tumor_pct_3mas,aviso")
    porImagen.each { e ->
        double o = offDe(e, 'citoplasma')
        def vC = juntar([e], 'citoplasma', null, offDe)
        def tum = juntar([e], 'citoplasma', ['Tumor'], offDe)
        double t1 = U1['citoplasma']['Tumor']; def u = U['citoplasma']
        def cnt = [0, 0, 0, 0]; tum.each { v -> cnt[v >= u[2] ? 3 : v >= u[1] ? 2 : v >= t1 ? 1 : 0]++ }
        def pc = { int i -> tum ? String.format(Locale.US, "%.1f", 100.0 * cnt[i] / tum.size()) : "" }
        def av = []
        if (!(e.qc.fondo_fuente ?: '').startsWith('vidrio')) av << "fondo sin vidrio suficiente"
        if (e.qc.dab_vidrio && Math.abs(num(e.qc.dab_vidrio)) > 0.01) av << "DAB del vidrio lejos de 0"
        if (!e.ctrl && tum.size() < MIN_TUMOR_IMAGEN) av << "solo ${tum.size()} celulas tumorales"
        def est = juntar([e], 'citoplasma', ['Estroma'], offDe)
        if (!e.ctrl && est.size() > 50 && pctl(est, 10) >= U1['citoplasma']['Estroma'])
            av << "casi todo el estroma >= 1+ aun sin el fondo del lote (posible fondo / tincion inespecifica: revisala)"
        if (e.ctrl) {
            def cc = e.clase
            int sobre = 0, tot = 0; double[] x = e.v['citoplasma']
            for (int j = 0; j < x.length; j++) if (!Double.isNaN(x[j]) && cc[j] in CLASES) { tot++; if (x[j] >= U1['citoplasma'][cc[j]]) sobre++ }
            if (tot > 0 && 100.0 * sobre / tot > 10) av << "control con > 10 % sobre 1+"
        }
        if (av) avisos << "${e.img}: ${av.join('; ')}"
        w.writeLine([e.img, e.ctrl ? 1 : 0, e.lote, e.pac ?: '', e.clase.length, e.qc.fondo ?: '', e.qc.fondo_fuente ?: '', e.qc.frac_vidrio ?: '',
                     e.qc.dab_vidrio ?: '', f4(o), vC ? f4(pctl(vC, 50)) : '', tum.size(), pc(0), pc(1), pc(2), pc(3),
                     av.join(' | ')].collect { it.toString().replace(',', ';') }.join(","))
    }
}

// ---- log ----
print "  ---- ${MARCADOR}: umbrales calibrados (escala: ${METODO_ESCALA}) ----"
print "  Control(es) negativo(s): ${controles.join(', ')}  (${nCtrl} celulas: " + CLASES.collect { "${it} ${nCtrlClase[it]}" }.join(', ') + ")"
print "  Imagenes del proyecto  : ${proyImgs.size()}  en ${fondoLote.size()} lote(s)"
['nucleo', 'citoplasma', 'celula'].each { k ->
    def r = resumen[k]
    print String.format(Locale.US, "  %-10s 1+ Tumor %.4f | Estroma %.4f | Infiltrante %.4f || 2+ %.4f | 3+ %.4f   (falsos + en el control: T %.1f / E %.1f / I %.1f %%)",
            k, U1[k].Tumor, U1[k].Estroma, U1[k].Infiltrante, U[k][1], U[k][2],
            r['fp_control_Tumor'], r['fp_control_Estroma'], r['fp_control_Infiltrante'])
    print String.format(Locale.US, "             tumorales >= 1+: %.1f %% sin corregir el fondo -> %.1f %% corregido | estroma >= 1+: %.1f %%",
            r.pct_tumor_sobre_1mas_crudo, r.pct_tumor_sobre_1mas, r.pct_estroma_sobre_1mas)
}
if (METODO_ESCALA == 'poblaciones' && POBL.citoplasma) {
    def P = POBL.citoplasma
    print "  Escala por POBLACIONES de tincion (citoplasma): negativo < ${f4(U1.citoplasma.Tumor)} <= 1+ < ${f4(U.citoplasma[1])} <= 2+ < ${f4(U.citoplasma[2])} <= 3+"
    print String.format(Locale.US, "    leve: centro %.3f (%.0f %% de las positivas) | moderada: %.3f (%.0f %%) | fuerte: %.3f (%.0f %%)   [%d tumorales positivas]",
            P.centros[0], 100 * P.pesos[0], P.centros[1], 100 * P.pesos[1], P.centros[2], 100 * P.pesos[2], P.n)
    if (P.continuo) print "    (la intensidad es un CONTINUO, sin grupos separados: los cortes describen la forma de la distribucion)"
} else if (METODO_ESCALA == 'rangos') {
    print "  Escala por RANGOS de intensidad (citoplasma): negativo < ${f4(U1.citoplasma.Tumor)} <= 1+ < ${f4(U.citoplasma[1])} <= 2+ < ${f4(U.citoplasma[2])} <= 3+   (tope ${f4(TOPE.citoplasma)}: ${topeFuente.citoplasma})"
    if (topeLote.citoplasma) print "    p${PERCENTIL_TOPE} de las tumorales por lote: " + topeLote.citoplasma.keySet().sort().collect { "${it} ${f4(topeLote.citoplasma[it])}" }.join(' | ')
} else print "  Escala por porcentajes (v2): 2+ = p${PERCENTIL_2MAS}, 3+ = p${PERCENTIL_3MAS} de las tumorales positivas"
if (membU != null) print "  membrana   pixel tenido >= ${membU} (+ el fondo de su lote)"
if (CORREGIR_FONDO_POR_LOTE) {
    print "  Fondo restado por lote (citoplasma; piso del estroma del control = ${f4(refFondo.citoplasma)}):"
    if (fondoLote.containsKey(SIN_LOTE)) print "    (${infoLote[SIN_LOTE].n_img} imagen(es) sin lote reconocible en el nombre (${PATRON_LOTE}): a esas no se les resta fondo)"
    fondoLote.keySet().sort().each { L -> def i = infoLote[L]
        print String.format(Locale.US, "    %-12s %.4f   (%d imagenes, %d pacientes; mediana tumor %.4f -> %.4f)%s", L, fondoLote[L].citoplasma,
                i.n_img, i.n_pac, i.tumor_med_crudo, i.tumor_med_crudo - fondoLote[L].citoplasma, i.fuente == 'estroma' ? '' : '  [' + i.fuente + ']') }
} else print "  Correccion de fondo por lote: APAGADA"
if (diafonia) diafonia.each { k, r -> print String.format(Locale.US, "  Diafonia hematoxilina -> DAB en el control (%s): pendiente %.3f, r %.2f%s", k, r.pendiente, r.r,
        (r.pendiente > 0.05 && r.r > 0.3) ? "   <- ALTA: revisa el vector de hematoxilina del preset" : "") }
else print "  (Diafonia hematoxilina -> DAB: se medira cuando las imagenes se midan con esta version.)"
print "  -> ${fTxt.getName()}"
print "  -> ${fRep.getName()} (control de calidad por imagen)"
print "  -> ${fLot.getName()} (fondo por lote)"
if (discrepancias) { print "  MISMA PACIENTE EN LOTES DISTINTOS QUE NO COINCIDE (${discrepancias.size()}): revisa esas laminillas"; discrepancias.each { print "    - " + it } }
if (avisos) { print "  REVISA ${avisos.size()} imagen(es):"; avisos.take(30).each { print "    - " + it }; if (avisos.size() > 30) print "    ... (ver el reporte)" }
print "  Calibracion lista: se clasifica esta imagen y las demas del 'Run for project'. Luego 07 -> 08 -> 09."
return true
}
