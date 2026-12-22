import hashlib
import importlib
import importlib.util
import json
import os
import platform
import subprocess
import sys
from datetime import datetime

AQUI = os.path.dirname(os.path.abspath(__file__))
REFERENCIA = os.path.join(AQUI, "entorno_modelo.json")

IGUALAR_ENTORNO = True

BASE = [("numpy", "numpy"), ("pandas", "pandas"), ("scipy", "scipy"), ("sklearn", "scikit-learn"),
        ("joblib", "joblib"), ("pyarrow", "pyarrow"), ("matplotlib", "matplotlib"), ("PIL", "pillow"),
        ("openpyxl", "openpyxl"), ("docx", "python-docx")]
CRITICOS = ("scikit-learn", "numpy", "scipy", "pandas", "joblib", "threadpoolctl", "pyarrow")
MODULO = {"scikit-learn": "sklearn", "numpy": "numpy", "scipy": "scipy", "pandas": "pandas", "joblib": "joblib",
          "threadpoolctl": "threadpoolctl", "pyarrow": "pyarrow", "matplotlib": "matplotlib"}
ACOMPANAN = ("matplotlib",)

_ULTIMA_TABLA = None
_PREPARADO = False


def _pref():
    b = os.path.basename(sys.argv[0] or "")
    return f"[{b.split('_')[0]}]" if b else "[entorno]"


def p(msg):
    print(f"{_pref()} {msg}", flush=True)


def version(dist):
    try:
        from importlib import metadata
        return metadata.version(dist)
    except Exception:
        return None


def versiones_actuales(paquetes=CRITICOS + ACOMPANAN):
    return {k: version(k) for k in paquetes}


def leer_referencia(ruta=REFERENCIA):
    try:
        with open(ruta, encoding="utf-8") as fh:
            j = json.load(fh)
        return j if isinstance(j.get("paquetes"), dict) else None
    except Exception:
        return None


def _escribir(ruta, datos):
    try:
        with open(ruta, "w", encoding="utf-8") as fh:
            json.dump(datos, fh, indent=1, ensure_ascii=False)
        return True
    except Exception as e:
        p(f"(no pude escribir {ruta}: {e})")
        return False


def _carpeta_base():
    raiz = os.environ.get("LOCALAPPDATA") or os.path.join(os.path.expanduser("~"), ".local", "share")
    py = f"py{sys.version_info[0]}{sys.version_info[1]}-{platform.machine().lower() or 'x'}"
    return os.path.join(raiz, "MV13_5P_entorno", py)


def carpeta_paquetes(pinned):
    clave = json.dumps({k: pinned.get(k) for k in sorted(pinned)}, sort_keys=True)
    h = hashlib.sha1(clave.encode()).hexdigest()[:10]
    skl = pinned.get("scikit-learn") or "x"
    return os.path.join(_carpeta_base(), f"sklearn{skl}_{h}")


def _activar(carpeta):
    if carpeta not in sys.path:
        sys.path.insert(0, carpeta)
    pp = os.environ.get("PYTHONPATH", "")
    if carpeta not in pp.split(os.pathsep):
        os.environ["PYTHONPATH"] = carpeta + (os.pathsep + pp if pp else "")
    importlib.invalidate_caches()


def _pip(args, tiempo=1800):
    if importlib.util.find_spec("pip") is None:
        subprocess.call([sys.executable, "-m", "ensurepip", "--upgrade"])
    cmd = [sys.executable, "-m", "pip", "install", "--disable-pip-version-check", "--no-warn-script-location",
           "--no-warn-conflicts", *args]
    try:
        r = subprocess.run(cmd, timeout=tiempo, capture_output=True, text=True, encoding="utf-8", errors="replace")
    except Exception as e:
        p(f"(pip no termino: {e})")
        return 1
    if r.returncode != 0:
        print("\n".join(((r.stdout or "") + (r.stderr or "")).splitlines()[-15:]), flush=True)
    return r.returncode


def _distintos(pinned):
    out = {}
    for k, v in pinned.items():
        if v and version(k) != v:
            out[k] = (v, version(k))
    return out


def _instalar_aparte(pinned, motivo=""):
    carpeta = carpeta_paquetes(pinned)
    listo = os.path.join(carpeta, "_listo_mv13.json")
    if os.path.isfile(listo):
        _activar(carpeta)
        return True
    pedidos = [f"{k}=={v}" if v else k for k, v in pinned.items()]
    for k in ("numpy", "scipy", "pandas", "pyarrow", "joblib", "threadpoolctl") + ACOMPANAN:
        if k not in pinned:
            pedidos.append(k)
    p(f"Igualando paquetes con los del modelo{(' (' + motivo + ')') if motivo else ''}:")
    p("   " + ", ".join(pedidos))
    p(f"   en {carpeta}  (solo para estos scripts; la primera vez tarda 1-3 min)")
    os.makedirs(carpeta, exist_ok=True)
    rc = _pip(["--target", carpeta, "--upgrade", *pedidos])
    if rc != 0:
        p("AVISO: no se pudieron instalar esas versiones (sin internet, proxy, o no existen para Python "
          f"{sys.version_info[0]}.{sys.version_info[1]}). Sigo con las de esta PC: los resultados pueden variar un poco.")
        p("   Solucion: misma version de Python que la PC del entrenamiento, o vuelve a entrenar (03) en esta PC.")
        return False
    _activar(carpeta)
    _escribir(listo, {"paquetes": pinned, "fecha": datetime.now().strftime("%Y-%m-%d %H:%M")})
    p("   Listo.")
    return True


def _faltantes():
    return [pip for mod, pip in BASE if importlib.util.find_spec(mod) is None]


def _instalar_faltantes():
    faltan = _faltantes()
    if not faltan:
        return
    p(f"Faltan paquetes: {', '.join(faltan)} -> instalando (solo esta vez, puede tardar)...")
    rc = _pip(faltan)
    if rc != 0:
        p("Reintentando con --user ...")
        rc = _pip(["--user", *faltan])
    importlib.invalidate_caches()
    siguen = _faltantes()
    if siguen:
        sys.exit(f"{_pref()} No se pudieron instalar: {', '.join(siguen)}. A mano:\n"
                 f'    & "{sys.executable}" -m pip install {" ".join(siguen)}\n'
                 "    (si no hay internet o un proxy lo bloquea, pide ayuda a TI)")


def preparar():
    global _PREPARADO
    if _PREPARADO:
        return
    _PREPARADO = True
    ya = [m for m in ("numpy", "pandas", "sklearn", "scipy") if m in sys.modules]
    ref = leer_referencia()
    if IGUALAR_ENTORNO and ref and not ya:
        pinned = {k: v for k, v in ref["paquetes"].items() if k in CRITICOS and v}
        dif = _distintos(pinned)
        if dif:
            carpeta = carpeta_paquetes(pinned)
            if os.path.isfile(os.path.join(carpeta, "_listo_mv13.json")):
                _activar(carpeta)
                dif = _distintos(pinned)
            if dif:
                txt = ", ".join(f"{k} {v[1] or 'no instalado'} -> {v[0]}" for k, v in dif.items())
                _instalar_aparte(pinned, f"esta PC: {txt}")
    _instalar_faltantes()


def registrar(junto_a=None, motivo="entrenamiento (03)"):
    datos = {"paquetes": versiones_actuales(), "python": platform.python_version(), "pc": platform.node(),
             "sistema": platform.platform(), "fecha": datetime.now().strftime("%Y-%m-%d %H:%M"), "origen": motivo}
    _escribir(REFERENCIA, datos)
    if junto_a:
        _escribir(os.path.splitext(junto_a)[0] + ".entorno.json", datos)
    return datos


def recordar_tabla(ruta):
    global _ULTIMA_TABLA
    _ULTIMA_TABLA = ruta


def reiniciar_con(pinned, motivo, modelo=None):
    if not IGUALAR_ENTORNO:
        p(f"AVISO: {motivo}. IGUALAR_ENTORNO = False en entorno_mv13.py: sigo con los paquetes de esta PC.")
        return False
    if os.environ.get("MV13_REINICIO") == "1":
        p(f"AVISO: {motivo}, aun despues de igualar los paquetes. Sigo con lo que hay.")
        return False
    ref = leer_referencia() or {"paquetes": {}}
    ref["paquetes"].update({k: v for k, v in pinned.items() if v})
    ref.update({"origen": f"detectado al abrir {os.path.basename(modelo) if modelo else 'el modelo'}: {motivo}",
                "fecha": datetime.now().strftime("%Y-%m-%d %H:%M")})
    _escribir(REFERENCIA, ref)
    pin = {k: v for k, v in ref["paquetes"].items() if k in CRITICOS and v}
    for k, v in pinned.items():
        if not v and k not in pin:
            pin[k] = None
    if not _instalar_aparte(pin, motivo):
        return False
    env = dict(os.environ)
    env["MV13_REINICIO"] = "1"
    if _ULTIMA_TABLA:
        env["MV13_TABLA_ELEGIDA"] = _ULTIMA_TABLA
    p("Vuelvo a correr el script con los paquetes del modelo (no tienes que hacer nada)...")
    print("-" * 78, flush=True)
    rc = subprocess.call([sys.executable] + sys.argv, env=env)
    sys.exit(rc)


def _estado():
    ref = leer_referencia()
    act = versiones_actuales()
    usa = act
    pinned = {k: v for k, v in ((ref or {}).get("paquetes") or {}).items() if k in CRITICOS and v}
    carpeta = carpeta_paquetes(pinned) if pinned else None
    if carpeta and os.path.isfile(os.path.join(carpeta, "_listo_mv13.json")) and _distintos(pinned):
        _activar(carpeta)
        usa = versiones_actuales()
    print(f"Python de esta PC: {platform.python_version()} ({sys.executable})")
    if not ref:
        print("No hay entorno_modelo.json junto a los scripts (lo escribe el 03 al entrenar).")
    elif ref.get("pc"):
        print(f"Modelo entrenado en la PC '{ref['pc']}' con Python {ref.get('python', '?')} ({ref.get('fecha', '')})")
    else:
        print(f"Versiones del modelo: {ref.get('origen', '')} ({ref.get('fecha', '')})")
    print(f"{'paquete':<15s}{'esta PC':<12s}{'scripts usan':<14s}{'modelo':<12s}")
    for k in CRITICOS + ACOMPANAN:
        r = pinned.get(k)
        print(f"{k:<15s}{act.get(k) or '-':<12s}{usa.get(k) or '-':<14s}{r or '-':<12s}"
              f"{'' if (not r or r == usa.get(k)) else '<- distinto (se iguala al correr un script)'}")
    if usa is not act:
        print(f"Los scripts usan los paquetes de {carpeta}")
    print(f"Carpeta de paquetes aparte: {_carpeta_base()}")


if __name__ == "__main__":
    if "--registrar" in sys.argv:
        d = registrar(motivo="registrado a mano (python entorno_mv13.py --registrar)")
        print(f"Listo: {REFERENCIA}")
        print(json.dumps(d, indent=1, ensure_ascii=False))
    else:
        _estado()
