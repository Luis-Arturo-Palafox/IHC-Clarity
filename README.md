# MV13_5P Transferible · Clasificación celular y positividad en IHC (H-DAB) con QuPath + Python

Pipeline para imágenes de inmunohistoquímica (hematoxilina-DAB) de cáncer de mama que:

1. estandariza la escala de las imágenes y normaliza el color (Macenko) de los marcadores inmunes,
2. detecta núcleos con StarDist en QuPath,
3. clasifica cada célula como **Tumor**, **Estroma**, **Infiltrante** o **Incierto** con un modelo entrenado en CD16 (y lo transfiere a marcadores nuevos sin dibujar ROIs),
4. mide la positividad DAB por clase celular y exporta los conteos por imagen.

Probado con **QuPath 0.7.0** en Windows.

---

## Contenido

| Script | Dónde se corre | Qué hace |
|---|---|---|
| `000_estandarizar_tamano.py` | Python | Crea `Output_<MARCADOR>_Ajustada` con todas las imágenes a la misma escala de píxel que CD16; normaliza con Macenko solo los marcadores inmunes; imprime los vectores de tinción para los presets del 00 y del 06 |
| `00_deteccion_celular_v11.groovy` | QuPath | Detección de núcleos con StarDist (dsb2018) y deconvolución H-DAB según el `PRESET` del marcador |
| `1A_Marcar_Artefactos.groovy` | QuPath | (Opcional) Marca pliegues y artefactos de tejido como anotaciones de clase "Artefacto" |
| `2A_Eliminar_Celulas_en_Artefactos.groovy` | QuPath | (Opcional) Borra las células dentro de las anotaciones "Artefacto" que dejaste tras revisarlas |
| `01_qupath_extraer_celulas.groovy` | QuPath | Exporta las medidas de cada célula (y la imagen de contexto) a `export_celulas/` |
| `02_construir_features.py` | Python | Construye las variables de célula, vecindario, arquitectura de nido y píxel → `tabla_features.parquet` |
| `03_entrenar_modelo.py` | Python | Entrena el modelo Tumor/Estroma/Infiltrante (solo para la cohorte de entrenamiento, CD16) |
| `04_inferir_lote.py` | Python | Aplica el modelo a todas las imágenes de una tabla → `predicciones/` |
| `04m_aplicar_marcador.py` | Python | Aplica el modelo de CD16 a un **marcador nuevo** (alineación, control de calidad, autoadaptación) → `predicciones/` |
| `05_qupath_reimportar.groovy` | QuPath | Importa las predicciones a QuPath y colorea cada célula por su clase |
| `06_positividad_1.groovy` | QuPath | Positividad DAB por célula y por clase (inmunes: positiva/negativa; moleculares: 0/1+/2+/3+ con calibración por control negativo) |
| `07_exportar_positividad.groovy` | QuPath | Exporta los conteos por imagen a `positividad_<MARCADOR>_por_imagen.csv` |

---

## Requisitos

### QuPath

- QuPath **0.7.0**
- Extensión **StarDist** para QuPath
- Modelo StarDist **`dsb2018_heavy_augment.pb`**

### Python (3.10 o superior)

```
pip install numpy pandas scipy scikit-learn joblib pillow matplotlib pyarrow
```

(`pyarrow` es necesario para leer y escribir `tabla_features.parquet`.)

### Módulos auxiliares (no incluidos en esta carpeta)

Los scripts de Python importan módulos comunes del pipeline que deben estar **en la misma carpeta** que los scripts:

- `ts_common.py` — funciones y catálogo de marcadores compartidos (lo usan 000, 02, 03, 04 y 04m)
- `entorno_mv13.py` — fija las versiones de los paquetes (lo usan 02, 03, 04 y 04m)
- `vt_transferencia.py` — verificación de la transferencia (lo usa 04m)

---

## Configuración antes de empezar

1. **Ruta del modelo StarDist** — en `00_deteccion_celular_v11.groovy`, línea:
   ```groovy
   def RUTA_MODELO = 'PON_AQUI_TU_RUTA/dsb2018_heavy_augment.pb'
   ```
   cambia `PON_AQUI_TU_RUTA` por la carpeta donde guardaste el modelo, con barras `/`
   (por ejemplo `C:/QuPath/modelos/dsb2018_heavy_augment.pb`). Si la ruta no existe, el script se detiene con un mensaje.

2. **Marcador** — en `00_deteccion_celular_v11.groovy` elige el preset:
   ```groovy
   def PRESET = 'CD16'
   ```
   y en `06_positividad_1.groovy`:
   ```groovy
   def MARCADOR = "CD16"
   ```
   Cada marcador tiene su entrada en `PRESETS` (00 y 06) con su tipo (`inmune` o `molecular`), sus vectores de tinción y sus umbrales.
   **Después de correr el 000 de un marcador inmune, copia los vectores que imprime (`h`, `d`, `bg`) en el preset de ese marcador en el 00 y en el 06.**

---

## Estructura de carpetas esperada

```
Proyecto/
├── Output_CD16/                 imágenes originales de CD16 (no se modifican)
├── Output_CD16_Ajustada/        las crea el 000; aquí va el proyecto de QuPath de CD16
├── Referencia_CD16/             1-2 imágenes de referencia de color (hematoxilina)
├── Output_<MARCADOR>/           imágenes originales del marcador nuevo
├── Referencia_<MARCADOR>/       imágenes de referencia de la DAB del marcador (solo inmunes)
└── Scripts/                     estos scripts + ts_common.py, entorno_mv13.py, vt_transferencia.py
```

- Los nombres de las imágenes deben contener el código de paciente (`BCnnn`), por ejemplo `A10_CD16_BC087_10X_1.jpg`.
- Las imágenes de control negativo llevan `Negativo` o `control_N` en el nombre.

---

## Uso

### A) Cohorte de entrenamiento (CD16)

1. **Estandarizar las imágenes**
   ```
   python 000_estandarizar_tamano.py --marcador CD16
   ```
   Opciones útiles: `--simular` (solo muestra qué haría), `--rehacer` (vuelve a procesar todo), `--ancho 2592` (fija el ancho de referencia).

2. **En QuPath**: crea un proyecto dentro de `Output_CD16_Ajustada` y agrega las imágenes.
3. Dibuja anotaciones **Tumor** y **Stroma** (y, si quieres, **Infiltrante**) en las imágenes de entrenamiento.
4. `00_deteccion_celular_v11.groovy` con `PRESET = 'CD16'` → *Run for project*.
5. (Opcional) `1A_Marcar_Artefactos.groovy` → revisa las anotaciones "Artefacto" y borra las que sean tejido válido → `2A_Eliminar_Celulas_en_Artefactos.groovy`.
6. `01_qupath_extraer_celulas.groovy` → *Run for project* (escribe `export_celulas/` en la carpeta del proyecto).
7. **Variables**:
   ```
   python 02_construir_features.py --entrada ./export_celulas
   ```
8. **Entrenamiento**:
   ```
   python 03_entrenar_modelo.py --tabla ./tabla_features.parquet
   ```
   Genera el modelo (`modelo_ts_v10.joblib`), la validación cruzada por paciente y los reportes.
9. **Predicción**:
   ```
   python 04_inferir_lote.py --tabla ./tabla_features.parquet --modelo ./modelo_ts_v10.joblib
   ```
10. `05_qupath_reimportar.groovy` → *Run for project*.
11. `06_positividad_1.groovy` con `MARCADOR = "CD16"` → *Run for project*.
12. `07_exportar_positividad.groovy` → *Run for project*.

### B) Marcador nuevo (transferencia del modelo de CD16, sin dibujar ROIs)

1. ```
   python 000_estandarizar_tamano.py --marcador <MARCADOR>
   ```
   (para un marcador inmune, copia los vectores que imprime en el preset del 00 y del 06).
2. En QuPath: proyecto dentro de `Output_<MARCADOR>_Ajustada`.
3. `00_deteccion_celular_v11.groovy` con `PRESET = '<MARCADOR>'`.
4. (Opcional) `1A` → revisión → `2A`.
5. `01_qupath_extraer_celulas.groovy`.
6. ```
   python 02_construir_features.py --entrada ./export_celulas
   ```
7. ```
   python 04m_aplicar_marcador.py --tabla ./tabla_features.parquet
   ```
   Busca solo el modelo de CD16; con `--modelo` puedes indicar uno en particular.
8. `05_qupath_reimportar.groovy` → `06_positividad_1.groovy` con `MARCADOR = "<MARCADOR>"` → `07_exportar_positividad.groovy`.

---

## Salidas principales

| Paso | Archivo / carpeta |
|---|---|
| 000 | `Output_<M>_Ajustada/` · `ajuste_tamano_Output_<M>.csv` · `reporte_normalizacion_<M>.csv` · `objetivo_macenko_<M>.json` |
| 01 | `export_celulas/<imagen>.csv` y `export_celulas/contexto/` |
| 02 | `tabla_features.parquet` · `resumen_para_perfil.zip` |
| 03 | `modelo_ts_v10.joblib` y reportes de validación |
| 04 / 04m | `predicciones/<imagen>__pred.csv` · `resumen_cohorte.csv` · `perfiles_por_imagen.csv` |
| 06 | `positividad/` (calibración y umbrales del marcador) |
| 07 | `positividad_<M>_por_imagen.csv` (una fila por imagen) |

---

## Notas

- **Marcadores inmunes** (CD16, CD56, CD8, FoxP3…): se normalizan con Macenko en el 000 y se clasifican como positiva/negativa.
  **Marcadores moleculares** (MICA, PODN…): **no** se normalizan; se gradúan 0/1+/2+/3+ con calibración automática a partir del control negativo en el 06.
- La DAB **nunca** se usa como variable del modelo de clasificación: la clase de la célula depende solo de su morfología y su contexto.
- Si vuelves a correr la detección (00), las células dentro de los artefactos reaparecen: corre otra vez el 2A.
- Si corriges clases a mano en QuPath después del 06, basta con volver a correr el 07.
