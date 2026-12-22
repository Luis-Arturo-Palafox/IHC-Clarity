# MV13_5P Transferible · Cell classification and DAB positivity in IHC (H-DAB) with QuPath + Python

Pipeline for hematoxylin-DAB (H-DAB) immunohistochemistry images of breast cancer tissue microarrays (TMA) that:

1. standardizes the pixel scale of the images and normalizes the color (Macenko) of immune markers,
2. detects nuclei with StarDist in QuPath,
3. classifies every cell as **Tumor**, **Stroma**, **Infiltrating** or **Uncertain** with a model trained on a reference marker, and transfers that model to other markers without drawing ROIs,
4. measures DAB positivity per cell class and exports the counts per image.

Tested with **QuPath 0.7.0** on Windows.

> Script names, parameters, console messages and output column names are in Spanish (e.g. *Tumor / Estroma / Infiltrante / Incierto*).

---

## Contents

| Script | Runs in | What it does |
|---|---|---|
| `000_estandarizar_tamano.py` | Python | Creates `Output_<MARKER>_Ajustada` with every image at the same pixel scale as the reference marker; applies Macenko normalization to immune markers only; prints the stain vectors to paste into the presets of 00 and 06 |
| `00_deteccion_celular_v11.groovy` | QuPath | Nucleus detection with StarDist (dsb2018) and H-DAB color deconvolution according to the marker `PRESET` |
| `1A_Marcar_Artefactos.groovy` | QuPath | (Optional) Marks tissue folds and artifacts as annotations of class "Artefacto" |
| `2A_Eliminar_Celulas_en_Artefactos.groovy` | QuPath | (Optional) Deletes the cells inside the "Artefacto" annotations kept after manual review |
| `01_qupath_extraer_celulas.groovy` | QuPath | Exports per-cell measurements (and a context image) to `export_celulas/` |
| `02_construir_features.py` | Python | Builds cell, neighborhood, nest-architecture and pixel-context features → `tabla_features.parquet` |
| `03_entrenar_modelo.py` | Python | Trains the Tumor / Stroma / Infiltrating model on the annotated training cohort |
| `04_inferir_lote.py` | Python | Applies the model to every image of a feature table → `predicciones/` |
| `04m_aplicar_marcador.py` | Python | Applies the trained model to a **new marker** (feature alignment, quality control without ROIs, self-adaptation) → `predicciones/` |
| `05_qupath_reimportar.groovy` | QuPath | Imports the predictions into QuPath and colors each cell by class |
| `06_positividad_1.groovy` | QuPath | Per-cell DAB positivity by class (immune markers: positive/negative; molecular markers: 0/1+/2+/3+ with automatic calibration against the negative control) |
| `07_exportar_positividad.groovy` | QuPath | Exports the counts per image to `positividad_<MARKER>_por_imagen.csv` |

### Shared Python modules

| Module | Used by | What it does |
|---|---|---|
| `ts_common.py` | 000, 02, 03, 04, 04m | Shared functions: feature definitions, marker catalog, model loading, morphological profiles |
| `entorno_mv13.py` | 02, 03, 04, 04m | Keeps the same package versions on every computer (see *Package versions* below) |
| `vt_transferencia.py` | 04m | Background removal and tumor/stroma verification, used only when the model is transferred to a new marker |

All scripts and modules must be kept **in the same folder**.

---

## Requirements

### QuPath

- QuPath **0.7.0**
- **StarDist** extension for QuPath
- StarDist model **`dsb2018_heavy_augment.pb`**

### Python (3.10 or later)

```
pip install numpy pandas scipy scikit-learn joblib pillow matplotlib pyarrow openpyxl
```

`pyarrow` is required to read and write `tabla_features.parquet`.

### Package versions

`entorno_mv13.py` runs automatically at the start of the Python scripts:

1. it installs any missing package;
2. it reads `entorno_modelo.json` (written next to the scripts by `03_entrenar_modelo.py` every time a model is trained) with the package versions used to train the model;
3. if the computer has different versions of the packages that affect the results (scikit-learn, numpy, scipy, pandas, joblib, threadpoolctl, pyarrow), it installs the model versions in a **separate folder** (`%LOCALAPPDATA%\MV13_5P_entorno\...`) and uses them only for these scripts, without changing the system Python. The first run can take 1–3 minutes.

Manual use (optional):

```
python entorno_mv13.py               # shows the package versions of this computer and of the model
python entorno_mv13.py --registrar   # registers this computer's versions as the reference
```

---

## Setup

1. **StarDist model path** — in `00_deteccion_celular_v11.groovy`:
   ```groovy
   def RUTA_MODELO = 'PON_AQUI_TU_RUTA/dsb2018_heavy_augment.pb'
   ```
   Replace `PON_AQUI_TU_RUTA` ("put your path here") with the folder where you saved the model, using forward slashes
   (for example `C:/QuPath/models/dsb2018_heavy_augment.pb`). If the path does not exist, the script stops with an error message.

2. **Marker** — select the preset in `00_deteccion_celular_v11.groovy`:
   ```groovy
   def PRESET = '<MARKER>'
   ```
   and the marker in `06_positividad_1.groovy`:
   ```groovy
   def MARCADOR = "<MARKER>"
   ```
   Each marker has an entry in `PRESETS` (in 00 and 06) with its type (`inmune` = immune or `molecular`), stain vectors and thresholds. To add a marker, copy an existing entry of the same type and rename it.
   **After running 000 for an immune marker, copy the vectors it prints (`h`, `d`, `bg`) into that marker's preset in both 00 and 06.**

3. **Reference marker** — one marker is used as the reference for pixel scale, hematoxylin color and the classification model. Its name is defined in `000_estandarizar_tamano.py` and `04m_aplicar_marcador.py`; the reference folders must use that same name (`Output_<REFERENCE>_Ajustada`, `Referencia_<REFERENCE>`).

---

## Expected folder structure

```
Project/
├── Output_<REFERENCE>/             original images of the reference (training) marker, never modified
├── Output_<REFERENCE>_Ajustada/    created by 000; the QuPath project of the reference marker goes here
├── Referencia_<REFERENCE>/         1-2 reference images for the hematoxylin color
├── Output_<MARKER>/                original images of any other marker
├── Referencia_<MARKER>/            reference images for the marker's DAB color (immune markers only)
└── Scripts/                        all scripts and modules of this repository
```

- Image names must contain the patient code (`BCnnn`), e.g. `A10_<MARKER>_BC087_10X_1.jpg`, where `A10` is the tissue microarray (TMA) and `10X` the objective.
- Negative-control images must contain `Negativo` or `control_N` in their name.

---

## Usage

### A) Training cohort (reference marker, with annotations)

1. **Standardize the images**
   ```
   python 000_estandarizar_tamano.py --marcador <REFERENCE>
   ```
   Useful options: `--simular` (dry run), `--rehacer` (reprocess everything), `--ancho <pixels>` (fixed reference width).
2. **In QuPath**: create a project inside `Output_<REFERENCE>_Ajustada` and add the images.
3. Draw **Tumor** and **Stroma** annotations (optionally **Infiltrante**) on the training images.
4. Run `00_deteccion_celular_v11.groovy` with `PRESET = '<REFERENCE>'` → *Run for project*.
5. (Optional) `1A_Marcar_Artefactos.groovy` → review the "Artefacto" annotations and delete those that are valid tissue → `2A_Eliminar_Celulas_en_Artefactos.groovy`.
6. `01_qupath_extraer_celulas.groovy` → *Run for project* (writes `export_celulas/` in the project folder).
7. **Features**
   ```
   python 02_construir_features.py --entrada ./export_celulas
   ```
8. **Training**
   ```
   python 03_entrenar_modelo.py --tabla ./tabla_features.parquet
   ```
   Produces the model (`modelo_ts_v10.joblib`), patient-grouped cross-validation and reports.
9. **Prediction**
   ```
   python 04_inferir_lote.py --tabla ./tabla_features.parquet --modelo ./modelo_ts_v10.joblib
   ```
10. `05_qupath_reimportar.groovy` → *Run for project*.
11. `06_positividad_1.groovy` with `MARCADOR = "<REFERENCE>"` → *Run for project*.
12. `07_exportar_positividad.groovy` → *Run for project*.

### B) New marker (transfer of the trained model, no ROIs needed)

1. ```
   python 000_estandarizar_tamano.py --marcador <MARKER>
   ```
   For an immune marker, copy the printed vectors into the marker's preset in 00 and 06.
2. In QuPath: create a project inside `Output_<MARKER>_Ajustada`.
3. `00_deteccion_celular_v11.groovy` with `PRESET = '<MARKER>'`.
4. (Optional) `1A` → review → `2A`.
5. `01_qupath_extraer_celulas.groovy`.
6. ```
   python 02_construir_features.py --entrada ./export_celulas
   ```
7. ```
   python 04m_aplicar_marcador.py --tabla ./tabla_features.parquet
   ```
   It finds the reference model by itself; use `--modelo` to point to a specific one.
8. `05_qupath_reimportar.groovy` → `06_positividad_1.groovy` with `MARCADOR = "<MARKER>"` → `07_exportar_positividad.groovy`.

---

## Main outputs

| Step | File / folder |
|---|---|
| 000 | `Output_<M>_Ajustada/` · `ajuste_tamano_Output_<M>.csv` · `reporte_normalizacion_<M>.csv` · `objetivo_macenko_<M>.json` |
| 01 | `export_celulas/<image>.csv` and `export_celulas/contexto/` |
| 02 | `tabla_features.parquet` · `resumen_para_perfil.zip` |
| 03 | `modelo_ts_v10.joblib`, validation reports and `entorno_modelo.json` |
| 04 / 04m | `predicciones/<image>__pred.csv` · `resumen_cohorte.csv` · `perfiles_por_imagen.csv` |
| 06 | `positividad/` (calibration and thresholds of the marker) |
| 07 | `positividad_<M>_por_imagen.csv` (one row per image) |

---

## Notes

- **Immune markers** (preset type `inmune`) are Macenko-normalized in 000 and scored as positive/negative.
  **Molecular markers** (preset type `molecular`) are **not** normalized; they are graded 0/1+/2+/3+ with automatic calibration against the negative control in 06.
- DAB is **never** used as a feature of the classification model: the class of a cell depends only on its morphology and context.
- If nucleus detection (00) is run again, the cells inside artifacts come back: run 2A again.
- If cell classes are corrected by hand in QuPath after 06, just run 07 again.
