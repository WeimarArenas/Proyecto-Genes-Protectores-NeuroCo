# Proyecto Genes Protectores — NeuroCo

Análisis de transcriptómica de **núcleos individuales (snRNA-seq)** de tejido cerebral de pacientes con **enfermedad de Alzheimer (AD)** y controles, con el objetivo de identificar **genes protectores** y los tipos celulares en los que actúan.

Todo el trabajo está documentado, paso a paso, en el notebook [`procesamiento.ipynb`](procesamiento.ipynb).

---

## Estado del proyecto

| Etapa | Estado |
|---|---|
| Carga de los datos y construcción del objeto `AnnData` | Hecho |
| Control de calidad y filtrado de células | Hecho |
| Normalización | Hecho |
| UMAP por tipo celular, condición, paciente y lote | Hecho |
| Corrección de efecto de lote (Harmony) | Hecho |
| Análisis diferencial AD vs. control | Pendiente |
| Scores de genes y modelo de clasificación | Pendiente (ver [Trabajo futuro](#trabajo-futuro)) |

---

## Los datos

Conjunto de snRNA-seq en formato 10x (`archivos_genes/`, prefijo `adsn_`):

| Archivo | Contenido |
|---|---|
| `adsn_matrix.mtx.gz` | Matriz de conteos (genes × células) |
| `adsn_barcodes.tsv.gz` | Identificadores de las células |
| `adsn_features.tsv.gz` | Nombres de los genes |
| `adsn_metadata.txt` | Paciente, sexo, lote, tipo celular, condición |

- **Tamaño original:** 13.214 células × 10.850 genes.
- **Pacientes:** AD1–AD6 (Alzheimer) y Ct1–Ct6 (control), más células sin paciente asignado.
- **Lotes:** 6 lotes de dos pacientes cada uno (AD1_AD2, AD3_AD4, AD5_AD6, Ct1_Ct2, Ct3_Ct4, Ct5_Ct6).
- **Nota técnica:** `adsn_features.tsv.gz` solo tiene una columna, por lo que `sc.read_10x_mtx` falla. Los archivos se cargan por separado y se arma el objeto `AnnData` a mano.

---

## Lo que ya se ha hecho

### 1. Carga y limpieza de columnas
Se construyó el `AnnData` (células × genes) uniendo la metadata. Se eliminaron los *scores* del estudio original y las columnas redundantes de Seurat (`nCount_RNA`, `nFeature_RNA`, `pctMT`), que se recalculan con scanpy.

### 2. Control de calidad
Umbrales basados en la literatura (doi [10.1186/s13024-022-00517-z](https://doi.org/10.1186/s13024-022-00517-z)):

| Filtro | Células restantes |
|---|---|
| Mínimo 200 genes por célula y 3 células por gen | 13.214 (el dataset ya venía filtrado) |
| ARN mitocondrial < 5 % | 13.096 |
| Descartar el 2 % superior en número de genes | 12.830 |
| Descartar el 2 % superior en conteos totales | 12.573 |
| Eliminar *doublets* (371) y no identificadas (882) | **11.320** |

Se compararon scatter plots y violines antes y después de la limpieza, por paciente y por tipo celular.

### 3. Normalización
`normalize_total` (10.000 conteos por célula) y `log1p`. Se guarda `adata.raw` con todos los genes para el análisis posterior.

### 4. UMAP
Genes de alta variabilidad → `regress_out` de conteos totales y % mitocondrial → `scale` → PCA → vecinos (20 PCs, 10 vecinos) → UMAP.

Tipos celulares presentes: oligodendrocitos (7.351), astrocitos (1.860), OPC (1.041), neuronas (527), microglía (443) y endotelio (98).

### 5. Detección y corrección del efecto de lote
Los UMAP iniciales mostraron que las células de un mismo tipo se separaban según el **lote** y el **paciente**, y no solo según su tipo celular. Además, **cada lote contiene solo pacientes AD o solo controles**, así que lote y condición están confundidos.

Se aplicó **Harmony** sobre el PCA, tras recalcular los genes variables por lote (`batch_key='batch'`, 2000 genes).

| Antes de corregir | Después de corregir |
|---|---|
| ![UMAP por lote, antes](figuras/umap_antes_lote.png) | ![UMAP por lote, después](figuras/umap_despues_lote.png) |
| ![UMAP por tipo celular, antes](figuras/umap_antes_tipo_celular.png) | ![UMAP por tipo celular, después](figuras/umap_despues_tipo_celular.png) |
| ![UMAP por condición, antes](figuras/umap_antes_condicion.png) | ![UMAP por condición, después](figuras/umap_despues_condicion.png) |

**Resultados cuantitativos.** Fracción de los vecinos de cada célula que pertenecen a su mismo lote (más baja y más cercana al azar = mejor mezcla):

| Tipo celular | Antes | Después | Esperado al azar |
|---|---|---|---|
| Oligodendrocitos | 0,755 | 0,304 | 0,210 |
| Astrocitos | 0,629 | 0,338 | 0,268 |
| Microglía | 0,657 | 0,270 | 0,208 |
| Neuronas | 0,514 | 0,315 | 0,219 |
| OPC | 0,491 | 0,307 | 0,296 |
| Endotelio | 0,389 | 0,201 | 0,250 |

- Los lotes quedan mezclados cerca del azar en todos los tipos celulares.
- La identidad celular se conserva: la fracción de vecinos del mismo tipo celular pasa de 0,987 a 0,953.
- En los oligodendrocitos persiste una prolongación enriquecida en células de AD (pacientes AD1 y AD2). Podría ser un estado celular asociado a la enfermedad, pero no se puede descartar un efecto técnico residual.

> **Precaución:** como lote y condición están confundidos, Harmony también puede haber eliminado parte de la diferencia real entre AD y control. Estos resultados sirven para explorar, no para concluir.

---

## Trabajo futuro

### Análisis diferencial
- Comparar AD frente a control **por tipo celular**.
- Preferir *pseudobulk* por paciente (sumar las células de cada paciente y tipo celular), usando `adata_bc.raw`. Las células de un mismo paciente no son réplicas independientes, y tratarlas así genera falsos positivos.

### Scores de genes y clasificación
La idea es calcular *scores* (por ejemplo, de conjuntos de genes protectores) y usarlos en un modelo que clasifique AD frente a control. Con los datos actuales esto **no daría una clasificación real** sin un diseño cuidadoso, por tres razones:

1. **Solo hay 12 pacientes.** Un modelo entrenado a nivel de célula aprende a reconocer pacientes, no la enfermedad. Si las células se reparten al azar entre entrenamiento y prueba, las de un mismo paciente quedan en ambos lados (fuga de datos) y la precisión sale inflada.
2. **Lote y condición están confundidos.** Un modelo puede acertar aprendiendo el lote (ruido técnico) y no la biología. Además, Harmony debe ajustarse solo con los datos de entrenamiento.
3. **Los scores y la selección de genes no deben ver las etiquetas de prueba.** Todo paso que use la etiqueta debe hacerse dentro de cada partición de entrenamiento.

**Plan propuesto para hacerlo bien:**
- Unidad de análisis: el **paciente** (pseudobulk) o la célula con validación agrupada por paciente.
- Validación *leave-one-patient-out* o validación cruzada agrupada por paciente.
- Modelos simples y regularizados (regresión logística) con pocos scores.
- **Línea base de lote:** un clasificador que use solo el lote. Si acierta tanto como el modelo real, el resultado no es biológico.
- **Validación externa** en un dataset independiente de otros pacientes.

Con estos datos lo realista es obtener **biomarcadores candidatos** y una estimación honesta, aunque incierta, de la separación entre grupos; un clasificador diagnóstico fiable requiere más pacientes y validación externa.

---

## Cómo ejecutarlo

```bash
git clone https://github.com/WeimarArenas/Proyecto-Genes-Protectores-NeuroCo.git
cd Proyecto-Genes-Protectores-NeuroCo
python -m venv .venv
.venv\Scripts\activate          # en Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
jupyter notebook procesamiento.ipynb
```

Las rutas de los datos son relativas (`archivos_genes/`), por lo que el notebook debe abrirse desde la carpeta del repositorio.

> `harmonypy` está fijado en la versión `0.0.10`: las versiones 2.x requieren compilar C++ en Windows.

---

## Estructura del repositorio

```
├── archivos_genes/        # Datos de snRNA-seq (matriz, barcodes, genes, metadata)
├── figuras/               # UMAP antes y después de la corrección de lote
├── procesamiento.ipynb    # Notebook con todo el procesamiento y análisis
├── requirements.txt       # Dependencias
└── README.md
```

## Herramientas
Python · [scanpy](https://scanpy.readthedocs.io) · [anndata](https://anndata.readthedocs.io) · [Harmony](https://github.com/slowkow/harmonypy) · UMAP · pandas · matplotlib
