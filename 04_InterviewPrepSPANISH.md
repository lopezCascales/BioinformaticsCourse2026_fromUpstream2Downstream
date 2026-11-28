# 04 · Preparar una entrevista de bioinformática

*Apuntes de estudio basados en el artículo de StemSkills Lab "How to Prepare for a Bioinformatics Interview" (<https://stemskillslab.com/bioinformatics-interview-preparation/>), reescritos y ampliados con preguntas y ejercicios propios. Para el detalle y los ejemplos originales, lee el artículo.*

---

## 1. La idea central: no es una entrevista, son cuatro

| Prueba | Qué evalúan | Cómo prepararla | Fallo típico |
|---|---|---|---|
| **Llamada de cribado sobre el CV** | Que cada línea del CV tenga algo real detrás | Para cada herramienta: qué hiciste, con qué datos, qué parámetros, cómo validaste | Una lista de herramientas que no sabes defender |
| **Prueba de código / manejo de datos** | Leer formatos reales y aguantar entradas rotas | Parsear FASTA/FASTQ/VCF/BED/GFF a mano, con errores plantados | Estudiar puzzles de algoritmos cuando la prueba es de ficheros |
| **Inmersión en un proyecto** | Tu razonamiento: por qué elegiste cada paso | Ensayar en voz alta el *porqué*, no solo el resultado | Inventarse respuestas |
| **Comprobación biológica** | Que tus números tengan sentido físico/biológico | Saber qué significa cada métrica y su umbral | Dar cifras sin interpretarlas |

El artículo usa como marco las **competencias básicas de ISCB** (Mulder et al., 2018, *PLOS Computational Biology*), 16 competencias etiquetadas de la A a la P. Las A y B (biología general y profundidad en un área) pesan mucho en la comprobación biológica.

---

## 2. Llamada sobre el CV

Toda línea del CV es una invitación a tres preguntas de seguimiento:

1. **¿De dónde salieron los datos?** (qué diana, qué estructura, qué versión de genoma, qué accesión)
2. **¿Cómo configuraste el método?** (parámetros clave y por qué)
3. **¿Cómo sabes que el resultado significa algo?** (controles, validación, comparación con lo conocido)

El artículo lo ilustra con un docking con AutoDock Vina (¿qué diana?, ¿cómo definiste la caja de búsqueda?, ¿qué te dice la puntuación?).

**Practica con tu CV.** Para POKEMONeHub o cualquier análisis de RNA-seq, contesta por escrito:

- ¿Qué versión de la anotación usaste y por qué importa?
- ¿Qué fondo (*universe*) usaste en el enriquecimiento y qué pasa si eliges el genoma completo?
- ¿Cómo corregiste por pruebas múltiples?
- ¿Cómo comprobarías que un resultado no es un artefacto?

Si una herramienta solo la usaste una vez, dilo así: "la usé en un proyecto para X; sé lo que hace y cómo leer su salida, pero no la he afinado a fondo".

---

## 3. La prueba de código: formatos

Más que algoritmos, suelen pedir **leer ficheros reales y no romperse con los defectuosos**.

| Formato | Contenido | Comprobación rápida |
|---|---|---|
| **FASTA** | `>cabecera` + secuencia (puede ir en varias líneas) | ¿Hay secuencia antes del primer `>`? ¿Registros vacíos? |
| **FASTQ** | 4 líneas: `@id`, secuencia, `+`, calidades | `len(seq) == len(qual)`; nº de líneas múltiplo de 4; codificación Phred+33 |
| **VCF** | Variantes: CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO… | ALT multialélico separado por comas; POS es 1-based |
| **GFF/GTF** | Anotación de features | **1-based, cerrado** `[start, end]` |
| **BED** | Intervalos | **0-based, semiabierto** `[start, end)` |
| **SAM/BAM** | Alineamientos | FLAG, CIGAR, MAPQ; POS 1-based en SAM |

> **La trampa clásica:** BED `start` = GFF `start − 1`; el `end` es igual. Un SNV en la posición 100 es `99  100` en BED.

Referencias: las especificaciones de **hts-specs** (SAM/BAM, VCF) y **Cock et al. (2010)** sobre las variantes de FASTQ. Biopython es lo habitual, pero **pregunta antes si puedes usar librerías**; sabe hacerlo también sin ellas.

---

## 4. Ejemplo resuelto: GC por registro en un FASTA

El artículo puntúa la misma tarea en cuatro niveles. En resumen:

| Nivel | Qué hace |
|---|---|
| Suspenso | Asume una línea por secuencia; se rompe con la primera irregularidad |
| Aprobado justo | Funciona con el fichero de ejemplo, no con otros |
| Aprobado | Maneja líneas partidas y minúsculas |
| **El que consigue la oferta** | Además: líneas vacías, N/ambigüedades, registros vacíos, cabecera ausente; informa los problemas por stderr y **explica sus decisiones** (p. ej. si las N cuentan en el denominador) |

→ Implementación propia en `ejercicios/04_interview/ex1_gc_fasta.py` y `.R`, con un FASTA roto en `data/`.

---

## 5. La inmersión en un proyecto

- Ensaya **el razonamiento**, no la lista de resultados: ¿por qué este método y no otro?, ¿qué alternativa descartaste?
- **No te marques un farol.** Un buen "no lo sé" tiene tres partes: lo reconoces, dices qué sí sabes de lo que te rodea y cómo lo averiguarías.
  - ❌ "Eso no pasaría en mis datos."
  - ✅ "No lo comprobé. Esperaría que afectara a X; lo miraría haciendo Y."
- El artículo cita las "Ten simple rules" de *PLOS Computational Biology* para charlas académicas, en particular la regla sobre el turno de preguntas.
- Para perfiles de inmunoinformática menciona: antigenicidad, alergenicidad y toxicidad de epítopos; diseño de vacunas multiepítopo; predicción y validación de estructura.

---

## 6. La comprobación biológica: números con significado

Cada cifra que digas debe venir con su interpretación:

| Número | Qué significa / referencia |
|---|---|
| **RMSD** (Å) | Desviación entre estructuras; < 2 Å suele considerarse buena coincidencia |
| **Puntuación de docking** (kcal/mol) | Energía de unión estimada; más negativa = más favorable, pero no es una afinidad medida |
| **pI frente al pH del tampón** | Si pH ≈ pI la proteína tiene carga neta ~0 y tiende a precipitar |
| **Índice de inestabilidad** (ProtParam) | > 40 → predicha inestable |
| **Confianza por residuo** (pLDDT en AlphaFold) | Valores bajos en linkers son esperables (regiones flexibles), no un fallo |

**Añadidos para RNA-seq y genómica** (lo que te pueden preguntar a ti):

| Número | Interpretación |
|---|---|
| **Phred Q30** | 1 error cada 1000 bases |
| **% de lecturas alineadas** | ~70–90 % es habitual en RNA-seq; mucho menos sugiere contaminación o genoma equivocado |
| **Ti/Tv** | ~2,0–2,1 en genoma completo humano, ~3 en exoma; mucho menor → falsos positivos |
| **log2FC = 1** | El doble de expresión |
| **padj / FDR 0,05** | Se espera que ~5 % de los genes declarados significativos sean falsos positivos |
| **PC1 explica 60 %** | ¿Es la condición biológica o un lote? Colorea por ambos |

---

## 7. Qué practicar (en este orden)

1. **Tus propios proyectos, en voz alta.**
2. **Parsear entradas rotas a propósito.**
3. **El vocabulario del puesto concreto** (lee la oferta y los papers del grupo).

Recursos que menciona: **Rosalind**, **EMBL-EBI Training** y las certificaciones gratuitas de StemSkills.

---

## 8. Cómo se suele perder la entrevista

- Una lista de herramientas sin nada detrás.
- Preparar algoritmos cuando la prueba era de ficheros.
- Contestar "eso no pasaría" ante una entrada rota.
- Dar números sin significado biológico.
- Marcarse faroles.
- Tratar el "¿tienes preguntas?" como un trámite.

---

## 9. Banco de preguntas para practicar (propias)

**Formatos y código**
1. ¿Qué diferencia hay entre BED y GFF en coordenadas? Convierte `chr1:1000-2000` de GFF a BED.
2. ¿Cómo comprobarías que un FASTQ no está truncado?
3. Un VCF tiene `ALT = C,G`. ¿Cómo lo procesas?
4. ¿Qué significan los FLAG 4 y 16 en SAM?

**RNA-seq (capítulos 01 y 03)**

5. ¿Por qué no se pasan TPM a DESeq2?
6. Explica el método *median of ratios* en tres frases.
7. Tu PCA separa las muestras por fecha de extracción, no por tratamiento. ¿Qué haces?
8. Tienes 5 estudios públicos con el estadio tumoral escrito de 5 formas. ¿Cómo los unificas?

**Estadística**

9. Diferencia entre p-valor y FDR.
10. ¿Por qué binomial negativa y no Poisson para conteos de RNA-seq?

**Sobre ti**

11. Cuéntame un análisis que salió mal y qué aprendiste.
12. ¿Qué harías si un colaborador del wet-lab te pide "un análisis rápido" para mañana?

**Preguntas para hacer tú al entrevistador**

- ¿Qué proporción del tiempo es análisis propio frente a soporte a otros grupos?
- ¿Cómo se gestionan los metadatos y los datos crudos (LIMS, almacenamiento, HPC)?
- ¿Cómo se decide la autoría en los proyectos de colaboración?

---

## 📝 Ejercicios — `ejercicios/04_interview/`

| Script | Qué practica | Errores plantados en `data/` |
|---|---|---|
| `ex1_gc_fasta` | Parsear FASTA y calcular GC | Líneas partidas, minúsculas, N, registro vacío, secuencia sin cabecera |
| `ex2_fastq_qc` | Validar FASTQ y decodificar Phred+33 | Calidad más corta que la secuencia, registro truncado |
| `ex3_coordenadas` | Convertir BED ↔ GFF | — (comprueba que las dos anotaciones coinciden) |
| `ex4_vcf` | SNV/indel, multialélicos, Ti/Tv, FILTER | Variante `LowQual`, ALT multialélico |

Todos tienen versión `.py` (sin dependencias) y `.R` (R base). Ejecutar desde la carpeta `04_interview/`:

```bash
python ex1_gc_fasta.py data/broken.fasta
Rscript ex1_gc_fasta.R data/no_header.fasta   # debe fallar con un mensaje claro
```
