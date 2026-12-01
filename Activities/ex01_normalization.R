# Chapter 01 — Normalization implemented by hand (base R)
# Run: Rscript ex01_normalization.R
# Goal: understand what CPM, RPKM, TPM and DESeq2 do under the hood.

# En RNA-seq, los conteos crudos no se pueden comparar directamente por tres problemas:

# Profundidad: una muestra con 20 M de lecturas tiene más conteos que una con 5 M aunque la expresión sea igual.
# Longitud del gen: un gen largo captura más lecturas que uno corto con la misma expresión.
# Composición: si unos pocos genes se disparan en una muestra, "roban" lecturas al resto,
#               y los demás genes parecen bajar aunque no cambien.

# El script simula datos con los tres problemas, implementa a mano los métodos de normalización y mide cuál corrige cada problema.

set.seed(1)

# ---------------------------------------------------------------
# 1. Simulated data with the THREE problems from slide 2
#    - different depth, different gene length, composition
# ---------------------------------------------------------------
n_genes <- 1000
gene_len_kb <- runif(n_genes, 0.5, 10)                  # length in kb
true_expr <- rlnorm(n_genes, meanlog = 3, sdlog = 1)    # "true" level

# runif(n, 0.5, 10) da una longitud aleatoria uniforme entre 0.5 y 10 kb para cada gen.
# rlnorm() genera la expresión "real" de cada gen con una distribución log-normal: 
# la mayoría de genes tienen expresión baja o media y unos pocos muy alta, como en datos reales. 
# meanlog y sdlog son la media y la sd en escala log.

# Esta función imita a la secuenciación:
simulate_sample <- function(depth, expr) {
  p <- expr * gene_len_kb            # long genes capture more reads
  as.vector(rmultinom(1, depth, p / sum(p)))
}

# p <- expr * gene_len_kb: la probabilidad de que una lectura caiga en un gen es proporcional a expresión × longitud (problema 2).
# p / sum(p) convierte eso en probabilidades que suman 1.
# rmultinom(1, depth, prob) reparte depth lecturas entre los 1000 genes según esas probabilidades. 
# Es como lanzar 5 millones de bolas a 1000 cajas de distinto tamaño.
# as.vector() convierte la matriz de 1 columna que devuelve rmultinom en un vector normal.

depths <- c(A1 = 5e6, A2 = 10e6, B1 = 5e6, B2 = 20e6)
expr_B <- true_expr
expr_B[1:5] <- expr_B[1:5] * 200      # composition: 5 huge genes in B
# Cada muestra tiene una profundidad distinta (problema 1). 5e6 es 5 000 000.
# En el grupo B, los genes 1–5 se multiplican ×200 (problema 3). 
# Resultado: en B2 esos 5 genes acaparan el 35 % de todas las lecturas.

counts <- cbind(
  A1 = simulate_sample(depths["A1"], true_expr),
  A2 = simulate_sample(depths["A2"], true_expr),
  B1 = simulate_sample(depths["B1"], expr_B),
  B2 = simulate_sample(depths["B2"], expr_B)
)
rownames(counts) <- paste0("g", 1:n_genes)
# Genes 6..1000 do NOT change between A and B.

# cbind() pega los cuatro vectores como columnas y forma una matriz de 1000 × 4. 
# Lo importante es que los genes 6–1000 no cambian entre A y B. 
# Cualquier diferencia que aparezca en ellos es un artefacto técnico.

# Así lo ves en los datos: el gen g6 tiene 25 600 conteos en A1 pero 16 582 en B1, con la misma profundidad (5 M). 
# Bajó solo porque los genes 1–5 le quitaron lecturas.
# ---------------------------------------------------------------
# 2. Methods of Normalization
# ---------------------------------------------------------------
# CPM (Counts Per Million): corrige profundidad
cpm <- function(x) t(t(x) / colSums(x)) * 1e6

# colSums(x) es el total de lecturas de cada muestra (tamaño de librería).
# El truco t(t(x) / v): R divide una matriz por un vector por filas, reciclando hacia abajo, 
# pero aquí se quiere dividir cada columna por su total. Así que se transpone (las muestras pasan a filas), 
# se divide y se vuelve a transponer. La alternativa equivalente y más legible es sweep(x, 2, colSums(x), "/").
# * 1e6 lo expresa "por millón de lecturas".

# RPKM: corrige profundidad y después longitud
rpkm <- function(x, len_kb) {
  per_million <- colSums(x) / 1e6
  t(t(x) / per_million) / len_kb          # 1st depth, 2nd length
}
# Primero divide por millones de lecturas (como CPM) y luego por la longitud en kb. 
# Aquí sí se puede dividir directamente por len_kb, porque la longitud va por gen (filas) 
# y el reciclado por filas es justo lo que se quiere.

# TPM: corrige longitud y después profundidad
tpm <- function(x, len_kb) {
  rate <- x / len_kb                        # 1st length
  t(t(rate) / colSums(rate)) * 1e6          # 2nd depth
}
# Hace las mismas dos operaciones que RPKM en orden inverso, y esa es la diferencia clave. 
# Como el último paso es "dividir por el total y multiplicar por 1e6", cada muestra suma exactamente 1 000 000. 
# Eso hace que los TPM sean proporciones comparables entre muestras.

# DESeq2: mediana de ratios (corrige profundidad y composición)
deseq_size_factors <- function(x) {
  keep <- rowSums(x == 0) == 0
  log_geo_mean <- rowMeans(log(x[keep, ]))
  apply(x[keep, ], 2, function(col) exp(median(log(col) - log_geo_mean)))
}

#         Paso a paso:

# keep: x == 0 da una matriz TRUE/FALSE y 
        # rowSums(...) == 0 se queda con los genes sin ningún cero, porque log(0) = -Inf rompería la media.
# log_geo_mean: la media de los logs, que es el log de la media geométrica de cada gen entre las muestras. 
        # Funciona como una "muestra de referencia" virtual.
# Para cada muestra (apply(..., 2, ...) recorre columnas), 
        # log(col) - log_geo_mean es el log del ratio muestra/referencia para cada gen.
# median() toma la mediana de esos ratios. 
        # Esta es la clave: los 5 genes disparados son ratios extremos, 
        # pero la mediana los ignora y refleja lo que hace la mayoría de genes.
# exp() deshace el log y da el size factor de la muestra.

CPM  <- cpm(counts)
RPKM <- rpkm(counts, gene_len_kb)
TPM  <- tpm(counts, gene_len_kb)
sf   <- deseq_size_factors(counts)
DESEQ <- t(t(counts) / sf)
# DESEQ <- t(t(counts) / sf) Divide cada columna por su size factor, con el mismo truco de la doble transposición.
        
# ---------------------------------------------------------------
# 3. Checks
# ---------------------------------------------------------------
cat("Per-sample sum of TPM  :", round(colSums(TPM)), "\n")
cat("Per-sample sum of RPKM :", round(colSums(RPKM)), "  <- not constant\n\n")

        # Resultado:
        # TPM :   1e+06   1e+06     1e+06     1e+06
        # RPKM:   189729   189780   209163    209164   <- not constant
        # TPM siempre suma 1 M por diseño. RPKM no, y el total depende de la composición y las longitudes de la muestra, 
        # lo que hace a RPKM menos comparable entre muestras.

# Las dos se dividen por su media para ponerlas en la misma escala y poder compararlas:        
cat("Naive size factors (lib size / mean):\n")
print(round(colSums(counts) / mean(colSums(counts)), 2))
cat("DESeq2 size factors (median of ratios):\n")
print(round(sf / mean(sf), 2))
#                  A1    A2    B1    B2
# Naive          0.50  1.00  0.50  2.00
# DESeq2         0.64  1.28  0.42  1.66
        # El factor naive solo refleja la profundidad (5, 10, 5 y 20 M). 
        # DESeq2 da un factor más bajo a las muestras B, porque detecta que en B la mayoría de genes 
        # recibieron menos lecturas de lo esperado (se las robaron los genes 1–5) y lo compensa.        


# B/A fold change of the genes that do NOT change (should be ~1, log2 ~0)
unchanged <- 6:n_genes
lfc <- function(m) median(log2((rowMeans(m[unchanged, 3:4]) + 1) /
                                (rowMeans(m[unchanged, 1:2]) + 1)))
cat("\nMedian log2FC in unchanged genes (ideal = 0):\n")
cat("  CPM   :", round(lfc(CPM), 3),  "  <- composition bias\n")
cat("  DESeq2:", round(lfc(DESEQ), 3), "\n")
# Toma solo los genes que no cambian.
# rowMeans(m[, 3:4]) es la media del grupo B por gen, y m[, 1:2] la del grupo A.
# log2(B/A) es el log2 fold change. El +1 evita dividir por cero.
# median() resume los 995 genes en un número. Lo ideal es 0, porque estos genes no cambian.
       #  Resultado
       #  CPM   : -0.622   <- composition bias
       #  DESeq2:  0
# Package equivalents (if installed):
# edgeR::cpm(counts)
# dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
# dds <- DESeq2::DESeqDataSetFromMatrix(counts, data.frame(g = c("A","A","B","B")), ~ g)
# DESeq2::sizeFactors(DESeq2::estimateSizeFactors(dds))

       #  Con CPM, los genes que no cambian parecen bajar un 35 % en B (2^−0.622 ≈ 0.65), 
        # lo que daría cientos de falsos positivos. DESeq2 lo corrige y da exactamente 0.

# Las líneas comentadas (edgeR::cpm, calcNormFactors, DESeq2::sizeFactors) muestran cómo se hace lo mismo con los paquetes reales. 
        # edgeR::... llama a la función sin cargar el paquete con library().
        
# ---------------------------------------------------------------
# 4. Feature scaling: z-score vs min-max vs robust
# ---------------------------------------------------------------
# Sección 4: Escalado de variables (z-score, min-max, robusto)
# Esta parte ya no trata de RNA-seq. 
# Es el escalado que se usa antes de PCA, clustering o machine learning.
        
x <- c(rnorm(50, 10, 2), 60)          # one outlier
# 50 valores normales (media 10, sd 2) más un outlier de 60.

# Método	Fórmula	Idea  
# z-score: el outlier infla la media y sobre todo la sd, así que los valores normales 
# también quedan comprimidos (±0.69 cuando deberían ocupar unos ±2).        
zscore <- (x - mean(x)) / sd(x) # z-score	(x - mean) / sd	centra en 0 y pone sd = 1
        
# Min-max: como el máximo es el outlier (60), los 50 valores normales quedan aplastados en 0–0.19 
# y casi no se distinguen entre sí.
minmax <- (x - min(x)) / (max(x) - min(x)) # min-max	(x - min) / (max - min)	lleva todo al rango [0, 1]

# Robusto: la mediana y el IQR apenas notan el outlier, así que los 50 valores conservan su dispersión natural.
robust <- (x - median(x)) / IQR(x) 
        # robusto	(x - median) / IQR	igual que el z-score pero con mediana e IQR, que el outlier no puede mover

cat("\nRange of the 50 normal values after scaling:\n")
cat("  z-score:", round(range(zscore[1:50]), 2), "\n")
cat("  min-max:", round(range(minmax[1:50]), 2), " <- squashed by the outlier\n")
cat("  robust :", round(range(robust[1:50]), 2), "\n")

        # Rango de los 50 valores normales después de escalar:
        # z-score: -0.69  0.69
        # min-max:  0     0.19   <- squashed by the outlier
        # robust : -1.29  1.98

 ### Con outliers, el escalado robusto es la opción más segura.       
     # Resumen
     #  Método	    Profundidad	    Longitud	    Composición	    Uso típico
        # CPM	          ✅	          ❌	            ❌	        filtrado, visualización
        # RPKM	        ✅	          ✅	            ❌	        obsoleto; mejor TPM
        # TPM	          ✅	          ✅	            ❌	        comparar genes dentro de una muestra
        # DESeq2 or TMM	✅	          —	              ✅	        expresión diferencial entre muestras  
# ---------------------------------------------------------------
# YOUR TURN
# 1. Implement a simplified TMM: M = log2 ratio vs sample A1, trim 30% of M
#    and 5% of A, and compute the mean of the remaining M per sample.
# 2. Remove the composition effect (expr_B <- true_expr) and compare
#    CPM and DESeq2 again: do they still differ?
# 3. Plot hist(log2(CPM[,1]+1)) and hist(CPM[,1]): what does the log do?
# ---------------------------------------------------------------

# 1. Implement a simplified TMM: M = log2 ratio vs sample A1, trim 30% of M
#    and 5% of A, and compute the mean of the remaining M per sample.

# Idea: TMM (Trimmed Mean of M-values, de edgeR) compara cada muestra con una de referencia (aquí A1) gen a gen. 
        # Para cada gen calcula dos cosas:

# M = log2 del ratio entre muestra y referencia, con ambas en proporciones. Indica si el gen sube o baja frente a la referencia.
# A = media de log2 de las dos proporciones. Indica si el gen tiene expresión alta o baja.

# Después descarta los extremos: el 30 % de M (15 % por cada lado), que incluye los genes disparados, 
        # y el 5 % de A (genes con expresión muy baja o muy alta, que son poco fiables). 
        # La media de los M restantes es el factor de normalización. 
# Es la misma lógica que la mediana de DESeq2: se ignoran los genes raros y se mira la mayoría.

# Solution A
tmm_factor <- function(x, ref, trim_M = 0.30, trim_A = 0.05) {
  ok <- x > 0 & ref > 0                 # quitar ceros: log2(0) = -Inf
  px <- x[ok] / sum(x)                  # proporciones (corrige profundidad)
  pr <- ref[ok] / sum(ref)
  M <- log2(px / pr)
  A <- 0.5 * log2(px * pr)
  qM <- quantile(M, c(trim_M / 2, 1 - trim_M / 2))   # percentiles 15 y 85
  qA <- quantile(A, c(trim_A / 2, 1 - trim_A / 2))   # percentiles 2.5 y 97.5
  keep <- M >= qM[1] & M <= qM[2] & A >= qA[1] & A <= qA[2]
  2^mean(M[keep])
}
tmm_a <- sapply(colnames(counts), function(s) tmm_factor(counts[, s], counts[, "A1"]))

# quantile(v, c(0.15, 0.85)) da los valores que dejan el 15 % por debajo y el 15 % por encima.
# 2^mean(...) deshace el log2 para obtener el factor en escala normal.
# sapply() es la versión de R base de map: aplica la función a cada muestra y simplifica el resultado a un vector.
### Mi primera versión usaba > y < estrictos y daba NaN para A1. Al comparar A1 consigo misma, 
### todos los M valen 0, el percentil 15 y el 85 también valen 0, y ningún gen cumple M > 0 & M < 0. 
### Con >= y <= se resuelve.

# Solución B: recorte por rangos con map_dbl
rM <- rank(M); rA <- rank(A)
keep <- rM > n * 0.15 & rM <= n * 0.85 & rA > n * 0.025 & rA <= n * 0.975

# rank() ordena los valores (1 = el menor) y se quitan las posiciones extremas. 
# Es más cercano a lo que hace edgeR internamente. 
# La aplico con map_dbl(\(s) ...), que devuelve un vector numérico con nombres.

# Solución C: edgeR, como comprobación con el paquete real
dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM",
                              refColumn = 1, logratioTrim = 0.3,
                              sumTrim = 0.05, doWeighting = FALSE)
dge$samples$norm.factors              

# Uso los mismos parámetros que el ejercicio. 
# doWeighting = FALSE desactiva los pesos que edgeR aplica por defecto, para que sea comparable con tu versión simplificada.

# Resultado: las tres coinciden.
#             A1  A2    B1     B2
# quantile    1   1    0.65  0.649
# rank        1   1    0.65  0.649
# edgeR       1   1    0.65  0.649

# Las muestras B tienen un factor de 0.65, que es justo lo que CPM no veía: 2^−0.622 ≈ 0.65. 
# Si se aplica ese factor (tamaño de librería efectivo = colSums × factor), 
# el log2FC mediano de los genes sin cambio pasa de −0.622 (CPM) a −0.001 (TMM). 
# TMM corrige la composición igual que DESeq2.

# Ejercicio 2: sin efecto de composición
# 2. Remove the composition effect (expr_B <- true_expr) and compare
#    CPM and DESeq2 again: do they still differ?
                
# Solución A: repetir la simulación con expr_B2 <- true_expr
set.seed(1)
expr_B2 <- true_expr
counts2 <- cbind(A1 = simulate_sample(depths["A1"], true_expr), ...,
                 B2 = simulate_sample(depths["B2"], expr_B2))
CPM2   <- cpm(counts2)
DESEQ2 <- t(t(counts2) / deseq_size_factors(counts2))
lfc(CPM2); lfc(DESEQ2)

 # Uso nombres nuevos (counts2, expr_B2) para no sobrescribir los datos originales.

# Solución B: una función con el fold como parámetro y map para ver la transición
compara <- function(fold) { ... }     # simula con genes 1-5 × fold y compara
map(c(sin_composicion = 1, x10 = 10, x200 = 200), compara) |> list_rbind(names_to = "escenario")

      # Resultado 
      # escenario            CPM      DESeq2    sf_naive_B2  sf_deseq_B2
      # sin_composicion      0.000     0.000            2         2.00
      #         x10         -0.035    -0.001            2         1.98
      #        x200         -0.623     0.000            2         1.66

  # ¿Siguen difiriendo? No. Sin composición, CPM y DESeq2 dan lo mismo (log2FC = 0 y el mismo size factor, 2.00). 
  # Si la única diferencia entre muestras es la profundidad, basta con dividir por el tamaño de librería. 
  # Cuanto más fuerte es el efecto de composición (×10, luego ×200), más se equivoca CPM, 
  # mientras que DESeq2 se mantiene en 0.
