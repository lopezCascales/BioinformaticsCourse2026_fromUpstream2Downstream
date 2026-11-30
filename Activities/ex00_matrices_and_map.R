# Chapter 00 — Matrices and functional programming (R)
# Run: Rscript ex00_matrices_and_map.R
# Requires: purrr (install.packages("purrr"))

set.seed(42)
library(purrr)
# set.seed(42)	Fija la semilla aleatoria para que los "números al azar" salgan siempre iguales y el análisis sea reproducible.
# Set the random seed so that the ‘random numbers’ are always the same and the analysis is reproducible.
# library(purrr)	Carga purrr (tidyverse), que trae map() y sus variantes.
# ---------------------------------------------------------------
# 1. A gene x sample matrix (as in RNA-seq)
# ---------------------------------------------------------------
n_genes <- 500
n_samples <- 8
group <- rep(c("ctrl", "treat"), each = 4)

counts <- matrix(rnbinom(n_genes * n_samples, mu = 100, size = 5),
                 nrow = n_genes,
                 dimnames = list(paste0("gene", 1:n_genes),
                                 paste0("S", 1:n_samples)))
# rnbinom(n_genes * n_samples, mu = 100, size = 5): Genera n números de una binomial negativa con media 100 y dispersión size = 5. 
# Es la distribución que se usa para conteos de RNA-seq (la usan DESeq2 y edgeR).
# matrix(..., nrow = n_genes, dimnames = ...) Coloca esos 4000 números en una matriz de 
# 500 genes × 8 muestras y le pone nombres a filas y columnas.
# paste0("gene", 1:n_genes)	Pega texto sin separador: "gene1", "gene2", ….

# 50 genes "respond" to treatment (x4)
counts[1:50, group == "treat"] <- counts[1:50, group == "treat"] * 4
# counts[1:50, group == "treat"] * 4	group == "treat" es un vector lógico (F F F F T T T T). 
# Selecciona los genes 1–50 en las muestras tratadas y multiplica su expresión por 4. 
# Esos son los "genes respondedores".

cat("Dimensions:", dim(counts), "\n")
# cat() / dim()	dim() devuelve 500 8 y cat() lo imprime sin formato.
# ---------------------------------------------------------------
# 2. for loop vs purrr::map()
# ---------------------------------------------------------------
summarise_sample <- function(x) {
  c(lib_size = sum(x), detected = sum(x > 0), median = median(x))
}

# summarise_sample <- function(x)	Define tu propia función. Recibe el vector de conteos de una muestra y devuelve un vector con nombre.
# sum(x)	Tamaño de librería, es decir, el total de lecturas de la muestra.
# sum(x > 0)	x > 0 da TRUE/FALSE y sum() cuenta los TRUE, así que da el número de genes detectados.
# median(x)	Mediana de los conteos.

# a) loop style
res_loop <- list()
for (i in seq_len(ncol(counts))) {
  res_loop[[i]] <- summarise_sample(counts[, i])
}

# seq_len(ncol(counts))	1:8, pero seguro: si la matriz tuviera 0 columnas devuelve un vector vacío, mientras que 1:0 daría 1 0.
# identical(unname(res_loop), res_map)	Comprueba que los dos objetos son exactamente iguales. unname() quita nombres para comparar solo el contenido.

# b) functional style
samples <- colnames(counts)
res_map <- map(samples, ~ summarise_sample(counts[, .x])) # map(samples, ~ f(.x))	Aplica la función a cada elemento y devuelve una lista.

# res_map <- vector("list", length(samples))
# for (i in seq_along(samples)) {
#   res_map[[i]] <- summarise_sample(counts[, samples[i]])
# }
# Si samples es un vector de caracteres sin nombres, la lista resultante tampoco tendrá nombres. 
# Para que cada elemento lleve el nombre de su muestra, usa set_names() antes:
# res_map <- samples |> set_names() |> map(~ summarise_sample(counts[, .x]))

stopifnot(identical(unname(res_loop), res_map)) # stopifnot()	Detiene el script con error si la condición es FALSE. Sirve como comprobación automática.

cat("Loop and map() give the same result \n")

# map_dfr returns a data frame directly
library(dplyr)
qc_table <- map_dfr(set_names(samples), ~ as.list(summarise_sample(counts[, .x])),
                    .id = "sample")
print(qc_table)

# set_names(samples)	Convierte c("S1",…) en un vector con nombres (S1 = "S1", …), y así el resultado hereda esos nombres.
# as.list()	Convierte el vector con nombre en una lista. map_dfr necesita eso para crear columnas.
# map_dfr(..., .id = "sample")	Aplica la función, une los resultados como filas de un data frame y añade una columna sample con los nombres.

# alternativa sin dplyr
qc_table <- map(set_names(samples), ~ as.data.frame(as.list(summarise_sample(counts[, .x])))) |>
  list_rbind(names_to = "sample")
print(qc_table)

print(qc_table)
###   sample lib_size detected median
### 1     S1    48956      500   90.0
### 2     S2    49505      500   93.5
### 3     S3    49225      500   92.0
### 4     S4    48417      500   90.0
### 5     S5    67599      500  104.5
### 6     S6    63903      500   98.5
### 7     S7    64120      500  101.0
### 8     S8    64088      500   99.0

# ---------------------------------------------------------------
# 3. PCA = linear algebra on the matrix
# ---------------------------------------------------------------
logc <- log2(counts + 1)
pca <- prcomp(t(logc), scale. = FALSE)   # samples in rows
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
cat("Variance explained PC1/PC2:", var_expl[1:2], "%\n")
print(data.frame(sample = samples, group, PC1 = round(pca$x[, 1], 2)))
###    sample group    PC1
### S1     S1  ctrl  -9.22
### S2     S2  ctrl  -7.91
### S3     S3  ctrl -10.17
### S4     S4  ctrl  -9.39
### S5     S5 treat   9.90
### S6     S6 treat   9.05
### S7     S7 treat   8.89
### S8     S8 treat   8.85

# log2(counts + 1)	Transforma a escala logarítmica. El +1 evita log(0) = -Inf. 
# Comprime los genes muy expresados para que no dominen el PCA.
# t(logc)	Transpone la matriz. prcomp espera observaciones en filas, aquí las muestras, y variables en columnas, aquí los genes.
# prcomp(..., scale. = FALSE)	Calcula el PCA: centra cada gen (le resta su media) y busca las direcciones de máxima varianza. 
# Con scale. = FALSE no divide por la sd, así que los genes más variables pesan más.
# pca$sdev^2 / sum(...)	sdev son las desviaciones estándar de cada PC. 
# Al cuadrado son varianzas, y dividido por el total da la proporción explicada.
# pca$x[, 1]	Coordenadas (scores) de cada muestra en PC1.

# ---------------------------------------------------------------
# YOUR TURN
# 1. Rewrite with map_dbl() a loop that computes the coefficient of
#    variation (sd/mean) of each gene.
# 2. Remove the 50 responder genes and redo the PCA: what happens to PC1?
# 3. Plot the PCA: plot(pca$x[,1:2], col = factor(group), pch = 19)
# ---------------------------------------------------------------
library(purrr)
# 1. Rewrite with map_dbl() a loop that computes the coefficient of
#    variation (sd/mean) of each gene.
cv_loop <- numeric(nrow(counts))
for (i in seq_len(nrow(counts))) {
  cv_loop[i] <- sd(counts[i, ]) / mean(counts[i, ])
}

# Solution A
cv_a <- map_dbl(seq_len(nrow(counts)), ~ sd(counts[.x, ]) / mean(counts[.x, ]))
names(cv_a) <- rownames(counts)
# map_dbl devuelve un vector numérico, no una lista, 
# y da error si la función devuelve algo que no sea un solo número. Eso te sirve como validación.
# > head(cv_a)
#     gene1     gene2     gene3     gene4     gene5     gene6 
# 0.7349055 0.8943092 0.9412851 0.5487325 0.7502132 0.6095002 

# Solution B
cv_b <- rownames(counts) |> set_names() |> map_dbl(\(g) sd(counts[g, ]) / mean(counts[g, ]))
# \(g) es la función anónima nativa de R (≥ 4.1), equivalente a ~ ... .x. El resultado sale ya con nombres de gen.
# > head(cv_b)
# gene1     gene2     gene3     gene4     gene5     gene6 
# 0.7349055 0.8943092 0.9412851 0.5487325 0.7502132 0.6095002 

# Solution C
cv_c <- apply(counts, 1, sd) / rowMeans(counts)
head(cv_c)
# apply(m, 1, f) aplica f a cada fila (el 1 indica filas y 2 columnas). 
# rowMeans está optimizada en C. Es la más rápida y la que verás en código de análisis real.
#     gene1     gene2     gene3     gene4     gene5     gene6 
# 0.7349055 0.8943092 0.9412851 0.5487325 0.7502132 0.6095002 

# 2. Remove the 50 responder genes and redo the PCA: what happens to PC1?
logc_nr <- logc[-(1:50), ]
# alternativa: logc_nr <- logc[!rownames(logc) %in% paste0("gene", 1:50), ]

pca2 <- prcomp(t(logc_nr), scale. = FALSE)
ve2  <- round(100 * pca2$sdev^2 / sum(pca2$sdev^2), 1)

# Solution C
pc_var <- function(m) { p <- prcomp(t(m)); round(100 * p$sdev^2 / sum(p$sdev^2), 1)[1:2] }
map(list(todos = logc, sin_resp = logc_nr), pc_var)


# $todos
# [1] 31.3 14.2
# $sin_resp
# [1] 18.1 16.0

# t.test(pca$x[, 1] ~ group)$p.value
# [1] 1.135192e-06

# pca$x[, 1] son las coordenadas de las 8 muestras en PC1 (un número por muestra).
# group es ctrl ctrl ctrl ctrl treat treat treat treat, en el mismo orden que las muestras.
# ~ es la notación de fórmula: "PC1 explicado por group". Separa los 8 valores en dos grupos de 4.
# t.test() compara las medias de los dos grupos. Por defecto hace el test de Welch, que no asume varianzas iguales.
# $p.value extrae solo el p-valor del resultado.

# Si quitas $p.value ves el resultado completo (con todos los genes):
t.test(pca$x[, 1] ~ group)

# 	Welch Two Sample t-test

# data:  pca$x[, 1] by group
# t = -34.555, df = 4.5382, p-value = 1.135e-06
# alternative hypothesis: true difference in means between group ctrl and group treat is not equal to 0
# 95 percent confidence interval:
#  -19.75172 -16.93673
# sample estimates:
#  mean in group ctrl mean in group treat 
#           -9.172111            9.172111 

# t.test(pca2$x[, 1] ~ group)$p.value 

# 	                  PC1	    PC2	    Separación ctrl/treat en PC1 (t-test)
# Todos los genes	    31.3 %	14.2 %	p = 1.1e-06
# Sin respondedores  	18.1 %	16.0 %	p = 0.99

# PC1 deja de separar los grupos y su varianza baja casi a la de PC2. 
# Los scores quedan mezclados (S4 = +9.8, S6 = −5.8, etc.). 
# Sin los 50 genes solo queda ruido aleatorio, y ninguna dirección destaca. 
# Esto demuestra que toda la señal biológica de PC1 venía de esos 50 genes.


# A) Con un data frame
df <- data.frame(PC1 = pca$x[, 1], group = group)
t.test(PC1 ~ group, data = df)

# B) Pasando los dos vectores por separado
pc1 <- pca$x[, 1]
t.test(pc1[group == "ctrl"], pc1[group == "treat"])

# C) No paramétrico (Wilcoxon / Mann-Whitney)
wilcox.test(pc1 ~ group)   # p = 0.029


pc_resumen <- function(m) {
  p  <- prcomp(t(m))
  ve <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  data.frame(n_genes = nrow(m),
             PC1 = ve[1],
             PC2 = ve[2],
             p_valor = signif(t.test(p$x[, 1] ~ group)$p.value, 2))
}

resp <- 1:50   # índices de los genes respondedores

conjuntos <- list(todos            = logc,
                  respondedores    = logc[resp, ],
                  no_respondedores = logc[-resp, ])

res <- map(conjuntos, pc_resumen) |> list_rbind(names_to = "genes")
print(res)
#              genes n_genes  PC1  PC2 p_valor
# 1            todos     500 31.3 14.2 1.1e-06
# 2    respondedores      50 76.3  6.1 4.7e-07
# 3 no_respondedores     450 18.1 16.0 9.9e-01

# 3. Plot the PCA: plot(pca$x[,1:2], col = factor(group), pch = 19)

# Solución A: la que propone el ejercicio (R base)
pdf("PCA.pdf", width = 8, height = 6)   # 1. abre el archivo
plot(pca$x[, 1:2], col = factor(group), pch = 19)
legend("bottomright", legend = levels(factor(group)), col = 1:2, pch = 19)
dev.off()   

# factor(group) convierte el texto en niveles 1 y 2, que col usa como colores (negro y rojo). 
# pch = 19 dibuja círculos rellenos.

# Solución B: R base mejorado, con % de varianza en los ejes y leyenda
pdf("PCAv2.pdf", width = 8, height = 6)   # 1. abre el archivo
plot(pca$x[, 1:2], col = factor(group), pch = 19,
     xlab = paste0("PC1 (", var_expl[1], "%)"),
     ylab = paste0("PC2 (", var_expl[2], "%)"))
legend("bottomright", legend = levels(factor(group)), col = 1:2, pch = 19)
dev.off()   

# Solución C: ggplot2, el estándar para publicación
pdf("PCAv3.pdf", width = 8, height = 6)   # 1. abre el archivo
library(ggplot2)
df <- data.frame(pca$x[, 1:2], sample = samples, group = group)
ggplot(df, aes(PC1, PC2, colour = group, label = sample)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, show.legend = FALSE) +
  labs(x = paste0("PC1 (", var_expl[1], "%)"),
       y = paste0("PC2 (", var_expl[2], "%)")) +
  theme_bw()
dev.off()  
# ggplot necesita un data frame, no una matriz, así que primero se construye 
# df. aes() asigna columnas a ejes y colores, y cada + añade una capa.
# En pca_base.png tienes los dos PCA lado a lado: 
#    a la izquierda, dos grupos claramente separados en PC1; 
#    a la derecha, puntos mezclados.
