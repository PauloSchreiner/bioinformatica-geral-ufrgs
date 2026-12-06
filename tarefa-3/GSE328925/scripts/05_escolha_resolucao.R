# ============================================================
# ETAPA 05 - JUSTIFICATIVA DA RESOLUÇÃO DE CLUSTERIZAÇÃO
# ============================================================
#
# A resolução do Louvain é o parâmetro mais arbitrário do pipeline:
# não existe valor "certo", e 0.5 é apenas a convenção do Seurat.
# Este script compara as cinco resoluções testadas por três critérios
# independentes, para que a escolha seja defendida com evidência.
#
# CRITÉRIO 1 - Separação de subtipos que SABEMOS existir no pulmão.
#   Se dois tipos celulares canônicos caem no mesmo cluster, a
#   resolução está baixa demais para esta pergunta.
#
# CRITÉRIO 2 - Fragmentação.
#   Clusters minúsculos (<50 células) raramente são populações reais;
#   em geral são ruído ou subdivisões arbitrárias de um tipo só.
#
# CRITÉRIO 3 - Silhueta média no espaço das 20 PCs.
#   Mede o quanto cada célula está mais perto do próprio cluster do que
#   do cluster vizinho mais próximo. Alto = agrupamento bem definido.
#   Calculada em subamostra de 5.000 células (a matriz de distâncias
#   completa de 20.000 células teria 400 milhões de pares).
# ============================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[
  grep("^--file=", commandArgs(trailingOnly = FALSE))])), "00_config.R"))

step("ETAPA 05 - Comparação de resoluções")
mem_report("início")

combined <- readRDS(file.path(cache_dir, "04_objeto_anotado.rds"))
resolucoes <- sort(unique(c(cluster_resolution, extra_resolutions)))

cnt <- LayerData(combined, assay = "RNA", layer = "counts")
tem <- function(g) if (g %in% rownames(cnt)) cnt[g, ] > 0 else rep(FALSE, ncol(combined))

# ------------------------------------------------------------
# CRITÉRIO 1 - pares de subtipos que precisam ficar separados
# ------------------------------------------------------------
# Cada par define duas populações por co-expressão de marcadores
# canônicos mutuamente exclusivos. Se a moda do cluster das duas
# populações for a MESMA, a resolução não as distinguiu.
pares <- list(
  "Aerócito x capilar geral" = list(
    a = tem("Car4") & tem("Apln") & tem("Pecam1"),
    b = tem("Gpihbp1") & tem("Aplnr") & !tem("Car4") & tem("Pecam1")),
  "Mac. alveolar x intersticial" = list(
    a = tem("Marco") & tem("Ear2"),
    b = tem("C1qa") & tem("C1qb") & !tem("Marco")),
  "AT1 x AT2" = list(
    a = tem("Ager") & tem("Rtkn2"),
    b = tem("Sftpc") & tem("Sftpb") & !tem("Ager")),
  "Venoso x linfático" = list(
    a = tem("Vwf") & tem("Slc6a2"),
    b = tem("Prox1") & tem("Ccl21a")),
  "T x NK" = list(
    a = tem("Cd3e") & tem("Cd3d"),
    b = tem("Ncr1") & tem("Klrb1c") & !tem("Cd3e"))
)

moda <- function(x) names(sort(table(x), decreasing = TRUE))[1]

sep <- lapply(resolucoes, function(r) {
  cl <- combined[[paste0("RNA_snn_res.", r)]][, 1]
  sapply(pares, function(p) {
    if (sum(p$a) < 20 || sum(p$b) < 20) return(NA)
    moda(cl[p$a]) != moda(cl[p$b])
  })
})
sep <- as.data.frame(do.call(cbind, sep))
names(sep) <- paste0("res_", resolucoes)
sep$par <- rownames(sep)
sep <- sep[, c("par", paste0("res_", resolucoes))]

cat("\nCRITÉRIO 1 - subtipos caem em clusters diferentes?\n")
print(sep, row.names = FALSE)
save_table(sep, "05_resolucao_separacao_subtipos.csv")

# ------------------------------------------------------------
# CRITÉRIOS 2 e 3
# ------------------------------------------------------------
set.seed(123)
idx <- sample(ncol(combined), 5000)
emb <- Embeddings(combined, "pca")[idx, dims_use]
dmat <- dist(emb)

resumo <- do.call(rbind, lapply(resolucoes, function(r) {
  cl <- combined[[paste0("RNA_snn_res.", r)]][, 1]
  tam <- table(cl)

  sil <- cluster::silhouette(as.integer(cl[idx]), dmat)
  sil_med <- if (is.matrix(sil)) mean(sil[, 3]) else NA_real_

  data.frame(
    resolucao        = r,
    n_clusters       = nlevels(cl),
    clusters_menor50 = sum(tam < 50),
    pct_celulas_menor50 = round(100 * sum(tam[tam < 50]) / sum(tam), 2),
    menor_cluster    = min(tam),
    silhueta_media   = round(sil_med, 4),
    subtipos_separados = sum(sapply(pares, function(p) {
      if (sum(p$a) < 20 || sum(p$b) < 20) return(FALSE)
      moda(cl[p$a]) != moda(cl[p$b])
    }))
  )
}))

cat("\nCRITÉRIOS 2 e 3:\n")
print(resumo, row.names = FALSE)
save_table(resumo, "05_resolucao_comparacao.csv")

# ------------------------------------------------------------
# FIGURA
# ------------------------------------------------------------
long <- rbind(
  data.frame(resolucao = resumo$resolucao, metrica = "Subtipos canônicos separados (de 5)",
             valor = resumo$subtipos_separados),
  data.frame(resolucao = resumo$resolucao, metrica = "Clusters com < 50 células",
             valor = resumo$clusters_menor50),
  data.frame(resolucao = resumo$resolucao, metrica = "Silhueta média (20 PCs)",
             valor = resumo$silhueta_media),
  data.frame(resolucao = resumo$resolucao, metrica = "Total de clusters",
             valor = resumo$n_clusters)
)
long$metrica <- factor(long$metrica, levels = unique(long$metrica))

p <- ggplot(long, aes(resolucao, valor)) +
  geom_line(colour = "#4C78A8", linewidth = .8) +
  geom_point(size = 2.6, colour = "#4C78A8") +
  geom_point(data = subset(long, resolucao == cluster_resolution),
             size = 4.2, shape = 21, fill = "#E45756", colour = "white", stroke = 1.2) +
  facet_wrap(~ metrica, scales = "free_y", nrow = 2) +
  scale_x_continuous(breaks = resolucoes) +
  labs(title = "Escolha da resolução de clusterização",
       subtitle = "ponto vermelho = resolução adotada (0,5)",
       x = "resolution (Louvain)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 9.5))

save_plot(p, "02_HVG_PCA", "05_escolha_da_resolucao.png", width = 11, height = 7)

mem_report("fim")
message("\nETAPA 05 CONCLUÍDA.")
