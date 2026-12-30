# 03 - IKI KOHORT KESISIMI, NORMALIZASYON BOXPLOT VE GSE15471 ROC DOGRULAMASI
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "datas", "GSE62452_analiz_sonuclari.rds")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/datas/GSE62452_analiz_sonuclari.rds")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

datas_klasor   <- file.path(proje_kok, "datas")
results_klasor <- file.path(proje_kok, "results")
dir.create(datas_klasor,   recursive = TRUE, showWarnings = FALSE)
dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("limma", quietly = TRUE)) install.packages("limma")
if (!requireNamespace("pROC", quietly = TRUE))  install.packages("pROC")

ham_62452_yolu <- file.path(datas_klasor, "GSE62452_ham_veri.rds")
rds_62452_yolu <- file.path(datas_klasor, "GSE62452_analiz_sonuclari.rds")

if (file.exists(ham_62452_yolu) && file.exists(rds_62452_yolu)) {
  ham_62452 <- readRDS(ham_62452_yolu)
  rds_62452 <- readRDS(rds_62452_yolu)
  ham_mat   <- as.matrix(ham_62452$expr)
  if (max(ham_mat, na.rm = TRUE) > 50) {
    ham_mat[ham_mat < 0] <- 0
    ham_mat <- log2(ham_mat + 1)
  }
  ornek_sec <- colnames(rds_62452$expr_norm)[seq_len(min(20, ncol(rds_62452$expr_norm)))]
  
  png(file.path(results_klasor, "GSE62452_normalizasyon_boxplot.png"), width = 1200, height = 550, res = 120)
  par(mfrow = c(1, 2), mar = c(6, 4, 3, 1))
  boxplot(ham_mat[, ornek_sec, drop = FALSE], outline = FALSE, las = 2,
          main = "Normalizasyon Oncesi (Ilk 20 Ornek)", ylab = "Ifade Duzeyi")
  boxplot(rds_62452$expr_norm[, ornek_sec, drop = FALSE], outline = FALSE, las = 2,
          main = "Kuantil Normalizasyon Sonrasi", ylab = "Normalize Ifade")
  dev.off()
}

up_15471_adaylar <- c(
  file.path(proje_kok, "Sonuclar", "GSE15471_up_genler.csv"),
  file.path(dirname(proje_kok), "Sonuclar", "GSE15471_up_genler.csv")
)
down_15471_adaylar <- c(
  file.path(proje_kok, "Sonuclar", "GSE15471_down_genler.csv"),
  file.path(dirname(proje_kok), "Sonuclar", "GSE15471_down_genler.csv")
)
up_15471_yolu   <- up_15471_adaylar[file.exists(up_15471_adaylar)][1]
down_15471_yolu <- down_15471_adaylar[file.exists(down_15471_adaylar)][1]
up_62452_yolu   <- file.path(results_klasor, "GSE62452_up_genler.csv")
down_62452_yolu <- file.path(results_klasor, "GSE62452_down_genler.csv")

if (!is.na(up_15471_yolu) && !is.na(down_15471_yolu) &&
    file.exists(up_62452_yolu) && file.exists(down_62452_yolu)) {
  u15 <- utils::read.csv(up_15471_yolu,   stringsAsFactors = FALSE)
  d15 <- utils::read.csv(down_15471_yolu, stringsAsFactors = FALSE)
  u62 <- utils::read.csv(up_62452_yolu,   stringsAsFactors = FALSE)
  d62 <- utils::read.csv(down_62452_yolu, stringsAsFactors = FALSE)
  
  ortak_up   <- intersect(unique(stats::na.omit(u15$Gene_Symbol)), unique(stats::na.omit(u62$Gene_Symbol)))
  ortak_down <- intersect(unique(stats::na.omit(d15$Gene_Symbol)), unique(stats::na.omit(d62$Gene_Symbol)))
  
  ortak_df <- rbind(
    data.frame(Gene_Symbol = ortak_up,   Yon = "UP",   stringsAsFactors = FALSE),
    data.frame(Gene_Symbol = ortak_down, Yon = "DOWN", stringsAsFactors = FALSE)
  )
  
  m15 <- rbind(u15[, c("Gene_Symbol", "logFC", "adj.P.Val")], d15[, c("Gene_Symbol", "logFC", "adj.P.Val")])
  m62 <- rbind(u62[, c("Gene_Symbol", "logFC", "adj.P.Val")], d62[, c("Gene_Symbol", "logFC", "adj.P.Val")])
  
  m15_ozet <- stats::aggregate(logFC ~ Gene_Symbol, data = m15, FUN = function(x) x[which.max(abs(x))])
  m62_ozet <- stats::aggregate(logFC ~ Gene_Symbol, data = m62, FUN = function(x) x[which.max(abs(x))])
  
  aday_panel <- merge(ortak_df, m62_ozet, by = "Gene_Symbol", all.x = TRUE)
  names(aday_panel)[names(aday_panel) == "logFC"] <- "logFC_62452"
  aday_panel <- merge(aday_panel, m15_ozet, by = "Gene_Symbol", all.x = TRUE)
  names(aday_panel)[names(aday_panel) == "logFC"] <- "logFC_15471"
  
  aday_panel$Ortalama_Mutlak_logFC <- rowMeans(abs(aday_panel[, c("logFC_62452", "logFC_15471")]), na.rm = TRUE)
  aday_panel <- aday_panel[order(aday_panel$Yon, -aday_panel$Ortalama_Mutlak_logFC), ]
  
  utils::write.csv(ortak_df,   file.path(results_klasor, "ortak_aday_genler_GSE15471_GSE62452.csv"), row.names = FALSE)
  utils::write.csv(aday_panel, file.path(results_klasor, "aday_panel_sirali.csv"),                        row.names = FALSE)
  cat("Ortak UP:", length(ortak_up), "| Ortak DOWN:", length(ortak_down), "| Toplam:", nrow(ortak_df), "\n")
}

rds_15471_adaylar <- c(
  file.path(proje_kok, "Data", "GSE15471.rds"),
  file.path(dirname(proje_kok), "Data", "GSE15471.rds")
)
rds_15471_yolu <- rds_15471_adaylar[file.exists(rds_15471_adaylar)][1]

if (!is.na(rds_15471_yolu) && requireNamespace("hgu133plus2.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {
  v15 <- readRDS(rds_15471_yolu)
  expr15 <- as.matrix(v15$expr)
  if (max(expr15, na.rm = TRUE) > 50) {
    expr15[expr15 < 0] <- 0
    expr15 <- log2(expr15 + 1)
  }
  expr15 <- limma::normalizeBetweenArrays(expr15, method = "quantile")
  grup15 <- factor(ifelse(grepl("tumor", v15$pheno$characteristics_ch1.1, ignore.case = TRUE), "Tumor", "Normal"),
                   levels = c("Normal", "Tumor"))
  
  panel6 <- c("COL10A1", "ITGA2", "LAMC2", "EPHX2", "C5", "PDK4")
  yon6   <- c(COL10A1 = 1, ITGA2 = 1, LAMC2 = 1, EPHX2 = -1, C5 = -1, PDK4 = -1)
  map15  <- AnnotationDbi::mapIds(hgu133plus2.db::hgu133plus2.db, keys = rownames(expr15),
                                  column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  
  problar15 <- sapply(panel6, function(g) {
    aday_p <- names(map15)[which(map15 == g)]
    aday_p <- intersect(aday_p, rownames(expr15))
    if (length(aday_p) == 0) return(NA_character_)
    varyans <- apply(expr15[aday_p, , drop = FALSE], 1, stats::var, na.rm = TRUE)
    aday_p[which.max(varyans)]
  })
  
  if (!any(is.na(problar15))) {
    mat15 <- expr15[problar15, , drop = FALSE]
    rownames(mat15) <- panel6
    z15    <- t(scale(t(mat15)))
    skor15 <- as.numeric(crossprod(yon6[panel6], z15))
    roc15  <- pROC::roc(response = grup15, predictor = skor15, levels = c("Normal", "Tumor"), direction = "<", quiet = TRUE)
    cat("GSE15471 6-Genlik Panel ROC AUC:", round(as.numeric(pROC::auc(roc15)), 4), "\n")
    
    png(file.path(results_klasor, "GSE15471_6gen_panel_ROC.png"), width = 800, height = 700, res = 120)
    plot(roc15, col = "#008080", lwd = 3,
         main = paste0("GSE15471 - 6 Genlik Panel ROC Egrisi (AUC = ", round(as.numeric(pROC::auc(roc15)), 3), ")"),
         xlab = "1 - Ozgulluk (Specificity)", ylab = "Duyarlilik (Sensitivity)")
    abline(a = 0, b = 1, lty = 2, col = "gray50")
    dev.off()
  }
}

# 04 - CEKIRDEK 6 GENLIK BIYOBELIRTEC PANELININ SECILMESI
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "results", "aday_panel_sirali.csv")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/results/aday_panel_sirali.csv")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

datas_klasor   <- file.path(proje_kok, "datas")
results_klasor <- file.path(proje_kok, "results")
dir.create(datas_klasor,   recursive = TRUE, showWarnings = FALSE)
dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

panel_aday_adaylar <- c(
  file.path(results_klasor, "aday_panel_sirali.csv"),
  file.path(Sys.getenv("USERPROFILE"), "Documents", "results", "aday_panel_sirali.csv")
)
panel_aday_yolu <- panel_aday_adaylar[file.exists(panel_aday_adaylar)][1]

if (!is.na(panel_aday_yolu) && file.exists(panel_aday_yolu)) {
  panel_aday <- utils::read.csv(panel_aday_yolu, stringsAsFactors = FALSE)
  
  # Her iki kohortta da degeri bulunan en guclu UP ve DOWN adaylardan cekirdek panel sec
  tam_veri_aday <- subset(panel_aday, !is.na(logFC_62452) & !is.na(logFC_15471))
  
  cekirdek_up   <- head(subset(tam_veri_aday, Yon == "UP"), 3)$Gene_Symbol
  cekirdek_down <- head(subset(tam_veri_aday, Yon == "DOWN"), 3)$Gene_Symbol
  
  # Cok bilinen PDAC adaylarindan listede olanlari onceliklendirmek istersen:
  oncelikli_up   <- intersect(
    c("LAMC2", "COL10A1", "ITGA2", "AHNAK2", "NOX4"),
    tam_veri_aday$Gene_Symbol[tam_veri_aday$Yon == "UP"]
  )
  oncelikli_down <- intersect(
    c("PDK4", "EPHX2", "C5"),
    tam_veri_aday$Gene_Symbol[tam_veri_aday$Yon == "DOWN"]
  )
  
  if (length(oncelikli_up) >= 3)   cekirdek_up   <- head(oncelikli_up, 3)
  if (length(oncelikli_down) >= 3) cekirdek_down <- head(oncelikli_down, 3)
  
  cekirdek_genler <- c(cekirdek_up, cekirdek_down)
  cekirdek_tablo  <- subset(panel_aday, Gene_Symbol %in% cekirdek_genler)
  
  print(cekirdek_tablo)
  
  utils::write.csv(
    cekirdek_tablo,
    file.path(results_klasor, "cekirdek_biyobelirtec_paneli.csv"),
    row.names = FALSE
  )
  saveRDS(
    list(
      cekirdek_up     = cekirdek_up,
      cekirdek_down   = cekirdek_down,
      cekirdek_genler = cekirdek_genler,
      cekirdek_tablo  = cekirdek_tablo
    ),
    file = file.path(datas_klasor, "cekirdek_panel_secimi.rds")
  )
} else {
  message("Uyari: aday_panel_sirali.csv bulunamadi, 04. adim atlandi.")
}
# 05 - 6 GENLIK PANEL ROC/AUC VE KAPLAN-MEIER SAGKALIM ANALIZI
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "datas", "GSE62452_analiz_sonuclari.rds")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/datas/GSE62452_analiz_sonuclari.rds")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

datas_klasor   <- file.path(proje_kok, "datas")
results_klasor <- file.path(proje_kok, "results")
dir.create(datas_klasor,   recursive = TRUE, showWarnings = FALSE)
dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("pROC", quietly = TRUE))     install.packages("pROC")
if (!requireNamespace("survival", quietly = TRUE)) install.packages("survival")

rds_62452_adaylar <- c(
  file.path(datas_klasor, "GSE62452_analiz_sonuclari.rds"),
  file.path(Sys.getenv("USERPROFILE"), "Documents", "datas", "GSE62452_analiz_sonuclari.rds")
)
rds_62452_yolu <- rds_62452_adaylar[file.exists(rds_62452_adaylar)][1]

if (!is.na(rds_62452_yolu) && file.exists(rds_62452_yolu)) {
  rds_62452   <- readRDS(rds_62452_yolu)
  expr_norm   <- rds_62452$expr_norm
  grup        <- rds_62452$grup
  sonuclar    <- rds_62452$sonuclar_temiz
  pheno_62452 <- rds_62452$pheno
  
  cekirdek_genler <- c("COL10A1", "ITGA2", "LAMC2", "EPHX2", "C5", "PDK4")
  yon_bilgisi     <- c(COL10A1 = 1, ITGA2 = 1, LAMC2 = 1, EPHX2 = -1, C5 = -1, PDK4 = -1)
  
  # Her gen icin en anlamli (en dusuk adj.P.Val) probu sec
  secili_problar <- sapply(cekirdek_genler, function(g) {
    alt <- sonuclar[sonuclar$Gene_Symbol == g, , drop = FALSE]
    alt <- alt[order(alt$adj.P.Val, -abs(alt$logFC)), , drop = FALSE]
    alt$Probe_ID[1]
  })
  
  panel_mat <- expr_norm[secili_problar, , drop = FALSE]
  rownames(panel_mat) <- cekirdek_genler
  
  # Z-score standartlastirma ile risk skoru (UP - DOWN)
  panel_z    <- t(scale(t(panel_mat)))
  risk_skoru <- as.numeric(crossprod(yon_bilgisi[cekirdek_genler], panel_z))
  names(risk_skoru) <- colnames(panel_mat)
  
  # ROC ve AUC hesapla
  roc_panel <- pROC::roc(
    response  = grup,
    predictor = risk_skoru,
    levels    = c("Normal", "Tumor"),
    direction = "<",
    quiet     = TRUE
  )
  auc_panel <- as.numeric(pROC::auc(roc_panel))
  
  cat("\n--- 6 GENLIK PANEL ROC/AUC SONUCU (GSE62452) ---\n")
  cat("Birlesik Risk Skoru AUC:", round(auc_panel, 4), "\n")
  print(pROC::ci.auc(roc_panel))
  
  tekil_auc <- sapply(cekirdek_genler, function(g) {
    r <- pROC::roc(response = grup, predictor = panel_mat[g, ], levels = c("Normal", "Tumor"), quiet = TRUE)
    as.numeric(pROC::auc(r))
  })
  print(round(tekil_auc, 4))
  
  png(file.path(results_klasor, "GSE62452_6gen_panel_ROC.png"), width = 800, height = 700, res = 120)
  plot(
    roc_panel,
    col  = "#1f77b4",
    lwd  = 3,
    main = paste0("GSE62452 - 6 Genlik Panel ROC Egrisi (AUC = ", round(auc_panel, 3), ")"),
    xlab = "1 - Ozgulluk (Specificity)",
    ylab = "Duyarlilik (Sensitivity)"
  )
  abline(a = 0, b = 1, lty = 2, col = "gray50")
  dev.off()
  
  # Sagkalim sutunlarini temizle
  sagkalim_ay    <- as.numeric(gsub("survival months:\\s*", "", as.character(pheno_62452$`survival months:ch1`), ignore.case = TRUE))
  sagkalim_durum <- as.numeric(gsub("survival status:\\s*", "", as.character(pheno_62452$`survival status:ch1`), ignore.case = TRUE))
  
  tumor_idx <- which(grup == "Tumor")
  df_sagkalim <- data.frame(
    Ornek      = colnames(panel_mat)[tumor_idx],
    Risk_Skoru = risk_skoru[tumor_idx],
    Ay         = sagkalim_ay[tumor_idx],
    Durum      = sagkalim_durum[tumor_idx],
    Evre       = as.character(pheno_62452$`Stage:ch1`[tumor_idx]),
    Grade      = as.character(pheno_62452$`grading:ch1`[tumor_idx]),
    stringsAsFactors = FALSE
  )
  
  df_sagkalim_temiz <- subset(df_sagkalim, !is.na(Ay) & !is.na(Durum))
  cat("Sagkalim verisi dolu Tumor ornegi sayisi:", nrow(df_sagkalim_temiz), "\n")
  print(head(df_sagkalim_temiz, 10))
  
  if (nrow(df_sagkalim_temiz) >= 10) {
    df_sagkalim_temiz$Risk_Grubu <- ifelse(
      df_sagkalim_temiz$Risk_Skoru >= stats::median(df_sagkalim_temiz$Risk_Skoru, na.rm = TRUE),
      "Yuksek_Risk",
      "Dusuk_Risk"
    )
    print(aggregate(Ay ~ Risk_Grubu, data = df_sagkalim_temiz, FUN = function(x) round(median(x, na.rm = TRUE), 2)))
    print(stats::wilcox.test(Risk_Skoru ~ Risk_Grubu, data = df_sagkalim_temiz))
    
    print(table(df_sagkalim_temiz$Durum, useNA = "ifany"))
    
    km_fit <- survival::survfit(
      survival::Surv(time = Ay, event = Durum) ~ Risk_Grubu,
      data = df_sagkalim_temiz
    )
    
    logrank_test <- survival::survdiff(
      survival::Surv(time = Ay, event = Durum) ~ Risk_Grubu,
      data = df_sagkalim_temiz
    )
    p_val <- 1 - stats::pchisq(logrank_test$chisq, df = length(logrank_test$n) - 1)
    
    print(km_fit)
    cat("Log-rank p-degeri:", signif(p_val, 4), "\n")
    
    png(file.path(results_klasor, "GSE62452_6gen_KaplanMeier.png"), width = 850, height = 700, res = 120)
    plot(
      km_fit,
      col  = c("#2b8cbe", "#d95f02"),
      lwd  = 2.5,
      xlab = "Sagkalim Suresi (Ay)",
      ylab = "Sagkalim Olasiligi",
      main = paste0("GSE62452 - 6 Genlik Risk Skoru Kaplan-Meier (Log-rank p = ", signif(p_val, 3), ")"),
    )
    legend(
      "topright",
      legend = c("Dusuk Risk", "Yuksek Risk"),
      col    = c("#2b8cbe", "#d95f02"),
      lwd    = 2.5,
      bty    = "n"
    )
    dev.off()
  }
} else {
  message("Uyari: GSE62452_analiz_sonuclari.rds bulunamadi, 05. adim atlandi.")
}

# 06 - GO BIOLOGICAL PROCESS VE KEGG YOLAK ZENGINLESTIRME ANALIZI
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "results", "ortak_aday_genler_GSE15471_GSE62452.csv")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/results/ortak_aday_genler_GSE15471_GSE62452.csv")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

results_klasor <- file.path(proje_kok, "results")
dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("BiocManager", quietly = TRUE))     install.packages("BiocManager")
if (!requireNamespace("clusterProfiler", quietly = TRUE)) BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))    BiocManager::install("org.Hs.eg.db", ask = FALSE, update = FALSE)

library(clusterProfiler)
library(org.Hs.eg.db)

# 1. Ortak aday genleri oku
kesisim_adaylar <- c(
  file.path(results_klasor, "ortak_aday_genler_GSE15471_GSE62452.csv"),
  file.path(Sys.getenv("USERPROFILE"), "Documents", "results", "ortak_aday_genler_GSE15471_GSE62452.csv")
)
kesisim_yolu <- kesisim_adaylar[file.exists(kesisim_adaylar)][1]

if (!is.na(kesisim_yolu) && file.exists(kesisim_yolu)) {
  kesisim_df   <- utils::read.csv(kesisim_yolu, stringsAsFactors = FALSE)
  ortak_genler <- unique(trimws(kesisim_df$Gene_Symbol))
  
  # Gene Symbol -> ENTREZID donusumu
  entrez_map <- bitr(
    ortak_genler,
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  
  cat("ENTREZID eslesen ortak gen sayisi:", nrow(entrez_map), "/", length(ortak_genler), "\n")
  #2. GO Biological Process (BP) zenginlestirme
  ego_bp <- enrichGO(
    gene          = entrez_map$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  
  if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
    ego_df <- as.data.frame(ego_bp)
    utils::write.csv(ego_df, file.path(results_klasor, "GO_BP_300_ortak_gen.csv"), row.names = FALSE)
    cat("\nEn anlamli ilk 10 GO BP terimi:\n")
    print(head(ego_df[, c("ID", "Description", "Count", "p.adjust")], 10))
  } else {
    cat("\nGO BP icin anlamli terim cikmadi.\n")
  }
  # 3. KEGG yolak zenginlestirme
  ekegg <- tryCatch(
    enrichKEGG(
      gene         = entrez_map$ENTREZID,
      organism     = "hsa",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    ),
    error = function(e) {
      message("KEGG baglanti/erisimi hatasi: ", e$message)
      NULL
    }
  )
  
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    ekegg_readable <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    kegg_df <- as.data.frame(ekegg_readable)
    utils::write.csv(kegg_df, file.path(results_klasor, "KEGG_300_ortak_gen.csv"), row.names = FALSE)
    cat("\nEn anlamli ilk 10 KEGG yolagi:\n")
    print(head(kegg_df[, c("ID", "Description", "Count", "p.adjust")], 10))
  } else {
    cat("\nKEGG zenginlestirme sonucu bos veya baglanti kurulamadi.\n")
  }
  #4. 6 cekirdek genin GO/KEGG icerigini hizlica listele
  cekirdek_6      <- c("COL10A1", "ITGA2", "LAMC2", "EPHX2", "C5", "PDK4")
  cekirdek_entrez <- entrez_map[entrez_map$SYMBOL %in% cekirdek_6, ]
  print(cekirdek_entrez)
  
  if (nrow(cekirdek_entrez) > 0 && !is.null(ego_bp)) {
    ego_df <- as.data.frame(ego_bp)
    cekirdek_go_eslesme <- sapply(cekirdek_6, function(g) {
      sum(grepl(paste0("\\b", g, "\\b"), ego_df$geneID))
    })
    cat("\n6 cekirdek genin anlamli GO BP terimlerinde gecme sayisi:\n")
    print(cekirdek_go_eslesme)
  }
} else {
  message("Uyari: ortak_aday_genler_GSE15471_GSE62452.csv bulunamadi, 06. adim atlandi.")
}

# 07 - IMMUN INFILTRASYON ANALIZI (IMZA SKORU + 6 GENLIK RISK SKORU ILISKISI)
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "datas", "GSE62452_analiz_sonuclari.rds")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/datas/GSE62452_analiz_sonuclari.rds")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

datas_klasor   <- file.path(proje_kok, "datas")
results_klasor <- file.path(proje_kok, "results")
dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

rds_62452_yolu <- file.path(datas_klasor, "GSE62452_analiz_sonuclari.rds")
if (file.exists(rds_62452_yolu)) {
  rds62     <- readRDS(rds_62452_yolu)
  expr_norm <- rds62$expr_norm
  sonuclar  <- rds62$sonuclar_temiz
  
  sembol_vec <- sonuclar$Gene_Symbol[match(rownames(expr_norm), sonuclar$Probe_ID)]
  gecerli    <- !is.na(sembol_vec) & sembol_vec != ""
  mat_sub    <- expr_norm[gecerli, , drop = FALSE]
  sem_sub    <- sembol_vec[gecerli]
  
  varyans_vec <- apply(mat_sub, 1, stats::var, na.rm = TRUE)
  sirali_idx  <- order(varyans_vec, decreasing = TRUE)
  mat_sub     <- mat_sub[sirali_idx, , drop = FALSE]
  sem_sub     <- sem_sub[sirali_idx]
  tekil_idx   <- !duplicated(sem_sub)
  expr_sembol <- mat_sub[tekil_idx, , drop = FALSE]
  rownames(expr_sembol) <- sem_sub[tekil_idx]
  
  immun_setleri <- list(
    CD8_T_Hucre     = c("CD8A", "CD8B", "GZMA", "PRF1"),
    Sitotoksik_Hucre = c("GNLY", "NKG7", "GZMB", "IFNG"),
    Makrofaj_M2     = c("CD163", "MSR1", "VSIG4", "CSF1R"),
    B_Hucre         = c("CD19", "MS4A1", "CD79A"),
    NK_Hucre        = c("NCAM1", "KLRD1", "KLRF1")
  )
  
  z_tum <- t(scale(t(expr_sembol)))
  immun_skor_mat <- sapply(names(immun_setleri), function(hucre) {
    genler <- intersect(immun_setleri[[hucre]], rownames(z_tum))
    if (length(genler) == 0) return(rep(NA_real_, ncol(z_tum)))
    colMeans(z_tum[genler, , drop = FALSE], na.rm = TRUE)
  })
  
  panel6 <- c("COL10A1", "ITGA2", "LAMC2", "EPHX2", "C5", "PDK4")
  yon6   <- c(COL10A1 = 1, ITGA2 = 1, LAMC2 = 1, EPHX2 = -1, C5 = -1, PDK4 = -1)
  mevcut_panel <- intersect(panel6, rownames(z_tum))
  risk_skoru <- as.numeric(crossprod(yon6[mevcut_panel], z_tum[mevcut_panel, , drop = FALSE]))
  risk_grubu <- factor(ifelse(risk_skoru >= stats::median(risk_skoru, na.rm = TRUE),
                              "Yuksek_Risk", "Dusuk_Risk"),
                       levels = c("Dusuk_Risk", "Yuksek_Risk"))
  
  ozet_tablo <- do.call(rbind, lapply(colnames(immun_skor_mat), function(h) {
    vec <- immun_skor_mat[, h]
    ct  <- suppressWarnings(stats::cor.test(risk_skoru, vec, method = "spearman"))
    wt  <- suppressWarnings(stats::wilcox.test(vec ~ risk_grubu))
    data.frame(
      Hucre_Grubu  = h,
      Spearman_rho = round(as.numeric(ct$estimate), 4),
      Cor_p_val    = signif(ct$p.value, 4),
      Wilcox_p_val = signif(wt$p.value, 4),
      stringsAsFactors = FALSE
    )
  }))
  
  print(ozet_tablo)
  utils::write.csv(ozet_tablo, file.path(results_klasor, "07_immun_infiltrasyon_ozet.csv"), row.names = FALSE)
  
  png(file.path(results_klasor, "07_immun_infiltrasyon_risk.png"), width = 1000, height = 500, res = 120)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (i in seq_len(min(2, ncol(immun_skor_mat)))) {
    h_adi <- colnames(immun_skor_mat)[i]
    boxplot(immun_skor_mat[, i] ~ risk_grubu,
            col = c("#2b8cbe", "#d95f02"),
            main = paste0(h_adi, " (p = ", signif(ozet_tablo$Wilcox_p_val[i], 3), ")"),
            xlab = "6-Genlik Risk Grubu", ylab = "Imza Skoru (z)")
  }
  dev.off()
} else {
  message("Uyari: GSE62452_analiz_sonuclari.rds bulunamadi, 07. adim atlandi.")
}

# PDAC 6-GENLIK BIYOBELIRTEC RISK SKORU PROTOTIPI (TUBITAK 2204)
if (!requireNamespace("shiny", quietly = TRUE)) install.packages("shiny")
library(shiny)

proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) %in% c("scripts", "datas", "results", "Data", "Sonuclar")) {
  proje_kok <- dirname(proje_kok)
}
if (!file.exists(file.path(proje_kok, "datas", "GSE62452_analiz_sonuclari.rds")) &&
    file.exists("C:/Users/anato/Desktop/02-GSE62452/datas/GSE62452_analiz_sonuclari.rds")) {
  proje_kok <- "C:/Users/anato/Desktop/02-GSE62452"
}

rds_adaylari <- c(
  file.path(proje_kok, "datas", "GSE62452_analiz_sonuclari.rds"),
  file.path(Sys.getenv("USERPROFILE"), "Documents", "datas", "GSE62452_analiz_sonuclari.rds")
)
rds_yolu <- rds_adaylari[file.exists(rds_adaylari)][1]
if (is.na(rds_yolu)) rds_yolu <- rds_adaylari[1]

panel_genler <- c("COL10A1", "ITGA2", "LAMC2", "EPHX2", "C5", "PDK4")
panel_yon    <- c(COL10A1 = 1, ITGA2 = 1, LAMC2 = 1, EPHX2 = -1, C5 = -1, PDK4 = -1)

veri_yukle <- function() {
  if (!file.exists(rds_yolu)) return(NULL)
  rds      <- readRDS(rds_yolu)
  expr_mat <- rds$expr_norm
  grup     <- rds$grup
  sonuclar <- rds$sonuclar_temiz
  
  secili_problar <- sapply(panel_genler, function(g) {
    alt <- sonuclar[sonuclar$Gene_Symbol == g, , drop = FALSE]
    alt <- alt[order(alt$adj.P.Val, -abs(alt$logFC)), , drop = FALSE]
    if (nrow(alt) > 0) alt$Probe_ID[1] else NA_character_
  })
  
  if (any(is.na(secili_problar))) return(NULL)
  
  mat <- expr_mat[secili_problar, , drop = FALSE]
  rownames(mat) <- panel_genler
  
  gen_ort <- rowMeans(mat, na.rm = TRUE)
  gen_sd  <- apply(mat, 1, stats::sd, na.rm = TRUE)
  gen_sd[is.na(gen_sd) | gen_sd == 0] <- 1
  
  z_mat   <- sweep(sweep(mat, 1, gen_ort, "-"), 1, gen_sd, "/")
  skorlar <- as.numeric(crossprod(panel_yon[panel_genler], z_mat))
  names(skorlar) <- colnames(mat)
  
  immun_ozet_yolu <- file.path(proje_kok, "results", "07_immun_infiltrasyon_ozet.csv")
  immun_ozet <- if (file.exists(immun_ozet_yolu)) {
    utils::read.csv(immun_ozet_yolu, stringsAsFactors = FALSE)
  } else {
    NULL
  }
  
  list(
    mat        = mat,
    z_mat      = z_mat,
    grup       = grup,
    skorlar    = skorlar,
    esik       = stats::median(skorlar, na.rm = TRUE),
    gen_ort    = round(gen_ort, 2),
    gen_sd     = round(gen_sd, 2),
    immun_ozet = immun_ozet
  )
}

kohort_veri <- veri_yukle()

ui <- fluidPage(
  titlePanel("PDAC 6-Genlik Biyobelirtec Risk Skoru Prototipi (TUBITAK 2204)"),
  sidebarLayout(
    sidebarPanel(
      h4("Ornek / Gen Z-Skoru Girdileri"),
      if (!is.null(kohort_veri)) {
        tagList(
          selectInput(
            "ornek_sec",
            "GSE62452 Ornegi Sec (veya manuel ayarla):",
            choices = c("Manuel / Simule Ornek" = "MANUEL", colnames(kohort_veri$mat))
          ),
          actionButton("senkron_btn", "Secili Ornegin Z-Skorlarini Kaydiricilara Aktar")
        )
      } else {
        helpText("GSE62452_analiz_sonuclari.rds bulunamadi; asagidaki z-skoru kaydiricilariyla simule edebilirsiniz.")
      },
      hr(),
      h5("UP Aday Genler (Riski Artirir)"),
      sliderInput("z_COL10A1", "COL10A1 (z-skor)", min = -3, max = 4, value = 1.0, step = 0.1),
      sliderInput("z_ITGA2",   "ITGA2 (z-skor)",   min = -3, max = 4, value = 1.0, step = 0.1),
      sliderInput("z_LAMC2",   "LAMC2 (z-skor)",   min = -3, max = 4, value = 1.2, step = 0.1),
      h5("DOWN Aday Genler (Riski Azaltir)"),
      sliderInput("z_EPHX2",   "EPHX2 (z-skor)",   min = -4, max = 3, value = -0.8, step = 0.1),
      sliderInput("z_C5",      "C5 (z-skor)",      min = -4, max = 3, value = -0.8, step = 0.1),
      sliderInput("z_PDK4",    "PDK4 (z-skor)",    min = -4, max = 3, value = -1.0, step = 0.1)
    ),
    mainPanel(
      tabsetPanel(
        tabPanel(
          "Risk Skoru ve Katki",
          br(),
          fluidRow(
            column(6, wellPanel(h4("Hesaplanan Risk Skoru"), verbatimTextOutput("skor_cikti"))),
            column(6, wellPanel(h4("On Degerlendirme Sinifi"), verbatimTextOutput("sinif_cikti")))
          ),
          h4("Gen Bazinda Katki Dagilimi"),
          plotOutput("katki_grafik", height = "320px"),
          h4("Kohort Ozeti ve Yontem Notu"),
          verbatimTextOutput("kohort_ozet")
        ),
        tabPanel(
          "Immun Infiltrasyon Ozeti",
          br(),
          h4("6-Genlik Risk Skoru ile Bagisiklik Hucre Imza Iliskisi"),
          tableOutput("immun_tablo")
        )
      ),
      hr(),
      p(
        strong("Bilgilendirme: "),
        "Bu uygulama retrospektif mikroarray kohortlari (GSE15471 ve GSE62452) uzerinde gelistirilmis ",
        "arastirma ve on degerlendirme prototipidir; tek basina klinik tani veya tedavi karari yerine gecmez."
      )
    )
  )
)

server <- function(input, output, session) {
  observeEvent(input$senkron_btn, {
    req(!is.null(kohort_veri), input$ornek_sec != "MANUEL")
    z_vec <- kohort_veri$z_mat[, input$ornek_sec]
    updateSliderInput(session, "z_COL10A1", value = round(z_vec["COL10A1"], 2))
    updateSliderInput(session, "z_ITGA2",   value = round(z_vec["ITGA2"], 2))
    updateSliderInput(session, "z_LAMC2",   value = round(z_vec["LAMC2"], 2))
    updateSliderInput(session, "z_EPHX2",   value = round(z_vec["EPHX2"], 2))
    updateSliderInput(session, "z_C5",      value = round(z_vec["C5"], 2))
    updateSliderInput(session, "z_PDK4",    value = round(z_vec["PDK4"], 2))
  })
  
  katkilar <- reactive({
    z_vals <- c(
      COL10A1 = input$z_COL10A1,
      ITGA2   = input$z_ITGA2,
      LAMC2   = input$z_LAMC2,
      EPHX2   = input$z_EPHX2,
      C5      = input$z_C5,
      PDK4    = input$z_PDK4
    )
    panel_yon[panel_genler] * z_vals[panel_genler]
  })
  
  toplam_skor <- reactive({
    sum(katkilar())
  })
  
  output$skor_cikti <- renderText({
    paste0("Risk Skoru: ", round(toplam_skor(), 3))
  })
  
  output$sinif_cikti <- renderText({
    esik_deger <- if (!is.null(kohort_veri)) kohort_veri$esik else 0
    etiket <- if (toplam_skor() >= esik_deger) "Yuksek Risk Profili" else "Dusuk Risk Profili"
    paste0(etiket, " (Referans esik [medyan]: ", round(esik_deger, 3), ")")
  })
  
  output$katki_grafik <- renderPlot({
    k <- katkilar()
    renkler <- ifelse(k >= 0, "#d95f02", "#2b8cbe")
    graphics::barplot(
      k,
      col  = renkler,
      las  = 1,
      ylab = "Skora Katki (Yon x z-skor)",
      main = "6 Genlik Panelin Ornek Risk Skoruna Katkisi"
    )
    graphics::abline(h = 0, lty = 2, col = "gray40")
  })
  
  output$kohort_ozet <- renderText({
    if (is.null(kohort_veri)) {
      "Kohort RDS dosyasi yuklenmedi. Manuel z-skor girdileriyle calisiyor."
    } else {
      paste0(
        "Kohort: GSE62452 (n = ", length(kohort_veri$grup),
        " | Normal: ", sum(kohort_veri$grup == "Normal"),
        ", Tumor: ", sum(kohort_veri$grup == "Tumor"), ")\n",
        "Panel: COL10A1, ITGA2, LAMC2 (UP) & EPHX2, C5, PDK4 (DOWN)"
      )
    }
  })
  
  output$immun_tablo <- renderTable({
    if (!is.null(kohort_veri) && !is.null(kohort_veri$immun_ozet)) {
      kohort_veri$immun_ozet
    } else {
      data.frame(Durum = "07_immun_infiltrasyon_ozet.csv henuz olusturulmamis.")
    }
  })
}

shinyApp(ui = ui, server = server)