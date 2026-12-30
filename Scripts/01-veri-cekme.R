# 01 - GSE15471 ANALIZ KODU (TAM VE SIRALI)
#0. Klasorlerin Olusturulmasi
veri_klasoru  <- "Data"
cikti_klasoru <- "Sonuclar"

dir.create(veri_klasoru,  recursive = TRUE, showWarnings = FALSE)
dir.create(cikti_klasoru, recursive = TRUE, showWarnings = FALSE)

#1. Paketlerin Kurulumu ve Cagrilmasi 
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
if (!requireNamespace("GEOquery", quietly = TRUE)) {
  BiocManager::install("GEOquery", ask = FALSE, update = FALSE)
}
if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  BiocManager::install("SummarizedExperiment", ask = FALSE, update = FALSE)
}
if (!requireNamespace("limma", quietly = TRUE)) {
  BiocManager::install("limma", ask = FALSE, update = FALSE)
}
if (!requireNamespace("Biobase", quietly = TRUE)) {
  BiocManager::install("Biobase", ask = FALSE, update = FALSE)
}
if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
  BiocManager::install("AnnotationDbi", ask = FALSE, update = FALSE)
}
if (!requireNamespace("hgu133plus2.db", quietly = TRUE)) {
  BiocManager::install("hgu133plus2.db", ask = FALSE, update = FALSE)
}

library(GEOquery)
library(SummarizedExperiment)
library(limma)
library(Biobase)
library(AnnotationDbi)
library(hgu133plus2.db)

print(packageVersion("limma"))

#2. GSE15471 Verisinin Yuklenmesi veya Indirilmesi
gse_id      <- "GSE15471"
rds_dosyasi <- file.path(veri_klasoru, paste0(gse_id, ".rds"))

if (file.exists(rds_dosyasi)) {
  veri_geo  <- readRDS(rds_dosyasi)
  eset_geo  <- veri_geo$eset
  pheno_geo <- veri_geo$pheno
  
  if (!is.null(veri_geo$expr)) {
    expr_geo <- veri_geo$expr
  } else if (length(veri_geo) >= 1 && !is.null(veri_geo[[1]]) &&
             (is.null(names(veri_geo)) || names(veri_geo)[1] == "")) {
    expr_geo <- veri_geo[[1]]
  } else if (!is.null(eset_geo)) {
    if (inherits(eset_geo, "SummarizedExperiment") || inherits(eset_geo, "RangedSummarizedExperiment")) {
      expr_geo <- assay(eset_geo)
    } else {
      expr_geo <- exprs(eset_geo)
    }
  } else {
    expr_geo <- NULL
  }
  
  if (is.null(pheno_geo) && !is.null(eset_geo)) {
    if (inherits(eset_geo, "SummarizedExperiment") || inherits(eset_geo, "RangedSummarizedExperiment")) {
      pheno_geo <- as.data.frame(colData(eset_geo))
    } else {
      pheno_geo <- pData(eset_geo)
    }
  }
} else {
  gse_liste <- getGEO(gse_id, GSEMatrix = TRUE, getGPL = TRUE)
  eset_geo  <- gse_liste[[1]]
  
  if (inherits(eset_geo, "SummarizedExperiment") || inherits(eset_geo, "RangedSummarizedExperiment")) {
    expr_geo  <- assay(eset_geo)
    pheno_geo <- as.data.frame(colData(eset_geo))
  } else {
    expr_geo  <- exprs(eset_geo)
    pheno_geo <- pData(eset_geo)
  }
  
  veri_geo <- list(
    expr  = expr_geo,
    pheno = pheno_geo,
    eset  = eset_geo
  )
  saveRDS(veri_geo, file = rds_dosyasi)
}

if (is.null(expr_geo)) {
  stop("expr_geo bulunamadi; Data/GSE15471.rds dosyasini kontrol edin.")
}

expr_geo <- as.matrix(expr_geo)
storage.mode(expr_geo) <- "double"

print(dim(expr_geo))
print(grep("title|source|char", colnames(pheno_geo), value = TRUE))
print(colnames(pheno_geo))
print(head(pheno_geo[, c("title", "source_name_ch1", "characteristics_ch1", "characteristics_ch1.1")], 10))
print(unique(pheno_geo$source_name_ch1))
print(unique(pheno_geo$characteristics_ch1))
print(table(pheno_geo$characteristics_ch1.1))
print(range(expr_geo, na.rm = TRUE))

#3. Range Kontrolu (log2 Donusumu) ve Grup Faktorunun Olusturulmasi 
if (max(expr_geo, na.rm = TRUE) > 50) {
  expr_geo[expr_geo < 0] <- 0
  expr_geo <- log2(expr_geo + 1)
}
print(range(expr_geo, na.rm = TRUE))

# Grup faktorunu olustur (39 normal, 39 tumor)
grup <- ifelse(
  grepl("tumor", pheno_geo$characteristics_ch1.1, ignore.case = TRUE),
  "Tumor",
  "Normal"
)
grup <- factor(grup, levels = c("Normal", "Tumor"))
print(table(grup))

#4. Tasarim Matrisi, Karsilastirma ve limma Modeli 
design           <- model.matrix(~ 0 + grup)
colnames(design) <- c("Normal", "Tumor")

contrast_matrix <- makeContrasts(
  Tumor_vs_Normal = Tumor - Normal,
  levels = design
)

fit      <- lmFit(expr_geo, design)
fit2     <- contrasts.fit(fit, contrast_matrix)
fit2     <- eBayes(fit2)
sonuclar <- topTable(fit2, coef = "Tumor_vs_Normal", number = Inf, adjust.method = "BH")
print(head(sonuclar, 10))

#5. Platform Veritabani, Gen Sembolu Eslestirme ve Filtreleme
if (!is.null(eset_geo) && inherits(eset_geo, "ExpressionSet")) {
  feat <- fData(eset_geo)
  print(grep("symbol_gene|symbol", colnames(feat), ignore.case = TRUE, value = TRUE))
}

prob_idler <- rownames(sonuclar)
gen_sembolleri <- AnnotationDbi::mapIds(
  hgu133plus2.db,
  keys      = prob_idler,
  column    = "SYMBOL",
  keytype   = "PROBEID",
  multiVals = "first"
)

sonuclar$Gene_Symbol <- unname(gen_sembolleri[prob_idler])
sonuclar_temiz       <- subset(sonuclar, !is.na(Gene_Symbol) & Gene_Symbol != "")

anlamli_genler <- subset(sonuclar_temiz, adj.P.Val < 0.05 & abs(logFC) > 1)
up_genler      <- subset(anlamli_genler, logFC > 1)
down_genler    <- subset(anlamli_genler, logFC < -1)

print(head(up_genler[order(up_genler$adj.P.Val), c("Gene_Symbol", "logFC", "adj.P.Val")], 10))

#6. CSV Dosyalarinin Kaydedilmesi ve Dogrulama Okumasi 
anlamli_csv <- file.path(cikti_klasoru, "GSE15471_anlamli_genler.csv")
up_csv      <- file.path(cikti_klasoru, "GSE15471_up_genler.csv")
down_csv    <- file.path(cikti_klasoru, "GSE15471_down_genler.csv")

write.csv(anlamli_genler, anlamli_csv, row.names = TRUE)
write.csv(up_genler,      up_csv,      row.names = TRUE)
write.csv(down_genler,    down_csv,    row.names = TRUE)

up_genler_okunan   <- read.csv(up_csv,   row.names = 1)
down_genler_okunan <- read.csv(down_csv, row.names = 1)

print(nrow(up_genler_okunan))
print(head(up_genler_okunan, 5))
print(nrow(down_genler_okunan))