# 03 - GSE15471 VE GSE62452 ORTAK ADAY GENLER VE SIRALI PANEL (DUZELTILMIS)
# 0. Klasor Yollarinin Ayarlanmasi 
proje_kok <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (basename(proje_kok) == "scripts") {
  proje_kok <- dirname(proje_kok)
}

data_klasor    <- file.path(proje_kok, "Data")
datas_klasor   <- file.path(proje_kok, "datas")
sonuclar_eski  <- file.path(proje_kok, "Sonuclar")
results_klasor <- file.path(proje_kok, "results")

dir.create(results_klasor, recursive = TRUE, showWarnings = FALSE)

# Yardimci fonksiyon: dosyayi olasi klasorlerde arar
dosya_bul <- function(dosya_adi, klasorler) {
  aday_yollar <- file.path(klasorler, dosya_adi)
  mevcut <- aday_yollar[file.exists(aday_yollar)]
  if (length(mevcut) > 0) mevcut[1] else NA_character_
}

# Yardimci fonksiyon: tablodan tekil gen sembollerini ayiklar
sembol_ayikla <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(character(0))
  kolon <- if ("Gene_Symbol" %in% colnames(df)) {
    "Gene_Symbol"
  } else if ("Gene.Symbol" %in% colnames(df)) {
    "Gene.Symbol"
  } else {
    return(character(0))
  }
  parcalar <- unique(trimws(unlist(strsplit(as.character(df[[kolon]]), " ?/// ?| ?// ?|;"))))
  parcalar[!is.na(parcalar) & parcalar != "" & parcalar != "---"]
}

# Yardimci fonksiyon: her gen icin en guclu (en kucuk adj.P.Val) ozeti cikarir
kohort_gen_ozeti <- function(df, etiket) {
  kolon <- if ("Gene_Symbol" %in% colnames(df)) {
    "Gene_Symbol"
  } else if ("Gene.Symbol" %in% colnames(df)) {
    "Gene.Symbol"
  } else {
    stop(paste0(etiket, " tablosunda Gene_Symbol sutunu bulunamadi."))
  }
  
  df_temiz <- df[!is.na(df[[kolon]]) & df[[kolon]] != "", , drop = FALSE]
  gen_vektoru <- trimws(sapply(strsplit(as.character(df_temiz[[kolon]]), " ?/// ?| ?// ?|;"), function(x) {
    x <- trimws(x)
    x <- x[!is.na(x) & x != "" & x != "---"]
    if (length(x) > 0) x[1] else NA_character_
  }))
  df_temiz$.Gen <- gen_vektoru
  df_temiz <- df_temiz[!is.na(df_temiz$.Gen) & df_temiz$.Gen != "", , drop = FALSE]
  
  parcalar <- lapply(split(df_temiz, df_temiz$.Gen), function(alt) {
    alt <- alt[order(alt$adj.P.Val, -abs(alt$logFC)), , drop = FALSE]
    out <- data.frame(
      Gene_Symbol = alt$.Gen[1],
      logFC_val   = as.numeric(alt$logFC[1]),
      adjP_val    = as.numeric(alt$adj.P.Val[1]),
      stringsAsFactors = FALSE
    )
    colnames(out) <- c("Gene_Symbol", paste0("logFC_", etiket), paste0("adjP_", etiket))
    out
  })
  do.call(rbind, parcalar)
}

#1. GSE15471 Verilerinin Yuklenmesi 
up_15471_yolu      <- dosya_bul("GSE15471_up_genler.csv",      c(sonuclar_eski, results_klasor, proje_kok))
down_15471_yolu    <- dosya_bul("GSE15471_down_genler.csv",    c(sonuclar_eski, results_klasor, proje_kok))
anlamli_15471_yolu <- dosya_bul("GSE15471_anlamli_genler.csv", c(sonuclar_eski, results_klasor, proje_kok))
rds_15471_yolu     <- dosya_bul("GSE15471.rds",                c(data_klasor, datas_klasor, proje_kok))

d15471_up   <- if (!is.na(up_15471_yolu))   utils::read.csv(up_15471_yolu,   row.names = 1, stringsAsFactors = FALSE) else NULL
d15471_down <- if (!is.na(down_15471_yolu)) utils::read.csv(down_15471_yolu, row.names = 1, stringsAsFactors = FALSE) else NULL

if (!is.na(anlamli_15471_yolu)) {
  d15471_anlamli <- utils::read.csv(anlamli_15471_yolu, row.names = 1, stringsAsFactors = FALSE)
} else {
  d15471_anlamli <- rbind(d15471_up, d15471_down)
}

if (is.null(d15471_up) || is.null(d15471_down)) {
  stop("GSE15471_up_genler.csv veya GSE15471_down_genler.csv bulunamadi. Once 01. adimi calistirin.")
}

gse15471_up   <- sembol_ayikla(d15471_up)
gse15471_down <- sembol_ayikla(d15471_down)

#2. GSE62452 Verilerinin Yuklenmesi 
rds_62452_yolu <- dosya_bul("GSE62452_analiz_sonuclari.rds", c(datas_klasor, data_klasor, file.path(proje_kok, "results"), proje_kok))
stopifnot(!is.na(rds_62452_yolu))

rds_62452      <- readRDS(rds_62452_yolu)
up_62452_list  <- rds_62452$up_sembol_listesi
down_62452_list <- rds_62452$down_sembol_listesi
d62452_anlamli <- rds_62452$anlamli_genler

#3. Ayni Yonde Kesisen Genlerin Bulunmasi
ortak_up   <- sort(intersect(gse15471_up, up_62452_list))
ortak_down <- sort(intersect(gse15471_down, down_62452_list))
ortak_tum  <- c(ortak_up, ortak_down)

cat("\n--- KESISIM OZETI (GSE15471 & GSE62452) ---\n")
cat("GSE15471 UP:", length(gse15471_up), "| GSE62452 UP:", length(up_62452_list), "| Ortak UP:", length(ortak_up), "\n")
cat("GSE15471 DOWN:", length(gse15471_down), "| GSE62452 DOWN:", length(down_62452_list), "| Ortak DOWN:", length(ortak_down), "\n")
cat("Toplam ortak gen:", length(ortak_tum), "\n\n")

kesisim_df <- data.frame(
  Gene_Symbol = c(ortak_up, ortak_down),
  Yon         = c(rep("UP", length(ortak_up)), rep("DOWN", length(ortak_down))),
  stringsAsFactors = FALSE
)

kesisim_csv_yolu <- file.path(results_klasor, "ortak_aday_genler_GSE15471_GSE62452.csv")
utils::write.csv(kesisim_df, kesisim_csv_yolu, row.names = FALSE)
cat("Kesisim tablosu kaydedildi:", kesisim_csv_yolu, "\n")

#4. Her Iki Kohorttaki Degerlerin Ayri Ayri Birlestirilmesi ve Siralanmasi 
ozet_15471 <- kohort_gen_ozeti(d15471_anlamli, "15471")
ozet_62452 <- kohort_gen_ozeti(d62452_anlamli, "62452")

panel_aday <- merge(kesisim_df, ozet_15471, by = "Gene_Symbol", all.x = TRUE)
panel_aday <- merge(panel_aday, ozet_62452, by = "Gene_Symbol", all.x = TRUE)

panel_aday$ortalama_abs_logFC <- rowMeans(
  cbind(abs(panel_aday$logFC_15471), abs(panel_aday$logFC_62452)),
  na.rm = TRUE
)
panel_aday$en_buyuk_adjP <- pmax(
  panel_aday$adjP_15471,
  panel_aday$adjP_62452,
  na.rm = TRUE
)

panel_aday <- panel_aday[order(panel_aday$en_buyuk_adjP, -panel_aday$ortalama_abs_logFC), ]
rownames(panel_aday) <- NULL

aday_panel_yolu <- file.path(results_klasor, "aday_panel_sirali.csv")
utils::write.csv(panel_aday, aday_panel_yolu, row.names = FALSE)
cat("Sirali aday panel kaydedildi:", aday_panel_yolu, "\n\n")

cat("En guclu ilk 10 UP aday:\n")
print(head(subset(panel_aday, Yon == "UP"), 10))

cat("\nEn guclu ilk 10 DOWN aday:\n")
print(head(subset(panel_aday, Yon == "DOWN"), 10))