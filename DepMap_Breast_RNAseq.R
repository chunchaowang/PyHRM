# ══════════════════════════════════════════════════════════════════════════════
#  DepMap Breast Cancer & Non-Cancerous Breast Cell Lines — RNA-seq Download
#  Data source : DepMap (via Bioconductor depmap / ExperimentHub)
#  Output      : Long-format, wide-format CSV + metadata CSV
# ══════════════════════════════════════════════════════════════════════════════

# Clean slate & options
rm(list = ls()); invisible(gc())
options(stringsAsFactors = FALSE)

# 設定你想要的資料夾路徑（請改成你自己的位置，例如桌面或外部磁碟）
Sys.setenv(EXPERIMENT_HUB_CACHE = "/Volumes/CCW13/Wang Lab/Research/AI/DepMap/Breast Cancer/Test001/ExperimentHubCache")


# ── 1. 安裝 / 載入所需套件 ────────────────────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

bioc_pkgs <- c("depmap", "ExperimentHub")
cran_pkgs <- c("dplyr", "tidyr", "readr")

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, ask = FALSE)
}
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg)
}

suppressPackageStartupMessages({
  library(depmap)
  library(ExperimentHub)
  library(dplyr)
  library(tidyr)
  library(readr)
})

message("── 套件載入完成 ──────────────────────────────────────────────────────────")


# ── 2. 建立 ExperimentHub 連線（使用指定 cache 路徑）─────────────────────────
# Cache 路徑已由 EXPERIMENT_HUB_CACHE 環境變數指定，ExperimentHub() 會自動讀取
eh <- ExperimentHub(localHub = FALSE)
message("ExperimentHub cache 路徑：", hubCache(eh))


# ── 3. 查詢可用的 DepMap 版本 ─────────────────────────────────────────────────
# 列出 ExperimentHub 中所有 depmap 資源，供參考
depmap_resources <- query(eh, "depmap")
message("\n可用 DepMap 資源（前 20 筆）：")
print(head(as.data.frame(depmap_resources)[, c("title", "dataprovider", "rdataclass")], 20))


# ── 4. 下載 DepMap 細胞株元數據 ───────────────────────────────────────────────
message("\n正在下載細胞株元數據...")
meta <- depmap_metadata()

message("元數據欄位總覽：")
glimpse(meta)
message("元數據總細胞株數：", nrow(meta))

# 診斷：列出與 breast 相關的 lineage 及 primary_disease 組合
message("\n── 診斷：lineage 含 'breast' 的所有類別 ──────────────────────────────────")
print(
  meta %>%
    filter(grepl("breast", lineage, ignore.case = TRUE)) %>%
    count(lineage, primary_disease, sort = TRUE),
  n = Inf
)


# ── 5. 篩選目標細胞株 ─────────────────────────────────────────────────────────

## 5a. 乳癌細胞株（primary_disease == "Breast Cancer"）
breast_cancer_lines <- meta %>%
  filter(primary_disease == "Breast Cancer")

message("\n乳癌細胞株數量：", nrow(breast_cancer_lines))

## 5b. 非癌化乳腺細胞株
##     條件：lineage 含 "Breast"（不分大小寫），且 primary_disease ≠ "Breast Cancer"
##     常見代表：MCF10A、MCF12A、184A1、184B5、HMEC 等
non_cancer_breast_lines <- meta %>%
  filter(
    grepl("Breast", lineage, ignore.case = TRUE),
    primary_disease != "Breast Cancer"
  )

message("非癌化乳腺細胞株數量：", nrow(non_cancer_breast_lines))

if (nrow(non_cancer_breast_lines) > 0) {
  message("非癌化乳腺細胞株清單：")
  print(
    non_cancer_breast_lines %>%
      select(cell_line_name, primary_disease, lineage, lineage_subtype),
    n = Inf
  )
} else {
  message("注意：未找到非癌化乳腺細胞株，請確認 DepMap 版本或欄位名稱。")
}

## 5c. 合併兩組，加入 group 標籤
target_lines <- bind_rows(
  breast_cancer_lines    %>% mutate(group = "Breast_Cancer"),
  non_cancer_breast_lines %>% mutate(group = "Non_Cancer_Breast")
) %>%
  distinct(depmap_id, .keep_all = TRUE)

message("\n目標細胞株分組統計：")
print(table(target_lines$group))
message("目標細胞株總數：", nrow(target_lines))


# ── 6. 下載 RNA-seq TPM 數據（全庫）─────────────────────────────────────────
# rna_expression 欄位為 log2(TPM + 1)
message("\n正在下載 DepMap RNA-seq TPM 數據（全庫檔案較大，請稍候）...")
tpm_all <- depmap_TPM()

message("TPM 數據結構：")
glimpse(tpm_all)
message("全庫細胞株數：",  n_distinct(tpm_all$depmap_id))
message("全庫基因數  ：",  n_distinct(tpm_all$gene_name))


# ── 7. 篩選目標細胞株的 RNA-seq 記錄 ─────────────────────────────────────────
target_ids <- unique(target_lines$depmap_id)

tpm_filtered <- tpm_all %>%
  filter(depmap_id %in% target_ids)

message("\n篩選後記錄數 ：", nrow(tpm_filtered))
message("篩選後細胞株數：", n_distinct(tpm_filtered$depmap_id))
message("篩選後基因數  ：", n_distinct(tpm_filtered$gene_name))


# ── 8. 加入細胞株 annotation ──────────────────────────────────────────────────
tpm_annotated <- tpm_filtered %>%
  left_join(
    target_lines %>%
      select(depmap_id, cell_line_name, primary_disease,
             lineage, lineage_subtype, group),
    by = "depmap_id"
  )


# ── 9. 轉為寬格式（gene_name × cell line）────────────────────────────────────
# 欄名使用 depmap_id（唯一且無空格），搭配 metadata 可對應回細胞株名稱
tpm_wide <- tpm_annotated %>%
  select(gene_name, depmap_id, rna_expression) %>%
  pivot_wider(
    id_cols     = gene_name,
    names_from  = depmap_id,
    values_from = rna_expression
  )

message("\nWide-format 維度：",
        nrow(tpm_wide), " 基因  ×  ",
        ncol(tpm_wide) - 1, " 細胞株")


# ── 10. 建立輸出資料夾並儲存 CSV ──────────────────────────────────────────────
# 輸出資料夾：與 ExperimentHubCache 同層的 Output 子資料夾
output_dir <- file.path(
  dirname(Sys.getenv("EXPERIMENT_HUB_CACHE")),
  "Output"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
message("\n輸出資料夾：", output_dir)

# 10a. 長格式（含 annotation）
long_path <- file.path(output_dir, "DepMap_Breast_RNAseq_long.csv")
write_csv(tpm_annotated, long_path)
message("已儲存：", long_path)

# 10b. 寬格式（gene × cell line）
wide_path <- file.path(output_dir, "DepMap_Breast_RNAseq_wide.csv")
write_csv(tpm_wide, wide_path)
message("已儲存：", wide_path)

# 10c. 細胞株清單（含分組）
meta_path <- file.path(output_dir, "DepMap_Breast_metadata.csv")
write_csv(target_lines, meta_path)
message("已儲存：", meta_path)

message("\n══ 全部完成 ═════════════════════════════════════════════════════════════")
message("  DepMap_Breast_RNAseq_long.csv  — 長格式，含 cell line annotation")
message("  DepMap_Breast_RNAseq_wide.csv  — 寬格式：基因（列）× 細胞株（欄）")
message("  DepMap_Breast_metadata.csv     — 細胞株清單與 Breast_Cancer / Non_Cancer_Breast 分組")
message("  注意：rna_expression 值為 log2(TPM + 1)")
