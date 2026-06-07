# ==================================================================================================
# 【新手中文注释版说明】
# 这个文件是在原始 R 代码基础上增加中文说明后的版本。
# 原始代码行没有改动；新增内容均为以 # 开头的中文注释，不影响 R 运行。
#
# 【这个脚本主要做什么】
# 1. 自动下载并读取 GEO 转录组数据：GSE6054、GSE192709 和 GSE11393。
# 2. 读取你的网络毒理学交集基因文件，例如 Networkgenes.txt。
# 3. 在训练/发现队列中筛选候选关键基因。
# 4. 使用多种机器学习模型进行分类建模和基因优先级排序。
# 5. 在外部验证队列 GSE11393 中验证模型和候选基因表现。
# 6. 输出 CSV 结果表和 PNG/PDF 可视化图。
#
# 【运行前必须准备的文件】
# 1. 本 R 脚本文件。
# 2. 网络毒理学交集基因文件：Networkgenes.txt 或 NetworkToxicology_intersection_genes.txt。
#    文件格式：一列基因名，无表头，例如：
#    CXCR2
#    AKR1C1
#    PGR
#
# 【建议运行方式】
# 1. 把本 R 文件和 Networkgenes.txt 放在同一个文件夹。
# 2. 用 RStudio 打开本 R 文件。
# 3. 设置工作目录到本脚本所在文件夹，或直接从 RStudio 中 Source 运行。
# 4. 第一次运行会自动安装缺失的 R 包，可能需要较长时间。
# 5. 运行完成后查看 OUTPUT_DIR 指定的结果文件夹。
#
# 【特别提醒】
# 1. GEO 下载依赖网络环境，若下载失败，优先检查网络、代理、GEO 是否可访问。
# 2. GEOquery 和 sva 是可选包；如果没有安装成功，脚本内设计了 NCBI 直接下载或 limma 替代方案。
# 3. 机器学习结果适合解释为候选基因优先级筛选，不宜直接写成临床诊断模型。
# 4. 如果外部验证样本量很小，AUC、DCA、校准曲线等结果需要谨慎解释。
# ==================================================================================================

############################################################
# GEO transcriptome + network toxicology intersection genes
# Multi-machine-learning key gene identification framework
# Discovery/training: GSE6054 + GSE192709 baseline
# External validation: GSE11393
############################################################

# ==========================================================
# 【第0部分：用户参数设置】
# 这一部分是新手最常需要修改的地方。
# 主要包括：使用哪些 GEO 数据集、候选基因文件名、输出文件夹、交叉验证参数、差异分析阈值等。
# 如果你换成别的数据集，优先修改这里，而不是改后面的函数主体。
# 0. User configuration
# ==========================================================

# 【说明】这一段用于自动识别当前脚本所在目录。
# 如果你从 RStudio 运行脚本，它会尽量把工作目录设置到脚本所在文件夹。
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) > 0) {
  PROJECT_DIR <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  PROJECT_DIR <- getwd()
}
setwd(PROJECT_DIR)

# 【说明】设置随机种子，使机器学习中的随机过程尽量可重复。
set.seed(20260524)
options(timeout = max(1800, getOption("timeout")))

# 【说明】这里定义训练/发现队列使用的 GEO 数据集。
# 当前设置表示把 GSE6054 和 GSE192709 合并作为训练/发现数据。
TRAIN_GSE_IDS <- c("GSE6054", "GSE192709")
# 【说明】这里定义外部验证数据集。
# 外部验证集不参与训练，只用于检验模型或候选基因在独立数据中的表现。
EXTERNAL_VALIDATION_GSE <- "GSE11393"
GSE_IDS <- c(TRAIN_GSE_IDS, EXTERNAL_VALIDATION_GSE)
EXTERNAL_TRAIN_GSE <- paste(TRAIN_GSE_IDS, collapse = "+")

# 网络毒理学交集基因，一列基因名，无表头
# 【说明】脚本会优先寻找下面两个候选基因文件。
# 你只需要准备其中一个即可；推荐使用 Networkgenes.txt，放在脚本同一目录。
candidate_gene_files <- c(
  "Networkgenes.txt",
  "NetworkToxicology_intersection_genes.txt"
)
CANDIDATE_GENE_FILE <- candidate_gene_files[file.exists(candidate_gene_files)][1]
if (is.na(CANDIDATE_GENE_FILE)) {
  CANDIDATE_GENE_FILE <- candidate_gene_files[1]
}

# 期望样本数，用于检查自动分组是否正确
# 【说明】这里写的是每个 GEO 数据集预期识别出的 Disease 和 Control 样本数。
# 如果自动分组结果和这里不一致，脚本会停止并输出检查表，避免分组错误。
EXPECTED_COUNTS <- data.frame(
  GSE = c("GSE6054", "GSE192709", "GSE11393"),
  Disease = c(10, 10, 3),
  Control = c(13, 9, 3),
  stringsAsFactors = FALSE
)

# 如果自动分组失败，可以手动提供这个文件：
# GEO_sample_groups.csv
# 三列：GSE, SampleID, Group
# Group 只能是 Disease 或 Control
# 【说明】如果自动分组失败，可以手动创建 GEO_sample_groups.csv。
# 文件需要三列：GSE、SampleID、Group；Group 只能写 Disease 或 Control。
MANUAL_GROUP_FILE <- "GEO_sample_groups.csv"

# 【说明】所有结果表格和图片都会输出到这个文件夹。
# 如果你运行不同项目，建议修改成新的文件夹名，避免覆盖旧结果。
OUTPUT_DIR <- "GEO_FH_baseline_GSE6054_GSE192709_external_GSE11393_ML_results"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 机器学习筛选参数
TOP_N_RF <- 20
TOP_N_XGB <- 20
KEY_GENE_MIN_VOTE <- 3
# 【说明】交叉验证折数。5 表示把训练数据分成 5 份轮流验证。
# 小样本数据不要设置太高，否则每折样本过少。
CV_FOLDS <- 5
# 【说明】重复交叉验证次数。重复次数越多，结果越稳定，但运行时间越长。
CV_REPEATS <- 5
DCA_THRESHOLDS <- seq(0.01, 0.99, by = 0.01)
ENSEMBLE_COMBINATION_SIZES <- c(2, 3)
TOP_N_MODEL_PLOT <- 20

# 差异分析阈值
# 【说明】差异分析中调整后 P 值阈值。小于 0.05 通常认为统计学显著。
DEG_PADJ_CUTOFF <- 0.05
# 【说明】差异分析中 logFC 阈值。这里设置为 0.30，表示表达变化幅度门槛较温和。
DEG_LOGFC_CUTOFF <- 0.30


# ==========================================================
# 【第1部分：加载 R 包】
# 这里列出脚本需要用到的 CRAN 包、Bioconductor 包和可选包。
# 如果某个包没有安装，代码会尝试自动安装。
# 第一次运行可能耗时较长，属于正常现象。
# 1. Load packages
# ==========================================================

cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "stringr", "scales",
  "tibble", "forcats", "pheatmap", "glmnet",
  "randomForest", "e1071", "caret", "kernlab",
  "xgboost", "pROC"
)

model_cran_pkgs <- c(
  "MASS", "rpart", "nnet", "class"
)

bioc_pkgs <- c(
  "limma", "AnnotationDbi", "org.Hs.eg.db"
)

optional_bioc_pkgs <- c(
  "GEOquery", "sva"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
  library(pkg, character.only = TRUE)
}

for (pkg in model_cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
  library(pkg, character.only = TRUE)
}

for (pkg in optional_bioc_pkgs) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    library(pkg, character.only = TRUE)
  } else {
    message("Optional Bioconductor package not available, using fallback where needed: ", pkg)
  }
}


# ==========================================================
# 【第2部分：图形配色和主题】
# 这里定义论文图中使用的红蓝配色、分组颜色、批次颜色和 ggplot 主题。
# 修改这里可以统一改变所有输出图的风格。
# 2. Red-blue color palette and theme
# ==========================================================

color_con <- "#A9D1E8"
color_025 <- "#F6C1C3"
color_25  <- "#E68589"

group_colors <- c(
  "Control" = color_con,
  "Disease" = color_25
)

batch_colors <- c(
  "GSE6054" = "#7FB8D6",
  "GSE192709" = "#E6B85C",
  "GSE11393" = "#E68589"
)

theme_ml_style <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text.x = element_text(color = "black", size = base_size - 2, face = "bold"),
      axis.text.y = element_text(color = "black", size = base_size - 2),
      axis.title.x = element_text(color = "black", size = base_size, face = "bold"),
      axis.title.y = element_text(color = "black", size = base_size, face = "bold"),
      axis.line = element_line(color = "black", linewidth = 0.8),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      legend.title = element_text(color = "black", face = "bold"),
      legend.text = element_text(color = "black"),
      plot.title = element_text(color = "black", face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "black", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

save_plot <- function(p, filename, width = 7, height = 5.5) {
  ggsave(
    filename = file.path(OUTPUT_DIR, paste0(filename, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(OUTPUT_DIR, paste0(filename, ".pdf")),
    plot = p,
    width = width,
    height = height,
    bg = "white"
  )
}

safe_p <- function(p) {
  pmax(p, .Machine$double.xmin)
}


# ==========================================================
# 【第3部分：辅助函数】
# 这里是脚本的工具函数库。
# 包括：读取候选基因、判断是否需要 log2 转换、识别基因注释列、下载 GEO 文件、读取 GEO 矩阵、样本分组、AUC 计算、模型训练预测等。
# 新手通常不需要修改这里，除非 GEO 元数据分组规则识别失败。
# 3. Helper functions
# ==========================================================

# 【函数说明】读取网络毒理学交集基因文件，并把基因名统一转成大写，减少大小写不一致导致的匹配失败。
read_candidate_genes <- function(file) {
  if (!file.exists(file)) {
    stop(paste0("Candidate gene file not found: ", file))
  }
  
  x <- readLines(file, warn = FALSE)
  x <- trimws(x)
  x <- x[x != ""]
  x <- unlist(strsplit(x, "[,;\\t ]+"))
  x <- trimws(x)
  x <- x[x != ""]
  unique(toupper(x))
}

# 【函数说明】判断表达矩阵是否需要 log2 转换。若数值很大，通常说明是原始强度或 counts，需要转成 log2 尺度。
need_log2_transform <- function(expr) {
  qx <- quantile(expr, probs = c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
  if (qx[5] > 100 || qx[6] > 1000) {
    return(TRUE)
  } else {
    return(FALSE)
  }
}

# 【函数说明】在 GEO 平台注释表中自动寻找基因 symbol 列。
detect_symbol_column <- function(fdata) {
  cn <- colnames(fdata)
  hit <- grep("gene.?symbol|symbol", cn, ignore.case = TRUE, value = TRUE)
  
  hit <- hit[!grepl("id|accession|entrez", hit, ignore.case = TRUE)]
  
  if (length(hit) == 0) {
    return(NA_character_)
  }
  
  hit[1]
}

# 【函数说明】清洗基因名。如果一个探针对应多个基因，默认取第一个基因 symbol。
clean_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA
  
  x <- sapply(x, function(z) {
    if (is.na(z)) return(NA_character_)
    
    z <- gsub("///", ";", z)
    z <- gsub("//", ";", z)
    z <- gsub(",", ";", z)
    z <- gsub("\\s+;\\s+", ";", z)
    
    parts <- unlist(strsplit(z, ";"))
    parts <- trimws(parts)
    parts <- parts[parts != ""]
    
    if (length(parts) == 0) {
      return(NA_character_)
    }
    
    return(parts[1])
  })
  
  toupper(x)
}

GEO_CACHE_DIR <- file.path(OUTPUT_DIR, "geo_cache")
dir.create(GEO_CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

# 【函数说明】根据 GEO 编号生成 NCBI FTP 中 series 文件夹前缀。
geo_series_prefix <- function(gse_id) {
  paste0(substr(gse_id, 1, nchar(gse_id) - 3), "nnn")
}

# 【函数说明】生成 GEO series matrix 文件的下载链接。
geo_series_matrix_url <- function(gse_id) {
  paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/",
    geo_series_prefix(gse_id),
    "/",
    gse_id,
    "/matrix/",
    gse_id,
    "_series_matrix.txt.gz"
  )
}

# 【函数说明】根据 GPL 平台编号生成 NCBI FTP 中平台文件夹前缀。
geo_platform_prefix <- function(gpl_id) {
  paste0(substr(gpl_id, 1, nchar(gpl_id) - 3), "nnn")
}

# 【函数说明】生成 GEO 平台注释文件的下载链接。
geo_platform_annot_url <- function(gpl_id) {
  paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/",
    geo_platform_prefix(gpl_id),
    "/",
    gpl_id,
    "/annot/",
    gpl_id,
    ".annot.gz"
  )
}

# 【函数说明】提供 GSE192709 normalized counts 文件的下载地址。
gse192709_counts_url <- function() {
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE192nnn/GSE192709/suppl/GSE192709_normalized_counts.txt.gz"
}

# 【函数说明】下载 GEO 文件。如果文件已存在则跳过下载；如果下载中断，会尽量使用 curl 断点续传。
download_geo_file <- function(url, dest) {
  if (file.exists(dest) && file.info(dest)$size > 0) {
    return(dest)
  }
  
  tmp <- paste0(dest, ".tmp")
  
  curl_bin <- Sys.which("curl")
  if (nzchar(curl_bin)) {
    resume_args <- character(0)
    if (file.exists(tmp) && file.info(tmp)$size > 0) {
      resume_args <- c("-C", "-")
    }
    
    status <- system2(
      curl_bin,
      args = c(
        "-L",
        "--retry", "30",
        "--retry-all-errors",
        "--retry-delay", "5",
        "--connect-timeout", "60",
        resume_args,
        "-o", tmp,
        url
      )
    )
    
    if (status != 0) {
      stop("Failed to download GEO file with curl: ", url)
    }
  } else {
    download.file(url, tmp, mode = "wb", quiet = FALSE)
  }
  
  if (!file.exists(tmp) || file.info(tmp)$size == 0) {
    stop("Downloaded GEO file is empty: ", url)
  }
  
  file.rename(tmp, dest)
  dest
}

# 【函数说明】去掉 GEO matrix 文件中字段两端可能存在的引号。
trim_geo_quotes <- function(x) {
  gsub('^"|"$', "", x)
}

# 【函数说明】从 GEO series matrix 文本中提取样本元数据，例如样本编号、标题和分组信息。
read_geo_sample_metadata <- function(lines) {
  sample_lines <- lines[grepl("^!Sample_", lines)]
  parsed <- strsplit(sample_lines, "\t", fixed = TRUE)
  
  fields <- sub("^!", "", vapply(parsed, function(x) x[1], character(1)))
  values <- lapply(parsed, function(x) trim_geo_quotes(x[-1]))
  
  accession_idx <- which(fields == "Sample_geo_accession")[1]
  if (is.na(accession_idx)) {
    stop("Sample_geo_accession not found in GEO series matrix.")
  }
  
  sample_ids <- values[[accession_idx]]
  n_samples <- length(sample_ids)
  field_names <- make.unique(make.names(fields), sep = "_")
  
  pdata <- data.frame(row.names = sample_ids)
  for (i in seq_along(values)) {
    if (length(values[[i]]) == n_samples) {
      pdata[[field_names[i]]] <- values[[i]]
    }
  }
  
  pdata
}

# 【函数说明】读取 GEO series matrix 文件，返回表达矩阵、样本信息和平台编号。
read_geo_series_matrix <- function(gse_id, require_expr = TRUE) {
  matrix_file <- file.path(GEO_CACHE_DIR, paste0(gse_id, "_series_matrix.txt.gz"))
  download_geo_file(geo_series_matrix_url(gse_id), matrix_file)
  
  con <- gzfile(matrix_file, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  
  pdata <- read_geo_sample_metadata(lines)
  
  platform_line <- lines[grepl("^!Series_platform_id", lines)][1]
  platform_id <- NA_character_
  if (!is.na(platform_line)) {
    platform_values <- trim_geo_quotes(strsplit(platform_line, "\t", fixed = TRUE)[[1]][-1])
    platform_id <- platform_values[1]
  }
  
  if (!require_expr) {
    return(list(expr = NULL, pdata = pdata, platform_id = platform_id))
  }
  
  table_begin <- grep("^!series_matrix_table_begin", lines)
  table_end <- grep("^!series_matrix_table_end", lines)
  
  if (length(table_begin) == 0 || length(table_end) == 0) {
    stop("Expression table markers not found in GEO series matrix: ", gse_id)
  }
  
  table_lines <- lines[(table_begin[1] + 1):(table_end[1] - 1)]
  expr_df <- read.delim(
    text = paste(table_lines, collapse = "\n"),
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "\"",
    comment.char = ""
  )
  
  probe_id <- as.character(expr_df[[1]])
  expr <- as.matrix(data.frame(
    lapply(expr_df[-1], as.numeric),
    check.names = FALSE
  ))
  
  rownames(expr) <- probe_id
  colnames(expr) <- colnames(expr_df)[-1]
  
  pdata <- pdata[match(colnames(expr), rownames(pdata)), , drop = FALSE]
  if (!all(rownames(pdata) == colnames(expr))) {
    stop("Sample metadata order mismatch in GEO series matrix: ", gse_id)
  }
  
  list(expr = expr, pdata = pdata, platform_id = platform_id)
}

# 【函数说明】读取 GPL 平台注释文件，用于把探针 ID 映射到基因 symbol。
read_geo_platform_annotation <- function(gpl_id) {
  annot_file <- file.path(GEO_CACHE_DIR, paste0(gpl_id, ".annot.gz"))
  download_geo_file(geo_platform_annot_url(gpl_id), annot_file)
  
  con <- gzfile(annot_file, open = "rt")
  lines <- readLines(con, warn = FALSE)
  close(con)
  
  header_idx <- grep("^ID\t", lines)[1]
  if (is.na(header_idx)) {
    stop(gpl_id, " annotation header was not found.")
  }
  
  con <- gzfile(annot_file, open = "rt")
  on.exit(close(con), add = TRUE)
  
  fdata <- read.delim(
    con,
    skip = header_idx - 1,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  
  if (!"ID" %in% colnames(fdata)) {
    stop(gpl_id, " annotation does not contain an ID column.")
  }
  
  fdata$ID <- as.character(fdata$ID)
  fdata
}

# 【函数说明】标准化样本标题，主要用于匹配 GSE192709 normalized counts 的列名和 GEO 样本信息。
normalize_sample_title <- function(x) {
  x <- as.character(x)
  x <- gsub("^X0+", "X", x)
  x <- gsub("Ezet", "Eze", x, ignore.case = FALSE)
  x <- gsub("Statins", "Statin", x, ignore.case = FALSE)
  x
}

# 【函数说明】把 Ensembl gene ID 映射为人类基因 symbol，主要用于 RNA-seq 数据。
map_ensembl_to_symbol <- function(ensembl_ids) {
  ensembl_clean <- sub("\\..*$", "", as.character(ensembl_ids))
  
  if (
    !requireNamespace("AnnotationDbi", quietly = TRUE) ||
    !requireNamespace("org.Hs.eg.db", quietly = TRUE)
  ) {
    stop("GSE192709 requires AnnotationDbi and org.Hs.eg.db for Ensembl-to-symbol mapping.")
  }
  
  gene_symbol <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = unique(ensembl_clean),
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  )
  
  out <- as.character(gene_symbol[ensembl_clean])
  toupper(out)
}

# 【函数说明】专门读取和处理 GSE192709 的 normalized counts 文件，并映射为基因 symbol 表达矩阵。
load_gse192709_normalized_counts <- function() {
  gse_id <- "GSE192709"
  
  message("Downloading and processing ", gse_id, " normalized counts ...")
  
  series <- read_geo_series_matrix(gse_id, require_expr = FALSE)
  pdata <- series$pdata
  
  counts_file <- file.path(GEO_CACHE_DIR, "GSE192709_normalized_counts.txt.gz")
  download_geo_file(gse192709_counts_url(), counts_file)
  
  counts_con <- gzfile(counts_file, open = "rt")
  on.exit(close(counts_con), add = TRUE)
  
  counts_df <- read.delim(
    counts_con,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  
  if (ncol(counts_df) < 3) {
    stop("GSE192709 normalized counts file has too few columns.")
  }
  
  ensembl_id <- as.character(counts_df[[1]])
  expr <- as.matrix(data.frame(
    lapply(counts_df[-1], as.numeric),
    check.names = FALSE
  ))
  rownames(expr) <- ensembl_id
  colnames(expr) <- colnames(counts_df)[-1]
  
  title_col <- grep("^Sample_title$", colnames(pdata), value = TRUE)[1]
  if (is.na(title_col)) {
    stop("Sample_title column not found for GSE192709 metadata.")
  }
  
  count_title <- normalize_sample_title(colnames(expr))
  pdata_title <- normalize_sample_title(pdata[[title_col]])
  matched_samples <- rownames(pdata)[match(count_title, pdata_title)]
  
  if (any(is.na(matched_samples))) {
    stop(
      "Could not match GSE192709 normalized count columns to GEO sample metadata: ",
      paste(colnames(expr)[is.na(matched_samples)], collapse = ", ")
    )
  }
  
  colnames(expr) <- matched_samples
  
  gene_symbol <- map_ensembl_to_symbol(rownames(expr))
  keep <- !is.na(gene_symbol) & gene_symbol != ""
  expr <- expr[keep, , drop = FALSE]
  gene_symbol <- gene_symbol[keep]
  
  if (need_log2_transform(expr)) {
    expr <- log2(expr + 1)
  }
  
  expr_gene <- limma::avereps(expr, ID = gene_symbol)
  rownames(expr_gene) <- toupper(rownames(expr_gene))
  
  write.csv(
    pdata,
    file.path(OUTPUT_DIR, paste0(gse_id, "_sample_metadata_for_grouping.csv")),
    row.names = TRUE
  )
  
  list(
    gse = gse_id,
    expr = expr_gene,
    pdata = pdata,
    symbol_col = "Ensembl mapped with org.Hs.eg.db"
  )
}

# 【函数说明】不用 GEOquery，直接从 NCBI FTP 下载并解析 GEO 数据。
load_one_gse_from_ncbi <- function(gse_id) {
  
  message("Downloading and processing ", gse_id, " ...")
  
  series <- read_geo_series_matrix(gse_id)
  expr <- series$expr
  pdata <- series$pdata
  platform_id <- series$platform_id
  
  if (is.na(platform_id) || platform_id == "") {
    stop("GEO platform id was not detected for ", gse_id)
  }
  
  platform_annot <- read_geo_platform_annotation(platform_id)
  
  fdata <- platform_annot[match(rownames(expr), platform_annot$ID), , drop = FALSE]
  rownames(fdata) <- rownames(expr)
  
  write.csv(
    pdata,
    file.path(OUTPUT_DIR, paste0(gse_id, "_sample_metadata_for_grouping.csv")),
    row.names = TRUE
  )
  
  if (need_log2_transform(expr)) {
    expr <- log2(expr + 1)
  }
  
  symbol_col <- detect_symbol_column(fdata)
  
  if (is.na(symbol_col)) {
    stop(
      paste0(
        "No gene symbol column detected for ", gse_id,
        ". Please check platform annotation file: ",
        file.path(GEO_CACHE_DIR, paste0(platform_id, ".annot.gz"))
      )
    )
  }
  
  gene_symbol <- clean_gene_symbol(fdata[[symbol_col]])
  
  keep <- !is.na(gene_symbol) & gene_symbol != ""
  expr <- expr[keep, , drop = FALSE]
  gene_symbol <- gene_symbol[keep]
  
  expr_gene <- limma::avereps(expr, ID = gene_symbol)
  rownames(expr_gene) <- toupper(rownames(expr_gene))
  
  list(
    gse = gse_id,
    expr = expr_gene,
    pdata = pdata,
    symbol_col = symbol_col
  )
}

# 【函数说明】使用 GEOquery 下载并读取 GEO 数据。
load_one_gse_from_geoquery <- function(gse_id) {
  
  message("Downloading and processing ", gse_id, " with GEOquery ...")
  
  gset <- GEOquery::getGEO(
    gse_id,
    GSEMatrix = TRUE,
    AnnotGPL = TRUE
  )
  
  if (is.list(gset)) {
    ns <- sapply(gset, ncol)
    eset <- gset[[which.max(ns)]]
  } else {
    eset <- gset
  }
  
  expr <- Biobase::exprs(eset)
  pdata <- Biobase::pData(eset)
  fdata <- Biobase::fData(eset)
  
  write.csv(
    pdata,
    file.path(OUTPUT_DIR, paste0(gse_id, "_sample_metadata_for_grouping.csv")),
    row.names = TRUE
  )
  
  if (need_log2_transform(expr)) {
    expr <- log2(expr + 1)
  }
  
  symbol_col <- detect_symbol_column(fdata)
  
  if (is.na(symbol_col)) {
    stop(
      paste0(
        "No gene symbol column detected for ", gse_id,
        ". Please check annotation file: ",
        file.path(OUTPUT_DIR, paste0(gse_id, "_sample_metadata_for_grouping.csv"))
      )
    )
  }
  
  gene_symbol <- clean_gene_symbol(fdata[[symbol_col]])
  
  keep <- !is.na(gene_symbol) & gene_symbol != ""
  expr <- expr[keep, , drop = FALSE]
  gene_symbol <- gene_symbol[keep]
  
  expr_gene <- limma::avereps(expr, ID = gene_symbol)
  rownames(expr_gene) <- toupper(rownames(expr_gene))
  
  list(
    gse = gse_id,
    expr = expr_gene,
    pdata = pdata,
    symbol_col = symbol_col
  )
}

# 【函数说明】统一的数据读取入口。优先处理 GSE192709 的特殊 counts 文件，其余数据根据 GEOquery 是否可用选择读取方式。
load_one_gse <- function(gse_id) {
  if (gse_id == "GSE192709") {
    return(load_gse192709_normalized_counts())
  }
  
  if (
    requireNamespace("GEOquery", quietly = TRUE) &&
    requireNamespace("Biobase", quietly = TRUE)
  ) {
    tryCatch(
      load_one_gse_from_geoquery(gse_id),
      error = function(e) {
        message("GEOquery loading failed for ", gse_id, ": ", e$message)
        message("Falling back to direct NCBI GEO matrix parsing.")
        load_one_gse_from_ncbi(gse_id)
      }
    )
  } else {
    load_one_gse_from_ncbi(gse_id)
  }
}

# 【函数说明】根据 GEO 样本元数据中的关键词自动识别 Control 和 Disease 分组。
auto_group_samples <- function(gse_id, pdata) {
  
  phenotype_cols <- grep(
    "title|characteristics|source_name|description",
    colnames(pdata),
    ignore.case = TRUE,
    value = TRUE
  )
  
  if (length(phenotype_cols) == 0) {
    phenotype_cols <- colnames(pdata)
  }
  
  phenotype_text <- apply(
    pdata[, phenotype_cols, drop = FALSE],
    1,
    function(x) paste(x[!is.na(x)], collapse = " ")
  )
  phenotype_text <- tolower(phenotype_text)
  
  group <- rep(NA_character_, length(phenotype_text))
  
  if (gse_id == "GSE6054") {
    is_control <- grepl("control participant|\\bcontrol\\b", phenotype_text, ignore.case = TRUE)
    is_disease <- grepl("heterozygote fh|homozygote fh|heterozygot fh|homozygot fh|\\bfh\\b", phenotype_text, ignore.case = TRUE)
    
    group[is_control & !is_disease] <- "Control"
    group[is_disease & !is_control] <- "Disease"
    
    return(group)
  }
  
  if (gse_id == "GSE192709") {
    is_baseline_fh <- grepl("group:\\s*fh untreated", phenotype_text, ignore.case = TRUE) &
      grepl("visit:\\s*v1|_v1_", phenotype_text, ignore.case = TRUE)
    is_healthy <- grepl("healthy donor|disease state:\\s*healthy donor|_v0_", phenotype_text, ignore.case = TRUE)
    
    group[is_healthy] <- "Control"
    group[is_baseline_fh] <- "Disease"
    
    return(group)
  }
  
  if (gse_id == "GSE11393") {
    is_atv <- grepl("atorvastatin|\\batv\\b|after treatment", phenotype_text, ignore.case = TRUE)
    is_control <- grepl("control|healthy", phenotype_text, ignore.case = TRUE)
    is_disease <- grepl("familial combined hyperlipidemia|\\bfch\\b", phenotype_text, ignore.case = TRUE)
    
    group[!is_atv & is_control & !is_disease] <- "Control"
    group[!is_atv & is_disease] <- "Disease"
    
    return(group)
  }
  
  exclude_pattern <- "incidental lewy body|lewy body disease|\\bbr12\\b|stage 1-2|atorvastatin|\\batv\\b|after treatment"
  control_pattern <- "old control|disease state:\\s*control|\\bcontrol\\b|\\bctrl\\b|normal|healthy"
  disease_pattern <- "familial hypercholesterolemia|familial combined hyperlipidemia|\\bfch\\b|\\bfh\\b|parkinson'?s disease|disease state:\\s*parkinson|\\bpd\\b|\\bbr34\\b|\\bbr56\\b"
  
  is_excluded <- grepl(exclude_pattern, phenotype_text, ignore.case = TRUE)
  is_control <- grepl(control_pattern, phenotype_text, ignore.case = TRUE)
  is_disease <- grepl(disease_pattern, phenotype_text, ignore.case = TRUE)
  
  group[!is_excluded & is_control & !is_disease] <- "Control"
  group[!is_excluded & is_disease & !is_control] <- "Disease"
  
  group
}

# 【函数说明】生成每个样本的分组信息，并检查分组数量是否符合预期。
get_group_info <- function(gse_id, pdata) {
  
  sample_ids <- rownames(pdata)
  
  if (file.exists(MANUAL_GROUP_FILE)) {
    manual_df <- read.csv(MANUAL_GROUP_FILE, stringsAsFactors = FALSE)
    
    required_cols <- c("GSE", "SampleID", "Group")
    if (!all(required_cols %in% colnames(manual_df))) {
      stop("GEO_sample_groups.csv must contain columns: GSE, SampleID, Group")
    }
    
    tmp <- manual_df %>%
      filter(GSE == gse_id)
    
    if (nrow(tmp) > 0) {
      group <- tmp$Group[match(sample_ids, tmp$SampleID)]
    } else {
      group <- auto_group_samples(gse_id, pdata)
    }
    
  } else {
    group <- auto_group_samples(gse_id, pdata)
  }
  
  meta <- data.frame(
    GSE = gse_id,
    SampleID = sample_ids,
    Group = group,
    stringsAsFactors = FALSE
  )
  
  meta$Group <- factor(meta$Group, levels = c("Control", "Disease"))
  
  expected <- EXPECTED_COUNTS %>%
    filter(GSE == gse_id)
  
  n_disease <- sum(meta$Group == "Disease", na.rm = TRUE)
  n_control <- sum(meta$Group == "Control", na.rm = TRUE)
  
  if (
    nrow(expected) == 1 &&
    (n_disease != expected$Disease || n_control != expected$Control)
  ) {
    write.csv(
      data.frame(SampleID = sample_ids, pdata, Group_auto = group),
      file.path(OUTPUT_DIR, paste0(gse_id, "_CHECK_GROUPING_TABLE.csv")),
      row.names = FALSE
    )
    
    stop(
      paste0(
        "Grouping check failed for ", gse_id, ".\n",
        "Expected Disease/Control = ",
        expected$Disease, "/", expected$Control, "\n",
        "Detected Disease/Control = ",
        n_disease, "/", n_control, "\n",
        "Please check file: ",
        file.path(OUTPUT_DIR, paste0(gse_id, "_CHECK_GROUPING_TABLE.csv")),
        "\nIf needed, create GEO_sample_groups.csv with columns: GSE, SampleID, Group."
      )
    )
  }
  
  meta
}

# 【函数说明】把模型预测概率转换为 ROC 曲线数据框，用于后续绘图。
make_roc_df <- function(y_true, prob, model_name) {
  roc_obj <- pROC::roc(
    response = y_true,
    predictor = prob,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  
  data.frame(
    Model = model_name,
    FPR = 1 - roc_obj$specificities,
    Sensitivity = roc_obj$sensitivities,
    AUC = as.numeric(pROC::auc(roc_obj)),
    stringsAsFactors = FALSE
  )
}

# 【函数说明】安全计算 AUC。如果预测值无效或只有一个类别，会返回 NA，避免脚本中断。
calc_auc <- function(y_true, prob) {
  if (is.factor(y_true) || is.character(y_true)) {
    y <- ifelse(as.character(y_true) == "Disease", 1, 0)
  } else {
    y <- as.numeric(y_true)
  }
  
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  
  if (sum(ok) < 3 || length(unique(y[ok])) < 2) {
    return(NA_real_)
  }
  
  as.numeric(
    pROC::auc(
      pROC::roc(
        response = y[ok],
        predictor = prob[ok],
        levels = c(0, 1),
        direction = "<",
        quiet = TRUE
      )
    )
  )
}

# 【函数说明】用训练集均值和标准差对训练集、测试集同时标准化，避免测试集信息泄漏。
scale_with_training <- function(x_train, x_test) {
  x_train <- as.matrix(x_train)
  x_test <- as.matrix(x_test)
  
  center <- colMeans(x_train, na.rm = TRUE)
  scale_values <- apply(x_train, 2, stats::sd, na.rm = TRUE)
  scale_values[!is.finite(scale_values) | scale_values == 0] <- 1
  
  train_scaled <- sweep(sweep(x_train, 2, center, "-"), 2, scale_values, "/")
  test_scaled <- sweep(sweep(x_test, 2, center, "-"), 2, scale_values, "/")
  
  train_scaled <- as.data.frame(train_scaled)
  test_scaled <- as.data.frame(test_scaled)
  colnames(train_scaled) <- colnames(x_train)
  colnames(test_scaled) <- colnames(x_test)
  
  list(train = train_scaled, test = test_scaled)
}

# 【函数说明】安全运行模型预测。如果某个模型失败，会返回 NA 概率，避免整个流程崩溃。
safe_model_prob <- function(label, n, expr) {
  tryCatch(
    {
      out <- as.numeric(expr)
      if (length(out) != n) {
        stop("prediction length mismatch")
      }
      ok <- is.finite(out)
      out[ok] <- pmin(pmax(out[ok], 0), 1)
      out
    },
    error = function(e) {
      message(label, " failed: ", e$message)
      rep(NA_real_, n)
    }
  )
}

# 【函数说明】把分组统一转成 Control/Disease 因子格式。
make_binary_factor <- function(y) {
  factor(as.character(y), levels = c("Control", "Disease"))
}

# 【函数说明】把分组转换成 0/1，其中 Disease=1，Control=0。
make_binary_numeric <- function(y) {
  ifelse(as.character(y) == "Disease", 1, 0)
}

# 【函数说明】标准化模型输入矩阵，并把基因名转换成 R 可安全识别的列名。
prepare_model_matrices <- function(x_train_raw, x_test_raw) {
  scaled <- scale_with_training(x_train_raw, x_test_raw)
  safe_names <- make.unique(make.names(colnames(scaled$train)))
  colnames(scaled$train) <- safe_names
  colnames(scaled$test) <- safe_names
  scaled
}

# 【函数说明】把表达矩阵和分组标签合成 caret/公式模型常用的数据框。
make_model_frame <- function(x_train, y_train) {
  data.frame(
    Group = make_binary_factor(y_train),
    x_train,
    check.names = FALSE
  )
}

# 【函数说明】用简单的组间标准化均值差对基因排序，供小模型挑选有限特征。
select_ranked_features <- function(x_train, y_train, max_features = 8) {
  y <- make_binary_factor(y_train)
  
  scores <- vapply(
    colnames(x_train),
    function(feature) {
      value <- as.numeric(x_train[[feature]])
      disease_value <- value[y == "Disease"]
      control_value <- value[y == "Control"]
      pooled_sd <- stats::sd(value, na.rm = TRUE)
      
      if (!is.finite(pooled_sd) || pooled_sd == 0) {
        return(0)
      }
      
      abs(mean(disease_value, na.rm = TRUE) - mean(control_value, na.rm = TRUE)) / pooled_sd
    },
    numeric(1)
  )
  
  scores[!is.finite(scores)] <- 0
  ranked <- names(sort(scores, decreasing = TRUE))
  ranked[seq_len(min(max_features, length(ranked)))]
}

# 【函数说明】训练 LASSO 逻辑回归模型。
fit_lasso_model <- function(x_train, y_train) {
  y_train_bin <- ifelse(as.character(y_train) == "Disease", 1, 0)
  
  if (length(unique(y_train_bin)) < 2) {
    stop("LASSO requires both Disease and Control samples")
  }
  
  nfolds_inner <- min(5, length(y_train_bin))
  if (nfolds_inner < 3) {
    stop("LASSO requires at least 3 samples for cv.glmnet")
  }
  
  glmnet::cv.glmnet(
    x = as.matrix(x_train),
    y = y_train_bin,
    family = "binomial",
    alpha = 1,
    nfolds = nfolds_inner,
    type.measure = "deviance"
  )
}

# 【函数说明】用训练好的 LASSO 模型预测新样本为 Disease 的概率。
predict_lasso_model <- function(model, x_new) {
  as.numeric(
    predict(
      model,
      newx = as.matrix(x_new),
      s = "lambda.min",
      type = "response"
    )
  )
}

# 【函数说明】训练随机森林模型。
fit_rf_model <- function(x_train, y_train) {
  randomForest::randomForest(
    x = x_train,
    y = factor(y_train, levels = c("Control", "Disease")),
    ntree = 1000,
    importance = TRUE
  )
}

# 【函数说明】用随机森林模型预测 Disease 概率。
predict_rf_model <- function(model, x_new) {
  as.numeric(predict(model, x_new, type = "prob")[, "Disease"])
}

# 【函数说明】训练线性 SVM 模型。
fit_svm_model <- function(x_train, y_train, selected_features) {
  selected_features <- intersect(
    selected_features[!is.na(selected_features)],
    colnames(x_train)
  )
  
  if (length(selected_features) < 2) {
    stop("SVM requires at least 2 selected features")
  }
  
  e1071::svm(
    x = x_train[, selected_features, drop = FALSE],
    y = factor(y_train, levels = c("Control", "Disease")),
    kernel = "linear",
    probability = TRUE,
    scale = FALSE
  )
}

# 【函数说明】用 SVM 模型预测 Disease 概率。
predict_svm_model <- function(model, x_new, selected_features) {
  selected_features <- intersect(
    selected_features[!is.na(selected_features)],
    colnames(x_new)
  )
  
  pred <- predict(
    model,
    x_new[, selected_features, drop = FALSE],
    probability = TRUE
  )
  
  prob_mat <- attr(pred, "probabilities")
  if (is.null(prob_mat) || !"Disease" %in% colnames(prob_mat)) {
    stop("SVM probability column for Disease was not returned")
  }
  
  as.numeric(prob_mat[, "Disease"])
}

# 【函数说明】训练 XGBoost 二分类模型。
fit_xgb_model <- function(x_train, y_train) {
  y_train_bin <- ifelse(as.character(y_train) == "Disease", 1, 0)
  
  xgboost::xgboost(
    data = xgboost::xgb.DMatrix(
      data = as.matrix(x_train),
      label = y_train_bin
    ),
    objective = "binary:logistic",
    eval_metric = "auc",
    nrounds = 150,
    max_depth = 2,
    eta = 0.05,
    subsample = 0.85,
    colsample_bytree = 0.85,
    verbose = 0
  )
}

# 【函数说明】用 XGBoost 模型预测 Disease 概率。
predict_xgb_model <- function(model, x_new) {
  as.numeric(
    predict(
      model,
      xgboost::xgb.DMatrix(data = as.matrix(x_new))
    )
  )
}

# 【函数说明】训练不同 alpha 的 glmnet 模型，alpha=0 是 Ridge，alpha=0.5 是 Elastic Net。
fit_glmnet_alpha_model <- function(x_train, y_train, alpha_value, model_label) {
  y_train_bin <- make_binary_numeric(y_train)
  
  if (length(unique(y_train_bin)) < 2) {
    stop(model_label, " requires both Disease and Control samples")
  }
  
  nfolds_inner <- min(5, min(table(y_train_bin)))
  if (nfolds_inner < 3) {
    stop(model_label, " requires at least 3 samples in each class for cv.glmnet")
  }
  
  glmnet::cv.glmnet(
    x = as.matrix(x_train),
    y = y_train_bin,
    family = "binomial",
    alpha = alpha_value,
    nfolds = nfolds_inner,
    type.measure = "deviance"
  )
}

# 【函数说明】用 glmnet 模型预测 Disease 概率。
predict_glmnet_alpha_model <- function(model, x_new) {
  as.numeric(
    predict(
      model,
      newx = as.matrix(x_new),
      s = "lambda.min",
      type = "response"
    )
  )
}

# 【函数说明】训练普通逻辑回归模型。为防止小样本过拟合，会先限制特征数量。
fit_logistic_model <- function(x_train, y_train) {
  max_features <- min(
    8,
    ncol(x_train),
    max(1, floor((nrow(x_train) - 2) / 2))
  )
  selected_features <- select_ranked_features(x_train, y_train, max_features)
  
  if (length(selected_features) < 1) {
    stop("Logistic regression requires at least 1 feature")
  }
  
  train_df <- make_model_frame(
    x_train[, selected_features, drop = FALSE],
    y_train
  )
  
  model <- suppressWarnings(
    stats::glm(
      Group ~ .,
      data = train_df,
      family = stats::binomial()
    )
  )
  
  list(model = model, features = selected_features)
}

# 【函数说明】用普通逻辑回归模型预测 Disease 概率。
predict_logistic_model <- function(model_obj, x_new) {
  as.numeric(
    stats::predict(
      model_obj$model,
      newdata = x_new[, model_obj$features, drop = FALSE],
      type = "response"
    )
  )
}

# 【函数说明】训练用于评估的线性 SVM 模型。如果预设特征不足，会自动选择排名靠前的特征。
fit_svm_linear_eval_model <- function(x_train, y_train, selected_features) {
  selected_features <- intersect(
    selected_features[!is.na(selected_features)],
    colnames(x_train)
  )
  
  if (length(selected_features) < 2) {
    selected_features <- select_ranked_features(
      x_train,
      y_train,
      max_features = min(8, ncol(x_train))
    )
  }
  
  if (length(selected_features) < 2) {
    stop("SVM linear requires at least 2 selected features")
  }
  
  model <- e1071::svm(
    x = x_train[, selected_features, drop = FALSE],
    y = make_binary_factor(y_train),
    kernel = "linear",
    probability = TRUE,
    scale = FALSE
  )
  
  list(model = model, features = selected_features)
}

# 【函数说明】预测 SVM 评估模型的 Disease 概率。
predict_svm_eval_model <- function(model_obj, x_new) {
  pred <- predict(
    model_obj$model,
    x_new[, model_obj$features, drop = FALSE],
    probability = TRUE
  )
  
  prob_mat <- attr(pred, "probabilities")
  if (is.null(prob_mat) || !"Disease" %in% colnames(prob_mat)) {
    stop("SVM probability column for Disease was not returned")
  }
  
  as.numeric(prob_mat[, "Disease"])
}

# 【函数说明】训练径向核 SVM 模型。
fit_svm_radial_model <- function(x_train, y_train) {
  e1071::svm(
    x = x_train,
    y = make_binary_factor(y_train),
    kernel = "radial",
    probability = TRUE,
    scale = FALSE,
    gamma = 1 / max(1, ncol(x_train)),
    cost = 1
  )
}

# 【函数说明】训练 kNN 模型。kNN 对样本量较敏感，因此这里会自动选择较小的 k。
fit_knn_model <- function(x_train, y_train) {
  selected_features <- select_ranked_features(
    x_train,
    y_train,
    max_features = min(8, ncol(x_train))
  )
  
  if (length(selected_features) < 1) {
    stop("kNN requires at least 1 feature")
  }
  
  k_value <- min(5, floor(sqrt(nrow(x_train))))
  if (k_value %% 2 == 0) {
    k_value <- k_value - 1
  }
  k_value <- max(1, k_value)
  
  list(
    train = as.matrix(x_train[, selected_features, drop = FALSE]),
    y = make_binary_factor(y_train),
    features = selected_features,
    k = k_value
  )
}

# 【函数说明】用 kNN 模型预测 Disease 概率。
predict_knn_model <- function(model_obj, x_new) {
  pred <- class::knn(
    train = model_obj$train,
    test = as.matrix(x_new[, model_obj$features, drop = FALSE]),
    cl = model_obj$y,
    k = model_obj$k,
    prob = TRUE
  )
  
  pred_prob <- as.numeric(attr(pred, "prob"))
  if (length(pred_prob) != length(pred)) {
    stop("kNN probability was not returned")
  }
  
  ifelse(as.character(pred) == "Disease", pred_prob, 1 - pred_prob)
}

# 【函数说明】训练朴素贝叶斯分类器。
fit_naive_bayes_model <- function(x_train, y_train) {
  e1071::naiveBayes(
    x = x_train,
    y = make_binary_factor(y_train),
    laplace = 1
  )
}

# 【函数说明】用朴素贝叶斯模型预测 Disease 概率。
predict_naive_bayes_model <- function(model, x_new) {
  prob_mat <- predict(model, x_new, type = "raw")
  
  if (is.null(prob_mat) || !"Disease" %in% colnames(prob_mat)) {
    stop("Naive Bayes probability column for Disease was not returned")
  }
  
  as.numeric(prob_mat[, "Disease"])
}

# 【函数说明】训练简单神经网络模型。为了适应小样本，网络规模设置得较小。
fit_nnet_model <- function(x_train, y_train) {
  selected_features <- select_ranked_features(
    x_train,
    y_train,
    max_features = min(8, ncol(x_train))
  )
  y_train_bin <- make_binary_numeric(y_train)
  
  if (length(selected_features) < 1 || length(unique(y_train_bin)) < 2) {
    stop("Neural network requires both classes and at least 1 feature")
  }
  
  model <- suppressWarnings(
    nnet::nnet(
      x = as.matrix(x_train[, selected_features, drop = FALSE]),
      y = y_train_bin,
      size = min(3, max(1, length(selected_features))),
      rang = 0.1,
      decay = 0.1,
      maxit = 800,
      trace = FALSE,
      linout = FALSE,
      entropy = TRUE,
      MaxNWts = 10000
    )
  )
  
  list(model = model, features = selected_features)
}

# 【函数说明】用神经网络模型预测 Disease 概率。
predict_nnet_model <- function(model_obj, x_new) {
  as.numeric(
    stats::predict(
      model_obj$model,
      as.matrix(x_new[, model_obj$features, drop = FALSE]),
      type = "raw"
    )
  )
}

# 【函数说明】训练决策树模型。
fit_rpart_model <- function(x_train, y_train) {
  train_df <- make_model_frame(x_train, y_train)
  
  rpart::rpart(
    Group ~ .,
    data = train_df,
    method = "class",
    control = rpart::rpart.control(
      cp = 0.01,
      minsplit = max(4, min(10, floor(nrow(x_train) / 3))),
      minbucket = 2
    )
  )
}

# 【函数说明】用决策树模型预测 Disease 概率。
predict_rpart_model <- function(model, x_new) {
  prob_mat <- stats::predict(model, x_new, type = "prob")
  
  if (is.null(prob_mat) || !"Disease" %in% colnames(prob_mat)) {
    stop("Decision tree probability column for Disease was not returned")
  }
  
  as.numeric(prob_mat[, "Disease"])
}

# 【函数说明】训练 LDA 线性判别分析模型。小样本下限制特征数量以降低奇异矩阵风险。
fit_lda_model <- function(x_train, y_train) {
  y_factor <- make_binary_factor(y_train)
  max_features <- min(
    5,
    ncol(x_train),
    max(1, nrow(x_train) - length(levels(y_factor)) - 1),
    max(1, min(table(y_factor)) - 1)
  )
  selected_features <- select_ranked_features(x_train, y_train, max_features)
  
  if (length(selected_features) < 1) {
    stop("LDA requires at least 1 feature")
  }
  
  train_df <- make_model_frame(
    x_train[, selected_features, drop = FALSE],
    y_train
  )
  
  model <- MASS::lda(Group ~ ., data = train_df, tol = 1e-4)
  
  list(model = model, features = selected_features)
}

# 【函数说明】用 LDA 模型预测 Disease 概率。
predict_lda_model <- function(model_obj, x_new) {
  pred <- stats::predict(
    model_obj$model,
    x_new[, model_obj$features, drop = FALSE]
  )
  
  if (is.null(pred$posterior) || !"Disease" %in% colnames(pred$posterior)) {
    stop("LDA probability column for Disease was not returned")
  }
  
  as.numeric(pred$posterior[, "Disease"])
}

# 【函数说明】训练 QDA 二次判别分析模型。QDA 对样本量要求更高，因此这里限制特征数量。
fit_qda_model <- function(x_train, y_train) {
  y_factor <- make_binary_factor(y_train)
  min_class_n <- min(table(y_factor))
  
  if (min_class_n < 3) {
    stop("QDA requires at least 3 samples in each class")
  }
  
  max_features <- min(3, ncol(x_train), max(1, min_class_n - 2))
  selected_features <- select_ranked_features(x_train, y_train, max_features)
  
  if (length(selected_features) < 1) {
    stop("QDA requires at least 1 feature")
  }
  
  train_df <- make_model_frame(
    x_train[, selected_features, drop = FALSE],
    y_train
  )
  
  model <- MASS::qda(Group ~ ., data = train_df, method = "mle")
  
  list(model = model, features = selected_features)
}

# 【函数说明】用 QDA 模型预测 Disease 概率。
predict_qda_model <- function(model_obj, x_new) {
  pred <- stats::predict(
    model_obj$model,
    x_new[, model_obj$features, drop = FALSE]
  )
  
  if (is.null(pred$posterior) || !"Disease" %in% colnames(pred$posterior)) {
    stop("QDA probability column for Disease was not returned")
  }
  
  as.numeric(pred$posterior[, "Disease"])
}

# 【函数说明】列出所有基础模型名称。
get_base_model_names <- function() {
  c(
    "LASSO",
    "Ridge",
    "Elastic Net",
    "Logistic Regression",
    "Random Forest",
    "SVM Linear",
    "SVM Radial",
    "XGBoost",
    "kNN",
    "Naive Bayes",
    "Neural Net",
    "Decision Tree",
    "LDA",
    "QDA"
  )
}

# 【函数说明】生成不同基础模型组合的集成模型表。
build_ensemble_combination_table <- function(
    base_model_names,
    combination_sizes = ENSEMBLE_COMBINATION_SIZES
) {
  rows <- list()
  
  for (size_value in combination_sizes) {
    if (length(base_model_names) < size_value) {
      next
    }
    
    combinations <- utils::combn(base_model_names, size_value, simplify = FALSE)
    
    rows[[length(rows) + 1]] <- data.frame(
      Model = sprintf("ENS%d_%03d", size_value, seq_along(combinations)),
      ModelType = "Mean probability ensemble",
      CombinationSize = size_value,
      Components = vapply(
        combinations,
        function(x) paste(x, collapse = " | "),
        character(1)
      ),
      stringsAsFactors = FALSE
    )
  }
  
  if (length(rows) == 0) {
    return(
      data.frame(
        Model = character(0),
        ModelType = character(0),
        CombinationSize = integer(0),
        Components = character(0),
        stringsAsFactors = FALSE
      )
    )
  }
  
  dplyr::bind_rows(rows)
}

# 【函数说明】生成基础模型和集成模型的总登记表，便于后续统一评估。
make_model_registry_df <- function(base_model_names) {
  dplyr::bind_rows(
    data.frame(
      Model = base_model_names,
      ModelType = "Base model",
      CombinationSize = 1,
      Components = base_model_names,
      stringsAsFactors = FALSE
    ),
    build_ensemble_combination_table(base_model_names)
  )
}

# 【函数说明】把多个基础模型的预测概率求平均，形成简单平均集成模型。
make_ensemble_predictions <- function(base_prob_df, combination_table) {
  if (nrow(combination_table) == 0) {
    return(data.frame(check.names = FALSE))
  }
  
  combo_list <- lapply(seq_len(nrow(combination_table)), function(i) {
    components <- strsplit(
      combination_table$Components[i],
      " | ",
      fixed = TRUE
    )[[1]]
    
    missing_components <- setdiff(components, colnames(base_prob_df))
    if (length(missing_components) > 0) {
      return(rep(NA_real_, nrow(base_prob_df)))
    }
    
    component_prob <- as.matrix(base_prob_df[, components, drop = FALSE])
    out <- rowMeans(component_prob, na.rm = FALSE)
    out[!is.finite(out)] <- NA_real_
    out
  })
  
  out_df <- as.data.frame(combo_list, check.names = FALSE)
  names(out_df) <- combination_table$Model
  out_df
}

# 【函数说明】训练一整套基础模型，并对测试集输出 Disease 概率。
fit_predict_base_model_set <- function(x_train_raw, y_train, x_test_raw, svm_features) {
  scaled <- prepare_model_matrices(x_train_raw, x_test_raw)
  n_test <- nrow(scaled$test)
  
  lasso_prob_eval <- safe_model_prob(
    "LASSO evaluation",
    n_test,
    {
      model <- fit_lasso_model(scaled$train, y_train)
      predict_lasso_model(model, scaled$test)
    }
  )
  
  ridge_prob_eval <- safe_model_prob(
    "Ridge evaluation",
    n_test,
    {
      model <- fit_glmnet_alpha_model(scaled$train, y_train, 0, "Ridge")
      predict_glmnet_alpha_model(model, scaled$test)
    }
  )
  
  elastic_net_prob_eval <- safe_model_prob(
    "Elastic Net evaluation",
    n_test,
    {
      model <- fit_glmnet_alpha_model(scaled$train, y_train, 0.5, "Elastic Net")
      predict_glmnet_alpha_model(model, scaled$test)
    }
  )
  
  logistic_prob_eval <- safe_model_prob(
    "Logistic Regression evaluation",
    n_test,
    {
      model <- fit_logistic_model(scaled$train, y_train)
      predict_logistic_model(model, scaled$test)
    }
  )
  
  rf_prob_eval <- safe_model_prob(
    "Random Forest evaluation",
    n_test,
    {
      model <- fit_rf_model(scaled$train, y_train)
      predict_rf_model(model, scaled$test)
    }
  )
  
  svm_linear_prob_eval <- safe_model_prob(
    "SVM Linear evaluation",
    n_test,
    {
      model <- fit_svm_linear_eval_model(scaled$train, y_train, svm_features)
      predict_svm_eval_model(model, scaled$test)
    }
  )
  
  svm_radial_prob_eval <- safe_model_prob(
    "SVM Radial evaluation",
    n_test,
    {
      model <- fit_svm_radial_model(scaled$train, y_train)
      predict_svm_eval_model(list(model = model, features = colnames(scaled$train)), scaled$test)
    }
  )
  
  xgb_prob_eval <- safe_model_prob(
    "XGBoost evaluation",
    n_test,
    {
      model <- fit_xgb_model(scaled$train, y_train)
      predict_xgb_model(model, scaled$test)
    }
  )
  
  knn_prob_eval <- safe_model_prob(
    "kNN evaluation",
    n_test,
    {
      model <- fit_knn_model(scaled$train, y_train)
      predict_knn_model(model, scaled$test)
    }
  )
  
  naive_bayes_prob_eval <- safe_model_prob(
    "Naive Bayes evaluation",
    n_test,
    {
      model <- fit_naive_bayes_model(scaled$train, y_train)
      predict_naive_bayes_model(model, scaled$test)
    }
  )
  
  nnet_prob_eval <- safe_model_prob(
    "Neural Net evaluation",
    n_test,
    {
      model <- fit_nnet_model(scaled$train, y_train)
      predict_nnet_model(model, scaled$test)
    }
  )
  
  rpart_prob_eval <- safe_model_prob(
    "Decision Tree evaluation",
    n_test,
    {
      model <- fit_rpart_model(scaled$train, y_train)
      predict_rpart_model(model, scaled$test)
    }
  )
  
  lda_prob_eval <- safe_model_prob(
    "LDA evaluation",
    n_test,
    {
      model <- fit_lda_model(scaled$train, y_train)
      predict_lda_model(model, scaled$test)
    }
  )
  
  qda_prob_eval <- safe_model_prob(
    "QDA evaluation",
    n_test,
    {
      model <- fit_qda_model(scaled$train, y_train)
      predict_qda_model(model, scaled$test)
    }
  )
  
  out <- data.frame(
    LASSO = lasso_prob_eval,
    Ridge = ridge_prob_eval,
    ElasticNet = elastic_net_prob_eval,
    LogisticRegression = logistic_prob_eval,
    RandomForest = rf_prob_eval,
    SVMLinear = svm_linear_prob_eval,
    SVMRadial = svm_radial_prob_eval,
    XGBoost = xgb_prob_eval,
    kNN = knn_prob_eval,
    NaiveBayes = naive_bayes_prob_eval,
    NeuralNet = nnet_prob_eval,
    DecisionTree = rpart_prob_eval,
    LDA = lda_prob_eval,
    QDA = qda_prob_eval,
    check.names = FALSE
  )
  names(out) <- get_base_model_names()
  
  out
}

# 【函数说明】在基础模型基础上进一步生成平均集成模型预测。
fit_predict_model_set <- function(x_train_raw, y_train, x_test_raw, svm_features) {
  base_prob_df <- fit_predict_base_model_set(
    x_train_raw = x_train_raw,
    y_train = y_train,
    x_test_raw = x_test_raw,
    svm_features = svm_features
  )
  
  ensemble_table <- build_ensemble_combination_table(colnames(base_prob_df))
  ensemble_prob_df <- make_ensemble_predictions(base_prob_df, ensemble_table)
  
  cbind(base_prob_df, ensemble_prob_df)
}

# 【函数说明】生成分层交叉验证折，保证每折尽量同时包含 Control 和 Disease。
make_stratified_folds <- function(y, k = 5, repeats = 1) {
  y <- factor(y)
  class_counts <- table(y)
  k <- min(k, min(class_counts))
  
  if (k < 2) {
    stop("Cross-validation requires at least two samples in each class")
  }
  
  folds <- list()
  
  for (rep_id in seq_len(repeats)) {
    idx_by_class <- split(seq_along(y), y)
    
    fold_indices_by_class <- lapply(idx_by_class, function(idx) {
      idx <- sample(idx)
      split(idx, rep(seq_len(k), length.out = length(idx)))
    })
    
    for (fold_id in seq_len(k)) {
      test_idx <- unlist(
        lapply(
          fold_indices_by_class,
          function(x) x[[as.character(fold_id)]]
        ),
        use.names = FALSE
      )
      
      folds[[length(folds) + 1]] <- list(
        Repeat = rep_id,
        Fold = fold_id,
        TestIndex = sort(test_idx)
      )
    }
  }
  
  folds
}

# 【函数说明】执行重复交叉验证，并保存每个样本在验证折中的预测概率。
make_cv_predictions <- function(x_raw, y, sample_meta, svm_features, k = 5, repeats = 1) {
  folds <- make_stratified_folds(y, k = k, repeats = repeats)
  rows <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    test_idx <- folds[[i]]$TestIndex
    train_idx <- setdiff(seq_len(nrow(x_raw)), test_idx)
    
    prob_df <- fit_predict_model_set(
      x_train_raw = x_raw[train_idx, , drop = FALSE],
      y_train = y[train_idx],
      x_test_raw = x_raw[test_idx, , drop = FALSE],
      svm_features = svm_features
    )
    
    rows[[i]] <- cbind(
      data.frame(
        Repeat = folds[[i]]$Repeat,
        Fold = folds[[i]]$Fold,
        SampleID = sample_meta$SampleID[test_idx],
        GSE = sample_meta$GSE[test_idx],
        Group = sample_meta$Group[test_idx],
        Y = ifelse(as.character(y[test_idx]) == "Disease", 1, 0),
        stringsAsFactors = FALSE
      ),
      prob_df
    )
  }
  
  dplyr::bind_rows(rows)
}

# 【函数说明】汇总每个模型在预测结果中的 AUC。
summarise_prediction_auc <- function(pred_df, model_cols, auc_col) {
  long_df <- pred_df %>%
    pivot_longer(
      cols = all_of(model_cols),
      names_to = "Model",
      values_to = "Probability"
    )
  
  out <- long_df %>%
    group_by(Model) %>%
    summarise(AUC = calc_auc(Y, Probability), .groups = "drop")
  
  names(out)[names(out) == "AUC"] <- auc_col
  out
}

# 【函数说明】计算决策曲线分析 DCA 所需的净获益数据。
make_dca_df <- function(y_true, prob_df, thresholds = DCA_THRESHOLDS, cohort = "External validation") {
  if (is.factor(y_true) || is.character(y_true)) {
    y <- ifelse(as.character(y_true) == "Disease", 1, 0)
  } else {
    y <- as.numeric(y_true)
  }
  
  prob_df <- as.data.frame(prob_df, check.names = FALSE)
  
  curve_rows <- lapply(names(prob_df), function(predictor_name) {
    prob <- as.numeric(prob_df[[predictor_name]])
    ok <- is.finite(prob) & !is.na(y)
    prob <- prob[ok]
    y_ok <- y[ok]
    n <- length(y_ok)
    
    if (n == 0) {
      return(NULL)
    }
    
    do.call(
      rbind,
      lapply(thresholds, function(threshold) {
        pred_positive <- prob >= threshold
        tp <- sum(pred_positive & y_ok == 1)
        fp <- sum(pred_positive & y_ok == 0)
        net_benefit <- tp / n - fp / n * threshold / (1 - threshold)
        
        data.frame(
          Cohort = cohort,
          Predictor = predictor_name,
          Threshold = threshold,
          NetBenefit = net_benefit,
          N = n,
          stringsAsFactors = FALSE
        )
      })
    )
  })
  
  curve_df <- dplyr::bind_rows(curve_rows)
  
  ok_y <- !is.na(y)
  prevalence <- mean(y[ok_y] == 1)
  n_y <- sum(ok_y)
  
  treat_all <- data.frame(
    Cohort = cohort,
    Predictor = "Treat all",
    Threshold = thresholds,
    NetBenefit = prevalence - (1 - prevalence) * thresholds / (1 - thresholds),
    N = n_y,
    stringsAsFactors = FALSE
  )
  
  treat_none <- data.frame(
    Cohort = cohort,
    Predictor = "Treat none",
    Threshold = thresholds,
    NetBenefit = 0,
    N = n_y,
    stringsAsFactors = FALSE
  )
  
  dplyr::bind_rows(curve_df, treat_all, treat_none)
}

# 【函数说明】针对单个基因构建简单逻辑回归模型，并在外部验证集输出预测概率。
make_gene_validation_probabilities <- function(x_train_raw, y_train, x_test_raw, genes) {
  genes <- intersect(genes, colnames(x_train_raw))
  scaled <- scale_with_training(
    x_train_raw[, genes, drop = FALSE],
    x_test_raw[, genes, drop = FALSE]
  )
  
  y_train_bin <- ifelse(as.character(y_train) == "Disease", 1, 0)
  
  prob_list <- lapply(genes, function(gene) {
    safe_model_prob(
      paste0("DCA gene ", gene),
      nrow(scaled$test),
      {
        fit <- suppressWarnings(
          glm(
            y ~ x,
            data = data.frame(
              y = y_train_bin,
              x = as.numeric(scaled$train[[gene]])
            ),
            family = binomial()
          )
        )
        
        as.numeric(
          predict(
            fit,
            newdata = data.frame(x = as.numeric(scaled$test[[gene]])),
            type = "response"
          )
        )
      }
    )
  })
  
  out <- as.data.frame(prob_list, check.names = FALSE)
  names(out) <- genes
  out
}

# 【函数说明】同时生成单基因模型在训练集和验证集中的预测概率，用于 ROC 或 DCA 分析。
make_gene_training_and_validation_probabilities <- function(x_train_raw, y_train, x_test_raw, genes) {
  genes <- intersect(genes, colnames(x_train_raw))
  scaled <- scale_with_training(
    x_train_raw[, genes, drop = FALSE],
    x_test_raw[, genes, drop = FALSE]
  )
  
  y_train_bin <- ifelse(as.character(y_train) == "Disease", 1, 0)
  
  train_prob_list <- list()
  test_prob_list <- list()
  
  for (gene in genes) {
    fit <- tryCatch(
      suppressWarnings(
        glm(
          y ~ x,
          data = data.frame(
            y = y_train_bin,
            x = as.numeric(scaled$train[[gene]])
          ),
          family = binomial()
        )
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      train_prob_list[[gene]] <- rep(NA_real_, nrow(scaled$train))
      test_prob_list[[gene]] <- rep(NA_real_, nrow(scaled$test))
      next
    }
    
    train_prob_list[[gene]] <- as.numeric(
      predict(
        fit,
        newdata = data.frame(x = as.numeric(scaled$train[[gene]])),
        type = "response"
      )
    )
    
    test_prob_list[[gene]] <- as.numeric(
      predict(
        fit,
        newdata = data.frame(x = as.numeric(scaled$test[[gene]])),
        type = "response"
      )
    )
  }
  
  list(
    train = as.data.frame(train_prob_list, check.names = FALSE),
    test = as.data.frame(test_prob_list, check.names = FALSE)
  )
}


# ==========================================================
# 【第4部分：下载 GEO 数据并整理表达矩阵】
# 这里会读取候选基因，下载 GEO 数据，自动识别样本分组，并合并不同数据集的表达矩阵。
# 合并时只保留所有数据集中都存在、并且属于候选基因列表的基因。
# 4. Download GEO data and prepare expression matrix
# ==========================================================

# 【操作说明】读取你的候选基因列表。
# 后续机器学习只会在这些候选基因中进行筛选，而不是使用全基因组所有基因。
candidate_genes <- read_candidate_genes(CANDIDATE_GENE_FILE)

# 【操作说明】批量下载和读取所有 GEO 数据集。
# 如果这里运行很慢，通常是因为 GEO 数据正在下载。
gse_objects <- lapply(GSE_IDS, load_one_gse)
names(gse_objects) <- GSE_IDS

meta_list <- list()

for (gse_id in GSE_IDS) {
  meta_list[[gse_id]] <- get_group_info(
    gse_id = gse_id,
    pdata = gse_objects[[gse_id]]$pdata
  )
}

# 【操作说明】把不同 GEO 数据集的样本分组信息合并成一个总表。
meta_all <- dplyr::bind_rows(meta_list)

expr_list <- lapply(gse_objects, function(obj) obj$expr)

meta_all <- meta_all %>%
  filter(!is.na(Group)) %>%
  mutate(
    CohortRole = dplyr::case_when(
      GSE %in% TRAIN_GSE_IDS ~ "Training/discovery",
      GSE == EXTERNAL_VALIDATION_GSE ~ "External validation",
      TRUE ~ "Unused"
    )
  )

expr_list <- lapply(names(expr_list), function(gse_id) {
  keep_samples <- meta_all$SampleID[meta_all$GSE == gse_id]
  keep_samples <- intersect(keep_samples, colnames(expr_list[[gse_id]]))
  expr_list[[gse_id]][, keep_samples, drop = FALSE]
})
names(expr_list) <- GSE_IDS

# 【操作说明】寻找所有数据集中共同存在的基因。
# 多数据集合并时，只能分析共同基因，否则矩阵无法对齐。
common_genes <- Reduce(intersect, lapply(expr_list, rownames))
# 【操作说明】在共同基因中进一步取网络毒理学候选基因的交集。
# 这一步决定最终进入机器学习的候选特征基因。
candidate_present <- intersect(common_genes, candidate_genes)

if (length(candidate_present) < 5) {
  stop(
    paste0(
      "Too few candidate genes were found in selected GEO datasets: ",
      length(candidate_present),
      ". Please check gene symbols in ",
      CANDIDATE_GENE_FILE
    )
  )
}

# 【操作说明】把不同数据集的候选基因表达矩阵按样本列合并。
expr_combined <- do.call(
  cbind,
  lapply(expr_list, function(mat) {
    mat[candidate_present, , drop = FALSE]
  })
)

meta_all <- meta_all[match(colnames(expr_combined), meta_all$SampleID), ]

if (!all(meta_all$SampleID == colnames(expr_combined))) {
  stop("Sample order mismatch between expression matrix and metadata.")
}

discovery_idx <- meta_all$GSE %in% TRAIN_GSE_IDS
external_validation_idx <- meta_all$GSE == EXTERNAL_VALIDATION_GSE

if (sum(discovery_idx) < 6 || length(unique(meta_all$Group[discovery_idx])) < 2) {
  stop("Training/discovery cohort does not contain enough Control and Disease samples.")
}

if (sum(external_validation_idx) < 3 || length(unique(meta_all$Group[external_validation_idx])) < 2) {
  stop("External validation cohort does not contain enough Control and Disease samples.")
}

write.csv(
  meta_all,
  file.path(OUTPUT_DIR, "GEO_combined_sample_metadata.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Gene = candidate_present),
  file.path(OUTPUT_DIR, "Candidate_genes_detected_in_selected_GEO.csv"),
  row.names = FALSE
)

write.csv(
  expr_combined,
  file.path(OUTPUT_DIR, "Candidate_gene_expression_matrix_raw.csv")
)


# ==========================================================
# 【第5部分：批次校正】
# 因为不同 GEO 数据集来源、平台和实验批次不同，需要进行批次效应校正。
# 优先使用 sva::ComBat；如果 sva 不可用，则使用 limma::removeBatchEffect 作为替代。
# 5. Batch correction using ComBat
# ==========================================================

batch <- factor(meta_all$GSE)
group <- factor(meta_all$Group, levels = c("Control", "Disease"))

combat_mod <- model.matrix(~ group)

if (requireNamespace("sva", quietly = TRUE)) {
# 【操作说明】使用 ComBat 进行批次效应校正。
# 这里的 mod 保留疾病分组效应，避免把真正的疾病差异一并去掉。
  expr_combat <- sva::ComBat(
    dat = as.matrix(expr_combined),
    batch = batch,
    mod = combat_mod,
    par.prior = TRUE,
    prior.plots = FALSE
  )
} else {
  message("sva is not available; using limma::removeBatchEffect for batch correction.")
# 【操作说明】如果 sva 不可用，使用 limma 的批次校正作为替代方案。
  expr_combat <- limma::removeBatchEffect(
    x = as.matrix(expr_combined),
    batch = batch,
    design = combat_mod
  )
}

write.csv(
  expr_combat,
  file.path(OUTPUT_DIR, "Candidate_gene_expression_matrix_ComBat.csv")
)


# ==========================================================
# 【第6部分：候选基因差异表达分析】
# 只在训练/发现队列中进行 limma 差异分析。
# 结果用于辅助投票和候选关键基因优先级排序。
# 6. Differential expression analysis among candidate genes
# ==========================================================

expr_deg <- expr_combined[, discovery_idx, drop = FALSE]
group_deg <- factor(meta_all$Group[discovery_idx], levels = c("Control", "Disease"))
batch_deg <- factor(meta_all$GSE[discovery_idx])

design <- model.matrix(~ 0 + group_deg + batch_deg)
colnames(design) <- make.names(colnames(design))

# 【操作说明】使用 limma 拟合每个候选基因的线性模型。
fit <- limma::lmFit(expr_deg, design)

contrast_matrix <- limma::makeContrasts(
  Disease_vs_Control = group_degDisease - group_degControl,
  levels = design
)

fit2 <- limma::contrasts.fit(fit, contrast_matrix)
fit2 <- limma::eBayes(fit2)

# 【操作说明】提取差异分析结果表，包括 logFC、P 值和调整后 P 值。
deg_df <- limma::topTable(
  fit2,
  coef = "Disease_vs_Control",
  number = Inf,
  adjust.method = "BH"
) %>%
  tibble::rownames_to_column("Gene") %>%
  mutate(
    Significant = adj.P.Val < DEG_PADJ_CUTOFF & abs(logFC) >= DEG_LOGFC_CUTOFF,
    Direction = case_when(
      Significant & logFC > 0 ~ "Up",
      Significant & logFC < 0 ~ "Down",
      TRUE ~ "NS"
    )
  )

write.csv(
  deg_df,
  file.path(OUTPUT_DIR, "Candidate_gene_limma_DEG_results.csv"),
  row.names = FALSE
)


# ==========================================================
# 【第7部分：构建机器学习输入矩阵】
# 这里把表达矩阵转置成“样本 × 基因”的形式。
# 机器学习模型要求每一行是一个样本，每一列是一个特征基因。
# 7. Machine-learning matrix
# ==========================================================

# 【操作说明】转置表达矩阵：原来是“基因 × 样本”，转成机器学习需要的“样本 × 基因”。
X_raw <- t(expr_combat)
y_group <- factor(meta_all$Group, levels = c("Control", "Disease"))
y_bin <- ifelse(y_group == "Disease", 1, 0)

X_discovery_raw <- X_raw[discovery_idx, , drop = FALSE]
y_discovery_group <- y_group[discovery_idx]
y_discovery_bin <- ifelse(y_discovery_group == "Disease", 1, 0)
meta_discovery <- meta_all[discovery_idx, , drop = FALSE]

X_scaled <- scale(X_discovery_raw)
X_scaled <- as.data.frame(X_scaled)

gene_map <- data.frame(
  Gene = colnames(X_scaled),
  SafeName = make.unique(make.names(colnames(X_scaled))),
  stringsAsFactors = FALSE
)

colnames(X_scaled) <- gene_map$SafeName

write.csv(
  gene_map,
  file.path(OUTPUT_DIR, "Gene_name_safe_name_mapping.csv"),
  row.names = FALSE
)


# ==========================================================
# 【第8部分：LASSO 逻辑回归】
# LASSO 可以把部分基因系数压缩为 0，因此常用于特征筛选。
# 非零系数基因会被认为是 LASSO 支持的候选基因。
# 8. LASSO logistic regression
# ==========================================================

message("Running LASSO logistic regression...")

x_mat <- as.matrix(X_scaled)

# 【操作说明】交叉验证选择 LASSO 的惩罚参数 lambda。
lasso_cv <- glmnet::cv.glmnet(
  x = x_mat,
  y = y_discovery_bin,
  family = "binomial",
  alpha = 1,
  nfolds = 5,
  type.measure = "deviance"
)

lasso_coef <- coef(lasso_cv, s = "lambda.1se")
lasso_df <- data.frame(
  SafeName = rownames(lasso_coef),
  Coefficient = as.numeric(lasso_coef),
  stringsAsFactors = FALSE
) %>%
  filter(SafeName != "(Intercept)") %>%
  left_join(gene_map, by = "SafeName") %>%
  mutate(AbsCoefficient = abs(Coefficient)) %>%
  arrange(dplyr::desc(AbsCoefficient))

lasso_selected <- lasso_df %>%
  filter(Coefficient != 0) %>%
  pull(Gene)

if (length(lasso_selected) == 0) {
  lasso_coef <- coef(lasso_cv, s = "lambda.min")
  lasso_df <- data.frame(
    SafeName = rownames(lasso_coef),
    Coefficient = as.numeric(lasso_coef),
    stringsAsFactors = FALSE
  ) %>%
    filter(SafeName != "(Intercept)") %>%
    left_join(gene_map, by = "SafeName") %>%
    mutate(AbsCoefficient = abs(Coefficient)) %>%
    arrange(dplyr::desc(AbsCoefficient))
  
  lasso_selected <- lasso_df %>%
    filter(Coefficient != 0) %>%
    pull(Gene)
}

write.csv(
  lasso_df,
  file.path(OUTPUT_DIR, "ML_LASSO_coefficients.csv"),
  row.names = FALSE
)

png(file.path(OUTPUT_DIR, "Figure_LASSO_cv_curve.png"), width = 1800, height = 1400, res = 220)
plot(lasso_cv)
dev.off()

pdf(file.path(OUTPUT_DIR, "Figure_LASSO_cv_curve.pdf"), width = 7, height = 5.5)
plot(lasso_cv)
dev.off()


# ==========================================================
# 【第9部分：随机森林】
# 随机森林通过大量决策树评估基因对分类的重要性。
# 这里使用 MeanDecreaseGini 作为基因重要性排序指标。
# 9. Random Forest
# ==========================================================

message("Running Random Forest...")

# 【操作说明】训练随机森林模型并计算变量重要性。
rf_model <- randomForest::randomForest(
  x = X_scaled,
  y = y_discovery_group,
  ntree = 1000,
  importance = TRUE
)

rf_imp <- data.frame(
  SafeName = rownames(randomForest::importance(rf_model)),
  MeanDecreaseGini = randomForest::importance(rf_model)[, "MeanDecreaseGini"],
  stringsAsFactors = FALSE
) %>%
  left_join(gene_map, by = "SafeName") %>%
  arrange(dplyr::desc(MeanDecreaseGini))

rf_selected <- rf_imp %>%
  slice_head(n = min(TOP_N_RF, nrow(rf_imp))) %>%
  pull(Gene)

write.csv(
  rf_imp,
  file.path(OUTPUT_DIR, "ML_RandomForest_importance.csv"),
  row.names = FALSE
)


# ==========================================================
# 【第10部分：SVM-RFE 特征递归消除】
# SVM-RFE 会反复训练 SVM 并逐步剔除贡献较低的特征。
# 适合用于从候选基因中筛选分类贡献较高的基因子集。
# 10. SVM-RFE
# ==========================================================

message("Running SVM-RFE...")

svm_selected <- character(0)
svm_rfe_results <- NULL

sizes <- unique(
  pmin(
    c(2, 3, 5, 10, 15, 20, 30, 50, ncol(X_scaled)),
    ncol(X_scaled)
  )
)

sizes <- sizes[sizes >= 2]

ctrl_rfe <- caret::rfeControl(
  functions = caret::caretFuncs,
  method = "repeatedcv",
  number = 5,
  repeats = 5,
  verbose = FALSE
)

ctrl_train <- caret::trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 5
)

y_caret <- factor(
  ifelse(y_discovery_group == "Disease", "Disease", "Control"),
  levels = c("Disease", "Control")
)

# 【操作说明】运行 SVM-RFE。这里用 tryCatch 包裹，避免某些小样本报错导致全脚本停止。
svm_profile <- tryCatch(
  {
    caret::rfe(
      x = X_scaled,
      y = y_caret,
      sizes = sizes,
      rfeControl = ctrl_rfe,
      method = "svmLinear",
      metric = "Accuracy",
      trControl = ctrl_train
    )
  },
  error = function(e) {
    message("SVM-RFE failed: ", e$message)
    NULL
  }
)

if (!is.null(svm_profile)) {
  svm_safe <- caret::predictors(svm_profile)
  
  svm_selected <- gene_map$Gene[
    match(svm_safe, gene_map$SafeName)
  ]
  
  svm_rfe_results <- svm_profile$results
  
  write.csv(
    svm_rfe_results,
    file.path(OUTPUT_DIR, "ML_SVM_RFE_performance.csv"),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(Gene = svm_selected),
    file.path(OUTPUT_DIR, "ML_SVM_RFE_selected_genes.csv"),
    row.names = FALSE
  )
}


# ==========================================================
# 【第11部分：XGBoost】
# XGBoost 是梯度提升树模型，适合捕捉非线性关系。
# 这里主要使用 XGBoost 的 Gain 指标进行特征重要性排序。
# 11. XGBoost
# ==========================================================

message("Running XGBoost...")

dtrain <- xgboost::xgb.DMatrix(
  data = as.matrix(X_scaled),
  label = y_discovery_bin
)

# 【操作说明】训练 XGBoost 模型。
xgb_model <- xgboost::xgboost(
  data = dtrain,
  objective = "binary:logistic",
  eval_metric = "auc",
  nrounds = 150,
  max_depth = 2,
  eta = 0.05,
  subsample = 0.85,
  colsample_bytree = 0.85,
  verbose = 0
)

xgb_imp <- xgboost::xgb.importance(
  model = xgb_model,
  feature_names = colnames(X_scaled)
) %>%
  as.data.frame() %>%
  dplyr::rename(SafeName = Feature) %>%
  left_join(gene_map, by = "SafeName") %>%
  arrange(dplyr::desc(Gain))

xgb_selected <- xgb_imp %>%
  slice_head(n = min(TOP_N_XGB, nrow(xgb_imp))) %>%
  pull(Gene)

write.csv(
  xgb_imp,
  file.path(OUTPUT_DIR, "ML_XGBoost_importance.csv"),
  row.names = FALSE
)


# ==========================================================
# 【第12部分：多模型综合投票筛选关键基因】
# 这里把 LASSO、随机森林、SVM-RFE、XGBoost 和差异分析结果整合。
# 被多个方法共同支持的基因会获得更高 VoteScore。
# 12. Integrated key gene voting
# ==========================================================

deg_selected <- deg_df %>%
  filter(Significant) %>%
  pull(Gene)

all_gene_universe <- candidate_present

# 【操作说明】创建综合投票表，记录每个候选基因是否被不同方法选中。
key_vote_df <- data.frame(
  Gene = all_gene_universe,
  Vote_LASSO = all_gene_universe %in% lasso_selected,
  Vote_RF = all_gene_universe %in% rf_selected,
  Vote_SVM_RFE = all_gene_universe %in% svm_selected,
  Vote_XGBoost = all_gene_universe %in% xgb_selected,
  Vote_DEG = all_gene_universe %in% deg_selected,
  stringsAsFactors = FALSE
) %>%
  mutate(
    VoteScore = Vote_LASSO + Vote_RF + Vote_SVM_RFE + Vote_XGBoost + Vote_DEG
  ) %>%
  left_join(
    deg_df %>%
      dplyr::select(Gene, logFC, AveExpr, t, P.Value, adj.P.Val, B, Direction),
    by = "Gene"
  ) %>%
  arrange(dplyr::desc(VoteScore), adj.P.Val)

# 【操作说明】根据 VoteScore 确定最终关键基因。
# 如果满足阈值的基因太少，脚本会自动取排名靠前的基因作为备选。
key_genes <- key_vote_df %>%
  filter(VoteScore >= KEY_GENE_MIN_VOTE) %>%
  pull(Gene)

if (length(key_genes) < 3) {
# 【操作说明】根据 VoteScore 确定最终关键基因。
# 如果满足阈值的基因太少，脚本会自动取排名靠前的基因作为备选。
  key_genes <- key_vote_df %>%
    slice_head(n = min(10, nrow(key_vote_df))) %>%
    pull(Gene)
}

write.csv(
  key_vote_df,
  file.path(OUTPUT_DIR, "Integrated_key_gene_voting_table.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(KeyGene = key_genes),
  file.path(OUTPUT_DIR, "Final_key_genes.csv"),
  row.names = FALSE
)


# ==========================================================
# 13. Model prediction, ROC, and 100+ ensemble combinations
# ==========================================================

base_model_names <- get_base_model_names()
model_registry_df <- make_model_registry_df(base_model_names)
ensemble_combination_df <- model_registry_df %>%
  filter(ModelType == "Mean probability ensemble")

write.csv(
  model_registry_df,
  file.path(OUTPUT_DIR, "ML_base_and_ensemble_model_registry.csv"),
  row.names = FALSE
)

write.csv(
  ensemble_combination_df,
  file.path(OUTPUT_DIR, "ML_model_ensemble_combinations.csv"),
  row.names = FALSE
)

message(
  "Running ",
  length(base_model_names),
  " base machine-learning models and ",
  nrow(ensemble_combination_df),
  " mean-probability ensemble combinations..."
)

svm_safe_selected <- gene_map$SafeName[
  match(svm_selected, gene_map$Gene)
]
svm_safe_selected <- svm_safe_selected[
  !is.na(svm_safe_selected) &
    svm_safe_selected %in% colnames(X_scaled)
]

model_training_combined_prob_df <- fit_predict_model_set(
  x_train_raw = X_discovery_raw,
  y_train = y_discovery_group,
  x_test_raw = X_discovery_raw,
  svm_features = svm_safe_selected
)

model_cols <- colnames(model_training_combined_prob_df)

model_training_combined_pred_df <- cbind(
  data.frame(
    Cohort = "Combined apparent training",
    SampleID = meta_discovery$SampleID,
    GSE = meta_discovery$GSE,
    Group = meta_discovery$Group,
    Y = y_discovery_bin,
    stringsAsFactors = FALSE
  ),
  model_training_combined_prob_df
)

write.csv(
  model_training_combined_pred_df,
  file.path(OUTPUT_DIR, "ML_model_combined_training_predictions.csv"),
  row.names = FALSE
)

auc_df <- summarise_prediction_auc(
  model_training_combined_pred_df,
  model_cols,
  "AUC"
) %>%
  left_join(model_registry_df, by = "Model") %>%
  dplyr::select(Model, ModelType, CombinationSize, Components, AUC) %>%
  arrange(dplyr::desc(AUC), Model)

write.csv(
  auc_df,
  file.path(OUTPUT_DIR, "ML_model_AUC_summary.csv"),
  row.names = FALSE
)

message("Running training, cross-validation, and external-validation AUC evaluation...")

train_eval_idx <- discovery_idx
external_eval_idx <- external_validation_idx

x_train_eval <- X_raw[train_eval_idx, , drop = FALSE]
y_train_eval <- y_group[train_eval_idx]
meta_train_eval <- meta_all[train_eval_idx, , drop = FALSE]

x_external_eval <- X_raw[external_eval_idx, , drop = FALSE]
y_external_eval <- y_group[external_eval_idx]
meta_external_eval <- meta_all[external_eval_idx, , drop = FALSE]

training_eval_prob_df <- fit_predict_model_set(
  x_train_raw = x_train_eval,
  y_train = y_train_eval,
  x_test_raw = x_train_eval,
  svm_features = svm_safe_selected
)

training_eval_pred_df <- cbind(
  data.frame(
    Cohort = EXTERNAL_TRAIN_GSE,
    SampleID = meta_train_eval$SampleID,
    GSE = meta_train_eval$GSE,
    Group = meta_train_eval$Group,
    Y = ifelse(as.character(y_train_eval) == "Disease", 1, 0),
    stringsAsFactors = FALSE
  ),
  training_eval_prob_df
)

write.csv(
  training_eval_pred_df,
  file.path(OUTPUT_DIR, "ML_model_training_cohort_predictions.csv"),
  row.names = FALSE
)

training_eval_auc_df <- summarise_prediction_auc(
  training_eval_pred_df,
  model_cols,
  "Training_AUC"
)

cv_pred_df <- make_cv_predictions(
  x_raw = x_train_eval,
  y = y_train_eval,
  sample_meta = meta_train_eval,
  svm_features = svm_safe_selected,
  k = CV_FOLDS,
  repeats = CV_REPEATS
)

write.csv(
  cv_pred_df,
  file.path(OUTPUT_DIR, "ML_model_cross_validation_predictions.csv"),
  row.names = FALSE
)

cv_auc_df <- summarise_prediction_auc(
  cv_pred_df,
  model_cols,
  "Cross_validation_AUC"
)

cv_fold_auc_df <- cv_pred_df %>%
  pivot_longer(
    cols = all_of(model_cols),
    names_to = "Model",
    values_to = "Probability"
  ) %>%
  group_by(Repeat, Fold, Model) %>%
  summarise(Fold_AUC = calc_auc(Y, Probability), .groups = "drop")

write.csv(
  cv_fold_auc_df,
  file.path(OUTPUT_DIR, "ML_model_cross_validation_fold_AUC.csv"),
  row.names = FALSE
)

external_eval_prob_df <- fit_predict_model_set(
  x_train_raw = x_train_eval,
  y_train = y_train_eval,
  x_test_raw = x_external_eval,
  svm_features = svm_safe_selected
)

external_eval_pred_df <- cbind(
  data.frame(
    TrainGSE = EXTERNAL_TRAIN_GSE,
    ValidationGSE = EXTERNAL_VALIDATION_GSE,
    SampleID = meta_external_eval$SampleID,
    GSE = meta_external_eval$GSE,
    Group = meta_external_eval$Group,
    Y = ifelse(as.character(y_external_eval) == "Disease", 1, 0),
    stringsAsFactors = FALSE
  ),
  external_eval_prob_df
)

write.csv(
  external_eval_pred_df,
  file.path(OUTPUT_DIR, "ML_model_external_validation_predictions.csv"),
  row.names = FALSE
)

external_eval_auc_df <- summarise_prediction_auc(
  external_eval_pred_df,
  model_cols,
  "External_validation_AUC"
)

auc_training_cv_external_df <- model_registry_df %>%
  left_join(training_eval_auc_df, by = "Model") %>%
  left_join(cv_auc_df, by = "Model") %>%
  left_join(external_eval_auc_df, by = "Model") %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), Model)

write.csv(
  auc_training_cv_external_df,
  file.path(OUTPUT_DIR, "ML_model_AUC_training_cv_external.csv"),
  row.names = FALSE
)

model_plot_cols <- auc_training_cv_external_df %>%
  filter(Model %in% model_cols, is.finite(External_validation_AUC)) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), dplyr::desc(Training_AUC), Model) %>%
  slice_head(n = TOP_N_MODEL_PLOT) %>%
  pull(Model)

if (length(model_plot_cols) == 0) {
  model_plot_cols <- auc_df %>%
    filter(Model %in% model_cols, is.finite(AUC)) %>%
    arrange(dplyr::desc(AUC), Model) %>%
    slice_head(n = TOP_N_MODEL_PLOT) %>%
    pull(Model)
}

if (length(model_plot_cols) == 0) {
  model_plot_cols <- head(model_cols, TOP_N_MODEL_PLOT)
}

model_plot_registry_df <- auc_training_cv_external_df %>%
  filter(Model %in% model_plot_cols) %>%
  mutate(PlotRank = match(Model, model_plot_cols)) %>%
  arrange(PlotRank)

write.csv(
  model_plot_registry_df,
  file.path(OUTPUT_DIR, "ML_models_selected_for_ROC_DCA_plot.csv"),
  row.names = FALSE
)

roc_rows <- lapply(model_plot_cols, function(model_name) {
  prob <- as.numeric(model_training_combined_pred_df[[model_name]])
  y_roc <- model_training_combined_pred_df$Y
  
  if (!is.finite(calc_auc(y_roc, prob))) {
    return(NULL)
  }
  
  make_roc_df(y_roc, prob, model_name)
})

roc_rows <- roc_rows[!vapply(roc_rows, is.null, logical(1))]
roc_df <- dplyr::bind_rows(roc_rows)

model_dca_df <- make_dca_df(
  y_true = external_eval_pred_df$Y,
  prob_df = external_eval_pred_df[, model_cols, drop = FALSE],
  thresholds = DCA_THRESHOLDS,
  cohort = paste0(EXTERNAL_VALIDATION_GSE, " external validation")
)

write.csv(
  model_dca_df,
  file.path(OUTPUT_DIR, "Decision_curve_ML_models_external_validation.csv"),
  row.names = FALSE
)

gene_external_prob_df <- make_gene_validation_probabilities(
  x_train_raw = x_train_eval,
  y_train = y_train_eval,
  x_test_raw = x_external_eval,
  genes = candidate_present
)

gene_external_pred_df <- cbind(
  data.frame(
    TrainGSE = EXTERNAL_TRAIN_GSE,
    ValidationGSE = EXTERNAL_VALIDATION_GSE,
    SampleID = meta_external_eval$SampleID,
    GSE = meta_external_eval$GSE,
    Group = meta_external_eval$Group,
    Y = ifelse(as.character(y_external_eval) == "Disease", 1, 0),
    stringsAsFactors = FALSE
  ),
  gene_external_prob_df
)

write.csv(
  gene_external_pred_df,
  file.path(OUTPUT_DIR, "External_validation_intersection_gene_probabilities.csv"),
  row.names = FALSE
)

gene_dca_df <- make_dca_df(
  y_true = gene_external_pred_df$Y,
  prob_df = gene_external_prob_df,
  thresholds = DCA_THRESHOLDS,
  cohort = paste0(EXTERNAL_VALIDATION_GSE, " external validation")
)

write.csv(
  gene_dca_df,
  file.path(OUTPUT_DIR, "Decision_curve_intersection_genes_external_validation.csv"),
  row.names = FALSE
)

key_gene_roc_genes <- intersect(key_genes, colnames(x_train_eval))
key_gene_roc_prob <- make_gene_training_and_validation_probabilities(
  x_train_raw = x_train_eval,
  y_train = y_train_eval,
  x_test_raw = x_external_eval,
  genes = key_gene_roc_genes
)

key_gene_training_roc_pred_df <- cbind(
  data.frame(
    Cohort = EXTERNAL_TRAIN_GSE,
    SampleID = meta_train_eval$SampleID,
    GSE = meta_train_eval$GSE,
    Group = meta_train_eval$Group,
    Y = ifelse(as.character(y_train_eval) == "Disease", 1, 0),
    stringsAsFactors = FALSE
  ),
  key_gene_roc_prob$train
)

key_gene_external_roc_pred_df <- cbind(
  data.frame(
    Cohort = EXTERNAL_VALIDATION_GSE,
    SampleID = meta_external_eval$SampleID,
    GSE = meta_external_eval$GSE,
    Group = meta_external_eval$Group,
    Y = ifelse(as.character(y_external_eval) == "Disease", 1, 0),
    stringsAsFactors = FALSE
  ),
  key_gene_roc_prob$test
)

write.csv(
  key_gene_training_roc_pred_df,
  file.path(OUTPUT_DIR, "Key_gene_single_gene_ROC_training_predictions.csv"),
  row.names = FALSE
)

write.csv(
  key_gene_external_roc_pred_df,
  file.path(OUTPUT_DIR, "Key_gene_single_gene_ROC_external_validation_predictions.csv"),
  row.names = FALSE
)

key_gene_auc_rows <- lapply(key_gene_roc_genes, function(gene) {
  data.frame(
    Gene = gene,
    Training_AUC = calc_auc(
      key_gene_training_roc_pred_df$Y,
      key_gene_training_roc_pred_df[[gene]]
    ),
    External_validation_AUC = calc_auc(
      key_gene_external_roc_pred_df$Y,
      key_gene_external_roc_pred_df[[gene]]
    ),
    stringsAsFactors = FALSE
  )
})

key_gene_auc_df <- dplyr::bind_rows(key_gene_auc_rows) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Training_AUC), Gene)

write.csv(
  key_gene_auc_df,
  file.path(OUTPUT_DIR, "Key_gene_single_gene_ROC_AUC_summary.csv"),
  row.names = FALSE
)

key_gene_training_roc_df <- dplyr::bind_rows(
  lapply(key_gene_roc_genes, function(gene) {
    if (!is.finite(calc_auc(key_gene_training_roc_pred_df$Y, key_gene_training_roc_pred_df[[gene]]))) {
      return(NULL)
    }
    
    make_roc_df(
      y_true = key_gene_training_roc_pred_df$Y,
      prob = key_gene_training_roc_pred_df[[gene]],
      model_name = gene
    )
  })
)

key_gene_external_roc_df <- dplyr::bind_rows(
  lapply(key_gene_roc_genes, function(gene) {
    if (!is.finite(calc_auc(key_gene_external_roc_pred_df$Y, key_gene_external_roc_pred_df[[gene]]))) {
      return(NULL)
    }
    
    make_roc_df(
      y_true = key_gene_external_roc_pred_df$Y,
      prob = key_gene_external_roc_pred_df[[gene]],
      model_name = gene
    )
  })
)

write.csv(
  key_gene_training_roc_df,
  file.path(OUTPUT_DIR, "Key_gene_single_gene_ROC_training_curve_points.csv"),
  row.names = FALSE
)

write.csv(
  key_gene_external_roc_df,
  file.path(OUTPUT_DIR, "Key_gene_single_gene_ROC_external_validation_curve_points.csv"),
  row.names = FALSE
)


# ==========================================================
# 【第14部分：PCA 可视化】
# PCA 用于观察样本在整体表达特征空间中的分布。
# 这里通常可以看出疾病组/对照组是否分离，以及批次校正前后是否改善。
# 14. Visualization: PCA before and after ComBat
# ==========================================================

make_pca_plot <- function(expr_mat, title_text, filename) {
  pca <- prcomp(t(expr_mat), scale. = TRUE)
  
  pca_df <- data.frame(
    SampleID = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Group = meta_all$Group,
    GSE = meta_all$GSE,
    stringsAsFactors = FALSE
  )
  
  pc1_var <- round(summary(pca)$importance[2, 1] * 100, 1)
  pc2_var <- round(summary(pca)$importance[2, 2] * 100, 1)
  
  p <- ggplot(
    pca_df,
    aes(x = PC1, y = PC2, color = Group, shape = GSE)
  ) +
    geom_point(size = 4, alpha = 0.9) +
    scale_color_manual(values = group_colors) +
    labs(
      title = title_text,
      x = paste0("PC1 (", pc1_var, "%)"),
      y = paste0("PC2 (", pc2_var, "%)"),
      color = "Group",
      shape = "Dataset"
    ) +
    theme_ml_style()
  
  save_plot(p, filename, width = 7, height = 5.8)
}

# 【操作说明】绘制 PCA 图，用于检查样本分布和批次校正效果。
make_pca_plot(
  expr_combined,
  "PCA before batch correction",
  "Figure_01_PCA_before_ComBat"
)

# 【操作说明】绘制 PCA 图，用于检查样本分布和批次校正效果。
make_pca_plot(
  expr_combat,
  "PCA after ComBat batch correction",
  "Figure_02_PCA_after_ComBat"
)


# ==========================================================
# 【第15部分：火山图】
# 火山图展示候选基因的 logFC 和调整后 P 值。
# 可用于快速查看上调、下调和不显著基因。
# 15. Visualization: Volcano plot
# ==========================================================

volcano_df <- deg_df %>%
  mutate(
    minus_log10P = -log10(safe_p(adj.P.Val)),
    Direction = factor(Direction, levels = c("Down", "NS", "Up"))
  )

# 【操作说明】绘制候选基因差异表达火山图。
p_volcano <- ggplot(
  volcano_df,
  aes(x = logFC, y = minus_log10P, color = Direction)
) +
  geom_point(size = 2.6, alpha = 0.85) +
  geom_vline(
    xintercept = c(-DEG_LOGFC_CUTOFF, DEG_LOGFC_CUTOFF),
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_hline(
    yintercept = -log10(DEG_PADJ_CUTOFF),
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_color_manual(
    values = c(
      "Down" = color_con,
      "NS" = "grey75",
      "Up" = color_25
    )
  ) +
  labs(
    title = "Differential expression of network-toxicology candidate genes",
    x = "log2 fold change",
    y = expression(-log[10]("adjusted P")),
    color = ""
  ) +
  theme_ml_style()

save_plot(
  p_volcano,
  "Figure_03_candidate_gene_volcano",
  width = 7.2,
  height = 5.8
)


# ==========================================================
# 【第16部分：关键基因热图】
# 热图展示最终关键基因在不同样本中的表达模式。
# 通常用于观察关键基因是否能区分疾病组与对照组。
# 16. Visualization: key gene heatmap
# ==========================================================

heat_genes <- key_genes[key_genes %in% rownames(expr_combat)]

annotation_col <- data.frame(
  Group = meta_all$Group,
  Dataset = meta_all$GSE
)

rownames(annotation_col) <- meta_all$SampleID

ann_colors <- list(
  Group = group_colors,
  Dataset = batch_colors
)

heat_mat <- expr_combat[heat_genes, , drop = FALSE]
heat_mat_z <- t(scale(t(heat_mat)))

png(
  file.path(OUTPUT_DIR, "Figure_04_key_gene_heatmap.png"),
  width = 2000,
  height = 1600,
  res = 220
)

# 【操作说明】绘制关键基因表达热图。
pheatmap::pheatmap(
  heat_mat_z,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c(color_con, "white", color_25))(100),
  border_color = NA,
  fontsize = 10,
  main = "Key gene expression heatmap"
)

dev.off()

pdf(
  file.path(OUTPUT_DIR, "Figure_04_key_gene_heatmap.pdf"),
  width = 9,
  height = 7
)

# 【操作说明】绘制关键基因表达热图。
pheatmap::pheatmap(
  heat_mat_z,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c(color_con, "white", color_25))(100),
  border_color = NA,
  fontsize = 10,
  main = "Key gene expression heatmap"
)

dev.off()


# ==========================================================
# 【第17部分：机器学习特征重要性可视化】
# 这里输出 RF、LASSO、SVM-RFE、XGBoost 等模型的重要性图。
# 用于展示不同模型支持哪些候选基因。
# 17. Visualization: ML feature importance
# ==========================================================

p_rf <- rf_imp %>%
  slice_head(n = min(20, nrow(rf_imp))) %>%
  mutate(Gene = factor(Gene, levels = rev(Gene))) %>%
  ggplot(aes(x = Gene, y = MeanDecreaseGini, fill = MeanDecreaseGini)) +
  geom_col(color = "black", linewidth = 0.25) +
  coord_flip() +
  scale_fill_gradientn(colors = c(color_con, color_025, color_25)) +
  labs(
    title = "Random Forest feature importance",
    x = "",
    y = "Mean decrease Gini",
    fill = "Importance"
  ) +
  theme_ml_style()

save_plot(
  p_rf,
  "Figure_05_RandomForest_importance",
  width = 7.5,
  height = 6.5
)


p_lasso <- lasso_df %>%
  filter(Coefficient != 0) %>%
  slice_head(n = 30) %>%
  mutate(Gene = factor(Gene, levels = rev(Gene))) %>%
  ggplot(aes(x = Gene, y = Coefficient, fill = Coefficient)) +
  geom_col(color = "black", linewidth = 0.25) +
  coord_flip() +
  scale_fill_gradient2(
    low = color_con,
    mid = color_025,
    high = color_25,
    midpoint = 0
  ) +
  labs(
    title = "LASSO-selected genes",
    x = "",
    y = "Coefficient",
    fill = "Coefficient"
  ) +
  theme_ml_style()

save_plot(
  p_lasso,
  "Figure_06_LASSO_coefficients",
  width = 7.5,
  height = 6.5
)


if (!is.null(svm_rfe_results)) {
  
  svm_metric <- dplyr::case_when(
    "ROC" %in% colnames(svm_rfe_results) ~ "ROC",
    "Accuracy" %in% colnames(svm_rfe_results) ~ "Accuracy",
    "Kappa" %in% colnames(svm_rfe_results) ~ "Kappa",
    TRUE ~ NA_character_
  )
  
  if (!is.na(svm_metric)) {
    p_svm_rfe <- svm_rfe_results %>%
      ggplot(aes(x = Variables, y = .data[[svm_metric]])) +
      geom_line(color = color_25, linewidth = 1.1) +
      geom_point(color = color_25, size = 3) +
      labs(
        title = "SVM-RFE feature selection performance",
        x = "Number of selected genes",
        y = paste0("Cross-validated ", svm_metric)
      ) +
      theme_ml_style()
    
    save_plot(
      p_svm_rfe,
      "Figure_07_SVM_RFE_performance",
      width = 7,
      height = 5.5
    )
  }
}


if (nrow(xgb_imp) > 0) {
  
  p_xgb <- xgb_imp %>%
    slice_head(n = min(20, nrow(xgb_imp))) %>%
    mutate(Gene = factor(Gene, levels = rev(Gene))) %>%
    ggplot(aes(x = Gene, y = Gain, fill = Gain)) +
    geom_col(color = "black", linewidth = 0.25) +
    coord_flip() +
    scale_fill_gradientn(colors = c(color_con, color_025, color_25)) +
    labs(
      title = "XGBoost feature importance",
      x = "",
      y = "Gain",
      fill = "Gain"
    ) +
    theme_ml_style()
  
  save_plot(
    p_xgb,
    "Figure_08_XGBoost_importance",
    width = 7.5,
    height = 6.5
  )
}


# ==========================================================
# 【第18部分：综合投票矩阵】
# 这里用热图形式展示每个基因是否被不同方法选中。
# 适合在论文中解释最终关键基因来自哪些模型支持。
# 18. Visualization: integrated voting
# ==========================================================

vote_long_df <- key_vote_df %>%
  slice_head(n = min(30, nrow(key_vote_df))) %>%
  dplyr::select(Gene, Vote_LASSO, Vote_RF, Vote_SVM_RFE, Vote_XGBoost, Vote_DEG, VoteScore) %>%
  pivot_longer(
    cols = starts_with("Vote_"),
    names_to = "Method",
    values_to = "Selected"
  ) %>%
  mutate(
    Method = gsub("Vote_", "", Method),
    Gene = factor(Gene, levels = rev(unique(Gene)))
  )

p_vote <- ggplot(
  vote_long_df,
  aes(x = Method, y = Gene, fill = Selected)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(
    values = c("FALSE" = "grey90", "TRUE" = color_25)
  ) +
  labs(
    title = "Integrated key gene voting matrix",
    x = "Method",
    y = "Gene",
    fill = "Selected"
  ) +
  theme_ml_style() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot(
  p_vote,
  "Figure_09_integrated_voting_matrix",
  width = 8,
  height = 8
)


# ==========================================================
# 【第19部分：ROC 曲线】
# ROC 曲线展示模型在不同阈值下的敏感性和假阳性率。
# AUC 越高说明当前数据中分类能力越强，但需要外部验证。
# 19. Visualization: ROC curves
# ==========================================================

roc_label_df <- auc_df %>%
  mutate(
    Label = paste0(Model, " AUC=", sprintf("%.3f", AUC))
  )

roc_df2 <- roc_df %>%
  left_join(roc_label_df, by = "Model")

# 【操作说明】绘制多个模型的 ROC 曲线。
p_roc <- ggplot(
  roc_df2,
  aes(x = FPR, y = Sensitivity, color = Label)
) +
  geom_line(linewidth = 1.2) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  scale_color_manual(
    values = colorRampPalette(c(color_con, color_025, color_25))(length(unique(roc_df2$Label)))
  ) +
  labs(
    title = "ROC curves of machine-learning models",
    x = "False positive rate",
    y = "Sensitivity",
    color = "Model"
  ) +
  theme_ml_style()

save_plot(
  p_roc,
  "Figure_10_ML_ROC_curves",
  width = 7,
  height = 6
)

key_gene_training_label_df <- key_gene_auc_df %>%
  mutate(Label = paste0(Gene, " AUC=", sprintf("%.3f", Training_AUC))) %>%
  dplyr::select(Gene, Label)

key_gene_training_roc_plot_df <- key_gene_training_roc_df %>%
  left_join(key_gene_training_label_df, by = c("Model" = "Gene"))

if (nrow(key_gene_training_roc_plot_df) > 0) {
  p_key_gene_training_roc <- ggplot(
    key_gene_training_roc_plot_df,
    aes(x = FPR, y = Sensitivity, color = Label)
  ) +
    geom_line(linewidth = 1.0) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "grey50"
    ) +
    scale_color_manual(
      values = colorRampPalette(c(color_con, color_025, color_25, "#D95F5F"))(
        length(unique(key_gene_training_roc_plot_df$Label))
      )
    ) +
    labs(
      title = "Single-gene ROC curves of final key genes",
      subtitle = paste0(EXTERNAL_TRAIN_GSE, " training cohort"),
      x = "False positive rate",
      y = "Sensitivity",
      color = "Gene"
    ) +
    theme_ml_style() +
    theme(legend.text = element_text(size = 8))
  
  save_plot(
    p_key_gene_training_roc,
    "Figure_22_key_gene_single_gene_ROC_training",
    width = 8.8,
    height = 7
  )
}

key_gene_external_label_df <- key_gene_auc_df %>%
  mutate(Label = paste0(Gene, " AUC=", sprintf("%.3f", External_validation_AUC))) %>%
  dplyr::select(Gene, Label)

key_gene_external_roc_plot_df <- key_gene_external_roc_df %>%
  left_join(key_gene_external_label_df, by = c("Model" = "Gene"))

if (nrow(key_gene_external_roc_plot_df) > 0) {
  p_key_gene_external_roc <- ggplot(
    key_gene_external_roc_plot_df,
    aes(x = FPR, y = Sensitivity, color = Label)
  ) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 1.6, alpha = 0.85) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "grey50"
    ) +
    scale_color_manual(
      values = colorRampPalette(c(color_con, color_025, color_25, "#D95F5F"))(
        length(unique(key_gene_external_roc_plot_df$Label))
      )
    ) +
    labs(
      title = "External-validation single-gene ROC curves of final key genes",
      subtitle = paste0(EXTERNAL_TRAIN_GSE, " training -> ", EXTERNAL_VALIDATION_GSE, " external validation"),
      x = "False positive rate",
      y = "Sensitivity",
      color = "Gene"
    ) +
    theme_ml_style() +
    theme(legend.text = element_text(size = 8))
  
  save_plot(
    p_key_gene_external_roc,
    "Figure_23_key_gene_single_gene_ROC_external_validation",
    width = 8.8,
    height = 7
  )
}


# ==========================================================
# 20. Visualization: decision curve analysis
# ==========================================================

dca_model_plot_df <- model_dca_df %>%
  filter(
    Threshold <= 0.80,
    Predictor %in% c(model_plot_cols, "Treat all", "Treat none")
  ) %>%
  mutate(
    CurveType = ifelse(Predictor %in% c("Treat all", "Treat none"), Predictor, "Model")
  )

model_dca_predictors <- setdiff(
  unique(dca_model_plot_df$Predictor),
  c("Treat all", "Treat none")
)

model_dca_colors <- c(
  setNames(
    colorRampPalette(c(color_con, color_025, color_25, "#D95F5F"))(length(model_dca_predictors)),
    model_dca_predictors
  ),
  "Treat all" = "grey45",
  "Treat none" = "black"
)

p_dca_model <- ggplot(
  dca_model_plot_df,
  aes(x = Threshold, y = NetBenefit, color = Predictor, linetype = CurveType)
) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = model_dca_colors) +
  scale_linetype_manual(
    values = c(
      "Model" = "solid",
      "Treat all" = "dashed",
      "Treat none" = "dotted"
    )
  ) +
  coord_cartesian(ylim = c(-0.10, 0.75)) +
  labs(
    title = paste0("Decision curve analysis of top ", length(model_dca_predictors), " ML models"),
    subtitle = paste0(EXTERNAL_TRAIN_GSE, " training -> ", EXTERNAL_VALIDATION_GSE, " external validation"),
    x = "Threshold probability",
    y = "Net benefit",
    color = "Predictor",
    linetype = ""
  ) +
  theme_ml_style()

save_plot(
  p_dca_model,
  "Figure_12_DCA_ML_models_external_validation",
  width = 8,
  height = 6.2
)


gene_dca_predictors <- setdiff(unique(gene_dca_df$Predictor), c("Treat all", "Treat none"))

gene_dca_colors <- c(
  setNames(
    colorRampPalette(c(color_con, color_025, color_25, "#D95F5F"))(length(gene_dca_predictors)),
    gene_dca_predictors
  ),
  "Treat all" = "grey45",
  "Treat none" = "black"
)

dca_gene_plot_df <- gene_dca_df %>%
  filter(Threshold <= 0.80) %>%
  mutate(
    CurveType = ifelse(Predictor %in% c("Treat all", "Treat none"), Predictor, "Intersection gene")
  )

p_dca_gene <- ggplot(
  dca_gene_plot_df,
  aes(x = Threshold, y = NetBenefit, color = Predictor, linetype = CurveType)
) +
  geom_line(linewidth = 0.85, alpha = 0.95) +
  scale_color_manual(values = gene_dca_colors) +
  scale_linetype_manual(
    values = c(
      "Intersection gene" = "solid",
      "Treat all" = "dashed",
      "Treat none" = "dotted"
    )
  ) +
  coord_cartesian(ylim = c(-0.10, 0.75)) +
  labs(
    title = "Decision curve analysis of tested intersection genes",
    subtitle = paste0(EXTERNAL_TRAIN_GSE, " training -> ", EXTERNAL_VALIDATION_GSE, " external validation"),
    x = "Threshold probability",
    y = "Net benefit",
    color = "Predictor",
    linetype = ""
  ) +
  theme_ml_style() +
  theme(
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(0.45, "lines")
  )

save_plot(
  p_dca_gene,
  "Figure_13_DCA_tested_intersection_genes_external_validation",
  width = 9,
  height = 7
)


# ==========================================================
# 21. Visualization: key gene boxplots
# ==========================================================

box_genes <- key_genes[key_genes %in% rownames(expr_combat)]
box_genes <- box_genes[seq_len(min(length(box_genes), 12))]

box_df <- t(expr_combat[box_genes, , drop = FALSE]) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID") %>%
  left_join(meta_all, by = "SampleID") %>%
  pivot_longer(
    cols = all_of(box_genes),
    names_to = "Gene",
    values_to = "Expression"
  )

# 【操作说明】绘制关键基因在不同分组中的表达箱线图。
p_box <- ggplot(
  box_df,
  aes(x = Group, y = Expression, fill = Group)
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    color = "black",
    linewidth = 0.5
  ) +
  geom_jitter(
    aes(color = Group),
    width = 0.15,
    size = 2,
    alpha = 0.8
  ) +
  facet_wrap(~ Gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(
    title = "Expression distribution of key genes",
    x = "",
    y = "ComBat-corrected expression"
  ) +
  theme_ml_style()

save_plot(
  p_box,
  "Figure_11_key_gene_boxplots",
  width = 11,
  height = 8
)


# ==========================================================
# 22. Visualization: rich model landscape
# ==========================================================

model_auc_rank_df <- auc_training_cv_external_df %>%
  filter(
    is.finite(Training_AUC) |
      is.finite(Cross_validation_AUC) |
      is.finite(External_validation_AUC)
  ) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), dplyr::desc(Training_AUC), Model)

rich_plot_model_cols <- model_auc_rank_df %>%
  slice_head(n = min(30, nrow(model_auc_rank_df))) %>%
  pull(Model)

if (length(rich_plot_model_cols) > 0) {
  
  auc_heatmap_df <- auc_training_cv_external_df %>%
    filter(Model %in% rich_plot_model_cols) %>%
    dplyr::select(Model, ModelType, Training_AUC, Cross_validation_AUC, External_validation_AUC) %>%
    pivot_longer(
      cols = c(Training_AUC, Cross_validation_AUC, External_validation_AUC),
      names_to = "Cohort",
      values_to = "AUC"
    ) %>%
    mutate(
      Cohort = factor(
        Cohort,
        levels = c("Training_AUC", "Cross_validation_AUC", "External_validation_AUC"),
        labels = c("Training", "Cross-validation", "External validation")
      ),
      Model = factor(Model, levels = rev(rich_plot_model_cols))
    )
  
  p_auc_heatmap <- ggplot(
    auc_heatmap_df,
    aes(x = Cohort, y = Model, fill = AUC)
  ) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(
      aes(label = ifelse(is.finite(AUC), sprintf("%.2f", AUC), "NA")),
      size = 3,
      color = "black"
    ) +
    scale_fill_gradientn(
      colors = c("grey90", color_con, color_025, color_25),
      limits = c(0, 1),
      na.value = "grey92"
    ) +
    labs(
      title = "AUC landscape of top-performing models",
      x = "",
      y = "",
      fill = "AUC"
    ) +
    theme_ml_style(base_size = 12) +
    theme(axis.text.y = element_text(size = 8))
  
  save_plot(
    p_auc_heatmap,
    "Figure_14_model_AUC_landscape_heatmap",
    width = 8.5,
    height = 9.5
  )
}

external_bar_df <- auc_training_cv_external_df %>%
  filter(is.finite(External_validation_AUC)) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), Model) %>%
  slice_head(n = min(30, nrow(.))) %>%
  mutate(
    Model = factor(Model, levels = rev(Model)),
    ModelClass = ifelse(ModelType == "Base model", "Base model", "Ensemble")
  )

if (nrow(external_bar_df) > 0) {
  
  p_external_bar <- ggplot(
    external_bar_df,
    aes(x = Model, y = External_validation_AUC, fill = ModelClass)
  ) +
    geom_col(color = "black", linewidth = 0.25, width = 0.72) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey45") +
    geom_text(
      aes(label = sprintf("%.3f", External_validation_AUC)),
      hjust = -0.08,
      size = 3
    ) +
    coord_flip(ylim = c(0, 1.05)) +
    scale_fill_manual(values = c("Base model" = color_25, "Ensemble" = color_con)) +
    labs(
      title = "Top models ranked by external-validation AUC",
      x = "",
      y = "External-validation AUC",
      fill = ""
    ) +
    theme_ml_style(base_size = 12) +
    theme(axis.text.y = element_text(size = 8))
  
  save_plot(
    p_external_bar,
    "Figure_15_top_external_validation_AUC_barplot",
    width = 8.5,
    height = 9.5
  )
}

cv_plot_cols <- auc_training_cv_external_df %>%
  filter(Model %in% model_cols, is.finite(External_validation_AUC)) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), Model) %>%
  slice_head(n = min(20, nrow(.))) %>%
  pull(Model)

cv_box_df <- cv_fold_auc_df %>%
  filter(Model %in% cv_plot_cols, is.finite(Fold_AUC)) %>%
  mutate(Model = factor(Model, levels = rev(cv_plot_cols)))

if (nrow(cv_box_df) > 0) {
  
  p_cv_box <- ggplot(
    cv_box_df,
    aes(x = Model, y = Fold_AUC)
  ) +
    geom_boxplot(
      aes(fill = Model),
      width = 0.62,
      outlier.shape = NA,
      color = "black",
      linewidth = 0.45,
      show.legend = FALSE
    ) +
    geom_jitter(
      width = 0.16,
      height = 0,
      size = 1.4,
      alpha = 0.55,
      color = "grey25"
    ) +
    coord_flip(ylim = c(0, 1)) +
    scale_fill_manual(
      values = colorRampPalette(c(color_con, color_025, color_25))(length(cv_plot_cols))
    ) +
    labs(
      title = "Cross-validation fold AUC stability",
      x = "",
      y = "Fold AUC"
    ) +
    theme_ml_style(base_size = 12) +
    theme(axis.text.y = element_text(size = 8))
  
  save_plot(
    p_cv_box,
    "Figure_16_cross_validation_AUC_stability",
    width = 8.5,
    height = 8.5
  )
}

auc_scatter_df <- auc_training_cv_external_df %>%
  filter(is.finite(Cross_validation_AUC), is.finite(External_validation_AUC)) %>%
  mutate(
    ModelClass = ifelse(ModelType == "Base model", "Base model", "Ensemble"),
    ExternalRank = dplyr::min_rank(dplyr::desc(External_validation_AUC)),
    Label = ifelse(ExternalRank <= 10 | ModelType == "Base model", Model, "")
  )

if (nrow(auc_scatter_df) > 0) {
  
  p_auc_scatter <- ggplot(
    auc_scatter_df,
    aes(x = Cross_validation_AUC, y = External_validation_AUC)
  ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "grey55"
    ) +
    geom_point(
      aes(color = ModelClass, size = CombinationSize),
      alpha = 0.74
    ) +
    geom_text(
      data = auc_scatter_df %>% filter(Label != ""),
      aes(label = Label),
      size = 2.8,
      vjust = -0.65,
      check_overlap = TRUE
    ) +
    scale_color_manual(values = c("Base model" = color_25, "Ensemble" = color_con)) +
    scale_size_continuous(range = c(2.2, 5.2)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = "Cross-validation AUC versus external-validation AUC",
      x = "Cross-validation AUC",
      y = "External-validation AUC",
      color = "",
      size = "Combination size"
    ) +
    theme_ml_style(base_size = 12)
  
  save_plot(
    p_auc_scatter,
    "Figure_17_CV_vs_external_AUC_scatter",
    width = 8,
    height = 6.8
  )
}

top_ensemble_df <- auc_training_cv_external_df %>%
  filter(
    ModelType == "Mean probability ensemble",
    is.finite(External_validation_AUC)
  ) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), Model) %>%
  slice_head(n = min(30, nrow(.)))

if (nrow(top_ensemble_df) > 0) {
  
  ensemble_component_rows <- lapply(seq_len(nrow(top_ensemble_df)), function(i) {
    components <- strsplit(
      top_ensemble_df$Components[i],
      " | ",
      fixed = TRUE
    )[[1]]
    
    data.frame(
      Model = top_ensemble_df$Model[i],
      External_validation_AUC = top_ensemble_df$External_validation_AUC[i],
      BaseModel = base_model_names,
      Included = base_model_names %in% components,
      stringsAsFactors = FALSE
    )
  })
  
  ensemble_component_df <- dplyr::bind_rows(ensemble_component_rows) %>%
    mutate(
      ModelLabel = paste0(Model, " AUC=", sprintf("%.3f", External_validation_AUC)),
      ModelLabel = factor(ModelLabel, levels = rev(unique(ModelLabel))),
      BaseModel = factor(BaseModel, levels = base_model_names)
    )
  
  p_ensemble_heatmap <- ggplot(
    ensemble_component_df,
    aes(x = BaseModel, y = ModelLabel, fill = Included)
  ) +
    geom_tile(color = "white", linewidth = 0.45) +
    scale_fill_manual(values = c("FALSE" = "grey92", "TRUE" = color_25)) +
    labs(
      title = "Component map of top ensemble models",
      x = "Base model",
      y = "",
      fill = "Included"
    ) +
    theme_ml_style(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8)
    )
  
  save_plot(
    p_ensemble_heatmap,
    "Figure_18_top_ensemble_component_heatmap",
    width = 10.5,
    height = 9.5
  )
}

prob_plot_cols <- model_plot_cols[seq_len(min(8, length(model_plot_cols)))]

if (length(prob_plot_cols) > 0) {
  
  external_prob_long_df <- external_eval_pred_df %>%
    dplyr::select(Group, all_of(prob_plot_cols)) %>%
    pivot_longer(
      cols = all_of(prob_plot_cols),
      names_to = "Model",
      values_to = "Probability"
    ) %>%
    filter(is.finite(Probability)) %>%
    mutate(Model = factor(Model, levels = prob_plot_cols))
  
  if (nrow(external_prob_long_df) > 0) {
    
    p_prob_dist <- ggplot(
      external_prob_long_df,
      aes(x = Group, y = Probability, fill = Group)
    ) +
      geom_violin(
        width = 0.85,
        trim = FALSE,
        alpha = 0.62,
        color = "black",
        linewidth = 0.35
      ) +
      geom_boxplot(
        width = 0.22,
        outlier.shape = NA,
        color = "black",
        linewidth = 0.35,
        alpha = 0.95
      ) +
      geom_jitter(
        aes(color = Group),
        width = 0.11,
        size = 1.8,
        alpha = 0.8,
        show.legend = FALSE
      ) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
      facet_wrap(~ Model, ncol = 4) +
      scale_fill_manual(values = group_colors) +
      scale_color_manual(values = group_colors) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(
        title = "External-validation predicted probability distributions",
        x = "",
        y = "Predicted probability of Disease"
      ) +
      theme_ml_style(base_size = 12)
    
    save_plot(
      p_prob_dist,
      "Figure_19_external_validation_probability_distribution",
      width = 11,
      height = 6.8
    )
  }
}

corr_genes <- key_genes[key_genes %in% rownames(expr_combat)]
corr_genes <- corr_genes[seq_len(min(length(corr_genes), 20))]

if (length(corr_genes) >= 2) {
  
  corr_mat <- stats::cor(
    t(expr_combat[corr_genes, , drop = FALSE]),
    method = "spearman",
    use = "pairwise.complete.obs"
  )
  
  png(
    file.path(OUTPUT_DIR, "Figure_20_key_gene_correlation_heatmap.png"),
    width = 1900,
    height = 1700,
    res = 220
  )
  
# 【操作说明】绘制关键基因表达热图。
  pheatmap::pheatmap(
    corr_mat,
    color = colorRampPalette(c(color_con, "white", color_25))(100),
    border_color = "white",
    display_numbers = TRUE,
    number_format = "%.2f",
    fontsize = 9,
    main = "Spearman correlation among key genes"
  )
  
  dev.off()
  
  pdf(
    file.path(OUTPUT_DIR, "Figure_20_key_gene_correlation_heatmap.pdf"),
    width = 8.5,
    height = 7.5
  )
  
# 【操作说明】绘制关键基因表达热图。
  pheatmap::pheatmap(
    corr_mat,
    color = colorRampPalette(c(color_con, "white", color_25))(100),
    border_color = "white",
    display_numbers = TRUE,
    number_format = "%.2f",
    fontsize = 9,
    main = "Spearman correlation among key genes"
  )
  
  dev.off()
}

rank_focus_models <- auc_training_cv_external_df %>%
  filter(is.finite(External_validation_AUC)) %>%
  arrange(dplyr::desc(External_validation_AUC), dplyr::desc(Cross_validation_AUC), Model) %>%
  slice_head(n = min(15, nrow(.))) %>%
  pull(Model)

rank_transition_df <- auc_training_cv_external_df %>%
  dplyr::select(Model, Training_AUC, Cross_validation_AUC, External_validation_AUC) %>%
  pivot_longer(
    cols = c(Training_AUC, Cross_validation_AUC, External_validation_AUC),
    names_to = "Stage",
    values_to = "AUC"
  ) %>%
  filter(is.finite(AUC)) %>%
  mutate(
    Stage = factor(
      Stage,
      levels = c("Training_AUC", "Cross_validation_AUC", "External_validation_AUC"),
      labels = c("Training", "Cross-validation", "External validation")
    )
  ) %>%
  group_by(Stage) %>%
  arrange(dplyr::desc(AUC), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup() %>%
  filter(Model %in% rank_focus_models) %>%
  mutate(Model = factor(Model, levels = rank_focus_models))

if (nrow(rank_transition_df) > 0) {
  
  p_rank_transition <- ggplot(
    rank_transition_df,
    aes(x = Stage, y = Rank, group = Model, color = Model)
  ) +
    geom_line(linewidth = 1.1, alpha = 0.9) +
    geom_point(size = 2.7) +
    scale_y_reverse() +
    scale_color_manual(
      values = colorRampPalette(c(color_con, color_025, color_25))(length(rank_focus_models))
    ) +
    labs(
      title = "Model rank transition across evaluation stages",
      x = "",
      y = "Rank",
      color = "Model"
    ) +
    theme_ml_style(base_size = 12) +
    theme(
      legend.text = element_text(size = 8),
      legend.key.height = grid::unit(0.45, "lines")
    )
  
  save_plot(
    p_rank_transition,
    "Figure_21_model_rank_transition",
    width = 9.5,
    height = 7.2
  )
}


# ==========================================================
# 23. Console summary
# ==========================================================

cat("\n============================================================\n")
cat("GEO + network toxicology ML analysis finished.\n")
cat("Datasets: ", paste(GSE_IDS, collapse = ", "), "\n", sep = "")
cat("Candidate genes in selected GEO datasets: ", length(candidate_present), "\n", sep = "")
cat("Final key genes: ", paste(key_genes, collapse = ", "), "\n", sep = "")
cat("Base ML models evaluated: ", length(base_model_names), "\n", sep = "")
cat("Ensemble combinations evaluated: ", nrow(ensemble_combination_df), "\n", sep = "")
cat("Results saved in folder: ", OUTPUT_DIR, "\n", sep = "")
cat("\nMain output files:\n")
cat("  - GEO_combined_sample_metadata.csv\n")
cat("  - Candidate_genes_detected_in_selected_GEO.csv\n")
cat("  - Candidate_gene_limma_DEG_results.csv\n")
cat("  - ML_LASSO_coefficients.csv\n")
cat("  - ML_RandomForest_importance.csv\n")
cat("  - ML_SVM_RFE_selected_genes.csv\n")
cat("  - ML_XGBoost_importance.csv\n")
cat("  - Integrated_key_gene_voting_table.csv\n")
cat("  - Final_key_genes.csv\n")
cat("  - ML_base_and_ensemble_model_registry.csv\n")
cat("  - ML_model_ensemble_combinations.csv\n")
cat("  - ML_models_selected_for_ROC_DCA_plot.csv\n")
cat("  - ML_model_AUC_summary.csv\n")
cat("  - ML_model_AUC_training_cv_external.csv\n")
cat("  - Key_gene_single_gene_ROC_AUC_summary.csv\n")
cat("  - Decision_curve_ML_models_external_validation.csv\n")
cat("  - Decision_curve_intersection_genes_external_validation.csv\n")
cat("\nRich visualization figures:\n")
cat("  - Figure_14_model_AUC_landscape_heatmap.png/pdf\n")
cat("  - Figure_15_top_external_validation_AUC_barplot.png/pdf\n")
cat("  - Figure_16_cross_validation_AUC_stability.png/pdf\n")
cat("  - Figure_17_CV_vs_external_AUC_scatter.png/pdf\n")
cat("  - Figure_18_top_ensemble_component_heatmap.png/pdf\n")
cat("  - Figure_19_external_validation_probability_distribution.png/pdf\n")
cat("  - Figure_20_key_gene_correlation_heatmap.png/pdf\n")
cat("  - Figure_21_model_rank_transition.png/pdf\n")
cat("  - Figure_22_key_gene_single_gene_ROC_training.png/pdf\n")
cat("  - Figure_23_key_gene_single_gene_ROC_external_validation.png/pdf\n")
cat("============================================================\n")
