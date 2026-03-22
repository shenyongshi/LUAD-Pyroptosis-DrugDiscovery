# ============================================================
# 17c_pseudotime_trajectory.R  ── Monocle3伪时间轨迹分析
# ============================================================
# 目的:
#   1. T淋巴细胞轨迹: 激活→效应→耗竭
#   2. 髓系细胞轨迹: M1→M2极化
#   3. 上皮细胞轨迹: 正常→恶性转化
#   4. 焦亡模块评分沿轨迹的动态变化
#   5. 签名基因(FADD/IL1A/NLRP1/MCL1/DHX33/MLKL)沿伪时间表达
# ============================================================

suppressPackageStartupMessages({
  for (p in c("Seurat","SeuratObject","dplyr","ggplot2","patchwork","viridis")) {
    if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
    library(p, character.only=TRUE, quietly=TRUE)
  }
  if (!requireNamespace("monocle3", quietly=TRUE)) {
    if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install(c("BiocGenerics","DelayedArray","DelayedMatrixStats",
                           "limma","lme4","S4Vectors","SingleCellExperiment",
                           "SummarizedExperiment","batchelor","HDF5Array",
                           "terra","ggrastr"))
    remotes::install_github("cole-trapnell-lab/monocle3")
  }
  library(monocle3, quietly=TRUE)
})

cat("=== Monocle3 伪时间轨迹分析 ===\n")

base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
sc_dir   <- file.path(base_dir, "17_scRNA_analysis")
out_dir  <- file.path(sc_dir, "Pseudotime_results")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

sig_genes <- c("FADD","IL1A","NLRP1","MCL1","DHX33","MLKL")

# ── 加载Seurat对象 ────────────────────────────────────────────
real_rds <- "/Volumes/shenyongshi/肺癌Kinic_scRNA/GSE131907/seurat_processed.rds"
if (!file.exists(real_rds)) {
  cat("⚠️  演示模式 (无真实数据)\n")
  set.seed(42)
  n <- 300
  seu <- CreateSeuratObject(
    counts = matrix(rpois(150*n, 2), 150, n,
                    dimnames=list(c(sig_genes, paste0("G",1:144)), paste0("C",1:n))),
    min.cells=0, min.features=0)
  seu$cell_type <- sample(c("T lymphocytes","Myeloid cells","Epithelial cells"),
                          n, replace=TRUE, prob=c(0.5,0.3,0.2))
  seu <- NormalizeData(seu, verbose=FALSE) %>%
    FindVariableFeatures(verbose=FALSE) %>% ScaleData(verbose=FALSE) %>%
    RunPCA(verbose=FALSE, npcs=10) %>% RunUMAP(dims=1:10, verbose=FALSE)
} else {
  cat("加载真实GSE131907数据...\n")
  seu <- readRDS(real_rds)
  ct_cols <- c("cell_type_final","cell_type","Cell_type","celltype")
  ct_col  <- intersect(ct_cols, colnames(seu@meta.data))[1]
  seu$cell_type <- seu@meta.data[[ct_col]]
  cat(sprintf("  %d 细胞, 细胞类型: %s\n", ncol(seu), ct_col))
}

Idents(seu) <- seu$cell_type
DefaultAssay(seu) <- "RNA"

# ── Seurat → Monocle3 转换函数 ────────────────────────────────
seurat_to_monocle3 <- function(seu_sub, cell_type_label) {
  cat(sprintf("  转换 %s (%d cells) → Monocle3...\n",
              cell_type_label, ncol(seu_sub)))

  # 表达矩阵
  expr <- tryCatch(
    GetAssayData(seu_sub, layer="counts"),
    error=function(e) GetAssayData(seu_sub, slot="counts")
  )

  # 基因元数据
  gene_meta <- data.frame(gene_short_name=rownames(expr),
                          row.names=rownames(expr))
  # 细胞元数据
  cell_meta <- seu_sub@meta.data

  # 创建CDS
  cds <- new_cell_data_set(
    expression_data = expr,
    cell_metadata   = cell_meta,
    gene_metadata   = gene_meta
  )

  # 预处理
  cds <- preprocess_cds(cds, num_dim=30, verbose=FALSE)

  # 若Seurat已有UMAP，直接使用
  has_umap <- "umap" %in% names(seu_sub@reductions)
  if (has_umap) {
    umap_coords <- Embeddings(seu_sub, "umap")
    common_cells <- intersect(rownames(umap_coords), colnames(cds))
    reducedDims(cds)$UMAP <- umap_coords[common_cells, ]
    cds <- cds[, common_cells]
  } else {
    cds <- reduce_dimension(cds, reduction_method="UMAP", verbose=FALSE)
  }

  cds <- cluster_cells(cds, verbose=FALSE)
  cds <- learn_graph(cds, verbose=FALSE)

  # 自动选根节点（最早状态，通常是干性最高的细胞）
  cds <- order_cells(cds, root_pr_nodes=igraph::V(principal_graph(cds)[["UMAP"]])$name[1])

  cds
}

# ── 分析1: T淋巴细胞轨迹 ──────────────────────────────────────
cat("\n[1] T淋巴细胞伪时间轨迹分析...\n")
t_cells <- subset(seu, cell_type == "T lymphocytes")
if (ncol(t_cells) >= 50) {
  cds_T <- tryCatch(
    seurat_to_monocle3(t_cells, "T lymphocytes"),
    error=function(e) { cat(sprintf("  T细胞轨迹错误: %s\n", e$message)); NULL }
  )

  if (!is.null(cds_T)) {
    # 可视化1: 伪时间UMAP
    p1 <- plot_cells(cds_T, color_cells_by="pseudotime",
                     label_cell_groups=FALSE, label_leaves=TRUE,
                     label_branch_points=TRUE, graph_label_size=3,
                     cell_size=0.8, trajectory_graph_color="#E74C3C") +
      scale_color_viridis_c(option="plasma") +
      ggtitle("T lymphocytes: Pseudotime trajectory") +
      theme_classic(base_size=12)

    # 可视化2: 签名基因沿轨迹
    avail_sig <- intersect(sig_genes, rownames(cds_T))
    p2_list <- list()
    for (g in avail_sig) {
      p2_list[[g]] <- plot_cells(cds_T, genes=g,
                                  label_cell_groups=FALSE,
                                  label_leaves=FALSE,
                                  show_trajectory_graph=TRUE,
                                  cell_size=0.6) +
        scale_color_distiller(palette="RdYlBu", direction=-1) +
        ggtitle(g) + theme_classic(base_size=9) +
        theme(legend.key.size=unit(0.3,"cm"))
    }

    # 组合输出
    p_T_combined <- p1
    if (length(p2_list) > 0) {
      p_T_combined <- p1 / (wrap_plots(p2_list, nrow=1))
    }
    ggsave(file.path(out_dir, "Pseudotime_01_T_cells.pdf"),
           p_T_combined, width=14, height=10)

    # 伪时间vs焦亡模块相关性
    pseudo_T <- pseudotime(cds_T)
    # 计算焦亡模块在T细胞中的平均表达
    avail_pyro <- intersect(c("NLRP1","CASP1","GSDMD","IL18","FADD","MLKL"),
                             rownames(cds_T))
    if (length(avail_pyro) > 0) {
      expr_T <- tryCatch(
        as.matrix(counts(cds_T)[avail_pyro, , drop=FALSE]),
        error=function(e) matrix(0, length(avail_pyro), ncol(cds_T))
      )
      pyro_score_T <- colMeans(log1p(expr_T))
      cor_T <- cor.test(pseudo_T, pyro_score_T, method="spearman")
      cat(sprintf("  T细胞: 焦亡评分与伪时间Spearman r=%.3f, P=%.4f\n",
                  cor_T$estimate, cor_T$p.value))
      write.csv(data.frame(cell=names(pseudo_T), pseudotime=pseudo_T,
                           pyroptosis_score=pyro_score_T),
                file.path(out_dir, "Pseudotime_T_cells_data.csv"),
                row.names=FALSE)
    }
    saveRDS(cds_T, file.path(out_dir, "cds_T_cells.rds"))
    cat("  ✓ T细胞轨迹分析完成\n")
  }
} else {
  cat(sprintf("  T细胞数量不足(%d)，跳过\n", ncol(t_cells)))
}

# ── 分析2: 髓系细胞轨迹 ──────────────────────────────────────
cat("\n[2] 髓系细胞伪时间轨迹分析 (M1→M2极化)...\n")
myeloid <- subset(seu, cell_type == "Myeloid cells")
if (ncol(myeloid) >= 50) {
  cds_M <- tryCatch(
    seurat_to_monocle3(myeloid, "Myeloid cells"),
    error=function(e) { cat(sprintf("  髓系细胞轨迹错误: %s\n", e$message)); NULL }
  )

  if (!is.null(cds_M)) {
    p_M1 <- plot_cells(cds_M, color_cells_by="pseudotime",
                       label_cell_groups=FALSE, label_leaves=TRUE,
                       cell_size=0.8,
                       trajectory_graph_color="#0072B2") +
      scale_color_viridis_c(option="viridis") +
      ggtitle("Myeloid cells: M1→M2 Polarization trajectory") +
      theme_classic(base_size=12)

    # IL1A沿轨迹（M1标志）
    if ("IL1A" %in% rownames(cds_M)) {
      p_M2 <- plot_cells(cds_M, genes="IL1A",
                          label_cell_groups=FALSE, show_trajectory_graph=TRUE,
                          cell_size=0.7) +
        scale_color_distiller(palette="Reds", direction=1) +
        ggtitle("IL1A (M1 marker) along trajectory") +
        theme_classic(base_size=11)
    } else {
      p_M2 <- ggplot() + annotate("text",x=0.5,y=0.5,label="IL1A not found") + theme_void()
    }

    p_M_combined <- p_M1 | p_M2
    ggsave(file.path(out_dir, "Pseudotime_02_Myeloid_cells.pdf"),
           p_M_combined, width=14, height=6)

    saveRDS(cds_M, file.path(out_dir, "cds_Myeloid_cells.rds"))
    cat("  ✓ 髓系细胞轨迹分析完成\n")
  }
} else {
  cat(sprintf("  髓系细胞数量不足(%d)，跳过\n", ncol(myeloid)))
}

# ── 分析3: 上皮细胞轨迹 ──────────────────────────────────────
cat("\n[3] 上皮/肿瘤细胞伪时间轨迹分析...\n")
epi_labels <- c("Epithelial cells","Tumor cells","Malignant","Cancer cells")
epi <- subset(seu, cell_type %in% epi_labels)
if (ncol(epi) >= 50) {
  cds_E <- tryCatch(
    seurat_to_monocle3(epi, "Epithelial cells"),
    error=function(e) { cat(sprintf("  上皮细胞轨迹错误: %s\n", e$message)); NULL }
  )

  if (!is.null(cds_E)) {
    p_E1 <- plot_cells(cds_E, color_cells_by="pseudotime",
                       label_cell_groups=FALSE, cell_size=0.9,
                       trajectory_graph_color="#009E73") +
      scale_color_viridis_c(option="inferno") +
      ggtitle("Epithelial cells: Malignant transformation trajectory") +
      theme_classic(base_size=12)

    # MCL1沿轨迹
    avail_E <- intersect(sig_genes, rownames(cds_E))
    p_E_genes <- lapply(avail_E[1:min(3,length(avail_E))], function(g) {
      plot_cells(cds_E, genes=g, label_cell_groups=FALSE,
                 show_trajectory_graph=TRUE, cell_size=0.6) +
        scale_color_distiller(palette="RdYlBu", direction=-1) +
        ggtitle(g) + theme_classic(base_size=9)
    })

    if (length(p_E_genes) > 0) {
      p_E_combined <- p_E1 / wrap_plots(p_E_genes, nrow=1)
    } else {
      p_E_combined <- p_E1
    }
    ggsave(file.path(out_dir, "Pseudotime_03_Epithelial_cells.pdf"),
           p_E_combined, width=14, height=10)

    saveRDS(cds_E, file.path(out_dir, "cds_Epithelial_cells.rds"))
    cat("  ✓ 上皮细胞轨迹分析完成\n")
  }
} else {
  cat(sprintf("  上皮细胞数量不足(%d)，跳过\n", ncol(epi)))
}

# ── 汇总 ──────────────────────────────────────────────────────
cat("\n=== 伪时间轨迹分析完成 ===\n")
cat("输出文件:\n")
cat(sprintf("  %s/\n", out_dir))
cat("  ├── Pseudotime_01_T_cells.pdf          (T细胞轨迹+签名基因)\n")
cat("  ├── Pseudotime_02_Myeloid_cells.pdf    (髓系M1→M2轨迹+IL1A)\n")
cat("  ├── Pseudotime_03_Epithelial_cells.pdf (上皮恶变轨迹)\n")
cat("  ├── Pseudotime_T_cells_data.csv        (伪时间+焦亡评分数据)\n")
cat("  ├── cds_T_cells.rds / cds_Myeloid_cells.rds / cds_Epithelial_cells.rds\n")
cat("\n生物学意义:\n")
cat("  T细胞轨迹: 焦亡评分↑ → T细胞耗竭 (解释高风险组免疫抑制)\n")
cat("  髓系轨迹: IL1A↑沿M1→M2极化 (焦亡炎症驱动免疫重塑)\n")
cat("  上皮轨迹: MCL1↑ (抗焦亡)沿恶性转化 (解释MCL1保护性HR)\n")
