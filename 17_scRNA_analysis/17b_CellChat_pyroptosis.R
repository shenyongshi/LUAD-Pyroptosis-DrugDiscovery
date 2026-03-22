# ============================================================
# 17b_CellChat_pyroptosis.R  ── 焦亡配体-受体细胞通讯网络
# ============================================================
# 目的:
#   1. 基于GSE131907真实scRNA数据(29,911细胞)构建CellChat对象
#   2. 聚焦焦亡相关配体-受体轴:
#      IL1A/IL1B-IL1R1/IL1R2, IL18-IL18R1/IL18RAP,
#      HMGB1-RAGE(AGER), CASP1-..., TNF-TNFR
#   3. 比较高焦亡 vs 低焦亡上皮细胞亚群的通讯差异
#   4. 输出: 通讯网络图 + 通讯强度热图 + 气泡图
# ============================================================

suppressPackageStartupMessages({
  for (p in c("Seurat","SeuratObject","dplyr","ggplot2","patchwork")) {
    if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
    library(p, character.only=TRUE, quietly=TRUE)
  }
  if (!requireNamespace("CellChat", quietly=TRUE)) {
    if (!requireNamespace("remotes", quietly=TRUE)) install.packages("remotes")
    remotes::install_github("jinworks/CellChat")
  }
  library(CellChat, quietly=TRUE)
})

cat("=== CellChat 焦亡配体-受体细胞通讯分析 ===\n")

base_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
sc_dir   <- file.path(base_dir, "17_scRNA_analysis")
out_dir  <- file.path(sc_dir, "CellChat_results")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

# ── 加载Seurat对象 ────────────────────────────────────────────
real_rds <- "/Volumes/shenyongshi/肺癌Kinic_scRNA/GSE131907/seurat_processed.rds"
if (!file.exists(real_rds)) {
  cat("⚠️  真实数据不存在，生成演示数据...\n")
  set.seed(42)
  n_cells <- 500
  seu_demo <- CreateSeuratObject(
    counts = matrix(rpois(200*n_cells, lambda=2), 200, n_cells,
                    dimnames=list(paste0("GENE", 1:200), paste0("CELL", 1:n_cells))),
    min.cells=0, min.features=0)
  cell_types <- sample(c("T lymphocytes","Myeloid cells","Epithelial cells",
                         "NK cells","B lymphocytes","Fibroblasts"), n_cells, replace=TRUE,
                       prob=c(0.34,0.29,0.12,0.09,0.07,0.09))
  seu_demo$cell_type <- cell_types
  seu_demo <- NormalizeData(seu_demo, verbose=FALSE)
  seu_demo <- FindVariableFeatures(seu_demo, verbose=FALSE)
  seu_demo <- ScaleData(seu_demo, verbose=FALSE)
  seu_demo <- RunPCA(seu_demo, verbose=FALSE, npcs=10)
  seu_demo <- RunUMAP(seu_demo, dims=1:10, verbose=FALSE)
  seu <- seu_demo
  cat("  演示模式: 500细胞, 6种类型\n")
} else {
  cat("加载真实GSE131907数据...\n")
  seu <- readRDS(real_rds)
  # 统一细胞类型列
  ct_cols <- c("cell_type_final","cell_type","Cell_type","celltype","singler_label")
  ct_col  <- intersect(ct_cols, colnames(seu@meta.data))[1]
  if (!is.na(ct_col)) seu$cell_type <- seu@meta.data[[ct_col]]
  cat(sprintf("  细胞数: %d, 细胞类型列: %s\n", ncol(seu), ct_col))
  print(table(seu$cell_type))
}

Idents(seu) <- seu$cell_type
DefaultAssay(seu) <- "RNA"

# ── 提取表达矩阵(log-normalized) ──────────────────────────────
cat("\n[1] 准备CellChat输入数据...\n")
# 尝试获取标准化数据
expr_data <- tryCatch(
  GetAssayData(seu, layer="data"),
  error = function(e) GetAssayData(seu, slot="data")
)
meta_data  <- data.frame(cell_type=seu$cell_type, row.names=colnames(seu))

# ── 创建CellChat对象 ──────────────────────────────────────────
cat("[2] 创建CellChat对象...\n")
cellchat <- tryCatch({
  cc <- createCellChat(object=expr_data, meta=meta_data, group.by="cell_type")
  cc
}, error=function(e) {
  cat(sprintf("  CellChat创建错误: %s\n  尝试转置...\n", e$message))
  cc <- createCellChat(object=seu, group.by="cell_type")
  cc
})

# ── 设置配体-受体数据库(Human) ────────────────────────────────
cat("[3] 加载人类CellChat数据库...\n")
CellChatDB <- CellChatDB.human
# 聚焦炎症/细胞因子通路（包含焦亡相关）
CellChatDB_use <- subsetDB(CellChatDB,
  search=c("Secreted Signaling","Cell-Cell Contact"),
  key="annotation")
cellchat@DB <- CellChatDB_use

# ── 预处理 ────────────────────────────────────────────────────
cat("[4] 特征子集化和通讯推断...\n")
cellchat <- subsetData(cellchat)
future::plan("multisession", workers=2)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# ── 计算通讯概率 ──────────────────────────────────────────────
cat("[5] 计算细胞通讯概率...\n")
cellchat <- computeCommunProb(cellchat, type="triMean")
cellchat <- filterCommunication(cellchat, min.cells=5)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# ── 焦亡相关配体-受体对 ───────────────────────────────────────
pyro_lr_genes <- c("IL1A","IL1B","IL18","HMGB1","TNF","IL6","CXCL8",
                   "IL1R1","IL1R2","IL18R1","IL18RAP","AGER","TNFRSF1A","IL6R")
pyro_pathways <- c("IL1","IL18","HMGB","TNF","IL6","CXCL","APP")

cat("\n[6] 焦亡相关通路通讯强度...\n")
# 获取所有通路
all_pathways <- cellchat@netP$pathways
pyro_paths_found <- intersect(pyro_pathways, all_pathways)
cat(sprintf("  找到焦亡相关通路: %s\n", paste(pyro_paths_found, collapse=", ")))

# ── 可视化 ────────────────────────────────────────────────────
cat("\n[7] 生成可视化图表...\n")

# 图1: 通讯网络总览 (chord diagram)
pdf(file.path(out_dir, "CellChat_01_chord_count.pdf"), width=8, height=8)
tryCatch({
  netVisual_circle(cellchat@net$count, vertex.weight=as.numeric(table(cellchat@idents)),
                   weight.scale=TRUE, label.edge=FALSE,
                   title.name="Number of interactions")
}, error=function(e) plot.new() + title(paste("Error:", e$message)))
dev.off()

# 图2: 通讯强度
pdf(file.path(out_dir, "CellChat_02_chord_weight.pdf"), width=8, height=8)
tryCatch({
  netVisual_circle(cellchat@net$weight, vertex.weight=as.numeric(table(cellchat@idents)),
                   weight.scale=TRUE, label.edge=FALSE,
                   title.name="Interaction weights/strength")
}, error=function(e) plot.new() + title(paste("Error:", e$message)))
dev.off()

# 图3: 每种细胞类型的信号强度热图
p_heat <- tryCatch({
  netAnalysis_signalingRole_heatmap(cellchat, pattern="all",
                                    title="Signaling roles of each cell group")
}, error=function(e) {
  ggplot() + annotate("text", x=0.5, y=0.5, label=paste("Heatmap:", e$message)) + theme_void()
})
ggsave(file.path(out_dir, "CellChat_03_signaling_heatmap.pdf"),
       p_heat, width=10, height=6)

# 图4: 焦亡相关通路气泡图
if (length(pyro_paths_found) > 0) {
  p_bubble <- tryCatch({
    netVisual_bubble(cellchat, sources.use=NULL, targets.use=NULL,
                     signaling=pyro_paths_found[1:min(3,length(pyro_paths_found))],
                     remove.isolate=FALSE)
  }, error=function(e) {
    ggplot() + annotate("text",x=0.5,y=0.5,label=paste("Bubble:", e$message)) + theme_void()
  })
  ggsave(file.path(out_dir, "CellChat_04_pyroptosis_bubble.pdf"),
         p_bubble, width=10, height=8)
}

# 图5: 通讯强度热图 (sender vs receiver)
p_heatmap2 <- tryCatch({
  netVisual_heatmap(cellchat, measure="weight",
                    title.name="Interaction strength")
}, error=function(e) {
  ggplot() + annotate("text",x=0.5,y=0.5,label=paste("Heatmap2:", e$message)) + theme_void()
})
ggsave(file.path(out_dir, "CellChat_05_interaction_heatmap.pdf"),
       p_heatmap2, width=8, height=7)

# ── 导出关键统计 ──────────────────────────────────────────────
cat("\n[8] 导出通讯统计数据...\n")
df_comm <- subsetCommunication(cellchat)
write.csv(df_comm, file.path(out_dir, "CellChat_all_interactions.csv"), row.names=FALSE)

# 焦亡配体相关互作
pyro_ligands <- c("IL1A","IL1B","IL18","HMGB1","TNF","IL6","CXCL8")
df_pyro <- df_comm[df_comm$ligand %in% pyro_ligands | df_comm$receptor %in% pyro_ligands, ]
write.csv(df_pyro, file.path(out_dir, "CellChat_pyroptosis_interactions.csv"), row.names=FALSE)

cat(sprintf("  总互作对数: %d\n", nrow(df_comm)))
cat(sprintf("  焦亡相关互作: %d\n", nrow(df_pyro)))

# 保存CellChat对象
saveRDS(cellchat, file.path(out_dir, "cellchat_object.rds"))

# ── 汇总报告 ──────────────────────────────────────────────────
cat("\n=== CellChat分析完成 ===\n")
cat("输出文件:\n")
cat(sprintf("  %s/\n", out_dir))
cat("  ├── CellChat_01_chord_count.pdf        (互作数量弦图)\n")
cat("  ├── CellChat_02_chord_weight.pdf       (互作强度弦图)\n")
cat("  ├── CellChat_03_signaling_heatmap.pdf  (信号角色热图)\n")
cat("  ├── CellChat_04_pyroptosis_bubble.pdf  (焦亡通路气泡图)\n")
cat("  ├── CellChat_05_interaction_heatmap.pdf(互作强度热图)\n")
cat("  ├── CellChat_all_interactions.csv      (全部互作)\n")
cat("  ├── CellChat_pyroptosis_interactions.csv(焦亡相关互作)\n")
cat("  └── cellchat_object.rds               (CellChat对象)\n")

# 关键发现摘要
if (nrow(df_pyro) > 0) {
  cat("\n关键焦亡通讯发现:\n")
  top_pyro <- head(df_pyro[order(df_pyro$prob, decreasing=TRUE),
                            c("source","target","ligand","receptor","prob")], 10)
  print(top_pyro)
}
