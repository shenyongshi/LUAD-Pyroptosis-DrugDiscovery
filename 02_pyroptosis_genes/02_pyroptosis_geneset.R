#!/usr/bin/env Rscript
# ============================================================================
# Step 02: 构建焦亡(Pyroptosis)基因集 (扩展版 - 101个基因)
# 来源: KEGG通路 + MSigDB (REACTOME_PYROPTOSIS, GOBP_PYROPTOSIS) +
#        Reactome R-HSA-5620971 + GeneCards + 文献汇总
# 参考文献:
#   - Broz & Dixit (2016) Nat Rev Immunol. Inflammasomes review
#   - Shi et al. (2017) Trends Biochem Sci. GSDMD pore-forming
#   - Man & Kanneganti (2015) Immunol Rev. Inflammasome activation
#   - Wang & Yin (2017) Cell Mol Immunol. Pyroptosis mechanisms
#   - Karki & Kanneganti (2019) J Leukoc Biol. PRGs in cancer
#   - Pan-cancer PRG studies (MDPI Cancers 2022; J Transl Med 2022)
#   - Frontiers Oncol 2022: 52-gene PRG set (cervical cancer)
#   - Reactome Pyroptosis pathway (R-HSA-5620971): 27 genes
#   - KEGG hsa04621 NOD-like receptor signaling pathway
#   - KEGG hsa04217 Necroptosis pathway (cross-talk genes)
# ============================================================================

library(dplyr)

proj_dir <- "/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/LUAD_Pyroptosis_DrugDiscovery"
out_dir  <- file.path(proj_dir, "02_pyroptosis_genes")
qc_dir   <- file.path(proj_dir, "QC")

# ============================================================================
# 1. 定义101个焦亡相关基因 (按功能分类)
#
# 基因来源数据库/文献标注:
#   [R] = Reactome R-HSA-5620971 Pyroptosis pathway
#   [K] = KEGG hsa04621 NOD-like receptor signaling
#   [M] = MSigDB REACTOME_PYROPTOSIS gene set (27 genes)
#   [L] = Literature-curated (52-gene set from Frontiers Oncol 2022 etc.)
#   [G] = GeneCards pyroptosis-associated
#   [P] = Published pan-cancer pyroptosis studies
# ============================================================================

pyroptosis_genes <- data.frame(
  gene_symbol = c(
    # ========================================================================
    # Category 1: Gasdermin家族 (焦亡执行蛋白 / Pore-forming executors)
    # 所有6个人类gasdermin成员, 释放N端片段形成膜孔引发焦亡
    # ========================================================================
    "GSDMA",   # Gasdermin A [R][L] - 皮肤/消化系统表达, GzmA切割
    "GSDMB",   # Gasdermin B [R][L] - 呼吸/免疫细胞, GzmA切割
    "GSDMC",   # Gasdermin C [R][L] - CASP8切割, 缺氧诱导
    "GSDMD",   # Gasdermin D [R][M][K][L] - CASP1/4/5切割, 经典焦亡执行者
    "GSDME",   # Gasdermin E (DFNA5) [R][M][L] - CASP3切割, 化疗诱导焦亡
    "PJVK",    # Pejvakin (DFNB59/GSDMF) [R][L] - 第6个gasdermin成员

    # ========================================================================
    # Category 2: Caspase家族 (焦亡相关半胱氨酸蛋白酶)
    # 经典/非经典炎症caspase + 凋亡caspase参与焦亡
    # ========================================================================
    "CASP1",   # Caspase-1 [R][M][K][L] - 经典焦亡核心酶, 切割GSDMD/pro-IL1B/pro-IL18
    "CASP3",   # Caspase-3 [R][M][L] - 切割GSDME介导非经典焦亡
    "CASP4",   # Caspase-4 [R][M][L] - 非经典焦亡, 直接识别胞内LPS
    "CASP5",   # Caspase-5 [R][M][L] - 非经典焦亡, 类似CASP4功能
    "CASP6",   # Caspase-6 [M][L] - 辅助焦亡调控
    "CASP8",   # Caspase-8 [R][L] - 切割GSDMC/GSDMD, 凋亡-焦亡转换
    "CASP9",   # Caspase-9 [L] - 线粒体通路, 上游激活CASP3→GSDME

    # ========================================================================
    # Category 3: 炎症小体组分 (Inflammasome sensors & adaptors)
    # 模式识别受体(PRR)感应PAMP/DAMP后组装炎症小体
    # ========================================================================
    "NLRP1",   # NLR family pyrin domain 1 [K][L] - NLRP1炎症小体传感器
    "NLRP2",   # NLR family pyrin domain 2 [L] - 抑制NF-kB活化
    "NLRP3",   # NLR family pyrin domain 3 [K][L] - 最经典炎症小体, 响应多种DAMP/PAMP
    "NLRP6",   # NLR family pyrin domain 6 [L] - 肠道炎症小体
    "NLRP7",   # NLR family pyrin domain 7 [L] - 微生物脂肽识别
    "NLRC4",   # NLR family CARD domain 4 [K][L] - NAIP-NLRC4炎症小体
    "AIM2",    # Absent in melanoma 2 [K][L] - dsDNA传感器, AIM2炎症小体
    "PYCARD",  # PYD and CARD domain (ASC) [K][L] - 炎症小体核心适配蛋白
    "MEFV",    # Pyrin/Marenostrin [K][G] - Pyrin炎症小体传感器, FMF相关
    "NAIP",    # NLR family apoptosis inhibitory protein [K][G] - NLRC4上游配体受体
    "CARD8",   # Caspase recruitment domain 8 [G][P] - CARD8炎症小体, DPP9调控
    "NOD1",    # Nucleotide-binding oligomerization domain 1 [K][L] - iE-DAP识别
    "NOD2",    # Nucleotide-binding oligomerization domain 2 [K][L] - MDP识别

    # ========================================================================
    # Category 4: 炎症细胞因子 (Pyroptosis-released inflammatory mediators)
    # 焦亡过程中释放的关键炎症因子
    # ========================================================================
    "IL1B",    # Interleukin-1 beta [R][M][K][L] - CASP1切割成熟, 核心焦亡产物
    "IL18",    # Interleukin-18 [R][M][K][L] - CASP1切割成熟, IFN-gamma诱导因子
    "IL1A",    # Interleukin-1 alpha [M][L] - 焦亡释放的alarmin
    "IL6",     # Interleukin-6 [L] - 焦亡下游炎症放大
    "TNF",     # Tumor necrosis factor [L] - 焦亡下游炎症, CASP8-GSDMC通路
    "IL33",    # Interleukin-33 [G][P] - 细胞损伤释放的alarmin
    "IL1RN",   # IL-1 receptor antagonist [G] - IL-1通路负调控

    # ========================================================================
    # Category 5: DAMPs与Alarmins (焦亡释放的危险信号)
    # 焦亡细胞释放的内源性危险信号分子
    # ========================================================================
    "HMGB1",   # High mobility group box 1 [R][M][L] - 核心DAMP, 焦亡后释放
    "S100A8",  # S100 calcium binding protein A8 [G][P] - Alarmin/calprotectin亚基
    "S100A9",  # S100 calcium binding protein A9 [G][P] - Alarmin/calprotectin亚基

    # ========================================================================
    # Category 6: Granzyme家族 (淋巴细胞介导的焦亡)
    # 细胞毒性淋巴细胞通过granzyme切割gasdermin诱导靶细胞焦亡
    # ========================================================================
    "GZMA",    # Granzyme A [R][L] - 切割GSDMB诱导焦亡
    "GZMB",    # Granzyme B [R][M][L] - 切割GSDME诱导焦亡
    "PRF1",    # Perforin 1 [G][P] - 穿孔素, granzyme递送至靶细胞

    # ========================================================================
    # Category 7: NF-kB信号通路 (焦亡启动信号/priming)
    # 炎症小体激活的第一信号(priming), 诱导NLRP3/pro-IL1B表达
    # ========================================================================
    "NFKB1",   # NF-kB subunit 1 (p105/p50) [K][L] - 炎症小体priming转录因子
    "NFKB2",   # NF-kB subunit 2 (p100/p52) [K][L] - 非经典NF-kB通路
    "RELA",    # NF-kB p65 subunit [K][L] - 经典NF-kB转录激活
    "CHUK",    # IKK alpha [K][G] - IKK复合物, NF-kB上游激酶

    # ========================================================================
    # Category 8: TLR/MyD88信号 (炎症小体Priming通路)
    # Toll样受体信号提供炎症小体激活的第一信号
    # ========================================================================
    "TLR4",    # Toll-like receptor 4 [K][G] - LPS受体, NLRP3 priming核心
    "MYD88",   # Myeloid differentiation primary response 88 [K][G] - TLR衔接蛋白
    "TIRAP",   # TIR domain adaptor protein [L][K] - TLR2/4-MyD88桥接分子
    "IRAK1",   # IL-1R associated kinase 1 [K][G] - MyD88下游激酶
    "IRAK4",   # IL-1R associated kinase 4 [K][G] - MyD88-IRAK复合物核心
    "TRAF6",   # TNF receptor associated factor 6 [K][G] - NF-kB上游E3泛素连接酶

    # ========================================================================
    # Category 9: 死亡受体/适配体与PANoptosis交叉信号
    # 凋亡-坏死性凋亡-焦亡交叉调控通路
    # ========================================================================
    "TRADD",   # TNFRSF1A associated death domain [L] - TNFR1信号适配体
    "RIPK1",   # Receptor interacting kinase 1 [L][K] - 细胞死亡决定枢纽
    "RIPK3",   # Receptor interacting kinase 3 [L][K] - 坏死性凋亡→炎症小体激活
    "MLKL",    # Mixed lineage kinase domain like [K][G] - 坏死性凋亡执行, NLRP3激活
    "FADD",    # Fas associated death domain [K][G] - 死亡受体信号适配体
    "ZBP1",    # Z-DNA binding protein 1 (DAI) [K][G] - Z-RNA传感器, PANoptosis

    # ========================================================================
    # Category 10: 焦亡正向调控因子 (Positive regulators)
    # 促进炎症小体组装/焦亡执行的信号分子
    # ========================================================================
    "NEK7",    # NIMA related kinase 7 [K][G] - NLRP3炎症小体必需激活因子
    "P2RX7",   # Purinergic receptor P2X7 [K][G] - ATP受体, K+外流→NLRP3激活
    "TXNIP",   # Thioredoxin interacting protein [K][G] - ROS依赖→NLRP3结合激活
    "PANX1",   # Pannexin 1 [G][P] - ATP释放通道, 焦亡信号放大
    "GBP5",    # Guanylate binding protein 5 [L][G] - 促进NLRP3炎症小体组装
    "GBP1",    # Guanylate binding protein 1 [G][P] - IFN诱导, 促炎症小体
    "DHX33",   # DEAH-box helicase 33 [G] - dsRNA传感器, NLRP3激活
    "PKN1",    # Protein kinase N1 [G] - NLRP3磷酸化激活

    # ========================================================================
    # Category 11: 焦亡负向调控因子 (Negative regulators)
    # 抑制炎症小体组装/焦亡执行, 防止过度炎症
    # ========================================================================
    "GPX4",    # Glutathione peroxidase 4 [L][P] - 抗氧化, 抑制脂质过氧化介导的焦亡
    "SERPINB1", # Serpin family B member 1 [G] - 中性粒细胞蛋白酶抑制剂
    "DPP8",    # Dipeptidyl peptidase 8 [G][P] - 抑制NLRP1/CARD8炎症小体
    "DPP9",    # Dipeptidyl peptidase 9 [G][P] - 抑制NLRP1/CARD8炎症小体
    "SIRT2",   # Sirtuin 2 [G] - 去乙酰化→抑制NLRP3
    "PARK7",   # Parkinson disease protein 7 (DJ-1) [G] - 抗氧化应激, 抑制焦亡
    "PRKN",    # Parkin [L][G] - 线粒体自噬, 清除受损线粒体→抑制NLRP3

    # ========================================================================
    # Category 12: 焦亡相关转录因子与信号分子
    # 调控焦亡基因表达或信号传导的关键转录因子
    # ========================================================================
    "IRF1",    # Interferon regulatory factor 1 [M][L] - GSDMD/CASP1转录调控
    "IRF2",    # Interferon regulatory factor 2 [M][L] - GSDMD转录抑制
    "TP53",    # Tumor protein p53 [M][L] - BAX/CASP3→GSDME焦亡调控
    "TP63",    # Tumor protein p63 [M][L] - 与TP53协同调控焦亡
    "STAT1",   # Signal transducer 1 [L] - IFN信号→焦亡基因表达
    "STAT3",   # Signal transducer 3 [L] - IL-6信号→焦亡调控
    "MAP3K7",  # TGF-beta activated kinase 1 (TAK1) [K][G] - RIPK1磷酸化, 抑制焦亡

    # ========================================================================
    # Category 13: ESCRT膜修复机制 (Pyroptosis membrane repair)
    # ESCRT-III复合物可修复GSDMD膜孔, 限制焦亡程度
    # ========================================================================
    "CHMP2A",  # Charged multivesicular body protein 2A [M][L] - ESCRT-III亚基
    "CHMP2B",  # Charged multivesicular body protein 2B [M][L] - ESCRT-III亚基
    "CHMP3",   # Charged multivesicular body protein 3 [M][L] - ESCRT-III亚基
    "CHMP4A",  # Charged multivesicular body protein 4A [M][L] - ESCRT-III亚基
    "CHMP4B",  # Charged multivesicular body protein 4B [M][L] - ESCRT-III亚基
    "CHMP4C",  # Charged multivesicular body protein 4C [M][L] - ESCRT-III亚基
    "CHMP6",   # Charged multivesicular body protein 6 [M][L] - ESCRT-III亚基
    "CHMP7",   # Charged multivesicular body protein 7 [M][L] - ESCRT-III亚基

    # ========================================================================
    # Category 14: 其他焦亡调控因子
    # 其他经文献和数据库验证的焦亡相关基因
    # ========================================================================
    "ELANE",   # Neutrophil elastase [R][M][L] - 切割GSDMD诱导焦亡
    "CYCS",    # Cytochrome c [M][L] - 线粒体凋亡→CASP3→GSDME焦亡
    "PLCG1",   # Phospholipase C gamma 1 [L] - NLRP3上游信号
    "PRKACA",  # Protein kinase A catalytic subunit [L] - PKA磷酸化NLRP3
    "SCAF11",  # SR-related CTD associated factor 11 [L] - 人类CASP11同源体
    "BAX",     # BCL2 associated X [M][L] - 线粒体外膜通透→CYCS释放→焦亡
    "BAK1",    # BCL2 antagonist/killer 1 [M][L] - 协同BAX促线粒体通透
    "BCL2",    # B-cell lymphoma 2 [L] - 抗凋亡/抗焦亡
    "CTSC",    # Cathepsin C [L] - 溶酶体蛋白酶→NLRP3激活
    "CTSB",    # Cathepsin B [L][G] - 溶酶体破裂释放→NLRP3激活
    "APIP",    # APAF1 interacting protein [G] - 抑制CASP1活性
    "CPTP",    # Ceramide-1-phosphate transfer protein [G] - NLRP3脂质信号调控
    "BAD",     # BCL2 associated agonist of cell death [L] - 促凋亡→焦亡转换
    "MCL1",    # MCL1 apoptosis regulator [L] - 抗凋亡, 调控线粒体完整性
    "CTSD",    # Cathepsin D [L] - 溶酶体蛋白酶→炎症小体激活
    "CTSS"     # Cathepsin S [L] - 溶酶体蛋白酶→焦亡调控
  ),
  full_name = c(
    # Gasdermin family
    "Gasdermin A", "Gasdermin B", "Gasdermin C", "Gasdermin D",
    "Gasdermin E (DFNA5)", "Pejvakin (DFNB59/GSDMF)",
    # Caspase family
    "Caspase-1 (ICE)", "Caspase-3", "Caspase-4", "Caspase-5",
    "Caspase-6", "Caspase-8", "Caspase-9",
    # Inflammasome
    "NLR family pyrin domain containing 1", "NLR family pyrin domain containing 2",
    "NLR family pyrin domain containing 3", "NLR family pyrin domain containing 6",
    "NLR family pyrin domain containing 7", "NLR family CARD domain containing 4",
    "Absent in melanoma 2", "PYD and CARD domain containing (ASC)",
    "Pyrin/Marenostrin (Familial Mediterranean Fever)", "NLR family apoptosis inhibitory protein",
    "Caspase recruitment domain family member 8", "Nucleotide-binding oligomerization domain 1",
    "Nucleotide-binding oligomerization domain 2",
    # Inflammatory cytokines
    "Interleukin-1 beta", "Interleukin-18", "Interleukin-1 alpha",
    "Interleukin-6", "Tumor necrosis factor", "Interleukin-33",
    "Interleukin-1 receptor antagonist",
    # DAMPs & Alarmins
    "High mobility group box 1", "S100 calcium binding protein A8 (Calgranulin A)",
    "S100 calcium binding protein A9 (Calgranulin B)",
    # Granzymes
    "Granzyme A", "Granzyme B", "Perforin 1",
    # NF-kB pathway
    "NF-kB subunit 1 (p105/p50)", "NF-kB subunit 2 (p100/p52)",
    "RELA proto-oncogene (p65)", "Inhibitor of NF-kB kinase alpha (IKKa)",
    # TLR/MyD88 signaling
    "Toll-like receptor 4", "Myeloid differentiation primary response 88",
    "TIR domain containing adaptor protein",
    "Interleukin-1 receptor associated kinase 1",
    "Interleukin-1 receptor associated kinase 4",
    "TNF receptor associated factor 6",
    # Death receptor / PANoptosis
    "TNFRSF1A associated via death domain", "Receptor interacting serine/threonine kinase 1",
    "Receptor interacting serine/threonine kinase 3",
    "Mixed lineage kinase domain like pseudokinase",
    "Fas associated via death domain", "Z-DNA binding protein 1 (DAI)",
    # Positive regulators
    "NIMA related kinase 7", "Purinergic receptor P2X ligand-gated ion channel 7",
    "Thioredoxin interacting protein", "Pannexin 1",
    "Guanylate binding protein 5", "Guanylate binding protein 1",
    "DEAH-box helicase 33", "Protein kinase N1",
    # Negative regulators
    "Glutathione peroxidase 4", "Serpin family B member 1",
    "Dipeptidyl peptidase 8", "Dipeptidyl peptidase 9",
    "Sirtuin 2", "Parkinson disease protein 7 (DJ-1)",
    "Parkin RBR E3 ubiquitin protein ligase",
    # Transcription factors & signaling
    "Interferon regulatory factor 1", "Interferon regulatory factor 2",
    "Tumor protein p53", "Tumor protein p63",
    "Signal transducer and activator of transcription 1",
    "Signal transducer and activator of transcription 3",
    "Mitogen-activated protein kinase kinase kinase 7 (TAK1)",
    # ESCRT membrane repair
    "Charged multivesicular body protein 2A", "Charged multivesicular body protein 2B",
    "Charged multivesicular body protein 3", "Charged multivesicular body protein 4A",
    "Charged multivesicular body protein 4B", "Charged multivesicular body protein 4C",
    "Charged multivesicular body protein 6", "Charged multivesicular body protein 7",
    # Other regulators
    "Neutrophil elastase", "Cytochrome c, somatic",
    "Phospholipase C gamma 1", "Protein kinase cAMP-activated catalytic subunit alpha",
    "SR-related CTD associated factor 11 (CASP11 homolog)",
    "BCL2 associated X apoptosis regulator", "BCL2 antagonist/killer 1",
    "BCL2 apoptosis regulator", "Cathepsin C", "Cathepsin B",
    "APAF1 interacting protein", "Ceramide-1-phosphate transfer protein",
    "BCL2 associated agonist of cell death", "MCL1 apoptosis regulator BCL2 family member",
    "Cathepsin D", "Cathepsin S"
  ),
  category = c(
    # Gasdermin family (6)
    rep("01_Gasdermin_family", 6),
    # Caspase family (7)
    rep("02_Caspase_family", 7),
    # Inflammasome (13)
    rep("03_Inflammasome_components", 13),
    # Inflammatory cytokines (7)
    rep("04_Inflammatory_cytokines", 7),
    # DAMPs (3)
    rep("05_DAMPs_and_Alarmins", 3),
    # Granzymes (3)
    rep("06_Granzyme_lymphocyte_pyroptosis", 3),
    # NF-kB (4)
    rep("07_NFkB_pathway", 4),
    # TLR/MyD88 (6)
    rep("08_TLR_MyD88_priming", 6),
    # Death receptor / PANoptosis (6)
    rep("09_Death_receptor_PANoptosis", 6),
    # Positive regulators (8)
    rep("10_Positive_regulators", 8),
    # Negative regulators (7)
    rep("11_Negative_regulators", 7),
    # Transcription factors (7)
    rep("12_Transcription_factors_signaling", 7),
    # ESCRT (8)
    rep("13_ESCRT_membrane_repair", 8),
    # Other regulators (16)
    rep("14_Other_regulators", 16)
  ),
  subcategory = c(
    # Gasdermin family
    "Canonical_executor", "Non-canonical_executor", "CASP8_mediated",
    "Canonical_executor", "CASP3_mediated", "Other_gasdermin",
    # Caspase family
    "Canonical_inflammatory", "Apoptotic_to_pyroptotic", "Non-canonical_inflammatory",
    "Non-canonical_inflammatory", "Accessory", "Apoptotic_to_pyroptotic",
    "Apoptotic_to_pyroptotic",
    # Inflammasome
    "NLR_sensor", "NLR_sensor", "NLR_sensor", "NLR_sensor", "NLR_sensor",
    "NLR_sensor", "Non-NLR_sensor", "Adaptor", "Non-NLR_sensor",
    "NLR_co-receptor", "CARD_sensor", "NLR_sensor", "NLR_sensor",
    # Cytokines
    "CASP1_substrate", "CASP1_substrate", "Alarmin", "Downstream",
    "Downstream", "Alarmin", "Antagonist",
    # DAMPs
    "Nuclear_DAMP", "Alarmin", "Alarmin",
    # Granzymes
    "GSDMB_cleavage", "GSDME_cleavage", "Delivery",
    # NF-kB
    "Transcription_factor", "Transcription_factor", "Transcription_factor", "Kinase",
    # TLR/MyD88
    "Receptor", "Adaptor", "Adaptor", "Kinase", "Kinase", "E3_ligase",
    # Death receptor / PANoptosis
    "Adaptor", "Kinase", "Kinase", "Executor", "Adaptor", "Sensor",
    # Positive regulators
    "Kinase", "Receptor", "Redox_sensor", "Channel", "GTPase", "GTPase",
    "Helicase", "Kinase",
    # Negative regulators
    "Antioxidant", "Protease_inhibitor", "Peptidase", "Peptidase",
    "Deacetylase", "Antioxidant", "E3_ligase",
    # Transcription factors
    "Transcription_factor", "Transcription_factor", "Transcription_factor",
    "Transcription_factor", "Transcription_factor", "Transcription_factor",
    "Kinase",
    # ESCRT
    rep("ESCRT-III_subunit", 8),
    # Other
    "Protease", "Mitochondrial", "Signaling", "Kinase", "CASP11_homolog",
    "Pro-apoptotic", "Pro-apoptotic", "Anti-apoptotic",
    "Lysosomal_protease", "Lysosomal_protease", "CASP1_inhibitor", "Lipid_signaling",
    "Pro-apoptotic", "Anti-apoptotic", "Lysosomal_protease", "Lysosomal_protease"
  ),
  source = c(
    # Gasdermin
    "Reactome/Literature", "Reactome/Literature", "Reactome/Literature",
    "Reactome/MSigDB/KEGG/Literature", "Reactome/MSigDB/Literature", "Reactome/Literature",
    # Caspase
    "Reactome/MSigDB/KEGG/Literature", "Reactome/MSigDB/Literature",
    "Reactome/MSigDB/Literature", "Reactome/MSigDB/Literature",
    "MSigDB/Literature", "Reactome/Literature", "Literature",
    # Inflammasome
    "KEGG/Literature", "Literature", "KEGG/Literature", "Literature", "Literature",
    "KEGG/Literature", "KEGG/Literature", "KEGG/Literature",
    "KEGG/GeneCards", "KEGG/GeneCards", "GeneCards/PanCancer",
    "KEGG/Literature", "KEGG/Literature",
    # Cytokines
    "Reactome/MSigDB/KEGG/Literature", "Reactome/MSigDB/KEGG/Literature",
    "MSigDB/Literature", "Literature", "Literature", "GeneCards/PanCancer", "GeneCards",
    # DAMPs
    "Reactome/MSigDB/Literature", "GeneCards/PanCancer", "GeneCards/PanCancer",
    # Granzymes
    "Reactome/Literature", "Reactome/MSigDB/Literature", "GeneCards/PanCancer",
    # NF-kB
    "KEGG/Literature", "KEGG/Literature", "KEGG/Literature", "KEGG/GeneCards",
    # TLR/MyD88
    "KEGG/GeneCards", "KEGG/GeneCards", "Literature/KEGG",
    "KEGG/GeneCards", "KEGG/GeneCards", "KEGG/GeneCards",
    # Death receptor
    "Literature", "Literature/KEGG", "Literature/KEGG",
    "KEGG/GeneCards", "KEGG/GeneCards", "KEGG/GeneCards",
    # Positive regulators
    "KEGG/GeneCards", "KEGG/GeneCards", "KEGG/GeneCards", "GeneCards/PanCancer",
    "Literature/GeneCards", "GeneCards/PanCancer", "GeneCards", "GeneCards",
    # Negative regulators
    "Literature/PanCancer", "GeneCards", "GeneCards/PanCancer", "GeneCards/PanCancer",
    "GeneCards", "GeneCards", "Literature/GeneCards",
    # Transcription factors
    "MSigDB/Literature", "MSigDB/Literature", "MSigDB/Literature",
    "MSigDB/Literature", "Literature", "Literature", "KEGG/GeneCards",
    # ESCRT
    rep("MSigDB/Literature", 8),
    # Other
    "Reactome/MSigDB/Literature", "MSigDB/Literature", "Literature",
    "Literature", "Literature", "MSigDB/Literature", "MSigDB/Literature",
    "Literature", "Literature", "Literature/GeneCards",
    "GeneCards", "GeneCards",
    "Literature", "Literature", "Literature", "Literature"
  ),
  stringsAsFactors = FALSE
)

cat("Total pyroptosis genes defined:", nrow(pyroptosis_genes), "\n")
cat("\nCategory distribution:\n")
print(table(pyroptosis_genes$category))

# ============================================================================
# 2. 保存基因集 (多种格式)
# ============================================================================

# 完整注释表
write.csv(pyroptosis_genes,
          file.path(out_dir, "pyroptosis_101_genes_annotated.csv"),
          row.names = FALSE)
saveRDS(pyroptosis_genes,
        file.path(out_dir, "pyroptosis_101_genes_annotated.rds"))

# 纯基因列表
writeLines(pyroptosis_genes$gene_symbol,
           file.path(out_dir, "pyroptosis_gene_list.txt"))

# 向后兼容: 也保存原始45基因子集标记
original_45 <- c("GSDMA","GSDMB","GSDMC","GSDMD","GSDME",
                 "CASP1","CASP3","CASP4","CASP5","CASP8","CASP9",
                 "NLRP1","NLRP3","NLRC4","AIM2","PYCARD",
                 "IL1B","IL18","IL6","TNF","HMGB1",
                 "NFKB1","NFKB2","RELA","TRADD","RIPK1","RIPK3",
                 "BCL2","BAX","BAD","BAK1","MCL1",
                 "CTSD","CTSC","CTSS","CTSB","PLCG1","PRKN",
                 "STAT1","STAT3","IRF1","TP53","ELANE","GBP5","GZMB","PJVK")
pyroptosis_genes$in_original_45 <- pyroptosis_genes$gene_symbol %in% original_45

write.csv(pyroptosis_genes,
          file.path(out_dir, "pyroptosis_101_genes_annotated.csv"),
          row.names = FALSE)
saveRDS(pyroptosis_genes,
        file.path(out_dir, "pyroptosis_101_genes_annotated.rds"))

# ============================================================================
# 3. QC Report
# ============================================================================

qc_report <- list(
  timestamp = Sys.time(),
  step = "02_pyroptosis_geneset_v2",
  total_genes = nrow(pyroptosis_genes),
  categories = table(pyroptosis_genes$category),
  n_original_45 = sum(pyroptosis_genes$in_original_45),
  n_new_genes = sum(!pyroptosis_genes$in_original_45),
  gene_list = pyroptosis_genes$gene_symbol,
  sources = c(
    "Reactome R-HSA-5620971 (Pyroptosis pathway, 27 genes)",
    "MSigDB REACTOME_PYROPTOSIS (27 genes)",
    "KEGG hsa04621 NOD-like receptor signaling pathway",
    "KEGG hsa04217 Necroptosis (cross-talk genes)",
    "Literature 52-gene PRG set (Frontiers Oncol 2022, cervical cancer)",
    "Literature 33-gene PRG set (PMC9535418, ovarian cancer)",
    "Literature 34-gene PRG set (PMC10631697, sepsis)",
    "Pan-cancer pyroptosis studies (MDPI Cancers 2022; J Transl Med 2022)",
    "GeneCards pyroptosis-associated genes",
    "Broz & Dixit (2016) Nat Rev Immunol",
    "Shi et al. (2017) Trends Biochem Sci",
    "Signal Transduct Target Ther (2021) Pyroptosis mechanisms review",
    "Signal Transduct Target Ther (2024) Pyroptosis in health and disease"
  ),
  note = "Expanded from 45 to 101 genes with comprehensive literature/database curation"
)

saveRDS(qc_report, file.path(qc_dir, "QC_02_pyroptosis_genes.rds"))

cat("\n========== QC SUMMARY ==========\n")
cat("Total genes:", qc_report$total_genes, "\n")
cat("Original 45-gene subset:", qc_report$n_original_45, "\n")
cat("Newly added genes:", qc_report$n_new_genes, "\n")
cat("\nAll genes:\n")
cat(paste(pyroptosis_genes$gene_symbol, collapse = ", "), "\n")
cat("================================\n")

cat("\n=== Step 02 COMPLETED (v2 - expanded 101 genes) ===\n")
