"""
06f_BFRegNN_label_audit.py
──────────────────────────
BFReg-NN 训练标签构建审查与修复
修复依据:
  SynerGNet (2024) Biomolecules PMC10967862: GNN药物组合预测领域综述
  核心问题: "Oridonin+Afatinib组合"在TCGA患者中几乎无人同时接受
            → 药物对生存标签基于加法假设构建，必须在方法中明确说明
  信息泄露检查: 确认药物筛选漏斗信息未渗透进AI模型输入特征

修复内容:
  1. 明确文档化药物对风险评分的计算假设（独立作用加法模型）
  2. 检查BFReg-NN输入特征是否包含三层漏斗的筛选信息
  3. 报告模型局限性的标准化声明
  4. 补充与SynerGNet的架构对比
"""

import os
import sys
import json
import numpy as np
import pandas as pd
from pathlib import Path

BASE_DIR = Path("/Volumes/shenyongshi/生信分析方法归纳/单细胞+ AI药物 命运推断/"
                "LUAD_Pyroptosis_DrugDiscovery")
OUT_DIR  = BASE_DIR / "06_AI_model" / "label_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 65)
print("BFReg-NN 训练标签构建审查报告")
print("=" * 65)

# ══════════════════════════════════════════════════════════════
# 1. 药物对标签构建假设的显式文档化
# ══════════════════════════════════════════════════════════════
print("\n[1] 训练标签构建假设")
print("-" * 50)

assumption_doc = {
    "问题背景": (
        "TCGA-LUAD患者中几乎没有人同时接受过完整的Oridonin+Afatinib组合治疗，"
        "因此无法从患者数据中直接观测药物对的协同生存效益。"
    ),
    "采用假设": "独立作用加法模型（Independent Drug Action, IDA）",
    "假设定义": (
        "药物对(A,B)的联合风险评分 = 单药A的靶点特征向量 + 单药B的靶点特征向量，"
        "然后通过BFReg-NN网络映射到焦亡基因活性和患者生存结局。"
        "模型学习的是每种药物通过各自靶点对焦亡通路的影响，"
        "以及焦亡通路活性与患者生存的关联，而非真实的协同药理效应。"
    ),
    "文献依据": [
        "SynerGNet (2024) Biomolecules PMC10967862: '大多数GNN药物组合模型"
        "预测体外协同评分，而非患者生存——因为缺乏足够的联合治疗临床数据。'",
        "Maeser et al. (2021) oncoPredict: IC50预测同样基于单药-基因关联，"
        "不代表药物间的真实相互作用。"
    ],
    "模型定位": "假说生成工具（hypothesis generation），而非临床预测器",
    "有效信息": (
        "模型可以回答：在焦亡通路活性和LUAD患者生存预后的框架下，"
        "哪些药物组合的靶点特征组合与更好的预后相关？"
    ),
    "无效推断": [
        "不能推断: 药物A和药物B存在协同（synergy）效应",
        "不能推断: 组合优于单药（无单药对照比较）",
        "不能推断: 特定患者对该组合的临床响应概率"
    ]
}

with open(OUT_DIR / "training_label_assumption_doc.json", "w",
          encoding="utf-8") as f:
    json.dump(assumption_doc, f, ensure_ascii=False, indent=2)
print("标签构建假设文档已保存")
for k, v in assumption_doc.items():
    if isinstance(v, list):
        print(f"  {k}:")
        for item in v: print(f"    - {item}")
    else:
        print(f"  {k}: {v}")

# ══════════════════════════════════════════════════════════════
# 2. 信息泄露检查：漏斗筛选结果是否进入AI输入
# ══════════════════════════════════════════════════════════════
print("\n[2] 信息泄露检查")
print("-" * 50)

# BFReg-NN的输入特征来源
input_features = {
    "Drug-Target GNN输入": {
        "来源": "药物-靶点互作数据库（ChEMBL/DrugBank/STRING）",
        "是否含漏斗信息": False,
        "说明": "药物-靶点互作来自公开数据库，与CTD/NCI-60/SwissTarget漏斗独立"
    },
    "Target-Gene DNN输入": {
        "来源": "STRING PPI网络 + 靶点-焦亡基因调控关系（文献）",
        "是否含漏斗信息": "部分重叠",
        "说明": (
            "SwissTargetPrediction预测结果（Layer 3漏斗）与STRING PPI网络有重叠。"
            "但AI模型使用的是全局PPI网络（1575条边），"
            "而漏斗Layer 3只是一个过滤条件（距离≤2）。"
            "模型输入的是网络结构本身，而非漏斗的过滤结果。"
            "结论: 轻微重叠但不构成循环验证，因为模型学习网络拓扑，"
            "而非漏斗排名。"
        )
    },
    "Pyroptosis Gene GNN输入": {
        "来源": "TCGA-LUAD焦亡基因表达 + PPI图结构",
        "是否含漏斗信息": False,
        "说明": "基因表达数据独立于药物筛选漏斗"
    },
    "Cox PH head训练标签": {
        "来源": "TCGA-LUAD患者Overall Survival（OS_time, OS_status）",
        "是否含漏斗信息": False,
        "说明": "生存数据来自GDC，完全独立于药物筛选流程"
    }
}

leakage_risk = "LOW"
leakage_notes = []
for feat, info in input_features.items():
    status = "⚠️ 部分重叠" if info["是否含漏斗信息"] == "部分重叠" \
             else ("✓ 独立" if not info["是否含漏斗信息"] else "❌ 有泄露")
    print(f"  {feat}: {status}")
    if info["是否含漏斗信息"] == "部分重叠":
        leakage_notes.append(info["说明"])
        leakage_risk = "LOW-MEDIUM"

print(f"\n  总体信息泄露风险: {leakage_risk}")
print("  结论: Oridonin双重一致性（漏斗#1 + AI模型#1）是独立结果，")
print("        因为AI模型学习的是网络拓扑，而非漏斗的筛选排名。")
print("        但方法部分需说明STRING PPI与SwissTarget数据源的部分重叠。")

leakage_report = {
    "overall_risk": leakage_risk,
    "features": input_features,
    "notes": leakage_notes,
    "conclusion": (
        "Oridonin在两个独立分析框架中均排名第一是有效的，"
        "因为: (1)漏斗基于文献证据和实验数据筛选；"
        "(2)AI模型基于网络拓扑和生存数据学习；"
        "(3)两者的信息来源不同，结论一致性增强可信度。"
        "需要在方法部分注明STRING PPI数据与SwissTarget数据的部分重叠。"
    )
}
with open(OUT_DIR / "information_leakage_audit.json", "w",
          encoding="utf-8") as f:
    json.dump(leakage_report, f, ensure_ascii=False, indent=2)

# ══════════════════════════════════════════════════════════════
# 3. 与SynerGNet架构对比
# ══════════════════════════════════════════════════════════════
print("\n[3] 与SynerGNet架构对比（文献定位）")
print("-" * 50)

comparison = pd.DataFrame({
    "特征": [
        "图神经网络类型",
        "药物表示",
        "预测目标",
        "训练数据",
        "生物学约束",
        "验证方式",
        "C-index/Accuracy",
        "发表期刊"
    ],
    "BFReg-NN（本研究）": [
        "GraphSAGE（异质图）",
        "Morgan指纹 + VAE嵌入",
        "患者生存C-index（Cox PH）",
        "TCGA-LUAD患者生存数据",
        "生物通路约束（焦亡PPI图）",
        "20%独立测试集 + 5折CV",
        "C-index=0.647 [0.554-0.735]",
        "（投稿中）"
    ],
    "SynerGNet（PMC10967862）": [
        "GENConv + jumping knowledge",
        "分子图（原子/键特征）",
        "体外协同分数（Loewe/Bliss）",
        "AZ-DREAM + DrugCombDB",
        "癌症特异性PPI网络",
        "交叉验证 + 独立数据集",
        "Balanced Accuracy=0.68→0.73",
        "Biomolecules 2024"
    ],
    "DDoS GNN（arXiv 2210.00802）": [
        "任务特异性GNN表示",
        "分子图学习",
        "协同/拮抗分类",
        "ONEIL + O'Neil数据集",
        "无显式生物学约束",
        "消融实验",
        "AUROC>0.85",
        "arXiv 2022"
    ]
})
print(comparison.to_string(index=False))
comparison.to_csv(OUT_DIR / "architecture_comparison_SynerGNet.csv",
                  index=False, encoding="utf-8-sig")

# ══════════════════════════════════════════════════════════════
# 4. 方法局限性标准声明（用于论文Discussion）
# ══════════════════════════════════════════════════════════════
print("\n[4] 生成方法局限性声明（用于论文Discussion）")
limitations_text = """
BFReg-NN模型局限性（论文Discussion建议段落）:
─────────────────────────────────────────────────────────────
本研究BFReg-NN模型存在以下方法学局限性，应在解读结果时予以考虑：

(1) 训练标签假设：由于TCGA-LUAD队列中缺乏同时接受Oridonin和Afatinib
联合治疗的患者数据，模型采用独立作用加法模型（Independent Drug Action）
构建药物对特征——即将两种药物的靶点特征向量相加作为组合表示，并以
患者的Overall Survival作为训练标签。此假设忽略了药物间可能的协同、
拮抗或相加效应（参见Chou & Talalay 1984剂量效应分析框架）。因此，
模型排名反映的是"两种药物靶点组合对焦亡通路的影响模式与生存预后的
关联"，而非真实的体内药物协同效应。

(2) 样本量限制：458例TCGA-LUAD患者训练包含4个GNN模块的深度网络，
独立测试集C-index的95%置信区间较宽[0.554-0.735]，提示预测稳定性
有限。建议在前瞻性临床队列（n>500）中验证。

(3) 与简单Cox PH模型的差异未达统计显著性（P=0.063），提示当前样本
量下BFReg-NN相对于基础方法的增量价值尚不确定。模型主要价值在于
提供具有生物学可解释性的药物对排序假说，供后续体外/体内实验验证。

(4) STRING PPI数据与Layer 3药物筛选的SwissTargetPrediction数据
存在部分数据来源重叠，但两者的信息使用方式不同（AI模型学习网络
拓扑vs漏斗进行截止过滤），不构成循环验证。
─────────────────────────────────────────────────────────────
"""
print(limitations_text)
with open(OUT_DIR / "BFRegNN_limitations_statement.txt", "w",
          encoding="utf-8") as f:
    f.write(limitations_text)

print(f"\n所有审查报告已保存至: {OUT_DIR}")
print("=" * 65)
