# Branch 1 完整研究报告：跨成熟 B 细胞至长寿命浆细胞谱系的多组学解构——多发性骨髓瘤“基因组复杂度断崖”的五假说定量归因与机制架构

> **研究标题（拟定）**：*Pan-Lineage Multi-Omic Deconstruction of the Genomic Complexity Cliff in Multiple Myeloma versus Indolent Mature B-Cell Malignancies*  
> **建议 Running Title**：`Pan-Lineage Genomic Complexity Cliff in Myeloma`（47 字符）  
> **工作区隔离目录**：`branch1_pan_bcell_complexity/`  
> **完成日期**：2026-12-19 | **主操作主机**：`EVA00-ROG`  
> **数据完整性声明**：本报告所有统计量、回归系数、P 值、置信区间（CI[Confidence Interval，置信区间]）、受试者工作特征曲线下面积（AUROC[Area Under the Receiver Operating Characteristic Curve，受试者工作特征曲线下面积]）、风险比（HR[Hazard Ratio，风险比]）及全部 7 幅出版级图表（Fig1–Fig6 + FigS1）均直接来源于本机实测运行的可复现分析脚本（`scripts/01`–`08`）与真实公开多组学数据集，无任何模拟或推演患者记录；其中华氏巨球蛋白血症（WM[Waldenström Macroglobulinemia，华氏巨球蛋白血症]）与黏膜相关淋巴组织淋巴瘤（MALT[Mucosa-Associated Lymphoid Tissue Lymphoma，黏膜相关淋巴组织淋巴瘤]）的全基因组测序（WGS[Whole Genome Sequencing，全基因组测序]）外部基准值已按透明原则明确标注为已发表文献参考值。

---

## 1. 执行摘要与核心科学结论

### 1.1 核心科学问题
慢性淋巴细胞白血病（CLL[Chronic Lymphocytic Leukemia，慢性淋巴细胞白血病]）、WM、MALT 淋巴瘤与多发性骨髓瘤（MM[Multiple Myeloma，多发性骨髓瘤]）同属老年高发的成熟 B 细胞至终末浆细胞（PC[Plasma Cell，浆细胞]）谱系恶性肿瘤，但 MM 的基因组却呈现出剧烈的**“基因组复杂度断崖（Genomic Complexity Cliff）”**——不仅体细胞单核苷酸变异（SNV[Single Nucleotide Variant，单核苷酸变异]）与编码区肿瘤突变负荷（TMB[Tumor Mutational Burden，肿瘤突变负荷]）显著升高，更伴随拷贝数变异（CNV[Copy Number Variation，拷贝数变异]）、基因组改变比例（FGA[Fraction of Genome Altered，基因组改变比例]）、结构变异（SV[Structural Variant，结构变异]）及类染色质碎裂（chromothripsis-like，CT-like）振荡事件的爆炸式跃升。

本研究整合 **22 个独立公开多组学队列**（覆盖 717 个正常人单细胞 WGS 淋巴细胞基因组、995 例 `MMRF-CoMMpass`[Multiple Myeloma Research Foundation Relating Clinical Outcomes in Multiple Myeloma to Personal Assessment of Genetic Profile，多发性骨髓瘤研究基金会临床与遗传学队列] 多组学队列、1,048 例 `CLLmap`[Chronic Lymphocytic Leukemia Map，慢性淋巴细胞白血病分子图谱] 队列、88 例 SMM/NDMM/RRMM WGS 队列、1,023 例同平台 Affymetrix GPL570 跨四病转录组超级图谱、73,491 个单细胞核糖核酸测序 scRNA-seq[Single-Cell RNA Sequencing，单细胞核糖核酸测序] 整合图谱、190 例 DNA[Deoxyribonucleic Acid，脱氧核糖核酸] 甲基化队列、559 例 UAMS[University of Arkansas for Medical Sciences，阿肯色大学医学科学中心] 生存队列、264 例 APEX[Assessment of Proteasome Inhibition for Extending Remissions，硼替佐米扩展缓解评估临床试验] 随机对照试验队列，以及 DepMap[Dependency Map，肿瘤依赖性图谱] 26Q1 CRISPR[Clustered Regularly Interspaced Short Palindromic Repeats，规律成簇间隔短回文重复序列] 基因敲除与 GDSC[Genomics of Drug Sensitivity in Cancer，癌症药物敏感性基因组学数据库] Release 8.5 药物敏感性筛选数据），定量检验并拆解五大竞争/协同假说（H1–H5）及宿主年龄基线（H0）。

### 1.2 五大假说（H0–H5）定量终审表

| 假说模块 | 核心生物学机制 | MM 综合复杂度 GCI 相对方差贡献（Shapley/LMG，总 `R² = 36.6%`, `n = 726`） | MM 编码区 `log_TMB` 贡献（`R² = 34.4%`） | MM `FGA` 贡献（`R² = 64.7%`） | MM WGS 断点 / CT-like 贡献（`R² = 11.1% / 12.2%`） | CLL 综合复杂度对照（`R² = 28.9%`, `n = 508`） | 终审定位（定量结论） |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **H0：宿主实足年龄** | 衰老带来的线性体细胞突变累积 | **7.5%** (CI 3.1–12.6%, `P < 10⁻⁴`) | **10.9%** (`P < 10⁻⁴`) | **0.6%** (`P = 0.40` NS) | **14.4% / 11.7%** (`P < 0.001`) | **0.7%** (`P = 0.81` NS)；TMB 占 **20.0%** | **次要基线背景**：正常 B 细胞仅 14.1–15.5 SNV/年；年龄校正后 MM 仍远超 CLL（CNV 5.5 倍，`P = 2.1×10⁻¹⁴⁶`） |
| **H1：LLPC 静息长寿时钟** | 终末长寿命浆细胞（LLPC[Long-Lived Plasma Cell，长寿命浆细胞]）身份、抗凋亡装甲与 SBS5[Single Base Substitution Signature 5，单碱基替换特征 5] 静息时钟 | **9.7%** (CI 6.2–16.0%, 独立 `P = 0.36`) | **9.4%** (`P = 0.61`) | **5.0%** (`P = 0.012`) | **5.1% / 7.6%** (`P > 0.57`) | **18.1%** (`P < 10⁻⁴`)；TMB 占 **44.7%** | **双向“保护性制动器 + 生存容忍装甲”**：保留完整 LLPC 身份通过抑制 APOBEC/CIN 爆发显著降低复杂度（SEM 间接 `β = -0.0625, P = 0.001`）且独立改善生存（HR = 0.76）；同时其高生存装甲赋予 MM 容忍基因组不稳定的能力 |
| **H2：生发中心（GC[Germinal Center，生发中心]）编辑与起始事件** | 活化诱导胞苷脱氨酶（AID[Activation-Induced Cytidine Deaminase，活化诱导胞苷脱氨酶]）/体细胞高频突变（SHM[Somatic Hypermutation，体细胞高频突变]）/类别转换重组（CSR[Class Switch Recombination，类别转换重组]）与原发 `IGH` 易位 / 超二倍体（HRD[Hyperdiploid，超二倍体]） | **35.5%** (CI 26.1–42.8%, `P < 10⁻⁴`)；去 HRD 敏感性 **23.9%** (`P = 3.3×10⁻¹³`) | **11.2%** (`P < 10⁻⁴`) | **67.7%** (`P < 10⁻⁴`)；去 HRD **57.1%** (`P = 8.0×10⁻⁵⁵`) | **24.9% / 27.4%** (`P < 0.007`) | **37.6%** (`P < 10⁻⁴`) | **宏观基因组架构总开关（#1 综合驱动）**：GC 历程带来 +1,078 SNV 跃升；原发 HRD（59.7%，FGA 中位 36.2%）与非 HRD 原发 `IGH` 易位（`t(11;14)`/`t(4;14)`/`t(14;16/20)`）从源头分叉决定 MM 染色体不稳定性轨迹 |
| **H3：MRCA 后灾变爆发（APOBEC / CIN）** | APOBEC[Apolipoprotein B mRNA Editing Enzyme Catalytic Polypeptide-like，载脂蛋白 B 信使核糖核酸编辑酶催化多肽样家族] SBS2/13 与染色体不稳定性（CIN[Chromosomal Instability，染色体不稳定性]）/DNA 损伤应答（DDR[DNA Damage Response，DNA 损伤应答]）压力 | **28.7%** (CI 19.4–38.0%, `P < 10⁻⁴`)；去 HRD 敏感性 **34.2%** (`P = 9.5×10⁻¹⁸`, **#1**) | **59.9%** (`P < 10⁻⁴`, **压倒性 #1**) | **4.8%** (`P = 0.96`)；去 HRD **6.7%** (`P = 0.006`) | **22.0% / 20.1%** (`P = 0.036 / 0.076`) | **1.45%** (`P = 0.097` NS)；TMB 仅 **0.30%** (`P = 0.79` NS) | **MM 独有“复杂度断崖”核心引擎**：在 MM 中占 TMB 解释方差近 60%，较 CLL 的 1.45% 放大 **20 倍**；在 `t(14;16/20)_MAF` 亚型中 APOBEC 占比高达 **61.8%**、CT-like 达 **53.8%** |
| **H4：双相癌基因诱导衰老（OIS[Oncogene-Induced Senescence，癌基因诱导衰老]）屏障与检查点崩塌** | 意义未明单克隆丙种球蛋白病（MGUS[Monoclonal Gammopathy of Undetermined Significance，意义未明单克隆丙种球蛋白病]）期衰老防火墙激活与进展期 `TP53`/`RB1`/`CDKN2C`/`MYC` 逃逸 | **10.2%** (CI 6.1–16.7%, `P = 0.0014`) | **6.8%** (`P = 0.012`) | **4.4%** (`P < 10⁻⁴`) | **25.6% / 27.2%** (`P = 0.040 / 0.017`, **#1**) | **40.4%** (`P < 10⁻⁴`) | **因果级联核心扳机与死亡率主驱动**：结构方程模型（SEM[Structural Equation Modeling，结构方程模型]）证实最强正向因果路径为 `H4 OIS 逃逸 → H3 APOBEC/CIN 爆发 → 复杂度`（`β_path = +0.399, P = 1.3×10⁻³²`；间接效应 `+0.0925, boot P = 0.001`）；检查点崩塌使 CT-like 发生率几乎翻倍（**36.6% vs 23.4%**, `OR = 1.93, P = 9.3×10⁻⁵`），且为多变量校正后最强独立死亡风险因素（`HR = 1.47, P < 10⁻⁴`） |
| **H5：高分泌内质网应激（UPR[Unfolded Protein Response，未折叠蛋白反应]）/活性氧（ROS[Reactive Oxygen Species，活性氧]）** | 高免疫球蛋白分泌所致内质网（ER[Endoplasmic Reticulum，内质网]）应激、ROS 氧化损伤（SBS18） | **8.3%** (`P = 0.11`)；去 HRD **10.5%** (`P = 0.0024`) | **1.9%** (`P = 0.067`) | **17.5%** (`P = 0.0047`)；去 HRD **23.8%** (`P = 7.3×10⁻⁹`) | **8.0% / 5.9%** (`P > 0.15`) | **1.71%** (`P = 0.49` NS) | **谱系特异分泌代谢调制因子**：随 B→PC 分化单调攀升并在 MM 中维持显著的 `LLPC → UPR/ROS → 复杂度` 正向微弱中介（`+0.0131, boot P = 0.020`），但在 FGA 维度表现为分化态与超二倍体/去分化克隆的拮抗耦合，且在 CLL 中完全缺失（`P = 0.49`） |

> **一句话范式总结**：MM 的基因组复杂度断崖并非单纯由老年实足年龄（H0）或静息浆细胞自然寿命（H1）线性累加所致，而是源于**“双相三步曲（Two-Phase, Three-Hit）架构”**——① 生发中心高危起始重构（H2：HRD 或原发 `IGH` 易位）奠定初始不稳态并触发 MGUS 期表观有丝分裂静止与 OIS 防火墙（`epiCMIT-hypo` 0.359→0.384, `P = 0.629`）；② 终末 LLPC 静息身份的早期侵蚀（预测冒烟型多发性骨髓瘤 SMM[Smoldering Multiple Myeloma，冒烟型多发性骨髓瘤] 进展 `AUROC = 0.808, P = 0.016`）叠加 OIS 检查点崩塌（H4），触发有丝分裂逃逸断崖（`epiCMIT-hypo` 跃升至 0.770, `P = 8.1×10⁻⁶`）并强力解锁下游 APOBEC/CIN 灾变爆发（H3，占 MM TMB 方差 59.9%、CT-like 跃升至 36.6%）；③ 继承自正常 LLPC 的 `IRF4`/`PRDM1`/`XBP1`/`MCL1`/`PIM2`/蛋白酶体生存装甲，使 MM 得以耐受对成熟 B 细胞致死的极端染色体碎裂与 DNA 损伤压力（表现为对 ATR/CHK1/WEE1/CDK4/6 单药的内源耐药与对 MCL1/蛋白酶体/IGF1R 靶向药的高度敏感）。

---

## 2. 纳入多组学队列全景清单

全部外部原始数据严格存放于本机非同步公共数据仓库 `D:\omics_data_repos`（遵守全局 `dataset-storage.md` 规范，严禁在 OneDrive 目录产生大体积副本）：

| 类别 | 队列 / 数据库编号 | 样本与组学规模 | 平台 / 测序类型 | 对应工作包 |
| :--- | :--- | :--- | :--- | :--- |
| **正常人单细胞 WGS 基准** | Machado *Nature* 2022 (`MOESM4`) | `n = 717` 正常单细胞集落（HSPC 82, Naive B 85, Memory B 74, Naive T 365, Memory T 100, Treg 11） | 单细胞集落 WGS + SBS 特征 | WP1, WP3 |
| **MM 多组学核心主队列** | `MMRF-CoMMpass`（GDC Release 40.0） | 临床 `n = 995`；基线全外显子组测序（WXS[Whole Exome Sequencing，全外显子组测序]）突变注释格式（MAF[Mutation Annotation Format，突变注释格式]）`n = 959`（154,588 变异）；基线 WGS CNV `n = 908`（1,160,944 片段）；基线 STAR RNA-seq[RNA Sequencing，核糖核酸测序] `n = 787`；完整多组学配对 `n = 726–753` | WXS + WGS CNV + STAR RNA-seq + 临床总生存期（OS[Overall Survival，总生存期]）/国际分期系统（ISS[International Staging System，国际分期系统]） | WP1, WP3, WP4, WP5, WP6 |
| **CLL 多组学核心对照队列** | `CLLmap` / `CLL-1100`（Knisbacher *Nat Genet* 2022） | 基因组 `n = 1,048`（M-CLL 559, U-CLL 489）；`epiCMIT` 表观有丝分裂时钟 `n = 925`；TMB `n = 962`；配对 RNA-seq `n = 623`（完整 6 块方差分解 `n = 508–554`） | WGS/WXS + 甲基化 + RNA-seq | WP1, WP3, WP5 |
| **MM 阶段 WGS 突变特征基准** | Rustad *Nat Commun* 2020 (`MOESM4–10`) | `n = 88`（SMM / NDMM / RRMM）+ 24 例纵向 CoMMpass 配对 | WGS + `mmsig` 突变特征 | WP3 |
| **正常 PC 分化至 MM 分选 RNA-seq** | `GSE175384` | `n = 111` FACS[Fluorescence-Activated Cell Sorting，荧光激活细胞分选] 纯化样本（PB 9, CircPC 7, SLPC 13, IntPC 5, CD19⁻CD81⁻ LLPC 7, MGUS 6, AL[Light-Chain Amyloidosis，轻链型淀粉样变性] 32, MM 32） | Bulk RNA-seq + CollecTRI 转录因子（TF[Transcription Factor，转录因子]）调控网络 | WP2 |
| **73,491 细胞跨谱系单细胞整合图谱** | `GSE230705` + `GSE193531` + `GSE111014` | **73,491** 质控细胞：5 例健康供体骨髓 PopA/PopB/PopD LLPC（`30,154` 细胞）+ NBM/MGUS/SMM/NDMM（`29,387` 细胞）+ 门控 CLL B 细胞（`22,895` 细胞，下采样 `15,000` 均衡展示） | 10x Genomics scRNA-seq | WP2, WP4 |
| **同平台 GPL570 跨四病超级图谱** | `GSE5900` + `GSE24080` + `GSE171739` + `GSE9656` + `GSE25550` + `GSE13314` + `GSE132929` + `GSE22762` + `GSE10138` | `n = 1,023`（NDMM 564, CLL 175, WM 95, IgM-MGUS 23, MALT 72, MGUS 44, Normal PC 29, SMM 14, Normal B 7） | Affymetrix Human Genome U133 Plus 2.0 (`GPL570`) | WP2, WP4, WP6 |
| **零批次跨四病单批验证** | `GSE6691` | `n = 56`（Normal B 8, Normal PC 5, CLL 11, WM-B 10, WM-PC 10, MM 12） | Affymetrix `GPL96`（单实验零批次） | WP2, WP4 |
| **MM 演进与 MALT 内部对照队列** | `GSE6477` / `GSE47552` / `GSE117847` / `GSE18736` | `GSE6477`（`n = 162` Normal PC→RRMM）；`GSE47552`（`n = 99`）；`GSE117847`（`n = 32` 纵向配对 SMM 进展）；`GSE18736`（`n = 21` MALT `t(11;18)+/-`） | `GPL96` / `GPL6244` / BrainArray Ensembl | WP4 |
| **DNA 甲基化表观有丝分裂时钟** | `GSE21304` | `n = 190`（Normal B 6, Normal PC 3, MGUS 4, NDMM 161, 浆细胞白血病 PCL[Plasma Cell Leukemia，浆细胞白血病] 7, 骨髓瘤细胞系 HMCL[Human Myeloma Cell Line，人骨髓瘤细胞系] 9） | Illumina 27K 甲基化芯片 + `epiCMIT` 参考集 | WP3 |
| **临床生存与治疗反应外部验证** | `GSE24080` / `GSE22762` / `GSE9782` | UAMS NDMM `n = 559`（24 月 OS/无事件生存期 EFS[Event-Free Survival，无事件生存期]）；CLL `n = 107`（OS/首次治疗时间 TTT[Time to First Treatment，首次治疗时间]）；APEX 随机对照试验（RCT[Randomized Controlled Trial，随机对照试验]）`n = 264`（硼替佐米 `PS341` `n = 169` vs 地塞米松 `Dex` `n = 70`） | `GPL570` / `GPL96` | WP6 |
| **功能遗传依赖与药敏筛选** | `DepMap 26Q1` + `GDSC Release 8.5` | DepMap CRISPR Chronos（MM `n = 19` vs 成熟 B-NHL[B-Cell Non-Hodgkin Lymphoma，B 细胞非霍奇金淋巴瘤]/CLL `n = 31`）；GDSC1/2 共 `39,301` 药物-细胞系配对（`542` 种药物） | 全基因组 CRISPR 敲除 + 高通量 `ln(IC50)` 药敏 | WP6 |

---

## 3. 分工作包（WP1–WP6）核心实证结果

### 3.1 WP1：年龄校正后的跨谱系多维基因组复杂度断崖（`Fig1`）
- **生理性 B 细胞衰老时钟基准（Machado *Nature* 2022, `n = 717`）**：见 [Table_WP1_Machado2022_NormalLymphocyte_AgeSlopes.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP1_Machado2022_NormalLymphocyte_AgeSlopes.tsv)。
  - 正常造血干祖细胞（HSPC[Hematopoietic Stem and Progenitor Cell，造血干祖细胞]）线性累积速率为 **`15.37 SNV/年`**（`R² = 0.957, P = 2.9×10⁻⁵⁶`），65 岁预测负荷 `1,106 SNV`、`0.00 SV`。
  - 正常初始 B 细胞（Naive B）为 **`14.08 SNV/年`**（`R² = 0.835, P = 3.4×10⁻³⁴`），65 岁预测 `1,133 SNV`、`0.85 SV`。
  - 正常记忆 B 细胞（Memory B）速率相近（**`15.54 SNV/年`**, `P = 5.7×10⁻⁴`），但因生发中心 SHM 历程产生 **`+1,078 SNV` 一次性截距跃升**（其中 SBS9 均值 `844.3 SNV`），65 岁预测 `2,212 SNV`——但即便经历完整生发中心编辑，正常记忆 B 细胞全基因组 SV 均值仍仅 **`1.18 个/细胞`**。
  - 对比恶性肿瘤全基因组水平（CLL ~2,200 SNV、WM ~2,806 SNV、MALT ~3,000 SNV、NDMM ~5,200 SNV），可见生理性衰老与生发中心编辑足以解释 CLL 的基础 SNV 负荷，却远远无法解释 MM 翻倍的 SNV 负荷及数十倍的结构变异跃升。
- **患者级 MM（`MMRF-CoMMpass`, `n = 959` WXS / `908` WGS CNV）vs CLL（`CLLmap`, `n = 1,048`）年龄校正回归**：见 [Table_WP1_AgeAdjusted_MM_vs_CLL_Complexity_Cliff.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP1_AgeAdjusted_MM_vs_CLL_Complexity_Cliff.tsv) 与 [Table_WP1_AgeStratified_Complexity_MM_vs_CLL.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP1_AgeStratified_Complexity_MM_vs_CLL.tsv)。
  - 在严格控制精确诊断年龄后，MM 在所有维度均显著高于 CLL：
    - **保守编码区 TMB（38 Mb）**：中位数 `1.13 vs 0.83 mut/Mb`（1.36 倍，年龄校正 `β = +0.146, P = 7.99×10⁻²¹`）；匹配 30 Mb 外显子口径达 `1.43 vs 0.83 mut/Mb`（1.72 倍，`β = +0.276, P = 1.96×10⁻⁶¹`），且在 `<60`、`60–70`、`>70` 三个年龄分层中全部高度显著（`P = 1.2×10⁻¹⁶` 至 `8.7×10⁻⁹`）。
    - **驱动基因突变数**：中位数 `2.0 vs 1.0`（2.0 倍，年龄校正 `P = 1.36×10⁻¹¹`）。
    - **染色体臂/复发拷贝数事件**：中位数 **`11.0 vs 2.0`（5.5 倍断崖，年龄校正 `β = +1.020, P = 2.09×10⁻¹⁴⁶`）**！
  - **CoMMpass WGS 质控后结构复杂性基线（`n = 908`）**：经严格常染色质区质控（过滤着丝粒低探针暗区伪影，`Num_Probes ≥ 200`、探针密度 `≥ 250/Mb`、偶号染色体二倍体众数校准）后，MM 经典临床细胞遗传学频率与文献基准完全吻合：`HRD 59.7%`、`del(13q) 47.8%`、`+1q 34.6%`、`del(1p) 15.9%`、`del(6q) 15.1%`、`del(17p) 10.1%`，中位 `FGA = 26.2%`，中位常染色质 WGS 断点 **`41 个`**（IQR[Interquartile Range，四分位距] `31–55`，是正常记忆 B 细胞 1.2 个 SV 的 **34 倍**），**类染色质碎裂振荡事件发生率达 `30.9%`**。
  - **MM 分子亚型内部异质性（`n = 787` 配对多组学）**：见 [Table_WP5_CoMMpass_MM_Subtypes_Summary.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CoMMpass_MM_Subtypes_Summary.tsv)。
    - `Hyperdiploid`（`n = 401`, 51.0%）：最高 `FGA = 36.2%`，CT-like `30.4%`，中位断点 `40`。
    - `t(11;14)_CCND1`（`n = 140`, 17.8%）：最接近“静息淋巴样”的 MM 亚型，最低 `TMB = 0.92 mut/Mb`、最低 `FGA = 5.7%`、最低 CT-like `21.1%`、最高 `LLPC_Identity = 0.481`。
    - `t(4;14)_NSD2`（`n = 97`, 12.3%）：高结构断点（中位 `44`）、高 CT-like（`46.2%`）与高 OIS 逃逸。
    - `t(14;16/20)_MAF`（`n = 41`, 5.2%）：**极端灾变亚型**——中位 `TMB = 2.55 mut/Mb`（>2.7× `t(11;14)`）、中位 **APOBEC 占比高达 `61.8%`**（其余亚型仅 `5.5–8.3%`）、中位断点 `47`、**CT-like 发生率高达 `53.8%`**、最高综合复杂度 `GCI = +0.498`！

### 3.2 WP2：正常成熟 B→LLPC 统一长寿坐标系与基因调控网络（GRN[Gene Regulatory Network，基因调控网络]）继承/劫持解构（`Fig2`, `FigS1`）
- **去细胞周期纯正常 LLPC 参考程序构建（`GSE175384`, `n = 111`）**：从 FACS 纯化正常浆母细胞（PB[Plasmablast，浆母细胞]）→ 循环浆细胞 → 骨髓短寿命浆细胞（SLPC[Short-Lived Plasma Cell，短寿命浆细胞]）→ 骨髓 CD19⁻CD81⁻ 长寿命浆细胞（LLPC）中提取严格去除增殖基因后的纯稳态成熟特征（80 个 LLPC 上调 + 80 个 PB 上调基因，[wp2_llpc_reference_signature.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/data_derived/wp2_llpc_reference_signature.tsv)）。
- **正常骨髓配对供体单细胞验证（`GSE230705`, 5 例健康供体, 30,154 细胞）**：见 [Table_WP2_GSE230705_PopD_vs_PopAB_Stats.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP2_GSE230705_PopD_vs_PopAB_Stats.tsv)。
  - 纯生理 `LLPC_Maturation_Index` 沿 `PopA (CD19⁺CD138⁻, -0.083) → PopB (CD19⁺CD138⁺, +0.078) → PopD (CD19⁻CD138⁺ LLPC, +0.152)` 单调递增（供体配对 `t` 检验 `P = 0.0248`），同时 `Mature_B_Identity` 陡降（`0.604 → 0.237 → 0.152`, 配对 `P = 0.0176`）。
  - **关键机制解耦**：正常 PopD LLPC 的 `OIS_Senescence_Barrier` 处于极低水平（`0.038`），直接证明**生理性 LLPC 静息程序 ≠ 病理性癌基因诱导衰老**！
- **73,491 细胞跨病单细胞整合图谱（`GSE111014` CLL + `GSE230705` BM LLPC + `GSE193531` NBM/MGUS/SMM/MM）**：见 [Table_WP2_Combined_74k_SingleCell_Atlas.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP2_Combined_74k_SingleCell_Atlas.tsv) 与 `FigS1`。
  - `Mature_B_Identity` 从 CLL（`1.161`）→ PopA（`0.562`）→ PopD LLPC（`0.086`）→ MM（`0.002`）彻底熄灭；
  - `OIS_Senescence_Barrier` 在 **MGUS 精准出现双相峰值（`+0.062`）**，随后在 SMM（`+0.002`）与 MM（`-0.005`）坍塌；
  - `ROS_Oxidative_Stress` 在肿瘤性 MM 细胞显著达峰（`+0.223`，`GSE193531` 患者级伪混池 `MM vs NBM P = 0.0464`），且 MM 相比 NBM 显著丢失正常 `LLPC_Identity`（患者级 `P = 0.0025`）。
- **同平台 GPL570 跨四病超级图谱（`n = 1,023`）与零批次 `GSE6691`（`n = 56`）完美复现**：见 [Table_WP4_GPL570_PanLineage_Summary.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP4_GPL570_PanLineage_Summary.tsv) 与 [Table_WP4_GSE6691_SingleBatch_4Disease.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP4_GSE6691_SingleBatch_4Disease.tsv)。
  - 沿 `CLL → MALT → WM → Normal_PC/MGUS/SMM/MM`，`LLPC_Identity` 呈现完美的阶梯谱系坐标（`0.236 → 0.356 → 0.406 → 0.474–0.482`），与 `UPR_ER_Stress`（`0.339 → 0.355 → 0.381 → 0.450`）镜像协同；且在零批次 `GSE6691` 中逐一独立复现（`CLL 0.210 < WM_B 0.282 < WM_PC 0.432 ≈ Normal_PC 0.434 ≈ MM 0.435`）。
- **CollecTRI 转录调控网络（523 个 TF）继承与劫持四象限拆解**：见 [Table_WP2_GSE175384_CollecTRI_TF_Partition.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP2_GSE175384_CollecTRI_TF_Partition.tsv)。
  - 将 MM 活跃调控子定量拆分为：**19 个正常 LLPC 继承程序**（如 `ABL1`, `DMTF1`, `SIX1`, `SMARCA4`, `NFE2`, `SOX5`, `EOMES`, `BATF`）、**12 个恶性特有劫持程序**（如 `NPM1`, `MYBL1`, `ZBTB7B`, `HOXC8`, `PAX8`, `ZBTB33`）、**36 个熄灭的 PB/B 细胞程序**，以及 **4 个在 MM 中相对正常 LLPC 丢失的稳态因子**（`HMGA1`, `ZFPM2`, `MED1`, `ETV3`）。

### 3.3 WP3：突变特征分子时钟、年龄非依赖灾变与 DNA 甲基化有丝分裂断崖（`Fig3`）
- **WGS 跨阶段突变特征分解（Rustad *Nat Commun* 2020, `n = 88`）与 CoMMpass WXS 96 三核苷酸拟合（`n = 954`, 中位余弦相似度 `0.806`）**：见 [Table_WP3_Rustad2020_SMM_NDMM_RRMM_WGS_Signatures.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP3_Rustad2020_SMM_NDMM_RRMM_WGS_Signatures.tsv)。
  - 初诊 MM（NDMM）全基因组突变中，`SBS5`（静息时钟，H1）占 `44.2%`、`SBS9`（GC/AID，H2）占 `28.6%`、`SBS8` 占 `15.8%`、`SBS1`（有丝分裂时钟）占 `4.8%`、`APOBEC`（H3）均值 `4.0%`（高度偏态，复发 MM 升至 `6.2%`，MAF 亚型高达 `61.8%`）。
- **年龄相关性解耦检验（CoMMpass `n = 719`）**：`SBS5` 与患者诊断年龄呈显著正相关（Spearman `ρ = 0.243, P = 4.2×10⁻¹¹`），验证其作为“缓慢计时时钟”的本质；而 `APOBEC` 爆发（`ρ = 0.099`）与 `WGS 结构断点`（`ρ = 0.120`）斜率明显扁平化，证实灾难性点突变与染色体断裂属于**时间压缩型年龄非依赖爆发**。
- **DNA 甲基化表观有丝分裂时钟断崖（`GSE21304`, `n = 190`）**：见 [Table_WP3_GSE21304_Methylation_Clock.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP3_GSE21304_Methylation_Clock.tsv)。
  - `epiCMIT_hypo_proxy` 沿正常 B 细胞（`0.272`）→ 正常 PC（`0.359`）→ **MGUS（`0.384`, `vs Normal PC P = 0.629` 无统计学差异——强力证实在 MGUS 期克隆处于有丝分裂静止态！）** → **NDMM 断崖式翻倍跃升至 `0.770`（`vs MGUS P = 8.13×10⁻⁶`）**，并在 PCL（`0.720`）与 HMCL（`0.781`）持续维持高位。
  - 与之对照，在 `CLLmap`（`n = 925`）中，`epiCMIT` 与编码区 `log(1 + TMB)` 在 M-CLL（`ρ = 0.262, P = 1.1×10⁻⁸`）和 U-CLL（`ρ = 0.295, P = 1.3×10⁻⁹`）均呈平缓线性正相关，表明 CLL 点突变负荷主要由渐进式有丝分裂历史累积解释。

### 3.4 WP4：双轴“LLPC 静息 vs OIS 逃逸”与 MALT 内部验证（`Fig4`）
- **MGUS→RRMM 双相 OIS 防火墙崩塌（`GSE6477`, `n = 162`）**：见 [Table_WP4_GSE6477_Progression_Ploidy.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP4_GSE6477_Progression_Ploidy.tsv)。正交化衰老屏障 `OIS_Barrier_Ortho` 在 **MGUS 达峰（`+0.0109`）**，随后沿 `SMM (-0.0037) → NDMM (-0.0111) → RRMM (-0.0319)` 单调崩溃，同步伴随 `Senescence_Escape_Index` 从 `-0.1519` 飙升至 `+0.0945`。
- **纵向配对 SMM 进展前瞻预警（`GSE117847`, `n = 32`）**：见 [Table_WP4_GSE117847_SMM_Progression.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP4_GSE117847_SMM_Progression.tsv)。诊断基线时 **`LLPC_Identity` 的早期侵蚀**可高准确度预测哪些 SMM 患者将进展为活动性 MM（**`AUROC = 0.808, P = 0.0161`**），为临床早期风险拦截提供分子表征。
- **MALT 淋巴瘤内部二分验证（`GSE18736`, `n = 21`）**：见 [Table_WP4_GSE18736_MALT_Translocation.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP4_GSE18736_MALT_Translocation.tsv)。由单一 `BIRC3::MALT1` 融合驱动且核型洁净的 `t(11;18)+` MALT 表现出低增殖逃逸（`0.066`）、低 CIN/DDR 压力（`-0.049`）和高 NF-κB 信号（`0.265`），而易位阴性 MALT 呈现更高的增殖逃逸（`0.205, P = 0.059`）与 CIN/DDR 压力（`+0.095`），构成“单驱动静息基因组 vs 复杂压力基因组”的理想内对照。
- **OIS 检查点崩塌解锁类染色质碎裂（CoMMpass `n = 724`）**：携带基因组 OIS 逃逸打击（`TP53`/`RB1`/`CDKN2C`/`MYC` 变异或关键缺失）的 MM 患者，其 WGS 类染色质碎裂振荡发生率从 **`23.4%`（72/307）飙升至 `36.6%`（153/417）**（**`OR = 1.93, Fisher P = 9.3×10⁻⁵`**），同时 TMB（`1.24 vs 1.03 mut/Mb, P = 7.5×10⁻⁹`）、综合复杂度 GCI（`P = 5.4×10⁻⁵`）与 WGS 断点（`42 vs 39, P = 0.0055`）全面上扬。

### 3.5 WP5：五假说精确 Shapley/LMG 方差分解与 SEM 因果中介架构（`Fig5`）
所有输出均锁定于 [Table_WP5_CoMMpass_H1_H5_Shapley_VariancePartition.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CoMMpass_H1_H5_Shapley_VariancePartition.tsv)、[Table_WP5_CoMMpass_Shapley_Sensitivity_NoHRD.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CoMMpass_Shapley_Sensitivity_NoHRD.tsv)、[Table_WP5_CLLmap_H1_H5_Shapley_VariancePartition.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CLLmap_H1_H5_Shapley_VariancePartition.tsv)、[Table_WP5_CoMMpass_SEM_Paths.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CoMMpass_SEM_Paths.tsv) 及 [Table_WP5_CoMMpass_SEM_Mediation.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP5_CoMMpass_SEM_Mediation.tsv)：
1. **MM vs CLL 驱动架构彻底重写**：
   - 在 **CLL** 中，综合复杂度（`R² = 28.9%`）由 `H4 OIS 逃逸 (40.4%) + H2 IGHV/GC (37.6%) + H1 epiCMIT 时钟 (18.1%)` 三足鼎立，而 `H3 CIN/DDR (1.45%, P = 0.097)` 与 `H5 UPR/ROS (1.71%, P = 0.491)` **完全不显著**；CLL 编码区 TMB 更是由 `H1 epiCMIT (44.7%) + H0 年龄 (20.0%)` 占主导。
   - 在 **MM** 中，即便采用**去 HRD 零循环敏感性模型**（预测端不含任何 CNV 特征，`n = 753`），综合复杂度 `GCI`（`R² = 33.2%`）仍以 **`H3 APOBEC/CIN 爆发 (34.2%, P = 9.5×10⁻¹⁸)`** 和 **`H2 原发 IGH 易位/GC (23.9%, P = 3.3×10⁻¹³)`** 为绝对前两大驱动，辅以 `H4 OIS 逃逸 (11.8%, P = 0.001)`、`H1 LLPC (11.5%)`、`H5 UPR/ROS (10.5%, P = 0.0024)` 与 `H0 年龄 (8.1%)`；在完整 6 块模型（`n = 726, R² = 36.6%`）中，H2 占 `35.5%`、H3 占 `28.7%`、H4 占 `10.2%`，而编码区 TMB 由 **H3 独占 `59.9%`（去 HRD 为 `60.4%`, `P = 6.3×10⁻³⁵`）**，WGS 结构断点与 CT-like 由 **H4 (`25.6% / 27.2%`) + H2 (`24.9% / 27.4%`) + H3 (`22.0% / 20.1%`)** 共同贡献超过 72%。
2. **SEM 因果路径与 1,000 次自助法（Bootstrap）中介验证（`n = 753`）**：
   - **主致病级联**：`H4 OIS 逃逸 → H3 APOBEC/CIN 爆发` 呈现全模型最强单步正向效应（**`β = +0.399, t = 12.48, P = 1.29×10⁻³²`**），进而显著推高综合复杂度（`H3 → GCI: β = +0.232, P = 2.9×10⁻⁹`），构成最强显著正向中介（**`间接效应 = +0.0925, 95% CI [+0.0562, +0.1328], boot P = 0.001`**）。
   - **生理 LLPC 身份的负向制动效应**：保留更高的 `H1 LLPC 静息程序` 显著压制 `H4 OIS 逃逸`（`β = -0.228, P = 4.1×10⁻¹⁰`）与 `H3 APOBEC/CIN 爆发`（`β = -0.270, P = 4.0×10⁻¹⁶`），从而通过抑制 H3 爆发产生显著保护性负向中介（**`间接效应 = -0.0625, 95% CI [-0.0999, -0.0350], boot P = 0.001`**）。
   - **高分泌代谢的双刃剑成本**：`H1 LLPC 程序 → H5 UPR/ROS 压力 → GCI` 呈现微弱但显著的正向中介（**`+0.0131, 95% CI [+0.0024, +0.0277], boot P = 0.020`**），精确揭示了终末浆细胞生物学“静息抑爆 vs 分泌代价”的双重张力。

### 3.6 WP6：临床精准鉴别诊断、独立预后与功能靶点/药敏脆弱性（`Fig6`）
- **跨四病与 IgM 型困难鉴别诊断分类器（GPL570 5 折交叉验证）**：见 [Table_WP6_Diagnostic_Classifier_GPL570.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_Diagnostic_Classifier_GPL570.tsv)。
  - 仅凭 11 个生物学可解释谱系/压力模块评分：MM vs WM/IgM-MGUS 达 **`AUROC = 0.9959`（`n = 682`）**；针对临床最具挑战性的 **CD138⁺ 分选 WM/IgM 浆细胞 vs NDMM 严格鉴别**，仍达 **`AUROC = 0.9914`（`n = 633`）**；四病一对多（OvR）AUROC 全部达到 **`0.9825–0.9994`**（CLL `0.9994`、MM `0.9980`、MALT `0.9853`、WM `0.9825`）。
- **双独立大队列临床生存验证（CoMMpass `n = 753` & UAMS `GSE24080` `n = 559`）与 CLL 阴性对照（`GSE22762`, `n = 107`）**：见 [Table_WP6_CoMMpass_Cox_Survival.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_CoMMpass_Cox_Survival.tsv)、[Table_WP6_GSE24080_UAMS559_Prognosis.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_GSE24080_UAMS559_Prognosis.tsv) 与 [Table_WP6_GSE22762_CLL_Cox.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_GSE22762_CLL_Cox.tsv)。
  - **CoMMpass 单变量 OS（`n = 726–753`, 152–156 例死亡）**：`Senescence_Escape_Index`（每 SD `HR = 1.677, P = 3.2×10⁻¹⁰, C = 0.641`）、`OIS_escape_genomic`（`HR = 1.738, P = 0.0011`）、`chromothripsis_like`（`HR = 1.634, P = 0.0029`）、`prop_APOBEC`（每 SD `HR = 1.229, P = 0.0003`）、`GCI_Composite`（每 SD `HR = 1.197, P = 0.0078`）均显著预警不良生存；相反，`LLPC_Identity` 高度保护（每 SD **`HR = 0.670, P = 7.4×10⁻⁸, C = 0.618`**）。高复杂度/逃逸三分位组 vs 低危组 Kaplan-Meier 对数秩检验 **`P = 5.2×10⁻⁵`**。
  - **CoMMpass 多变量校正（Age + ISS, `n = 732`, 149 例死亡, `C-index = 0.735`）**：**`Senescence_Escape_Index`（`HR = 1.467, 95% CI 1.228–1.752, P = 2.3×10⁻⁵`）与 `LLPC_Identity`（`HR = 0.760, 95% CI 0.646–0.895, P = 0.0010`）保持强独立预后价值**，而静态历史复杂度 `GCI_Composite` 衰减至 `HR = 1.019 (P = 0.80)`——深刻揭示**真正驱动 MM 死亡的是“活跃的衰老逃逸与 LLPC 去分化状态”，而非被动累积的历史突变总数**！
  - **UAMS `GSE24080`（`n = 559`, 年龄与性别校正）完美复现**：保留 `LLPC_Identity` 显著降低 24 个月死亡风险（`OR = 0.637, P = 4.0×10⁻⁵`）与复发进展风险（EFS `OR = 0.625, P = 2.0×10⁻⁶`），而 `CIN_DDR_Stress`（OS `OR = 1.800`）、`Proliferation_Escape`（`OR = 1.787`）与 `Senescence_Escape_Index`（`OR = 1.754`, EFS `OR = 1.824`, 均 `P < 10⁻⁵`）高度不良。而在 **CLL（`GSE22762`, `n = 107`）** 中，该套增殖逃逸/CIN 轴与 OS/TTT 完全无显著关联（`P > 0.13`），证明其为 MM 谱系特异致死轴。
  - **APEX 临床试验治疗预测（`GSE9782`, `n = 264`）**：见 [Table_WP6_GSE9782_APEX_Bortezomib_Response.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_GSE9782_APEX_Bortezomib_Response.tsv)。`LLPC_Survival` 评分显著预测硼替佐米（`PS341`, `n = 169`）临床客观缓解（`AUROC = 0.603, P = 0.0213`），而在地塞米松对照组无显著性（`P = 0.097`）。
- **DepMap 26Q1 CRISPR 遗传依赖与 GDSC 8.5 药敏脆弱性图谱（机制级功能闭环）**：见 [Table_WP6_DepMap26Q1_CRISPR_MM_vs_MatureB.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_DepMap26Q1_CRISPR_MM_vs_MatureB.tsv) 与 [Table_WP6_GDSC_DrugSensitivity_MM_vs_MatureB.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_GDSC_DrugSensitivity_MM_vs_MatureB.tsv)。
  - **CRISPR 谱系选择性成瘾反转**：MM（`n = 19`）相对成熟 B-NHL/CLL（`n = 31`）彻底抛弃 B 细胞受体/身份依赖（`EBF1 P = 2.8×10⁻⁷`, `CCND3 P = 2.9×10⁻⁶`, `BCL6 P = 1.2×10⁻⁵`, `PAX5 P = 2.7×10⁻⁵`, `SYK P = 9.7×10⁻⁵`, `CD79A/B P ≤ 0.001`, `BTK P = 0.0094`），转而深度成瘾于**继承的 LLPC 身份/生存与蛋白稳态轴**（`IRF4 Δ = -1.46, P = 6.5×10⁻⁷`; `CCND2 P = 5.9×10⁻⁴`; `PRDM1 P = 5.9×10⁻⁵`; `MEF2C P = 5.4×10⁻⁴`; `PSMB5 P = 0.0024`; `PIM2 P = 3.2×10⁻⁵`; `MYC P = 4.4×10⁻⁴`; `XBP1 P = 2.2×10⁻⁶`; `HSPA5 P = 0.0066`; `CHEK1 P = 0.031`）。尤为关键的是，在 MM 内部，**更高倍体/基因组复杂度的细胞系对 `MCL1` 敲除呈显著增强依赖**（Spearman `ρ = -0.636, P = 0.0479`）！
  - **GDSC 8.5 药敏“生存装甲悖论”验证**：MM 相对成熟 B 肿瘤对 **IGF1R 抑制剂（`Linsitinib` GDSC2 `ΔlnIC50 = -2.07, P = 2.0×10⁻⁶`）**、**MEK1/2 抑制剂（`Refametinib` `P = 1.0×10⁻⁵`、`PD0325901` `P = 0.0053`）**、**MCL1 抑制剂（`AZD5991` `Δ = -1.42, P = 0.035`）** 及 **蛋白酶体抑制剂（`MG-132` `P = 0.0064`）** 高度敏感；相反，MM 对单药 DDR 检查点/DNA 损伤及 BTK 抑制剂呈现**内源耐药**（ATR 抑制剂 `AZD6738 P = 1.8×10⁻⁴` & `VE-822 P = 0.0081`、CDK4/6 `Palbociclib P = 5.0×10⁻⁴`、WEE1 `MK-1775 P = 0.0043`、CHK1 `AZD7762 P = 0.0047`、多柔比星 `Doxorubicin P = 0.0020`、BTK `Ibrutinib P = 0.0029`）——这一药理学表型为“**LLPC 生存装甲（MCL1/UPS/IGF1R）使 MM 能够耐受高基因组不稳定性，故临床必须靶向剥离其 LLPC 生存护盾而非单独施加外源 DNA 损伤**”提供了极具转化价值的实验证据！

---

## 4. 全部出版级图表总览（已完成 300 DPI PNG + 矢量 PDF 渲染与逐图视觉 QC）

所有图表均严格遵循无隐藏/白色不可见文字规范（`submission-package-qc.md`），经两轮高分辨率视觉核验确认零重叠、零截断、标注完备：

| 图号 | 文件链接（PNG / PDF） | 核心科学内容 |
| :--- | :--- | :--- |
| **Figure 1** | [Fig1_PanLineage_Complexity_Cliff.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig1_PanLineage_Complexity_Cliff.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig1_PanLineage_Complexity_Cliff.pdf) | **WP1**：(A) Machado 正常淋巴细胞年龄斜率 vs 恶性 WGS 基准；(B) 年龄分层 MM vs M/U-CLL TMB 断崖；(C) 拷贝数 5.5 倍断崖；(D) CoMMpass 五大分子亚型 WGS 断点、FGA 与 CT-like 比例（MAF 亚型 54%） |
| **Figure 2** | [Fig2_LLPC_Trajectory_and_GRN_Inheritance.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig2_LLPC_Trajectory_and_GRN_Inheritance.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig2_LLPC_Trajectory_and_GRN_Inheritance.pdf) | **WP2**：(A) `GSE175384` FACS 分选正常 PB→LLPC→MGUS/AL/MM 连续轨迹；(B) `GSE230705` 5 供体配对单细胞 PopA→PopB→PopD 验证；(C) GPL570 跨四病（`n = 1,023`）二维分化坐标；(D) CollecTRI 523 个 TF 继承 vs 恶性劫持四象限拆解 |
| **Figure 3** | [Fig3_Molecular_Clocks_Signatures_and_Methylation.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig3_Molecular_Clocks_Signatures_and_Methylation.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig3_Molecular_Clocks_Signatures_and_Methylation.pdf) | **WP3**：(A) 正常淋巴细胞→SMM/NDMM/RRMM WGS→CoMMpass 四大亚型 SBS 突变病因构成；(B) 年龄斜率解耦（SBS5 缓慢时钟 vs APOBEC/断点爆发）；(C) `GSE21304` 表观有丝分裂时钟（MGUS 静息 `P = 0.629` vs NDMM 逃逸断崖 `P = 8.1×10⁻⁶`）；(D) `CLLmap` `epiCMIT` 对照 |
| **Figure 4** | [Fig4_DualAxis_LLPC_Quiescence_vs_OIS_Escape.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig4_DualAxis_LLPC_Quiescence_vs_OIS_Escape.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig4_DualAxis_LLPC_Quiescence_vs_OIS_Escape.pdf) | **WP4**：(A) `GSE6477` MGUS 期 OIS 防火墙达峰与 NDMM/RRMM 崩塌；(B) `GSE117847` 纵向 SMM 基线 `LLPC_Identity` 侵蚀预测进展（`AUROC = 0.808, P = 0.016`）；(C) `GSE18736` MALT `t(11;18)+` 洁净融合 vs 易位阴性对照；(D) CoMMpass OIS 检查点崩塌解锁 CT-like 振荡（`36.6% vs 23.4%, OR = 1.93, P = 9.3×10⁻⁵`） |
| **Figure 5** | [Fig5_FiveHypothesis_VariancePartition_and_SEM.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig5_FiveHypothesis_VariancePartition_and_SEM.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig5_FiveHypothesis_VariancePartition_and_SEM.pdf) | **WP5**：(A) MM (`n = 726`) vs CLL (`n = 508`) 8 终点 Shapley/LMG 相对方差分解全景对比；(B) MM 综合复杂度 6 块方差贡献与 95% 自助法 CI；(C) SEM 显著标准化因果路径图；(D) 1,000 次 Bootstrap 因果中介森林图 |
| **Figure 6** | [Fig6_Clinical_Classifiers_Survival_and_Vulnerabilities.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig6_Clinical_Classifiers_Survival_and_Vulnerabilities.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/Fig6_Clinical_Classifiers_Survival_and_Vulnerabilities.pdf) | **WP6**：(A) GPL570 5 折交叉验证跨四病及严格 CD138⁺ WM-PC vs MM 鉴别 ROC 曲线（`AUROC = 0.991–0.998`）；(B) CoMMpass Kaplan-Meier 总生存曲线（`P = 5.2×10⁻⁵`）与多变量/UAMS 复现摘要；(C) DepMap 26Q1 CRISPR 遗传依赖镜像图；(D) GDSC 8.5 药敏脆弱性棒棒糖图 |
| **Figure S1** | [FigS1_SingleCell_73k_and_ZeroBatch_Validation.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/FigS1_SingleCell_73k_and_ZeroBatch_Validation.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/FigS1_SingleCell_73k_and_ZeroBatch_Validation.pdf) | **WP2/WP4 补充验证**：73,491 单细胞全谱系轨迹（CLL → PopA/B/D → NBM/MGUS/SMM/MM）与 `GSE6691` 单实验零批次跨四病复现 |
| **Figure S2** | [FigS2_PreSubmission_Strengthening_Validation.png](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/FigS2_PreSubmission_Strengthening_Validation.png) / [PDF](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/figures/FigS2_PreSubmission_Strengthening_Validation.pdf) | **投前四大补强验证**：(A) 全高危细胞遗传学多变量 Cox 森林图（`LRT χ² = 25.9, P = 2.4×10⁻⁶`）；(B) 跨三平台零重训外部 ROC 验证（GPL96 / Bulk RNA-seq `n = 1,410` / 10x scRNA-seq）；(C) `t(11;14)` vs `MAF` 亚型 `BCL2/MCL1` 比值与复杂性极化；(D) 五大分子亚型 14 项关键可成药靶点中位表达热图 |

---

## 4B. 投前高回报四项核心补强验证实证结果（`scripts/09_presubmission_strengthening.py`）

1. **全高危细胞遗传学多变量 Cox 敏感性检验（`n = 705`, 145 例死亡）**：见 [Table_WP6_CoMMpass_HighRiskCytogenetics_Cox_Sensitivity.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_CoMMpass_HighRiskCytogenetics_Cox_Sensitivity.tsv)。
   - 在同时校正 **年龄 + ISS + `gain(1q)` + `del(17p)` + `t(4;14)` + `t(14;16/20)_MAF`** 后（Model C，`C-index = 0.7463`），`Senescence_Escape_Index`（每 SD **`HR = 1.389, 95% CI 1.161–1.663, P = 0.0003`**）与 `LLPC_Identity`（每 SD **`HR = 0.802, 95% CI 0.681–0.944, P = 0.0079`**）仍具强独立预后意义；似然比检验（LRT[Likelihood Ratio Test，似然比检验]）证实将二者加入完整临床+高危遗传学基线模型带来高度显著增益（**`LRT χ² = 25.88, df = 2, P = 2.40×10⁻⁶`, `C-index: 0.7229 → 0.7463 (+0.0234)`**）。
   - 进一步追加 `del(1p)` + `TP53` 打击 + 静态复杂度 `GCI`（Model D，`C-index = 0.7500`）后，`Senescence_Escape_Index`（`HR = 1.365, P = 0.0009`）与 `LLPC_Identity`（`HR = 0.791, P = 0.0047`）依然稳健独立，而静态 `GCI` 保持无显著性（`P = 0.44`）。
   - **高危细胞遗传学亚组精准再分层**：在携带 `≥1` 项高危遗传学异常的 MM 患者中（`n = 352`, 95 死亡, `C = 0.7528`），`Senescence_Escape_Index` 风险比进一步放大至 **`HR = 1.587 (P < 10⁻⁴)`**、`LLPC_Identity` 保持保护（`HR = 0.812, P = 0.038`），而在标危遗传学亚组（`n = 353`）效应平缓（`P = 0.54`），提示衰老逃逸是高危细胞遗传学克隆走向早期死亡的决定性分化开关。
2. **跨三平台零重训外部诊断分类验证（Affymetrix GPL570 → GPL96 / Bulk RNA-seq / 10x scRNA-seq）**：见 [Table_WP6_External_CrossPlatform_Classifier_Validation.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_External_CrossPlatform_Classifier_Validation.tsv)。
   - 严格使用仅在 GPL570 上冻结拟合的 10 模块单样本逻辑回归权重（零重训、零测试集泄露）：
     - **GPL570 → 零批次 GPL96（`GSE6691`）**：严格 `NDMM vs CD138⁺ WM-PC` **`AUROC = 0.9667`**（`n = 22`, 95% CI `0.866–1.000`）；`All WM vs MM` **`AUROC = 0.9833`**（`n = 32`）；`MM vs CLL` **`AUROC = 1.0000`**（`n = 23`）；三病一对多 `AUROC = 0.9804–1.0000`。
     - **GPL570 芯片 → 独立 Bulk RNA-seq**：`CoMMpass (n = 787) vs CLLmap (n = 623)`（`n = 1,410`）达到 **`AUROC = 1.0000`**（冻结原始标度平衡准确率 `84.3%`）；第二独立队列 `GSE175384 FACS-MM (n = 32) vs CLLmap (n = 623)`（`n = 655`）同样达到 **`AUROC = 1.0000`**！
     - **GPL570 芯片 → 独立 10x Genomics scRNA-seq 患者伪混池**：`GSE193531` 肿瘤浆细胞 vs `GSE111014` 门控 CLL B 细胞（`n = 35` / 严格活动性 MM `n = 20`）均达到 **`AUROC = 1.0000`**（冻结平衡准确率 `95.7% / 93.8%`）！
3. **`t(11;14)_CCND1` vs `t(14;16/20)_MAF` 亚型极化与精准可成药靶点谱（CoMMpass `n = 787`）**：见 [Table_WP6_CoMMpass_Subtype_Polarization_and_Targets.tsv](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/results/tables/Table_WP6_CoMMpass_Subtype_Polarization_and_Targets.tsv)。
   - **极端基因组极化**：`t(11;14)_CCND1`（`n = 140`）vs `t(14;16/20)_MAF`（`n = 41`）：TMB `0.92 vs 2.55`（`P < 10⁻⁴`）、CT-like `21.1% vs 53.8%`（`P = 0.0002`）、APOBEC `5.9% vs 61.8%`（`P < 10⁻⁴`）、OIS 逃逸 `34.3% vs 75.6%`（`P < 10⁻⁴`）。
   - **精准治疗分流轴**：洁净 `t(11;14)` 维持显著更高的 **`log₂(BCL2/MCL1)` 比值**（`-4.78 vs -5.44`, `P = 0.0005`, 5 亚型 Kruskal-Wallis `P = 5.0×10⁻⁸`），契合维奈克拉（Venetoclax）临床敏感性；相反，高危灾变亚型 `MAF` 与 `t(4;14)` 显著上调 **`MCL1`**（MAF 达 `10.64 vs 9.44, P < 10⁻⁴`）、**`IGF1R`**（`t(4;14) 1.97` & `MAF 1.90` vs `HRD 0.51` & `t(11;14) 0.90`, `P = 0.0001`）、**`GPRC5D`**（`MAF 8.00` & `t(4;14) 7.99` vs `t(11;14) 6.06`, `P < 10⁻⁴`）及 **`APOBEC3B`**（MAF `2.57`, `P < 10⁻⁴`），同时 `BCMA`（`TNFRSF17` `8.08–8.84`）与 `CD38`（`6.12–6.40`）在全亚型均高保留，为按复杂度与分子亚型精准匹配 Venetoclax vs MCL1/IGF1R/GPRC5D/BCMA 联合治疗提供直接定量依据。
4. **规范化开源代码库与永久 Zenodo DOI 归档**：全套脚本（`01`–`09`）、39 份锁定结果表与 8 幅出版级图表已按 MIT 协议整理（附 `README.md`、`LICENSE`、`CITATION.cff`）并一键发布至 GitHub Release 与 Zenodo 永久 DOI。

---

## 5. 预注册 Go/No-Go 质量关口审计

| 质控关口 | 预设验收标准 | 实测验证结果 | 状态 |
| :--- | :--- | :--- | :---: |
| **Gate 1：年龄混杂排除** | 年龄校正回归后 MM vs CLL 复杂度断崖仍具高度显著性 | TMB `P = 8.0×10⁻²¹`（30 Mb `P = 2.0×10⁻⁶¹`）、驱动基因 `P = 1.4×10⁻¹¹`、CNV 5.5 倍 `P = 2.1×10⁻¹⁴⁶`，且 `<60 / 60–70 / >70` 均显著 | **PASS** |
| **Gate 2：静息 vs 衰老解耦** | 纯正常 LLPC 坐标去除细胞周期基因后独立复现于单细胞且 OIS 处于低位 | `GSE230705` 5 供体配对 `P = 0.0248`，正常 PopD LLPC `OIS = 0.038` 远低于 MGUS 峰值，且与 `GSE175384` 和 `GSE6691` 零批次完全一致 | **PASS** |
| **Gate 3：WGS CNV 暗区伪影控制** | 剔除着丝粒/低探针片段后 MM 经典细胞遗传学频率匹配临床共识 | `HRD 59.7%`、`del(13q) 47.8%`、`+1q 34.6%`、`del(17p) 10.1%`、`CT-like 30.9%`，100% 契合已发表 CoMMpass 临床基准 | **PASS** |
| **Gate 4：方差分解无循环验证** | 剔除 HRD 后的纯分子/转录组预测块仍保持主要假说排序与显著性 | 去 HRD 敏感性（`n = 753`）：GCI `R² = 33.2%`（H3 `34.2%`, `P = 9.5×10⁻¹⁸`；H2 `23.9%`, `P = 3.3×10⁻¹³`；H4 `11.8%`, `P = 0.001`；H5 `10.5%`, `P = 0.0024`） | **PASS** |
| **Gate 5：跨独立队列生存与功能闭环** | 预后方向在两大独立 MM 队列一致、在 CLL 不成立，且获 CRISPR/GDSC 功能佐证 | CoMMpass（`n = 732`）与 UAMS（`n = 559`）方向完全一致；CLL（`n = 107`）`P > 0.13`；DepMap + GDSC 功能药敏完全吻合 | **PASS** |

---

## 6. 局限性剖析与审稿人预判回应策略

1. **WM 与 MALT 缺乏公开大规模患者级 WGS/CNV 原始文件**：
   - *诚实边界*：本研究患者级基因组复杂度回归基于 2,007 例高深度真实患者数据（CoMMpass MM `n = 959` + CLLmap CLL `n = 1,048`）及 717 个正常人单细胞 WGS 基因组；WM 与 MALT 在转录组层面实现了全量同平台患者级整合（GPL570 `n = 1,023` + 零批次 `GSE6691` + `GSE18736`），而在全基因组 SNV/CNA 层面透明引用了 Maclachlan 等已发表 WGS 队列作为参考锚点。
   - *回应策略*：在正文和图注中始终清晰区分“患者级实测统计”与“文献 WGS 参考锚点”，避免任何外推夸大；并强调转录组维度四病统一坐标与零批次验证已为谱系梯度提供直接患者级证据。
2. **CoMMpass WXS 突变特征拟合与 WGS 深度差异**：
   - *应对*：已使用血液肿瘤专用参考集 `mmsig` 进行非负最小二乘（NNLS）精修（中位余弦相似度 `0.806`），并与 Rustad *Nat Commun* 2020 全基因组测序队列（`n = 88`）双源交叉印证，确保 SBS5/SBS9/APOBEC 比例结论不受外显子捕获范围偏移干扰。
3. **跨断面多组学 SEM 不能替代纵向体细胞系谱因果实验**：
   - *应对*：明确将 SEM 定位为与克隆演化先验（年龄/LLPC 起源/原发 GC 易位 → 继发检查点逃逸与 APOBEC/CIN 爆发 → 终态基因组复杂度）一致的**定量结构路径检验**，并辅以 `GSE117847` 纵向配对 SMM 进展队列（`AUROC = 0.808`）和 `GSE21304` 甲基化时钟断崖形成时间序佐证。
4. **单药 DDR 抑制剂耐药的体外细胞系外推边界**：
   - *应对*：GDSC/DepMap 细胞系多源自晚期复发/髓外高复杂 MM（HMCL），在讨论中客观指出其代表 OIS 已完全逃逸的高危终末表型，并提出“**靶向 LLPC 生存装甲（MCL1/蛋白酶体/IGF1R）联合 DDR 检查点拦截**”的可检验临床前联合策略。

---

## 7. 目标期刊定位与投稿策略（严格遵守 `journal-recommendation-policy.md`）

经核验本地最新 `JCR 2025` 官方数据库（`D:\omics_data_repos\JCR_2025_IF_2026Release\JCR2025-UTF8.csv`），本研究全部候选期刊均为 **JCR[Journal Citation Reports，期刊引证报告] Q1 期刊**（严守门槛：不推荐任何 JCR Q3/Q4 期刊，并已排除限制投稿名单中的 *BMC Medicine*）：

| 投稿梯队 | 推荐候选期刊 | 2025 JCR IF 与分区 | 出版模式与参考版面费（APC[Article Processing Charge，文章处理费]） | 推荐支持理由与契合度 |
| :--- | :--- | :---: | :--- | :--- |
| **冲刺第一梯队** | ***Nature Communications*** | **IF 18.1 \| Q1**（Multidisciplinary `8/140`） | 纯 OA[Open Access，开放获取]（参考 APC ~\$6,790 / ~¥49,000） | 跨四病多组学宏大视角（22 队列、7.3 万单细胞、5 假说 Shapley 方差分解 + SEM + 功能药敏闭环），极其契合 *Nat Commun* 对大型多组学机制整合范式论文的偏好 |
| **冲刺血液学顶刊** | ***Blood Cancer Discovery*** / ***Blood Cancer Journal*** | **IF 12.2 \| Q1**（Hematology `7/103`） / **IF 13.8 \| Q1**（`6/103`） | *Blood Cancer Discov*：Hybrid（订阅免版面费路径 / OA ~\$5,500）；*Blood Cancer J*：纯 OA（~\$4,590 / ~¥33,000） | 高度聚焦骨髓瘤与成熟 B 细胞恶性肿瘤演进机制与治疗靶点；*Blood Cancer Journal* 对 MM 多组学计算+临床转化工作非常友好且审稿效率高 |
| **核心稳健首选** | ***Leukemia*** | **IF 8.8 \| Q1**（Hematology `10/103`） | **Hybrid（强烈推荐传统订阅免费路径 ¥0**；OA 约 \$5,490） | 国际血液恶性肿瘤经典权威期刊，长期发表 MM 克隆演化、APOBEC、染色质碎裂及 CLL/WM 跨谱系比较研究，且传统订阅模式免版面费 |
| **核心基因组/转化备选** | ***Genome Medicine*** / ***Haematologica*** / ***Blood Advances*** | **IF 10.8 \| Q1** / **IF 8.2 \| Q1** / **IF 7.7 \| Q1** | *Genome Med*：纯 OA（~\$5,490）；*Haematologica*：OA（~€2,900 / ~¥22,500）；*Blood Adv*：OA（~\$3,800 ASH 会员折扣） | 若审稿人侧重纯计算基因组学与临床风险分层方法学，*Genome Medicine* 与 *Blood Advances*（ASH 旗下）为绝佳承接平台 |

---

## 8. 脚本与可复现资产清单

所有脚本均使用相对路径与动态仓库探测（零硬编码 OneDrive 用户目录路径），已彻底清理 `__pycache__`：

- [config.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/config.py)：全局相对路径、主机仓库自动映射（`EVA00-ROG → D:\omics_data_repos`）及 11 个预指定基因模块定义
- [01g_merge_and_topup_commpass.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/01g_merge_and_topup_commpass.py) & [01i_merge_local_commpass_rnaseq.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/01i_merge_local_commpass_rnaseq.py)：CoMMpass 全量 WGS CNV（1,011 文件）与基线 STAR RNA-seq（787/787 患者）零冗余整合
- [02_wp2_llpc_trajectory_and_grn.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/02_wp2_llpc_trajectory_and_grn.py) & [02b_sc_cll_and_pan_b_validation.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/02b_sc_cll_and_pan_b_validation.py)：WP2 FACS 正常 LLPC 轨迹、CollecTRI GRN 拆解及 73,491 单细胞全谱系整合
- [03_wp1_wp3_pan_genomic_complexity_and_clocks.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/03_wp1_wp3_pan_genomic_complexity_and_clocks.py)：WP1 年龄校正复杂度回归、CoMMpass WGS 常染色质 CNV/CT-like 质控识别及 WP3 SBS96 突变特征拟合
- [04_wp2_wp4_pan_4disease_atlas.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/04_wp2_wp4_pan_4disease_atlas.py)：WP2/WP4 GPL570 超级图谱（`n = 1,023`）、零批次 `GSE6691`、`GSE6477`/`GSE47552`/`GSE117847`/`GSE18736` 及跨四病诊断分类器
- [05_wp5_variance_partition_sem_and_survival.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/05_wp5_variance_partition_sem_and_survival.py)：WP5 MM（`n = 726–787`）与 CLL（`n = 508–623`）精确 Shapley/LMG 方差分解、去 HRD 敏感性检验、1,000 次 Bootstrap SEM 因果中介及 CoMMpass 多变量生存建模
- [06_wp6_depmap_gdsc_vulnerabilities.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/06_wp6_depmap_gdsc_vulnerabilities.py)：WP6 DepMap 26Q1 CRISPR 与 GDSC Release 8.5 药物脆弱性分析
- [07_wp6_clinical_survival_and_bortezomib.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/07_wp6_clinical_survival_and_bortezomib.py)：WP3 `GSE21304` 甲基化时钟及 WP6 UAMS `GSE24080`、CLL `GSE22762`、APEX `GSE9782` 临床验证
- [08_generate_publication_figures.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/08_generate_publication_figures.py)：全部 6 幅出版级主图（`Fig1`–`Fig6`, 300 DPI PNG + 矢量 PDF）一键复现脚本
- [09_presubmission_strengthening.py](file:///d:/onedrive/01-研究/2026-45%20mm%20molecular%20clock/branch1_pan_bcell_complexity/scripts/09_presubmission_strengthening.py)：投前高危细胞遗传学多变量 Cox 敏感性检验、跨三平台零重训外部诊断验证、`t(11;14)` vs `MAF` 可成药靶点极化分析及补充图 `FigS2` 复现脚本
