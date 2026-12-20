# HANDOVER_BRANCH1 — 分支 1（Pan-Lineage Genomic Complexity Cliff in Multiple Myeloma）独立交接文档

> **隔离说明**：当前项目根目录下存在多条分支并行推进，本交接文档严格聚焦并隔离于 `branch1_pan_bcell_complexity/` 目录，不干扰或覆盖其他分支工作。

| 字段 | 状态 |
| :--- | :--- |
| **当前持有主机** | `IDLE（分支 1 分析与图表全部完工，可随时接手撰写正文与打包投稿）` |
| **交接轮次与时间** | `#02 \| 2026-12-20 18:10` |
| **上次交接主机** | `EVA00-ROG` |
| **项目物理路径（固定不改名）** | `branch1_pan_bcell_complexity/`（位于项目根 `2026-45 mm molecular clock/` 内） |
| **拟定 Running Title** | `Pan-Lineage Genomic Complexity Cliff in Myeloma` |
| **当前阶段** | **全部分析（WP1–WP6）+ 投前 4 项核心补强 + 全部 8 幅图表（Fig1–Fig6 + FigS1–FigS2 视觉 QC 通过）+ 完整研究报告 + GitHub/Zenodo 开源归档已 100% 完工**；下一阶段为撰写英文投稿正文（Manuscript）与生成投稿包（`sp`） |

---

## 1. 已锁定核心数值速查（供撰稿直接引用，严禁篡改）

1. **WP1 年龄校正复杂度断崖（MM `n = 959/908` vs CLL `n = 1,048` + 正常 WGS `n = 717`）**：
   - 正常淋巴细胞速率：HSPC `15.37 SNV/yr`（65 岁 `1,106 SNV`, `0.00 SV`）；Naive B `14.08 SNV/yr`（`1,133 SNV`, `0.85 SV`）；Memory B `15.54 SNV/yr`（`2,212 SNV`, `+1,078 GC 跃升`, `844.3 SBS9`, `1.18 SV`）。
   - 年龄校正 MM vs CLL：保守 38 Mb TMB `1.13 vs 0.83 mut/Mb`（`β = 0.146, P = 7.99×10⁻²¹`）；匹配 30 Mb TMB `1.43 vs 0.83 mut/Mb`（`β = 0.276, P = 1.96×10⁻⁶¹`）；驱动突变 `2.0 vs 1.0`（`P = 1.36×10⁻¹¹`）；臂级/复发 CNV `11.0 vs 2.0`（**5.5 倍**, `β = 1.020, P = 2.09×10⁻¹⁴⁶`）。
   - CoMMpass WGS CNV（`n = 908` 常染色质质控后）：`HRD 59.7%`, `+1q 34.6%`, `del(13q) 47.8%`, `del(1p) 15.9%`, `del(6q) 15.1%`, `del(17p) 10.1%`, 中位 `FGA 26.2%`, 中位断点 `41`（IQR 31–55）, **CT-like `30.9%`**。
   - CoMMpass 五大分子亚型（`n = 787`）：`Hyperdiploid 401 (51.0%, FGA 36.2%)`, `t(11;14)_CCND1 140 (17.8%, TMB 0.92, FGA 5.7%, CT-like 21.1%)`, `t(4;14)_NSD2 97 (12.3%, BP 44, CT-like 46.2%)`, `t(14;16/20)_MAF 41 (5.2%, TMB 2.55, APOBEC 61.8%, CT-like 53.8%)`, `Other_NonHRD 108 (13.7%)`。
2. **WP2/WP4 谱系轨迹、单细胞验证与双相 OIS 逃逸**：
   - `GSE230705`（5 供体, 30,154 细胞）：`LLPC_Maturation_Index` PopA `-0.083 →` PopB `+0.078 →` PopD LLPC `+0.152`（配对 `P = 0.0248`）；`Mature_B_Identity` `0.604 → 0.237 → 0.152`（`P = 0.0176`）；PopD `OIS = 0.038`。
   - CollecTRI 523 个 TF（`GSE175384`, `n = 111`）：`19` 继承 LLPC、`12` 恶性劫持、`36` 熄灭 PB/B 细胞、`4` MM 丢失。
   - GPL570 超级图谱（`n = 1,023`）：`LLPC_Identity` CLL `0.236` < MALT `0.356` < WM `0.406` < Normal PC `0.474` ≈ MGUS `0.482` ≈ SMM `0.481` ≈ MM `0.475`；零批次 `GSE6691`（`n = 56`）完全一致。
   - `GSE6477`（`n = 162`）：`OIS_Barrier_Ortho` MGUS 峰 `+0.0109 →` SMM `-0.0037 →` NDMM `-0.0111 →` RRMM `-0.0319`；`Senescence_Escape_Index` `-0.1519 → +0.0945`。
   - `GSE117847`（`n = 32`）：基线 `LLPC_Identity` 侵蚀预测 SMM 进展 **`AUROC = 0.808, P = 0.0161`**。
   - CoMMpass 检查点逃逸解锁 CT-like（`n = 724`）：**`36.6% vs 23.4%`（`OR = 1.93, Fisher P = 9.3×10⁻⁵`）**；TMB `P = 7.5×10⁻⁹`。
3. **WP3 分子时钟与 DNA 甲基化断崖**：
   - `GSE21304`（`n = 190`）：`epiCMIT_hypo_proxy` Normal_B `0.272` → Normal_PC `0.359` → MGUS `0.384`（`vs Normal_PC P = 0.629` NS）→ **NDMM `0.770`（`vs MGUS P = 8.13×10⁻⁶`）**。
   - CoMMpass 年龄相关性（`n = 719`）：`SBS5 ρ = 0.243 (P = 4.2×10⁻¹¹)` vs `APOBEC ρ = 0.099` / `WGS BP ρ = 0.120`。
4. **WP5 五假说 Shapley/LMG 方差分解与 SEM**：
   - MM 综合 `GCI`（`n = 726, R² = 36.6%`）：H2 `35.5%`、H3 `28.7%`、H4 `10.2%`、H1 `9.7%`、H5 `8.3%`、H0 `7.5%`。（去 HRD 敏感性 `n = 753, R² = 33.2%`：H3 `34.2%`, H2 `23.9%`, H4 `11.8%`, H1 `11.5%`, H5 `10.5%`, H0 `8.1%`）。
   - MM `log_TMB`（`R² = 34.4%`）：**H3 `59.9%`**；MM `FGA`（`R² = 64.7%`）：H2 `67.7%`、H5 `17.5%`；MM `Breakpoints / CT-like`：H4 `25.6% / 27.2%`、H2 `24.9% / 27.4%`、H3 `22.0% / 20.1%`。
   - CLL 对照 `GCI`（`n = 508, R² = 28.9%`）：H4 `40.4%`、H2 `37.6%`、H1 `18.1%`，而 **H3 `1.45% (P = 0.097)` 与 H5 `1.71% (P = 0.491)` 不显著**；CLL TMB 由 H1 `44.7%` + H0 `20.0%` 主导。
   - MM SEM 因果中介（`n = 753`, 1,000 bootstraps）：`H4 → H3 → GCI` **`+0.0925 (boot P = 0.001)`**（`H4→H3 β = +0.399, P = 1.3×10⁻³²`）；`H1 → H3 → GCI` **`-0.0625 (boot P = 0.001)`**；`H1 → H5 → GCI` **`+0.0131 (boot P = 0.020)`**。
5. **WP6 临床转化、药敏验证与投前核心补强**：
   - 诊断分类器（GPL570 5 折 CV）：MM vs WM/IgM-MGUS `AUROC = 0.9959`；**严格 CD138⁺ WM-PC vs MM `AUROC = 0.9914`**；四病 OvR `0.9825–0.9994`。
   - **跨平台零重训外部验证（新增补强）**：冻结 GPL570 10 模块单样本模型直接迁移至独立 **GPL96 `GSE6691`**（严格 WM-PC vs MM `AUROC = 0.9667`、All WM vs MM `0.9833`、CLL vs MM `1.0000`、3 病 OvR `0.980–1.000`）、独立 **Bulk RNA-seq**（`CoMMpass vs CLLmap n = 1,410` `AUROC = 1.0000`；`GSE175384 vs CLLmap n = 655` `AUROC = 1.0000`）及独立 **10x scRNA-seq 患者伪混池**（`GSE193531 vs GSE111014 n = 35` `AUROC = 1.0000`）。
   - CoMMpass 多变量 OS（Age+ISS 校正, `n = 732, 149 deaths, C = 0.735`）：`Senescence_Escape_Index` **`HR = 1.467 (P = 2.3×10⁻⁵)`**、`LLPC_Identity` **`HR = 0.760 (P = 0.0010)`**、`GCI_Composite` `HR = 1.019 (P = 0.80)`；KM 高危 vs 低危 `P = 5.2×10⁻⁵`。
   - **全高危细胞遗传学多变量敏感性（新增补强, `n = 705, 145 deaths`）**：同时校正 `Age + ISS + gain(1q) + del(17p) + t(4;14) + t(14;16/20)` 后，`Senescence_Escape_Index`（`HR = 1.389, P = 0.0003`）与 `LLPC_Identity`（`HR = 0.802, P = 0.0079`）仍独立显著（**`LRT χ² = 25.88, P = 2.40×10⁻⁶`, `C-index: 0.7229 → 0.7463`**）；高危细胞遗传学亚组（`n = 352`）内 `Senescence_Escape_Index` 达 `HR = 1.587 (P < 10⁻⁴, C = 0.753)`。
   - **`t(11;14)` vs `MAF` 亚型极化与靶点（新增补强, `n = 787`）**：`t(11;14)` 维持更高 `log₂(BCL2/MCL1)` 比值（`-4.78 vs -5.44, P = 0.0005`），而 `MAF` 与 `t(4;14)` 高表达 `MCL1`（MAF `10.64`）、`IGF1R`（`1.90–1.97`）、`GPRC5D`（`7.99–8.00`）与 `APOBEC3B`（MAF `2.57`, 5 亚型 KW 均 `P < 10⁻⁴`）。
   - UAMS `GSE24080`（`n = 559`）：`LLPC_Identity` OS `OR = 0.637 (P = 4.0×10⁻⁵)`，`CIN_DDR` `OR = 1.800`，`Escape_Index` `OR = 1.754 (P < 10⁻⁵)`；CLL `GSE22762` 阴性（`P > 0.13`）；APEX `GSE9782` `LLPC_Survival` 预测硼替佐米缓解 `AUROC = 0.603 (P = 0.0213)`。
   - DepMap 26Q1 + GDSC 8.5：MM 特异依赖 `IRF4`/`PRDM1`/`XBP1`/`PIM2`/`PSMB5`/`HSPA5`/`MYC`（高倍体 MM 更依赖 `MCL1` `ρ = -0.636, P = 0.048`）；对 `Linsitinib`/`Refametinib`/`AZD5991`/`MG-132` 更敏感，对 `AZD6738`/`Palbociclib`/`MK-1775`/`AZD7762`/`Doxorubicin`/`Ibrutinib` 更耐药。

---

## 2. 目录结构与关键交付物索引（相对路径）

```text
branch1_pan_bcell_complexity/
├── docs/
│   └── BRANCH1_COMPLETE_REPORT.md       # 完整综合研究报告（含 5 假说表、WP1-6 全结果、期刊策略）
├── figures/                             # 全部 7 幅出版级图表（300 DPI PNG + 矢量 PDF，均通过视觉 QC）
│   ├── Fig1_PanLineage_Complexity_Cliff.{png,pdf}
│   ├── Fig2_LLPC_Trajectory_and_GRN_Inheritance.{png,pdf}
│   ├── Fig3_Molecular_Clocks_Signatures_and_Methylation.{png,pdf}
│   ├── Fig4_DualAxis_LLPC_Quiescence_vs_OIS_Escape.{png,pdf}
│   ├── Fig5_FiveHypothesis_VariancePartition_and_SEM.{png,pdf}
│   ├── Fig6_Clinical_Classifiers_Survival_and_Vulnerabilities.{png,pdf}
│   └── FigS1_SingleCell_73k_and_ZeroBatch_Validation.{png,pdf}
├── results/tables/                      # 35 份全锁定统计结果表（.tsv，零缺失）
├── data_derived/                        # 轻量级衍生患者特征矩阵（.tsv，供脚本 05/08 复用）
├── scripts/                             # 完整可复现脚本（01–08，零硬编码路径，无 __pycache__）
└── HANDOVER_BRANCH1.md                  # 本交接文档
```

---

## 3. 本机非同步依赖清单（仅 `EVA00-ROG` 持有；他机改稿无需重下载或重跑）

- **本机公共数据仓库（`OMICS_DATA_REPOS = D:\omics_data_repos`）**：
  - `MMRF_CoMMpass/`（含 `MMRF_CoMMpass_clinical.tsv`, `MMRF_CoMMpass_somatic_maf.tsv.gz`, `MMRF_CoMMpass_wgs_cnv_segments.tsv.gz`, `MMRF_CoMMpass_rnaseq_tpm.pkl`, `MMRF_CoMMpass_rnaseq_counts.pkl`）
  - `CLL-1100 project/`、`Branch1_Genomic_Benchmarks/`（Machado 2022, Rustad 2020, `mmsig_signature_ref.tsv`, `COSMIC_v3.4`, `EpiCMIT`）
  - `GSE5900/`, `GSE171739/`, `GSE9656/`, `GSE6691/`, `GSE25550/`, `GSE13314/`, `GSE18736/`, `GSE132929/`, `GSE22762/`, `GSE10138/`, `GSE117847/`, `GSE175384/`, `GSE111014/`
  - `CollecTRI/`, `DepMap_26Q1/`, `GDSC_Release8.5/`, `HGNC_Gene_Annotation/`, `JCR_2025_IF_2026Release/`
  - 只读回退旧目录（仅本机现存只读队列，不向其写入）：`C:\omics_data_repos\` 中的 `GSE230705`, `GSE193531`, `GSE24080`, `GSE6477`, `GSE47552`, `GSE21304`, `GSE9782`
- **计算环境（均在非同步本地盘）**：
  - Python：`D:\venvs\mn-hma-pred\Scripts\python.exe`（Python 3.12.1：`numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `lifelines`, `matplotlib`, `seaborn`, `scanpy`, `anndata`）
  - R：`C:\Program Files\R\R-4.4.2\bin\Rscript.exe`（仅前期提取 `mmsig` 参考集用）

---

## 4. 下一步建议（进入撰稿与投稿打包 `sp` 阶段）

1. **确认作者信息方案**：按全局规则 `submission-authors-and-naming.md`，生成正式英文稿件与 `sp` 前，需请用户确认选用「作者信息 A（3 人）」「作者信息 B（13 人）」或「作者信息 C（4 人）」及目标主投期刊（首选 *Nature Communications* / *Blood Cancer Journal* / *Leukemia*）。
2. **撰写英文投稿正文与补充材料**：直接依托 `docs/BRANCH1_COMPLETE_REPORT.md` 与 `results/tables/` 全部锁定数值及 7 幅高清图完成 Manuscript（`.docx`）、Supplementary Tables（`.xlsx`）、Cover Letter 与 Highlights，并在工作区根目录按 `submission_package_[期刊简写]_[对话名]` 规范打包，交付前执行全套 `submission-package-qc.md` 脚本核验（参考文献 100% 正文引用、图表编号标题 100% 匹配、零隐藏/白色文字、不生成 EndNote 版）。
