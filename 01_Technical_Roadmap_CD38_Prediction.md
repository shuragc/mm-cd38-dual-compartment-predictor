# 基于零审批开放多组学数据的 MM CD38 单抗疗效预测技术路线

> 适用阶段：第一阶段（无需等待 dbGaP/EGA DAC 审批，本周即可启动下载、整合、建模与验证），并预留第二阶段（`phs003892` / `phs004127` / `EGAS00001008201` / `EGAS00001007404`）无缝外部验证接口。

---

## 一、总体架构设计（双室建模 + 跨尺度融合）

CD38 单抗（Daratumumab / Isatuximab）的临床疗效由**肿瘤细胞内在特征（CD138+）**与**骨髓免疫微环境（CD138- BME）**共同决定，而公共 Bulk 数据大多为 CD138+ 分选浆细胞，单细胞数据则覆盖肿瘤和/或免疫室。因此，本路线采用**“双轨道解耦 + 跨尺度桥接 + 患者级防泄露验证”**框架：

```mermaid
flowchart TD
    subgraph S1["Phase 1: 开放与免DAC数据获取"]
        D1["单细胞 CD38 临床队列<br/>GSE161195 (Dara-KRd, n=41)<br/>Mendeley vgcn99jrdh (NK->Dara MRD)<br/>S-BSST2098 (IFM Dara-Len 元数据)"]
        D2["大规模单细胞参考图谱<br/>MMRF Immune Atlas (Zenodo 14624955, 1.4M cells)<br/>GSE305971 (MM Blueprint, >500k cells)<br/>GSE161801 (RRMM scRNA-seq)"]
        D3["Bulk RNA-seq 与药敏队列<br/>GDC MMRF-COMMPASS (STAR-Counts + 用药表)<br/>Synapse syn53254572 (Moffitt FPKM + 离体Dara药敏)"]
        D4["机制先验与阴性对照<br/>GSE181277 (CD38 CRISPR调控)<br/>GSE279782 (Isa 1q+/FOXM1)<br/>GSE24080 / GSE9782 / GSE19784 (前CD38对照)"]
    end

    subgraph S2["Phase 2: 分平台质控与跨平台标准化"]
        Q1["单细胞分平台QC<br/>MARS-seq 与 10x 独立过滤<br/>HGNC GRCh38 基因名统一"]
        Q2["Bulk 表达标准化<br/>TPM/log2(CPM+1) + 队列内秩/通路变换<br/>CoMMpass 临床用药线解析 (Dara 1L/2L+ vs 对照)"]
    end

    subgraph S3["Phase 3: 单细胞-Bulk 跨尺度整合与特征工程"]
        F1["Track A 肿瘤内在特征 (CD138+)<br/>CD38调控网络 / CDC抑制(CD46,55,59) / CD47<br/>UPR-PPIA / OXPHOS / MYC / 1q+-FOXM1 / 恶性原型"]
        F2["Track B 免疫微环境特征 (CD138- BME)<br/>CD16+细胞毒NK评分 / NK耗竭 / 单核吞噬<br/>炎症NF-kB生态 / T细胞耗竭 (CLR比例 + 通路活性)"]
        F3["跨尺度桥接引擎<br/>1) Scissor/DEGAS: Bulk疗效标签映射到单细胞亚群<br/>2) BayesPrism/InstaPrism: 单细胞生态反卷积到全骨髓Bulk<br/>3) 平台无关特征: UCell/AUCell/ssGSEA + 基因对比率(k-TSP)"]
    end

    subgraph S4["Phase 4: 患者级防泄露建模"]
        M1["Bulk 疗效/生存预测器<br/>ElasticNet / CoxNet / 正则化LightGBM<br/>(目标: 离体Dara敏感性 + CoMMpass Dara亚组PFS/ORR)"]
        M2["单细胞患者级预测器<br/>Pseudobulk通路模型 + Attention-MIL<br/>(严格 StratifiedGroupKFold 嵌套交叉验证)"]
        M3["双室融合预测评分<br/>CD38-Response Score = f(Tumor_Axis, BME_Axis, 1q/Clinical)"]
    end

    subgraph S5["Phase 5: 严格验证与机制可解释性"]
        V1["预测性 vs 预后性检验<br/>CoMMpass Dara vs 非Dara 交互项检验<br/>前CD38队列 (GSE24080/GSE9782) 阴性对照"]
        V2["临床增量价值评估<br/>对比 CD38单基因 / R-ISS / UAMS70 / SKY92<br/>校准曲线 + DCA决策曲线 + SHAP归因"]
        V3["Phase 2 受控队列零改动插槽<br/>phs003892 (Dara+Dex单药主导)<br/>phs004127 (D-PRISM单药) / EGAS00001008201"]
    end

    D1 --> Q1
    D2 --> Q1
    D3 --> Q2
    D4 --> Q2
    Q1 --> F1
    Q1 --> F2
    Q2 --> F1
    F1 --> F3
    F2 --> F3
    F3 --> M1
    F3 --> M2
    M1 --> M3
    M2 --> M3
    M3 --> V1
    M3 --> V2
    V1 --> V3
    V2 --> V3
```

---

## 二、推荐工程目录结构

建议在当前工作区下建立标准化目录（配套脚本会自动创建 `data/` 子目录）：

```text
2026-22 多发性骨髓瘤 CD38疗效预测/
├── CD38_MM_Omics_Datasets_Catalog.md         # 完整数据库全景目录
├── CD38_MM_Omics_Datasets_Summary.csv        # Excel 可筛选数据集表
├── 01_Technical_Roadmap_CD38_Prediction.md   # 本技术路线文档
├── scripts/
│   ├── 01_download_open_datasets.py          # 开放数据集一键分模块下载脚本
│   ├── 02_download_commpass_gdc.R            # GDC MMRF-COMMPASS 开放下载与Dara用药提取脚本
│   └── 03_curated_cd38_gene_modules.json     # 文献先验 CD38 双室生物学基因模块表
├── data/
│   ├── raw/                                  # 原始下载文件（只读）
│   │   ├── geo/                              # GSE161195, GSE181277, GSE279782, GSE305971, GSE161801...
│   │   ├── mendeley_nk/                      # 10.17632/vgcn99jrdh.1 (Korst/Tahri NK scRNA)
│   │   ├── zenodo_mmrf_atlas/                # Zenodo 14624955 (MMRF Immune Atlas .rds)
│   │   ├── gdc_commpass/                     # MMRF-COMMPASS STAR-Counts + 临床/治疗表
│   │   ├── synapse_moffitt/                  # syn53254572 (FPKM, MAF, EMMA 药敏)
│   │   └── biostudies_ifm/                   # S-BSST2098 (IFM2017-03 元数据与附件)
│   ├── processed/                            # 标准化后的 .h5ad / .rds / parquet
│   └── metadata/                             # 手工整理的患者临床应答标签表（如 KYDAR ST1）
└── results/
    ├── qc/
    ├── features/
    ├── models/
    └── figures/
```

---

## 三、Phase 1：零审批开放数据集获取清单与操作细节

| 优先级 | 数据集 | 角色 | 下载链接 / 命令 | 关键注意事项 |
| :--- | :--- | :--- | :--- | :--- |
| **P0** | **GEO `GSE161195`** (KYDAR, Dara-KRd) | 单细胞主队列（肿瘤耐药轨迹） | `python scripts/01_download_open_datasets.py --datasets GSE161195` | **务必同步下载原论文 *Nature Medicine* (2021, DOI `10.1038/s41591-021-01232-w`) Supplementary Table 1**，将 `Patient_ID` 与基线/C4/C10 时间点及临床应答（原发难治/早复发/应答深度）对齐。 |
| **P0** | **Mendeley `10.17632/vgcn99jrdh.1`** (Korst/Tahri *Blood* 2025) | 单细胞免疫主队列（骨髓 NK 预测 Dara MRD） | `https://data.mendeley.com/datasets/vgcn99jrdh/1` + 克隆参考代码 `https://github.com/MyelomaRotterdam/Tahri-et-al.2025` | 含 19 NDMM + 5 HD 共 24,664 个骨髓 NK 细胞处理后 Cell Ranger 文件；直接复现 CD16+ 细胞毒性 NK 特征基因集。 |
| **P0** | **GDC `MMRF-COMMPASS`** (开放区) | Bulk RNA-seq 主队列（临床生存 + 2L+ Dara 亚组） | `Rscript scripts/02_download_commpass_gdc.R` | GDC 开放区无需 dbGaP 即可下载 STAR-Counts 与临床治疗表；另建议免费注册 **MMRF Researcher Gateway**（`research.themmrf.org`）下载最新 IA22 完整治疗线表（`Seq_Treatments` / `clin_treatment`），比 GDC 临床表更细致。 |
| **P0** | **Synapse `syn53254572`** (Moffitt *Cancer Res* 2025) | Bulk RNA-seq + **离体 Daratumumab 药敏** | 免费注册 Synapse 账号，通过 `synapse get -r syn53254572` 或网页 `https://doi.org/10.7303/syn53254572` 下载 | 包含 z-normalized FPKM、MAF 及论文附件中的 EMMA 药敏相关元数据；提供**无联合方案混杂**的 Daratumumab 功能敏感性锚点。 |
| **P1** | **Zenodo `14624955`** (MMRF Immune Atlas) | 139.7 万单细胞 BME 参考图谱 | `https://zenodo.org/records/14624955`（建议用 `aria2c` 或断点续传下载 `.rds`，文件较大约数 GB–十余 GB） | 包含 Discovery 与 Combined Validation 两个 Seurat v4.3 `.rds` 对象；可先在浏览器探索 `myelomaimmuneatlas.themmrf.org`。 |
| **P1** | **BioStudies `S-BSST2098`** + GitHub `Chengwenwen1/MM-France` | IFM2017-03 Dara-Len CR vs NR 特征参考 | `https://www.ebi.ac.uk/biostudies/studies/S-BSST2098` + `https://github.com/Chengwenwen1/MM-France` | 提取炎症性 BME、NF-κB、CD56dim CD16low NK 与单核细胞吞噬障碍特征基因集与 GSVA 评分代码。 |
| **P1** | **GEO `GSE181277` & `GSE279782`** | CD38 调控与 Isatuximab 1q+/FOXM1 先验 | `python scripts/01_download_open_datasets.py --datasets GSE181277 GSE279782` | 用于先验基因集精炼（因果特征过滤）与 Isatuximab 1q+ 亚型外推模块。 |
| **P2** | **GEO `GSE305971` & `GSE161801`** | 恶性浆细胞原型参考 + RRMM 扩展验证 | `python scripts/01_download_open_datasets.py --datasets GSE161801 GSE305971` | `GSE305971` 体量较大，建议先下载 metadata 与摘要表按需拉取子系列。 |
| **P2** | **GEO `GSE24080`, `GSE9782`, `GSE19784`** | 前 CD38 时代阴性对照 Bulk 队列 | `R: GEOquery::getGEO()` | 仅用于 **Prognostic vs Predictive 特异性检验**（证明模型不是泛高危预后器）。 |

---

## 四、Phase 2：分平台质控与跨平台标准化规范

### 1. 基因标识符统一（防跨库丢基因）
- 统一映射至 **GRCh38 HGNC Official Gene Symbol**（基于 GENCODE v44/v46 注释表）；对重复 symbol 按均值/高方差保留，明确保留关键免疫与表面标志基因（`CD38`, `SDC1`, `TNFRSF17`, `GPRC5D`, `FCRL5`, `CD46`, `CD55`, `CD59`, `CD47`, `FCGR3A`, `NCAM1`, `PPIA`, `FOXM1`, `XBP1`, `KDM6A`, `IKZF1`, `IKZF3`, `RPL5`）。

### 2. 单细胞分平台差异化 QC（严禁一刀切！）
- **MARS-seq（`GSE161195`）**：微孔板 3' 端建库，UMI 深度低于 10x：
  - 保留 `nUMI >= 500`、`nGene >= 250`（或依原论文阈值过滤极低质量孔）、线粒体比例 `pct_mt < 20%`，剔除红系/核糖体极端离群孔，保留免疫球蛋白可变区处理策略（聚类时剔除 `IGHV/IGKV/IGLV` 防止病人特异性克隆主导聚类，**但表达建模保留恒定区/浆细胞分化指标**）。
- **10x Genomics（`MMRF Immune Atlas`, `vgcn99jrdh`, `GSE161801`, `GSE305971`）**：
  - 保留 `nGene >= 300`（NK/T 细胞可低至 250）、`nUMI >= 800`、`pct_mt < 15%`，用 **Scrublet / scDblFinder** 去除双细胞，按样本/批次做 **Harmony** 或 **scVI** 联合嵌入。
- **恶性浆细胞 vs 正常浆细胞判别**：
  - 在浆细胞亚群中使用 **inferCNV / CopyKAT / Numbat** 结合免疫球蛋白轻链限制性（$\kappa/\lambda$ 单克隆偏移）与 `GSE305971` 恶性原型标签，严格区分恶性骨髓瘤细胞与正常残留浆细胞（避免正常高 CD38 浆细胞污染耐药信号）。

### 3. Bulk RNA-seq 与芯片跨队列标准化
- **MMRF-COMMPASS**：从 GDC STAR-Counts 提取 `unstranded` 计数与 `tpm_unstranded`，做 `log2(TPM + 1)` 转换；通过临床表提取：
  1. `Dara_Any_Line`（是否任一线接受过 Daratumumab）及首次使用 Dara 的治疗线号（1L vs 2L+）；
  2. **配对采样时间校验（非常关键！）**：优先锁定“**Dara 启动前最近一次骨髓活检 RNA-seq**”与随后的 Dara 治疗 PFS/TTF/最佳应答（CR/VGPR/PR vs SD/PD）；对于仅具初诊基线 RNA-seq 但二线使用 Dara 的患者，单列为“基线迁移亚组”，避免时间错位偏倚。
- **Moffitt `syn53254572`**：保留官方 z-normalized FPKM，检查与 EMMA 药敏指标（AUC / 存活率 / LD50）的样本 ID 对齐。
- **跨平台可迁移特征变换**：当模型需要从 Bulk 迁移到芯片或跨队列验证时，优先采用 **样本内秩标准化（UCell / ssGSEA / singscore）** 或 **基因对相对排序（k-TSP: $I(g_i > g_j)$）**，彻底消除平台缩放与批次偏移。

---

## 五、Phase 3：单细胞 ↔ Bulk 跨尺度整合与生物学特征工程

本阶段产出的特征存储在 `scripts/03_curated_cd38_gene_modules.json` 定义的 **12 大核心生物学模块** 基础上，分三步构建：

### 1. 生物学先验驱动的特征压缩（解决 $p \gg N$ 过拟合）
- **肿瘤内在模块（Track A，适用于 CD138+ Bulk 与肿瘤单细胞）**：
  1. `CD38_Target_Axis`：*CD38* 本身及正向转录调控因子（*XBP1, IRF4, PRDM1, RARA, KDM6A*）与负向表观抑制因子（*EZH2, IKZF1/3* 关联轴，参考 `GSE181277`）；
  2. `CDC_Complement_Inhibition`：补体调节蛋白（*CD46, CD55, CD59*）——抑制补体依赖细胞毒（CDC）；
  3. `ADCP_DontEatMe`：*CD47, SIRPA, B2M, CD24*——逃逸巨噬细胞吞噬（ADCP）；
  4. `UPR_ProteinFolding_Resistance`（源自 `GSE161195` KYDAR 耐药核心）：*PPIA, HSP90AA1, HSPA5, XBP1s, PRDX1, TXN*；
  5. `Metabolic_OXPHOS_Hypoxia`：线粒体氧化磷酸化与缺氧耐受通路；
  6. `Proliferation_MYC_HighRisk`：*MYC, MKI67, TOP2A, BIRC5* 及恶性增殖轴（参考 `GSE305971`）；
  7. `Isatuximab_1q_FOXM1_Axis`（源自 `GSE279782`）：1q21 扩增特征基因 + *FOXM1, NEK2, UBE2T, CKS1B*（用于评估 Isatuximab 潜在特异性获益）；
  8. `Tumor_NFkB_Inflammation`：*NFKB1, NFKB2, RELB, TNFAIP3, BIRC3, BCL2A1*（源自 `S-BSST2098`）。

- **免疫微环境模块（Track B，适用于单细胞与全骨髓 Bulk）**：
  9. `NK_CD16_Cytotoxic_ADCC`（源自 `10.17632/vgcn99jrdh.1` Korst/Tahri *Blood* 2025）：*FCGR3A (CD16), GZMB, PRF1, NKG7, GNLY, FGFBP2, SPON2, CX3CR1*；
  10. `NK_Dysfunction_CD56bright`：*NCAM1, XCL1, XCL2, KLRC1 (NKG2A), TIGIT, HAVCR2*；
  11. `Myeloid_Phagocytosis_ADCP` vs `Inflammatory_Suppressive_Myeloid`（源自 `S-BSST2098`）：*FCGR1A, FCGR2A, FCGR3A, C1QA/B/C* vs *S100A8/A9/A12, IL1B, PTGS2/PGE2, CXCL8*；
  12. `Tcell_Exhaustion_Senescence`：*TOX, PDCD1, LAG3, TIGIT, HAVCR2, ENTPD1, CD38+ Treg (FOXP3, IL2RA, CTLA4)*；
  - 细胞组成特征：对各免疫亚群比例做 **中心对数比变换（CLR, Centered Log-Ratio）**，避免单纯百分比的共线性问题（如 `log(CD16+_NK / CD56bright_NK)`）。

### 2. 三种高价值跨尺度桥接方法
1. **单细胞表型关联识别（Bulk → Single-Cell）**：
   - 使用 **Scissor**（Sun et al., *Nature Biotechnology*）或 **DEGAS**，将 Bulk 队列中 **Daratumumab 敏感/耐药表型（Moffitt EMMA / CoMMpass Dara 生存）** 反向投影到 `GSE161195`（肿瘤）和 `MMRF Immune Atlas`（免疫）单细胞图谱上，自动揪出 `Scissor+`（耐药驱动亚群）与 `Scissor-`（敏感亚群），再提取数据驱动的新型差异基因集补充到先验模块中。
2. **微环境状态反卷积（Single-Cell → Bulk）**：
   - 利用 **MMRF Immune Atlas** + **Korst NK scRNA-seq** 构建骨髓参考签名矩阵，通过 **BayesPrism** 或 **InstaPrism** 对全骨髓 Bulk 样本（或评估 CD138+ 样本中的微弱免疫浸润残余）反卷积，输出每个患者的 `CD16+ NK 丰度`、`单核吞噬活性` 与 `炎症微环境评分`。
3. **患者级单细胞聚合策略（Single-Cell → Patient Predictor）**：
   - **方法一（强基线，小样本最稳健）**：按细胞类型计算 **Pseudobulk 表达 + 通路活性分布统计量**（中位数、90% 分位数——捕捉耐药小亚克隆！如 `PPIA_q90`、`CD38_q10` 捕捉低 CD38 逃逸亚克隆！这是单细胞相比 Bulk 最大的预测优势！）；
   - **方法二（进阶模型）**：**细胞集注意力多示例学习（Attention-MIL / Set Transformer）**——将一名患者的所有单细胞编码为通路/潜空间向量集合，通过门控注意力自动学习哪些耐药亚克隆（例如占 5% 的 `CD38_low / PPIA_high` 克隆）决定整体临床失败，并输出可解释的细胞级注意力权重。

---

## 六、Phase 4：分轨道建模与严格防泄露验证策略

### 1. 绝不踩雷的防泄露规范（Audit Checklist）
- **划分单位**：严格按 `Patient_ID` 分组（`StratifiedGroupKFold`），同一患者的所有细胞与纵向时间点（基线/C4/C10）严禁跨入训练集与验证集。
- **嵌套交叉验证（Nested CV）**：外层 5 折（或重复 5×5 折）评估真实泛化性能，内层 5 折做特征选择（LASSO/ElasticNet/稳定选择）与超参搜索；所有标准化器（Scaler、PCA、scVI、Scissor、阈值选择）必须**仅在训练折内拟合**。
- **小样本模型选择梯度**：
  - **Baseline 1（临床基准）**：仅 `CD38` mRNA 单基因表达 / R-ISS / 经典高危评分（UAMS70 / SKY92）。
  - **Model 1（可解释稀疏线性/生存模型，推荐主模型）**：**ElasticNet Logistic / CoxNet**（输入为 12 大双室通路评分 + 关键分位数特征 + CLR 细胞比例，强正则化抗过拟合）。
  - **Model 2（非线性交互模型）**：**浅层正则化 LightGBM / Random Survival Forest**（限制 `max_depth <= 3`、`min_child_samples >= 10`，捕捉如“高 CD38 但低 CD16+ NK 仍无效”的非线性交互）。
  - **Model 3（单细胞亚克隆感知模型）**：**Attention-MIL**（在 `GSE161195` 等单细胞队列中检验“耐药微小亚克隆”相较于 Pseudobulk 均值的增益）。
  - **Model 4（双室晚期融合）**：$\text{CD38-PredScore} = w_1 \cdot \hat{y}_{\text{Tumor}} + w_2 \cdot \hat{y}_{\text{BME}}$（支持当仅有 CD138+ Bulk 时自动降级到 Tumor 轨道，兼具单细胞/全骨髓数据时启用双室完整版）。

### 2. 多维度验证体系（直接瞄准高分期刊审稿标准）

| 验证维度 | 使用数据集 | 核心统计指标与通过标准 |
| :--- | :--- | :--- |
| **1. 内部嵌套交叉验证** | `GSE161195`（应答/耐药分层）、`syn53254572`（离体 Dara 药敏）、`MMRF-COMMPASS` Dara 亚组 | 分类：AUROC、AUPRC、Brier Score、校准斜率；回归/生存：Spearman $\rho$、Harrell's C-index、时间依赖性 AUC (12/24/36m) |
| **2. 跨队列外部迁移验证** | `syn53254572` 训练 → `MMRF-COMMPASS` Dara 亚组验证（及反向）；`GSE161195` 肿瘤特征 → Bulk 队列验证；`vgcn99jrdh` NK 特征 → `S-BSST2098` / `MMRF Immune Atlas` 验证 | 跨平台 AUROC / HR 方向一致且具统计显著性（$p < 0.05$） |
| **3. 预测性 vs 预后性特异性验证（最关键！）** | **CoMMpass Dara 组 vs 倾向评分匹配的非 Dara 组** + **前 CD38 时代队列（`GSE24080`, `GSE9782`, `GSE19784`）** | Cox 交互检验 `Score × Dara_Treatment` 的 $p_{\text{interaction}} < 0.05$；模型在 Dara 队列中的 C-index/HR 显著强于非 Dara 传统 PI/IMiD 对照队列 |
| **4. 临床增量价值检验** | `MMRF-COMMPASS` + `GSE161195` | 多变量 Cox/Logistic 中加入 `CD38` mRNA、R-ISS、1q+、UAMS70/SKY92 后，本模型仍保持独立显著性，且 $\Delta\text{C-index}$ / NRI / IDI / 决策曲线（DCA）净获益提升 |
| **5. 生物学可解释性检验** | SHAP 值 + Attention-MIL 高权重细胞 + `GSE181277`/`GSE279782` 机制比对 | 确认高权重特征与已知 CD38 生物学一致（如 `CD38` 正向、`CD55/CD59/PPIA/NF-κB` 负向、`CD16+ NK` 正向），并识别出可干预的逆转靶点（如 ATRA、EZH2i、PPIA 抑制剂等） |
| **6. Phase 2 受控金标准终极验证（预留）** | 审批获批后无缝接入 `phs003892`（NCT04151667 Dara+Dex）、`phs004127`（D-PRISM Dara 单药）、`EGAS00001008201`（IFM2017-03 CR vs NR） | 冻结 Phase 1 模型参数，直接做零微调（Zero-shot）盲测验证！ |

---

## 七、推荐计算环境配置

- **Python (>=3.10)**：`scanpy`, `anndata`, `scvi-tools`, `harmonypy`, `decoupler`, `gseapy`, `scikit-learn`, `scikit-survival`, `lifelines`, `lightgbm`, `shap`, `torch`, `GEOparse`, `synapseclient`, `requests`, `tqdm`
- **R (>=4.3)**：`Seurat` (v4.3/v5), `BiocManager`, `GEOquery`, `TCGAbiolinks`, `SummarizedExperiment`, `UCell`, `AUCell`, `GSVA`, `BayesPrism` / `InstaPrism`, `Scissor`, `glmnet`, `survival`, `survminer`, `timeROC`

---

## 八、立即可执行的启动顺序

1. **运行开放数据下载脚本**（先下载核心轻量数据集，按需开启大文件）：
   ```powershell
   python scripts/01_download_open_datasets.py --datasets GSE161195 GSE181277 GSE279782 S-BSST2098
   ```
2. **下载 GDC MMRF-COMMPASS 开放 RNA-seq 与临床治疗表并筛出 Daratumumab 亚组**：
   ```powershell
   Rscript scripts/02_download_commpass_gdc.R
   ```
3. **手工获取两个注册即可下载的关键文件**：
   - Mendeley Data (`https://data.mendeley.com/datasets/vgcn99jrdh/1`) → 放入 `data/raw/mendeley_nk/`
   - Zenodo (`https://zenodo.org/records/14624955`) → 放入 `data/raw/zenodo_mmrf_atlas/`
   - Synapse (`https://doi.org/10.7303/syn53254572`) → 放入 `data/raw/synapse_moffitt/`
   - *Nature Medicine* 2021 (`10.1038/s41591-021-01232-w`) Supplementary Table 1 → 放入 `data/metadata/kydar_clinical_st1.xlsx`
4. **同步提交 dbGaP/EGA 受控申请**，在 Phase 1 模型冻结时无缝对接 Phase 2 盲测验证。
