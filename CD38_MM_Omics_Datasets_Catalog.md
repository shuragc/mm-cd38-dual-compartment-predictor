# 多发性骨髓瘤（MM）CD38 单抗疗效预测：Bulk 与单细胞多组学数据库全景清单

> 检索与核验日期：2026-12-08  
> 适用目标：基于 Bulk RNA-seq / 基因组学与单细胞多组学（scRNA-seq / CITE-seq / scV(D)J / scATAC-seq）构建并验证 CD38 单抗（Daratumumab 达雷妥尤单抗、Isatuximab 艾沙妥昔单抗）疗效与耐药预测模型。

---

## 核心检索结论与避坑提示

1. **直接含 CD38 单抗临床疗效/耐药标签的公共数据稀缺且高度分散**：大多数 III 期临床试验（如 POLLUX、CASTOR、MAIA、ALCYONE、GRIFFIN、PERSEUS、ICARIA-MM、IKEMA、IMROZ）的测序数据由药企或协作组受控管理，很少直接放在 GEO 开放下载，主要分布在 **dbGaP、EGA、BioStudies、Mendeley Data、Synapse、GSA-Human** 与少量 **GEO** 队列中。
2. **区分“单药队列”与“联合方案队列”至关重要**：
   - 在 Dara-KRd / Dara-VTd / Dara-Rd 联合方案中，临床应答同时受蛋白酶体抑制剂（PI）和免疫调节剂（IMiD）影响；
   - **纯度最高的 CD38 单抗药效队列**是 `phs003892` 中的 **NCT04151667（Dara+Dex 诱导前 2 周期应答适应性试验）** 与 `phs004127` 中的 **D-PRISM（Dara 单药）**，以及 `syn53254572` 的 **离体 EMMA 达雷妥尤单抗药敏 + Bulk RNA-seq**。
3. **肿瘤内在特征 + 骨髓免疫微环境（BME）双维度不可或缺**：CD38 单抗的核心杀伤机制（ADCC、ADCP、CDC、免疫调节）强烈依赖 **CD16+ 细胞毒性 NK 细胞、单核/巨噬细胞吞噬状态、炎症性 NF-κB 骨髓生态及 CD38 靶点密度**；仅靠分选后的 CD138+ 肿瘤细胞 Bulk RNA-seq 往往遗漏微环境耐药信号。
4. **Isatuximab 现状**：目前尚无大规模公开开放下载的 Isatuximab 临床患者转录组队列（GMMG-HD7 / GMMG-CONCEPT / ICARIA / IKEMA 等均未开放原始表达矩阵），公开数据以机制性表观/调控数据（如 `GSE279782`）为主；建模通常先在 Daratumumab 队列建立泛抗 CD38 预测器，再结合 1q+ / FOXM1 等 Isatuximab 特异性机制特征做迁移。
5. **警惕“前 CD38 时代”经典 MM 队列混用**：`GSE24080`、`GSE136337`、`GSE19784`、`GSE9782` 以及 `MMRF CoMMpass` 一线患者均主要为传统 PI/IMiD 时代队列，**不可直接当作 CD38 单抗疗效训练集**，仅适合作为 CD38 表达分布分析、背景预后对照或免疫微环境反卷积基准。

---

## Tier 1：直接含 CD38 单抗疗效 / MRD / 耐药标签的核心队列（建模首选）

### 1A. 单药 / CD38 单抗主导队列（最纯净的 CD38 单抗敏感性信号）

| 数据库/登录号 | 组学类型 | 样本与队列规模 | 治疗方案与临床终点 | 获取方式 | 参考文献与来源 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **dbGaP: `phs003892`** | **scRNA-seq + Bulk RNA-seq**（纵向配对） | **32 例** NDMM 基线（Day 0）+ **31 例** Day 60 骨髓配对样本（NCT04151667） | 前 2 周期 **Daratumumab + Dex** 诱导，第 60 天按 ≥PR 应答分层适应性强化；直接捕捉纯抗 CD38 敏感 vs 耐药及抗原/浆细胞表型演变 | 受控访问（NIH dbGaP DAC 申请） | Meads, Baz et al., *Blood* (Jan 2026); Moffitt Cancer Center |
| **dbGaP: `phs004127`** | **scRNA-seq**（肿瘤 + 免疫细胞） | 入组 41 例高危 MGUS / 低危 SMM，**36 例**完成高质量 scRNA-seq（D-PRISM, NCT03236428） | **Daratumumab 单药**治疗；评估单药血液学应答与无进展状态，完全排除 PI/IMiD 混杂 | 受控访问（NIH dbGaP DAC 申请） | Nadeem, Sklavenitis-Pistofidis, Ghobrial et al., *Nature Communications* (2026) |

---

### 1B. CD38 单抗联合方案临床队列 & 离体药敏功能队列

| 数据库/登录号 | 组学类型 | 样本与队列规模 | 治疗方案与临床终点 | 获取方式 | 参考文献与来源 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **GEO: `GSE161195`** | **scRNA-seq**（MARS-seq，纵向） | **41 例**原发难治或早期复发 MM（KYDAR, NCT04065789）+ 15 例 NDMM + 11 例健康对照 | **Dara-KRd**（达雷妥尤单抗 + 卡非佐米 + 来那度胺 + 地塞米松）；耐药通路（PPIA/蛋白折叠、缺氧、线粒体呼吸）与应答分层 | **完全开放获取**（NCBI GEO 直接下载） | Cohen, Zada, Amit et al., *Nature Medicine* (2021) |
| **Mendeley Data: `10.17632/vgcn99jrdh.1`** | **scRNA-seq**（骨髓 NK 细胞）+ 临床流式验证 | **19 例** NDMM + **5 例**健康对照（24,664 个骨髓 NK 细胞）+ **CASSIOPEIA** D-VTd vs VTd 随机对照验证 | **D-VTd vs VTd**（CASSIOPEIA, NCT02541383）；基线 CD16+ 细胞毒性 NK 细胞特征**特异性预测 Dara 组 MRD 阴性**（对照组无预测力） | **处理后 Cell Ranger 开放下载**（原始文件需联系作者；代码见 GitHub `MyelomaRotterdam/Tahri-et-al.2025`） | Korst, Tahri, Cupedo, van de Donk et al., *Blood* (2025) |
| **EGA: `EGAS00001008201` / `EGAD50000002713`**；**BioStudies: `S-BSST2098`** | **scRNA-seq + 单细胞表面蛋白（CITE-seq）+ Bulk RNA-seq** | **21 例** NDMM（**11 例 CR vs 10 例 NR**），共 60 份多组学骨髓样本（IFM2017-03, NCT03993912） | **Daratumumab + Lenalidomide（DR，无激素方案）**；直接对比完全缓解 vs 无应答，揭示炎症性 BME、NF-κB 激活、CD56dim CD16low NK 功能障碍与单核细胞吞噬缺陷 | BioStudies `S-BSST2098`（查阅公开附件/元数据）；原始测序需 EGA DAC 申请 | Cheng, Mitra, Manier et al., *Biomarker Research* (2026), PMID: `42701201` |
| **EGA: `EGAS00001007404` / `EGAD00001011132`** | **Bulk WGS（CD138+）+ 5'-scRNA-seq + scV(D)J + TotalSeq-C CITE-seq（CD138-）** | **60 例** CD138+ 肿瘤-对照 WGS + **22 例**基线及 8 周期后配对 CD138- 免疫微环境单细胞多组学（MANHATTAN, NCT03290950） | **Dara-KRd**（一线无移植）；整合肿瘤基因组驱动（APOBEC、RPL5、IKZF3、8q gain）与免疫微环境预测持续 MRD 阴性与 PFS | 受控访问（EGA DAC 申请） | Maura, Landgren et al., *Nature Cancer* (2023), PMID: `37945755` |
| **dbGaP: `phs003892`**；**Synapse: `syn53254572`**（DOI: `10.7303/syn53254572`） | **Bulk RNA-seq（CD138+）+ WES + 离体 EMMA 药敏** | Moffitt / ORIEN-AVATAR 队列（数百例原代 MM 样本，结合多中心队列验证） | 包含 **Daratumumab** 等多药离体药敏表型（EMMA）与临床结局，构建功能转录组药敏预测特征 | **Synapse 注册可获取处理后 z-normalized FPKM 与 MAF**；原始 FASTQ/BAM 通过 dbGaP `phs003892` 或 ORIEN Avatar 申请 | Sudalagunta, Silva, Shain et al., *Cancer Research* (Jan 2025) |
| **CASSIOPEIA Bulk RNA-seq 队列**（无公开库号，IFM 治理受控） | **Bulk RNA-seq**（分选 CD138+ 浆细胞） | **628 例**移植适合 NDMM（CASSIOPEIA, NCT02541383） | **D-VTd vs VTd** 随机对照；5 个分子亚型与 3 级转录组风险分层，联合 MRD 精细预测 PFS | 需向 IFM 协作组 / 通讯作者 Stéphane Minvielle 提交学术研究计划审批 | Magrangeas, Minvielle, Sonneveld, Moreau et al., *Blood Cancer Journal* (Sept 2026) |
| **EGA: `EGAS00001007092` / `EGAD00001010161`** | **Bulk WGS（纵向）+ 纵向流式免疫组学**（无 RNA-seq） | **35 例** RRMM 患者共 **77 份**基线/耐药进展配对 WGS 样本（NCT03848676） | **Dara-Rd** 复发难治 MM；解析耐药时的克隆演进、基因组变异与免疫决定因素 | 受控访问（EGA DAC 申请） | Ziccheddu, Giannotta, D'Agostino, Maura et al., *Blood Cancer Journal* (2024) |

---

## Tier 2：大规模 MM 多组学 / 单细胞基准图谱（特征迁移、微环境反卷积与亚组挖掘）

| 数据库/登录号 | 组学类型 | 样本与队列规模 | 在 CD38 疗效预测中的价值 | 获取方式 | 参考文献与来源 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **MMRF CoMMpass**（dbGaP: **`phs000748`**；MMRF Researcher Gateway / GDC） | **Bulk RNA-seq + WES + WGS**（纵向） | ~1,143 例 NDMM（IA19–IA22 中约 760–800+ 例具高质量基线 RNA-seq 及部分复发配对样本） | 最大的 MM Bulk RNA-seq 基准库。**注意**：一线用 Dara 样本少，但可在 `clin_treatment` 表中筛选**二线及以后接受 Daratumumab 治疗的亚组**，亦是分析 *CD38* 表达异质性与调控因子（XBP1、IFN/JAK-STAT）及做外部生存验证的核心队列 | **GDC / MMRF Researcher Gateway**（`research.themmrf.org`，免费注册可获取临床与定量表达矩阵）；原始 FASTQ/BAM 经 dbGaP `phs000748` | MMRF CoMMpass Study (NCT01454297) |
| **MMRF Immune Atlas**（Zenodo + `myelomaimmuneatlas.themmrf.org` + `phs000748`） | **scRNA-seq**（骨髓免疫微环境） | **337 例** NDMM（扩展队列达 347 例 / 480 份样本），**1,397,272 个单细胞** | 构建骨髓免疫微环境参考图谱、训练 Bulk-to-Single-Cell 反卷积模型（提取 NK/T/单核细胞状态特征用于预测 CD38 单抗 ADCC/ADCP 响应） | **Zenodo 开放下载 Seurat `.rds` 对象**（含 Discovery 与 Combined Validation）；原始数据经 `mmrfvirtuallab.org` / `phs000748` | MMRF Immune Atlas Consortium, *Nature Cancer* (2025), DOI: `10.1038/s43018-025-01072-4` |
| **GEO: `GSE305971`**（SuperSeries: `GSE305967–GSE305970`） | **scRNA-seq**（全谱图谱） | 数百例患者，**>500,000 个单细胞**（MM Blueprint） | 分离恶性浆细胞稳态“原型（archetypes）”与独立增殖轴，避免治疗后浆母细胞再生混杂，辅助发现与 CD38 协同/替代的免疫靶点 | **完全开放获取**（NCBI GEO 直接下载） | Zada, Cohen, Amit et al., *Nature Genetics* (Sept 2026) |
| **EGA: `EGAD50000002519`** | **scRNA-seq + scTCR/BCR-seq** | **235 例**跨疾病谱个体（HD、MGUS、SMM、NDMM、RRMM） | 定义 5 类可重复的骨髓 TME 生态型（ecotypes），关联疾病进展与现代免疫治疗结局 | 受控访问（EGA DAC 申请） | *Blood* (2026), "Single-Cell Analysis of the Tumor Microenvironment Landscape Across the Disease Spectrum of Multiple Myeloma" |
| **GEO: `GSE161801`** & **`GSE235783`**；EGA: `EGAS00001004805` / `EGAS00001006538` | **scRNA-seq + scATAC-seq + WGS** | 难治/复发 MM（RRMM）队列，含多种现代方案（含抗 CD38、PI、IMiD 经治） | 解析亚克隆特异性耐药转录/表观状态及其对骨髓微环境重塑的影响 | **GEO (`GSE161801`, `GSE235783`) 开放获取**；代码见 GitHub `RippeLab/RRMM`；原始测序在 EGA | Tirier, Mallm, Weinhold, Rippe et al., *Nature Communications* (2021) & *Blood* (2023) |

---

## Tier 3：近缘浆细胞病（AL 型淀粉样变性）CD38 单抗队列（跨病种迁移验证）

| 数据库/登录号 | 组学类型 | 样本与队列规模 | 治疗方案与价值 | 获取方式 |
| :--- | :--- | :--- | :--- | :--- |
| **GSA-Human: `HRA017125`**（scRNA-seq）& **`HRA017315`**（Bulk RNA-seq） | **scRNA-seq + Bulk RNA-seq** | **30 例**一线 Daratumumab 治疗的原发性 AL 淀粉样变性骨髓样本（含 **11 例治疗前后配对**）+ 对应 Bulk 验证队列 | 虽非 MM，但同属单克隆浆细胞病且一线接受 Daratumumab 方案，非常适合检验**免疫微环境（NK/T/髓系炎症生态）预测抗 CD38 应答**的跨疾病泛化能力 | NGDC GSA-Human（`ngdc.cncb.ac.cn/gsa-human`，按国内合规流程申请） |

---

## Tier 4：CD38 靶点调控、Isatuximab 机制与多组学先验知识数据集

| 数据库/登录号 | 组学类型 | 研究内容与建模用途 | 获取方式 |
| :--- | :--- | :--- | :--- |
| **GEO: `GSE181277`** | CRISPR 筛选 + RNA-seq + 表面蛋白组 | 阐明调控 MM 细胞表面 **CD38 表达密度**的遗传与药理网络（如 ATRA、表观调控因子），为模型特征工程提供生物学先验基因集 | **GEO 开放获取**（Wiita 实验室） |
| **GEO: `GSE279782`** | **ChIP-seq（H3K27ac / FOXM1）** | 揭示 **Isatuximab** 在高危 **1q+** MM 中通过下调 FOXM1/NEK2/UBE2T 诱发 ROS 介导直接细胞死亡的机制（*Haematologica*, 2025/2026） | **GEO 开放获取** |
| **GEO: `GSE223060`**（scRNA-seq）& **`GSE223061`**（Bulk RNA-seq） | 配对 scRNA-seq + Bulk RNA-seq | 无偏发现并验证 MM 表面免疫治疗靶点表达异质性及单细胞-Bulk 一致性 | **GEO 开放获取** |
| **GEO: `GSE250236`** | 转录组 + 表面标志物异质性 | 多株人骨髓瘤细胞系（HMCLs）表面靶点（含 CD38）异质性表达谱 | **GEO 开放获取** |

---

## Tier 5：传统前 CD38 时代大样本 Bulk 芯片队列（仅作背景对照，切勿误作 CD38 训练集）

| 数据库/登录号 | 平台与规模 | 适用场景与局限性 |
| :--- | :--- | :--- |
| **`GSE24080`** (n=559), **`GSE136324` / `GSE136337`** (UAMS), **`GSE19784`** (HOVON-65/GMMG-HD4, n=328), **`GSE9782`** (APEX, n=264), **`E-MTAB-9285`** (非造血骨髓基质 RNA-seq) | Affymetrix 芯片 / RNA-seq，完全开放下载 | **不含 CD38 单抗治疗临床标签**。仅用于：① 评估 *CD38* 及耐药基因集在真实世界大样本中的分布与基线预后效应；② 验证模型是否“仅预测一般高危预后”而非“特异性预测 CD38 疗效”（即验证 Predictive vs Prognostic 区分度）。 |

---

## 商业化 III 期试验（POLLUX / CASTOR / MAIA / ALCYONE / ICARIA / IKEMA 等）数据申请途径

若后续需要大型 III 期随机对照试验的个体患者临床数据（IPD）或转化研究数据：
- **Janssen（Daratumumab 试验：GEN501, SIRIUS, POLLUX, CASTOR, MAIA, ALCYONE, CASSIOPEIA, GRIFFIN, PERSEUS）**：临床 IPD 可通过 **YODA Project**（`yoda.yale.edu`）提交研究提案申请；组学转化数据通常归属合作学术组（如 IFM / HOVON），需通过 EGA DAC 或向对应协作组提交协议审批。
- **Sanofi（Isatuximab 试验：ICARIA-MM, IKEMA, IMROZ）** 及 **GMMG（GMMG-HD7, GMMG-CONCEPT）**：临床 IPD 可通过 **Vivli**（`vivli.org`）申请；组学数据目前多处于受控或尚未公开发布阶段。

---

## 推荐的“分阶段落地”研究数据组合策略

1. **第一阶段（零审批、本周即可启动原型开发）**：
   - **单细胞主队列**：下载 GEO **`GSE161195`**（Dara-KRd，41 例纵向）+ Mendeley **`10.17632/vgcn99jrdh.1`**（骨髓 NK 细胞预测 Dara MRD 阴性）+ Zenodo **MMRF Immune Atlas**（139 万细胞构建免疫状态参考与反卷积矩阵）+ GEO **`GSE305971`**（恶性浆细胞原型参考）。
   - **Bulk 与功能药敏主队列**：下载 **MMRF CoMMpass**（经 Researcher Gateway / GDC 获取 Bulk RNA-seq 与临床治疗表，筛出二线+ Dara 暴露亚组）+ **Synapse `syn53254572`**（Moffitt Bulk RNA-seq + 离体 Dara 药敏）。
   - **先验基因集与机制约束**：整合 **`GSE181277`**（CD38 表面调控网络）与 **`GSE279782`**（Isatuximab/1q+/FOXM1 轴）。
2. **第二阶段（同步递交受控权限申请，打造顶刊级多中心验证）**：
   - 优先递交 **dbGaP `phs003892`**（含 Dara+Dex 应答适应性配对队列 NCT04151667）与 **`phs004127`**（D-PRISM 单药 Daratumumab）——解决“联合方案混杂”这一审稿人最大痛点；
   - 同步递交 **EGA `EGAS00001008201`（IFM2017-03 Dara-Len CR vs NR，Bulk+SC+CITE）**、**`EGAS00001007404`（MANHATTAN Dara-KRd WGS+SC+CITE）** 与 **GSA-Human `HRA017125`/`HRA017315`**（跨病种泛化验证）。
