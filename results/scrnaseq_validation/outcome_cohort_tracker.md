# 结局复制候选队列跟踪清单(scSurv 类新队列)

**维护**: 随 scSurv/scSurvival 类新发表持续更新 | **最后更新**: 2026-08-24(第 2 版)
**目标**: 找到"全肿瘤 + 明确患者结局(OS/R-NR)"的单细胞队列,执行 NetITH_E 结局复制(与主 compendium 同构管线)

## 已建立的边界结论
- 免疫细胞(3 队列:GSE120575、GSE123139、GSE221553 均免疫细胞)无一致信号 → NetITH_E 结局信号由肿瘤细胞/混合微环境驱动(呼应 GSE72056 肿瘤 vs 免疫 d=0.571)
- 结局级复制必须用**全肿瘤**队列

## 已完成队列(结论固定)
| 队列 | 内容 | 结果 | 结论 |
|---|---|---|---|
| GSE120575 | Sade-Feldman 2018,黑色素瘤 ICI,16,291 免疫细胞,17R/31NR | d=0.091 p=0.714 | 免疫细胞不携带信号 |
| GSE123139 | Li 2019 MGH,黑色素瘤免疫细胞,78,132 细胞,IT vs N 11/8 | d=−0.196 p=0.778 | 第 2 免疫队列阴性 |
| GSE72056 | Tirosh 2016,黑色素瘤全肿瘤,4,645 细胞/19 例(无 OS) | 肿瘤vs免疫 d=0.571 p=2.7e-47 | 信号定位于肿瘤细胞;无结局级复制 |

## scSurvival(Cancer Discovery 2026, DOI 10.1158/2159-8290.CD-25-0965)全部队列(源自其 Table S1,已下载核实)
代码: github.com/cliffren/scSurvival | Zenodo 10.5281/zenodo.15399777(仅软件)

### 单细胞训练队列(含 OS)
| 访问号 | 癌种 | 样本 | 结局 | 类型 | 全肿瘤? | 状态 |
|---|---|---|---|---|---|---|
| **GSE120575** | 黑色素瘤 | 48 | **OS(训练)** | Smart-seq2 CD45 | ❌免疫 | **数据已在手!仅缺 OS 表** |
| **PRJCA007744** | 肝癌 | 189(124 例) | **OS(训练,121 例)** | 10X | ✅全肿瘤 | **首选候选**;GSA 需注册 |
| PRJNA679099 | 黑色素瘤 | 13 | OS(验证) | 10X | ❓疑循环 T 细胞 | SRA 原始 102 runs |
| GSE159252/GSE134388 | 黑色素瘤 | 2/1 | — | 10X | ❓ | 太小 |
| GSE221553 | 黑色素瘤 | 22 | ICI/TIL-ACT R-NR | 10X CD45 | ❌免疫 | 免疫队列,低优先 |
| CancerRes.Thrane.2018 | 黑色素瘤 | 8 | — | 空间 | — | 空间,非结局 |

### bulk 验证队列(scSurvival 用,与我们无关但可参考 OS 表来源)
PRJEB23709(黑 91)、GSE78220(黑 28)、phs000452(黑 42,OS+PFS)、GSE36411(肝 84)、GSE14520(肝 445,OS+PFS)、GSE36376(肝 433)、TCGA-LIHC(424,OS+PFS)、GSE76427(肝 167)、GSE40873(肝 49,OS+PFS)、GSE116174(肝 64,OS)

## scSurv(Bioinformatics 2026, DOI 10.1093/bioinformatics/btaf671)队列(TCGA 结局标签)
GSE115978(黑色素瘤,Jerby-Arnon 2018,**全肿瘤 31 例**,ICI 响应,**优先候选**-processed 需找镜像,GEO 无 suppl,raw 在 dbGaP)、GSE131907(肺腺癌,数据盘已有 6,834 细胞,结局待查)、GSE176078(乳腺癌,结局有限)、GSE149614(肝癌 10 例,TME 亚型预后)、GSE183904(胃癌)、GSE129845(肾癌)、GSE132465/GSE144735(结直肠)、GSE164690(头颈)、E-MTAB-11948(宫颈)、E-MTAB-8107(肺鳞癌)、CellxGene(卵巢)

## 下一步(按优先级,2026-08-24 版)
1. **PRJCA007744 肝癌(124 例/121 OS)**:唯一明确"全肿瘤+OS"大批量队列。数据在 GSA(ngdc.cncb.ac.cn/gsa),**需注册账号下载**(数据量大:1.09M 细胞)→ 请用户协助注册/下载
2. **GSE120575 + OS**:表达数据已在手(16,291 免疫细胞);OS 表尝试从 NIAID 数据门户/作者 GitHub/Science 补充(403 被拦)获取 → 但免疫细胞队列结局复制预期阴性(边界已定),价值中等
3. **GSE115978(Jerby-Arnon 2018)**:黑色素瘤全肿瘤 31 例 + ICI 响应 → 找 processed 镜像(作者 GitHub/补充材料)后可直接做(与主 compendium Mel 癌种直接可比)
4. PRJNA679099:确认是否全肿瘤(2025 Nat Immunol 循环 T 细胞?)→ 若全肿瘤则 SRA 下载自处理
5. 其余 scSurv 队列按结局可得性逐个核查

## 关键参考
- scSurvival 论文 PMC 全文: PMC13133615(含全部 Methods/Table S1)
- 肝癌图谱出处: Xue et al. 2022 Nature, DOI 10.1038/s41586-022-05400-x
- GSE120575 OS 线索: NIAID 数据门户(https://data.niaid.nih.gov/resources?id=gse120575)

---
## 2026-08-24 更新(肝癌队列重大进展)
- **✅ 生存表已到手**:Xue 2022 Nature Table S1a(124 例临床信息,121 例 OS/85 事件 + 121 例 FPS/60 复发)→ 已存档 `data/external/xue2022_hcc_survival.csv` 与 `data/external/xue2022_hcc_tableS1.xlsx`(与 scSurvival 训练数据同源)
- **⚠️ 124 例全矩阵在 GSA-human(HRA001748),DAC 受控访问**(人类遗传资源合规,需向数据递交方申请)——已给用户注册/申请指引
- **⏳ 26 例子集 RDS**(SexTumorDB obj.LIHC_Xue2022.rds,2.7GB,Zenodo 10.5281/zenodo.16742263)→ 续传下载中(限流中断一次)
- **癌种构成**:HCC 79 / ICC 25 / SLC 9 / CHC 7 / HH 2 / ASC 1 / SAR 1
- 执行计划:26 例 RDS 到手后跑通肝癌结局复制(与 NetITH 同构管线),同时用户提交 DAC 申请拿 124 例全矩阵

---
## 2026-08-25 更新(GSE120575 OS 结局复制完成)
- **✅ 首次 OS 级复制完成**:GSE120575 + Cell 2018 Table S1 OS(32 例/9 事件)
- **结果**:患者级 Cox HR=1.394 [0.635,3.063] p=0.408,log-rank p=0.499;采样点级 HR=1.103 p=0.707 —— **OS 复制阴性**
- 免疫细胞队列再添 OS 阴性证据(R/NR 与 OS 均无关联);功效受限(9 事件)
- **更正**:GSE120575 出处为 Sade-Feldman **Cell 2018**(PMID 30388456,非 Science),全部文档已更正
- 待办:26 例肝癌 RDS 续传中;子代理深挖 GSE115978 中;124 例肝癌全矩阵需 DAC

---
## 2026-08-25 更新(GSE115978 全肿瘤队列复制完成)
- **✅ GSE115978 完成**:Jerby-Arnon 2018 黑色素瘤全肿瘤(7,186 细胞/32 样品/31 例),GEO 2025-08 更新后 supplementary 可匿名下载(counts/TPM/annotations)
- **结果**:Post-ICI resistant vs Untreated(15/14,OR 仅 1 样品):**样品级 d=−0.503 [−1.37,0.19] p=0.198——方向与主信号一致(抵抗=低熵)但不显著**;恶性/非恶性分层均阴性(8/11、14/14 功效不足)
- 首个"全肿瘤+ICI 结局"对比队列;严格 R/NR 不可行(OR n=1)
- 产物:gse115978_replication.{json,md};数据 data/external/gse115978/

---
## 2026-08-25 更新 2(澄清与状态)
- **澄清**:GSE115978(Jerby-Arnon 2018)Table S1A 无 OS 列(聚焦 ICI 抵抗程序);P# OS 表(1-s2.0-S0092867418313941)实为 Sade-Feldman 2018(GSE120575)的数据,两来源交叉验证一致,已移至 data/external/gse120575/;GSE115978 复制维持 Resistant vs Untreated 对比
- **⏳ 肝癌 26 例 RDS**:Zenodo 对本机 IP 全面限流(403),已请用户浏览器下载 2.7GB → data/external/xue2022_hcc/SexTumorDB_LIHC_Xue2022.rds
- **124 例全矩阵**:GSA-human HRA001748 DAC 受控(用户可选申请)
- 队列图景(5 队列):主 compendium d=0.62 / GSE72056 肿瘤vs免疫 d=0.571 / GSE120575 R-NR d=0.09+OS HR=1.39 / GSE123139 IT-N d=-0.20 / GSE115978 Res-Unt d=-0.50

---
## 2026-08-25 更新 3(肝癌 26 例 OS 复制完成)
- **✅ Xue 2022 肝癌子集完成**:SexTumorDB LIHC_Xue2022(26 例/223,117 细胞)全肿瘤;HRR#→A### 桥接(GSA-human runDetail 公开页)→ Nature Table S1a 生存表 26/26 匹配(22 事件)
- **结果**:Cox HR=1.083 [0.681,1.721] p=0.737;log-rank p=0.382;中位 OS High 25.4 vs Low 26.2 月——**OS 复制阴性**(方向与主信号相反,CI 含 1)
- 局限:26 例子集(性别平衡,非随机),事件率 85%、OS 13-30 月(选择偏倚);124 例全矩阵需 DAC
- 第 6 队列图景:全部结局级复制阴性;单细胞结局信号维持探索性;肿瘤细胞驱动假说待大样本全肿瘤检验
- 产物:xue2022_hcc_replication.{json,md};数据 data/external/xue2022_hcc/
