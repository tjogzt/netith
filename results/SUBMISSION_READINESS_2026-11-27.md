# 投稿就绪核对(Bioinformatics / OUP)— 2026-11-27

依据:本地交付件实测 + 期刊公开指南(OUP 页面被 Cloudflare 拦截,以下用归档/镜像条款并标注"待官网确认")。

## A. 已通过(证据)

| 项 | 状态 | 证据 |
|---|---|---|
| 交付件齐全 | ✅ | 正文 md/pdf/tex(docx 保留)、SI md/pdf/tex、Cover Letter tex/pdf、manifest、reporting summary、AI disclosure |
| 图形质检 | ✅ | `verify_r_figures.py` 19/19(8pt、300dpi、尺寸);Fig3/FigS7/FigS10 几何目检:无越界、无可见重叠(仅剩 0.3–0.4 pt 行距级差异) |
| 数据一致性质检 | ✅ | `verify_consistency.py` 23/23 全过 |
| 摘要结构 | ✅ | Motivation / Results / Availability and implementation / Contact / Supplementary information 五段齐备 |
| 声明齐备 | ✅ | Data availability、Code availability、Author contributions、Competing interests、Funding、Ethics 均在正文;通讯作者邮箱与 ORCID(0009-0001-0779-2245)在标题页 |
| SI 完整性 | ✅ | 15 张补充图全部有图注且主文均引用;Supplementary Table 1–28 全部有编号;15 个图像文件引用均存在 |
| 参考文献 | ✅ | 60 条,编号连续(正文 1–47 + SI 48–60 口径) |
| 期刊名一致 | ✅ | 正文/SI/Cover Letter 无 Genome Biology / NCS 残留 |
| Cover Letter 要素 | ✅ | 期刊名 Bioinformatics、非重复投稿声明、Funding、无利益冲突、建议审稿人、Methods 类型 |
| 哈希清单 | ✅(已重生成) | `scripts/08_tests/regen_sha256_manifest.py` → `SHA256_MANIFEST.txt`(167 条,含 latex_final 与 md 源) |
| PDF 构建 | ✅ | legacy 25/40 页、journal 44/59 页,0 缺字(legacy 保留 hyperref 书签警告,仅影响书签) |

## B. 待决缺口(按投稿阻断程度排序)

### G1. 摘要超长(高)
- 实测 **345 词**(去掉粗体小标题亦 337);Cover Letter 自述 "~287 words",两者均与正文不符。
- OUP Bioinformatics 采用五段式结构化摘要;可检索到的 *Bioinformatics*(ISSN 1367-4803)归档指南写明 "structured abstract … a maximum of 150 words is recommended"(2004 版;现行页面被拦截,需官网确认)。即便按宽松的 250 词,当前仍超。
- 处置建议:压缩到 **≤200 词**(若官网仍为 150 则再压);建议保留:MOTIVATION 1 句、RESULTS(核心数字 286/276、0.0019、HR 0.83/0.12、OR 0.86/0.29、0.28→0.126、DrugComb p=0.75、four-test)、Availability/Contact/Supplementary information 原样。**附录 A 给出 205 词草稿待批**。

### G2. 正文没有 Introduction 章节(高)
- 章节序列为 ABSTRACT → RESULTS → DISCUSSION → Online Methods;无 INTRODUCTION。
- Cover Letter 却写 "Main text: Introduction through Discussion" —— 自相矛盾。
- 处置建议(二选一):(a) 在 RESULTS 前补 1–2 段 Introduction(~250 词,选题缺口 + 本文定位 + 三项预指定问题);(b) 把 Cover Letter 改为 "Abstract through Discussion" 并保留现状。建议 (a),更符合 OUP 结构预期。

### G3. Zenodo DOI 仍为占位符(投稿阻断)
- `DATA_PACKAGE_MANIFEST.md` 与 SI(表格清单段)各 1 处 "Zenodo DOI placeholder / DOI to be inserted"。
- 处置:需先完成 Zenodo 冻结存档;拿到 DOI 后我替换两处并在 Data Availability 中回填。**此步需你操作账号/授权。**

### G4. Cover Letter 需更新(中)
- 日期仍是 **September 14, 2026**(今日 2026-11-27)。
- 自述 "abstract: ~287 words"(实测 345;改摘要后需同步)。
- 正文 740 词(偏长,建议压到 ~450–550 词,删去与正文重复的方法细节)。
- 未含 **AI 使用披露**句(OUP 要求披露生成式 AI 的使用;仓库有独立 `AI_use_disclosure.md`,但信中没有提及)。

### G5. 正文缺少 Acknowledgements / AI 使用声明(中)
- 正文无 Acknowledgements 段,也无 AI 使用声明;仓库仅有独立文件 `results/submission/AI_use_disclosure.md`(内部留痕口径,非期刊声明)。
- 处置建议:在 Competing interests 前加一段:"Acknowledgements. We thank …; Generative AI (large language model) assistance was used for language editing and code drafting; all analyses, interpretations and the final text were verified by the authors."(措辞待你定;若期刊要求具体到工具/用途,可按 disclosure 文件细化)。

### G6. 篇幅口径待官网确认(低–中)
- 实测:Results 3,604 词 + Discussion 2,201 + Online Methods 2,939 = **8,744 词**(另图注 822 词、参考文献 1,272 词)。OUP Bioinformatics 对 Original Paper 有页数/篇幅期望(常见 ~8–10 印刷页),当前 4 主图 + 60 文献的体量可能接近上限。
- 处置:确认官网限制;若超,优先压缩 Online Methods(可下沉 SI)而不动 Results/Discussion 论点。

## C. 建议执行顺序
1. G3 Zenodo 存档(你)→ 回填 DOI。
2. G1 摘要压缩(我出稿 → 你批准)。
3. G2 补 Introduction(我起草 → 你批准)。
4. G4/G5 文案更新(日期、字数自述、AI 声明、Acknowledgements)。
5. 全链重建(4 份 PDF)+ 重生成 SHA256 + 终检(verify 19/19 与 23/23)。

---

## 附录 A. 摘要压缩草稿(205 词,待批准)

**Motivation:** Transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged, and network-state scores have proliferated faster than their mathematical characterization. A score intended for cross-system use should be characterized against explicit null expectations before being advocated as a biomarker.

**Results:** We define NetITH, the von Neumann entropy of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and characterize it in 1,013 cell lines, 11,069 tumour and matched-normal samples, and 31,777 single cells. NetITH passes topology-null and confounding tests, only partially satisfies a scalar-baseline test, and fails a fixed-network transfer test. Its drug-response association — higher NetITH with higher ln(IC50) across all 286 GDSC compounds (264/286 after lineage adjustment; 276 FDR<0.05) — is readout-specific, matches an expression-dispersion baseline in strength (incremental R² 0.0019) and shows no DrugComb enrichment (p=0.75). TCGA survival is directionally protective but inconclusive (HR=0.83, p=0.12); a neoadjuvant cohort shows no association under fixed-network recomputation (OR=0.86, p=0.29); *JUN*-only R² attenuates from 0.28 to 0.126 in tumours. NetITH is a characterized regulatory-graph score, not an intratumoural-heterogeneity biomarker; its transferable contribution is a four-test reporting protocol.

**Availability and implementation:** Code (R and Python): https://github.com/tjogzt/netith; data on Zenodo (DOI in Data Provenance).

**Contact:** zhutao@tjh.tjmu.edu.cn

**Supplementary information:** Supplementary data are available at *Bioinformatics* online.

---

## 更新(2026-11-27,批准后执行)

| 缺口 | 状态 | 落地内容 |
|---|---|---|
| G1 摘要超长 | ✅ 已解决 | 摘要替换为压缩版,**204 词**(五段式结构保留;核心数字全部保留);Cover Letter 自述同步为 204 词 |
| G2 缺 Introduction | ✅ 已解决 | 新增 `## INTRODUCTION`(272 词,3 段:缺口—本文做法—三项预指定问题),Cover Letter "Introduction through Discussion" 口径现已成立 |
| G3 Zenodo DOI | ⏳ 待你操作 | 仍为占位符(manifest + SI 各 1 处);完成 Zenodo 冻结存档后回填 |
| G4 Cover Letter | ✅ 已解决 | 日期 2026-11-27;正文压至 ~500 词;自述摘要 204 词;新增 Generative AI 披露句;tex/pdf/docx 重建 |
| G5 Acknowledgements/AI 声明 | ✅ 已解决 | 正文新增 Acknowledgements 段(含生成式 AI 使用披露与作者责任声明),置于 Competing Interests 前 |
| G6 篇幅上限 | ⏳ 待官网确认 | 未压缩正文;OUP 安装页面被 Cloudflare 拦截,需投稿时确认页数/字数限制 |

重建与验证:legacy MS 25 页 / SI 40 页;journal MS 44 页 / SI 59 页;Cover Letter 2 页;全部 0 缺字。`verify_consistency.py` 23/23、`verify_r_figures.py` 19/19 全过;SHA256 清单已再次重生成。
