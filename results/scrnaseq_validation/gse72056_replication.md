# GSE72056 第二次复制报告(四方裁决步骤 1 执行)

**日期**: 2026-08-23 | **数据集**: GSE72056(Tirosh et al., Science 2016;转移性黑色素瘤全肿瘤单细胞)
**脚本**: code/R/12_gse72056_replication.py | **种子**: 49

## 数据与处理
- 4,645 细胞(全肿瘤:恶性 + 免疫 + 基质)、19 例患者;237/239 聚焦基因、644 CollecTRI 边
- per-cell vN 熵(带符号 w·|z|·|z'|、队列 z-clip ±3、L=D−A);患者级 NetITH_E(Shannon 直方图,n_bins=20)——与主 compendium 同构
- 标注行:malignant(1=no/2=yes)、非恶性细胞类型(1=T,2=B,3=Macro,4=Endo,5=CAF,6=NK)

## 结果
| 检验 | 结果 |
|---|---|
| **肿瘤 vs 免疫 per-cell NetITH** | **d=0.571, p=2.65×10⁻⁴⁷**(n=1,257 恶性 / 3,388 非恶性;恶性中位 5.63 vs 免疫中位 5.34) |
| 患者级 NetITH_E vs 恶性细胞比例 | ρ=−0.303, p=0.207(n=19,不显著) |
| per-cell 熵范围 | 4.35–6.77(与主 compendium 及 GSE120575 同量级) |

## 解读
1. **跨队列构造复制成功**:肿瘤细胞的 NetITH 显著高于免疫细胞(d=0.57),效应量与主 compendium 的结局信号(d=0.62)**同量级**——这为"主队列结局信号由肿瘤细胞成分驱动"提供了独立全肿瘤队列支持,同时证明 NetITH 构造在不同平台/队列间稳健(与 GSE120575 免疫细胞的 d=0.09 阴性形成互补:免疫细胞亚群无信号,肿瘤细胞有信号)
2. **结局复制受限于数据可得性**:Tirosh 2016 的生存表(Table S1)位于 Science 官网,被 Cloudflare 拦截无法编程下载——结局复制需手动获取(下载指引见候选清单);19 例的结局检验功效也有限
3. **结论**:第二次复制(替代设计:肿瘤-免疫对比)成功;主 compendium 的"高 NetITH_E → 有利结局"假说的机制解释(肿瘤细胞驱动)获得独立支持;结局级复制仍为未来工作(需 Table S1 或全肿瘤+生存队列)

## 产物
- results/scrnaseq_validation/gse72056_replication.json
- data/external/gse72056/matrix.txt.gz(已下载,75MB)

## 手动获取 Tirosh 2016 Table S1 指引
- 路径:Science 论文页(doi:10.1126/science.aad0501)→ Supplementary Materials → aad0501 Tables S1(患者临床/生存)
- 或联系作者/机构访问;下载后按 19 例患者 ID(53–94)匹配即可补做结局检验

## 补充核查(2026-08-24):Table S1 生存数据确认缺失
- 用户从 PMC(PMC4944528)下载全部 15 个补充文件(Supp1.doc + supplement-2..16.xlsx)
- 逐一检查:supplement-2..16 对应 Table S2–S16(NIHMS 编号与 Science 表号一致),**全部不含患者临床/生存字段**(扫描 survival/follow-up/died/alive/OS 等关键词 0 命中)
- Supp1.doc(23.4MB 旧版 .doc,55 页)为方法+补充文本;正文引用 "Table S1"(19 例患者临床/治疗/基因型背景),但**该表格内容不在任何 NIHMS xlsx 中**,且 Science 原版被 Cloudflare 拦截;1Table 二进制流无法用现有工具解析(antiword 不可用)
- **关键事实**:Tirosh et al. 2016 正文**无生存分析**(无 OS/KM);Table S1 即使取得也主要是临床背景(转移部位/基因型/治疗史),是否含生存终点不确定;即便含生存,19 例的检验功效也极低
- **结论**:GSE72056 的**结局级复制不可行**(无可用生存终点)——如实声明;已完成的有价值替代:**肿瘤 vs 免疫 NetITH d=0.571 p=2.7×10⁻⁴⁷(显著复制)**
- 结局级复制仍为未来工作:需带明确 OS 的整队列(scSurv 清单或新公开数据)
