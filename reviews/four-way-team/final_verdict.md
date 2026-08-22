# 四方团队评审 · 组长裁决(final_verdict)

**课题**: NetITH(修复后终态)| **日期**: 2026-08-23
**成员**: lead(DeepSeek v4-pro)/ claude(GLM-5.2)/ codex(Qwen3.6-27B)/ gemini(MiniMax-M2.5)
**辩论**: 3 轮,第 3 轮全员【是否一致】= 是(converged)

## 一、共识点(全员一致,裁决采纳)

1. **NCS 与 NC 均不适合当前证据**:三处独立硬验证全面失败——PRISM 1,482 药 **0 FDR**(可迁移性被直接证伪)、TCGA 26 癌种 meta HR=0.827 p=0.121(无独立预后)、DrugComb p=0.75(无富集);加上 focused-MAD 基线 0.274 > NetITH 0.232(谱熵未提供超出标量基线的信息增益)。负结果叙事在 NCS 高 IF 定位下无适配空间,且非叙事重构可补救(「边界界定」≠「效度不足」)。
2. **最致命缺陷**:① 基线未胜(0.232 vs 0.274,网络贡献只剩方向一致性);② PRISM 0/1,482 与 GDSC 276 的尖锐矛盾暗示平台特异混杂;③ Test4(固定网络转移)不过,削弱 "partly transferable" 标题。
3. **投稿前必做两项前置分析**(从「扩展方向」提升为 gatekeeper):
   - **符号置换 null benchmark**:在符号置换/度保持 null 下对比 NetITH vs SR/SCENT 的信息增益——决定谱熵新颖性是否成立;
   - **PRISM 失败根因诊断**:药物谱差异/细胞系覆盖/构造伪影三因归因——解释跨平台不一致的机制。
   - 两项结果决定期刊档次(Briefings vs Bioinformatics);若前置阴性,协议充其量是 Discussion 反思。
4. **单细胞 d=0.69 p=0.017 是唯一有统计显著性的正向信号**:须先通过多重校正(组间结局定义经 curators 调和、构造敏感 d=0.22 p=0.37),再在更大队列(scRNA-seq atlas)验证;若稳健,可聚焦「TF 网络熵刻画肿瘤微环境异质性」的差异化方向。
5. **四步协议是实质方法学贡献,但不能独立支撑投稿**:自身不过 Test4,其示范价值是「暴露局限」;须诚实讨论协议判别力问题。

## 二、分歧点与裁决

| 分歧 | 各方 | 组长裁决 |
|---|---|---|
| 期刊首选 | claude/gemini/lead: Briefings in Bioinformatics;codex: Bioinformatics(MAR 栏目、无 APC、负结果友好) | **采纳 Briefings 为条件性首选,裁决吸收 codex 的两项修正**:① 前置分析必须写入 Results(而非仅投稿 gatekeeper),把负结果转化为「方法学诊断」;② Bioinformatics 作为确定兜底(无 APC、MAR 栏目明确接受「工具+有限验证」)。若符号置换 null 显示 NetITH 不优于 SR/SCENT,直接降级 Bioinformatics |
| 扩展方向重心 | codex: PRISM 根因分析 > DepMap 预注册重复;lead: DepMap/CMap 独立扰动重复 | **采纳 codex**:PRISM 根因分析(可解释跨平台矛盾的机制诊断)比重复阴性更有发表价值;单细胞验证作为第二优先 |
| 标题 | lead: 建议限定 construct-dependent | **部分采纳**:保留 "context-dependent, partly transferable"(已比 poorly 准确),但在摘要/正文显式限定「构造依赖」——Test4 不过的实质是 construct-dependent,非平台转移意义上的 transferable |

## 三、最终结论(组长裁决)

**结论**: 四方一致判定——**当前证据不支持 NCS/NC;首选 Briefings in Bioinformatics(条件性),Bioinformatics 为兜底;投稿前必须完成符号置换 null benchmark 与 PRISM 失败根因诊断两项分析,并将它们写入 Results**;扩展研究重心 = 单细胞信号验证 + PRISM 根因机制诊断;标题维持现有措辞但正文强化构造依赖限定。

**裁决依据**: 模型主张服从产物核实——四方的判断均基于已修复的可复现数字(276/0.232/0.274/0.827/0.855/0.126/0.75),其中基线未胜与 PRISM 0 FDR 是决定性的两处;期刊档次判断按「科学适配 > 成本」原则,APC 仅作次要因素。

## 四、待办(裁决输出)

1. 【前置·必做】符号置换 null benchmark(NetITH vs SR/SCENT 信息增益)
2. 【前置·必做】PRISM 失败根因诊断(写入 Results)
3. 【扩展】单细胞 d=0.69 多重校正 + 大队列验证(唯一正向信号)
4. 【文本】摘要/正文补「构造依赖」限定(Test4 的实质)
5. 【期刊】Briefings(条件)→ Bioinformatics(兜底);enquiry 目标同步调整
