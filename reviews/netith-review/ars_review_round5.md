# ARS 模拟同行评审 · NetITH 课题（round-5 后全文版）

日期:2026-09-10 · 框架:academic-research-suite (upstream: Imbad0202/academic-research-skills-codex)
角色:PI / Reviewer 1(方法学) / Reviewer 2(统计) / Reviewer 3(主张-证据) / Editor(desk 屏) / Writing Coach
前序:manuscript-review-protocol 机械审计(L1/L2/G4/G7 已过,发现 P1×2 见 post_round5_manuscript_audit.md)
状态:报告待作者批准,未做任何修改。

## Reviewer 1 — 方法学

**总体**:设计罕见地自律——参考队列归一化显式声明、Laplacian 选择带实证依据(CV 0.019 vs 0.039、药敏 ρ −0.13 vs +0.23)、符号/拓扑/幅度三层 null 分解、GSE25066 固定网络重算主动推翻自己的旧结论。这是方法学审稿人想看到的。

1. [中度 R1-1] 药间相关性(中位 |ρ|=0.43,≈19 有效检验)目前只是定性注释(L51),而摘要与全文以"276 FDR<0.05"为主要口径。建议:在 FDR 声明处加一句"≈19 effective tests 校正下方向一致性不变,显著性统计以 FDR 为准且如实标注有效检验数"——否则必有审稿人追问多重检验口径。
2. [轻度 R1-2] 图 3g 的 6 指标 ITH 基准(Supplementary Table 13,5000 基因集)与 SI-N20 普查(800 基因集)是两个不同面板、不同基因集的 Shannon/MAD 定义。建议 Discussion 一句话说明两者关系("Fig. 3g benchmarks against Table 13's panel; SI-N20 calibrates the protocol on an independent 800-gene panel"),防"两套基准"疑问。
3. [轻度 R1-3] 单细胞头条(d=0.69)用的是 NetITH_E(Shannon 直方)构造,非 bulk 的 vN 熵;正文披露了,但摘要只写"31,777 single cells"未提构造切换。建议摘要或该节首句加"(Shannon-entropy formulation, SI-N15)"限定。

## Reviewer 2 — 统计学

**总体**:统计诚实度高于本领域常见水平——置换 p 分辨率(1/51)显式标注、Bonferroni 五重校正后的 p=0.086 如实披露、ΔR²=0.003 不回避、CI 与 p 同口径。

1. [轻度 R2-1] GSE25066 OR CI [0.64,1.14] 宽度 ~2 倍;Shannon 在该队列显著(p=0.007)而 NetITH 不显著,现以"功效不足"口头解释。建议补一句话级功效陈述(如"80% power to detect OR≥1.8 per SD at n=306"),把定性论证变成定量。
2. [确认通过 R2-2] 普查 activity 的 regulon-shuffle null(range −0.234..−0.166, emp p=0.333)设计正确且与 SR/DNE 的重连 null 有明确的类型区分声明。
3. [确认通过 R2-3] d=0.69 的 bootstrap CI 0.37–0.87 与 pooled-SD 定义、Bonferroni 校正均已显式;无过度声称。

## Reviewer 3 — 主张 vs 证据

1. **[重要 R3-1] 图 3g 主张与普查数字的张力**:"NetITH shows the most FDR-significant drug associations (276/286)"(L62)是相对 Table 13 面板的主张(内部成立);但 SI-N20 普查中 MAD-800 达 277 FDR、CytoTRACE 276——读者对照两处会认为主张被削弱。建议 Discussion 在 Fig. 3g 主张处加限定从句"(within the Table 13 benchmark panel; the census's MAD-800 baseline reaches 277 FDR calls — raw strength is not NetITH's differentiator, the construct-level tests are)"。这是本轮最重要的一处主张-证据对齐。
2. [轻度 R3-2] 引言"activity aggregates point in the opposite direction (median ρ=−0.10 vs +0.23; SI-N16)"与 SI-N16 实测"−0.11 to −0.19(9–11/286)"——−0.10 与 −0.11 口径不一。统一为区间表述或对齐单值。
3. [确认通过 R3-3] 摘要"characterized network-state descriptor, not a biomarker"与全文负结果口径完全一致;无过度声称词(uniquely/only/first 全文未滥用)。
4. [确认通过 R3-4] 普查的"读出普适性"结论与其 7 描述子数据表逐位一致(L2 审计 28/28)。

## PI — 战略与新颖性

- 新颖性定位成立但重心应更明确:**真正的 moat 是"被校准的四测协议"(SI-N20 的 7 描述子面板),不是 NetITH 本身**——NetITH 是协议的实例。摘要已收尾于 protocol,但标题仍以 NetITH 领衔,与"protocol 为普适贡献"的战略略有错位。可选建议:cover letter 将四测协议校准列为第一卖点。
- 扩展路径(不计入本轮修改):协议可作为后续独立文章("a calibrated reporting protocol for network-state descriptors")的骨架——与 BiB 的方法/基准文体高度匹配。

## Editor — desk 屏

- **裁决:送审(strong send-to-review)**。Bioinformatics 体裁强对口;desk-reject 风险点(novelty 边界、非最强关联)已被 round-5 的 Discussion 重构预消化。GSE25066 阴性 + 普查双刃剑均已主动披露而非回避——编辑最看重的"作者知道自己缺什么"具备。
- 提示:HTML 注释(ED 首次引用顺序)保留即可,编辑阶段处理。

## Writing Coach — 结构与叙事

1. [中度 WC-1] L111 four-test 段现在 ~230 词且含多层嵌套括号,round-5 增量加重了密度。建议拆两段:(a) 四测定义与 NetITH 成绩;(b) 普查校准与两条降温结论。
2. [轻度 WC-2] "has now been calibrated" 的 now 会随时间失效,改 timeless 表述("the protocol's discriminative power is calibrated against a six-descriptor panel")。
3. **[轻度 WC-3] SI-M3 末句"the earlier manuscript description has been corrected accordingly"是元叙述**——发表于 SI 里不应自我引用"早前版本描述错误"。建议删除该句(审计轨迹已在 conversion_record/REVISION_CHECKLIST,不丢)。

## 汇总发现清单

| ID | 级别 | 位置 | 问题 | 建议动作 |
|---|---|---|---|---|
| R3-1 | P1 | L62 Fig.3g 主张 | "most FDR-significant"与普查 MAD-800 277 FDR 的对照张力 | 加限定从句对齐 |
| WC-1 | P1 | L111 | four-test 段过长过密 | 拆两段 |
| WC-3 | P1 | SI-M3 末句 | 元叙述"earlier description corrected" | 删除该句 |
| R1-1 | P2 | L51/摘要 | 有效检验数(~19)未随 FDR 声明显式化 | 补一句 |
| R2-1 | P2 | Discussion | GSE25066 功效仅口头论证 | 补功效陈述 |
| R3-2 | P2 | 引言 L27 | −0.10 vs SI-N16 −0.11 口径 | 统一 |
| R1-2 | P2 | Discussion | 两套基准面板关系未说明 | 一句话 |
| R1-3 | P2 | 摘要/单细胞节 | NetITH_E 构造切换未在摘要标注 | 加限定 |

与机械审计合并后的完整待修清单:见 post_round5_manuscript_audit.md(P1×2:封面信 5→6 图、SI_MAPPING_TABLE 24→26)+ 本报告 P1×3 / P2×5。

## 编辑决定信(模拟)

**Decision: Minor Revision (pre-submission)**。方法学与统计层面无实质缺陷;3 项 P1 均为文本级对齐(主张限定、段落拆分、删除元叙述),不影响任何数字。修复后建议直接投稿。
