# 空间自相关/径向梯度核验记录（更正版）

**日期**: 2026-12-27 | **脚本**: `scripts/05_replications/02_spatial_autocorrelation.py` | **种子**: 49

## 关键更正：原“块内打乱”不是梯度零分布

原脚本 `block_perm_rho()` 将 x、y 各按 10 个分位切成 10×10 空间块，然后在每个块内打乱 NetITH。该操作：

- **保留块均值**，只改变块内 spot 的排列；
- 不能打破 `dist_norm`（到中心距离）与 NetITH 的配对关系（距离是逐 spot 的，不随打乱改变）；
- 因此零分布中心必然接近 observed、SD 很小，所得 empirical p 不是“径向梯度显著性”，不能作为空间校正结果。

原报告的 BRCA 0.726 与 OV 0.001 均由该块内置换产生；两者均从主文、SI-N12、S1 图注与图内标注中**撤下**，不再引用。

## 保留的原始描述量（不依赖错误零分布）

| 队列 | n | Spearman ρ（名义 p） | Moran's I | 备注 |
|---|---:|---|---:|---|
| Visium BRCA | 3,377 | +0.152（8.6×10⁻¹⁹） | 0.975 | 单切片；名义 p 未作空间校正；径向 profile 非单调，最外三 bin n=52, 19, 6；描述性 |
| Visium OV | 4,205 | −0.017（0.285） | 0.998 | 第二癌种探索性观察；非阴性对照；NetITH 范围/边数与 BRCA 不同（4.09–7.70 vs 9.15–9.55；7,081 vs 8,942 edges），不可直接比 |

## 当前稿件的处理

- S1 caption：只保留 ρ、Moran's I、单切片/描述性、profile 非单调与外 bin 小样本；不报任何空间校正 p。
- 主文 line 101：删除 block permutation 结论与“negative control”；OV 改为第二癌种探索性观察。
- SI-N12：删除 block permutation 结论；OV 改为第二癌种探索性观察，注明尺度/边数不可比。
- `spatial_autocorrelation.json`：原始块内置换字段保留用于审计，但增加 `block_permutation_valid=false` 与说明；不得再引用其 p。

## 若未来重做（未执行，等待裁决）

正确零分布必须打破 distance–NetITH 配对并近似保留空间自相关：

1. **块标签/位置置换**：将空间块整体随机重排（或在保持块大小的前提下置换块的 NetITH 标签），而不是块内打乱；或
2. **toroidal shift**：在二维环面上整体平移 NetITH 场后重算 ρ，重复多次。

成本：现有 3,377/4,205 spots、999 次 Spearman 相关，实现与验证约 0.5–1 天；计算本身为分钟级。当前**未重做**，因此空间段只报描述量与 Moran's I，不报梯度 p。若重做，BRCA/OV、主文、SI-N12 与 S1 必须使用同一实现和同一 p 定义。
