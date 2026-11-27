# DirectLiNGAM sensitivity (same nine variables, n=572)

- DirectLiNGAM edges: 23; PC-skeleton edges: 15
- Undirected overlap: 15; directed overlap: 6
- AP-1-family sources: DirectLiNGAM 10 vs PC 10
- Causal order: ATF3 → STAT3 → FOSL1 → JUN → FOS → Proliferation → JUNB → NetITH → DrugSensitivity
- Key AP-1 pairs present (undirected): {'FOS|JUN': True, 'FOSL1|JUN': True, 'ATF3|JUN': True, 'JUN|STAT3': True}

| from | to | coef |
|---|---|---|
| JUN | FOSL1 | +0.330 |
| JUN | ATF3 | +0.291 |
| JUN | STAT3 | +0.137 |
| FOS | JUN | +0.159 |
| FOS | ATF3 | +0.294 |
| FOS | STAT3 | +0.136 |
| JUNB | FOS | +0.482 |
| JUNB | ATF3 | +0.220 |
| JUNB | STAT3 | +0.170 |
| JUNB | Proliferation | -0.096 |
| STAT3 | ATF3 | +0.169 |
| NetITH | JUN | +0.132 |
| NetITH | JUNB | -0.142 |
| NetITH | ATF3 | -0.213 |
| NetITH | STAT3 | +0.172 |
| NetITH | Proliferation | -0.112 |
| Proliferation | JUN | -0.187 |
| Proliferation | ATF3 | -0.259 |
| DrugSensitivity | JUN | +0.200 |
| DrugSensitivity | FOS | +0.160 |
| DrugSensitivity | JUNB | -0.209 |
| DrugSensitivity | FOSL1 | +0.231 |
| DrugSensitivity | NetITH | +0.207 |
