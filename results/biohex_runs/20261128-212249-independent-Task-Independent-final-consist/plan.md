# Leader plan

```json
{
  "mode": "independent",
  "reason": "用户显式指定 independent 模式，且最终审计需多方独立视角交叉验证，无需多轮质证。",
  "rounds": 1,
  "focus": [
    "数值与声明的保留情况（对比 MS_pretrim 与 MS_current）",
    "缺陷列表 A1-A21 的修复验证",
    "跨文件一致性（摘要、正文、SI、CL 的 OR/HR/CI、样本数、基因数、百分比等）",
    "定位一致性（是否仍存在“报告标准” overclaim）",
    "压缩过程中可能被弱化的科学限定语"
  ],
  "groups": [
    [
      "cn-deepseek",
      "cn-kimi",
      "intl-xai"
    ],
    [
      "cn-glm",
      "intl-mistral",
      "intl-nvidia"
    ]
  ],
  "producer": null,
  "source": "leader",
  "raw_plan": "{\n  \"mode\": \"independent\",\n  \"reason\": \"用户显式指定 independent 模式，且最终审计需多方独立视角交叉验证，无需多轮质证。\",\n  \"rounds\": 1,\n  \"focus\": [\n    \"数值与声明的保留情况（对比 MS_pretrim 与 MS_current）\",\n    \"缺陷列表 A1-A21 的修复验证\",\n    \"跨文件一致性（摘要、正文、SI、CL 的 OR/HR/CI、样本数、基因数、百分比等）\",\n    \"定位一致性（是否仍存在“报告标准” overclaim）\",\n    \"压缩过程中可能被弱化的科学限定语\"\n  ],\n  \"groups\": [],\n  \"producer\": null\n}",
  "effort": {
    "cn-deepseek": "max",
    "cn-glm": "max",
    "cn-kimi": "max",
    "intl-mistral": "max",
    "intl-xai": "max",
    "intl-nvidia": "max"
  },
  "round_effort": {}
}
```
