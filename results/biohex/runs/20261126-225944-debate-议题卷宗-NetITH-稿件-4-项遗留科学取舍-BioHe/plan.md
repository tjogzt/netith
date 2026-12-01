# Leader plan

```json
{
  "mode": "debate",
  "reason": "用户显式指定debate模式，且四项遗留科学取舍涉及统计口径、因果推断方法学等争议，需多轮交叉质证以达成稳健裁决。",
  "rounds": 3,
  "focus": [
    "Fig3H面板口径：表达层 vs 匹配定义的数据可得性与审稿风险",
    "EDFig4B CI标注：比例尺度置信区间的统计正确性及最小修正",
    "SI-N16措辞：~40倍与~2倍并存是否构成正文矛盾",
    "EDFig1/SI-N2表型节点：评分变量进入因果发现SEM的方法学合法性及对AP-1结论的影响"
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
  "raw_plan": "{\n  \"mode\": \"debate\",\n  \"reason\": \"用户显式指定debate模式，且四项遗留科学取舍涉及统计口径、因果推断方法学等争议，需多轮交叉质证以达成稳健裁决。\",\n  \"rounds\": 3,\n  \"focus\": [\n    \"Fig3H面板口径：表达层 vs 匹配定义的数据可得性与审稿风险\",\n    \"EDFig4B CI标注：比例尺度置信区间的统计正确性及最小修正\",\n    \"SI-N16措辞：~40倍与~2倍并存是否构成正文矛盾\",\n    \"EDFig1/SI-N2表型节点：评分变量进入因果发现SEM的方法学合法性及对AP-1结论的影响\"\n  ],\n  \"groups\": [\n    [\"cn-deepseek\", \"cn-glm\", \"intl-mistral\"],\n    [\"cn-kimi\", \"intl-xai\", \"intl-nemotron\"]\n  ],\n  \"producer\": null\n}",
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
