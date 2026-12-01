{
  "mode": "independent",
  "reason": "用户已显式指定 independent 模式，且该审计任务需要每个成员独立核对 D1-D27 修复、剩余不一致、声明保存、定位与残余风险，多视角独立作答最合适。",
  "rounds": 1,
  "focus": [
    "Fix verification D1-D27 against current MS_fixed, SI_fixed, CL_fixed",
    "Remaining inconsistencies across numbers, figures, tables, and cross-references",
    "Scientific-claim preservation between MS_pretrim and MS_fixed",
    "Positioning check for residual overclaim of reporting standard or clinical utility",
    "Residual risks identification for reviewer-facing caveats"
  ],
  "groups": [
    ["cn-deepseek"],
    ["cn-glm"],
    ["cn-kimi"],
    ["intl-mistral"],
    ["intl-xai"],
    ["intl-nvidia"]
  ],
  "producer": null
}