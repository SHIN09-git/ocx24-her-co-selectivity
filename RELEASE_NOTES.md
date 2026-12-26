> **[仓库版 v1.0.1](https://github.com/SHIN09-git/ocx24-her-co-selectivity/releases/tag/v1.0.1) · 仅变更许可**　[列明的自有原创部分](LICENSING.md)采用 [MITNC-1.1](LICENSE)。此前的授权和研究结果均不变。

# v1.0.0 — OCx24 HER 前测增量检验

发布日期：2026-10-22。作者：JIN HANZHE。

首个正式版本保存了 HER 前测对 CO 选择性预测的分组增量检验。固定 OCx24 数据与模型范围内，加入 HER 没有带来稳定收益：开发集主比较的制备组等权 MAE 从 **13.76** 变为 **13.80** 个百分点，原始预留评价从 **11.26** 变为 **12.33** 个百分点。

本版本包含中文完整报告与英文概要、固定版本上游数据、原始冻结证据和保存预测、数据字典、署名及 AI 使用披露、MIT / CC BY 4.0 分范围许可、引用信息、快速核查及完整重训入口。

本地完整复算已比较 **130 份 CSV / JSON、95,415 个数值**，最大数值差为 **0**；**79 项**分析检查通过。标准库来源核查覆盖 441 个有效配对，并独立复算 23 项保存统计。详细范围见 [VALIDATION.md](VALIDATION.md)，线上运行证据列在 [GitHub 版本页面](https://github.com/SHIN09-git/ocx24-her-co-selectivity/releases/tag/v1.0.0)。

附件：完整源代码包、中文 HTML 报告、SHA256 校验和。进入解压目录后，运行 `python reproduce.py` 可进行标准库核查；安装 `requirements.txt` 后运行 `python reproduce.py --full` 可完整复算。

该结论限定于当前数据、输入与模型，不证明 HER 在其他条件下无用。原方案为本地冻结，未公开预注册；此次复算重放既有分析，不构成新盲测、湿实验或独立同行评审。

