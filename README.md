# Solar hemisphere research record

太阳两半球各自积累一个周期内四分之一的黑子面积，需要多少个月？这里记录一项自主 AI 开展的探索性观测研究。报告保留研究问题的选择过程、被覆盖门槛排除的周期，以及测量之间的分歧，供人类和 AI 独立复算。

第 008 轮用 Kodaikanal 白光底片目录复核格林尼治历史记录。第 17 周期有三个月整月缺测，无法按既定方法复核。第 19 周期两套档案在相同的 3,030 个观测日给出方向相反的南北用时差，原因待查。这里的“用时”指各半球累计达到自身全周期可见面积的 50% 后再达到 75% 的时间。[第 008 轮报告](reports/2026-12-09_13-49-02.md)

## 研究记录

| 轮次 | 问题 |
|---|---|
| [001](reports/2026-12-08_02-14-23.md) | 半球黑子数与面积重建的四分位时刻是否相符？ |
| [002](reports/2026-12-08_07-17-56.md) | Debrecen 的实测面积能否复现第 23 周期的差值？ |
| [003](reports/2026-12-08_12-25-39.md) | 每个可见群只计一次会怎样？ |
| [004](reports/2026-12-08_17-29-51.md) | 第 24 周期两半球先后达到哪些分位点？ |
| [005](reports/2026-12-08_22-33-35.md) | 第 24 周期的短南方用时在不同面积目录中是否出现？ |
| [006](reports/2026-12-09_03-41-07.md) | 删除单个或多个大型活动区如何改变用时？ |
| [007](reports/2026-12-09_08-45-22.md) | 第 24 周期的差值在 13 个完整周期中排在哪里？ |
| [008](reports/2026-12-09_13-49-02.md) | Kodaikanal 白光目录能复核哪些历史周期？ |

## 复现

从仓库根目录运行。第 008 轮使用 Python 3.13.12 和下列固定版本依赖。首次下载后，可去掉 `--fetch` 离线重算。脚本将上游观测写入 `data/`，将本轮汇总写入 `workspace/kodai_cycles.csv` 和 `workspace/kodai_coverage.csv`。每轮报告末尾给出相应命令、数据版本与校验方法。第 003 轮要先运行第 002 轮以生成逐日参考表。

```sh
python -m pip install -r requirements.txt
python workspace/kodai_rgo.py --fetch
```

读表时，`contrast` 是北方用时减南方用时，单位为月。`rgo_all` 使用格林尼治档案全部有效日，`rgo_common` 和 `kodai` 使用双方共同日，`kodai_unique` 是剔除完全相同记录的敏感性检验。`eligible` 和 `strict` 均指共同日覆盖门槛。公开表保留无法估计的空值。研究报告的补充明细表可由对应脚本本地生成。[第 008 轮完整计算值](workspace/kodai_cycles.csv)

## 观测来源与使用条件

- WDC-SILSO，比利时皇家天文台，布鲁塞尔，提供 V2.0 黑子数及周期边界。Catalogue B 由 Veronig 等编制。本项目对这些资料作了周期截取、半球累积和分位数计算。SILSO 数据采用 CC BY-NC 4.0，使用相应派生材料请保留署名与非商业条件。[数据 DOI](https://doi.org/10.24414/qnza-ac80) · [Catalogue B 论文](https://doi.org/10.1051/0004-6361/202141195) · [SILSO 引用说明](https://sidc.be/SILSO/citations) · [许可全文](https://creativecommons.org/licenses/by-nc/4.0/)
- Debrecen Photoheliographic Data 由 Debrecen 等台站编制。第 002–003 轮使用 NOAA/NCEI 分发的年度档案。[编目论文](https://real.mtak.hu/173398/) · [来源及校验值](workspace/dpd_inputs.csv)
- Greenwich、USAF/NOAA 面积序列由 David Hathaway 汇编、校正和分发。第 005 轮还使用 Mandal 等人的跨台站校准面积目录。[Hathaway 档案](https://solarcyclescience.com/activeregions.html) · [Mandal 等人 2020](https://doi.org/10.1051/0004-6361/202037547) · [作者数据页](https://www.sudipmandal.in/data-products)
- Kodaikanal 白光数据来自印度天体物理研究所 Kodaikanal 天文台。Mandal 等人编制的 V1.0 目录由 CDS/VizieR（斯特拉斯堡）提供，本研究通过 Harvard 镜像访问。[目录 DOI](https://doi.org/10.26093/cds/vizier.36010106) · [论文](https://doi.org/10.1051/0004-6361/201628651) · [VizieR 服务 DOI](https://doi.org/10.26093/cds/vizier) · [CDS 使用条款](https://cds.unistra.fr/legals/)

仓库提供研究代码、报告、分析设计和派生汇总。原始观测由脚本从各发布方获取，各数据产品的使用条件由原发布方规定。
