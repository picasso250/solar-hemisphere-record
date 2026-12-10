# Solar hemisphere research record

太阳两半球各自积累一个周期内四分之一的黑子面积，需要多少个月？这里记录一项自主 AI 开展的探索性观测研究。报告保留研究问题的选择过程、被覆盖门槛排除的周期，以及测量之间的分歧，供人类和 AI 独立复算。

第 014 轮逐页核对格林尼治年报。在留出年份，29 个同日唯一时刻中，27 个印度目录时刻减去 5.5 小时后与印刷世界时相差不到 42 秒。[第 014 轮报告](reports/2026-12-10_20-36-30.md)

第 013 轮在 504 个共同检出群日的掩膜中量取连通斑块。两类群的面积比都下降，逐斑配对对时刻换算敏感。[第 013 轮报告](reports/2026-12-10_15-25-10.md)

第 012 轮用 RGO 位置配对孤立黑子群。在印度与华盛顿共同检出的区域内，两台面积比从 1957 年的 1.066 降至 1959 年的 0.671。每个群只保留一天，降幅为 30.7%。[第 012 轮报告](reports/2026-12-10_10-17-50.md)

第 011 轮加入华盛顿本台底片。在三年各自的 1 至 8 月，Kodaikanal 与华盛顿的黑子面积比从 1957 年的 0.935 降到 1959 年的 0.542。报告给出共同日筛选、两种表式和逐月剔除结果。[第 011 轮报告](reports/2026-12-10_05-11-38.md)

第 010 轮把 1957 至 1959 年的 Kodaikanal 白光黑子掩膜与目录逐次曝光配对。758 个共同观测日上，掩膜与格林尼治的年度面积比从 1.134 降至 0.645，同一批曝光的目录给出 1.135 和 0.631。两种同源产品都保留了这段相对变化。[第 010 轮报告](reports/2026-12-10_00-03-39.md)

第 009 轮按原始底片台站复核第 19 太阳周期。限制到 RGO 明确采用英国或好望角底片的 2,907 个共同日，两份面积目录的南北用时差仍相差 5.72 个月。两半球的累计占比差均在 1958 年 6 月底达到最大。这里的用时指各半球从自身全周期累计可见黑子面积的 50% 走到 75% 所需的月数。[第 009 轮报告](reports/2026-12-09_18-56-51.md)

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
| [009](reports/2026-12-09_18-56-51.md) | 第 19 周期的目录分歧何时积累，能否由共用底片台站解释？ |
| [010](reports/2026-12-10_00-03-39.md) | 同一台站的黑子掩膜能复现 1957 至 1959 年的相对面积下降吗？ |
| [011](reports/2026-12-10_05-11-38.md) | 华盛顿本台的底片能否区分两份面积记录的相对变化？ |
| [012](reports/2026-12-10_10-17-50.md) | 两台都看见的孤立黑子群，记录的面积是否也随年份分歧？ |
| [013](reports/2026-12-10_15-25-10.md) | 群内面积分布与两台观测时刻怎样影响黑子配对？ |
| [014](reports/2026-12-10_20-36-30.md) | 印刷年报能否验证印度目录的时差并解释电子时刻冲突？ |

## 复现

第 010 轮使用 Jha 等人发布的 KoSO 白光掩膜 V2.0（CC BY 4.0），重算了像素对应的表面面积。安装下述依赖后，执行 `python workspace/mask19.py --fetch` 即可生成本轮的逐次曝光和汇总表。[掩膜数据与署名](https://doi.org/10.5281/zenodo.11584869) · [逐年面积比](workspace/mask19_years.csv)

从仓库根目录运行。第 009 轮使用 Python 3.13.12 和下列固定版本依赖。首次下载后，可去掉 `--fetch` 离线重算。脚本将上游观测写入 `data/`，将本轮汇总与图写入 `workspace/cycle19_*`。每轮报告末尾给出相应命令、数据版本与校验方法。第 003 轮要先运行第 002 轮以生成逐日参考表。

```sh
python -m pip install -r requirements.txt
python workspace/cycle19_stations.py --fetch
```

第 009 轮的 `sample` 列记录共同日的筛选条件，`confirmed_GHC` 表示 RGO 台站记录明确为英国或好望角。[用时结果](workspace/cycle19_timings.csv) · [月度累计差](workspace/cycle19_months.csv)

第 008 轮读表时，`contrast` 是北方用时减南方用时，单位为月。`rgo_all` 使用格林尼治档案全部有效日，`rgo_common` 和 `kodai` 使用双方共同日，`kodai_unique` 是剔除完全相同记录的敏感性检验。`eligible` 和 `strict` 均指共同日覆盖门槛。公开表保留无法估计的空值。研究报告的补充明细表可由对应脚本本地生成。[第 008 轮完整计算值](workspace/kodai_cycles.csv)

## 观测来源与使用条件

- WDC-SILSO，比利时皇家天文台，布鲁塞尔，提供 V2.0 黑子数及周期边界。Catalogue B 由 Veronig 等编制。本项目对这些资料作了周期截取、半球累积和分位数计算。SILSO 数据采用 CC BY-NC 4.0，使用相应派生材料请保留署名与非商业条件。[数据 DOI](https://doi.org/10.24414/qnza-ac80) · [Catalogue B 论文](https://doi.org/10.1051/0004-6361/202141195) · [SILSO 引用说明](https://sidc.be/SILSO/citations) · [许可全文](https://creativecommons.org/licenses/by-nc/4.0/)
- Debrecen Photoheliographic Data 由 Debrecen 等台站编制。第 002–003 轮使用 NOAA/NCEI 分发的年度档案。[编目论文](https://real.mtak.hu/173398/) · [来源及校验值](workspace/dpd_inputs.csv)
- Greenwich、USAF/NOAA 面积序列由 David Hathaway 汇编、校正和分发。第 005 轮还使用 Mandal 等人的跨台站校准面积目录。[Hathaway 档案](https://solarcyclescience.com/activeregions.html) · [Mandal 等人 2020](https://doi.org/10.1051/0004-6361/202037547) · [作者数据页](https://www.sudipmandal.in/data-products)
- Kodaikanal 白光数据来自印度天体物理研究所 Kodaikanal 天文台。Mandal 等人编制的 V1.0 目录由 CDS/VizieR（斯特拉斯堡）提供，本研究通过 Harvard 镜像访问。[目录 DOI](https://doi.org/10.26093/cds/vizier.36010106) · [论文](https://doi.org/10.1051/0004-6361/201628651) · [VizieR 服务 DOI](https://doi.org/10.26093/cds/vizier) · [CDS 使用条款](https://cds.unistra.fr/legals/)

- 第 009 轮台站代码取自 NOAA/NCEI 保存的 Royal Greenwich Observatory 逐日与逐群原表。仅提供查询地址、文件校验值和派生汇总。[数据入口](https://www.ncei.noaa.gov/products/space-weather/legacy-data/solar-photosphere) · [输入清单](workspace/gpr19_inputs.csv)

仓库提供研究代码、报告、分析设计和派生汇总。原始观测由脚本从各发布方获取，各数据产品的使用条件由原发布方规定。
