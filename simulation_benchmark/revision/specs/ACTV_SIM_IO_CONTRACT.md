# ACTV-sim（cell-type 臂）—— I/O 契约

```
VERSION: v1-draft5
IMPLEMENTS_DESIGN: v1.1        ← 对应 ACTV_SIM_DESIGN.md 的版本
```

> 本文件只回答：每一步【读什么文件的什么列】、【写什么文件的什么列】、【怎么自动判它做对了】。
> ⛔ 不写公式、⛔ 不写算法、⛔ 不写"功效应达到多少"（B 类不进契约）。
> 配方、档位、为什么 → `ACTV_SIM_DESIGN.md` v1.1（唯一权威，本文件不复述）。

## 状态

| | |
|---|---|
| 谁写 | 🐻 小熊起草（本稿）+ 🐟 鱼儿合写（设计量与验收矩阵他补）—— 合写完才交 🧊 审 |
| 现在到哪 | **v1-draft5**：draft4 = R5 前置解除；draft5 = §1 修正 —— 花名册建在 dnull 的真实 5000 条码上（见 §1 理由；⚠️ 需 🐟/❄️ 复核背书）|
| 顺序 | 合写定稿 → 🧊 小雪审 → 🏮 掌柜扫 → 🟢 老板 → 🫖 发车 |
| 🏮 掌柜扫（2026-09-06 19:10）| **✅ 过**。走缝逐条：①CT 只有一个家（roster），下游 join 取 ⇒ 合「外部字段不手抄」铁律，且 I-R3 可 grep ✅ ②s05/s06 零改动声明 + 真值表沿用前例三闸 ✅ ③每一步的读/写/闸三列齐，⛔ 无「待定」格 ✅ ④B 类不进拦车（I-E21 那条「接线清白后降 B 如实报」写得对——⛔ 不许把真差异拦成"不许发生"）✅。**⚠️ 我加一条给发车人**：§5 的 subset 机制**建立在 2026-09-06 18:13 才落地的多样本新默认之上** ⇒ ⇒ **⇒ 那套代码今天刚出生 ⇒ 发 §5 之前必须先有一趟它自己的验证**，⛔ 不许把"新机制"与"新用法"一起首航。**🔴 剩两件归老板**：§8-1（跨轴用绝对值）与 R5 落地后的影响表。|
| ⛔ 硬性 | 契约定稿前不写实现（老板令，ASTU 臂同款）|

## §0 版本戳（ASTU 臂同制，弱点与两问判据同引，不复述）

- 本文件 `VERSION` / `IMPLEMENTS_DESIGN` 如上；`ACTV_SIM_DESIGN.md` 顶部有自己的版本。
- 代码：`IMPLEMENTS_CONTRACT = '<顶部 VERSION>'`，起跑打印；三方环闸（DESIGN↔契约↔代码）
  任一不合 `exit 6` —— 复用 `simulation/common/version_stamp.assert_version_ring`，⛔ 不另造。

## §1 花名册（新前置步，一次性冻结）

| | |
|---|---|
| 步 | `s03c_make_celltype_roster`（新，一次性）|
| 读 | **dnull 的细胞清单**（唯一输入 —— v1-draft5 修正：老板两条设计裁定「纯 null = dnull + 花名册」与「所有 run 共用同一张」联立 ⇒ 花名册必须罩住 dnull 的真实条码、且 5 条新 run **复用 dnull 的细胞集**（含 ell_c，见 §2）；实测 dnull 恰 5000 细胞、各 run 条码互不相交 ⇒ 新抽条码的花名册对不上任何现有 run —— 初版正是这么错的，已改）；seed **冻结在脚本顶部常量**，⛔ 不是 CLI 旋钮 |
| 写 | `simulation/rosters/cell_type_roster.csv`：列 **`Cell, CellType`**（值 `CT1`/`CT2`）；**进 git**。⚠️ 本行原写 `cell_barcode, cell_type`，与 §4「roster 列名即按管线要求出」自相矛盾——实现照了本行、被起跑闸拦下（2026-09-07）；掌柜裁乙：表头改管线名，数据零重造（表头之外逐字节未动，新旧指纹入 PARAMS）|
| 闸 | I-R1：行数 5000、每 CT 恰 2500、条码唯一；I-R2：**重跑必须逐字节重现**（seed 冻结 ⇒ 内容确定）；I-R3：**所有下游只读此文件** —— 任何脚本内写死分组 = 违规（同"外部字段不手抄"铁律，可 grep）|

## §2 注入（s04 的一维扩展）

| | |
|---|---|
| 读 | 现役 s04 全部输入 + `cell_type_roster.csv` |
| 参数形态 | 每基因 α / δ 由标量升为 **按 CT 的二元向量**（run 配方见 DESIGN §三表；配方住 config，⛔ 不散在代码）|
| 写（新增列）| `molecule_manifest_{run}`：**⛔ 不新增 cell_type 列**（❄️ 审 🔴2，二人选【甲】：CT 单一家=roster，s04 运行时 join 取参数；少一个家少一道闸；schema 全 run 一致，I-A3 原样成立）；`gene_manifest`：α/δ 相关列升为 per-CT。**🐟 列名定案**（族名在前、⛔ 无位置索引——一律 JSON dict、键=花名册 CT 标签逐字）：`alpha_by_ct`（注入 α，两键都写、constitutive 两键同值——一个值一个家）· `e_by_ct`（注入 e，ASTU 轴）· `delta_solved_by_ct`（e→δ 反解实现值）· `effective_e_by_ct`（达成校验值，s04 现役 verify 的 per-CT 版）。⛔ 不用 `_ct1/_ct2` 平铺列（位置对标签的错位= index-vs-label 分叉源）|
| 不变 | e→δ 反解、10% 折叠、方向闸、身份闸全沿用；**分子按其条码所属 CT 查表取参数** |
| 闸 | I-A1（甲版）：s04 起跑日志打印 join 校验计数（roster 覆盖条码数 == 分子清单条码数，缺失即 raise）；I-A2：每 (gene, CT) 的实现参数与配方表相等（现役注入 verify 的 per-CT 版）；I-A3：**dnull 翻新链**只允许换花名册，分子/BAM/SCOTCH 字节不动（md5 对） |

## §3 realize / align / 真值表（零改动声明）

s05/s06 **算法一行不改**——⚠️ 但「一行不改」原句不准确（掌柜 2026-09-06 发车夜更正）：**新的 run 组必须先在 s05 的 `--run` 合法名单里登记**（名单读 config.py 的注册表，⛔ 不手写第二份；未登记程序直接不认，A 道首夜即卡在此）。s06 无此名单（run 身份随 BAM/账本走），有钉子测试看守。判据入档：**「零改动」声明不能只读，要去看那个文件认不认新东西——「不用改逻辑」≠「不用动一个字」**。（分子清单已带条码；CT 不进 QNAME —— 读的 CT 永远由 roster join 得出，⛔ 不复制进第二个家）。真值 mapping 表：`make_truth_read_mapping` 原样每 run 一张（truthiso 上游，DESIGN §二）；验收 = ASTU/ASE 前例三闸（行数=分子账 · pkl 包含 · 逐读身份）。

## §4 LongAllele 跑（分 CT run）

| | |
|---|---|
| 输入 | truthiso 表 + BAM + **`--cell_type_df_path` = roster**（列名 Cell/CellType 适配：roster 列名即按管线要求出，⛔ 不做第二张表）|
| 调用 | 单样本调用（每 run 一条链）；setting = **仅 clf**（老板 9-06 改判，原话入 DESIGN §一-8）；HEAD = 终版。**R5 前置已解除** —— 老板 2026-09-06 原话：「**我没让你改啊。我们的设计就是这样的。审稿人没有理解**」⇒ per-CT 检验按现设计不改（rebuttal 走 justification：审稿人所指的 ct-备择优化 h 不存在，两侧共用同一份基因级固定 h，检验为合法条件检验）|
| 输出 | 标准 step1–5 树；判它做对了 = 每 run 的 summary/gene_snv 里 **CellType ∈ {Bulk, CT1, CT2} 三档齐**、每基因 Bulk 行恰一份 α̂ |
| 闸 | 现役完整性闸 + conf 两行自检 + **I-L1**：step3 的 per-CT 产物（ct isoform 表、extrap）在 2-CT 下每 CT 都在（缺 CT = 红，⛔ 不是静默少一档）|

## §5 单 CT subset run（老板点名小熊审核的那件 —— 审核结论即此节）

| | |
|---|---|
| 机制 | **按 roster 把 BAM 拆成两个**（读的条码 ∈ CT ⇒ 进该 CT 的 BAM）+ **truthiso 表同 roster 拆两份**；每份作为独立单样本链提交（⛔ 不给花名册 ⇒ 输出只有 Bulk 档 = 该 CT 全体）|
| 工具 | 拆分脚本读 roster + QNAME 条码段（D4 第 2 段）；⛔ 不解析 CB tag（QNAME 是身份闸锚点，同一来源）|
| 闸 | I-S1：两个 subset BAM 读数之和 == 原 BAM 主记录数（逐 run）；I-S2：subset truthiso 表行数之和 == 原表行数；I-S3：subset 内条码全部属于该 CT（逐行）|
| 提交形态 | 每 CT 一条链（= 新多样本默认模式的一次调用即可：两个 subset 当两个"不同 sample"跑 —— 语义恰合，复用 0c51ec98 那套）|

## §6 预注册 CSV

| | |
|---|---|
| 步 | 立项时由 §四机器（`astu_level_solve` 一族）产出 |
| 写 | `revision/results/actv_sim/PREREG_truth_{date}.csv`。**🐟 列细目**（一行 = run × gene）：
  `run · gene_id · n_g_sim · n_ct1_exact · n_ct2_exact`（**精确值**：细胞集复用 dnull 含 ℓ_c ⇒ 逐基因按 roster 对 ℓ_c 求和，⛔ 非期望近似——❄️ 刺2，预注册越精确对表 A 闸越硬）
  真值（带符号，跨轴/跨基因比较时取绝对值，DESIGN §一-9）：`truth_alpha_ct1/2 · truth_delta_ase_ct1/2`（=2α−1）`· truth_e_ct1/2 · truth_delta_astu_ct1/2`（k* 上 u_A−u_B，hap_props 精确值）`· truth_actv_ase · truth_actv_astu`（各轴跨 CT 极差）
  期望检出（卡方机器，各自深度，raw 0.05）：`exp_power_{ase,astu}_{bulk,ct1,ct2,single_ct1,single_ct2}`
  约定：CT 键/后缀=花名册标签逐字；⛔ 不存任何观测列（预注册=纯设计视角）|
| 闸 | 跑完对表（设计视角 vs 数据视角互印，功效 2×3 纪律同款）|
| 写（❄️ 审 ⚠️4 补）| `PREREG_equiv_curve_perct_{date}.csv`：per-CT 深度重解的等效曲线（e 网格 × 换算值 + provenance 表头）——I-E22 只准吃它，⛔ 评测时现解（尺子与数据同炉=8 月的病）|

## §7 验收矩阵（`🐟 鱼儿主笔` —— DESIGN §五落成逐格可判的 I-号）

**🐟 主笔定稿**（A=拦交付：红=程序/接线错；B=只报不拦：红=信息，进结论讨论）：

| I-号 | 判什么 | 类 | 红了意味着什么 |
|---|---|---|---|
| I-E10 | 每 run 输出 CellType 三档齐（Bulk/CT1/CT2）、每基因 Bulk 行恰一 | **A** | 分层机器没接上（与 §4 I-L1 互印）|
| I-E11 | 纯 null（dnull+花名册）一类错误 ∈ [2%,8%]——bulk 与每 CT 各判 | **A** | 检验或分层在无效应数据上失准=程序错 |
| I-E12 | 预注册对表：各组×各跑法实测检出率与 `exp_power_*` 差 \|Δ\|≤0.05（2×3 互印纪律同款）| **A** | 注入或功效机器与设计分叉 |
| I-E13 | 翻转组 bulk 检出塌向一类错误的定量（报实测值 vs 期望）| B | 相消幅度=正文"hidden in bulk"句的数 |
| I-E14 | bulk vs 分 CT 功效交叉点表（R5 门槛 justify 素材）| B | ——信息件 |
| I-E21 | 交叉轴污染：flip/onoff-ASE 内测得 ASTU-ACTV 中位 ≤ 3× 同轴 constitutive 地板（镜像同）| **A→B** | 红 ⇒ 先查花名册 join/分层接线；接线证清白后【降 B 如实报】——那时它是 #21 要的真差异，⛔ 不许拦成『不许发生』（❄️ 审 ⚠️3；同「先查那个基因⛔别调线」形状）|
| I-E22 | 标定曲线重合（DESIGN §五-2 重写版判据）：同真值同深度下两轴 measured-vs-true bias/散布对照 + 汇率换算残差 | B | 残余不重合=真差异，进正文⛔不拦 |
| I-E23 | 两种零并排：constitutive 的 ACTV 噪声地板 vs 纯 null 的被记 0 率（两轴各报）| B | #20 回应件 |
| I-E31 | ACTV 逐基因标定：measured vs truth 相对误差中位 \|bias\|≤30%（超出升 A——量级机器坏）；实际值照报 | B→A | δ 输入保真度 −6% 之上极差机器再加多少 |
| I-E32 | 翻转组方向翻转读出率（跨 CT 符号变化被读出的比例）| B | ACTV「翻向」解读的实测底 |

跑法/口径通则：raw p=0.05 · 分层判决全走管线亲出列 · 逐基因跨 run 配对（同基因自对照）。

## §8 悬而未决（承 DESIGN §七，契约定稿前清零）

1. 跨轴绝对值那条 tentative 的正式确认（老板）；
2. ~~per-CT null 重拟合~~ **已裁：不改**（老板 2026-09-06，原话入 §4）—— rebuttal justification 措辞归 ❄️；
3. ~~🐟 各格~~ ✅ 已填（本次合写）。
