# ACTV-sim 设计书（cell-type 臂）— v1 骨架冻结

```
VERSION: v1.1
```

> **状态**：v1.1 冻结（2026-09-06）——雪雪设计审过（附条件两处已改，verdict 见
> `ACTV_SIM_DESIGN_REVIEW_snow.md`），老板四题裁定入 §一-10。⇒ 第二步（小熊代码 + I/O 契约）开。
> **时序**：终版检出批（truthiso 9 + 21×step5）闭账后立项；届时走 ASTU 臂同款契约流程
> （鱼儿+小熊合写 I/O contract，小雪审，掌柜扫，老板 🟢）。**⛔ 本文档冻结前一行代码不写。**
> **作者**：yuyu 🐟（设计对话全程 2026-09-04，老板逐轮裁定）。

---

## 〇、这场 sim 回答什么 —— 审稿人的四条原文是需求清单

拒稿意见（`manuscripts/nm_rejection_2026-08-24/reviewer_comments_raw.md`）直接点名：

| # | 审稿人原文（摘）| 本设计的对应考位 |
|---|---|---|
| **R1 #31** | "The single-cell component … lacks … a dedicated benchmark … should be benchmarked using **simulations with explicit cell-level structure**" | 整场 sim 本身 |
| **R1 #21** | "The ACTV analysis uses **different procedures** for ASE and ASTU … distributions **cannot be compared without matched-power calibration**" | 实验二全部三道（§五）|
| **R1 #19** | 显著/不显著的模式 ≠ 效应不同，需 haplotype×context 交互 | 实验一（bulk 相消/稀释的定量演示）+ 后续正文改法的证据底 |
| **R1 #20** | ACTV 极差对噪声敏感、无置信区间、**不显著记 0 混杂了"无依赖"与"没功效"**、入选门造成选择偏倚 | constitutive run（噪声地板）+ 纯 null run（记 0 门）+ 被记 0 率并排（§五-③）|
| R5 | per-CT 条件 LRT：justify + 经验校准（⛔ 非代码修正——`R3_R5_triage.md` 条目 D 8-24 已定案「deliberate design, not a bug」，老板 9-06 裁定同）；justify ≥50 reads / 两 CT 门槛 | 纯 null run 兼作 per-CT 一类错误的经验校准件；门槛功效证据顺带产出 |

**⛔ 明确不考的**：cell-level bursting/过散。老板裁定（原话）：
> 「bursting那个就他放屁吧。现在有几个method做single cell考虑bursting的。他尼玛能测出来？我tm啥都考虑算了。不管他。」
⇒ rebuttal 以"领域内单细胞 ASE 方法均未建模 bursting"应对，⛔ 不花模拟预算。

---

## 一、老板裁定链（原话入档，按时间序）

1. **规模瘦身**：「咱们是不是做太多了？…做一个方向相反的。再做一个有无反差够不够？」⇒ 两注入模式；constitutive 与 null 为配套对照层。
2. **实验一跑法**：「la版本得出bulk和ct分别的ase/astu。bulk level sig的应该比ct sig的少。尤其是第二组翻转的。然后再只跑一个ct，发现检出率没那么高。」+「每个arm longallele的跑法就是bulk+ct一起出结果。单独ct的subset需要提供两个bam file，也可以一个run。但是分开跑（这个需要小熊审核…）」
3. **ACTV 对齐步**：「actv这个是不是有一个跑完之后的align过程，就是等效曲线？」⇒ 确认：δ_ASTU 经等效曲线（per-CT 深度重解版）映到 ASE 等价刻度后再比；0.5 cutoff 在统一刻度上重标。
4. **背景**：「背景用mid。你背景就都带吧。这样干净。」+ 终版确认「ase侧的astu全是mid。astu侧的ase全是mid」（⇒ 我提过"照抄旧注入图谱"方案，老板以整齐可读否决，撤回）。
5. **全 panel ⛔ 不分基因**：「我们是分基因，还是所有setting都同样1000genes？后者更干净？」⇒ 每模式一条 run、全 1000 基因、逐基因跨 run 配对。
6. **翻转档位**：「翻转组要不要mid/-mid？我感觉high的话会不会gene number有点少了？」⇒ 拍 mid/−mid（"ACTV>1 必翻向"系算术恒真式⛔不需实证考位；避开强效应档缺报风险）。
7. **两条合并**：「纯null…我就null就是ase和astu都不给效应，就变成一组。你说的那个不是null，是a50」+「constitute你看，实际上就一个arm。笑死，constitute和null，一个是没差别，一个是没检出」⇒ constitutive 两臂同配方合一条；纯 null 两轴皆零合一条 = **dnull + 花名册**（只重跑 LongAllele）。
8. **setting（9-06 改判，覆盖旧条）**：老板原话「genotype both我们还跑吗？ct这个sim说的是bulk vs ct之类的。genotype both的信息，好像，有限？是不是所有就直接clf就行了」⇒ **全臂只跑 clf**。理由：叫点层价钱已由前役称定、两轴同骑叫点在跨轴比较中对消、上界诊断可按需事后补（数据与真值表在盘，零不可逆损失）。
9. 关联既有裁定：跨基因/跨轴比较用**绝对值**（9-03 夜 tentative「可能就只能比较absolute…ase是minor allele」，本设计沿用，正式落 Methods 前再确认一次）。
10. **设计审四题裁定（9-06，经雪雪审）**：「1，e里面不必要。重复了，code里面bulk就是所有reads做 2，不需要，太复杂了 3，（带门/不带门解释后归分析）4，分析的时候可以做。这个不应该算作design问题」⇒ 实验一删独立 bulk 跑法（列 E）；伪 CT 细分层（A）不做；门开/关并排（B）与 bootstrap CI 覆盖率（C）归分析侧待办（雪雪记 METHODS_DEBTS，零新 run）。

---

## 二、总体结构

- **panel**：沿用 `gene_manifest_final.csv` 全部 **1000 基因**；每基因总深度沿用现役 n_g。
- **细胞结构**：**5000 细胞 → 2 个细胞类型，各 2500**（对半分 ⇒ 每 CT 深度 = n_g/2）。
- **花名册**：`cell_type_roster.csv`（版本权威=git，⛔ 文件名不带版本后缀——❄️ 刺1）（细胞条码 → CT），**随机分一次即冻结、进 git、所有 run 共用同一张**。⛔ 不许每次现抽（分组自身不得成为变量；同"外部字段不手抄"精神——下游一律读此文件，⛔ 不许在任何脚本里手写分组）。
- **上游**：**truthiso（真值 mapping）**——老板 9-06 裁定（原话「就用truthiso」），与评价基底正位一贯：考的是我们的 CT 机器，⛔ 不背上游归属的锅。5 条新 run 各由生成器造真值表（机械活，ASTU/ASE 前例现成）。SCOTCH 版不进默认账单；上游稳健性另由【上游敏感性 sup】承担（truthiso/SCOTCH/IsoQuant 三上游对比，R1#32 点单，规格另立）。
- **代码基线**：终版 HEAD（含 conf 进 call、block 新语义）。~~per-CT null 重拟合前置~~ **已解除**（老板 9-06 裁定原话：「我没让你改啊。我们的设计就是这样的。审稿人没有理解」——per-CT 检验为两侧共用 bulk 继承固定 h 的合法条件检验，R5 走 rebuttal justification，⛔ 不改代码；详见契约 v1-draft4 §4）。

## 三、run 清单与参数（老板终版表）

| run | 配方（CT1 / CT2）| 背景（恒定、全基因）| 真 ACTV_ASE | 真 ACTV_ASTU |
|---|---|---|---|---|
| **flip-ASE** | α 0.3 / 0.7 | e = 1.24 | **0.8**（带方向翻转）| 0 |
| **flip-ASTU** | e +1.24 / −1.24 | α = 0.3 | 0 | 逐基因：**中位 0.918**，IQR 见 §四；38% > 1 |
| **onoff-ASE** | α 0.3 / 0.5 | e = 1.24 | **0.4** | 0 |
| **onoff-ASTU** | e 1.24 / 0 | α = 0.3 | 0 | 逐基因：**中位 0.459** |
| **constitutive（两臂共享）** | α 0.3 恒 + e 1.24 恒 | —（配方即背景）| 0（有效应无差别）| 0 |
| **纯 null（两臂共享）** | α 0.5、e 0 | 无 | 0（无检出）| 0 |

- 新模拟 = **5 条 run**（flip×2 + onoff×2 + constitutive×1）；纯 null = **dnull + 花名册**，
  分子/BAM/SCOTCH 全复用，仅重跑 LongAllele step3 起（per-CT EM 是新计算）。
- **setting = 仅 clf**（9-06 改判见 §一-8）⇒ **主跑 5 + dnull 翻新 1 + 单 CT subset 12 = 18 条链**。
- 注入机制 = 现役 s04 机器的一维扩展：每基因参数由标量升为按 CT 的二元向量，分子按其
  细胞条码所属 CT 查表取 α 或 δ；e→δ 反解、10% 折叠、闸，全部沿用（工程细节归契约阶段）。
- 老板那句要留档的对照：**本表内 "α=0.5 + e 背景" 形态 = a50 的配方，⛔ 不是 null**——
  纯 null 的定义是两轴皆零，故两臂合一。

## 四、真值刻度（设计视角，已算）

δ_ASTU 是纯设计量（组成依赖），panel 上精确分布如下
（2026-09-04 实算，astu_level_solve 机器 + gene_manifest_final，n=1000）：

| e | δ_ASTU 中位 | IQR | 翻转真极差（=2δ）中位 | 极差>1 比例 |
|---|---|---|---|---|
| 1.24 | 0.459 | [0.362, 0.537] | 0.918 | 38% |
| 4.43 | 0.898 | [0.793, 0.940] | 1.795 | 98% |

两个设计层事实：① mid 档两轴 δ 天然接近（0.459 vs 0.4）——换算步在 mid 区近乎恒等，
high 区才拉开；② 正式预注册表（逐基因真 δ/真 ACTV + bulk/CT 期望功效）在立项时由
同一机器产出落 CSV，跑完对表——沿用功效 2×3 的"设计视角 vs 数据视角互印"纪律。

## 五、考什么（验收矩阵）

### 实验一：per-CT 检验的 point（"bulk 里看不见的，分层找得回来"）

两种跑法（老板 9-06 裁定：⛔ 无独立 bulk 跑法——代码中 bulk 即全部读，另跑重复）：
**分 CT**（给花名册，bulk+各 CT 同批产出——期望表中 bulk 列的数字即取自此 run 的 Bulk 输出）·
**单 CT**（subset BAM 各自单跑；机制小熊审核）。预注册期望（立项时精确算出）：

| 组 | bulk | 分 CT | 单 CT |
|---|---|---|---|
| 翻转 | **塌向一类错误**（两 CT 相消，α 混回 0.5）| 检出 | 检出（半深度价）|
| 有无 | 稀释存活（α 混至 ~0.4；非中心参数约为分 CT 的一半）| 检出更高 | 效应 CT 检出／null CT 应不检出 |
| constitutive | 检出 | 检出（每 CT 半深度小降）| 同左 |
| 纯 null | 一类错误 ≤5% | 每 CT 各自 ≤5% | 同左 |

副产品：bulk vs 分 CT 的功效交叉点（多深的 CT 才值得分层）→ 直接支撑 R5 要的 ≥50 读门槛 justify。

### 实验二：ACTV 可比性（#21 的三个不对称各一道）

1. **流程对称性**：两臂互为交叉对照——flip/onoff-ASE 里测得的 **ASTU-ACTV 应 ≈0**（真值为 0），
   镜像同理。任何系统性偏离 = 机器不对称的直接量化（#21 点名的 EM-重跑 vs 矩阵切子集一族；
   v2 后两轴均为 per-CT 自身估计，此处即验证该修复）。
2. **刻度对齐（9-06 判据重写，雪雪审出：⛔ 不比两轴 ACTV 的边际分布**——ASE 真值为
   单点、ASTU 真值逐基因散布，真值本身不重合 ⇒ 机器完美也必红）：**比标定曲线**——
   同真值、同 per-CT 深度条件下，两轴 measured-vs-true 的 bias 与散布应重合
   （δ 输入保真度已各自量定：ASE −0.4~−2.3%、ASTU −6%，§二十四b）；等效曲线
   （per-CT 深度重解版）仍为跨轴换算与 0.5 cutoff 重标的汇率。残余不重合 = 真差异。
3. **门与功效**：两轴"被记 0 率"并排报——constitutive run 给 ACTV 噪声地板
   （**有效应无差别**之零），纯 null run 给记 0 门行为（**无检出**之零）。
   两种零分开呈现，正面回应 #20 的混杂指控。

### ACTV 标定（沿 es 标定语法）

逐基因 measured vs true（真值 §四），跨 run 逐基因配对（同基因自对照）；
方向翻转读出率单列。跨基因/跨轴比较一律绝对值（§一-9）。

## 六、工程注记（契约阶段展开，⛔ 本阶段不动代码）

s04 参数向量化（α/δ 按 CT）+ 花名册 schema + 分子清单增列 CT + 逐读身份闸沿用 ·
单 CT subset run 的 BAM 切分与提交机制（老板令：小熊审核）· step3 per-CT 产物
（extrap 边车等）在 2-CT 结构下的完整性闸 · 预注册 CSV 生成脚本（§四机器复用）。

## 七、悬而未决（立项前清零）

1. 跨轴绝对值比较那条 tentative 的正式确认（§一-9）；
2. 单 CT subset 的跑法细节（小熊审核结论）；
3. 花名册随机种子与生成脚本的固定（工程，进契约）。
