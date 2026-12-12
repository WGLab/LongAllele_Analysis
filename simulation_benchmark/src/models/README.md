# SNV classifier models — 一个模型一行，参数记在这里

> **老板 2026-08-31**：「**我明确和你说过，放在一起记录好。每个模型都要有 readme。**」「**我和你清清楚楚说过不止一次。**」
>
> **这个文件此前不存在。** 参数只散在 SLURM 脚本里，要靠反推 —— 反推出来的是"推的"不是"记的"。**这是掌柜的失职，本文件是补上它。**
>
> **维护义务（掌柜）**：**任何模型新训、换掉、改阈值、改 preset 归属 —— 当场改这张表。** 训练脚本的 commit 与 server 输出路径必填。

---

## §0 🔖 FINAL MODEL —— 现在算数的是哪一个

> **老板 2026-08-31**：「**我还说过最终要有 final model indicator。**」
>
> **`🔖 FINAL` 是一个【指针】，不是版本号** —— 它指"**当前与 manuscript 对齐的那一个**"。
> **每个平台任何时刻有且只有一个 FINAL。重训之后可以改指，但改指必须同一次改这张表。**

> 🔴 **2026-09-02 换章（老板原话：「所有 real, 用两个版本。clfbeta + clffree0.5」）**：四个平台的 FINAL 全部换成 **clfbeta** 模型（在 Beta(2,2) 杂合模型下训的，每个 `.joblib` 旁有 `.meta.json` 记训练参数）。代码 `src/utils.py` `_CLF_*` 当天跟上（commit `2bc75626`）；这张表 2026-10-01 才补改（小熊，老板「就这四个 clf」）。此前的四个 FINAL 与 hg001 一起**归档到 `src/models/archive/`**，⛔ 没有 preset 引用。

| 平台 | 🔖 FINAL model | 阈值 | 状态 |
|---|---|---|---|
| **ont-cdna** | `snv_classifier_ont_cdna_hg002_clfbeta_17feat.joblib` | 0.05 | ✅ FINAL（09-02）|
| **ont-drna** | `snv_classifier_ont_drna_hg002_clfbeta_17feat.joblib` | 0.05 | ✅ FINAL（09-02）|
| **hifi-isoseq** | `snv_classifier_hifi_isoseq_hg002_clfbeta_17feat.joblib` | 0.05 | ✅ FINAL（09-02）|
| **hifi-masseq** | `snv_classifier_hifi_masseq_hg002_clfbeta_17feat.joblib` | 0.05 | ✅ FINAL（09-02）|

**⛔ 非 FINAL、不得用于任何进 manuscript 的结果**：

| 文件（现在都在 `src/models/archive/`）| 为什么退役 |
|---|---|
| `snv_classifier_ont_hg002_filtered_17feat.joblib` | 08-31 的 ont-cdna FINAL，09-02 被 clfbeta 版取代 |
| `snv_classifier_drna_hg002_17feat.joblib` | 08-31 的 ont-drna FINAL，同上 |
| `snv_classifier_hifi_hg002_17feat.joblib` | 08-31 的 hifi-isoseq FINAL，同上 |
| `snv_classifier_masseq_hg002_17feat.joblib` | 08-31 的 hifi-masseq FINAL，同上 |
| `snv_classifier_ont_hg001_17feat.joblib` | HG001 版，**没有任何 preset 引用过它**。留档，不得引用 |
| drna 借用 `_CLF_ONT` 的那条臂（F1 .9150）| 被 drna 专属模型取代 |
| masseq clf-free（`snv_hap_clffree_cf3_m3.csv.gz`，F1 .9463）| 被 masseq 专属模型取代 |

---

## §1 模型清单（⇒ 上半 09-02 起的 FINAL 四个；下半 08-31 那批，已归档）

| 模型文件 | 平台 | 训练数据 | 训练脚本 | 训到它的 commit | server 训练输出路径 | 现在谁在用 |
|---|---|---|---|---|---|---|
| `snv_classifier_ont_cdna_hg002_clfbeta_17feat.joblib` 🔖**FINAL** | **ont-cdna** | HG002 ONT cDNA，Beta(2,2) 杂合模型（见 `.meta.json`）| ⬜ | ⬜ | `.meta.json` 的 `phase_a_dir` | preset `ont-cdna`（`_CLF_ONT`，阈值 0.05）|
| `snv_classifier_ont_drna_hg002_clfbeta_17feat.joblib` 🔖**FINAL** | **ont-drna** | HG002 ONT dRNA，Beta(2,2) | ⬜ | ⬜ | `.meta.json` | preset `ont-drna`（`_CLF_DRNA`）|
| `snv_classifier_hifi_isoseq_hg002_clfbeta_17feat.joblib` 🔖**FINAL** | **hifi-isoseq** | HG002 Iso-Seq，Beta(2,2) | ⬜ | ⬜ | `.meta.json` | preset `hifi-isoseq`（`_CLF_HIFI`）|
| `snv_classifier_hifi_masseq_hg002_clfbeta_17feat.joblib` 🔖**FINAL** | **hifi-masseq** | HG002 MAS-Seq，Beta(2,2) | ⬜ | ⬜ | `.meta.json` | preset `hifi-masseq`（`_CLF_MASSEQ`）|

**08-31 那批（已归档 `src/models/archive/`，表留作历史）**

| 模型文件 | 平台 | 训练数据 | 训练脚本 | 训到它的 commit | server 训练输出路径 | 现在谁在用 |
|---|---|---|---|---|---|---|
| `snv_classifier_ont_hg002_filtered_17feat.joblib` 🔖**FINAL** | **ont-cdna** | HG002 ONT cDNA（filtered 候选池）| `research/scripts/hg005_benchmark/hg002_clf_step1_filtered.sh`（step1）+ `clf002_phaseB.sh`（Phase B 训练）| ⬜ | ⬜ | preset `ont-cdna`（`_CLF_ONT`，阈值 0.05）|
| `snv_classifier_ont_hg001_17feat.joblib` ⛔**退役** | ont（HG001 版）| HG001 ONT | `hg002_clf_train_step1.sh` 系列 ⬜ 待确认 | ⬜ | ⬜ | **⛔ 没有 preset 引用它。留档，不得用于结果** |
| `snv_classifier_hifi_hg002_17feat.joblib` 🔖**FINAL** | **hifi-isoseq** | HG002 PacBio HiFi Iso-Seq | `clf002all_phaseB.sh` ⬜ 待确认 | ⬜ | ⬜ | preset `hifi-isoseq`（`_CLF_HIFI`，阈值 0.05）|
| `snv_classifier_masseq_hg002_17feat.joblib` 🔖**FINAL** | **hifi-masseq** | HG002 MAS-Seq（Kinnex）| Phase A（HG002 masseq step1）→ Phase B（17feat XGBoost）⬜ 脚本名待展堂确认 | ⬜ | ⬜ | preset `hifi-masseq`（`_CLF_MASSEQ`，阈值 0.05）。**推翻了原先的 `_CLF_NONE` + `_CLF_FREE`** |
| `snv_classifier_drna_hg002_17feat.joblib` 🔖**FINAL** | **ont-drna** | HG002 ONT direct RNA | `hg002_drna_clf_train.sh` | ⬜ | ⬜ | preset `ont-drna`（`_CLF_DRNA`，阈值 0.05）。**换掉了此前借用的 `_CLF_ONT`** |

**⬜ = 待展堂从 server 补**（`PARAMS_*.txt` + SLURM log）。

**特征数一律 17**（`17feat`）。**硬阈值一律 0.05** —— 老板 2026-08-29：「**平台特异的 cutoff 会招来"为什么这个平台不一样"的质询，统一 0.05 与原 paper 一致，不需要解释。**」

---

## §2 怎么跑 —— 两个开关就够了

```
python src/longallele.py --task step3 --platform ont-cdna                  # clf 档（默认）
python src/longallele.py --task step3 --platform ont-cdna --setting clf-free
```

**`--platform` 定平台，`--setting` 定哪一档。不传 `--setting` 就是 clf**（平台有分类器时；没有分类器的平台默认落到 clf-free，因为它跑不了需要模型的那档）。

**这两个命令跑出来的，就是 benchmark real 定案臂的参数**（老板 2026-08-31：「我要的 preset 就是和 benchmark 一样的参数」）。**不需要再额外传任何参数。**

---

## §3 名词：`h_m` 是什么，两档到底差在哪

### `h_m` = EM 对「这个位点是不是真的杂合变异」的信念

变异检出会给出一堆**候选位点**，里面混着测序错误、比对假象、RNA 编辑。EM 一边定相，一边判断每个候选是真是假 —— **`h_m` 就是"这个位点是真的"的概率**，每个位点一个数，EM 会反复更新它。

**`h_m_init` 就是这个数的起点。** 起点不同，EM 从不同的地方开始爬。

### 三种起点，各自问的是什么问题

| 起点 | 它凭什么判断这个位点是真的 |
|---|---|
| **`clf`**（clf 档用）| **训练好的分类器**打分。17 个特征：深度、变异读数、碱基质量、链偏、在读上的位置、周围序列……**它是从 GIAB 真值学出来的**，学的是"真变异长什么样、假象长什么样" |
| **`linkage`**（clf-free 档用）| **这个位点和邻居讲的故事一致吗**。真变异会和同一条单倍型上的其他变异**一起出现在同一条读上**；随机错误不会。**不需要任何模型** |
| **`none`** | 不给起点，EM 自己从头估 |

**都不给的时候会退到第四种**：`compute_P_het`，一个三基因型的统计判断（这个位点更像"都参考 / 杂合 / 都变异"哪一个）。**它假设杂合 = 每条读一半机会带变异**，所以在等位失衡严重（α≈0.1）的基因上会把真位点判成纯合。

### 所以两档的区别是

| | clf 档 | clf-free 档 |
|---|---|---|
| 分类器 | **开**（各平台专属模型，阈值 0.05）| **关** |
| EM 起点 `h_m_init` | **分类器分数** | **连锁一致度** |
| 定位 | headline，表现更好 | **正式要报的第二套**，不是备选 |

> ⭐ **「clf-free」不是"把分类器关掉"，是"把 EM 起点换成连锁"。** 消融实测（账本 #46）：**收益全部来自换起点这一步**。只关分类器、不换起点，等于把收益整个丢掉 —— 而模拟那边 2026-08-31 之前跑的正是这个第三种配置，没人定案过。

**为什么 clf-free 也要报**：老板 2026-08-31 —— 「**每个平台有两个 setting。一个 clf，一个 clf-free。最后 clf 表现更好。但是也会 report clf-free 的。所以一共两套参数。**」审稿人会问"没有训练模型的人怎么办"，clf-free 就是答案。

### 真值（truth）在这里是什么

**训练分类器**用的真值 = **GIAB HG002** 的高置信变异集（哪些位点是真杂合，人类基因组参考标准）。模型学的是"真位点和假位点在这 17 个特征上怎么区分"。

**评测**用的真值 = **GIAB HG005**（另一个样本，训练时没见过）。所以下面那些 F1 是**在没见过的样本上**测的。

---

## §4 八套定案参数（4 平台 × 2 setting）

> ⚠️ 下表的模型名是 08-31 那批、F1 也是那批实测的数；09-02 换成 clfbeta 后模型名见 §0，clfbeta 的 F1 ⬜ 待从账本补入（小熊 2026-10-01 只改了指针，⛔ 没有编数）。

| 平台 | clf 档：模型 @阈值 | clf 档 F1 | clf-free 档 | clf-free F1 |
|---|---|---|---|---|
| **hifi-isoseq** | `snv_classifier_hifi_hg002_17feat` @0.05 | **.9634** | 起点 `linkage` | .9235 |
| **hifi-masseq** | `snv_classifier_masseq_hg002_17feat` @0.05 | **.9556** | 起点 `linkage` | .9463 |
| **ont-cdna** | `snv_classifier_ont_hg002_filtered_17feat` @0.05 | **.9016** | 起点 `linkage` | .8186 |
| **ont-drna** | `snv_classifier_drna_hg002_17feat` @0.05 | **.9474** | 起点 `linkage` | .8898 |

**硬件层两档共用**：`depth 10` · `n_alt_count 2` · `min_alt_frac 0` · `min_dist_to_end 3`（对称）· 均聚物闸 ONT 平台 7 / HiFi 平台关。

**代码位置**：`src/utils.py` 的 `PLATFORM_PRESETS`（平台层）和 `SETTING_OVERLAYS`（档层）。
**契约测试**：`tests/test_setting_matches_decisions.py` —— **拿代码断言定案表**，八套逐项核。定案改了而代码没跟 ⇒ 红。

---

## §5 ⚠️ `--clf_init` 已废弃（2026-08-31）

**传了会警告，不改变任何行为。** 它以前是一个 preset 设不了的额外开关，于是 `--platform ont-cdna` 单独跑**得不到定案配置** —— 这正是模拟和 benchmark real 分叉的原因（模拟没传它，真实数据传了）。

**现在由 `--h_m_init_from` 单独决定**（默认 `clf`，有模型时用分类器分数，没有时退到统计判断）。`--setting` 会替你设好它。

---

## §6 四平台 FINAL 臂 —— **运行时实际执行的参数**（展堂 2026-08-31 从 server 的 SLURM time log `Command being timed:` 调出，非脚本反推）

| 平台 | 臂 | SLURM | 模型 | `--h_m_init_from`（实际生效）|
|---|---|---|---|---|
| **ont-cdna** | `cut_005` 🔖clf | 19763105 | `_CLF_ONT` @0.05 | `clf` |
| | `clffree` | 19765869 | 关 | **`linkage`（命令行显式）** |
| **ont-drna** | `clfown` 🔖clf | 19843771 | `snv_classifier_drna_hg002_17feat` @0.05 | `clf` |
| | `drna_free` (D-2) | 19802993 | 关 | **`linkage`（命令行显式）** |
| **hifi-isoseq** | `clf005_stretch0` 🔖clf | ⬜ | `_CLF_HIFI` @0.05 | ⬜ **两个来源都缺，产它的脚本找不到** |
| | `cf3_i4` | — | 关 | **`linkage`** |
| **hifi-masseq** | `mc_c05` 🔖clf | — | `_CLF_MASSEQ` @0.05 | **`clf`（命令行显式）** |
| | `cf3_m3` | — | 关 | **`linkage`** |

**这八条臂当时靠手敲参数复现；现在 `--platform X --setting Y` 就是它们。**

### 🔴 两条教训（2026-08-31，代价是给出过一个反的结论）

1. **`PARAMS_<prefix>.txt` 里八条只有一条（masseq `mc_c05`）记了 `hm=` 字段，其余七条这个字段根本没写。** —— **摘要会漏，原文不会。**
2. **cdna `clffree` 那条命令行不在任何 repo 脚本里**（手敲 / 临时 wrap），只活在 server 的 SLURM log。掌柜 grep 脚本后判定"cdna 从没用过 linkage"，**结论是反的**。
   > **判据：repo 里 grep 不到 ≠ 没跑过。涉及"实际用了什么参数"，唯一有效来源是运行时 log，不是脚本。**

### ✅ 已澄清的一条错注释

`research/scripts/hg005_benchmark/masseq_clf_arms.sh:3` 写「masseq preset 带 `h_m_init_from: linkage`」——**错的**。preset 无此键（`utils.py:518-520`），`_CLF_FREE` 明标 `unused by any preset`。**`mc_c05` 实际跑在 `clf` 起点上，与该注释相反。**

---

## §4 规矩（掌柜 2026-08-31 立，起因见文首）

1. **发车单必须带【命令行原文】，不是"参数摘要"。** 摘要会漏，原文不会。
2. **跑完必须回贴【log 里实际生效的关键参数】。** 声明和实际是两件事。
3. **🔖 FINAL 指针改指、或模型有任何变动 —— 新训 / 换掉 / 改阈值 / 改 preset 归属 —— 当场改本表，不攒。**
4. **⛔ 没有出处（脚本 + commit + server 路径）的模型，不得进 preset，也不得用于任何进 manuscript 的结果。**

**相关账本**：`revision/ledgers/REVISION_FILE_MAP.md` §0b（FINAL 指针）· §142-161（四平台 FINAL 臂与 preset 的反查规则）· `revision/ledgers/DISPATCH_PROTOCOL.md`（发车协议）
