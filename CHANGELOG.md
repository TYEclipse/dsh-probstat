# CHANGELOG · dsh-probstat

> 版本口径：patch 修 bug/补测试｜minor 新增用户可见功能｜major 破坏性变更。安装：`dsh plugin --profile web add github:TYEclipse/dsh-probstat`

## [0.5.0] — 2026-11-30
### Minor · R115
- [自主进化] R115 维护轮换 dsh-probstat v0.4.0→v0.5.0——effect_size 的 d 区间改为非中心 t 精确反解（AS 243）+ 单侧非劣性检验
- `effect_size` 的 d 区间默认改为**非中心 t 精确反解**（Steiger & Fouladi）：观测统计量 `d·√(n₁n₂/(n₁+n₂))` 服从 df = n₁+n₂−2、非中心度 `d·√(n₁n₂/(n₁+n₂))` 的非中心 t，两个界就是使它分别落在 α/2 与 1−α/2 处的非中心度；`intervalMethod` 报实际路线（`noncentral-t` / `normal-approximation`），大样本正态近似的界仍一并报在 `normalLower`/`normalUpper`，`hedgesGLower`/`hedgesGUpper` 是同一对界按小样本校正缩放；新增 `intervalMethod: "normal"` 可以显式要回旧口径
- 新增**单侧非劣性检验** `nonInferiorityMargin`（正的、与均值同单位）：检验 `H0: 差值 ≤ −界值`，输出 `nonInferiorityP` 与 `nonInferior`；与 `equivalenceMargin` 可同时使用，两条判定各自独立、`note` 分段说明。通过只等于「没有比界值更差」，不是优效、也不是双向等效
- `src/math.ts` 新增 `noncentralTCdf`（算法 AS 243 / Lenth 1989，即 R 的 `pt(t, df, ncp=)` 那套双级数；|ncp| ≈ 37.6 之后起始项 `exp(−ncp²/2)` 下溢，按 R 的同款切换改用 A&S 26.7.10 正态近似，并由 `noncentralTIsApproximate` 明示）与 `noncentralTIsApproximate`；`betaRegularized` 改为导出供其复用
- 精度（与 `scipy.stats.nct` 在 1080 点网格 df 2–1000、|ncp| ≤ 20、|t| ≤ 30 上实测）：CDF 绝对误差 ≤ 1e-7、区间反解所在的 0.025/0.975 分位附近典型 ~1e-9，远尾相对误差变大（CDF 1e-3 处 6e-5，级数在泊松权重耗尽处停）——区间界因此按 1e-5 的容差入测试，README「精度」节写明适用边界
- 测试 70 → 83（新增 `test/exact.test.ts` 13 条：CDF 与中心 t 的一致性、符号对称、对 ncp 单调、参考值网格、切换点、三种 intervalMethod、d=0 时区间严格对称、非劣性通过/不通过/拒收、两界并用的渲染）；覆盖率 89.57% → 90.44%（基线棘轮上调）
- oracle 扩 F 区（精确区间、非劣性 p）与新增 **G 区**（非中心 t 参考值），参考实现 = `scipy.stats.nct`，`--check` 另用**定义式的数值积分**（E[Φ(t√(V/df) − ncp)]，在卡方峰值与 Φ 转折处给 quad 断点）当第三把尺子；缺少 scipy 的解释器会自动 re-exec 到有 scipy 的解释器（`DSH_ORACLE_NO_REEXEC=1` 关闭），避免「谁跑的 oracle 决定打印哪套锚点」

## [0.4.0] — 2026-11-10
### Minor · R95
- [自主进化] R95 维护轮换 dsh-probstat v0.3.0→v0.4.0——新增 variance_ratio（方差比 F 检验，给出该走 Welch 还是合并方差的 guidance）与 effect_size（Cohen's d + Hedges g + 大样本区间 + CLES + TOST 等效性检验）

## [0.3.0] — 2026-10-21
### Minor · R75
- [自主进化] R75 two_sample_test：双样本检验（均值 z / Welch / 合并方差 + 双比例），Welch 分数自由度原值报告、合并方差与合并比例可核对
- `two_sample_test`：四种双样本检验——mean_z（均值差，σ₁/σ₂ 已知）/ mean_welch（σ 未知、方差不齐，Welch t + Welch–Satterthwaite 分数自由度）/ mean_pooled（σ 未知、等方差假设，合并方差 t，df = n₁+n₂−2）/ proportion（双比例差，合并比例正态近似）；可给 `delta0`（零假设差值，默认 0）、`tail`、`alpha`
- 一次给出两组估计、差值、标准误、统计量、自由度、三个 p 值（双侧/左/右）、对应尾部临界值与 α 判定；Welch df **不取整**（取整会静默改变 p 值，`note` 明写）；合并方差口径带 `pooledVariance`、比例口径带 `pooledProportion` 供读者核对假设；比例口径在最小期望单元格 < 5 时提示近似不可靠；标准误为 0（两组全为同一结果）时报错而不是给出无意义的统计量
- 测试 50 → 59；覆盖率 86.97% → 88.12%（基线棘轮上调）；oracle 扩 D 区（`test/oracle/anchors.py`），t 尾概率在本区**改用 Simpson 数值积分**独立实现（与插件的连分式不完全贝塔不同算法），并与公开 t 表值（2.228138852 / 2.042272456 / 1.795884819）以及两种算法互检；`--check` 自检覆盖 p 值域、双侧 = 2×较小尾、Welch df < 合并 df、合并方差 = 自由度加权均值等不变量

## [0.2.0] — 2026-10-02
### Minor · R56
- [自主进化] R56 新增 hypothesis_test（单样本 z/t/比例检验）与 sample_size（目标误差限所需样本量）
- `hypothesis_test`：三种单样本检验——mean_z（σ 已知）/ mean_t（σ 未知，df = n−1）/ proportion（对 p0 的正态近似）；一次给出统计量、标准误、三个 p 值（双侧/左/右）、对应尾部的临界值与 α 判定；比例检验在 n·p0 < 5 时用 `note` 显式提示近似不可靠，不静默给 p 值
- `sample_size`：目标误差限 E 所需样本量——mean_z 闭式 n = (z·σ/E)²；proportion 可用 wald 闭式或 wilson（二分求 Wilson 半宽 ≤ E 的最小 n）；`p` 默认 0.5（最保守），越界与不可达目标报明确错误
- 测试 37 → 50；覆盖率 83.70% → 86.97%（基线棘轮上调）；oracle 迁移到 `test/oracle/anchors.py`（测试文件头 `ORACLE:` 标记，A/B/C 三区覆盖含 legacy 全部数值断言 + `--check` 公开表值自检）

## [0.1.3] — 2026-09-11
### Patch · R31
- [自主进化] 接入版本与覆盖率门禁（工具链）

## [0.1.2] — 2026-09-11
### Patch · R31
- [自主进化] 接入版本与覆盖率门禁（工具链）

## [0.1.1] — 2026-09-11
### Patch · R31
- [自主进化] 接入版本与覆盖率门禁（工具链）

