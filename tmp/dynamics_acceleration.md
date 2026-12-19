# OBF、biased 和 staggered dynamics 加速记录

本次改动覆盖 OBF MPS、biased SMC、reference MI、staggered observables 和 Lyapunov replay。下面记录实现、实测收益和验证边界。所有计时均来自本地 Julia 1.12.2，BLAS 使用单线程，已执行 JIT warmup。它们不能直接外推为 HPC 加速比。

**OBF MPS**

新增 `exm/Born_OBF/obf_array_mps.jl` 和 `exm/Born_OBF/obf_parity_mps.jl`，由 `Born_dynamics_mps.jl` 的可选 flags 启用。

- `--skip-identity-layers` 跳过零强度层的 tensor updates，保留每个 event 的 RNG draw、record 和 free energy。默认仍使用原有路径。
- `--array-mps` 用 real arrays 实现 local Pauli gates、canonical-center movement 和 compression。跨边界的 Kraus operator 以两个 product terms 传播，复用 contraction environments。
- `--parity-mps` 在 $X$ basis 中显式保持 $Q=\prod_jX_j=+1$，将 QR、density matrix 和 truncation 分成两个 virtual parity sectors。

Parity tensor 满足

$$
A^s_{q_l,q_r}\neq0\quad\Longrightarrow\quad s=q_l\oplus q_r.
$$

每对 virtual indices 唯一确定 physical bit，因而只存允许的矩阵元。两个 sector 合并 Schmidt spectra 后统一使用 `maxdim` 和 relative discarded-weight budget。sector dimensions 根据 spectrum 自适应变化，没有固定的每 sector 半维数约束。

当前 array backends 从 $|+\rangle^{\otimes L}$ 开始，支持 periodic OBF、real amplitudes、逐 event compression、`mindim=1`、`maxdim>0` 和 $10^{-14}\leq\mathrm{cutoff}<1$。Parity backend 返回的 packed tensors 使用 $X$ basis。它们是 example-level backend，没有替换 package 的通用 MPS API。

Born 路径保持旧版 compressed false-branch probability 和 complement convention。Fixed-record replay 使用选中 branch 的 norm。保留 14-layer order 和 terminal half-strength。有限 cutoff、有限 $\chi$ 下，不同 factorization 在近简并 Schmidt subspaces 附近可能产生不同误差。

`--lambda=VALUE` 选择 coupling，省略时 generation 保持 $\lambda=0$。Driver 另有以下修复。

- `pmap` 每次派发一个长 trajectory，改善负载均衡。
- 修复 collect 的 tuple 参数传递和函数名，自动发现已有 coupling directories。
- 创建 generation 目录，避免输出路径不存在。
- Collect 后处理只读取需要的 fields，避免加载整套 measurement records。
- 三种可选优化使用各自的 output root，保留原有 root 和 dataset keys。没有删除或重写既有数据。

**OBF benchmark**

下面比较未分块 Array MPS 和 Parity MPS，使用 seed 41、$\gamma=1/\sqrt2$、$\mathrm{cutoff}=10^{-12}$。计时包含 initialization、evolution、half-chain EE 和 final EE profile，不含 JLD2、worker startup 和 warmup。短程结果取重复运行中位数，完整轨迹为单次运行，两个 backend 在同一机器的独立进程中同时执行。

| $L$ | $\lambda$ | $\chi$ | Periods | Repeats | Array MPS | Parity MPS | 加速比 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 0.5 | 32 | 4 | 3 | 0.0797 s | 0.0486 s | 1.64 |
| 24 | 0.5 | 64 | 6 | 3 | 2.3061 s | 1.1735 s | 1.97 |
| 24 | 0.65 | 128 | 4 | 2 | 5.2780 s | 2.2338 s | 2.36 |
| 24 | $\operatorname{atanh}(0.999)$ | 200 | 3 | 1 | 14.2674 s | 5.5460 s | 2.57 |
| 24 | 0.5 | 64 | 192 | 1 | 101.5863 s | 55.1785 s | 1.84 |

完整 pair 的累计 allocations 从 95.61 GB 降至 54.48 GB。上轮原始 ITensorMPS benchmark 为 230.25 s、304.42 GB，跨轮次比较受机器负载影响。Allocations 为累计分配量，不等于 peak resident memory。

$L=24,\lambda=0.5,\chi=64,T=192$ 的两个 array backends 使用相同的 27,648 个 event outcomes，下一次 RNG draw 也相同。最大绝对差为 layer FE $1.401\times10^{-3}$、half-chain EE $7.311\times10^{-4}$、final EE $4.676\times10^{-4}$。Periods 24 至 190 上，完整 period 的 14 层 FE 之和除以二的均值相差 $5.51\times10^{-6}$，half-chain EE 均值相差 $1.93\times10^{-5}$。这些单 seed 结果不能界定 ensemble error。

对于 $\lambda=0$，跳过 scalar layers 的完整 $L=24,\chi=64,T=192$ 对照从 142.52 s 降至 18.87 s，outcomes 和 RNG 一致，最大 half-chain EE 差异为 $5.41\times10^{-5}$。

**Biased 和 staggered**

| 文件 | 改动及其作用 |
|---|---|
| `exm/Bulk_measure/biased/biased_monitored_dynamics.jl` | 将 serial particle update 放入 function barrier，使 inner loop 对实际数组类型专门化，保持 RNG 和 resampling 顺序。 |
| `exm/Bulk_measure/reference_pair.jl` | 按 fusion-path bit 直接插入 reference，保留原 normalization，并从四列 joint amplitudes 直接构造 reference RDM。 |
| `exm/Bulk_measure/biased/biased_corr_calculate.jl` | 使用共享 reference helpers，减少 extended basis 构造和排序。 |
| `exm/Bulk_measure/staggered/staggered_ssb.jl` | 共享 reference helpers，利用 pure reference branch 的互补 RDM spectrum 计算较小一侧的 entropy。 |
| `exm/Bulk_measure/staggered/staggered_ssb.jl` | 同层 commuting projectors 全部作用后统一 rank detection 和 QR，避免中间 QR 放大 nullspace roundoff。更新返回的 method 字符串。 |
| `exm/Bulk_measure/staggered/staggered_ssb_mps.jl` | 在 local three-site tensor 上计算候选 branch，只分解选中 branch，保持 truncation 前 probabilities。 |
| `exm/Bulk_measure/biased/biased_monitored_mps.jl` | 复用 local branch helpers，保留 SMC importance correction 和 discarded-weight diagnostics。 |
| `src/MPSMeasurement.jl` | 添加可选 scalar-layer 跳过路径，entropy profile 复用沿链移动的 canonical center。 |
| `src/Measurement.jl` | 更新 MPS API 的 keyword documentation 和有限 cutoff caveat。 |

| Task | 参数 | 修改前 | 修改后 |
|---|---|---:|---:|
| Biased exact SMC | $L=14,T=16,N_p=64$ | 2.744 s | 0.0431 s |
| Biased reference MI | $L=12,N_p=32$ | 1.426 s | 0.0176 s |
| Biased MPS | $L=10,\chi=16,N_p=3,T=4$，不计算 final observables | 0.360 s | 0.237 s |
| Staggered exact | $L=14,T=12$，含 final observables | 75.13 ms | 5.69 ms |
| Staggered reference MI | $L=14$，复用 warmup | 28.84 ms | 0.88 ms |
| Staggered projective Lyapunov | $L=12,T=48,k=5$ | 9.74 ms | 1.34 ms |
| Staggered MPS | $L=10,\chi=16,T=8$ | 0.519 s | 0.318 s |

修改前的 projective QR 在 seeds 327、1163 上可复现 `Unresolved leading QR flag`。整层 projection 后的 regression tests 均通过。Rank 仍由数值 tolerance 决定，返回的 leading flag 保留原有含义。

**验证范围**

`test/test_MPSPerformance.jl` 的 720 项 checks 已全部通过，包含新加的 56 项 parity checks。覆盖跨边界 operator、seeded Born sampling、fixed-record replay、输入 state 保持、global Schmidt budget、odd bond cap、空 sector 和 parity support。Parity state 展开后 odd global parity amplitudes 严格为零。

小系统 ED 对照覆盖 $L=8,10$、$\lambda=0.5,0.65,0.856,1.0$，每组 5 个 seeds。20 条 trajectories 的 records 全部一致，half-chain EE 最大绝对差约 $2.09\times10^{-6}$。测试保持有限 cutoff，没有据此宣称大系统收敛。

Biased tests 覆盖 exact tilted ensemble、SMC resampling、reference MI enumeration、threaded/serial consistency、physical QR normalization 和 ED/MPS agreement。Staggered reference tests 覆盖 two-reference 顺序、complex amplitudes、fixed records、sector spectra、projective rank loss 和 terminal convention。未运行完整 `Pkg.test()`。

Generation、collect 和 JLD2 读回使用两个 seeds 在临时目录中执行成功，包含 Distributed worker 的 backend 加载。`git diff --check` 通过。没有向 HPC 同步代码或提交 Slurm jobs。

**使用方式**

从 repository root 执行以下命令生成和 collect $\lambda=0.5$ 的 parity trajectories。

```sh
julia --project=. -p 16 exm/Born_OBF/Born_dynamics_mps.jl \
    2 24 7 64 1 100 --lambda=0.5 --parity-mps
julia --project=. exm/Born_OBF/Born_dynamics_mps.jl \
    1 24 7 64 --lambda=0.5 --parity-mps
```

输出位于 `exm/data/OBF/Born_dynamics_records_parity_mps/`。其他下游脚本若 hard-code 旧 root，需要显式选择新 root。这里没有改变其读取路径。

以下 validation commands 不依赖本地未提交的 benchmark artifacts。

```sh
julia --startup-file=no --project=. -e 'using LinearAlgebra; BLAS.set_num_threads(1); include("test/test_MPSPerformance.jl")'
julia --startup-file=no --project=. -e 'using LinearAlgebra; BLAS.set_num_threads(1); include("exm/Bulk_measure/biased/test_BiasedMonitoredDynamics.jl"); include("exm/Bulk_measure/biased/test_BiasedExtensions.jl")'
```

按用户要求，本 Markdown 放在默认被 Git ignore 的 `tmp/`，并作为单独的说明文件显式加入 commit。其余临时脚本、benchmark binaries 和 simulation data 不加入 commit。实现、driver 和 regression tests 随同说明提交至当前 `dev` branch。
