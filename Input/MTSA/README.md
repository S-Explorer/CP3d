# MTSA 碰撞验证

依据 Zhu & Hu (2023) 的第 2–4 节及附录 B，使用 CP3D 的显式 IBM 和 DEM 实现物理碰撞时间下的多时间步积分。PP 表示双球正向碰撞，PW 表示球与底部平壁的正向碰撞。

## 时间推进及碰撞模型

在每个 CFD 积分阶段内计算 `nSubF` 次流固耦合，每次流固耦合内计算 `nSubC` 次颗粒运动。压力 Poisson 方程在 CFD 积分阶段末尾求解。最后一次 IBM 子步使用投影后的流速计算颗粒流体力，其余 IBM 子步使用中间流速。

论文的名义时间尺度与输入对应为

$$
\Delta t_f=T_c/R_f,\qquad nSubF=R_i/R_f,\qquad nSubC=R_m/R_i.
$$

RK2 的两个积分阶段各占半个 CFD 时间步，因此实际 DEM 步长为 $ \Delta t_f/(2nSubF\,nSubC) $。AB2 采用整个 CFD 时间步，RK3 根据三个阶段的持续时间按 8:2:5 分配颗粒子步，以保持 DEM 步长一致。对于 RK3，实际每个流固耦合的 DEM 步数依次为 `8,2,5` 乘以 `ceil(nSubC/5)`。

MTSA 固定使用显式 IBM（`IBM_Scheme=0` 或 `1`），并在整个模拟中执行设置的流固及颗粒子步。`icouple=1`。颗粒速度采用 Euler 更新，位置按附录 B.8 使用更新后的速度积分。流体可以使用 AB2、RK2 或 RK3。验证输入默认采用 RK2、显式黏性项及 `IBM_Scheme=1`。

物理碰撞时间使用接触建立时保存的法向相对速度，接触结束后该历史记录释放。

$$
T_c=7.894\left(\frac{m_p^2}{E^{*2}\,u_{in}D_p}\right)^{1/5},\qquad
\frac{1}{E^*}=\frac{1}{\pi}\left(\frac{1+\nu_p^2}{E_p}+\frac{1+\nu_q^2}{E_q}\right).
$$

两种接触均采用线性弹簧阻尼模型，刚度含 $ T_c^2 $ 分母，阻尼系数含 $ T_c $ 分母。对不同尺寸的移动球，式 (17) 中的质量和直径分别取 $ 2m_{e,n} $ 与 $ 4R_{eff} $，使两个球的接触时间对称，并恢复等尺寸球的论文公式。PW 直接使用单球质量和直径。静态接触采用 `MinImpactSpeed` 下限，并保留原 CP3D 的重力静态重叠刚度下限。

MTSA 润滑力采用论文式 (8)–(10)。`LubCutoffPP`、`LubCutoffPW` 控制无量纲润滑截断间隙，`LubRoughnessPP`、`LubRoughnessPW` 控制粗糙度截断。`Klub_pp`、`Klub_pw`、`Lub_ratio`、`Ndt_coll` 是原 CP3D 耦合输入中保留的兼容参数。MTSA 的润滑力和接触时间由物理模型及新增参数确定。

## 编译及运行

在 CP3D 根目录执行：

```bash
bash make_MTSA.sh
```

同一个 `channelMTSA` 可运行 PP 和 PW。算例由 `MTSAOptions` 的 `CollisionTest` 选择，普通模拟取 0，PP 取 1，PW 取 2。规定速度仅施加于 ID=1 的颗粒，到达释放间隙后按受力运动，释放状态随颗粒迁移并写入 Restart。

本目录已提供两组论文尺度的 MTSA 输入：

| 目录 | 标称论文 St | 按输入计算的 St | 网格 | 物理碰撞时间/s |
|---|---:|---:|---|---:|
| `PWF4C40` | 152 | 152.10 | 256 × 512 × 256 | 1.912208e-5 |
| `TPC` | 34.3 | 38.55 | 120 × 480 × 120 | 1.050682e-4 |

两组均采用钢颗粒的 $ E=200\,\mathrm{GPa} $、$ \nu=0.3 $、$ e_{n,d}=0.97 $、$ e_{t,d}=0.34 $。PP 的论文表 3 中速度 0.158 m/s 对应标签 34.3，但依据给出的密度、直径及黏度计算的 St 为 38.55。生成器保留论文表中的速度及属性，同时在 `case.json` 记录独立计算的 St。

```bash
bash Input/MTSA/run_case.sh Input/MTSA/PWF4C40
bash Input/MTSA/run_case.sh Input/MTSA/TPC
```

默认 4 × 4 MPI 分解。可在命令后指定 `MPI_ROWS MPI_COLS`，例如 `.../TPC 2 4`。脚本也接受 `MTSA_EXE` 环境变量指定可执行文件。

## 论文验证矩阵

`prepare_cases.py` 生成独立的 CFD、ACM 输入、初始颗粒坐标以及实际参数清单。新算例目录必须尚不存在。

| 算例 | $ R_f $ | $ R_i $ | $ R_m $ | nSubF | nSubC |
|---|---:|---:|---:|---:|---:|
| REF | 8 | 8 | 40 | 1 | 5 |
| S1 | 16 | 16 | 80 | 1 | 5 |
| S2 | 2 | 2 | 40 | 1 | 20 |
| MTSA | 1 | 4 | 40 | 4 | 10 |

从根目录生成两个 St 的四组对照算例：

```bash
conda activate aoe
for kind in PW PP; do
  for variant in REF S1 S2 MTSA; do
    python Input/MTSA/prepare_cases.py "$kind" "$variant" "Input/MTSA/runs/${kind}_${variant}"
  done
done
```

使用 `--paper-st` 可选择表 2 中的 PW 标签 `6, 15, 27, 60, 100, 152, 193, 742`，或表 3 中的 PP 标签 `12.7, 21.5, 34.3, 52.7, 135.2, 345`。例如：

```bash
python Input/MTSA/prepare_cases.py PW MTSA Input/MTSA/runs/PW27_Ri4 --paper-st 27 --resolution 30
python Input/MTSA/prepare_cases.py PP MTSA Input/MTSA/runs/PP135_Ri8 --paper-st 135.2 --ri 8 --rm 80
```

`--rf`、`--ri`、`--rm` 可独立设置时间尺度参数，须满足两个子步数为正整数。`--resolution` 可选择颗粒直径上的网格点数，论文采用 20 和 30。`--velocity` 可指定入口速度，碰撞时间会重新计算。

## 干碰撞及快速联调

`--mode dry` 从接触前很短的间隙开始，以指定速度进行干碰撞，颗粒积分关闭流体力和润滑力，使用较小的均匀网格。该模式直接验证接触力、碰撞时间、恢复系数及 MPI 动量守恒。

```bash
python Input/MTSA/prepare_cases.py PW MTSA Input/MTSA/runs/PW_dry --mode dry
python Input/MTSA/prepare_cases.py PP MTSA Input/MTSA/runs/PP_dry --mode dry
bash Input/MTSA/run_case.sh Input/MTSA/runs/PW_dry
bash Input/MTSA/run_case.sh Input/MTSA/runs/PP_dry
python Input/MTSA/analyze_collision.py Input/MTSA/runs/PW_dry Input/MTSA/runs/PP_dry --check-dry
```

`--mode quick` 在紧邻接触处给颗粒初始速度，保留 IBM 及润滑力，用于检查湿碰撞耦合。初始流体为静止状态，与论文从远处平滑加速的初始条件不同。论文的湿恢复系数对比应采用默认 `--mode paper`。

## 结果分析与续算

`ACM/Results/Collision_0001.dat` 和 PP 的 `Collision_0002.dat` 包含物理时间、颗粒坐标、线速度、角速度、接触力和流体力。`TraceEvery` 为 DEM 子步采样间隔。算例生成时干碰撞每个 DEM 子步采样，论文尺度湿碰撞默认每个流固耦合子步采样。`analyze_collision.py` 根据颗粒表面间隙的零交叉确定碰撞时间、最大重叠量和恢复系数。湿碰撞还按论文采样频率 PW 500 Hz、PP 100 Hz，提取首次接触前后相应时间的速度。若采样区间未覆盖，报告的湿恢复系数为 null。

```bash
python Input/MTSA/analyze_collision.py Input/MTSA/runs/PW_REF Input/MTSA/runs/PW_MTSA --plot PW_comparison.png
```

`--check-dry` 要求干碰撞恢复系数相对误差小于 0.1%、碰撞时间相对误差小于 3%，PP 的相对动量误差小于 $ 10^{-10} $。可以使用 `--tolerance` 修改恢复系数容差。

CFD 与 DEM 的 Restart 文件均使用 CFD 步号命名。续算时两份输入均设置 `RestartFlag=T`，CFD 的 `ifirst` 设置为保存的步号加 1，并设置新的 `ilast`。`MTSAStateFor*` 保存真实模拟时间以及 AB2 的前一流固子步长。轨迹会自动截断至续算起点，接触历史及颗粒释放状态从 Restart 中恢复。

## 实际验证结果

使用 GNU Fortran/OpenMPI，开启数组边界检查和浮点异常捕获，在 $ D_p/\Delta x=4 $ 的小网格进行干碰撞测试。下表为恢复系数及相对目标 0.97 的误差。

| 算例 | PW 恢复系数 | PW 误差 | PP 恢复系数 | PP 误差 |
|---|---:|---:|---:|---:|
| REF | 0.970721 | 0.07428% | 0.969981 | 0.00192% |
| S1 | 0.969994 | 0.00058% | 0.970364 | 0.03751% |
| S2 | 0.970721 | 0.07428% | 0.969981 | 0.00192% |
| MTSA | 0.970721 | 0.07428% | 0.969981 | 0.00192% |

MTSA 的测得碰撞时间与理论时间之比为 0.999745。双进程跨 MPI 边界 PP 碰撞的恢复系数为 0.969981，相对动量误差约 $ 6.58\times10^{-16} $。PW 在首次碰撞过程中写入 Restart 后继续计算，粒子轨迹与连续计算一致。

单进程 PW 的 AB2 与 RK3 干碰撞恢复系数分别为 0.969922 和 0.970484，相对误差分别为 0.00806% 和 0.04986%。AB2 自适应 CFL 测试的 DEM 步长随 CFD 步长正确变化。双进程 PP 测试中，颗粒跨子域时规定速度也能正常释放。原 `channelACM` 编译通过。

短程湿碰撞 PP/PW 均完成首次接触与回弹。另在较远的初始间隙下延长小网格湿测试，PW 根据实际入射速度计算的物理碰撞时间与测量时间之比为 0.999705，且成功提取论文定义的采样湿恢复系数；PP 在该自由运动测试窗口内尚未闭合间隙。完整论文网格的湿碰撞精度、与图 6/9 的定量对照以及计算效率对比仍需在计算节点完成。
