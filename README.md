# 从焦散图案到水波相控阵：MATLAB 数值模拟

> **项目状态：研究性质的数值原型（work in progress）**  
> 本项目尝试先根据目标焦散图案反求水面形貌，再用外围活塞式相控阵激发线性水波，使水面在指定时刻接近目标形貌，最后利用独立的斯涅尔光线追迹检验焦散成像。  
> **建议新同学先运行内置单波 Demo，不要上来就跑校徽全部频谱。**

## 1. 这套程序在做什么？

想象水面是一块随时间变化的“透镜”：从上方射入的平行光穿过起伏水面，在水底形成明暗相间的图案（焦散）。我们希望反过来设计，让它在某个时刻投影出指定图案，例如同心圆或校徽。

整个计算过程分成下面几步：

```text
目标黑白图案（如 fudan_logo.png）
  ↓ 光学逆设计
目标曲面 h(x,y) → target_surface.mat
  ↓ 2D FFT + 镜像延拓（Stage 1–2）
波矢、振幅、相位 → stage12_fft_results.mat
  ↓ 造波器驱动设计（Stage 3）
三角形/正方形外围的每块活塞 q_j(t)
  ↓ Green 核传播模拟（Stage 4）
实际模拟水面 → stage34_results.mat
  ↓ 水池一次反射近似 + 斯涅尔光线追迹（Stage 5–6）
水底黑白焦散图、前后时刻焦散图/GIF → stage56_results.mat
```

要点：**光学设计、傅里叶分解、相控阵驱动和最终光学验证是不同步骤。** 任何一步的误差都不能直接当成整个系统的误差。

## 2. 环境要求与最快上手

- **MATLAB R2019b 或更新版本**（代码使用脚本内局部函数、`tiledlayout`、`scatteredInterpolant` 等；主要使用基础 MATLAB 函数）。
- 建议内存充足；阵元数、傅里叶分量数、光线数和动画帧数增加后，运行时间与内存开销会明显增大。
- 将要运行的 `.m` 文件及其输入文件放在 **MATLAB 当前工作文件夹（Current Folder）**，或相应设置 MATLAB 路径；文中相对路径均相对于当前工作文件夹。
- 程序使用米、秒等 **SI 单位**进行水波计算，图中常以 mm 显示；光学程序的原始曲面变量 `h`、`xs`、`ys` 使用 **mm**，导出时要转换成 **m**。

### 2.1 只想先看到水波（无需任何图片）

打开 `waterwave_array_stage34_piston_viz_fixed.m`，确认顶部参数：

```matlab
P.inputMode = 'demo';
P.demo = 'single';                  % 也可改为 'two' 或 'mixed'
P.driveStrategy = 'independent';    % 每块挡板独立优化
P.elementsPerSide = 36;
P.showPistonAnimation = true;
```

运行脚本。你会看到目标水面、阵列正向模拟、误差以及挡板运动等图；同时生成 `stage34_results.mat`。

接着可运行 `waterwave_array_stage56_caustic_fast_gif.m`（它默认读取该 MAT 文件），查看水面进一步形成的折射焦散，以及目标时刻前后的焦散序列。第一次运行建议保留快速预览设置。

### 2.2 想从校徽一路运行到最终焦散

1. 准备 `fudan_logo.png`（或修改光学代码中的图片路径）。
2. 运行 `caustic_mapping_demo_7_fullFrame.m`，得到光学设计的目标曲面 `h(x,y)`；**此脚本默认不会自动生成 `target_surface.mat`，需按第 4 节增加导出代码**。
3. 运行 `waterwave_array_stage12_fft_mirror.m`，读取 `target_surface.mat`，输出 `stage12_fft_results.mat`。
4. 运行 `waterwave_array_stage34_piston_viz_fixed.m`，切换 `P.inputMode='fft'`，从频谱计算挡板驱动，输出 `stage34_results.mat`。
5. 运行 `waterwave_array_stage56_caustic_fast_gif.m`，读取 `stage34_results.mat`，输出黑白焦散图、时序图和 GIF。

> 第一次跑校徽推荐 `P.maxModes=12`，这**只代表 12 对主导波矢的近似水面**，不能等同于重建完整校徽。频谱遗漏误差是单独的一项。

## 3. 每个程序/文件是做什么的？

下表按你筛选的“最终使用版本”整理。文件名看起来相近时，优先用表格中标注的主线版本。

| 文件 | 用途与重要输出 | 何时运行 |
|---|---|---|
| `caustic_mapping_demo_7_fullFrame.m` | **光学逆向设计**。根据同心环或图片目标，迭代光线映射、重建折射曲面，展示 **Isoparametric Lines**，用独立斯涅尔追迹生成黑白焦散 | 整套流程的起点；若已有目标曲面，可跳过 |
| `waterwave_array_stage12_fft_mirror.m` | **Stage 1–2**。对目标曲面做二维 FFT；镜像延拓减少周期拼接处跳变；保留重要波矢、计算高度/梯度重建误差；可选水波色散分析。输出 `stage12_fft_results.mat` | 从真实曲面生成频谱时 |
| `waterwave_array_stage34_piston_viz_fixed.m` | **Stage 3–4 主程序**。设计三角形或正方形离散挡板运动，计算各块活塞的驱动，基于 Green 核进行水波正向模拟；展示挡板动画。输出 `stage34_results.mat` | 最先推荐的 Demo，也是校徽造波主程序 |
| `waterwave_array_stage56_caustic_fast_gif.m` | **Stage 5–6 主程序（加速版）**。一次镜像反射近似、独立 Snell 焦散，生成目标时刻附近若干帧并导出 GIF。输出 `stage56_results.mat` 和 `caustic_sequence.gif`（默认单行时） | Stage 3–4 之后运行 |
| `waterwave_array_stage56.m` | Stage 5–6 **基础版**，有反射与目标时刻的焦散图，但**没有**后加的快速时间序列/GIF 功能 | 看基础计算、与新版对照时 |
| `waterwave_array_stage34_case.m` | 将 Stage 3–4 封装为可传入参数的函数，以便不同方案分别重新求解活塞驱动 | 批量参数扫描时；平时不用单独跑 |
| `waterwave_array_stage56_sweep.m` | 批量比较正三角形、正方形、不同阵元数量和有效孔径。依赖 `waterwave_array_stage34_case.m` | 可选的扩展研究 |
| `verify_fixed_phase_green.m` | **独立理论一致性检验**。验证固定相位驱动：固定孔径增加阵元数，及固定间距增大孔径；不需要校徽或其他阶段输出 | 想理解“为什么加密阵元不等于消除孔径误差”时 |
| `caustic_mapping_demo_1122.md` | 光学程序的阶段说明或补充笔记（如仓库包含该文件） | 需要进一步理解光学部分时 |

**已有的几个 `.mat` 和 GIF 通常是运行结果，不是必须下载的源代码**：`target_surface.mat` 是光学曲面导出，`stage12_fft_results.mat` 是频谱结果，`stage34_results.mat` 是阵元驱动/水波结果，`stage56_results.mat` 是最终分析结果，`caustic_sequence.gif` 是展示用动画。它们可以放在单独的 `results/` 文件夹，不必全部提交到 GitHub。

**注意：** 当前筛选的 `verify_fixed_phase_green.m` 原版曾在末尾保存 `struct(...)` 时因 cell 数组长度不同而报错；前面的检验数值与图像不受影响。建议使用已修复的 `verify_fixed_phase_green_fixed.m` 替换/保留为发布版本，或将原文件末尾改为 `Rtest=struct(); Rtest.field=...` 逐字段赋值后再公开。不要把该原版直接标为“完全通过测试”。

## 4. 第一步：光学程序如何用？

### 4.1 运行同心圆或校徽

打开 `caustic_mapping_demo_7_fullFrame.m`，在开头 `User-editable parameters` 修改：

```matlab
P.targetMode = 'image';             % 'rings' 为四个同心环；'image' 为输入图片
P.targetImageFile = 'fudan_logo.png';
P.N = 128;                         % 网格分辨率（更高通常更慢）
P.targetContrast = 0.20;           % 目标图案亮暗调制强度
P.targetOuterRadius_mm = 45;       % 校徽外圆支持区半径
P.showMappingProgress = true;      % 显示等参数线的迭代变化
P.mapDisplayMagnification = 12;    % 仅绘图放大映射位移，不改变计算
P.rayOversample = 4;               % 独立光线追迹采样密度
```

程序先优化“从屏幕点反推出光线入射位置”的映射，再用 Poisson 型曲面求解恢复高度，最后独立做折射光线追迹。**黑白图是由追迹光线在屏幕上的落点统计生成的**，不是直接把目标图片复制过来。

### 4.2 导出下一阶段真正需要的水面

Stage 1 需要的是**实际设计出来的曲面高度**，不是目标图片 `C(u,v)`。在光学脚本**最后的局部函数定义之前**、曲面 `h` 已经计算完成后，加入下面这段（原仓库中也可保留为说明文件）：

```matlab
% Optical code h, xs, ys are in mm; water-wave code uses metres.
eta_target = double(h) * 1e-3;
x = double(xs(:)') * 1e-3;
y = double(ys(:)') * 1e-3;
eta_target = eta_target - mean(eta_target(:));
save('target_surface.mat', 'eta_target', 'x', 'y');
```

应满足：`eta_target` 为 `Ny × Nx` 的二维高度矩阵；`x`、`y` 为单调递增的米制坐标向量，**矩阵第一行对应最小的 y**。没有正确导出时，下一个脚本会提示缺少输入文件。

## 5. 第二步：目标水面 FFT（Stage 1–2）

打开 `waterwave_array_stage12_fft_mirror.m`：

```matlab
P.inputMode = 'mat';                    % 'demo' 可以不依赖输入文件先测试
P.inputFile = 'target_surface.mat';
P.fftExtension = 'auto';                % MAT 输入时默认 mirror，Demo 默认 none
P.edgeTaperFraction = 0;               % 不希望修改原成像区就保持 0
P.keepScoreFraction = 0.995;           % 保留累计加权谱评分的 99.5%
P.maxComponents = 5000;                % 最多保留多少对独立波矢
P.fftOnly = true;                      % 只做 FFT，足以供 Stage 3–4 使用
P.outputFile = 'stage12_fft_results.mat';
```

### 为什么要镜像延拓？

`fft2` 在数学上相当于把输入矩形区域**周期重复**。如果左右/上下边缘高度对不上，拼接处就会有突然跳变，频谱中可能出现很多并非目标水面本身的高频成分。镜像延拓是在原曲面四周接上镜像，从而使周期拼接处的**高度**连续；原始成像区内的高度不被改变。

这不是说所有高频都不真实，也不保证一阶导数处处光滑。程序会输出高度、梯度、曲率等重建误差，其中**梯度尤其重要，因为折射方向依赖水面法向**。

### 运行结果

输出文件 `stage12_fft_results.mat` 中保存结构体 `R`，主要包含原始/重建曲面、波矢、波幅、相位及误差。Stage 3–4 会读取它。

## 6. 第三步：计算每块活塞怎样振动（Stage 3–4）

打开 `waterwave_array_stage34_piston_viz_fixed.m`，输入校徽频谱时：

```matlab
P.inputMode = 'fft';
P.inputFile = 'stage12_fft_results.mat';
P.maxModes = 12;                         % 先选 12 对主导波矢，勿直接上几千对
P.geometry = 'triangle';                % 或 'square'
P.arrayInradius = 0.115;                % 三角形内切圆半径，单位 m
P.elementsPerSide = 36;                 % 每条边的离散活塞数量
P.apertureGuard = 0.025;                % 有效造波孔径的附加覆盖长度，单位 m
P.driveStrategy = 'independent';        % 'uniform'：固定相位 + 统一复增益
P.driveRidge = 1e-3;                    % 独立驱动反演的正则化强度
P.showPistonAnimation = true;
P.savePistonAnimation = false;          % 需要 GIF 再改为 true
P.outputFile = 'stage34_results.mat';
```

默认正三角形内切圆半径为 115 mm，对应每边约 **398.4 mm**，但一个波矢通常只用其中一段有效孔径，**不是所有 108 块活塞同时负责同一列波**。

### 两种驱动方式怎么选？

- **`uniform`（固定相位）**：按照目标平面波的波矢直接给定各阵元相对相位，只整体校准振幅与相位。适合解释基本原理、检验理论极限。
- **`independent`（独立优化）**：先计算每块活塞在目标区域各点产生的波，再用正则化最小二乘分别求每块活塞的复振幅。对有限孔径通常更准确，但计算更大。

两种方法都仍然是**活塞式挡板的水平位移驱动**，不是把活塞替换成其他机械装置。

### 挡板动画调节

```matlab
P.pistonTimeView = 'focus';
P.pistonCyclesToShow = 4;
P.pistonFrameCount = 120;
P.pistonMagnification = 200;            % 仅视觉放大位移
P.pistonBoardThickness_mm = 2.5;        % 仅视觉上的挡板粗细
P.pistonSide = 'auto';                   % 自动选振动最明显的边
P.savePistonAnimation = true;           % 输出 piston_array_motion.gif
```

位移只有零点几毫米，而阵列宽达几百毫米，所以**动画将挡板运动放大显示**；请不要把显示放大倍数当作真实物理位移。

### 命令行里几个 RMS 是什么？

假设 `full` 是完整目标曲面、`selected` 是只保留 `maxModes` 个波矢直接相加得到的理想曲面、`driven` 是由活塞驱动通过传播模型生成的曲面：

| 输出 | 意思 |
|---|---|
| `target spectral omission RMS` | `selected` 与 `full` 的差：**傅里叶分量截断误差** |
| `Ideal selected-mode vs full target RMS` | 同一项截断误差的另一种输出（不是新的误差） |
| `Driven surface vs selected-mode target RMS` | `driven` 与 `selected` 的差：**阵列重建误差** |
| `Driven surface vs full target RMS` | `driven` 与 `full` 的差：**相对于完整目标的总误差** |

所以“相控阵重建误差很小”并不保证“完整校徽已经生成”：可能还保留得不够多波矢。

## 7. 第四步：看最终水底焦散、前后时刻与 GIF（Stage 5–6）

打开 `waterwave_array_stage56_caustic_fast_gif.m`，它需要上一步生成的 `stage34_results.mat`，并且**不需要重新优化阵元驱动**。

```matlab
S.inputFile = 'stage34_results.mat';
S.enableReflections = false;              % 先看无反射；需要时改 true
S.optics = true;
S.opticalIndex = 1.33;
S.screenDepth_m = 0.100;
S.screenWidth_m = 0.100;
S.opticalSequence = true;
S.opticalSequenceFrameCount = 13;        % 奇数帧：中间一帧是 t_*
S.opticalSequenceStep_s = 0.02;          % 相邻帧的物理时间差，单位 s
S.opticalSequenceGridStride = 2;         % 快速预览；最终精度可设为 1
S.opticalSequenceRayOversample = 3;      % 快速预览；最终精度可设为 5
S.opticalSequenceShowDirect = true;
S.opticalSequenceShowReflected = false;
S.opticalSequenceSaveGIF = true;
S.opticalSequenceGIFFile = 'caustic_sequence.gif';
S.opticalSequenceGIFDelay_s = 0.20;      % GIF 播放间隔，不是物理时间间隔
```

- **Figure 8**：目标时刻的目标水面、无反射水面、一次反射后的水面及其差别。
- **Figure 9**：同一目标时刻，把这些水面用独立的斯涅尔定律再次追迹成黑白焦散图。
- **Figure 9b**：以目标时刻 `t_*` 为中心，显示前后 13 帧的焦散演化；可以直接输出 GIF。运行后默认文件名为 `caustic_sequence.gif`；如同时输出直接波与反射波两套序列，程序会给文件名加后缀。

这里的“独立光学验证”指：**它重新从计算出的水面高度和梯度求折射光线落点**，不再直接沿用第一阶段设计好的光线映射。

### 为什么时间序列算得慢？

直接计算时，需要对每个时间帧、每个阵元、每个网格点求传播贡献，最耗时的是 Hankel 函数。加速版会复用不随时间改变的 Green 核，并按网格块计算。快速预览参数能降低计算量，但也可能让图像细节有所损失。

### 为什么灰度图可能偏暗？

少数非常亮的像素可能把统一灰度上限抬得很高。新版提供：

```matlab
S.opticalSequenceDisplayPercentile = 99.0;
S.opticalSequenceDisplayGamma = 0.70;
```

这是**展示用**的灰度调整，不改变原始光强或数值误差。时间序列各帧仍使用共同的显示范围，方便比较。

## 8. 可选：检验固定相位理论、做阵列参数扫描

### 8.1 固定相位与 Green 核的一致性

`verify_fixed_phase_green.m` 不需要其他程序输出，使用一个单平面波验证两个问题：

1. **固定孔径，增加阵元数量**：看离散阵元求和能否收敛到有限长度的连续积分。
2. **保持阵元间距，增加阵列长度**：看有限孔径的平面波误差是否减小。

它不是校徽实验；与主线中的多波瞬态模拟分开，便于检验模型自身。发布时记得先修复第 3 节所述原版保存结果的 `struct` 问题。

### 8.2 阵列配置扫描（可选）

`waterwave_array_stage56_sweep.m` 会调用 `waterwave_array_stage34_case.m`，分别**重新优化**三角形/正方形、不同阵元数量和孔径下的驱动，比较误差及最大活塞位移。默认测试 `demo='single'`，如需校徽，需要同时修改该脚本顶部的 `inputMode='fft'`、`inputFile` 和 `maxModes`。

## 9. 简要原理：不需要先学完整流体力学

### 9.1 傅里叶分解

一个复杂曲面可以近似写成多列平面波之和：

\[
\eta(x,y,t_*)\approx\sum_m A_m\cos(k_{xm}x+k_{ym}y+\phi_m).
\]

由于真实水面高度是实数，正、负波矢的傅里叶系数满足共轭对称，可以只保存独立的一半。

### 9.2 色散关系

采用线性、无黏、无旋的有限水深纯重力波模型：

\[\omega^2=gk\tanh(kd).\]

它回答“给定波长，波应以多快的频率振动”，而不是直接决定某块活塞的位移。

### 9.3 活塞、Green 函数与传播矩阵

把每块活塞想成一个可以单独振动的造波源。Green 函数描述“这块活塞以单位复振幅运动时，观察点会出现什么样的水波”。程序采用二维出射偶极 Green 核的**简化辐射模型**，并加上有限宽度、方向和有限水深活塞传递系数修正。

若成像区有 `N` 个采样点、阵列有 `M` 块活塞，则

\[
\underbrace{\boldsymbol\eta}_{N\times1}=
\underbrace{D}_{N\times M}
\underbrace{\boldsymbol Q}_{M\times1}.
\]

**矩阵 `D` 的一行对应一个成像点，一列对应一块活塞**；`D(i,j)` 是第 `j` 块活塞在第 `i` 个观察点的复响应。

- **正向传播**：知道 `Q`，计算 `D*Q`，得到水面。
- **逆向求解**：知道希望的水面，反过来求 `Q`，必要时加入正则化避免驱动过大。

对于无限长连续的直线造波边界，固定相位驱动能产生理想平面波；但阵列长度有限时会存在孔径误差。因此“只加密阵元”和“增加有效孔径”不是同一件事。

### 9.4 折射焦散

水面不是直接印出图案，而是通过局部**斜率/法向**改变每束光的传播方向。Stage 6 使用矢量斯涅尔定律，将均匀入射光追迹到下方固定屏幕，并根据落点分布统计光强。

## 10. 模型假设、结果可信范围与待办

**请特别注意：这是研究原型，不是已完成的真实水槽实验。**

- 水波按线性纯重力波处理；不求解完整 Navier–Stokes 方程，不考虑黏性、非线性、表面张力及真实机械驱动误差。
- Stage 4 使用**简化的出射偶极 Green 核**，不是严格求解每个有限宽度活塞的三维流体边值问题。逆向优化和正向模拟使用同一个核，所以两者一致并不等于真实实验精度。
- 时间包络主要按群速度传播的近似处理，不是完全色散的宽带瞬态求解。
- Stage 5 仅采用**四面矩形池壁的一次镜像反射近似**，忽略多次反射和池壁反馈。
- Stage 6 是几何光学折射，不包含衍射、吸收或 Fresnel 反射损耗。光强可为了比较进行平均亮度校准；Gamma 仅影响显示。
- 已有单平面波测试中，在当前模型下通过独立优化及扩大孔径将高度误差降到约 **0.37%**；这不是对完整校徽或真实装置的普遍精度保证。
- 校徽的镜像 FFT 测试曾达到高度重建相对 RMS 约 **0.129%**、梯度约 **1.445%**（保留 4603 对独立波矢）；这仅衡量频谱重建，不包含相控阵传播误差。
- 真正全面评估校徽还需要提高 `P.maxModes`，对数值收敛、运行时间、反射、以及最终 Snell 图像进行系统检查。

## 11. 常见问题

**Q：显示“找不到 `target_surface.mat`”？**  
A：先运行光学程序并按第 4 节导出，或者将 Stage 1 改成 `P.inputMode='demo'` 测试。

**Q：为什么校徽的 Stage 3–4 结果看起来不像完整校徽？**  
A：默认只选 12 对波矢，仍有频谱遗漏误差；应先比较 `selected` 与 `full`，再逐步增大 `P.maxModes`。

**Q：为什么阵元从 36/边加到几千/边，误差可能不变？**  
A：固定阵列长度只会让离散求和更接近**有限孔径的连续积分**；有限孔径本身造成的偏差不会自动消失。

**Q：为什么动图里挡板移动得很夸张？**  
A：`P.pistonMagnification` 只是绘图比例，并不改变真实的活塞驱动位移。

**Q：为什么 GIF 动画的播放速度不等于水波真实速度？**  
A：`S.opticalSequenceStep_s` 是两张物理计算帧的时间差，`S.opticalSequenceGIFDelay_s` 是播放器每帧等待的时间，两者独立。

**Q：可以把 `.mat` 文件直接删掉吗？**  
A：如果只是可重新运行得到的中间结果，可以不提交版本库；但运行下一阶段前，它所依赖的 MAT 文件必须仍在对应路径。

## 12. 如何参与与引用

建议每位同学先从单波 Demo 修改参数，不要直接改传播核；需要比较方法时记录 MATLAB 版本、脚本版本、输入图片/曲面、主要参数、输出 RMS 和是否开启反射。提交改动时说明“改变了物理模型”还是“仅优化计算/可视化”。

**开源前请先检查以下事项：**

1. 确认代码及图像可以公开，包括校徽文件的使用授权；不确定时只公开代码和自己有权发布的示例数据。
2. 建议添加 `LICENSE`。例如希望他人容易复用代码，可以在征得合作作者同意后选择 MIT License；**GitHub 仓库设为 Public 不等于自动授予开源许可证**。
3. 不要上传任何未经许可的论文全文 PDF、个人信息、包含保密内容的数据。
4. 项目代码、研究成果与相关论文的正式引用信息可在后续补充；不要把本仓库当作所参考论文的官方实现。

---

**推荐学习顺序：** 先跑 `stage34` 的 `single` → 看懂固定相位与独立优化 → 再看 `stage12` 的 FFT → 最后从光学曲面输入完整跑到 Stage 6。这样比一次性理解全部数值细节容易得多。
