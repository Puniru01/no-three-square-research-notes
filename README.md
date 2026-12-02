# 平方棋盘上的中心对称无三点共线集

项目分支要求对每个偶数 $k\ge4$，在边长 $n=k^2$ 的整数棋盘上找到关于盘心对称的无三点共线集 $T$，满足 $|T|>3k^2/2+15k/16$。坐标从零开始。取 $T$ 的左半边，每条左割线都避开右侧反射像，就得到题目所需的构造。这里公开截至 2026-12-02 的阶段结果，供独立复算。全称命题仍然开放。[平台题目](https://www.movan.tech/goldbach/api/task?lemma=L-no-three-in-line-cut-d06196430315b1f77d57ebcf)

## 36 份整数坐标

从 4 到 72 的每个偶数都有严格达标的证书，另有 $k=108$。每份 JSON 的 `left` 存左半棋盘的实际坐标，对每点 $(x,y)$ 加入 $(n-1-x,n-1-y)$ 即可恢复全盘。[坐标目录](coordinates)

在 $k=108$ 的 $11664\times11664$ 棋盘上，构造保留居中模双曲线上的 17488 个旧点，再加入 96 对曲线外反射点，得到 **17680 点**，门槛为 17597.25。两倍居中坐标为 $X=2x-n+1, Y=2y-n+1$，旧曲线为 $XY\equiv2\pmod{2917}$。这个固定旧集有 128 对单独可加的点，精确搜索给出的同时可加上限是 96 对。全盘验证涉及 156282360 个无序点对。[完整坐标](coordinates/k108.json) · [固定旧集增补算法](checks/ring_packing.py)

在 $k=48$、模数 577、层值 5 时，翻转六个分量的选点方向能得到 64 份同为 3448 点的旧集。恰有 32 份可以通过保留旧点、添加新点达到门槛。每份的最优增补从 20 至 37 对不等。编号 28 达到 3522 点。[逐项结果](notes/ORIENTATIONS_K48.txt) · [对应坐标](coordinates/k048.json)

## 无界参数上的纸面推导

- 设 $F_R(n)$ 为满足盘心反射对称的无三共线集最大点数。对每个充分大的偶数 $k$，笔记推得 $F_R(k^2)\ge 3k^2/2-O(k^{1.05})$。在密度一的偶数上，误差可换成 $O_\varepsilon(k^{0.73+\varepsilon})$，在一个正下密度子集上可换成 $O(k^{0.476})$。证明使用四周期构造及列明的素数分布定理。[推导与文献](notes/SQUARE_TRANSFER.txt)
- 设 $p\equiv1\pmod{24}$ 为素数，$n=4p+b$ 为偶数，$b\to\infty$ 且 $b=o(p)$。同时更换互相关联的四组整数代表，可以取得至少 $6(p-1)+(227/3456-o(1))b$ 个点。取 $k=2(\lceil\sqrt p\rceil+1)$，则 $n=k^2$、$b$ 与 $k$ 同阶。相比居中嵌入的原有 $6(p-1)$ 点构造，净增量与 $k$ 同阶，所得保证仍低于 $3k^2/2$。[换点证明](notes/OUTER_WINDOW_PROOF.txt) · [有限表复算](checks/outer_gain.py)
- 对素数 $p>3$、偶边长 $3p\le n\le6p$，任一非零居中层 $XY\equiv c\pmod p$ 对 $T$ 至多贡献 $3n/2$ 点。故平方盘达标须在这条曲线外取严格多于 $15k/16$ 点。笔记给出三至四周期的容量计数及后续细化、四至六周期的局部表上界。[三至四周期](notes/FREE_LIFTS.txt) · [四至五周期的细化](notes/OUTER_WINDOW_PROOF.txt) · [四至六周期](notes/BOUNDARY.txt)
- 三至四周期的两层构造能安排第二层的一批反射对，使任意两新点的连线在真实棋盘上避开整条旧曲线。剩下的费用来自一个新点与两个旧点共线时需要删除的旧点。现有估计还无法保证无穷多个偶数平方严格过线。[两层筛选](notes/TWO_LEVEL_SIEVE.txt) · [删点估计](notes/RADIAL_AND_PAID.txt)

四周期六点图案及其方向自由度已有公开来源。这里把它用于实际盘心和平方边长，并记录有限构造、变宽窗口和增补计算。渐近结论供数学复核，目前没有本题的完整 Lean 证明。研究和计算使用了 ChatGPT Pro 与 Codex。[cedar_conics 与 lattice_lift_research 的原文](https://rstation.ai/problems/no_three_in_line/papers/38)

## 复算

从仓库根目录运行下列命令，使用 Python 3 标准库。去掉第一个命令末尾的文件名即可检查全部 36 份。大盘需要遍历全部点对，运行时间随点数平方增长。

```sh
python verify.py coordinates/k048.json
python checks/outer_gain.py --table --board 673 245 12
```

核验器检查坐标范围、重复点和整数形式的严格不等式。对每个点，它把指向字典序在后各点的方向按最大公因数约分。出现共线三点时，从其中最小点出发的两个方向必然相同。可先编译 `checks/CheckDirections.cs`，再用 `python verify.py --checker 路径` 将点对循环交给该可执行文件。每个参数的实测点数和检查量见[复核输出](verification.txt)。

推导原稿保留了研究时的目录名。同名证明节选在 `notes/`，本次附带的程序在 `checks/`。例如原稿中的 `structured_k48_p577_c5_f28.json` 对应公开坐标 `coordinates/k048.json`。固定旧集时枚举候选反射对、排除二元和三元冲突的推导见[增补算法说明](notes/RING_PACKING.txt)。
