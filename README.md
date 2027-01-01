# 数学研究论文

| 题目 | 论文中的主要结果 | 文件 |
| --- | --- | --- |
| 02 · 小波散射的形变稳定性 | 在 2022 年预印本的滤波器条件下，构造一组二维小波，使任意充分小的非零局部旋转产生的完整散射距离上确界达到 $\sqrt{2}$。期刊版另有频谱锥支撑条件，该情形仍待研究。 | [论文 PDF](wavelet_scattering_endpoint/manuscript.pdf) · [LaTeX 主文件](wavelet_scattering_endpoint/manuscript.tex) · [期刊版 §2.3](https://www.sciencedirect.com/science/article/pii/S0021782423001496) |
| 03 · 二阶 Wasserstein 距离与切片距离 | 对 $d\ge 3$ 维单位球内的概率测度，若一方的投影密度有一致的 $L^q$ 界（$1<q\le\infty$），则最优指数为 $2/(d+1+1/q)$。稿件另证一般测度的最优指数，三维为 $2/5$。该一般结果也见于 2026 年 11 月 29 日的 Hexagon 预印本。 | [论文 PDF](sliced_wasserstein_quadratic/manuscript.pdf) · [LaTeX 主文件](sliced_wasserstein_quadratic/manuscript.tex) · [三维证明（中文）](sliced_wasserstein_quadratic/三维证明.pdf) · [Hexagon 预印本](https://hexagonmath.org/2611.01367) |
| 07 · 点源超分辨率的最小间距 | 构造一列带宽趋于无穷的点源信号，间距至少为 $(1+1/630)/m$，却存在低频观测相同、总变差严格更小的竞争测度。 | [论文 PDF](super_resolution_separation/manuscript.pdf) · [LaTeX 主文件](super_resolution_separation/manuscript.tex) · [精确区间验证脚本](super_resolution_separation/verify_counterexample.py) |
| 08 · 异质多参考对齐的三阶矩阈值 | 对未知混合权重，证明 $5\le K\le16$ 时一般有限恢复的精确阈值为 $p\ge6K-5$，并给出无穷多个临界尺寸。任意 $K$ 的完整阈值仍开放。 | [论文 PDF](heterogeneous_mra_threshold/manuscript.pdf) · [LaTeX 主文件](heterogeneous_mra_threshold/manuscript.tex) · [复算附件](heterogeneous_mra_threshold/) |
| A085495 · 有理线性群中有限子群的最大阶 | 对所有正整数 $n$，$\mathrm{SL}_n(\mathbb Q)$ 中有限子群的最大阶恰为 $\mathrm{GL}_n(\mathbb Q)$ 中的一半。前者达到最大阶的群恰好是后者达到最大阶的群的行列式核。 | [论文 PDF](rational_linear_groups/manuscript.pdf) · [LaTeX 主文件](rational_linear_groups/manuscript.tex) · [整数复算](rational_linear_groups/verify.py) · [最大阶等式的 Lean 证明](https://github.com/lefttosolve2/open-math-agents/blob/dca96835d295570f8f86d3f6da8098eebcc2795c/proofs/oeis-a085495.lean) |

## 编译

在相应论文目录中运行 `latexmk -pdf manuscript.tex`。第 03 题的中文证明使用 `latexmk -xelatex 三维证明.tex`。

## 复算

在 A085495 论文目录运行 `python verify.py`，用 Python 3.9 及以上版本的标准库复核判别式表的数值、全部有限维比较和大维数估计中的整数常数。

在第 07 题目录运行 `python verify_counterexample.py`，可用 Python 标准库重算反例中的有理区间。

在第 08 题目录运行以下命令，依次验证临界尺寸 $(K,p)=(16,91)$ 的子式、覆盖全部长度所用的 99 份证书，以及两种有限几何构造的局部矩阵。`family_certificate.py` 需要 NumPy，其余脚本使用 Node.js 或 Python 标准库。

```sh
node certificate.js
python family_certificate.py
python fano_certificate.py
python ternary_planes.py
```
