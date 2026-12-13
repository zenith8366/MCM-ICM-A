# Team 2608346 式 (18) 的推导与数值验证

对 2026 MCM/ICM Problem A O 奖论文（Team #2608346）第 4.2.1 节电压递推式 (18) 的补注：

\[
V_i[k+1]=V_i[k]\,e^{-\Delta t/\tau_i[k]}
+I[k]\,R_i[k]\left(1-e^{-\Delta t/\tau_i[k]}\right),\qquad \tau_i[k]=R_i[k]C_i .
\]

## 一句话结论

式 (18) **不是差分近似**，而是二阶 Thevenin 模型每条 RC 支路的一阶线性 ODE

\[
C_i\frac{\mathrm dV_i}{\mathrm dt}+\frac{V_i}{R_i}=I
\]

在“一个采样区间内 \(I\)、\(R_i\) 冻结”（零阶保持，ZOH）假设下的**解析解**。
它与显式 Euler 的差别，就是把放大因子从 \(1-\Delta t/\tau\) 换成 \(e^{-\Delta t/\tau}\)。

推导四步（详见 PDF 第 1–3 节）：

1. 除以 \(C_i\) 得 \(\dot V_i+V_i/\tau_i=I/C_i\)；
2. 乘积分因子 \(e^{t/\tau_i}\)，得 \(\frac{\mathrm d}{\mathrm dt}(V_i e^{t/\tau_i})=\frac{I}{C_i}e^{t/\tau_i}\)；
3. 在 \([t_k,t_k+\Delta t]\) 上积分；
4. 除以 \(e^{(t_k+\Delta t)/\tau_i}\)，并用 \(\tau_i/C_i=R_i\)，即得式 (18)。

## 文件

| 文件 | 说明 |
|---|---|
| `eq18_derivation.tex` / `.pdf` | 7 页中文推导笔记（LaTeX，xelatex 编译） |
| `verify_eq18.py` | 纯 NumPy 验证脚本：常系数精确性、时变 \(R(T)\) 收敛阶、稳定性、稳态与缩放不变性 |
| `results/verification.json` | 脚本输出的全部数值结果 |
| `data/*.csv` | 图 1、图 2 的绘图数据（pgfplots 直接读取） |

## 复现

```bash
python verify_eq18.py                          # 重新生成 data/ 与 results/
latexmk -xelatex eq18_derivation.tex           # 重新编译 PDF
```

依赖：Python 3 + NumPy；TeX Live（ctex、pgfplots、booktabs）。脚本无随机数，结果可逐位复现。

## 关键数值

- 常系数下与闭式解的最大误差：\(1.29\times10^{-14}\) V（双精度舍入），与 \(\Delta t\) 无关。
- 时变 \(R(T(t))\)、3600 s 仿真：ZOH 误差 \(\Delta t=1\) s 时 \(1.70\times10^{-5}\) V，\(\Delta t=10\) s 时 \(2.11\times10^{-4}\) V，观测阶中位数 **1.04**（一阶）。
- 同场景显式 Euler：\(\Delta t=10\) s 时误差 \(4.17\times10^{29}\) V（发散）。
- \(R_1C_1=5.371\) s 对论文表中 \(\tau_{1,\mathrm{ref}}=5.364\) s；\(R_2C_2=43.20\) s 对 \(43.28\) s（差 \(0.2\%\)，见 PDF 第 8 节 R3）。
- 容量缩放 \(k=2.25\)（\(R\propto1/k,\ C\propto k\)）下 \(\tau=RC\) 相对变化 \(1.7\times10^{-16}\)：时间常数是缩放的标量不变量。

## 阅读提示

- PDF 第 4–5 节说明为什么在 \(10\)–\(40\,^\circ\)C 温区内不能用显式 Euler（\(\tau_1\) 从 11 s 缩到 2.75 s，跨过 \(\Delta t<2\tau_1\) 的稳定边界）。
- 第 6 节把式 (18) 放回论文的算子分裂流程（功率降额 → 代数电流 → 电压递推 → 库仑计数 → 热方程）。
- 第 8 节给出 5 条审稿视角的改进建议（冻结时点、SOC 积分、表 3 一致性、\(\Delta t\) 报告、充电符号）。
