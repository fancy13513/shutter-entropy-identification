#set page(paper:"a4",margin:20mm,numbering:"1")
#set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:11pt)
#set heading(numbering:none)
#show heading: set text(fill:rgb("#086767"))
#set par(leading:0.72em)
= 曝光时序能找回漏掉的旋转吗？
<曝光时序能找回漏掉的旋转吗>
#strong[平稳线性扩散过程的三帧反演]

== 问题和模型
<问题和模型>
相邻瞬时采样之间，粒子可能多转了几圈。若快门整帧开启，能否唯一确定耗散？本文证明，二维系统的均匀曝光录像仍可对应任意多个不同耗散值。每三帧改变一次曝光权重，则在任意有限维都有有理矩阵反演公式。

以一帧为时间单位，玻尔兹曼常数取一。设
$ d X = A X thin d t + sqrt(2 D) thin d W , #h(2em) A C + C A^T = - 2 D . $
实漂移矩阵 $A$ 的谱严格位于左半平面，扩散矩阵 $D$ 对称正定，$W$
是标准布朗运动，初态服从协方差为 $C$
的平稳高斯分布。所有坐标在时间反演下均为偶变量，且以同一标定基底全部观测。平稳概率流除以密度得到
$V x$，其中 $V = A + D C^(- 1)$。对其在 $D^(- 1)$
度量下的模平方取平均，得到每帧熵产生量
$ sigma = upright(t r) (V^T D^(- 1) V C) . $ 取 $B = - A$ 即与文献 \[1\]
一致。可逆线性变换下，$C , D$ 作合同变换，$V$
作相似变换，故上式不变。若帧长为
$Delta$，将反演出的漂移、扩散和每帧熵产生量分别除以 $Delta$
即得物理时间下的量。

观测为
$Y_n = integral_0^1 w_n (t) X (n + t) thin d t + epsilon.alt_n$。误差零均值，与过程独立，跨帧不相关，协方差未知。取均匀权重
$U = 1$ 和偏早权重
$R = 2 (1 - t)$，二者积分均为一。只需单台相机。下文使用按曝光相位区分的总体矩，三帧指重复的设计周期。

== 定理一　三个交叉矩足够
<定理一-三个交叉矩足够>
循环使用 $U , U , R$。周期内编号为 0 至 2，记
$K = E [Y_1 Y_0^T]$、$H = E [Y_2 Y_1^T]$、$G = E [Y_2 Y_0^T]$。则
$ F = G H^(- 1) , quad A = [1 / 2 H K^(- 1) + (F - I)^(- 1)]^(- 1) , $
$ C = A^2 (F - I)^(- 2) K , #h(2em) D = - (A C + C A^T) \/ 2 . $

#strong[证明]　记
$F = e^A$，$L_w = integral_0^1 w (t) e^(A t) d t$。较晚帧权重为
$w$，较早帧均匀曝光，起点相隔 $k gt.eq 1$ 帧，则交叉协方差为
$ L_w F^(k - 1) L_U C . $ 因为两个时刻相差
$r = t + k - 1 + (1 - s)$，对协方差 $e^(A r) C$ 关于 $s , t$
加权积分即得。一维均匀曝光的正滞后结果退化为文献 \[2\] 式
\(25)。分部积分给出
$ L_U = A^(- 1) (F - I) , #h(2em) L_R = 2 A^(- 1) (L_U - I) . $
稳定性保证前者可逆。由三角化，$L_U$ 的每个特征值都等于某个漂移特征值 $z$
对应的 $integral_0^1 e^(z t) d t$，模严格小于一。因此后者也可逆。于是
$G = F H$ 且
$H K^(- 1) = L_R L_U^(- 1)$，代入即得结论。这里只交换了同一矩阵的函数，允许漂移不可对角化或采样后特征值重合。

分母可逆处反演局部 Lipschitz 连续，但缺乏一致稳定性。令 $J$
为逆时针直角旋转，$A = - I + 2 pi m J$，$C = D = I$。整数 $m$
趋于无穷时，两种积分均为
$O (1 \/ m)$，三个矩趋零，$sigma = 8 pi^2 m^2$。比较 $m$ 和 $2 m$
即可排除一致连续性。总体可识别性无法保证有限样本精度。

== 定理二　均匀曝光的任意多重混叠
<定理二-均匀曝光的任意多重混叠>
任给整数 $N gt.eq 2$，存在 $N$
个二维系统，熵产生率各异，但整个平稳均匀曝光录像的概率律相同。这里允许未知的高斯白测量噪声协方差随候选模型变化。即使只取两个系统，耗散比也没有普适上界。

#strong[构造]　令 $p = 2 pi$，$a > 0$，正整数 $w < a$
表示每帧绕转数，$Z = upright(d i a g) (1 , - 1)$。先取
$ C = I , quad A = p [- a I + w (h J + s Z)] , quad h = frac(u (a^2 + w^2), 2 a w) , quad s = sqrt(h^2 - 1) . $
要求 $h gt.eq 1$ 且 $u < 2 a \/ sqrt(a^2 + w^2)$。后一条件等价于
$w s < a$，故 $D = p (a I - w s Z) > 0$。由反对易关系得
$(h J + s Z)^2 = - I$，从而 $F = e^(- p a) I = f I$。因 $V = p w h J$，
$ sigma / p = frac(2 a w^2 h^2, a^2 - w^2 s^2) = frac(2 a u^2 (a^2 + w^2), 4 a^2 - u^2 (a^2 + w^2)) . $
固定 $a , u$ 时此式随 $w$ 严格递增。

均匀曝光一阶滞后矩为 $(1 - f)^2 A^(- 2)$。直接平方可得
$ p^2 (a^2 + w^2) A^(- 2) = upright(d i a g) (d_(+) , d_(-)) + u J , quad d_plus.minus = frac(a^2 - w^2 plus.minus 2 a w s, a^2 + w^2) . $
有 $d_(+) d_(-) = 1 - u^2$。取 $u eq.not 1$，将 $T X$
作为实际候选系统，其中
$ T = sqrt(a^2 + w^2) thin upright(d i a g) (lr(|d_(+)|)^(- 1 \/ 2) , lr(|d_(-)|)^(- 1 \/ 2)) . $
利用 $T J T^T = (det T) J$，新系统的一阶滞后矩为
$ (1 - f)^2 / p^2 [upright(d i a g) (1 , upright(s i g n) (1 - u^2)) + frac(u J, sqrt(lr(|1 - u^2|)))] . $
该式与绕转数无关。第 $k$ 阶仅多出因子
$f^(k - 1)$。记各变换后无噪帧方差为 $S_w$，取
$b > max_w parallel S_w parallel_2$，分别加入协方差为 $b I - S_w$
的独立高斯噪声。零滞后矩也一致，联合高斯性保证所有有限维分布相同。

取 $a = 2 N$、$1 lt.eq w lt.eq N$、$u = 12 \/ 13$。下限
$2 a w \/ (a^2 + w^2)$ 至多为 $4 \/ 5$，上限至少为 $4 \/ sqrt(5)$。另取
$a = 3$、$w = 1 , 2$，让 $u > 1$ 从下方逼近
$6 \/ sqrt(13)$，只有第二个耗散公式的分母趋零。共同观测律可沿此序列变化。

#figure([#box(width: 66%, image("gap.png"));],
  caption: [
    固定 a \=
    3，每个横坐标对应同一观测律下的两种耗散。右端点不包含在内。
  ]
)

== 核验和边界
<核验和边界>
在 $a = 3 , u = 12 \/ 13$ 处，两种耗散除以 $p$ 分别为 $80 \/ 43$ 和
$8 \/ 3$。五组矩阵指数直接求积测试的漂移与协方差相对误差均低于
$10^(- 8)$。结论由解析构造保证。零滞后匹配依赖未知噪声。已标定噪声下均匀曝光的完整分类、最短周期、隐藏坐标及有限样本最优设计仍待研究。文献
\[2,3\] 提供了曝光平均和矩阵指数混叠的背景，本文未确认优先权。

== References
<references>
\[1\] C. Godrèche & J.-M. Luck. Characterising the nonequilibrium
stationary states of Ornstein-Uhlenbeck processes. Eq. \(2.29).
#link("https://arxiv.org/abs/1807.00694")

\[2\] Optimal calibration of optical tweezers with arbitrary integration
time and sampling frequencies. Eqs. \(23–25).
#link("https://pmc.ncbi.nlm.nih.gov/articles/PMC10898575/")

\[3\] Inverse Problems for Matrix Exponential in System Identification.
#link("https://arxiv.org/abs/1605.06973")
