# 三帧曝光反演 | Three-frame shutter inversion

先读 Shutter-ZH.pdf 或 Shutter-EN.pdf。单相机重复两次均匀曝光和一次线性递减曝光。总体矩可恢复平稳 OU 漂移、扩散和熵产生率。若始终均匀曝光且白噪声协方差未知，二维反例可给出任意多个答案。三帧样本本身不足以估计总体矩。

## Reproduction

From this directory, in a fresh Python environment with Pandoc 3.1.11.1 and Noto Serif CJK SC installed, run

    sha256sum -c SHA256SUMS
    python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8 typst==0.15.2
    python check.py
    python audit.py
    python build.py

The checks require normal Python assertions. build.py converts Markdown to Typst and PDF. PDF metadata and floating-point roundoff may differ. check.py rewrites scan.csv and gap.png. results.txt records exact winding, h, s squared and rate divided by 2 pi, then test index, scaled rate and maximum relative reconstruction error. ode.txt gives u and maximum absolute covariance mismatch. See AUDIT.md for limitations, LOG.md for checkpoints. No network or experimental input needed once dependencies are installed.

适合本科高年级研究论文的理论核心。建议学生独立复推矩阵积分与合同构造，补做有限样本误差实验和系统查新，并按学校规定披露辅助工具。优先权及实验可行性尚未确认。
