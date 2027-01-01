# Can exposure timing reveal missed rotations?

**A three-frame inverse for stationary linear diffusions**

## Question and model

A camera can miss complete turns between samples. Does opening the shutter throughout each frame resolve the resulting ambiguity in dissipation? We show that a uniform shutter can leave arbitrarily many distinct answers, even in two dimensions. Changing the weight in every third frame gives a rational inverse in any finite dimension.

Use one frame as time unit and set Boltzmann's constant to one. Let
$$
dX=A X\,dt+\sqrt{2D}\,dW,\qquad AC+CA^T=-2D.
$$
Here $A$ is real Hurwitz, $D$ symmetric positive definite, $W$ standard Brownian motion and $C$ the stationary covariance. Start in stationarity. All coordinates are even under time reversal and observed in the same calibrated basis. The Gaussian current divided by density is $Vx$ with $V=A+DC^{-1}$. Integrating its squared $D^{-1}$ norm yields entropy per frame
$$
\sigma=\mathrm{tr}(V^T D^{-1}VC).
$$
This agrees with Godrèche and Luck [1] under $B=-A$. It is invariant under invertible coordinate changes by congruence of $C,D$ and similarity of $V$. For frame duration $\Delta$ divide the inferred drift, diffusion and entropy by $\Delta$ for rates in physical time.

Observe $Y_n=\int_0^1 w_n(t) X(n+t)\,dt+\epsilon_n$. Errors are centered, independent of the process and uncorrelated across frames, with unknown covariance. We use exact population moments indexed by shutter phase. The uniform weight is $U=1$ and the early weight is $R=2(1-t)$. Both integrate to one. No simultaneous second camera or instantaneous measurement is assumed.

## Theorem 1. Three cross moments suffice

Repeat $U,U,R$. Within one block numbered 0 through 2 let $K=E[Y_1Y_0^T]$, $H=E[Y_2Y_1^T]$, $G=E[Y_2Y_0^T]$. Then
$$
F=GH^{-1},\quad A=\left[\tfrac12 HK^{-1}+(F-I)^{-1}\right]^{-1},
$$
$$
C=A^2(F-I)^{-2}K,\qquad D=-(AC+CA^T)/2.
$$

**Proof.** Write $F=e^A$, $L_w=\int_0^1 w(t)e^{At}dt$. For a later weight $w$ and earlier uniform weight separated by $k\ge1$ frame starts, the covariance is
$$
L_w F^{k-1}L_U C.
$$
Indeed the time difference is $t+k-1+(1-s)$ and the later-earlier covariance at delay $r$ is $e^{Ar}C$. Integrate in $s,t$. In particular uniform positive lags reduce in one dimension to [2, Eq. 25]. Integration by parts gives
$$
L_U=A^{-1}(F-I),\qquad L_R=2 A^{-1}(L_U-I).
$$
The first is invertible by stability. Each eigenvalue of $L_U$ is $\int_0^1 e^{zt}dt$ for some eigenvalue $z$ of $A$, by triangularization. Its modulus is strictly below one, so $L_R$ is invertible too. Thus $G=FH$, $HK^{-1}=L_R L_U^{-1}$ and substitution proves the formulas. Only functions of $A$ were commuted. Defective drifts and repeated sampled eigenvalues are allowed.

The inverse is locally Lipschitz wherever its denominators are invertible. Uniform stability fails. For $A=-I+2\pi mJ$, $C=D=I$ and integer $m$ tending to infinity, $J$ a quarter-turn, both integrals are $O(1/m)$. The three moments approach zero while $\sigma=8\pi^2m^2$. Comparing $m$ and $2m$ rules out uniform continuity. This is a population result with no finite-data accuracy guarantee.

## Theorem 2. Arbitrarily many uniform-shutter aliases

For every integer $N\ge2$ there are $N$ planar models with distinct entropy and the same entire stationary uniform movie law, allowing an unknown model-dependent white Gaussian camera covariance. Even for two models the ratio of rates has no universal upper bound.

**Construction.** Put $p=2\pi$, $a>0$, $w$ a positive integer below $a$, $J_{21}=-J_{12}=1$ with zero diagonal and $Z=\mathrm{diag}(1,-1)$. Start with
$$
C=I,\quad A=p[-aI+w(hJ+sZ)],\quad
h=\frac{u(a^2+w^2)}{2aw},\quad s=\sqrt{h^2-1}.
$$
Require $h\ge1$ and $u<2a/\sqrt{a^2+w^2}$, equivalent given real $s$ to $ws<a$ for the latter inequality. Then $D=p(aI-wsZ)>0$. Anticommutation gives $(hJ+sZ)^2=-I$, hence $F=e^{-pa}I=fI$. Since $V=pwhJ$,
$$
\frac{\sigma}{p}=\frac{2aw^2h^2}{a^2-w^2s^2}
=\frac{2au^2(a^2+w^2)}{4a^2-u^2(a^2+w^2)}.
$$
This increases strictly with $w$ at fixed $a,u$.

Uniform lag one is $(1-f)^2 A^{-2}$. Direct squaring gives
$$
p^2(a^2+w^2)A^{-2}=\mathrm{diag}(d_+,d_-)+uJ,\quad
d_\pm=\frac{a^2-w^2\pm2aws}{a^2+w^2}.
$$
Here $d_+d_-=1-u^2$. For $u\ne1$ take the physical model obtained by transforming $X$ with
$$
T=\sqrt{a^2+w^2}\,\mathrm{diag}(|d_+|^{-1/2},|d_-|^{-1/2}).
$$
Using $TJT^T=(\det T)J$, the new lag one is
$$
\frac{(1-f)^2}{p^2}\left[\mathrm{diag}(1,\mathrm{sign}(1-u^2))
+\frac{uJ}{\sqrt{|1-u^2|}}\right].
$$
It is independent of winding. All higher lags multiply this by $f^{k-1}$. For each finite family let $S_w$ denote the transformed noiseless frame variance. Choose $b>\max_w\|S_w\|_2$ and add independent Gaussian noise of covariance $bI-S_w$. Zero lag now agrees too. Joint Gaussianity proves equality of every finite movie law.

Take $a=2N$, $1\le w\le N$, $u=12/13$. The lower threshold $2aw/(a^2+w^2)$ is at most $4/5$ and the upper threshold at least $4/\sqrt5$. For the unbounded ratio instead take $a=3$, $w=1,2$ and let $u$ approach $6/\sqrt{13}$ from below with $u>1$. Only the second denominator vanishes. The common law may vary along this sequence.

![Two rates for each common movie law, a = 3. The endpoint is excluded.](gap.png){width=68%}

## Checks and scope

At $a=3,u=12/13$ the two rates in units of $p$ are $80/43$ and $8/3$. Direct quadrature of matrix exponentials recovers drift and covariance with relative errors below $10^{-8}$ in the supplied five tests. The analytic construction carries the proof. Unknown noise matters for matching zero lag. We have not classified calibrated uniform shutters, minimal periods, hidden coordinates or optimal finite-sample designs. The relation to matrix-logarithm aliasing [3] and exposure averaging [2] motivates this question. Priority remains unverified.

## References

[1] C. Godrèche & J.-M. Luck. Characterising the nonequilibrium stationary states of Ornstein-Uhlenbeck processes. Eq. (2.29). <https://arxiv.org/abs/1807.00694>

[2] Optimal calibration of optical tweezers with arbitrary integration time and sampling frequencies. Eqs. (23–25). <https://pmc.ncbi.nlm.nih.gov/articles/PMC10898575/>

[3] Inverse Problems for Matrix Exponential in System Identification. <https://arxiv.org/abs/1605.06973>
