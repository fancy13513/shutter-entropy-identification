#set page(paper:"a4",margin:20mm,numbering:"1")
#set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:11pt)
#set heading(numbering:none)
#show heading: set text(fill:rgb("#086767"))
#set par(leading:0.72em)
= Can exposure timing reveal missed rotations?
<can-exposure-timing-reveal-missed-rotations>
#strong[A three-frame inverse for stationary linear diffusions]

== Question and model
<question-and-model>
A camera can miss complete turns between samples. Does opening the
shutter throughout each frame resolve the resulting ambiguity in
dissipation? We show that a uniform shutter can leave arbitrarily many
distinct answers, even in two dimensions. Changing the weight in every
third frame gives a rational inverse in any finite dimension.

Use one frame as time unit and set Boltzmann’s constant to one. Let
$ d X = A X thin d t + sqrt(2 D) thin d W , #h(2em) A C + C A^T = - 2 D . $
Here $A$ is real Hurwitz, $D$ symmetric positive definite, $W$ standard
Brownian motion and $C$ the stationary covariance. Start in
stationarity. All coordinates are even under time reversal and observed
in the same calibrated basis. The Gaussian current divided by density is
$V x$ with $V = A + D C^(- 1)$. Integrating its squared $D^(- 1)$ norm
yields entropy per frame $ sigma = upright(t r) (V^T D^(- 1) V C) . $
This agrees with Godrèche and Luck \[1\] under $B = - A$. It is
invariant under invertible coordinate changes by congruence of $C , D$
and similarity of $V$. For frame duration $Delta$ divide the inferred
drift, diffusion and entropy by $Delta$ for rates in physical time.

Observe $Y_n = integral_0^1 w_n (t) X (n + t) thin d t + epsilon.alt_n$.
Errors are centered, independent of the process and uncorrelated across
frames, with unknown covariance. We use exact population moments indexed
by shutter phase. The uniform weight is $U = 1$ and the early weight is
$R = 2 (1 - t)$. Both integrate to one. No simultaneous second camera or
instantaneous measurement is assumed.

== Theorem 1. Three cross moments suffice
<theorem-1.-three-cross-moments-suffice>
Repeat $U , U , R$. Within one block numbered 0 through 2 let
$K = E [Y_1 Y_0^T]$, $H = E [Y_2 Y_1^T]$, $G = E [Y_2 Y_0^T]$. Then
$ F = G H^(- 1) , quad A = [1 / 2 H K^(- 1) + (F - I)^(- 1)]^(- 1) , $
$ C = A^2 (F - I)^(- 2) K , #h(2em) D = - (A C + C A^T) \/ 2 . $

#strong[Proof.] Write $F = e^A$, $L_w = integral_0^1 w (t) e^(A t) d t$.
For a later weight $w$ and earlier uniform weight separated by
$k gt.eq 1$ frame starts, the covariance is $ L_w F^(k - 1) L_U C . $
Indeed the time difference is $t + k - 1 + (1 - s)$ and the
later-earlier covariance at delay $r$ is $e^(A r) C$. Integrate in
$s , t$. In particular uniform positive lags reduce in one dimension to
\[2, Eq. 25\]. Integration by parts gives
$ L_U = A^(- 1) (F - I) , #h(2em) L_R = 2 A^(- 1) (L_U - I) . $ The
first is invertible by stability. Each eigenvalue of $L_U$ is
$integral_0^1 e^(z t) d t$ for some eigenvalue $z$ of $A$, by
triangularization. Its modulus is strictly below one, so $L_R$ is
invertible too. Thus $G = F H$, $H K^(- 1) = L_R L_U^(- 1)$ and
substitution proves the formulas. Only functions of $A$ were commuted.
Defective drifts and repeated sampled eigenvalues are allowed.

The inverse is locally Lipschitz wherever its denominators are
invertible. Uniform stability fails. For $A = - I + 2 pi m J$,
$C = D = I$ and integer $m$ tending to infinity, $J$ a quarter-turn,
both integrals are $O (1 \/ m)$. The three moments approach zero while
$sigma = 8 pi^2 m^2$. Comparing $m$ and $2 m$ rules out uniform
continuity. This is a population result with no finite-data accuracy
guarantee.

== Theorem 2. Arbitrarily many uniform-shutter aliases
<theorem-2.-arbitrarily-many-uniform-shutter-aliases>
For every integer $N gt.eq 2$ there are $N$ planar models with distinct
entropy and the same entire stationary uniform movie law, allowing an
unknown model-dependent white Gaussian camera covariance. Even for two
models the ratio of rates has no universal upper bound.

#strong[Construction.] Put $p = 2 pi$, $a > 0$, $w$ a positive integer
below $a$, $J_21 = - J_12 = 1$ with zero diagonal and
$Z = upright(d i a g) (1 , - 1)$. Start with
$ C = I , quad A = p [- a I + w (h J + s Z)] , quad h = frac(u (a^2 + w^2), 2 a w) , quad s = sqrt(h^2 - 1) . $
Require $h gt.eq 1$ and $u < 2 a \/ sqrt(a^2 + w^2)$, equivalent given
real $s$ to $w s < a$ for the latter inequality. Then
$D = p (a I - w s Z) > 0$. Anticommutation gives $(h J + s Z)^2 = - I$,
hence $F = e^(- p a) I = f I$. Since $V = p w h J$,
$ sigma / p = frac(2 a w^2 h^2, a^2 - w^2 s^2) = frac(2 a u^2 (a^2 + w^2), 4 a^2 - u^2 (a^2 + w^2)) . $
This increases strictly with $w$ at fixed $a , u$.

Uniform lag one is $(1 - f)^2 A^(- 2)$. Direct squaring gives
$ p^2 (a^2 + w^2) A^(- 2) = upright(d i a g) (d_(+) , d_(-)) + u J , quad d_plus.minus = frac(a^2 - w^2 plus.minus 2 a w s, a^2 + w^2) . $
Here $d_(+) d_(-) = 1 - u^2$. For $u eq.not 1$ take the physical model
obtained by transforming $X$ with
$ T = sqrt(a^2 + w^2) thin upright(d i a g) (lr(|d_(+)|)^(- 1 \/ 2) , lr(|d_(-)|)^(- 1 \/ 2)) . $
Using $T J T^T = (det T) J$, the new lag one is
$ (1 - f)^2 / p^2 [upright(d i a g) (1 , upright(s i g n) (1 - u^2)) + frac(u J, sqrt(lr(|1 - u^2|)))] . $
It is independent of winding. All higher lags multiply this by
$f^(k - 1)$. For each finite family let $S_w$ denote the transformed
noiseless frame variance. Choose $b > max_w parallel S_w parallel_2$ and
add independent Gaussian noise of covariance $b I - S_w$. Zero lag now
agrees too. Joint Gaussianity proves equality of every finite movie law.

Take $a = 2 N$, $1 lt.eq w lt.eq N$, $u = 12 \/ 13$. The lower threshold
$2 a w \/ (a^2 + w^2)$ is at most $4 \/ 5$ and the upper threshold at
least $4 \/ sqrt(5)$. For the unbounded ratio instead take $a = 3$,
$w = 1 , 2$ and let $u$ approach $6 \/ sqrt(13)$ from below with
$u > 1$. Only the second denominator vanishes. The common law may vary
along this sequence.

#figure([#box(width: 68%, image("gap.png"));],
  caption: [
    Two rates for each common movie law, a \= 3. The endpoint is
    excluded.
  ]
)

== Checks and scope
<checks-and-scope>
At $a = 3 , u = 12 \/ 13$ the two rates in units of $p$ are $80 \/ 43$
and $8 \/ 3$. Direct quadrature of matrix exponentials recovers drift
and covariance with relative errors below $10^(- 8)$ in the supplied
five tests. The analytic construction carries the proof. Unknown noise
matters for matching zero lag. We have not classified calibrated uniform
shutters, minimal periods, hidden coordinates or optimal finite-sample
designs. The relation to matrix-logarithm aliasing \[3\] and exposure
averaging \[2\] motivates this question. Priority remains unverified.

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
