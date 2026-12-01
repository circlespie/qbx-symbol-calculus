# Claims and evidence

The paper is the authority for statements and hypotheses. The excerpts below
retain its wording and mathematical notation. References and labels within
quoted LaTeX refer to the paper. The companion checks identities and finite
examples, not the validity of general proofs.

| Paper location | Status | Companion evidence |
|---|---|---|
| Theorem 5.1 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Lemma 5.3 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Lemma 5.4 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Corollary 5.6 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Corollary 5.7 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Corollary 5.8 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Remark 5.9 | proved in paper (sketch-level, logarithmic losses) | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Theorem 6.1 | proved in paper | `checks/check_claims.py`: formula checks and numerical illustrations only |
| Section 6 pre-asymptotic law | prediction, not proved | Branch computation and stored-refinement comparison |
| All Section 7 numbers | numerical | Stored outputs, checks and heavy reproduction scripts mapped in README |
| Section 8 items | open | No computational pass is presented as resolving them |

## Theorem 5.1

Status: **proved in paper**.

```latex
\begin{theorem}[Smooth-boundary Laplace QBX defect]
\label{thm:smooth-boundary-defect}
Let $\Gamma\subset\mathbb R^d$, $d=2,3$,
be a compact, closed, embedded $C^4$ hypersurface,
and fix an expansion order $p\ge2$. Assume exact
QBX coefficient integration and sufficiently small,
uniformly admissible center radii $r>0$.
Let $e_{1,x}$ be the curvature kernel identified in
Section~\ref{sec:symbol}, and let $E_{1,r}$ denote its localized
rescaling, defined below. Then
\[
K^Q_r-K=rE_{1,r}+R_r,
\qquad
\|R_r\|_{L^q\to L^q}\le Cr^2,
\quad 1\le q\le\infty.
\]
Moreover, $E_{1,r}$ is uniformly bounded on these
spaces. On $L^2(\Gamma)$, define
\[
B=\max_{\substack{x\in\Gamma\\
\zeta\in T_x^*\Gamma\setminus\{0\}}}
|b_1(x,\zeta)|.
\]
The norm of the leading operator satisfies
\[
\left|
\|E_{1,r}\|_{L^2\to L^2}-B
\right|\le Cr^{2/3},
\]
and consequently
\[
\boxed{
\|K^Q_r-K\|_{L^2\to L^2}
=rB+O(r^{5/3}).
}
\]
All constants are independent of sufficiently small
$r$, with dependence permitted on the fixed boundary,
expansion order, and admissibility parameters.
\end{theorem}
```

## Lemma 5.3

Status: **proved in paper**.

```latex
\begin{lemma}[Uniform kernel bounds and operator expansion]\label{lem:uniform-kernel-bounds}
Let $\Gamma$ satisfy the hypotheses of Theorem~\ref{thm:smooth-boundary-defect}, let $m=d-1$, and let $e_x(\omega;r)$ be the scaled two-sided defect kernel of Section~\ref{sec:symbol}. Define the radial majorants
\[
\begin{aligned}
M_0(s)&=C\min\{s^{2-d},s^{-m-p}\},\qquad M_2(s)=C\min\{1,s^{1-m-p}\},\\
M_\nabla(s)&=C\min\{s^{1-d},s^{-m-p-1}\}.
\end{aligned}
\]
Uniformly in $x\in\Gamma$, for sufficiently small $r$ and $r|\omega|<\varepsilon$:
\begin{enumerate}[label=(\alph*)]
\item $|\partial_r e_x(\omega;r)|\le M_0(|\omega|)$, if $\Gamma\in C^3$;
\item $|\partial_r^2 e_x(\omega;r)|\le M_2(|\omega|)$, if $\Gamma\in C^4$;
\item the leading kernel $e_{1,x}=\partial_r e_x|_{r=0}$ satisfies $|\nabla_\omega e_{1,x}(\omega)|\le M_\nabla(|\omega|)$, and for even $p$ it decays one power faster: $|e_{1,x}(\omega)|\le C\min\{|\omega|^{2-d},|\omega|^{-m-p-1}\}$;
\item for $p\ge2$, with $E_{1,r}$ as in Definition~\ref{def:E1}, on every $L^q(\Gamma)$ with $1\le q\le\infty$,
\[
\|E_{1,r}\|_{L^q\to L^q}\le C,\qquad \|K^Q_r-K-rE_{1,r}\|_{L^q\to L^q}\le Cr^2.
\]
\end{enumerate}
\end{lemma}
```

## Lemma 5.4

Status: **proved in paper**.

```latex
\begin{lemma}[Sharp norm of the leading operator]\label{lem:leading-operator-norm}
Under the hypotheses of Theorem~\ref{thm:smooth-boundary-defect}, with $B$ as defined there, $B>0$ and the maximum is attained. Moreover, uniformly for sufficiently small $r$,
\[
\big|\|E_{1,r}\|_{L^2\to L^2}-B\big|\le Cr^{2/3}.
\]
\end{lemma}
```

## Corollary 5.6

Status: **proved in paper**.

```latex
\begin{corollary}[One-sided obstruction]\label{cor:onesided}
Under the geometric hypotheses of Theorem~\ref{thm:smooth-boundary-defect}, for every $p\ge1$,
\[
\lim_{r\to0}\|D^{Q,\pm}_r-D^\pm\|_{L^2\to L^2}=\tfrac12 .
\]
\end{corollary}
```

## Corollary 5.7

Status: **proved in paper**.

```latex
\begin{corollary}[Compactness]\label{cor:compact}
Under the hypotheses of Theorem~\ref{thm:smooth-boundary-defect}, each $K^Q_r$ is compact on $L^2(\Gamma)$ and on $C(\Gamma)$, and the family $\{K^Q_r:0<r\le r_0\}$ is collectively compact on both spaces. For every $r$, the one-sided reconstructions $K^{Q,\pm}_{\mathrm{one},r}=D^{Q,\pm}_r\mp\tfrac12I$ of the principal-value operator are not compact, so neither one-sided family is collectively compact.
\end{corollary}
```

## Corollary 5.8

Status: **proved in paper**.

```latex
\begin{corollary}[Uniform stability]\label{cor:stability}
Let $\Gamma$ satisfy the hypotheses of Theorem~\ref{thm:smooth-boundary-defect} and be connected, and let $A=-\tfrac12I+K$ be the interior Dirichlet operator. If $Cr\|A^{-1}\|\le\tfrac12$, with $C$ the constant in $\|K^Q_r-K\|\le Cr$, then $A^Q_r=-\tfrac12I+K^Q_r$ is invertible on $L^2(\Gamma)$ and
\[
\|(A^Q_r)^{-1}\|_{L^2\to L^2}\le2\|A^{-1}\|_{L^2\to L^2}.
\]
\end{corollary}
```

## Remark 5.9

Status: **proved in paper (sketch-level, logarithmic losses)**.

```latex
\begin{remark}[The case $p=1$]\label{rem:p1}\normalfont
For $p=1$, two things change: $\int_{|\omega|\le\varepsilon/r}M_2$ grows like $\log(1/r)$, and the majorant of $e_{1,x}$ has a logarithmically divergent first moment. The proofs of Lemmas~\ref{lem:uniform-kernel-bounds} and~\ref{lem:leading-operator-norm} still go through, with logarithmic losses. The expansion remainder in Lemma~\ref{lem:uniform-kernel-bounds}(d) becomes $Cr^2\log(1/r)$. The commutator and envelope errors in Lemma~\ref{lem:leading-operator-norm} become $C(r/\delta)\log(\delta/r)$, using the first moment truncated at $|u|\le\delta/r$. Choosing $\delta=r^{1/2}$ gives $\|E_{1,r}\|_{L^2\to L^2}=B+O(r^{1/2}\log(1/r))$, and therefore
\[
\|K^Q_r-K\|_{L^2\to L^2}=rB+O(r^{3/2}\log(1/r)).
\]
The bound $\|K^Q_r-K\|\le Cr$ and Corollaries~\ref{cor:onesided}--\ref{cor:stability} hold unchanged.
\end{remark}
```

## Theorem 6.1

Status: **proved in paper**.

```latex
\begin{theorem}[Exact-coefficient convergence on an analytic curve]
\label{thm:analytic-proposed}
Let $\Gamma$ be an analytic Jordan curve with a regular, counterclockwise,
$2\pi$-periodic parametrization $x$ whose holomorphic extension is injective
modulo periodicity on a strip. Let its inverse coordinate be defined on a
fixed tube of width $d_0>0$. Fix an integer $p\ge1$, $\nu>0$, and $q>1/2$.
For even $N$, set $r=\nu L/N$ and use admissible normal centers, with
$rR_*<\rho_0<d_0$, and exactly integrated QBX coefficients.
Assume $A=-I/2+K:H^q\to H^q$ is invertible. Given
$\sigma\in H^{q+s}$, $s\ge0$, set $f=A\sigma$.
For all sufficiently large $N$, the collocation equation has a unique
solution $\sigma_N\in T_N$, with
\begin{align}
\|\sigma_N\|_{H^q}&\le C\|\sigma\|_{H^q},\\
\|\sigma_N-\sigma\|_{H^q}
 &\le C_{q,s}\bigl(N^{-s}+r^{1+\min(s,p)}\bigr)
       \|\sigma\|_{H^{q+s}}.\label{eq:analytic-proposed}
\end{align}
In particular, $\sigma\in H^{q+p+1}$ gives order $N^{-(p+1)}$.
The constants are independent of $N$ and $\sigma$; they may depend on the
fixed geometry, admissibility neighborhood, $p$, $q$, $s$, $\nu$ and
$\|A^{-1}\|$.
\end{theorem}
```

## Numerical and predictive claims

The following sentences are quoted from the paper. Exact numerical inputs,
expected values, script paths and costs are listed row by row in README.

### Figure 2

Status: **numerical**.

```latex
Markers show the half-heights, near $\mu=p+\tfrac23$ for QBX.
```

### Figure 4

Status: **numerical**.

```latex
By Theorem~\ref{thm:smooth-boundary-defect}, the maximum of this map, attained at the poles (about $0.14$), is the sharp first-order constant $B$ for this spheroid.
```

### Section 6

Status: **prediction, not proved**.

```latex
For the Kress kite~\cite{ColtonKress2019} ($\delta_*=0.0419$), the prediction has no fitted parameter, and it matches the observed orders to within $0.08$ over the tested resolutions.
```

### Figure 5

Status: **numerical**.

```latex
Imaginary parts are below $1.2\times10^{-5}$ throughout.
```

### Section 7 / Figure 6

Status: **numerical**.

```latex
For the kite with boundary data generated by $\log|z-1.08|$, unrestarted GMRES with the exact-jump operator reaches a relative residual of $10^{-13}$ in 11 iterations.
```

### Section 7 / Figure 7(b)

Status: **numerical**.

```latex
The measured directional maxima of the first-order defect agree with $b_1$ to within about $1.5\%$, and the remainders scale like $r^2$ (Figure~\ref{fig:qbx-spheroid-defect-test}(b)).
```

### Section 7 / Figure 7(a)

Status: **numerical**.

```latex
At $r=0.04$ and $0.08$ the ratios lie between $0.945$ and $0.990$, and their affine extrapolations to $r=0$ lie between $0.994$ and $0.999$.
```

### Section 7 / Figure 8

Status: **numerical**.

```latex
On the spheroid, with $p=4$ and $\nu=3$, the one-sided operator has smallest singular value $2.435\times10^{-4}$ and condition number approximately 4118, compared with $0.4831$ and $2.08$, respectively, for the exact-jump operator.
```

### Section 7 sphere check

Status: **numerical**.

```latex
On the sphere, the assembled modal symbols agree with their exact formulas to within $1.32\times10^{-11}$.
```

### Section 7 / Figure 6

Status: **numerical**.

```latex
At $n=64$, $p=4$, and $\nu=3$, unpreconditioned GMRES reaches a relative residual of $10^{-10}$ in eight iterations for either method with the smooth datum.
```

## Section 8

Status: **open**.

```latex
Several questions remain open. The first is the sharp-norm remainder. Theorem~\ref{thm:smooth-boundary-defect} gives $O(r^{5/3})$, while the spheroid data of Section~\ref{sec:numerics} are consistent with $O(r^2)$, the order of the operator expansion itself (Remark~\ref{rem:remainders}). The second is the bridge between the two main theorems: an $H^q$ version of the kernel estimates, together with a consistency bound on $C^k$ curves, would give Nystr\"om convergence on smooth curves without analyticity. The third is Helmholtz QBX. The leading coefficient of the double layer should be unchanged at fixed wavenumber, but the comparison between Fourier--Bessel truncation and the normal Taylor row must be made uniform at the level of the kernel. The fourth is fully discrete schemes in three dimensions, which require the stability of the chosen approximation space and a three-dimensional analogue of the aliasing analysis of Section~\ref{sec:discrete}. Finally, collective compactness of families built with coefficient quadrature remains open; this is the form of Wala's question that matters for Nystr\"om theory.
```
