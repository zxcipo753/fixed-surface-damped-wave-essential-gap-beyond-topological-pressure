# Damped wave essential spectral gaps beyond the topological pressure line on negatively curved surfaces

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Result

Consider $u_{tt}-\Delta_g u+2a u_t=0$ on a fixed smooth closed strictly negatively curved surface, with smooth $a\ge 0$. For modes $e^{-i\tau t}v$, the essential spectral gap is the supremum of $d$ for which there are only finitely many frequencies in $\operatorname{Im}\tau>-d$.

Let $q=(r^u-r^s)/2$ be the balanced Riccati expansion rate and $q_-$ its least mean over invariant probabilities of the unit-speed geodesic flow. Theorem 1 gives a constant $b_0>0$ for the given metric and damping such that

$$
\gamma_{\mathrm{ess}}\ge -P+q_- b_0>-P,\qquad
P=P_{\mathrm{top}}(-a-q/2).
$$

The pressure is taken on the full unit cotangent bundle. The strict comparison is significant when $P<0$. Section 1.2 constructs such dampings that vanish along closed geodesics and explains why restricting pressure to the undamped invariant set would change the result.

Write $d_*=-P+q_-b_0$. For nontrivial nonnegative damping on a connected surface, Corollary 2 gives energy decay $O(e^{-2dt})$ for $H^{3/2}\times H^{1/2}$ data whenever $0<d<d_*$, after removing finitely many generalized modes. The projection is taken at a line free of spectrum. The finite part can contain Jordan terms. Section 8 also permits $H^{1+s}\times H^s$ data for any $s>(1/2-\eta(d_*))d/d_*$, using the numerical formula (40) for $\eta$. Without geometric control, uniform exponential decay from the energy norm alone fails.

## Comparison with the prevalent-metric theorem

For nonzero nonnegative damping, set the coefficient of $u_t$ in [PW2, Theorem 1(ii)–(iii)](https://doi.org/10.5281/zenodo.25723738) equal to $2a$. On a surface its pressure threshold becomes $d_2=-P_{\mathrm{top}}(-2a-q)/2$. Write $r=|\operatorname{Re}\tau|$ and $\gamma=-\operatorname{Im}\tau$.

- **PW2** gives a wider high-frequency strip on a prevalent class of metrics, with a single exceptional set independent of the damping. For $-s\le\gamma\le s$ and $0<s<d_2$, the scalar inverse is $O(r^{-1+K\max(\gamma,0)}\log r)$ for any integer $K>5/[2(d_2-s)]$. For every positive Sobolev loss it gives all-data exponential decay at some rate depending on the loss.
- **Theorem 1 here** holds for every fixed strictly negatively curved surface. On every compact interval of $\gamma$ with upper end $G<d_*$, the scalar inverse is $O(r^{-1/2-\eta(G)})$ with $\eta(G)>0$. This controls the projected energy at each positive rate $d<d_*$ with a half-derivative loss. The strip and inverse estimates also apply to real damping of either sign.

Section 1.3 proves $d_2\ge -P+\alpha q_-/2>d_*$ using the angular mass exponent $\alpha$ in (15). This compares the guaranteed thresholds. PW2 gives a stronger real-axis estimate on its class, but the power of $r$ in its strip bound increases with depth.

## Reading the proof

- Section 2 proves an oscillatory estimate for weighted directions, including repeated coordinates with distinct labels.
- Sections 3–4 control derivatives of geodesic segments with prescribed endpoints and obtain both angular marginals from a Gibbs measure.
- Sections 5–6 construct a time average of the damped propagator and estimate the integral where two consecutive segments meet.
- Sections 7–8 derive the scalar resolvent bound, pass to the wave generator and obtain the projected energy estimate.

The introduction compares the pressure threshold of [Schenck](https://doi.org/10.1007/s00220-010-1105-9) with the positive decay results of [Jin](https://doi.org/10.1007/s00220-019-03650-x) and [Dyatlov, Jin and Nonnenmacher](https://doi.org/10.1090/jams/979). It also explains why the authors’ [half-Ruelle entropy gap](https://doi.org/10.5281/zenodo.25700789) for Laplace quasimodes does not apply directly to damped modes. The proof is independent of both earlier preprints.

## Reproduction

Run the following commands in this directory with Tectonic and Python 3.8 or later. The bibliography is embedded in the source. The Python script uses only the standard library.

~~~sh
tectonic main.tex
python3 -I -B verify.py
~~~

The script runs 9,169 exact finite checks in 32 groups. It tests the pressure normalization for constant damping in curvature $-1$, the damped pencil and free residual, radial transport, the mixed derivative of a critical value, weighted angular cancellation, the rectangular inverse and its powers, and generator elimination with noncommuting matrices. Rational examples also check the angular contraction, the exterior exponents and the interpolation inequalities for the regularity loss. The count refers to individual comparisons across these examples.

The script does not compute a spectral gap for a surface. It cannot establish the Gibbs estimates, the long-time parametrix, the operator norm bounds or the passage from resolvents to energy decay. Those steps require the analytic proofs in the manuscript.
