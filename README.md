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

For nontrivial nonnegative damping on a connected surface, Corollary 2 gives energy decay $O(e^{-2dt})$ for $H^{3/2}\times H^{1/2}$ data whenever $0<d<-P+q_-b_0$, after removing finitely many generalized modes. The projection is taken at a line free of spectrum. The finite part can contain Jordan terms. Without geometric control, uniform exponential decay from the energy norm alone fails.

## Reading the proof

- Section 2 proves an oscillatory estimate for weighted directions, including repeated coordinates with distinct labels.
- Sections 3–4 control derivatives of geodesic segments with prescribed endpoints and obtain both angular marginals from a Gibbs measure.
- Sections 5–6 construct a time average of the damped propagator and estimate the integral where two consecutive segments meet.
- Sections 7–8 derive the scalar resolvent bound, pass to the wave generator and obtain the projected energy estimate.

The introduction compares the pressure threshold of [Schenck](https://doi.org/10.1007/s00220-010-1105-9) with the positive decay results of [Jin](https://doi.org/10.1007/s00220-019-03650-x) and [Dyatlov, Jin and Nonnenmacher](https://doi.org/10.1090/jams/979). The authors’ preprints on the [half-Ruelle entropy gap](https://doi.org/10.5281/zenodo.25700789) and [stabilization and observability for prevalent metrics](https://doi.org/10.5281/zenodo.25723738) provide context. The proof here uses published results and the estimates established in the paper.

## Reproduction

Run the following commands in this directory with Tectonic and Python 3.8 or later. The bibliography is embedded in the source. The Python script uses only the standard library.

~~~sh
tectonic main.tex
python3 -I -B verify.py
~~~

The script runs 7,457 exact finite checks in 28 groups. They include rational examples of the damped pencil and free residual, radial transport, the mixed derivative of a critical value, weighted angular cancellation, the rectangular inverse and its powers, exponent inequalities and generator elimination with noncommuting matrices. The count refers to individual comparisons across these examples.

The script does not compute a spectral gap for a surface. It cannot establish the Gibbs estimates, the long-time parametrix, the operator norm bounds or the passage from resolvents to energy decay. Those steps require the analytic proofs in the manuscript.
