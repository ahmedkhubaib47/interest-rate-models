# Interest Rate Models: Vasicek, CIR and Hull-White

Ahmed Khubaib — MS in Quantitative Risk Analysis and Management, Georgia State University (expected May 2027); BSc (Hons) Management Science, LUMS.

## Abstract
One-factor short-rate models implemented from first principles — exact Vasicek
simulation and Gaussian maximum-likelihood calibration, CIR simulation with
full-truncation Euler, closed-form zero-coupon bond prices for both, and the
Hull-White drift that matches an initial forward curve. Calibrated to public
FRED Treasury data; every number below is reproduced by `reproduce.py`.

## Contribution
A compact, tested reference implementation linking the SDE, the calibration
likelihood, and the affine bond formula for each model, with an honest
identification diagnostic: on 2015–2026 weekly 3-month rates the mean-reversion
speed is weakly identified, which the estimates make visible rather than hide.

## Methods
- Vasicek: dr = κ(θ−r)dt + σdW, exact discrete transition, exact MLE.
- CIR: dr = κ(θ−r)dt + σ√r dW, full-truncation Euler (Lord, Koekkoek & van Dijk 2010).
- Affine bond prices P(0,T)=A(T)exp(−B(T)r) for both models.
- Hull-White θ(t) from the initial forward curve f(0,t).

## Data and provenance
FRED series DGS3MO (3-month Treasury constant maturity), weekly Friday
observations, 2015-01-01 to 2026-12-25, n=626, downloaded 2026-12-25.
Public data; no proprietary inputs.

## Results (verified run, 2026-12-25)
| Quantity | Value |
|---|---|
| Last 3-month rate | 4.45% |
| Vasicek κ (MLE) | 0.0302 |
| Vasicek θ (MLE) | 14.39% |
| Vasicek σ (MLE) | 0.51% |
| 5y zero price, Vasicek | 0.7728 |
| 5y zero price, CIR (same params) | 0.7724 |
| Simulated 5y mean rate, Vasicek / CIR | 5.86% / 5.85% |
| Simulated negative-rate share (5y) | 0.0 / 0.0 |

κ≈0.03 with θ≈14% is the classic weak-identification signature of a sample
spanning a zero-rate regime and a hiking cycle: the likelihood is nearly flat
in (κ, θ) jointly. The 5-year bond price is nonetheless stable across models
(0.7728 vs 0.7724).

## Reproducibility
`pip install -r requirements.txt && python reproduce.py && pytest -q`

## Limitations
Physical-measure calibration only (no market price of risk, so bond prices are
illustrative, not arbitrage-free market fits); one factor; constant volatility;
weekly sampling; Hull-White implemented as the drift formula, not a full
curve-fitting calibration.

## References
Vasicek (1977), J. Financial Economics 5:177–188. Cox, Ingersoll & Ross
(1985), Econometrica 53:385–408. Hull & White (1990), Review of Financial
Studies 3:573–592. Lord, Koekkoek & van Dijk (2010), Quantitative Finance
10:177–195. Brigo & Mercurio (2006), Interest Rate Models, Springer.

## Citation
See `CITATION.cff`.

## License

Code: MIT — see `LICENSE`.
