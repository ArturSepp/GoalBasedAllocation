---
myst:
  html_meta:
    description: >-
      The single bibliography of the goal-based-allocation handbook: every work cited by a
      methodology chapter, in one reference style, grouped by topic, with DOIs checked against
      Crossref.
---

# Bibliography

*Author: [Artur Sepp](https://github.com/ArturSepp) / First recorded: [2026-10-01](https://github.com/ArturSepp/GoalBasedAllocation/commit/7a3a3ea0b8f608dd0a890b81a5866cf5a12646a7)*

Implemented in [GoalBasedAllocation](https://github.com/ArturSepp/GoalBasedAllocation).
Software citation: [CITATION.cff](https://github.com/ArturSepp/GoalBasedAllocation/blob/main/CITATION.cff).

Every entry below is written once, in one style: authors, year, title, venue with volume, issue and
pages, then a DOI or a stable source link. A chapter's References section copies the entries it cites
verbatim and may append a sentence on what the work contributes to that chapter;
`tests/test_docs.py` enforces the match. Add a new work here first, then cite it.

The DOIs and bibliographic fields were checked against Crossref records on 1 October 2026. An entry
ending in `[pending publisher check]` has a field that could not be confirmed from a primary record;
remove the mark once it has.

## The model and the companion paper

- Sepp, A. (2026). Dynamic Mean-Variance Portfolio Allocation under Regime-Switching Jump-Diffusions with Absorbing Barriers and Distribution Matching. Working paper. [DOI: 10.2139/ssrn.6534579](https://doi.org/10.2139/ssrn.6534579).
- Hamilton, J. D. (1989). A New Approach to the Economic Analysis of Nonstationary Time Series and the Business Cycle. *Econometrica*, 57(2), 357–384. [DOI: 10.2307/1912559](https://doi.org/10.2307/1912559).
- Kou, S. G. (2002). A Jump-Diffusion Model for Option Pricing. *Management Science*, 48(8), 1086–1101. [DOI: 10.1287/mnsc.48.8.1086.166](https://doi.org/10.1287/mnsc.48.8.1086.166).

## Dynamic mean-variance allocation

- Basak, S., and Chabakauri, G. (2010). Dynamic Mean-Variance Asset Allocation. *The Review of Financial Studies*, 23(8), 2970–3016. [DOI: 10.1093/rfs/hhq028](https://doi.org/10.1093/rfs/hhq028).
- Lipton, A. (2001). *Mathematical Methods for Foreign Exchange: A Financial Engineer's Approach*. World Scientific. [DOI: 10.1142/4694](https://doi.org/10.1142/4694).
- Merton, R. C. (1971). Optimum Consumption and Portfolio Rules in a Continuous-Time Model. *Journal of Economic Theory*, 3(4), 373–413. [DOI: 10.1016/0022-0531(71)90038-X](https://doi.org/10.1016/0022-0531(71)90038-X).
- Shi, X., and Xu, Z. Q. (2025). Optimal Mean-Variance Portfolio Selection under Regime-Switching-Induced Stock Price Shocks. *Systems & Control Letters*, 204, 106200. [DOI: 10.1016/j.sysconle.2025.106200](https://doi.org/10.1016/j.sysconle.2025.106200).
- Zhou, X. Y., and Li, D. (2000). Continuous-Time Mean-Variance Portfolio Selection: A Stochastic LQ Framework. *Applied Mathematics and Optimization*, 42(1), 19–33. [DOI: 10.1007/s002450010003](https://doi.org/10.1007/s002450010003).
- Zhou, X. Y., and Yin, G. (2003). Markowitz's Mean-Variance Portfolio Selection with Regime Switching: A Continuous-Time Model. *SIAM Journal on Control and Optimization*, 42(4), 1466–1482. [DOI: 10.1137/S0363012902405583](https://doi.org/10.1137/S0363012902405583).

## Floors, drawdowns and gap risk

- Bielecki, T. R., Jin, H., Pliska, S. R., and Zhou, X. Y. (2005). Continuous-Time Mean-Variance Portfolio Selection with Bankruptcy Prohibition. *Mathematical Finance*, 15(2), 213–244. [DOI: 10.1111/j.0960-1627.2005.00218.x](https://doi.org/10.1111/j.0960-1627.2005.00218.x).
- Cont, R., and Tankov, P. (2009). Constant Proportion Portfolio Insurance in the Presence of Jumps in Asset Prices. *Mathematical Finance*, 19(3), 379–401. [DOI: 10.1111/j.1467-9965.2009.00377.x](https://doi.org/10.1111/j.1467-9965.2009.00377.x).
- Farkas, W., Mathys, L., and Vasiljević, N. (2021). Intra-Horizon Expected Shortfall and Risk Structure in Models with Jumps. *Mathematical Finance*, 31(2), 772–823. [DOI: 10.1111/mafi.12302](https://doi.org/10.1111/mafi.12302).
- Grossman, S. J., and Zhou, Z. (1993). Optimal Investment Strategies for Controlling Drawdowns. *Mathematical Finance*, 3(3), 241–276. [DOI: 10.1111/j.1467-9965.1993.tb00044.x](https://doi.org/10.1111/j.1467-9965.1993.tb00044.x).

## Laplace transforms and barrier problems

- Abate, J., and Whitt, W. (1995). Numerical Inversion of Laplace Transforms of Probability Distributions. *ORSA Journal on Computing*, 7(1), 36–43. [DOI: 10.1287/ijoc.7.1.36](https://doi.org/10.1287/ijoc.7.1.36).
- Kou, S. G., and Wang, H. (2003). First Passage Times of a Jump Diffusion Process. *Advances in Applied Probability*, 35(2), 504–531. [DOI: 10.1239/aap/1051201658](https://doi.org/10.1239/aap/1051201658).
- Lipton, A. (2002). Assets with Jumps. *Risk*, 15(9), 149–153. [risk.net](https://www.risk.net/derivatives/1530269/assets-with-jumps). [pending publisher check]
- Sepp, A. (2004). Analytical Pricing of Double-Barrier Options under a Double-Exponential Jump Diffusion Process: Applications of Laplace Transform. *International Journal of Theoretical and Applied Finance*, 7(2), 151–175. [DOI: 10.1142/S0219024904002402](https://doi.org/10.1142/S0219024904002402).
- Stehfest, H. (1970). Algorithm 368: Numerical Inversion of Laplace Transforms [D5]. *Communications of the ACM*, 13(1), 47–49. [DOI: 10.1145/361953.361969](https://doi.org/10.1145/361953.361969).

## Options and variance swaps

- Black, F., and Scholes, M. (1973). The Pricing of Options and Corporate Liabilities. *Journal of Political Economy*, 81(3), 637–654. [DOI: 10.1086/260062](https://doi.org/10.1086/260062).
- Carr, P., and Madan, D. B. (1999). Option Valuation Using the Fast Fourier Transform. *Journal of Computational Finance*, 2(4), 61–73. [DOI: 10.21314/JCF.1999.043](https://doi.org/10.21314/JCF.1999.043).
- Carr, P., and Wu, L. (2009). Variance Risk Premiums. *The Review of Financial Studies*, 22(3), 1311–1341. [DOI: 10.1093/rfs/hhn038](https://doi.org/10.1093/rfs/hhn038).
- Demeterfi, K., Derman, E., Kamal, M., and Zou, J. (1999). A Guide to Volatility and Variance Swaps. *The Journal of Derivatives*, 6(4), 9–32. [DOI: 10.3905/jod.1999.319129](https://doi.org/10.3905/jod.1999.319129).
- Lewis, A. L. (2001). A Simple Option Formula for General Jump-Diffusion and Other Exponential Lévy Processes. Working paper. [DOI: 10.2139/ssrn.282110](https://doi.org/10.2139/ssrn.282110).

## Goal-based investing and asset allocation

- Das, S., Markowitz, H., Scheid, J., and Statman, M. (2010). Portfolio Optimization with Mental Accounts. *Journal of Financial and Quantitative Analysis*, 45(2), 311–334. [DOI: 10.1017/S0022109010000141](https://doi.org/10.1017/S0022109010000141).
- Sepp, A., Hansen, E., and Kastenholz, M. (2026). Capital Market Assumptions and Strategic Asset Allocation Using Multi-Asset Tradable Factors. *The Journal of Portfolio Management*. Published online 24 December 2026. [DOI: 10.3905/jpm.2026.108](https://doi.org/10.3905/jpm.2026.108). [SSRN supplement 6785958](https://ssrn.com/abstract=6785958).
- Sepp, A., Ossa, I., and Kastenholz, M. (2026). Robust Optimization of Strategic and Tactical Asset Allocation for Multi-Asset Portfolios. *The Journal of Portfolio Management*, 52(4), 86–120. [DOI: 10.3905/jpm.2025.1.806](https://doi.org/10.3905/jpm.2025.1.806).

## Software

- Sepp, A. goal-based-allocation: Semi-analytical dynamic mean-variance allocation and terminal-wealth risk under regime-switching jump-diffusions. [Software citation metadata](https://github.com/ArturSepp/GoalBasedAllocation/blob/main/CITATION.cff).
