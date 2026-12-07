Calculate a Fair Variance Swap Strike in Python
===============================================

.. meta::
   :description: Calculate the annualized fair variance swap strike in Python and return its square root in volatility units. Compare quadratic variation and log-contract conventions.

For a one-year swap starting in the growth regime, the default strike is expected
quadratic variation per year under the risk-neutral model. Set ``as_vol=True``
to quote the same strike in annualized volatility units.

.. code-block:: python

   from goal_based_allocation import RiskNeutralParams, variance_swap_strike

   params = RiskNeutralParams(sigma_0=0.15, sigma_1=0.30, lambda_01=0.20,
                              lambda_10=1.00, eta_0=0.25, eta_1=0.10)
   variance = variance_swap_strike(params, ttm=1.0)
   volatility = variance_swap_strike(params, ttm=1.0, as_vol=True)
   print(f"Annualized variance: {variance:.5f}")
   print(f"Annualized volatility: {volatility:.2%}")

See :doc:`Variance swaps and the crash-size premium </variance_swaps>` for the
derivation, the diffusion and jump components, and the option-replicated log-contract strike.

.. currentmodule:: goal_based_allocation

.. autofunction:: variance_swap_strike
