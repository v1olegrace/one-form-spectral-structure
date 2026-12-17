# Unit-scale validation record

**Viole LaPlace** · [Scope and reproduction](../../../research/REPRODUCING.md)

These records cover the design and short checks for the one-particle-irreducible density at $x=1$. No certified density value is supplied.

- [Budget](schedule_review.json) and [alternate inner orders](inner_review_check.json) concern error propagation. With interval one-loop factors retained through the final products, no separate one-loop rounding occurs. If the one-loop components are quantized first, include the additional charge with the actual two-loop error. The blanket omission statement in the historical review is specific to the latter implementation.
- [Degree check](degree_check.json) tests the one-loop square. The polynomial argument for the full interference still requires the Ward identities of the complete renormalized tensors.
- [Fold checks](fold_check.json) and [small-rule validation](driver_validation.json) test the symmetry and summation logic. Apply the antipodal identity to exact inner integrals before replacing them by the generally asymmetric finite Duffy rule. The aligned design uses 571,452 representatives. The [driver](x1_driver.py) is provided for inspection. Its full run is outside the test suite.
- [Initial check](j1_check.json) and [outer-rule comparison](j1_prod_check.json) record the failure of the original comparison. The stored one-loop amplitude extends over the full radius while the panel sum excluded both tails. [Tail diagnostics](j1_tail_check.json) explain the discrepancy. The relative tolerance of $10^{-5}$ was chosen **after** that diagnosis. With the tails included, [rows 0, 5 and 9](j1_prod_row0.json) cover all three orbit types. Those rows do not validate the other seven.
- [Low-radius samples](j2_tail_check.json) are numerical diagnostics. They do not reduce the analytic tail charge. The [floor checks](floor_check.json) and [other scales](floor_check_route.json) are numerical attempts to falsify the analytic bound in Part II.

The model labels identify computational provenance. A rerun or a shared implementation cannot independently establish the physical normalization. The partial budget, the full density and the endpoint signs must be kept distinct.
