"""Experimental features: off by default, still developing, switched on through ``Mint`` flags.

- :mod:`diskmint.experimental.inner_rim`: dust inner rim (``mint.bool_dust_inner_rim``);
- :mod:`diskmint.experimental.dust_evolution`: fragmentation limit and radial drift
  (``mint.bool_dust_fragmentation``, ``mint.bool_dust_radial_drifting``);
- :mod:`diskmint.experimental.temperature_decoupling`: T_gas = f * T_dust inside R_temp_trans
  (``mint.bool_temp_decouple``).

Results with these switched on are not covered by the regression baseline.
"""
