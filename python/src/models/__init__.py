"""Vendored DORAS models (verbatim from RametteLab/DORAS @4147f39).

- ``models_pymc.py``       <- ``src/pymc_doras_model.py`` (prior-predictive model)
- ``models_simulation.py`` <- ``src/simulation_model.py`` (pore-decay simulator)

Use :mod:`doras_model` rather than calling these directly: it is the single
wrapper that fixes the pore count, throughput and Dirichlet concentrations.
"""
