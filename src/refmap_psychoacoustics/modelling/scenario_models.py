"""
scenario_models.py: scenario models for latent_fit.

Importing this module registers the models by name, so either of these works:

    import scenario_models
    fit_latent(..., latent_model="model_name")
    fit_latent(..., latent_model=scenario_models.model_name)

Each model is a plain function. Arguments named in `predictors` are data and every
other argument is a parameter to fit. The @with_bounds rules give the default bounds
by name (a key starting with "_" matches the end of a name).

"""
import numpy as np

from .latent_fit import LATENT_MODELS, with_bounds, with_equation

BOUNDS = {"_a": (-75.0, 75.0)}


@with_equation("""beta_a * predictor""")
@with_bounds(BOUNDS)
def scenario1_(predictor,
               beta_a):
    """Linear model with one term."""
    return beta_a * predictor



LATENT_MODELS.update({"lin_1term": lin_1term})