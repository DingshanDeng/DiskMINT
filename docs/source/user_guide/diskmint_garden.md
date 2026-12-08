# DiskMINT-GARDEN

DiskMINT-GARDEN (Grid of Astrochemical Radiative Disk EmissioN) is the machine-learning inference API for estimating disk properties from observed millimeter continuum and $\mathrm{C^{18}O}$ fluxes. Unlike a full DiskMINT model run, it does not run RADMC-3D or the chemistry network. It uses XGBoost regressors trained on the DiskMINT-GARDEN model grid.

**Available since DiskMINT v1.7.0; grid table, uncertainties and Bayesian inference since v1.8.0**

The current API provides inverse inference for:

- Gas mass
- Dust mass
- Gas-to-dust ratio
- Characteristic radius $R_c$

## Installation

Install the optional ML dependencies before using the API:

```bash
pip install "diskmint[garden]"
```

## Single-Target Inference

Run inference for one target with a single call:

```python
import diskmint.garden.infer as infer

result = infer.from_observations(
    flux_mm=120.0,       # millimeter continuum flux density [mJy]
    flux_c18o=850.0,     # C18O integrated line flux [mJy km/s]
    distance=140.0,      # distance [pc]
    mstar=0.8,           # stellar mass [M_sun]
    rdust_90=80.0,       # 90 percent dust radius [au]
    band="band6",        # band6: C18O J=2-1; band7: C18O J=3-2
)

print(result["Mgas_pred_Msun"], result["gtd_pred_dimless"], result["Rc_pred_au"])
```

## Table Inference

For tables, use `infer.from_dataframe(...)` with columns for continuum flux density, $\mathrm{C^{18}O}$ integrated flux, distance, stellar mass, and `Rdust_90_au`. The returned table includes:

- `Mgas_pred_Msun`
- `Mdust_pred_Msun`
- `gtd_pred_dimless`
- `Rc_pred_au`
- `is_outside_grid`
- `outside_features`
- `nn_dist`

Always check the grid-domain diagnostics. A flagged prediction means the observed inputs fall outside the model training domain and should be treated as an extrapolation warning, not as a precise physical constraint.

## Bundled Models

The package bundles two trained artifacts:

| Model | Line input | Validation note |
|---|---|---|
| `band6` | $\mathrm{C^{18}O}$ J=2-1 | test $R^2 \approx 0.9824$ |
| `band7` | $\mathrm{C^{18}O}$ J=3-2 | test $R^2 \approx 0.9835$ |

Both models take the Band 6 continuum luminosity and 90 % dust radius; `band7` combines them with the $\mathrm{C^{18}O}$ J=3-2 line. The models were trained on all 480 models of the grid table below (June 23, 2026). Predictions outside the training domain are clipped to the grid limits and should be treated as extrapolation warnings.

**Since v1.8** the models are stored in XGBoost's own format (`*.ubj` plus `*_meta.json`, see `diskmint.garden.model_io`), which stays readable across xgboost versions; the predictions are bit-identical to the v1.7 pickles. The pickles are still shipped for one release: `infer.load_model("band6", fmt="joblib")`.

## Grid Table (since v1.8)

The grid summary table behind the models ships with the package (grid version 1.6.2.2, 480 models: 6 stellar masses, 5 gas masses each, 4 gas-to-dust ratios, 4 $R_c$). It is a summary of the model observables and diagnostic flags, not the full RADMC-3D / chemistry outputs.

```python
from diskmint.garden import grid

df = grid.load_grid()                 # all models, with flags
clean = grid.load_grid(clean=True)    # drop is_GI, gas_is_thick, is_PD_candidate (300 left)
b7 = grid.select_band(df, "band7")    # standard observable names for one band
```

The flag thresholds are scientific choices (documented in `grid.CLEAN_FLAGS`), so the full table is the default.

## Uncertainties (since v1.8)

`diskmint.garden.uncertainty` gives 16/50/84 % ranges from two sources:

- observational errors, by Monte Carlo over the inputs (works with the bundled model);
- model spread, from a bootstrap ensemble trained with `diskmint.garden.train`.

```python
from diskmint.garden import infer, train, uncertainty

obs = infer.observables_from_fluxes(table)      # table with err_flux_mm_mjy, err_flux_c18o_mjy_kms, err_Rdust_90_au
mc = uncertainty.predict_with_ensemble_and_obs_unc(infer.load_model("band6"), obs, Nmc=300)
models = train.bootstrap_ensemble_models(band="band6", B=100)   # a few minutes
ens = uncertainty.predict_with_ensemble_and_obs_unc(models, obs, Nmc=100)
ens[["mdisk_p16", "mdisk_p50", "mdisk_p84", "gtd_p50", "rc_p50"]]
```

`uncertainty.clip_predictions_to_conditional_grid` clips predicted gas masses to the grid's ($M_{\rm gas}$, $L_{\rm C^{18}O}$) envelope for the source's stellar mass.

## Bayesian Grid Inference (since v1.8)

`diskmint.garden.bayes.BayesGridInfer` fits an RBF surrogate to the grid, evaluates it on a dense parameter grid, and returns posteriors for $M_{\rm gas}$, gas-to-dust ratio (or $M_{\rm dust}$) and $R_c$. It needs only numpy, scipy and pandas (matplotlib for the plots).

```python
from diskmint.garden import bayes

bg = bayes.BayesGridInfer.from_packaged_grid(band="band6", dense_n=80)
out = bg.infer_df(obs, gtd_display="mdust")     # mdisk_bayes, mdisk_bayes_lo/hi, mdust_bayes, rc_bayes, ...
```

Use `dense_n` large enough that the dense-grid spacing is smaller than the posterior width.

For a minimal runnable example, see {doc}`../examples/example_garden`.
