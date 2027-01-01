---
name: md-msm
description: Build and validate Markov state models from molecular dynamics - feature choice, tICA, clustering, implied timescales, Chapman-Kolmogorov test, stationary free energies, and binding or transition rates - with deeptime. Use for kinetics from many trajectories, including PaCS-MD.
---

# Markov state model

Use deeptime from the mdtbx environment (`mdtbx cmd python`). Keep the script in
the calculation directory.

## Steps

1. One feature array per continuous trajectory, shape (frames, features), equal
   time step. Never join trajectories; pass a list. Replica-exchange
   trajectories cannot be used.
2. Features: distances, contacts, sine and cosine of dihedrals (never the angles
   themselves). Drop those that only follow tumbling or diffusion.
3. Reduce with tICA; look at what each component means.
4. Cluster with a fixed seed. Repeat with other numbers of states.
5. Choose the lag time from the implied timescales, before looking at the result.
6. Validate, then derive quantities with their posterior errors.

```python
import numpy as np
from deeptime.clustering import KMeans
from deeptime.markov import TransitionCountEstimator
from deeptime.markov.msm import BayesianMSM, MaximumLikelihoodMSM


def assign(features, n_states, seed):
    """Cluster all trajectories together, label each one separately."""
    model = KMeans(n_states, fixed_seed=seed, max_iter=500).fit(
        np.concatenate(features)
    )
    model = model.fetch_model()
    return [model.transform(item) for item in features], model.cluster_centers


def implied_timescales(labels, lags, count=3):
    """Return timescales in frames, one row per lag."""
    rows = []
    for lag in lags:
        counts = TransitionCountEstimator(lag, "sliding").fit_fetch(labels)
        model = MaximumLikelihoodMSM().fit_fetch(counts.submodel_largest())
        values = model.timescales(count)
        rows.append(np.pad(values, (0, count - len(values)), constant_values=np.nan))
    return np.array(rows)


def bayesian_msm(labels, lag, samples=100):
    """Return a posterior and the original labels of its states."""
    counts = TransitionCountEstimator(lag, "effective").fit_fetch(labels)
    active = counts.submodel_largest()
    return BayesianMSM(n_samples=samples).fit_fetch(active), active.state_symbols
```

## Checks

- Implied timescales are flat within error from the chosen lag on, and longer
  than that lag.
- Chapman-Kolmogorov: the model at lag τ predicts the one at kτ
  (`model.ck_test`).
- The largest connected set holds nearly all frames. Report the fraction; what is
  outside has no free energy. Bound and unbound must both be inside, connected by
  transitions in both directions.
- The answer does not depend on the number of states, on the seed, or on leaving
  out one trial.
- `md-check`: number of trajectories, frames in each, feature units.

## Derived quantities

- ΔG of state A relative to B: −RT ln(π_A / π_B).
- Uncertainty: the standard deviation over posterior samples. Do not divide it by
  the square root of the number of samples; that number is yours to choose.
- Rates from mean first passage times: k_off = 1/MFPT(bound→unbound),
  k_on = 1/(MFPT(unbound→bound) · C), with C = 1 / (N_A V_u) and the V_u below.
  MFPTs from deeptime are in frames when the lag is in frames.
- Standard binding free energy: ΔG° = −RT ln(π_b / π_u) − RT ln(V_u / 1661 Å³), where
  V_u is the volume the ligand explores in the unbound definition. State both
  distance definitions.
- −RT ln(k_on / k_off · 1 M) equals ΔG° only for two states. States that are
  neither bound nor unbound change the passage times but not π_b / π_u, so report
  their population with any difference, and do not treat it as an error by itself.

Then `md-cite`.
