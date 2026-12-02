# Construct a Stan data list for the CDCM model

Prepares the input data and hypothesis indexing structures required by
the CDCM Stan program.

## Usage

``` r
get_stan_dat(
  data,
  hypothesis_idxs,
  ode_solver_type = 1,
  tol = 1e-05,
  sigma_nu = 0.5,
  sigma_nu_self = 0.125,
  rate_sigma = 0.5,
  conv = 1,
  max_num_steps = 10^6,
  ar1 = FALSE,
  sigma_rho = 0.5,
  micro = FALSE,
  M = 1,
  micro_index = 0,
  hrf_length = 32
)
```

## Arguments

- data:

  A list containing the observed time series and experimental design. It
  must contain:

  - `times`: a numeric vector of observation times

  - `u`: a \\T \times n_u\\ matrix encoding the experimental stimulus
    inputs

  - `y_obs`: a \\T \times m\\ matrix of observed ROI-level BOLD signals

- hypothesis_idxs:

  A list specifying the hypothesized nonzero entries of the connectivity
  matrices. It must contain:

  - `A_idxs`: a 2-column matrix of \\(i,j)\\ indices for the baseline
    connectivity matrix \\A\\

  - `B_idxs`: a 3-column matrix of \\(k,i,j)\\ indices for the
    modulatory matrices \\B_k\\, where \\k\\ indexes the stimulus
    dimension

  - `C_idxs`: a 2-column matrix of \\(i,j)\\ indices for the
    driving-input matrix \\C\\

- ode_solver_type:

  Integer code specifying the ODE solver used in the Stan program
  (default = 1; piecewise analytic solution, faster than CKRK numeric
  integration = 0).

- tol:

  Numeric tolerance used for both relative and absolute ODE solver
  tolerances (default = 1e-5; used for CKRK numeric integration).

- sigma_nu:

  Prior scale for off-diagonal neural connectivity parameters (default =
  0.5).

- sigma_nu_self:

  Prior scale for diagonal self-connectivity parameters (default =
  0.125; tighter prior is needed).

- rate_sigma:

  Rate parameter for the prior on observation noise.

- conv:

  Integer indicator controlling whether convolution with the HRF is
  performed in the Stan model (default = 1; leave as-is unless you want
  latent z(t) instead of y(t)).

- max_num_steps:

  Maximum number of ODE solver steps allowed (default = 10^6; CKRK
  numeric solver only).

- ar1:

  Logical; if `TRUE`, the errors in each region follow a stationary
  AR(1) process with region-specific coefficient `rho`, and `sigma` is
  the innovation standard deviation. If `FALSE` (default), errors are
  independent over time.

- sigma_rho:

  Prior scale for the AR(1) coefficients, `rho ~ normal(0, sigma_rho)`
  truncated to (-1, 1) (default = 0.5). Used only when `ar1 = TRUE`.

- micro:

  Logical; if `TRUE`, the neural ODE is solved and convolved with the
  HRF on a micro-time grid with step `TR / M`, and the mean is kept at
  the scan times. If `FALSE` (default), the TR-grid convolution of Eq. 3
  is used. Requires `ode_solver_type = 1` and `data$times[1]` equal to
  the TR.

- M:

  Integer number of micro-time steps per TR (default = 1). Used only
  when `micro = TRUE`. `M = ceiling(TR / 0.5)` gives a step of at most
  0.5 s.

- micro_index:

  Integer pairing of HRF lags and latent states on the micro-time grid:
  `0` (default) pairs \\h(k\\dt)\\ with \\z(t_j - k\\dt)\\, the pairing
  of Eq. 3; `1` pairs \\h(k\\dt)\\ with \\z(t_j - (k-1)\\dt)\\. Used
  only when `micro = TRUE`.

- hrf_length:

  HRF support in seconds for the micro-time convolution (default = 32).
  Used only when `micro = TRUE`.

## Value

A named list containing the data, dimensions, changepoint structure,
hypothesis index matrices, prior hyperparameters, and solver settings
required by the CDCM Stan program.

## Details

This function validates the structure of the supplied data and
hypothesis index objects, computes changepoints in the experimental
design, and returns a named list in the format required by the CDCM Stan
model.

In addition, the function evaluates a set of design diagnostics via
[`check_design_identifiability`](https://kaitlyn-fales.github.io/cdcm/reference/check_design_identifiability.md).
If those sufficient conditions are not satisfied, a warning is issued.
This warning is intended as a practical diagnostic only: failure to
satisfy these conditions does not necessarily imply non-identifiability,
but it may indicate that the design is weak for reliable estimation.

Note on notation: this package uses `m` for the number of brain regions
and `n_u` for the number of stimulus inputs, matching the internal Stan
implementation. In the accompanying manuscript, these quantities are
denoted \\d\\ and \\m\\, respectively. Thus, package `m` corresponds to
manuscript \\d\\, and package `n_u` corresponds to manuscript \\m\\.

The returned Stan data list can be used for either single-chain or
multi-chain sampling. Its structure does not depend on the number of
chains.
