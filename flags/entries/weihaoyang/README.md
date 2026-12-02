# Metal-printing flag entry

This entry predicts the width and depth of a single track on a bare metal plate. The upstream G20 finite-volume enthalpy solver supplies the width and the conduction estimate of depth. A separately compiled energy-coupling model supplies a second depth estimate. The reported depth is the larger estimate.

For a Gaussian beam of radius `a`, let `X = P / (π H v a²)`, where `P` is incident power, `v` is scan speed and `H` is the sensible volumetric heat required to reach the liquidus. `X` corresponds to the product of normalized enthalpy and normalized thermal diffusion length with absorptivity divided out. The absorptivity is `0.7(1 − exp(−0.66 X))`. The scaling depth is `0.6 a × absorptivity × X`. The parameters come from the published energy-coupling model. The material heat capacity at the high-temperature end of the upstream solid-property table is used as the constant heat capacity in this scaling. [Ye et al. (2019)](https://doi.org/10.1002/adem.201900185)

This is a reduced-order depth estimate. It leaves the reference solver's in-plane model in use and does not resolve the moving free surface, melt-pool flow or beam reflections. This entry was developed with OpenAI Codex.

The upstream evaluator compiles both solvers and supplies the case inputs.

```sh
python3 tools/flags.py run --entry weihaoyang --flag metal-printing
```
