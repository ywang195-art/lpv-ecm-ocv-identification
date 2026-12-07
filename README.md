# Joint identification of ECM parameters and OCV with an LPV framework

MATLAB code for the paper

> Y. Wang, P. Dias Longhitano, M. Zagorowska, R. M. G. Ferrari, *A Linear Parameter-Varying Framework for Joint Parameter and Open-Circuit Voltage Identification of Lithium-ion Batteries in Electric Vehicles*, Applied Energy (2026).

The method identifies the SOC-dependent parameters R0, R1, tau1 of a first-order equivalent circuit model (ECM) and the OCV-SOC relationship jointly from dynamic current and voltage data, without an offline OCV test. The discrete-time ECM is written as a linear parameter-varying (LPV) input-output model whose coefficients and OCV are cubic B-splines in SOC. They are identified by a two-stage constrained least-squares algorithm with L1 smoothness regularization:

1. **Stage 1** identifies the pole a1(SOC), constrained to (0, 1).
2. **Stage 2** identifies b0(SOC), b1(SOC) and the OCV(SOC) with a1 fixed.

## Requirements

- MATLAB R2022b or later
- Curve Fitting Toolbox (`spmak`, `fnval`, `fnder`, `fnxtr`)
- [CVX](http://cvxr.com/cvx/)

## Repository structure

```
src/
  lpv_identify.m       identification (the proposed method)
  lpv_simulate.m       free-run voltage simulation of an identified model
  lpv_params.m         R0, R1, tau1, OCV at given SOC values from the spline coefficients
  vaf.m                variance accounted for
examples/
  main.m                     select a dataset, identify on DST, validate on the other profiles
  load_dataset.m             loads a profile with its SOC and the identification settings of the paper
  generate_simulated_data.m  simulated batteries of four chemistries
data/
  prepare_calce_lfp.m        converts the CALCE LFP raw files to MAT files
  simulation/ECM_params_4chemistries.mat
```

## Usage

Open `examples/main.m`, select the dataset and the condition, and run it:

```matlab
dataset   = 'NMC';   % 'SIM', 'NMC' or 'LFP'
condition = 25;      % SIM: 'LFP' | 'LMO' | 'NMC' | 'NCA'; NMC: 0 | 25 | 45; LFP: 0 | 10 | 20 | 25 | 30 | 40 | 50
```

The script identifies the model on the DST profile, compares the identified parameters with the true values (simulated data) or the identified OCV with the OCV test (CALCE data), and validates the model by free-run simulation on the FUDS, US06 (and BJDST) profiles. The data are looked for in `data/`; to use another folder, set `data_root` in the workspace before running.

To apply the method to your own data:

```matlab
addpath('src')
% ib: current (A, positive for charge), vb: voltage (V), z: SOC (-), dt: sampling period (s)
[r0, r1, tau1, ocv, vb_fit, c_a1, c_b0, c_b1, c_oc, knots] = ...
    lpv_identify(ib, vb, z, dt, knot_span, lambda*ones(4,1));
vb_sim = lpv_simulate(ib_new, z_new, c_a1, c_b0, c_b1, c_oc, knots);
```

`knot_span` sets the number of uniform knot spans over the SOC range of the data and `lambda` the regularization coefficients of a1, b0, b1 and the OCV.

## Data

The datasets are not included in this repository. They are publicly available from the [CALCE battery data](https://calce.umd.edu/data) website.

| Dataset | Reference | Files expected in `data/` |
|---|---|---|
| CALCE NMC (INR 18650-20R) | Zheng et al. (2016) | `CALCE/NMC_<PROFILE>_<T>_80.mat`, PROFILE = DST, FUDS, US06, BJDST; T = 0, 25, 45 |
| CALCE LFP (A123) | Xing et al. (2014) | `CALCE/LFP_<PROFILE>_<T>C.mat`, `CALCE/LFP_OCV_<T>C.mat`, PROFILE = DST, FUDS, US06; T = 0, 10, ..., 50 |
| Simulated batteries | Tran et al. (2021) | `simulation/sim_data_<CHEM>.mat` |

**CALCE NMC.** Each file holds the dynamic discharge segment that starts at 80% SOC and ends at the lower cut-off voltage: `t` (s), `ib` (A), `vb` (V), and the points `SOC`, `OCV` of the low-current OCV test.

**CALCE LFP.** Unzip the dynamic (`A123_DST-US06-FUDS-<T>.zip`) and OCV (`A123_OCV<T>-<date>.zip`) archives and run

```matlab
prepare_calce_lfp('<folder with DST-US06-FUDS-* folders>', '<folder with OCV* folders>')
```

**Simulated batteries.** Run `examples/generate_simulated_data.m` after placing `CALCE/NMC_DST_25_80.mat`. The ECM parameters and OCV curves are taken from Tran et al. (2021); the current profile is the CALCE NMC DST profile at 25 °C scaled to +1C/-2C.

## References

- F. Zheng, Y. Xing, J. Jiang, B. Sun, J. Kim, M. Pecht, Influence of different open circuit voltage tests on state of charge online estimation for lithium-ion batteries, Applied Energy 183 (2016) 513–525.
- Y. Xing, W. He, M. Pecht, K. L. Tsui, State of charge estimation of lithium-ion batteries using the open-circuit voltage at various ambient temperatures, Applied Energy 113 (2014) 106–115.
- M.-K. Tran, A. DaCosta, A. Mevawalla, S. Panchal, M. Fowler, Comparative study of equivalent circuit models performance in four common lithium-ion batteries: LFP, NMC, LMO, NCA, Batteries 7 (2021) 51.

## License

MIT, see [LICENSE](LICENSE).
