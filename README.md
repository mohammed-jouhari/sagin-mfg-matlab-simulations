# Mean-Field Game Orchestration of Multi-Tier Offloading in SAGIN (MATLAB code)

This repository contains the MATLAB code of the letter

> M. Jouhari and H. Benaddi, "Mean-Field Game Orchestration of Multi-Tier
> Computation Offloading in Space-Air-Ground Integrated Networks,"
> *IEEE Networking Letters* (revised manuscript NL2026-0617).

It reproduces all the numerical results of the revised letter (Fig. 2, Table II and
the values given in the text) and the additional computations of the response to
the reviewers (Tables R1 to R3).

## Model

IoT devices (or IoT gateways) process their work locally or offload it to a shared
aerial edge server and to a LEO satellite server. The satellite uplink follows an
elevation-based link budget (3GPP TR 38.821, Set-1 LEO-600 S-band uplink), each
device has its own uplink channel of bandwidth B, and the on-board capacity is
constant. The devices interact only through the loads of the shared servers, which
gives a mean-field game of controls. The orchestrator clears one price path per tier
(Algorithm 1). The capacity of a shared tier is per device, so the total capacity is
N times the per-device capacity.

## How to run

1. Open MATLAB (R2019b or newer, no toolbox needed) or GNU Octave 8 in this folder.
2. Run `main_sagin_mfg`.
3. The results are saved in `results/*.mat`, the console prints the values of the
   letter, and Fig. 2 is written to `figures/fig_benchmarks.pdf`.

Run time: about two hours in GNU Octave on one core; MATLAB is usually faster. Each
experiment can also be run alone, for example `exp_finite_n('results')`.

The finite-population results (`exp_finite_n`) use random draws with fixed seeds. The
random generators of MATLAB and Octave differ, so these values can change slightly
between the two, mainly for the smallest population (N = 100) and for the Nash gap.

The C version of the device-side HJB solver is built and run with

```
gcc -O2 -DREAL=float hjb_device.c -o hjb_device -lm
./hjb_device results/hjb_in.bin results/hjb_ref.bin 200 results/U_float.bin
```

after `exp_device_solver('results')` has written its inputs. It prints the number of
floating-point operations, the memory, the run time, the difference with the MATLAB
policy and the storage of the checkpointing option. Use `-DREAL=double` for the
double-precision reference.

## Where each result of the letter comes from

| Letter | Code |
|---|---|
| Table I (parameters), Eq. (1)-(2) (LEO link) | `sagin_params.m`, `leo_link.m`, `sagin_update.m` |
| Algorithm 1, price clearing (12) | `mfg_solve.m`, `clear_prices.m` |
| HJB (7), policy (9), FPK (10) | `hjb_backward.m`, `fpk_forward.m`, `build_generator.m` |
| Prices (6) and Pigouvian price (11) | `tier_prices.m` |
| Benchmarks CA, PS, LO, DPP | `mfg_solve.m` (mode `GRD`), `heuristic_policy.m`, `dpp_policy.m`, `run_all_methods.m` |
| Fig. 2 and Section IV-B | `exp_benchmarks.m`, `plot_benchmarks.m` |
| Table II, residuals; Section IV-C, uniqueness and monotonicity checks | `exp_convergence.m` |
| Table II, finite populations, Nash gap | `exp_finite_n.m`, `finite_n_sim.m`, `nash_gap.m`, `policy_value.m` |
| Section IV-C, fixed total capacity | `exp_fixed_capacity.m` |
| Table II and Section IV-D, sensitivity | `exp_sensitivity.m` |
| Table II and Section IV-D, ablation | `exp_ablation.m` |
| Section IV-D, cases where the link variation matters (Table R1) | `exp_link_profile.m` |
| Section III-E, device-side solver (Tables R2 and R3) | `exp_device_solver.m`, `hjb_device.c` |

## Using the solver in your own work

```matlab
P = sagin_params();
P = sagin_set(P, 'lambda', 0.8);
S = mfg_solve(P, 'MFG');
R = evaluate_policy(S.U, P);
```

`mfg_solve` accepts the modes `'MFG'` (Nash equilibrium), `'MFC'` (Pigouvian price,
social optimum) and `'GRD'` (congestion-agnostic). `sagin_set` accepts `'lambda'`,
`'sigma'`, `'capA'`, `'capS'`, `'capShared'`, `'enable'`, `'linkMean'`, `'Bw'`, `'T'`,
`'wq'`, `'wT'`, `'b'` and `'m0'`. `S.a` gives the broadcast price paths and `S.U` the
policy; `R` contains the cost, delay, energy, peak utilization and dropped work.

## License

MIT, see `LICENSE`.
