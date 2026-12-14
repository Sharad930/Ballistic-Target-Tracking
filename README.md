Course Project – AE6106: Bayesian Estimation for Tracking and Navigation

A group project on Ballistic Target Tracking, involving the implementation and comparison of Linear Kalman Filter (LKF), Extended Kalman Filter (EKF), Unscented Kalman Filter (UKF), and Particle Filter (PF).

The project considers nonlinear ballistic dynamics with altitude-dependent atmospheric density, nonlinear drag, and radar measurements. The filters are evaluated based on estimation accuracy, consistency, and computational efficiency.

#Team Members
Sharad Rajbhar
Jayakrishnan S
Melam Yajna Sai Manikanta
Vinay Kathiriya



# Ballistic Target Tracking

MATLAB implementation of ballistic-target state estimation using four filtering approaches: Linear Kalman Filter (LKF), Extended Kalman Filter (EKF), Unscented Kalman Filter (UKF), and a Sequential Importance Resampling Particle Filter (SIR-PF) with regularization.

## Project overview

The target is modelled in a two-dimensional Cartesian plane. The state is

\[
\mathbf{x}_k = [x_k,\; v_{x,k},\; y_k,\; v_{y,k}]^T.
\]

The discrete-time dynamics include gravity and nonlinear aerodynamic drag. Atmospheric density varies with altitude. Radar measurements are generated in range and elevation, then transformed into Cartesian measurements for the filters.

## Repository structure

```text
Ballistic-Target-Tracking/
├── README.md
├── .gitignore
└── MATLAB/
    ├── true_states.m
    ├── LKF.m
    ├── EKF.m
    ├── UKF.m
    ├── PF.m
    └── plot_results.m
```

## Requirements

- MATLAB with support for scripts containing local functions.
- Statistics and Machine Learning Toolbox functions are used by the particle-filter and plotting scripts (`mvnrnd`, `chi2inv`).
- The plotting script uses `readmatrix`, `tiledlayout`, and `theme`; availability depends on MATLAB release.

## How to run

Run the scripts from the `MATLAB` directory, in this order:

1. `true_states.m` — generates and saves `truth_data.mat`.
2. `LKF.m` — runs the Linear Kalman Filter and writes `LKF_Outdata.dat`.
3. `EKF.m` — runs the Extended Kalman Filter and writes `EKF_Outdata.dat`.
4. `UKF.m` — runs the Unscented Kalman Filter and writes `UKF_Outdata.dat`.
5. `PF.m` — runs the Particle Filter and writes `PF_Outdata.dat`.
6. `plot_results.m` — reads the four output data files, compares the estimates, and saves figures as PNG files.

Run each script in the same MATLAB working directory so generated data and output files can be found by the subsequent scripts.

## Model parameters

The scripts currently use a sampling interval of 2 s, 60 samples, gravitational acceleration of 9.81 m/s², ballistic coefficient parameter `beta = 40000`, and process-noise intensity `q = 1`. Initial state and measurement-noise settings are defined in `true_states.m` and the filter scripts.

## Outputs

The scripts generate state-estimation data files and figures for state estimates, trajectory, innovations, covariance spectral radii, estimation errors, three-sigma bounds, and NEES consistency (where implemented in the plotting workflow).

Generated `.mat`, `.dat`, and `.png` files are not included in this source-only repository by default; they are recreated by running the scripts.

## Implementation note

The LKF implementation currently computes its transition Jacobian once at the initial true state and reuses that matrix. Review this modelling choice before treating the LKF as a fully independent, operational estimator, since it uses the initial true state for linearization. The source files are preserved as supplied; no algorithmic changes have been made in this repository package.
