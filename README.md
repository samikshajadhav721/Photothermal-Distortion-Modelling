# Photothermal Distortion Modelling and Adaptive Compensation in Optical Components

## Project Overview

This project uses MATLAB and Simulink to study how laser heating affects a fused-silica optical window and how the resulting optical distortion can be reduced using a simulated adaptive mirror system.

The model studies heat generation, radial heat diffusion, temperature-dependent optical changes, optical path difference (OPD), and adaptive compensation.

## Project Objectives

- Model the spatial intensity distribution of a Gaussian laser beam.
- Calculate laser absorption and heat generation.
- Simulate radial heat diffusion and heat loss.
- Study the thermo-optic effect and thermal expansion.
- Calculate thermally induced optical path difference (OPD).
- Develop a simulated nine-actuator adaptive compensation system.
- Evaluate compensation performance under different operating conditions and actuator constraints.

## Tools Used

- MATLAB
- Simulink
- Numerical modelling
- Thermal analysis
- Optical path difference analysis
- Constrained optimisation and feedback control

## Project Structure

- `MATLAB_Scripts/` — MATLAB scripts for modelling, simulation and analysis.
- `Simulink_Models/` — Simulink models, including the integrated model.
- `Figures/` — Simulation plots and visual results organised by stage.
- `Results/` — Selected saved simulation results.

## Key Simulation Results

Under nominal simulated conditions:

- Original RMS optical path difference: approximately 37.91 nm.
- Compensated RMS optical path difference: approximately 0.316 nm.
- Reduction in RMS optical distortion: approximately 99.17%.
- Number of simulated radial thermal cells: 201.
- Number of simulated mirror actuators: 9.

## Important Note

This is a computational modelling and simulation project. The adaptive mirror and optical system are simulated; no physical deformable mirror or experimental optical setup was constructed or tested.

The numerical results depend on the assumptions and parameters used in the model.

## Author

Ms. Samiksha Jadhav
