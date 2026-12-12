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

## Modelling Workflow

The project follows a sequential computational workflow:

1. **Laser Beam Modelling**  
   Generate the spatial intensity distribution of a Gaussian laser beam.

2. **Optical Absorption and Heat Generation**  
   Calculate absorbed laser power and the resulting thermal energy input.

3. **Thermal Analysis**  
   Solve the radial heat diffusion model to obtain the temperature distribution.

4. **Thermo-Optic and Thermal Expansion Analysis**  
   Calculate refractive-index changes and dimensional expansion caused by heating.

5. **Optical Distortion Calculation**  
   Determine the thermally induced optical path difference (OPD).

6. **Adaptive Compensation**  
   Use a simulated nine-actuator adaptive mirror system to compensate for the optical distortion.

7. **Performance Evaluation**  
   Evaluate residual RMS OPD, actuator displacement and actuator slew-rate constraints.

   ## Physical Model Specifications

The simulation considers a circular fused-silica optical window subjected to Gaussian laser irradiation.

| Parameter | Value |
|---|---:|
| Optical component | Fused-silica transmissive window |
| Geometry | Circular |
| Diameter | 50 mm |
| Thickness | 5 mm |
| Laser input power | 10 W |
| Gaussian beam radius | 5 mm |
| Assumed optical absorption | 1% |
| Radial discretization | 201 cells |
| Adaptive actuators | 9 |

## Simulation Results

The integrated MATLAB/Simulink simulation demonstrated significant reduction in thermally induced optical distortion using the simulated adaptive compensation system.

| Performance Metric | Simulation Result |
|---|---:|
| Initial thermal RMS OPD | 37.911 nm |
| Compensated RMS OPD | 0.316285 nm |
| RMS OPD reduction | 99.1657% |
| Maximum actuator displacement | 73.078 nm |
| Permitted actuator stroke | ±75 nm |
| Maximum actuator slew rate | 3.08 nm/s |
| Permitted slew rate | 5 nm/s |

### Key Findings

- The adaptive compensation system substantially reduced the thermally induced optical distortion.
- The compensated RMS OPD was approximately 0.316 nm.
- The simulated actuator displacement remained within the specified stroke limit.
- The actuator slew rate remained below the specified maximum limit.

**Note:** These results are from numerical simulation and do not represent experimental measurements.

### Modelling Assumptions

- Axisymmetric radial thermal modelling.
- Spatially varying Gaussian laser intensity.
- Illustrative optical absorption of 1%.
- Thermo-optic and thermal expansion contributions to OPD.
- Simulated adaptive mirror compensation using nine actuators.
- Numerical simulation rather than experimental validation.

## Tools Used

- MATLAB R2026b Update 1 (Version 26.2)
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

## Visual Results

The following figures illustrate the thermal response, thermally induced optical distortion, adaptive compensation performance, and actuator constraint verification obtained from the integrated simulation. 

### 1. Thermal vs Compensated Optical Path Difference

![Thermal vs Compensated OPD](Photothermal_Adaptive_Compensation/Figures/Stage10_Integrated/Stage10_Thermal_vs_Compensated_OPD.png)

### 2. Temperature Response

![Temperature Response](Photothermal_Adaptive_Compensation/Figures/Stage10_Integrated/Stage10_Temperature_Response.png)

### 3. Actuator Displacement

![Actuator Displacement](Photothermal_Adaptive_Compensation/Figures/Stage10_Integrated/Stage10_Actuator_Displacement.png)

### 4. Actuator Constraint Verification

![Actuator Constraints](Photothermal_Adaptive_Compensation/Figures/Stage10_Integrated/Stage10_Actuator_Constraints.png)


## How to Run the Project

### Requirements

- MATLAB
- Simulink
- MATLAB toolboxes required by the model

### Project Setup

1. Download or clone this repository.
2. Open the `Photothermal_Adaptive_Compensation` folder.
3. Add the following folders to the MATLAB path:
   - `MATLAB_Scripts`
   - `Simulink_Models`
4. Ensure that the following parameter files are available in the `Results` folder:

- `photothermal_stage9_2_parameters.mat`
- `photothermal_integrated_controller_parameters.mat`
5. Open `photothermal_adaptive_compensation_full.slx` from the `Simulink_Models` folder.
6. Initialize the model using its configured initialization callback.
7. Run the simulation.

The initialization script automatically loads the controller and thermal plant parameters and prepares the dynamic laser input.

### Important Files

| File | Purpose |
|---|---|
| `initialize_photothermal_integrated_model.m` | Initializes the integrated model |
| `photothermal_adaptive_compensation_full.slx` | Full integrated Simulink model |
| `photothermal_adaptive_compensation_clean.slx` | Clean Simulink model |
| `photothermal_integrated_controller_parameters.mat` | Controller parameters |
| `photothermal_stage9_2_parameters.mat` | Thermal plant parameters |
| `photothermal_stage10_integrated_results.mat` | Integrated simulation results |

## Limitations and Future Scope

### Current Limitations

- The study is based on numerical modelling and MATLAB/Simulink simulations.
- Experimental validation using a physical optical component has not been performed.
- Optical absorption is assumed to be 1% for the nominal simulation.
- The adaptive mirror and actuator responses are simulated rather than experimentally implemented.
- The thermal model uses an axisymmetric radial representation.

### Future Scope

- Experimental validation using a laser-heated fused-silica optical component.
- Comparison of simulated temperature distributions with experimental measurements.
- Investigation of different optical materials and absorption coefficients.
- Evaluation of alternative actuator configurations and control strategies.
- Extension of the model to more complex thermal and optical boundary conditions.

## Reproducibility Checklist

The following files and conditions are required to reproduce the integrated simulation:

- [ ] MATLAB and Simulink installed.
- [ ] All project MATLAB scripts available in `MATLAB_Scripts`.
- [ ] Integrated Simulink model available in `Simulink_Models`.
- [ ] `photothermal_stage9_2_parameters.mat` available in `Results`.
- [ ] `photothermal_integrated_controller_parameters.mat` available in `Results`.
- [ ] Project folders added to the MATLAB path.
- [ ] Initialization script executed successfully.
- [ ] Integrated Simulink simulation completed without errors.

The simulation results may vary slightly depending on MATLAB version, solver settings, and numerical tolerances.

## Important Note

This is a computational modelling and simulation project. The adaptive mirror and optical system are simulated; no physical deformable mirror or experimental optical setup was constructed or tested.

The numerical results depend on the assumptions and parameters used in the model.

## Author

Ms. Samiksha Jadhav
