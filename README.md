# Photothermal Distortion Modelling and Adaptive Compensation in Optical Components

## Project Overview

This project uses MATLAB and Simulink to investigate laser-induced thermal distortion in a fused-silica optical window and its compensation using a simulated adaptive mirror system.

The computational model integrates Gaussian laser beam modelling, optical absorption, radial heat diffusion, thermo-optic effects, thermal expansion, optical path difference (OPD) calculation, and constrained adaptive compensation.

The objective is to study how laser-induced temperature variations affect optical performance and evaluate the effectiveness of a nine-actuator adaptive compensation system.

## Project Objectives

- Model the spatial intensity distribution of a Gaussian laser beam.
- Calculate optical absorption and laser-induced heat generation.
- Simulate radial heat diffusion and thermal losses.
- Investigate temperature-dependent refractive-index changes and thermal expansion.
- Calculate thermally induced optical path difference (OPD).
- Develop a simulated nine-actuator adaptive mirror compensation system.
- Implement actuator stroke and slew-rate constraints.
- Evaluate compensation performance using area-weighted RMS OPD.

## Modelling Workflow

The project follows a sequential computational workflow:

1. **Laser Beam Modelling**  
   Generate the spatial intensity distribution of a Gaussian laser beam.

2. **Optical Absorption and Heat Generation**  
   Calculate absorbed laser power and the resulting thermal energy input.

3. **Thermal Analysis**  
   Solve the radial heat diffusion model to obtain the transient temperature distribution.

4. **Thermo-Optic and Thermal Expansion Analysis**  
   Calculate refractive-index changes and dimensional expansion caused by heating.

5. **Optical Distortion Calculation**  
   Determine the thermally induced optical path difference (OPD).

6. **Adaptive Compensation**  
   Use a simulated nine-actuator adaptive mirror system to compensate for the optical distortion through constrained optimisation and actuator dynamics.

7. **Performance Evaluation**  
   Evaluate uncompensated and compensated RMS OPD, actuator displacement, and actuator slew-rate constraints.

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
| Radial discretisation | 201 cells |
| Number of simulated actuators | 9 |

## Simulation Results

The integrated MATLAB/Simulink simulation demonstrates substantial reduction in thermally induced optical distortion using the simulated adaptive compensation system.

### Integrated Simulation Performance

| Performance Metric | Simulation Result |
|---|---:|
| Uncompensated thermal RMS OPD (final simulation time) | 37.911015 nm |
| Compensated residual RMS OPD | 0.316285 nm |
| RMS OPD reduction | 99.165717% |
| Maximum actuator displacement | 73.078336 nm |
| Permitted actuator stroke | ±75 nm |
| Maximum actuator slew rate | 3.029313 nm/s |
| Permitted actuator slew rate | 5 nm/s |

### Key Findings

- The simulated adaptive compensation system reduced the uncompensated thermal RMS OPD by approximately 99.17%.
- The final compensated residual RMS OPD was approximately 0.316 nm.
- The maximum actuator displacement remained within the specified ±75 nm stroke limit.
- The maximum actuator slew rate remained below the specified 5 nm/s limit.
- The integrated Simulink model completed the simulation without errors.

These results demonstrate the effectiveness of the proposed computational compensation approach under the selected nominal simulation conditions.

**Note:** The reported performance values are numerical simulation results, not experimental measurements.

## Modelling Assumptions

- Axisymmetric radial thermal modelling.
- Spatially varying Gaussian laser intensity.
- Illustrative optical absorption of 1%.
- Fused-silica material properties.
- Thermo-optic and thermal expansion contributions to OPD.
- Simulated adaptive mirror compensation using nine actuators.
- Assumed actuator influence functions and dynamic response parameters.
- Numerical simulation rather than experimental validation.

## Tools and Techniques

- MATLAB R2026b Update 1 (Version 26.2)
- Simulink
- Numerical modelling and simulation
- Radial heat diffusion analysis
- Thermo-optic modelling
- Optical path difference analysis
- Constrained quadratic optimisation
- Actuator dynamic modelling
- Performance and sensitivity evaluation

## Project Structure

```text
Photothermal-Distortion-Modelling/
│
├── Photothermal_Adaptive_Compensation/
│   ├── MATLAB_Scripts/
│   ├── Simulink_Models/
│   └── Results/
│
├── Stage10_Integrated/
│   ├── Stage10_Actuator_Constraints.fig
│   ├── Stage10_Actuator_Constraints.png
│   ├── Stage10_Actuator_Displacement.fig
│   ├── Stage10_Actuator_Displacement.png
│   ├── Stage10_Temperature_Response.fig
│   ├── Stage10_Temperature_Response.png
│   ├── Stage10_Thermal_vs_Compensated_OPD.fig
│   └── Stage10_Thermal_vs_Compensated_OPD.png
│
├── photothermal_adaptive_compensation_full.slx
├── photothermal_stage10_integrated_results.mat
├── README.md
└── .gitignore
```

The repository also contains the integrated model and results within the project folders.

## Visual Results

The following figures present the performance of the integrated photothermal modelling and adaptive compensation system.

### 1. Thermal vs Compensated Optical Path Difference

Comparison of uncompensated thermal OPD and compensated residual OPD over the simulation period.

![Thermal vs Compensated OPD](Stage10_Integrated/Stage10_Thermal_vs_Compensated_OPD.png)

### 2. Temperature Response

Transient centre, area-weighted mean, and edge temperatures of the optical window.

![Temperature Response](Stage10_Integrated/Stage10_Temperature_Response.png)

### 3. Actuator Displacement

Displacement response of the nine simulated adaptive mirror actuators.

![Actuator Displacement](Stage10_Integrated/Stage10_Actuator_Displacement.png)

### 4. Actuator Constraint Verification

Verification of actuator displacement and slew-rate limits throughout the simulation.

![Actuator Constraints](Stage10_Integrated/Stage10_Actuator_Constraints.png)

## How to Run the Project

### Requirements

- MATLAB R2026b or a compatible MATLAB release.
- Simulink.
- MATLAB toolboxes and functionality required by the model and scripts.

### Project Setup

1. Download or clone this repository.
2. Open the `Photothermal_Adaptive_Compensation` folder.
3. Add the project MATLAB scripts and Simulink model folders to the MATLAB path.
4. Ensure that the required parameter files are available in the `Results` folder:
   - `photothermal_stage9_2_parameters.mat`
   - `photothermal_integrated_controller_parameters.mat`
5. Open `photothermal_adaptive_compensation_full.slx` from the `Simulink_Models` folder.
6. Initialise the model using its configured initialization callback.
7. Run the integrated simulation.

The initialization script automatically loads the controller and thermal plant parameters and prepares the dynamic laser input.

### Important Files

| File | Purpose |
|---|---|
| `initialize_photothermal_integrated_model.m` | Initializes the integrated model |
| `photothermal_adaptive_compensation_full.slx` | Full integrated Simulink model |
| `photothermal_adaptive_compensation_clean.slx` | Clean Simulink model |
| `photothermal_integrated_controller_parameters.mat` | Adaptive controller parameters |
| `photothermal_stage9_2_parameters.mat` | Thermal plant parameters |
| `photothermal_stage10_integrated_results.mat` | Integrated simulation results |

## Limitations and Future Scope

### Current Limitations

- The study is based on numerical modelling and MATLAB/Simulink simulations.
- Experimental validation using a physical optical component has not been performed.
- Optical absorption is assumed to be 1% for the nominal simulation.
- The adaptive mirror and actuator responses are simulated rather than experimentally implemented.
- The thermal model uses an axisymmetric radial representation.
- Actuator influence functions and response parameters are model assumptions rather than experimentally measured characteristics.

### Future Scope

- Experimental validation using a laser-heated fused-silica optical component.
- Comparison of simulated temperature distributions with experimental measurements.
- Investigation of different optical materials and absorption coefficients.
- Evaluation of alternative actuator configurations and control strategies.
- Extension of the model to more complex thermal and optical boundary conditions.
- Investigation of realistic actuator influence functions and experimentally measured system parameters.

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

The numerical results depend on the assumptions, material properties, boundary conditions, and parameters used in the model.

## Author

**Ms. Samiksha Jadhav**
