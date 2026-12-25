# 6U CubeSat attitude simulation

![Animation of the satellite: it tumbles after release, turns its camera to the Earth, then keeps it there during one orbit](images/mission.gif)

> **How this animation was made:** a Python script, [`tools/animation.py`](tools/animation.py), drew the 304 frames from the simulation results, without any image-generation AI.
> The script was written by Claude, an AI assistant.
> The attitude of the satellite, its position on the orbit, the pointing error and the rate error come from the simulation.
> The Earth and stars in the background, the colours, the solar cells and the yellow camera beam are only decoration.

This project simulates how a 6U CubeSat controls its orientation after release.
The satellite first stops tumbling, then turns its camera to the Earth, and finally holds this direction.
The whole mission runs in one continuous MATLAB/Simulink simulation of 10 orbits.

We made it for the *Spacecraft Attitude Dynamics* course at Politecnico di Milano (academic year 2026/2027, group 2, project 180).

## Results

![Rate error and pointing error during 10 orbits, with the detumbling, pointing and targeting phases](images/mission_overview.png)

The first two limits are the mission requirements.
The code checks them on the last 2 orbits, and both are met.

| Quantity | Result | Limit |
|---|---|---|
| Maximum pointing error | $1.53^\circ$ | $3.2^\circ$ |
| Maximum rate error | $1.06 \times 10^{-3}$ rad/s | $1.33 \times 10^{-3}$ rad/s |
| End of detumbling | 104 min (1.08 orbits) | 3 orbits |
| Time to turn to the Earth | 7 min | none |

The rate limit comes from the camera: the image must move by less than one pixel per frame.

## The satellite

| Item | Choice |
|---|---|
| Platform | 6U CubeSat, 6.544 kg, NanoAvionics M6P bus |
| Orbit | Circular dawn-dusk orbit, 550 km, inclination $97.6^\circ$, period 95.6 min |
| Attitude parameters | Direction cosine matrix |
| Sensors | AAC MAG-3 magnetometer, CubeSense Sun Gen 2 sun sensor |
| Actuators | 3 CubeSpace CR0012 magnetic coils, 1 Blue Canyon RWp500 inertia wheel |

The magnetometer gives only one direction, and one direction is not enough to find a full attitude.
The sun sensor gives the second direction.
The dawn-dusk orbit helps, because the satellite never enters the shadow of the Earth during the simulation.

## How it works

```mermaid
flowchart LR
    subgraph C[Continuous world]
        DKE[Orbit, dynamics, kinematics<br/>and environment] --> SEN[Sensors]
        ACT[Coils and wheel] --> DKE
    end
    subgraph D[On-board computer, every 1 s]
        AD[Attitude determination] --> POI[Pointing]
        AD --> TAR[Targeting]
        DET[Detumbling]
        DET --> PL[Phase logic]
        POI --> PL
        TAR --> PL
    end
    SEN --> AD
    SEN --> DET
    PL --> ACT
```

### Motion

Euler's equation gives the angular velocity, and the direction cosine matrix gives the attitude.

```math
I\,\dot{\omega} = I\omega \times \omega + M
\qquad\qquad
\dot{A}_{B/N} = -[\omega\times]\,A_{B/N}
```

### Environment

The model includes four disturbance torques: magnetic, gravity gradient, air drag and solar pressure.
The magnetic torque dominates, so the controller compensates the residual dipole of the satellite.

![Size of the four disturbance torques during the pointing and targeting phases](images/disturbance_torques.png)

The Earth's magnetic field uses the IGRF-14 model up to degree 13.
The field matters twice, because it disturbs the satellite and it also gives the coils their torque.

![World map of the magnetic field strength at 550 km, with the ground track of the first 3 orbits](images/magnetic_field_map.png)

### Attitude determination

The on-board computer compares two measured directions with two known directions, for the Sun and for the magnetic field.
It solves Wahba's problem with a singular value decomposition.

```math
B = \alpha_{mag}\, b_B b_N^T + \alpha_{sun}\, s_B s_N^T = U S V^T
\qquad\qquad
A_{B/N} = U\,\mathrm{diag}(1,\ 1,\ \det U \det V)\,V^T
```

There is no gyroscope, so the angular velocity comes from two successive attitudes.
When the Sun leaves the $\pm 60^\circ$ view of the sensor, the computer predicts the motion with Euler's equation.

![True and estimated yaw rate during the first 2 minutes, with the periods when the sensors see both directions](images/attitude_determination.png)

### Control

| Phase | Goal | Actuators | Law |
|---|---|---|---|
| Detumbling | Stop the spin | Coils | B-dot |
| Pointing | Turn the camera to the Earth | Coils | PD |
| Targeting | Hold the direction | Coils and wheel | PD, with the wheel on the pitch axis |

The B-dot law opposes the change of the measured magnetic field.
The PD law uses the attitude error $\alpha$ and the rate error $\omega_e$.

```math
m = -k_b\,\dot{b}
\qquad\qquad
M_c = -K_p\,\alpha - K_d\,\omega_e
```

![Body rates during detumbling: the total rate falls from 17.3 to 0.5 degrees per second](images/detumbling.png)

During targeting, the controller keeps the error that it sees below $0.2^\circ$ in pitch.
The real error is larger, because the magnetometer has a bias and a misalignment that the computer does not know.

![Pitch error during targeting: the real error mirrors the attitude determination error](images/pitch_error_budget.png)

## Run it

You need MATLAB and Simulink R2026b.

1. Clone the repository.
   ```bash
   git clone https://github.com/Shashb91/Spacecraft-Attidue-Dynamics-Project.git
   ```
2. Open the folder in MATLAB.
3. Run `main.m`.

The script sets every parameter, runs the simulation, opens the figures and prints the requirement checks.
You can change `init.seed_tipoff` to release the satellite with another attitude.

| File | Role |
|---|---|
| `main.m` | It holds all the parameters and starts everything. |
| `Simulation_SAD_Project.slx` | It is the complete simulation model. |
| `Library_SAD_Project.slx` | It holds the custom blocks that the model uses. |
| `plot_figures.m` | It draws all the figures. |
| `igrf_init.m`, `IGRF14coeffs.xlsx` | They prepare the magnetic field model. |
| `images/` | It holds the images of this page. |
| `tools/` | It holds the code that draws these images. |

## The `tools` folder

This folder is only for the images of this page.
The MATLAB simulation does not need it.

The folder holds a copy of the Simulink model written in C, and Python scripts that draw its results.
The copy uses the same parameters and the same random seeds as `main.m`.
It changes phase at the same second as the MATLAB run, and its detumbling rates agree within $0.005\ ^\circ/\mathrm{s}$.

| File | Role |
|---|---|
| `make_images.py` | It runs everything and writes the images in `images/`. |
| `params.py` | It holds the parameters of `main.m`. |
| `sim.c` | It is the copy of the Simulink model. |
| `simulation.py` | It compiles and runs `sim.c`, then reads the results. |
| `plots.py` | It draws the six plots with Matplotlib. |
| `animation.py` | It draws the animation with Cairo. |
| `coastlines.py`, `land-110m.json` | They give the coastlines for the map and the globe. |
| `requirements.txt` | It lists the Python packages to install. |

You need Python 3.10 or later and the `gcc` compiler to draw the images again.

```bash
cd tools
pip install -r requirements.txt
python make_images.py
```

The parameters are written by hand in `params.py`, so a change in `main.m` must be copied there.
The coastlines come from [Natural Earth](https://www.naturalearthdata.com), through the [world-atlas](https://github.com/topojson/world-atlas) package.
Claude, an AI assistant, wrote the code of this folder.

## Limits

- The results above describe one release case (`init.seed_tipoff = 4`).
- The rate error passes its limit for about 9 s in total, around orbits 4 and 5.5, before the 2 orbits that the code checks.
- The model has no Sun search mode. If the Sun stays outside the sensor view after detumbling, the satellite cannot start pointing.
- The orbit plane is fixed, so the model does not include the $J_2$ effect.

## Team and my part

The team has four members: Camilla, Mario, Martina and me ([Shashb91](https://github.com/Shashb91)).

**My part was the simulation itself: the satellite, its environment, its sensors and the final integration.**

- **Simulink library:** I built the custom library, and I made a mask and an icon for each of my 14 blocks.
- **Motion:** I modelled the orbit, the dynamics and the kinematics with the direction cosine matrix.
- **Environment:** I modelled the four disturbance torques and put the IGRF-14 magnetic field into Simulink.
- **Sensors:** I modelled the magnetometer and the sun sensor, with their noise, bias, misalignment, delay and field of view.
- **Prediction without measurements:** I extended the attitude determination, so that it keeps estimating the rate when the Sun is not visible.
- **Integration:** I merged all the parts into one continuous simulation, and I separated the continuous world from the on-board computer. I also organised `main.m` and the figures.

Camilla designed the attitude determination, the actuator models and the control laws for detumbling, pointing and targeting.
