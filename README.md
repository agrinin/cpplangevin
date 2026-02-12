# cpplangevin - C++ Langevin Dynamics for Levitated Optomechanics

High-performance C++ implementation of Langevin dynamics simulations for nanoparticles in optical traps. Accounts for gradient and scattering forces from Gaussian laser beams with full 3D dynamics.

**Author:** Dr. Alexey Grinin  
**Affiliation:** Northwestern University, Center for Fundamental Physics (CFP), Geraci Group

---

## Overview

This codebase implements full 3D Langevin dynamics simulations for dielectric nanoparticles trapped in Gaussian laser beams. The simulations include:

* **Optical Forces:** Gradient force and radiation pressure (scattering force)
* **Damping:** Gas damping (with Knudsen corrections) and radiation damping
* **Stochastic Forces:** Thermal fluctuations from background gas collisions
* **Gaussian Beam Fields:** Arbitrary propagation directions with proper Gouy phase
* **Accurate Numerics:** Central difference method (O(h^2)) for force calculations
* **Multiple Integrators:** Euler-Maruyama (fast) and Runge-Kutta 1.5 (accurate)
* **MPI Support:** Parallel execution for multiple trajectories

This is a C++ port and enhancement of [pylangevin](https://github.com/agrinin/pylangevin), offering ~100x speedup for production simulations.

### Physics

The particle motion is governed by the Langevin equation:

```
M dv/dt = F_grad + F_scatt - Gamma*M*v + sqrt(2*Gamma*M*k_B*T) * xi(t)
```

where:
* `F_grad`: Gradient force from spatial intensity gradients  
  `F_grad = (alpha'/2) * grad(|E|^2)`
* `F_scatt`: Scattering force (radiation pressure)  
  `F_scatt = (alpha''/c) * <S>`
* `Gamma`: Total damping coefficient (gas + radiation)
* `xi(t)`: Gaussian white noise (fluctuation-dissipation theorem)

The optical forces are computed from two counter-propagating Gaussian TEM00 beams at 45 degree incidence angle, creating an interference pattern with multiple potential wells for state-to-state control experiments.

---

## Features

### v1.1.0 Highlights

**Fixed Numerical Accuracy:**
- Central differences (O(h^2)) instead of forward differences (O(h))
- Corrected Maxwell equation: `B = (1/i*omega) * curl(E)`

**Multiple Test Programs:**
- Equilibrium dynamics
- Parametric modulation (well-to-well transitions)
- Bidirectional state control

**Better Integration:**
- Euler-Maruyama: O(sqrt(dt)), ~4M steps/second
- Runge-Kutta 1.5: O(dt^1.5), ~1.3M steps/second

See [CHANGES.md](CHANGES.md) for full version history.

---

## Installation

### Prerequisites

* **C++17** compatible compiler (GCC >= 7, Clang >= 5, Intel >= 19)
* **CMake** >= 3.12
* **MPI** (OpenMPI, MPICH, or Intel MPI)
* **Eigen3** library (header-only)

### On Linux/macOS

```bash
# Install dependencies (Ubuntu/Debian)
sudo apt-get install cmake g++ libeigen3-dev libopenmpi-dev

# Or on macOS with Homebrew
brew install cmake eigen open-mpi

# Build
git clone https://github.com/agrinin/cpplangevin.git
cd cpplangevin
mkdir build && cd build
cmake ..
make -j8

# Executables will be in build/:
ls -lh equilibrium modulation_first modulation_second bidirectional
```

### On HPC Clusters

```bash
# Load modules (adjust for your cluster)
module load cmake/3.20
module load gcc/11.2.0
module load openmpi/4.1.1
module load eigen/3.4

# Build
mkdir build && cd build
cmake ..
make -j16
```

---

## Quick Start

### 1. Basic Equilibrium Simulation

```bash
cd build
mpirun -n 1 ./equilibrium
```

**Output:** `results_equilibrium/equilibrium_TIMESTAMP.txt`

This simulates a particle at thermal equilibrium in the second potential well (~1 second of data at 16 MHz sampling).

### 2. Parametric Modulation to First Well

```bash
mpirun -n 1 ./modulation_first
```

**Output:** `results_modulation/modulation_to_first_TIMESTAMP.txt`

Applies amplitude modulation at 21.1 kHz to drive the particle from the second to the first potential well.

### 3. Bidirectional Control

```bash
mpirun -n 1 ./bidirectional
```

**Output:** `results_bidirectional/bidirectional_TIMESTAMP.txt`

Full protocol: well 2 -> well 1 -> well 2 using two different modulation frequencies.

---

## Usage

### Program Descriptions

| Program | Description | Use Case |
|---------|-------------|----------|
| `equilibrium` | Thermal equilibrium in 2nd well | PSD analysis, trap calibration |
| `modulation_first` | 2nd -> 1st well transition | State preparation experiments |
| `modulation_second` | 1st -> 2nd well transition | Reverse state transfer |
| `bidirectional` | Full 2->1->2 protocol | Bidirectional control demo |

### Running on HPC Clusters

#### SLURM Example

Create `submit.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=cpplangevin
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=2:00:00
#SBATCH --mem=4G

module load gcc/11.2.0
module load openmpi/4.1.1

cd build
./equilibrium
```

Submit: `sbatch submit.sh`

#### PBS Example

Create `submit.pbs`:

```bash
#!/bin/bash
#PBS -N cpplangevin
#PBS -l nodes=1:ppn=1
#PBS -l walltime=2:00:00
#PBS -l mem=4gb

cd $PBS_O_WORKDIR/build
./equilibrium
```

Submit: `qsub submit.pbs`

---

## Output Format

All programs generate tab-separated files:

```
# Header comments
time    X        Y        Z        Vx       Vy       Vz       [alpha]
(s)     (m)      (m)      (m)      (m/s)    (m/s)    (m/s)    (-)
```

Modulation programs include `alpha` column (modulation depth 0-1).

### Example Analysis (Python)

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

# Load data
data = np.loadtxt('results_equilibrium/equilibrium_*.txt',
                  comments='#', skiprows=3)
t, x, y, z = data[:,0], data[:,1], data[:,2], data[:,3]

# Plot trajectory
plt.figure(figsize=(10,4))
plt.plot(t[:10000], z[:10000]*1e6)
plt.xlabel('Time (s)')
plt.ylabel('Z position (um)')
plt.show()

# Compute PSD (Welch method)
fs = 1/(t[1]-t[0])  # Sampling frequency
f, Pz = signal.welch(z, fs, nperseg=fs//100)

plt.figure()
plt.loglog(f, Pz)
plt.xlabel('Frequency (Hz)')
plt.ylabel('PSD (m^2/Hz)')
plt.grid(True, alpha=0.3)
plt.show()
```

---

## Customization

### Modify Physical Parameters

Edit `parameters.h`:

```cpp
// Particle
const double R = 170e-9 / 2;   // Radius (m)
const double n = 1.4439;        // Refractive index
const double rho = 2200;        // Density (kg/m^3)

// Laser
const double P0 = 0.4;          // Power (W)
const double lambda_laser = 1560e-9;  // Wavelength (m)

// Gas
const double Tgas = 300.0;      // Temperature (K)
const double Pgas = 266.44;     // Pressure (Pa)
```

Rebuild: `make -j8`

### Switch Integration Method

In any main file, replace:

```cpp
particle.updateEulerMaruyama(dt);  // Fast, O(sqrt(dt))
```

with:

```cpp
particle.updateRK15(dt);  // Accurate, O(dt^1.5), 3x slower
```

Recommended for modulation frequencies > 50 kHz.

### Adjust Data Storage

To reduce file size, modify `store_step`:

```cpp
const int store_step = 1000;  // Save every 1000th point
```

---

## Performance

Typical benchmarks (single core, Intel Xeon Gold 6248):

| Integrator | Steps/second | 16M steps time |
|------------|--------------|----------------|
| Euler-Maruyama | ~4.0M | ~4 seconds |
| Runge-Kutta 1.5 | ~1.3M | ~12 seconds |

The C++ implementation is ~100x faster than the equivalent Python code ([pylangevin](https://github.com/agrinin/pylangevin)).

---

## Numerical Methods

### Central Difference Gradients (v1.1.0 fix)

Force calculations use central differences for O(h^2) accuracy:

```cpp
// Forward difference (OLD, v <= 1.0):
dF/dx ~= (F(x+h) - F(x))/h              // O(h) error

// Central difference (NEW, v >= 1.1):
dF/dx ~= (F(x+h) - F(x-h))/(2h)         // O(h^2) error
```

This applies to:
- Electric field gradients in `evalB()`
- Intensity gradients in `Fgrad()`

### Maxwell Equation Correction (v1.1.0 fix)

Magnetic field calculation now uses correct frequency:

```cpp
// WRONG (v <= 1.0):
B = (1/(i*k)) * curl(E)

// CORRECT (v >= 1.1):
B = (1/(i*omega)) * curl(E)     // From curl(E) = -i*omega*B
```

where `omega = 2*pi*c/lambda` is the angular frequency.

---

## Project Structure

```
cpplangevin/
|-- CMakeLists.txt              # Build configuration
|-- README.md                   # This file
|-- LICENSE                     # MIT License
|-- CHANGES.md                  # Version history
|-- .gitignore                  # Git ignore rules
|
|-- Core Implementation:
|   |-- parameters.h            # Physical constants
|   |-- gaussian_beam.h/.cpp    # Electromagnetic field calculations
|   +-- particle.h/.cpp         # Langevin dynamics
|
+-- Experiments:
    |-- main_equilibrium.cpp              # Basic equilibrium
    |-- main_modulation_first_well.cpp    # Transition to 1st well
    |-- main_modulation_second_well.cpp   # Transition to 2nd well
    +-- main_bidirectional.cpp            # Full bidirectional control
```

---

## Physical Background

### Trap Frequencies

For a Gaussian beam trap, oscillation frequencies are approximately:

```
omega_x,y ~= sqrt(3*C * P0/(pi*rho*c * w_x * w_y^2))
omega_z   ~= sqrt(3*C * P0/(pi*rho*c * w_x * w_y * z_R))
```

where `C = (n^2-1)/(n^2+2)` and `z_R` is the Rayleigh range.

### Damping Mechanisms

**Gas Damping** (dominant at ~100-1000 Pa):

```
Gamma_gas = (6*pi*eta*R/M) * f(Kn)
```

where `eta` is gas viscosity and `f(Kn)` includes slip corrections for Knudsen number `Kn = ell/R`.

**Radiation Damping** (from photon recoil):

```
Gamma_rad = (2/5) * P_scattered / (2*pi*M*c^2)
```

### Polarizability

Clausius-Mossotti relation with radiative correction:

```
alpha = 3*V*eps0 * (n^2-1)/(n^2+2)

alpha_corrected = alpha / (1 - i*alpha*k^3/(6*pi*eps0))
```

---

## Troubleshooting

### Build Errors

**Eigen not found:**

```bash
# Ubuntu/Debian
sudo apt-get install libeigen3-dev

# Or specify path manually
cmake -DEIGEN3_INCLUDE_DIR=/path/to/eigen ..
```

**MPI not found:**

```bash
# Check MPI installation
which mpicc
mpirun --version

# Load module on cluster
module load openmpi
```

### Runtime Issues

**Segmentation fault:**
- Check available memory: `ulimit -s unlimited`
- Reduce `N` (number of time steps)

**No output files:**
- Check write permissions in current directory
- Results folders are created automatically

---

## Citation

If you use this code in your research, please cite:

```
@software{cpplangevin2026,
  author = {Grinin, Alexey},
  title = {cpplangevin: C++ Langevin Dynamics for Levitated Optomechanics},
  year = {2026},
  publisher = {GitHub},
  url = {https://github.com/agrinin/cpplangevin},
  note = {Developed at Northwestern University, Center for Fundamental Physics}
}
```

Related Python implementation:

```
@software{pylangevin2024,
  author = {Grinin, Alexey},
  title = {pylangevin: Python Langevin Dynamics for Optical Trapping},
  year = {2024},
  publisher = {GitHub},
  url = {https://github.com/agrinin/pylangevin}
}
```

---

## Related Work

* **pylangevin:** Python implementation (slower but more flexible)  
  [https://github.com/agrinin/pylangevin](https://github.com/agrinin/pylangevin)

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

---

## Contact

For questions, bug reports, or collaborations:

* **Author:** Dr. Alexey Grinin
* **Institution:** Northwestern University, Center for Fundamental Physics (CFP)
* **Email:** alexey.grinin@gmail.com
* **GitHub:** [https://github.com/agrinin](https://github.com/agrinin)

---

## Acknowledgments

This work was developed at the Center for Fundamental Physics at Northwestern University as part of the Geraci Group's research program in levitated optomechanics.

Inspired by and compatible with [pylangevin](https://github.com/agrinin/pylangevin).
