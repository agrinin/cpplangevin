# Changelog

All notable changes to cpplangevin will be documented in this file.

## [1.1.0] - 2026-02-12

### Added
- Multiple main programs for different experiments:
  - `main_equilibrium.cpp`: Basic thermal equilibrium simulation
  - `main_modulation_first_well.cpp`: Parametric transition to first well
  - `main_modulation_second_well.cpp`: Parametric transition to second well  
  - `main_bidirectional.cpp`: Full bidirectional state control
- Runge-Kutta 1.5 integrator for improved accuracy
- Comprehensive README with installation and usage instructions
- CMake build system for all executables

### Fixed
- **Critical**: Gradient calculations now use central differences (O(hÂ²) accuracy)
  - Previously used forward differences (O(h) accuracy)
  - Affects `evalB()` and `Fgrad()` methods
- **Critical**: Maxwell equation correction in `evalB()`
  - Now correctly uses Ï‰ (angular frequency) instead of k (wavenumber)
  - B = (1/iÏ‰)âˆ‡Ã—E is the proper relationship from âˆ‡Ã—E = -iÏ‰B
- Improved numerical stability for high-frequency modulation

### Changed
- Reorganized codebase for GitHub publication
- Enhanced documentation with physics background
- Added detailed comments explaining numerical methods

## [1.0.0] - 2025-03-09 (v10)

### Added
- Bidirectional control protocol with dual-frequency modulation
- Data decimation for long simulations (reduced file sizes)
- Multi-phase state machine for complex protocols

### Changed
- Extended simulation length to 2Â²âµ steps
- Improved transition detection with 25-point averaging

## [0.9.0] - 2025-02-28 (v9)

### Added
- Single-frequency parametric amplitude modulation
- Automatic well-to-well transition detection
- Settling periods after modulation

### Changed
- Fixed Eâ‚€ modulation: E_mod = Eâ‚€âˆš(1 - Î± sin(2Ï€ft))
- Added `setE0()` method to beam classes

## [0.8.0] - 2025-02-25 (v8)

### Changed
- Code cleanup and organization
- Minor bug fixes

## [0.7.0] - 2025-02-25 (v7)

### Added
- Dynamic waist position control via `setR0()`
- Time-dependent beam geometry
- Settling period implementation

### Fixed
- Beam coordinate system consistency

## [0.6.0] - 2025-02-21 (v6)

### Added
- MPI-based parameter sweeps
- Automatic initial position finding
- Waist separation scan from -10 to +10 Î¼m

### Changed
- Improved file organization with timestamped folders

### Known Issues
- Initial position determination sometimes unstable (noted in v6)

## [0.5.0] - 2025-02-21 (v5)

### Added
- Two-beam interference trap
- `CombinedBeamField` class for superposition
- Non-zero initial positions
- Support for multiple potential wells

### Changed
- Increased sampling rate to 32 MHz
- Beam propagation at 45Â° angles

## [0.4.0] - 2025-02-17 (v4)

### âš ï¸ Warning
- This version uses linear harmonic approximation (F = -MÏ‰Â²r)
- Valid only for small displacements near trap center
- **Not recommended** for general use

### Added
- Simplified harmonic trap model for testing

### Removed
- Full Gaussian beam calculations (temporarily)

## [0.3.0] - 2025-02-16 (v3)

### Added
- Initial complete implementation
- Full Gaussian TEM00 beam field calculations
- Gradient force and scattering force
- Langevin dynamics with Euler-Maruyama integrator
- MPI support for parallel trajectories
- Proper Gouy phase implementation

### Physics Implemented
- Paraxial Gaussian beam propagation
- Clausius-Mossotti polarizability with radiative correction
- Gas damping with Knudsen number corrections
- Radiation damping from photon recoil
- Thermal noise from fluctuation-dissipation theorem

---

## Version Numbering

Following semantic versioning: MAJOR.MINOR.PATCH

- **MAJOR**: Incompatible API changes
- **MINOR**: New functionality (backwards compatible)
- **PATCH**: Bug fixes (backwards compatible)