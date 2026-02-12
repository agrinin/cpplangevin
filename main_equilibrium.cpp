// main_equilibrium.cpp
// Basic equilibrium simulation - particle in second potential well

#include <iostream>
#include <fstream>
#include <vector>
#include <chrono>
#include <filesystem>
#include <ctime>
#include <iomanip>
#include <mpi.h>

#include "gaussian_beam.h"
#include "particle.h"
#include "parameters.h"
#include <Eigen/Dense>

namespace fs = std::filesystem;

int main(int argc, char** argv) {
    // Initialize MPI
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Simulation parameters
    const int N = 1 << 24;        // 16,777,216 steps (~1 second at 16 MHz)
    const double Fs = 16e6;       // Sampling frequency (Hz)
    const double dt = 1.0 / Fs;

    // Two counter-propagating beams at 45 degrees
    Eigen::Vector3d k1(0.0, -1.0/std::sqrt(2.0), 1.0/std::sqrt(2.0));
    Eigen::Vector3d k2(0.0, -1.0/std::sqrt(2.0), -1.0/std::sqrt(2.0));
    
    // Beam waists at origin
    Eigen::Vector3d r0_1(0.0, 0.0, 0.0);
    Eigen::Vector3d r0_2(0.0, 0.0, 0.0);

    GaussTEM00 beam1(wx0, wy0, zRx, zRy, E0, k1, k, 0.0, 0.0, r0_1);
    GaussTEM00 beam2(wx0, wy0, zRx, zRy, E0, k2, k, 0.0, M_PI, r0_2);

    CombinedBeamField combined(beam1, beam2);

    // Initial position: second potential well
    Eigen::Vector3d initPos(0.0, -1.69e-7, -1.61e-6);
    Eigen::Vector3d initVel(0.0, 0.0, 0.0);

    Particle particle(initPos, initVel, combined);

    // Storage
    std::vector<Eigen::Vector3d> positions, velocities;
    positions.reserve(N);
    velocities.reserve(N);

    auto start_time = std::chrono::high_resolution_clock::now();

    if (rank == 0) {
        std::cout << "Starting equilibrium simulation..." << std::endl;
        std::cout << "Time steps: " << N << ", dt: " << dt << " s" << std::endl;
    }

    // Main simulation loop
    for (int i = 0; i < N; ++i) {
        particle.updateEulerMaruyama(dt);
        positions.push_back(particle.getPosition());
        velocities.push_back(particle.getVelocity());

        if (rank == 0 && i % (N/100) == 0) {
            std::cout << "Progress: " << (100*i)/N << "%\r" << std::flush;
        }
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    double comp_time = std::chrono::duration<double>(end_time - start_time).count();

    // Save results (rank 0 only)
    if (rank == 0) {
        fs::path outdir("./results_equilibrium");
        fs::create_directories(outdir);

        auto now = std::chrono::system_clock::now();
        std::time_t t = std::chrono::system_clock::to_time_t(now);
        std::tm tm{};
        #ifdef _WIN32
        localtime_s(&tm, &t);
        #else
        localtime_r(&t, &tm);
        #endif

        std::stringstream ss;
        ss << std::put_time(&tm, "%Y%m%d_%H%M%S");
        
        std::string fname = "equilibrium_" + ss.str() + ".txt";
        std::ofstream ofs((outdir / fname).string());

        if (ofs.is_open()) {
            ofs << "# Equilibrium simulation - particle in second well\n";
            ofs << "# Sampling rate: " << Fs << " Hz\n";
            ofs << "# Total time: " << N*dt << " s\n";
            ofs << "time\tX\tY\tZ\tVx\tVy\tVz\n";
            
            for (int i = 0; i < N; ++i) {
                double t = i * dt;
                ofs << t << "\t"
                    << positions[i].x() << "\t"
                    << positions[i].y() << "\t"
                    << positions[i].z() << "\t"
                    << velocities[i].x() << "\t"
                    << velocities[i].y() << "\t"
                    << velocities[i].z() << "\n";
            }
            ofs.close();
            std::cout << "\nResults saved to " << fname << std::endl;
        }
        
        std::cout << "Simulation completed in " << comp_time << " s" << std::endl;
    }

    MPI_Finalize();
    return 0;
}