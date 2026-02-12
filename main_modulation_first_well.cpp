// main_modulation_first_well.cpp
// Parametric modulation to transition from second well to first well

#include <iostream>
#include <fstream>
#include <vector>
#include <chrono>
#include <filesystem>
#include <ctime>
#include <iomanip>
#include <numeric>
#include <cmath>
#include <mpi.h>

#include "gaussian_beam.h"
#include "particle.h"
#include "parameters.h"
#include <Eigen/Dense>

namespace fs = std::filesystem;

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    const int N = 1 << 24;
    const double Fs = 32e6;
    const double dt = 1.0 / Fs;
    const double f_mod = 21137.51;  // Modulation frequency for transition to first well
    
    // Track last positions for transition detection
    std::vector<double> last_z_positions(25, -1.61e-6);
    const double transition_threshold_z = -0.78e-6;
    bool transition_detected = false;
    double alpha = 0.0;
    double transition_time = 0.0;

    // Build beams
    Eigen::Vector3d k1(0.0, -1/std::sqrt(2.0), 1/std::sqrt(2.0));
    Eigen::Vector3d k2(0.0, -1/std::sqrt(2.0), -1/std::sqrt(2.0));
    Eigen::Vector3d r0_1(0.0, 0.0, 0.0);
    Eigen::Vector3d r0_2(0.0, 0.0, 0.0);

    GaussTEM00 beam1(wx0, wy0, zRx, zRy, E0, k1, k, 0.0, 0.0, r0_1);
    GaussTEM00 beam2(wx0, wy0, zRx, zRy, E0, k2, k, 0.0, M_PI, r0_2);
    CombinedBeamField combined(beam1, beam2);

    // Initial position: second well
    Eigen::Vector3d initPos(0.0, -1.69e-7, -1.61e-6);
    Eigen::Vector3d initVel(0.0, 0.0, 0.0);
    Particle particle(initPos, initVel, combined);

    std::vector<Eigen::Vector3d> positions, velocities;
    std::vector<double> alphas;
    const int store_step = 1000;
    positions.reserve(N/store_step);
    velocities.reserve(N/store_step);
    alphas.reserve(N/store_step);

    auto start_time = std::chrono::high_resolution_clock::now();

    if (rank == 0) std::cout << "Starting modulation to first well..." << std::endl;

    // Main loop
    for (int i = 0; i < N; ++i) {
        double t = i * dt;

        // Ramp alpha until transition
        if (!transition_detected) {
            alpha = std::min(beta * t, 1.0);
        } else {
            alpha = 0.0;  // Turn off modulation after transition
        }

        // Modulate E0
        double E_mod = E0 * std::sqrt(std::max(0.0, 1.0 - alpha * std::sin(2.0*M_PI*f_mod*t)));
        beam1.setE0(E_mod);
        beam2.setE0(E_mod);

        particle.updateEulerMaruyama(dt);

        // Check for transition
        last_z_positions[i % last_z_positions.size()] = particle.getPosition().z();
        if (!transition_detected) {
            double avg_z = std::accumulate(last_z_positions.begin(), last_z_positions.end(), 0.0) 
                         / last_z_positions.size();
            if (avg_z > transition_threshold_z) {
                transition_detected = true;
                transition_time = t;
                if (rank == 0) {
                    std::cout << "Transition detected at t = " << t << " s" << std::endl;
                }
            }
        }

        // Store data
        if (i % store_step == 0) {
            positions.push_back(particle.getPosition());
            velocities.push_back(particle.getVelocity());
            alphas.push_back(alpha);
        }

        if (rank == 0 && i % (N/100) == 0) {
            std::cout << "Progress: " << (100*i)/N << "%\r" << std::flush;
        }
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    double comp_time = std::chrono::duration<double>(end_time - start_time).count();

    // Save results
    if (rank == 0) {
        fs::path outdir("./results_modulation");
        fs::create_directories(outdir);

        auto now = std::chrono::system_clock::now();
        std::time_t raw = std::chrono::system_clock::to_time_t(now);
        std::tm tm{};
        #ifdef _WIN32
        localtime_s(&tm, &raw);
        #else
        localtime_r(&raw, &tm);
        #endif

        std::stringstream ss;
        ss << std::put_time(&tm, "%Y%m%d_%H%M%S");
        
        std::string fname = "modulation_to_first_" + ss.str() + ".txt";
        std::ofstream ofs((outdir / fname).string());

        if (ofs.is_open()) {
            ofs << "# Modulation from second to first well\n";
            ofs << "# f_mod: " << f_mod << " Hz, beta: " << beta << "\n";
            ofs << "# Transition time: " << transition_time << " s\n";
            ofs << "time\tX\tY\tZ\tVx\tVy\tVz\talpha\n";
            
            for (size_t i = 0; i < positions.size(); ++i) {
                double t = i * store_step * dt;
                ofs << t << "\t"
                    << positions[i].x() << "\t"
                    << positions[i].y() << "\t"
                    << positions[i].z() << "\t"
                    << velocities[i].x() << "\t"
                    << velocities[i].y() << "\t"
                    << velocities[i].z() << "\t"
                    << alphas[i] << "\n";
            }
            ofs.close();
            std::cout << "\nResults saved to " << fname << std::endl;
        }
        
        std::cout << "Simulation completed in " << comp_time << " s" << std::endl;
    }

    MPI_Finalize();
    return 0;
}