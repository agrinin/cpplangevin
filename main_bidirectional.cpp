// main_bidirectional.cpp
// Full bidirectional control: well 2 -> well 1 -> well 2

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

    const int N = 1 << 25;  // Longer simulation for full protocol
    const double Fs = 32e6;
    const double dt = 1.0 / Fs;
    
    // Two modulation frequencies
    const double f_mod_phase1 = 21137.51;  // For 2nd -> 1st well
    const double f_mod_phase2 = 77858.8;   // For 1st -> 2nd well
    
    std::vector<double> last_z_positions(25, -1.61e-6);
    
    double alpha = 0.0;
    int modulation_phase = 0;  // 0: relax, 1: mod1, 2: relax, 3: mod2, 4: final relax
    bool first_transition = false;
    bool second_transition = false;
    
    double phase1_start = 0.1;  // Start first modulation after 0.1s relaxation
    double phase2_start = 0.0;
    double phase3_start = 0.0;
    
    const double threshold_1 = -0.78e-6;
    const double threshold_2 = -1.4e-6;
    const double relax_duration = 0.1;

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
    std::vector<double> alphas, times;
    const int store_step = 1000;
    positions.reserve(N/store_step);
    velocities.reserve(N/store_step);
    alphas.reserve(N/store_step);
    times.reserve(N/store_step);

    auto start_time = std::chrono::high_resolution_clock::now();

    if (rank == 0) std::cout << "Starting bidirectional control protocol..." << std::endl;

    // Main loop
    for (int i = 0; i < N; ++i) {
        double t = i * dt;
        double f_mod = (modulation_phase < 2) ? f_mod_phase1 : f_mod_phase2;

        // State machine for phase control
        if (modulation_phase == 0) {
            // Phase 0: Initial relaxation
            alpha = 0.0;
            if (t >= relax_duration) {
                modulation_phase = 1;
                if (rank == 0) std::cout << "Starting phase 1: modulation to first well\n";
            }
        } else if (modulation_phase == 1) {
            // Phase 1: First modulation (to first well)
            if (!first_transition) {
                alpha = std::min(beta * (t - relax_duration), 1.0);
                double avg_z = std::accumulate(last_z_positions.begin(), last_z_positions.end(), 0.0) 
                             / last_z_positions.size();
                if (avg_z > threshold_1) {
                    first_transition = true;
                    modulation_phase = 2;
                    alpha = 0.0;
                    phase2_start = t;
                    if (rank == 0) std::cout << "First transition at t=" << t << " s\n";
                }
            }
        } else if (modulation_phase == 2) {
            // Phase 2: Second relaxation + second modulation
            if (!second_transition) {
                double elapsed = t - phase2_start;
                if (elapsed < relax_duration) {
                    alpha = 0.0;
                } else {
                    alpha = beta * (elapsed - relax_duration);
                    double avg_z = std::accumulate(last_z_positions.begin(), last_z_positions.end(), 0.0) 
                                 / last_z_positions.size();
                    if (avg_z < threshold_2) {
                        second_transition = true;
                        modulation_phase = 3;
                        alpha = 0.0;
                        phase3_start = t;
                        if (rank == 0) std::cout << "Second transition at t=" << t << " s\n";
                    }
                }
            }
        } else {
            // Phase 3: Final relaxation
            alpha = 0.0;
        }

        // Modulate E0
        double E_mod = E0 * std::sqrt(std::max(0.0, 1.0 - alpha * std::sin(2.0*M_PI*f_mod*t)));
        beam1.setE0(E_mod);
        beam2.setE0(E_mod);

        particle.updateEulerMaruyama(dt);

        last_z_positions[i % last_z_positions.size()] = particle.getPosition().z();

        // Store data
        if (i % store_step == 0) {
            times.push_back(t);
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
        fs::path outdir("./results_bidirectional");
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
        
        std::string fname = "bidirectional_" + ss.str() + ".txt";
        std::ofstream ofs((outdir / fname).string());

        if (ofs.is_open()) {
            ofs << "# Bidirectional control: well 2 -> well 1 -> well 2\n";
            ofs << "# f_mod_1: " << f_mod_phase1 << " Hz, f_mod_2: " << f_mod_phase2 << " Hz\n";
            ofs << "time\tX\tY\tZ\tVx\tVy\tVz\talpha\n";
            
            for (size_t i = 0; i < positions.size(); ++i) {
                ofs << times[i] << "\t"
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