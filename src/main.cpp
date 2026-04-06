#include "dem.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

static void print_usage() {
    std::cout
        << "dem_sim — HPSC Assignment 1 (3D DEM, OpenMP)\n"
        << "Modes:\n"
        << "  --mode freefall [--out results/freefall.csv]\n"
        << "  --mode constvel [--out results/constvel.csv]\n"
        << "  --mode bounce [--out results/bounce.csv]  (default --steps 500000 if omitted)\n"
        << "  --mode experiment --particles N [--steps M] [--out-prefix results/exp]\n"
        << "  --mode profile --particles N [--steps M]\n"
        << "  --mode benchmark --particles N [--steps M] [--repeats R] [--csv]\n"
        << "  --mode verify --particles N [--steps M]\n"
        << "  --mode gridbench --particles N [--steps M]\n"
        << "  --mode dtstudy (free-fall error vs dt)\n"
        << "  --mode snapshot --particles N [--steps M]  (CSV positions for viz)\n"
        << "Common: --dt 1e-5 --kn 5e4 --gamma 2 --Lx 1 --Ly 1 --Lz 1\n"
        << "Parallel: set OMP_NUM_THREADS; build with -fopenmp\n";
}

static SimState clone_state(const SimState& s) {
    SimState t;
    t.particles = s.particles;
    t.force = s.force;
    t.param = s.param;
    return t;
}

static double max_position_diff(const SimState& a, const SimState& b) {
    double m = 0.0;
    for (size_t i = 0; i < a.particles.size(); ++i) {
        const Vec3 d = a.particles[i].x - b.particles[i].x;
        m = std::max(m, std::abs(d.x));
        m = std::max(m, std::abs(d.y));
        m = std::max(m, std::abs(d.z));
    }
    return m;
}

static bool ensure_out_dir(const std::string& path) {
    const auto pos = path.find_last_of('/');
    if (pos == std::string::npos) {
        return true;
    }
    // Caller should mkdir -p results; we only warn
    (void)path;
    return true;
}

int main(int argc, char** argv) {
    std::string mode = "help";
    std::string out_path = "results/freefall.csv";
    std::string out_prefix = "results/experiment";
    int particles = 200;
    int steps = 5000;
    bool steps_set = false;
    int repeats = 4;
    double dt = 1e-5;
    double kn = 5.0e4;
    double gn = 2.0;
    double Lx = 1.0, Ly = 1.0, Lz = 1.0;
    bool csv = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) {
            mode = argv[++i];
        } else if (a == "--out" && i + 1 < argc) {
            out_path = argv[++i];
        } else if (a == "--out-prefix" && i + 1 < argc) {
            out_prefix = argv[++i];
        } else if (a == "--particles" && i + 1 < argc) {
            particles = std::atoi(argv[++i]);
        } else if (a == "--steps" && i + 1 < argc) {
            steps = std::atoi(argv[++i]);
            steps_set = true;
        } else if (a == "--repeats" && i + 1 < argc) {
            repeats = std::atoi(argv[++i]);
        } else if (a == "--dt" && i + 1 < argc) {
            dt = std::atof(argv[++i]);
        } else if (a == "--kn" && i + 1 < argc) {
            kn = std::atof(argv[++i]);
        } else if (a == "--gamma" && i + 1 < argc) {
            gn = std::atof(argv[++i]);
        } else if (a == "--Lx" && i + 1 < argc) {
            Lx = std::atof(argv[++i]);
        } else if (a == "--Ly" && i + 1 < argc) {
            Ly = std::atof(argv[++i]);
        } else if (a == "--Lz" && i + 1 < argc) {
            Lz = std::atof(argv[++i]);
        } else if (a == "--csv") {
            csv = true;
        } else if (a == "-h" || a == "--help") {
            print_usage();
            return 0;
        } else {
            std::cerr << "Unknown arg: " << a << "\n";
            print_usage();
            return 2;
        }
    }

    if (mode == "bounce" && !steps_set) {
        steps = 500000;
    }

    SimParams base;
    base.Lx = Lx;
    base.Ly = Ly;
    base.Lz = Lz;
    base.kn = kn;
    base.gamma_n = gn;
    base.dt = dt;

    if (mode == "constvel" && out_path == "results/freefall.csv") {
        out_path = "results/constvel.csv";
    }
    if (mode == "bounce" && out_path == "results/freefall.csv") {
        out_path = "results/bounce.csv";
    }

    auto ensure_results = []() { std::filesystem::create_directories("results"); };

    if (mode == "freefall") {
        ensure_results();
        base.g = {0.0, 0.0, -9.81};
        SimState s;
        s.param = base;
        initialize_free_fall(s, 0.5 * Lz);
        const double z0 = s.particles[0].x.z;
        const double gmag = 9.81;
        std::vector<double> tv, znum, zana;
        for (int k = 0; k < steps; ++k) {
            timestep_serial(s, nullptr);
            const double t = static_cast<double>(k + 1) * base.dt;
            const double zex = z0 - 0.5 * gmag * t * t;
            tv.push_back(t);
            znum.push_back(s.particles[0].x.z);
            zana.push_back(zex);
        }
        ensure_out_dir(out_path);
        {
            std::ofstream out(out_path);
            out << "t,z_num,z_analytical,error\n";
            out << std::scientific << std::setprecision(17);
            for (size_t i = 0; i < tv.size(); ++i) {
                const double err = znum[i] - zana[i];
                out << tv[i] << "," << znum[i] << "," << zana[i] << "," << err << "\n";
            }
        }
        std::cout << "Wrote " << out_path << "\n";
        return 0;
    }

    if (mode == "constvel") {
        ensure_results();
        base.g = {0.0, 0.0, 0.0};
        SimState s;
        s.param = base;
        initialize_constant_velocity(s, {2.0, 0.0, 0.0});
        const double x0 = s.particles[0].x.x;
        std::ofstream out(out_path);
        out << "t,x_num,x_exact\n";
        out << std::scientific << std::setprecision(17);
        for (int k = 0; k < steps; ++k) {
            const double t = k * base.dt;
            timestep_serial(s, nullptr);
            const double xex = x0 + 2.0 * t;
            out << t << "," << s.particles[0].x.x << "," << xex << "\n";
        }
        std::cout << "Wrote " << out_path << "\n";
        return 0;
    }

    if (mode == "bounce") {
        ensure_results();
        base.g = {0.0, 0.0, -9.81};
        SimState s;
        s.param = base;
        initialize_bounce(s, 0.6 * Lz);
        std::ofstream out(out_path);
        out << "t,z,vz,ke\n";
        out << std::scientific << std::setprecision(17);
        for (int k = 0; k < steps; ++k) {
            timestep_serial(s, nullptr);
            const double t = (k + 1) * base.dt;
            const double ke = kinetic_energy(s);
            out << t << "," << s.particles[0].x.z << "," << s.particles[0].v.z << "," << ke << "\n";
        }
        std::cout << "Wrote " << out_path << "\n";
        return 0;
    }

    if (mode == "experiment") {
        ensure_results();
        base.g = {0.0, 0.0, -9.81};
        SimState s;
        s.param = base;
        initialize_random_cloud(s, particles, 42);
        std::ostringstream oss;
        oss << out_prefix << "_N" << particles << "_ke.csv";
        const std::string pth = oss.str();
        std::ofstream out(pth);
        out << "step,t,ke,max_speed,contacts\n";
        out << std::scientific << std::setprecision(17);
        for (int k = 0; k < steps; ++k) {
            const double t = k * base.dt;
            timestep_serial(s, nullptr);
            out << k << "," << t << "," << kinetic_energy(s) << "," << max_speed(s) << ","
                << count_overlapping_pairs(s) << "\n";
        }
        std::cout << "Wrote " << pth << "\n";
        return 0;
    }

    if (mode == "profile") {
        base.g = {0.0, 0.0, -9.81};
        SimState s;
        s.param = base;
        initialize_random_cloud(s, particles, 42);
        ProfileStats acc{};
        { // warmup JIT / caches
            SimState tmp = clone_state(s);
            for (int k = 0; k < 50; ++k) {
                timestep_serial(tmp, nullptr);
            }
        }
        for (int k = 0; k < steps; ++k) {
            ProfileStats p{};
            timestep_serial(s, &p);
            acc.t_zero += p.t_zero;
            acc.t_gravity += p.t_gravity;
            acc.t_pairs += p.t_pairs;
            acc.t_walls += p.t_walls;
            acc.t_integrate += p.t_integrate;
            acc.t_total += p.t_total;
            acc.pair_checks += p.pair_checks;
            acc.pair_contacts += p.pair_contacts;
        }
        const double inv = 1.0 / static_cast<double>(steps);
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "=== Profile (serial, mean per timestep) ===\n";
        std::cout << "particles=" << particles << " steps=" << steps << "\n";
        std::cout << "t_zero=" << acc.t_zero * inv << " s\n";
        std::cout << "t_gravity=" << acc.t_gravity * inv << " s\n";
        std::cout << "t_pairs=" << acc.t_pairs * inv << " s (" << (100.0 * acc.t_pairs / acc.t_total) << "%)\n";
        std::cout << "t_walls=" << acc.t_walls * inv << " s\n";
        std::cout << "t_integrate=" << acc.t_integrate * inv << " s\n";
        std::cout << "t_total=" << acc.t_total * inv << " s\n";
        std::cout << "pair_checks/step=" << static_cast<double>(acc.pair_checks) / steps << "\n";
        std::cout << "pair_contacts/step=" << static_cast<double>(acc.pair_contacts) / steps << "\n";
        return 0;
    }

    if (mode == "benchmark") {
#ifndef _OPENMP
        std::cerr << "Build with OpenMP for parallel benchmark.\n";
#endif
        base.g = {0.0, 0.0, -9.81};
        SimState s0;
        s0.param = base;
        initialize_random_cloud(s0, particles, 42);

        double sumt = 0.0;
        int timed = 0;
        for (int r = 0; r < repeats; ++r) {
            SimState s = clone_state(s0);
            const auto t0 = std::chrono::high_resolution_clock::now();
            for (int k = 0; k < steps; ++k) {
#ifdef _OPENMP
                timestep_parallel(s, nullptr);
#else
                timestep_serial(s, nullptr);
#endif
            }
            const auto t1 = std::chrono::high_resolution_clock::now();
            const double sec = std::chrono::duration<double>(t1 - t0).count();
            if (r > 0) {
                sumt += sec;
                ++timed;
            }
        }
        const double mean = timed > 0 ? sumt / timed : 0.0;
        int thr = 1;
#ifdef _OPENMP
        thr = omp_get_max_threads();
#endif
        if (csv) {
            std::cout << thr << "," << mean << "\n";
        } else {
            std::cout << "threads=" << thr << " particles=" << particles << " steps=" << steps
                      << " mean_wall_seconds=" << mean << "\n";
        }
        return 0;
    }

    if (mode == "verify") {
        base.g = {0.0, 0.0, -9.81};
        SimState s_serial;
        s_serial.param = base;
        initialize_random_cloud(s_serial, particles, 42);
        SimState s_par = clone_state(s_serial);
        for (int k = 0; k < steps; ++k) {
            timestep_serial(s_serial, nullptr);
#ifdef _OPENMP
            timestep_parallel(s_par, nullptr);
#else
            timestep_serial(s_par, nullptr);
#endif
        }
        const double diff = max_position_diff(s_serial, s_par);
        std::cout << "max|pos_serial - pos_parallel| = " << std::scientific << diff << "\n";
        std::cout << "(Multi-thread atomics may introduce small drift vs serial; compare OMP_NUM_THREADS=1 to serial.)\n";
        return 0;
    }

    if (mode == "gridbench") {
        base.g = {0.0, 0.0, -9.81};
        SimState s0;
        s0.param = base;
        initialize_random_cloud(s0, particles, 42);
        auto run_brute = [&]() {
            SimState s = clone_state(s0);
            const auto t0 = std::chrono::high_resolution_clock::now();
            for (int k = 0; k < steps; ++k) {
                timestep_serial(s, nullptr);
            }
            return std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        };
        auto run_grid = [&]() {
            SimState s = clone_state(s0);
            const auto t0 = std::chrono::high_resolution_clock::now();
            for (int k = 0; k < steps; ++k) {
                timestep_serial_grid(s, nullptr);
            }
            return std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        };
        run_brute();
        const double t_b = run_brute();
        run_grid();
        const double t_g = run_grid();
        std::cout << "brute_force_seconds=" << t_b << " grid_seconds=" << t_g
                  << " ratio_time_grid_over_brute=" << (t_g / t_b) << " speedup_brute_over_grid=" << (t_b / t_g) << "\n";
        return 0;
    }

    if (mode == "snapshot") {
        ensure_results();
        base.g = {0.0, 0.0, -9.81};
        SimState s;
        s.param = base;
        initialize_random_cloud(s, particles, 42);
        const int stride = std::max(1, steps / 4);
        std::ofstream out("results/particle_snapshot.csv");
        out << "step,t,id,x,y,z\n";
        out << std::scientific << std::setprecision(17);
        for (int k = 0; k < steps; ++k) {
            if (k == 0 || (stride > 0 && k % stride == 0) || k == steps - 1) {
                const double t = k * base.dt;
                for (size_t i = 0; i < s.particles.size(); ++i) {
                    const auto& p = s.particles[i];
                    out << k << "," << t << "," << i << "," << p.x.x << "," << p.x.y << "," << p.x.z << "\n";
                }
            }
            timestep_serial(s, nullptr);
        }
        std::cout << "Wrote results/particle_snapshot.csv\n";
        return 0;
    }

    if (mode == "dtstudy") {
        ensure_results();
        std::vector<double> dts = {4e-5, 2e-5, 1e-5, 5e-6, 2e-6};
        std::ofstream out("results/dt_error.csv");
        out << "dt,z_err_at_t\n";
        const double T = 0.02;
        const double z0 = 0.5;
        const double gmag = 9.81;
        for (double ddt : dts) {
            SimParams p = base;
            p.dt = ddt;
            p.g = {0, 0, -9.81};
            SimState s;
            s.param = p;
            initialize_free_fall(s, z0);
            int n = static_cast<int>(T / ddt);
            for (int k = 0; k < n; ++k) {
                timestep_serial(s, nullptr);
            }
            const double t = n * ddt;
            const double zex = z0 - 0.5 * gmag * t * t;
            const double err = s.particles[0].x.z - zex;
            out << ddt << "," << err << "\n";
        }
        std::cout << "Wrote results/dt_error.csv\n";
        return 0;
    }

    print_usage();
    return 0;
}
