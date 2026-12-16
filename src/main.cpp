// main.cpp: dupme_gcmc <selftest|energy|run|sacp|titration|bench> [config file]
#include <iostream>
#include <string>

#include "engine.hpp"

int main(int argc, char** argv) {
    using namespace dupme;
    try {
        if (argc < 2) {
            std::cerr << "usage: dupme_gcmc <selftest|energy|run|sacp|titration|bench> [config file]\n";
            return 2;
        }
        const std::string cmd = argv[1];
        if (cmd == "selftest") return selftest_command();
        if (argc < 3) {
            std::cerr << "dupme_gcmc " << cmd << ": a config file is required\n";
            return 2;
        }
        const Config cfg = read_config(argv[2]);
        if (cmd == "energy") return energy_command(cfg);
        if (cmd == "run") return run_command(cfg);
        if (cmd == "sacp") return sacp_command(cfg);
        if (cmd == "titration") return titration_command(cfg);
        if (cmd == "bench") return bench_command(cfg);
        std::cerr << "unknown subcommand: " << cmd << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
