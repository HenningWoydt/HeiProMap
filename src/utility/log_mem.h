#pragma once
#include <iostream>
#include <fstream>
#include <string>
#include <iomanip>

namespace HeiProMap {
    inline void log_mem(const char *phase, size_t pool_in_use = 0, size_t pool_peak = 0, size_t pool_alloc = 0) {
        double rss_gb = 0.0;
        std::ifstream status_file("/proc/self/status");
        std::string line;
        while (std::getline(status_file, line)) {
            if (line.rfind("VmRSS:", 0) == 0) {
                size_t kb = 0;
                sscanf(line.c_str(), "VmRSS: %zu kB", &kb);
                rss_gb = (double)kb / (1024.0 * 1024.0);
                break;
            }
        }
        std::cout << "[MEM] " << std::left << std::setw(30) << phase
                  << " | RSS: " << std::fixed << std::setprecision(2) << std::setw(6) << rss_gb << " GB"
                  << " | Pool in-use: " << std::setw(6) << ((double)pool_in_use / (1024.0 * 1024.0)) << " MB"
                  << " | Pool peak: " << std::setw(6) << ((double)pool_peak / (1024.0 * 1024.0)) << " MB"
                  << " | Pool alloc: " << std::setw(6) << ((double)pool_alloc / (1024.0 * 1024.0)) << " MB"
                  << std::endl << std::flush;
    }
}
