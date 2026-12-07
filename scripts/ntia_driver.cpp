// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Óscar García Amor <ogarcia@connectical.com>
//
// Runs NTIA ITM v1.4 cases for the longley-rice test fixtures; see
// gen_fixtures.py and the README. Build it against NTIA's sources with their
// include directory on the include path (-I).
//
// Reads cases from stdin, one per line. Area mode:
//   kind,h_tx,h_rx,tx_site,rx_site,d_km,delta_h,climate,N_0,f_mhz,pol,eps,sigma,mdvar,p1,p2,p3
// kind T: p1,p2,p3 = time,location,situation (ITM_AREA_TLS_Ex)
// kind C: p1,p2 = confidence,reliability (ITM_AREA_CR_Ex), p3 ignored
// Writes the line back followed by ,rtn,warnings,A_db,mode with %.17g.
//
// Point-to-point mode:
//   kind,h_tx,h_rx,climate,N_0,f_mhz,pol,eps,sigma,mdvar,p1,p2,p3,xi,z_0,z_1,...,z_np
// kind P: p1,p2,p3 = time,location,situation (ITM_P2P_TLS_Ex)
// kind Q: p1,p2 = confidence,reliability (ITM_P2P_CR_Ex), p3 ignored
// with the profile's elevations z_0 (at the transmitter) to z_np (at the
// receiver), xi metres apart. Writes only the results, not the line:
//   rtn,warnings,A_db,mode,delta_h,h_e_tx,h_e_rx,d_hzn_tx,d_hzn_rx,theta_hzn_tx,theta_hzn_rx
// with %.17g.
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "itm.h"

static std::vector<double> numbers(const char *p) {
    std::vector<double> v;
    while (*p) {
        char *end;
        v.push_back(strtod(p, &end));
        p = end;
        if (*p == ',') p++;
    }
    return v;
}

static void area(const std::string &line) {
    char kind = line[0];
    std::vector<double> v = numbers(line.c_str() + 2);
    IntermediateValues iv{};
    double A = 0.0 / 0.0;
    long w = 0;
    int rtn;
    if (kind == 'T')
        rtn = ITM_AREA_TLS_Ex(v[0], v[1], (int)v[2], (int)v[3], v[4], v[5], (int)v[6], v[7], v[8], (int)v[9], v[10], v[11], (int)v[12], v[13], v[14], v[15], &A, &w, &iv);
    else
        rtn = ITM_AREA_CR_Ex(v[0], v[1], (int)v[2], (int)v[3], v[4], v[5], (int)v[6], v[7], v[8], (int)v[9], v[10], v[11], (int)v[12], v[13], v[14], &A, &w, &iv);
    if (rtn > 1) { A = 0.0 / 0.0; w = 0; iv.mode = 0; }
    printf("%s,%d,%ld,%.17g,%d\n", line.c_str(), rtn, w, A, iv.mode);
}

static void p2p(const std::string &line) {
    char kind = line[0];
    std::vector<double> v = numbers(line.c_str() + 2);
    // NTIA's PFL format: the number of intervals, their length, then the
    // elevations.
    std::vector<double> pfl;
    pfl.push_back((double)(v.size() - 13 - 1));
    pfl.push_back(v[12]);
    pfl.insert(pfl.end(), v.begin() + 13, v.end());
    IntermediateValues iv{};
    double A = 0.0 / 0.0;
    long w = 0;
    int rtn;
    if (kind == 'P')
        rtn = ITM_P2P_TLS_Ex(v[0], v[1], pfl.data(), (int)v[2], v[3], v[4], (int)v[5], v[6], v[7], (int)v[8], v[9], v[10], v[11], &A, &w, &iv);
    else
        rtn = ITM_P2P_CR_Ex(v[0], v[1], pfl.data(), (int)v[2], v[3], v[4], (int)v[5], v[6], v[7], (int)v[8], v[9], v[10], &A, &w, &iv);
    if (rtn > 1) {
        printf("%d,0,nan,0,nan,nan,nan,nan,nan,nan,nan\n", rtn);
        return;
    }
    printf("%d,%ld,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", rtn, w, A, iv.mode,
        iv.delta_h__meter, iv.h_e__meter[0], iv.h_e__meter[1], iv.d_hzn__meter[0],
        iv.d_hzn__meter[1], iv.theta_hzn[0], iv.theta_hzn[1]);
}

int main() {
    std::string line;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == 'P' || line[0] == 'Q')
            p2p(line);
        else
            area(line);
    }
}
