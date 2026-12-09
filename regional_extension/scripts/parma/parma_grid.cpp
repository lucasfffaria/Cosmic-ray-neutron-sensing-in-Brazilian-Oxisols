// parma_grid.cpp -- J_down above 0.1 MeV in the free atmosphere (g = 10) on a grid of cutoff rigidity and
// altitude, for the diagram of the incident-intensity factor (Fig. 8b). Calls only public PARMA 4.10 functions
// (subroutines.cpp unmodified), with the same definitions as parma_driver.cpp:
//   J_down(E) = phi(E) * 2 pi * int_0^1 F(mu,E) mu dmu ;  integral over E from 0.1 MeV to 10 GeV.
// usage: parma_grid W g OUTFILE < list of "label Rc alt_km" lines
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
using namespace std;
double getdcpp(double, double);
double getSpecCpp(int, double, double, double, double, double);
double getSpecAngFinalCpp(int, double, double, double, double, double, double);

static double jdown_integral(double W, double Rc, double d, double g, int per_decade, int nmu) {
    const double e0 = 0.1, e1 = 1.0e4;
    int n = (int)llround(log10(e1 / e0) * per_decade);
    double tp = 2.0 * acos(-1.0), sum = 0.0, prev = 0.0;
    for (int i = 0; i <= n; i++) {
        double e = e0 * pow(10.0, (double)i / per_decade);
        double phi = getSpecCpp(0, W, Rc, d, e, g);
        double s = 0.0;
        for (int k = 0; k <= nmu; k++) {
            double m = (double)k / nmu;
            double w = (k == 0 || k == nmu) ? 0.5 : 1.0;
            s += w * getSpecAngFinalCpp(1, W, Rc, d, e, g, m) * m;
        }
        double jd = phi * tp * s / nmu * e;          // per unit ln E
        if (i > 0) sum += 0.5 * (jd + prev) * log(10.0) / per_decade;
        prev = jd;
    }
    return sum;
}

int main(int argc, char **argv) {
    if (argc != 4) { cerr << "usage: parma_grid W g OUTFILE < conditions\n"; return 1; }
    double W = atof(argv[1]), g = atof(argv[2]);
    FILE *f = fopen(argv[3], "w");
    fprintf(f, "label,W,Rc_GV,alt_km,depth_g_cm2,J_down_gt_0.1MeV\n");
    string line;
    while (getline(cin, line)) {
        if (line.empty() || line[0] == '#') continue;
        istringstream s(line);
        string label; double Rc, alt, d;
        if (!(s >> label >> Rc >> alt)) continue;
        if (alt > -900) d = getdcpp(alt, 100.0); else { s >> d; }   // alt <= -900: depth given explicitly
        fprintf(f, "%s,%.4f,%.5f,%.5f,%.6f,%.8e\n", label.c_str(), W, Rc, alt, d, jdown_integral(W, Rc, d, g, 40, 400));
        fflush(f);
    }
    fclose(f);
    return 0;
}
