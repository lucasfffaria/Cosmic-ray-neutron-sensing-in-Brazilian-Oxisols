// parma_driver.cpp -- driver for PARMA 4.10 (Sato 2015, 2016) used by A1_CRNS_REGIONAL
//
// Calls only the public PARMA functions (subroutines.cpp, unmodified):
//   getHPcpp(year,month,day)        -> W-index (solar modulation)
//   getrcpp(lat,lon)                -> vertical cutoff rigidity from the PARMA database (GV)
//   getdcpp(alt_km,lat)             -> atmospheric depth (g/cm2, US Standard Atmosphere 1976)
//   getSpecCpp(0,W,Rc,d,E,g)        -> neutron omnidirectional flux (/cm2/s/MeV)
//   getSpecAngFinalCpp(1,W,Rc,d,E,g,mu) -> normalised angular distribution (/sr), mu = cos(zenith),
//                                      mu = +1: particles arriving from the zenith (moving downward)
//
// Modes:
//   parma_driver w   YYYY MM DD                   -> prints W-index
//   parma_driver rc  LAT LON                      -> prints Rc (GV) from the PARMA database
//   parma_driver d   ALT_KM                       -> prints depth (g/cm2)
//   parma_driver spec CONDFILE OUTDIR             -> for each line "label W Rc d g" writes
//        OUTDIR/label_omni.csv  (E_MeV, phi_per_MeV)            40 points/decade, 1e-9..1e5 MeV (PARMA model defined from 1e-8 MeV)
//        OUTDIR/label_ang.csv   (E_MeV, F(mu_1..mu_101) per sr)  20 points/decade, mu=-1..1 step 0.02
//   parma_driver angsample W Rc d g OUTFILE       -> angular flux on the grid of the PARMA sample
//                                                   (140-bin energy mid-points, mu -1..1 step 0.02)
//
// The program must be run from a directory that contains PARMA's "input" folder
// (PARMA reads its databases from the relative path input/...).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

double getHPcpp(int, int, int);
double getrcpp(double, double);
double getdcpp(double, double);
double getSpecCpp(int, double, double, double, double, double);
double getSpecAngFinalCpp(int, double, double, double, double, double, double);

static vector<double> loggrid(double emin, double emax, int per_decade) {
    vector<double> e;
    int n = (int)llround(log10(emax / emin) * per_decade);
    for (int i = 0; i <= n; i++) e.push_back(emin * pow(10.0, (double)i / per_decade));
    return e;
}

static void spec(const string &label, double W, double Rc, double d, double g, const string &outdir) {
    // omnidirectional spectrum
    vector<double> eo = loggrid(1.0e-9, 1.0e5, 40);
    string fo = outdir + "/" + label + "_omni.csv";
    FILE *f = fopen(fo.c_str(), "w");
    if (!f) { cerr << "cannot write " << fo << "\n"; exit(2); }
    fprintf(f, "# PARMA 4.10 neutron omnidirectional flux; W=%.6g Rc_GV=%.6g depth_g_cm2=%.6g g=%.6g\n", W, Rc, d, g);
    fprintf(f, "E_MeV,phi_per_cm2_s_MeV\n");
    for (double e : eo) fprintf(f, "%.6e,%.8e\n", e, getSpecCpp(0, W, Rc, d, e, g));
    fclose(f);
    // directional quantities on the same energy grid (mu integration, 2001-point trapezoid):
    //   phi_down = 2pi int_0^1 phi F dmu ; J_down = 2pi int_0^1 phi F mu dmu ; J_up likewise for mu<0
    //   (energies below 1e-8 MeV use the angular parameters at 1e-8 MeV, as PARMA does internally)
    string fc = outdir + "/" + label + "_current.csv";
    f = fopen(fc.c_str(), "w");
    if (!f) { cerr << "cannot write " << fc << "\n"; exit(2); }
    fprintf(f, "# PARMA 4.10 neutron flux and plane currents (/cm2/s/MeV); mu=+1 downward-moving; W=%.6g Rc_GV=%.6g depth_g_cm2=%.6g g=%.6g\n", W, Rc, d, g);
    fprintf(f, "E_MeV,phi,phi_down,phi_up,J_down,J_up,norm_check\n");
    const int nmu = 2000;
    for (double e : eo) {
        double phi = getSpecCpp(0, W, Rc, d, e, g);
        double sdn = 0, sup = 0, jdn = 0, jup = 0;
        for (int i = 0; i <= nmu; i++) {
            double m = -1.0 + 2.0 * i / nmu;
            double w = (i == 0 || i == nmu) ? 0.5 : 1.0;
            double F = getSpecAngFinalCpp(1, W, Rc, d, e, g, m);
            if (m >= 0) { sdn += w * F * (m == 0 ? 0.5 : 1.0); jdn += w * F * m; }
            if (m <= 0) { sup += w * F * (m == 0 ? 0.5 : 1.0); jup += w * F * (-m); }
        }
        double h = 2.0 / nmu, tp = 2.0 * acos(-1.0);
        sdn *= h * tp; sup *= h * tp; jdn *= h * tp; jup *= h * tp;
        fprintf(f, "%.6e,%.8e,%.8e,%.8e,%.8e,%.8e,%.6f\n", e, phi, phi * sdn, phi * sup, phi * jdn, phi * jup, sdn + sup);
    }
    fclose(f);
    // angular distribution
    vector<double> ea = loggrid(1.0e-8, 1.0e5, 20);
    vector<double> mu;
    for (int i = 0; i <= 100; i++) {
        double m = -1.0 + 0.02 * i;
        if (fabs(m) < 1e-12) m = 0.0;
        mu.push_back(m);
    }
    string fa = outdir + "/" + label + "_ang.csv";
    f = fopen(fa.c_str(), "w");
    if (!f) { cerr << "cannot write " << fa << "\n"; exit(2); }
    fprintf(f, "# PARMA 4.10 normalised neutron angular distribution F(mu,E) (/sr), mu=cos(zenith), +1=downward-moving; W=%.6g Rc_GV=%.6g depth_g_cm2=%.6g g=%.6g\n", W, Rc, d, g);
    fprintf(f, "E_MeV");
    for (double m : mu) fprintf(f, ",%.2f", m);
    fprintf(f, "\n");
    for (double e : ea) {
        fprintf(f, "%.6e", e);
        for (double m : mu) fprintf(f, ",%.8e", getSpecAngFinalCpp(1, W, Rc, d, e, g, m));
        fprintf(f, "\n");
    }
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        cerr << "usage: parma_driver w|rc|d|spec|angsample ...\n";
        return 1;
    }
    string mode = argv[1];
    if (mode == "w" && argc == 5) {
        printf("%.6f\n", getHPcpp(atoi(argv[2]), atoi(argv[3]), atoi(argv[4])));
    } else if (mode == "rc" && argc == 4) {
        printf("%.6f\n", getrcpp(atof(argv[2]), atof(argv[3])));
    } else if (mode == "d" && argc == 3) {
        printf("%.6f\n", getdcpp(atof(argv[2]), 100.0));  // 100 -> US Standard Atmosphere 1976
    } else if (mode == "spec" && argc == 4) {
        ifstream in(argv[2]);
        string line;
        while (getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            istringstream s(line);
            string label;
            double W, Rc, d, g;
            if (!(s >> label >> W >> Rc >> d >> g)) continue;
            spec(label, W, Rc, d, g, argv[3]);
            printf("%s done\n", label.c_str());
        }
    } else if (mode == "angsample" && argc == 7) {
        double W = atof(argv[2]), Rc = atof(argv[3]), d = atof(argv[4]), g = atof(argv[5]);
        ifstream dccf("dcc/ICRP116.inp");
        string str;
        getline(dccf, str);
        getline(dccf, str);
        FILE *f = fopen(argv[6], "w");
        for (int ie = 1; ie <= 140; ie++) {
            getline(dccf, str);
            istringstream s(str);
            double emid, ewid;
            s >> emid >> ewid;
            fprintf(f, "%.5e", emid);
            double phi = getSpecCpp(0, W, Rc, d, emid, g);
            for (int ia = 0; ia <= 100; ia++) {
                double m = -1.0 + 0.02 * ia;
                if (fabs(m) < 1e-12) m = 0.0;
                fprintf(f, " %.5e", phi * getSpecAngFinalCpp(1, W, Rc, d, emid, g, m));
            }
            fprintf(f, "\n");
        }
        fclose(f);
    } else {
        cerr << "bad arguments\n";
        return 1;
    }
    return 0;
}
