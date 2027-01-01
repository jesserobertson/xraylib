/* Prints values from the C library, for tests/reference.rs to compare with.
 *
 * One call per line, tab separated: name, arguments, then the value or ERR.
 * The argument N keeps about one line in N, spread over all functions. N = 1
 * keeps them all. Functions that do not depend on Z are kept more often. See tools/reference.sh.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "xraylib.h"

static uint32_t keep_one_in = 1, calls = 0;
static xrl_error *error = NULL;

/* Evaluates the call only for the lines that are kept. */
#define ROW(value, ...)                                                  \
    do {                                                                 \
        if (((++calls * 2654435761u) >> 8) % keep_one_in == 0) {         \
            double v = (value);                                          \
            printf(__VA_ARGS__);                                         \
            if (error) printf("\tERR\n");                                \
            else printf("\t%.17g\n", v);                                 \
            xrl_clear_error(&error);                                     \
        }                                                                \
    } while (0)

#define COUNT(a) ((int)(sizeof(a) / sizeof(a[0])))

#define Z_SHELL(f) for (s = 0; s <= Q3_SHELL; s++) ROW(f(Z, s, &error), #f "\t%d\t%d", Z, s)
#define Z_E(f) for (i = 0; i < nE; i++) ROW(f(Z, E[i], &error), #f "\t%d\t%.17g", Z, E[i])
#define Z_LINE_E(f) for (i = 0; i < COUNT(Eline); i++) for (l = -240; l <= 3; l++) \
    ROW(f(Z, l, Eline[i], &error), #f "\t%d\t%d\t%.17g", Z, l, Eline[i])
#define Z_SHELL_E(f) for (i = 0; i < nE; i++) for (s = 0; s <= N1_SHELL; s++) \
    ROW(f(Z, s, E[i], &error), #f "\t%d\t%d\t%.17g", Z, s, E[i])
#define Z_E_T(f) for (i = 0; i < nE; i += 2) for (t = 0; t < COUNT(theta); t++) \
    ROW(f(Z, E[i], theta[t], &error), #f "\t%d\t%.17g\t%.17g", Z, E[i], theta[t])
#define Z_E_T_P(f) for (i = 0; i < nE; i += 2) for (t = 0; t < COUNT(theta); t++) \
    ROW(f(Z, E[i], theta[t], 0.7, &error), #f "\t%d\t%.17g\t%.17g\t0.7", Z, E[i], theta[t])
#define CP_E(f) for (i = 0; i < nE; i++) \
    ROW(f(name, E[i], &error), #f "\t%s\t%.17g", name, E[i])
#define CP_E_T(f) for (i = 0; i < nE; i += 3) \
    ROW(f(name, E[i], 1.1, &error), #f "\t%s\t%.17g\t1.1", name, E[i])
#define CP_E_T_P(f) for (i = 0; i < nE; i += 3) \
    ROW(f(name, E[i], 1.1, 0.7, &error), #f "\t%s\t%.17g\t1.1\t0.7", name, E[i])

static const double Efixed[] = {-1, 0, 0.05, 0.1, 0.3, 1, 1.7, 2.9, 5.9, 7.2, 9.71, 12.4, 18.5,
    33.3, 66.1, 99.9, 130, 250, 790, 810, 5000, 50000, 120000};
static const double Eline[] = {0.2, 1.3, 3.1, 7.2, 12.4, 18.5, 27, 60, 121, 190};
static const double theta[] = {0, 0.01, 0.4, 1.5707963267948966, 2.6, 3.1};
static const double q[] = {-1, 0, 1e-7, 0.003, 0.2, 1.3, 7.7, 40, 900, 1e9, 2e9};
static const double pz[] = {-1, 0, 0.01, 0.33, 1.9, 12, 99.9, 100, 101};

static void element(int Z) {
    double E[64];
    int nE = 0, i, s, l, t;

    for (i = 0; i < COUNT(Efixed); i++) E[nE++] = Efixed[i];
    /* Either side of the K, L and M5 edges. */
    for (s = 0; s <= M5_SHELL; s += s < L3_SHELL ? 1 : 5) {
        double edge = EdgeEnergy(Z, s, NULL);
        if (edge > 0) {
            E[nE++] = edge * (1 - 1e-5);
            E[nE++] = edge * (1 + 1e-5);
        }
    }

    Z_SHELL(EdgeEnergy); Z_SHELL(AtomicLevelWidth); Z_SHELL(FluorYield); Z_SHELL(JumpFactor);
    Z_SHELL(ElectronConfig); Z_SHELL(AugerYield);
    for (i = 1; i <= FM45_TRANS; i++)
        ROW(CosKronTransProb(Z, i, &error), "CosKronTransProb\t%d\t%d", Z, i);
    for (i = 0; i < AUGERNUM; i++) ROW(AugerRate(Z, i, &error), "AugerRate\t%d\t%d", Z, i);
    for (l = -LINENUM; l <= 3; l++) {
        ROW(LineEnergy(Z, l, &error), "LineEnergy\t%d\t%d", Z, l);
        ROW(RadRate(Z, l, &error), "RadRate\t%d\t%d", Z, l);
    }
    Z_E(CS_Total); Z_E(CS_Photo); Z_E(CS_Rayl); Z_E(CS_Compt); Z_E(CS_Energy);
    Z_E(CSb_Total); Z_E(CSb_Photo); Z_E(CSb_Rayl); Z_E(CSb_Compt);
    Z_E(Fi); Z_E(Fii);
    Z_E(CS_Photo_Total); Z_E(CSb_Photo_Total); Z_E(CS_Total_Kissel); Z_E(CSb_Total_Kissel);
    for (i = 0; i < nE; i++)
        for (s = 0; s <= Q3_SHELL; s++) {
            ROW(CS_Photo_Partial(Z, s, E[i], &error), "CS_Photo_Partial\t%d\t%d\t%.17g", Z, s, E[i]);
            ROW(CSb_Photo_Partial(Z, s, E[i], &error), "CSb_Photo_Partial\t%d\t%d\t%.17g", Z, s, E[i]);
        }
    Z_SHELL_E(CS_FluorShell); Z_SHELL_E(CSb_FluorShell);
    Z_SHELL_E(CS_FluorShell_Kissel); Z_SHELL_E(CSb_FluorShell_Kissel);
    Z_SHELL_E(CS_FluorShell_Kissel_Cascade); Z_SHELL_E(CSb_FluorShell_Kissel_Cascade);
    Z_SHELL_E(CS_FluorShell_Kissel_Radiative_Cascade);
    Z_SHELL_E(CSb_FluorShell_Kissel_Radiative_Cascade);
    Z_SHELL_E(CS_FluorShell_Kissel_Nonradiative_Cascade);
    Z_SHELL_E(CSb_FluorShell_Kissel_Nonradiative_Cascade);
    Z_SHELL_E(CS_FluorShell_Kissel_no_Cascade); Z_SHELL_E(CSb_FluorShell_Kissel_no_Cascade);
    Z_LINE_E(CS_FluorLine); Z_LINE_E(CSb_FluorLine);
    Z_LINE_E(CS_FluorLine_Kissel); Z_LINE_E(CSb_FluorLine_Kissel);
    Z_LINE_E(CS_FluorLine_Kissel_Radiative_Cascade);
    Z_LINE_E(CSb_FluorLine_Kissel_Radiative_Cascade);
    Z_LINE_E(CS_FluorLine_Kissel_Nonradiative_Cascade);
    Z_LINE_E(CSb_FluorLine_Kissel_Nonradiative_Cascade);
    Z_LINE_E(CS_FluorLine_Kissel_no_Cascade); Z_LINE_E(CSb_FluorLine_Kissel_no_Cascade);
    Z_E_T(DCS_Rayl); Z_E_T(DCS_Compt); Z_E_T(DCSb_Rayl); Z_E_T(DCSb_Compt);
    Z_E_T_P(DCSP_Rayl); Z_E_T_P(DCSP_Compt); Z_E_T_P(DCSPb_Rayl); Z_E_T_P(DCSPb_Compt);
    for (i = 0; i < COUNT(q); i++) {
        ROW(FF_Rayl(Z, q[i], &error), "FF_Rayl\t%d\t%.17g", Z, q[i]);
        ROW(SF_Compt(Z, q[i], &error), "SF_Compt\t%d\t%.17g", Z, q[i]);
    }
    for (i = 0; i < COUNT(pz); i++) {
        ROW(ComptonProfile(Z, pz[i], &error), "ComptonProfile\t%d\t%.17g", Z, pz[i]);
        for (s = 0; s <= Q3_SHELL; s++)
            ROW(ComptonProfile_Partial(Z, s, pz[i], &error),
                "ComptonProfile_Partial\t%d\t%d\t%.17g", Z, s, pz[i]);
    }
}

static void compound(const char *name) {
    const double *E = Efixed;
    int nE = COUNT(Efixed), i, j;
    struct compoundData *cd = CompoundParser(name, NULL);

    if (cd) {
        ROW(cd->molarMass, "molarMass\t%s", name);
        for (i = 0; i < cd->nElements; i++) {
            ROW(cd->nAtoms[i], "nAtoms\t%s\t%d", name, cd->Elements[i]);
            ROW(cd->massFractions[i], "massFraction\t%s\t%d", name, cd->Elements[i]);
        }
        FreeCompoundData(cd);
    }
    CP_E(CS_Total_CP); CP_E(CS_Photo_CP); CP_E(CS_Rayl_CP); CP_E(CS_Compt_CP); CP_E(CS_Energy_CP);
    CP_E(CSb_Total_CP); CP_E(CSb_Photo_CP); CP_E(CSb_Rayl_CP); CP_E(CSb_Compt_CP);
    CP_E(CS_Photo_Total_CP); CP_E(CSb_Photo_Total_CP);
    CP_E(CS_Total_Kissel_CP); CP_E(CSb_Total_Kissel_CP);
    CP_E_T(DCS_Rayl_CP); CP_E_T(DCS_Compt_CP); CP_E_T(DCSb_Rayl_CP); CP_E_T(DCSb_Compt_CP);
    CP_E_T_P(DCSP_Rayl_CP); CP_E_T_P(DCSP_Compt_CP);
    CP_E_T_P(DCSPb_Rayl_CP); CP_E_T_P(DCSPb_Compt_CP);
    for (i = 0; i < nE; i++)
        for (j = 0; j < 2; j++) {
            double density = j * 2.5;
            ROW(Refractive_Index_Re(name, E[i], density, &error),
                "Refractive_Index_Re\t%s\t%.17g\t%g", name, E[i], density);
            ROW(Refractive_Index_Im(name, E[i], density, &error),
                "Refractive_Index_Im\t%s\t%.17g\t%g", name, E[i], density);
        }
}

static void crystal(const char *name) {
    static const int hkl[][3] = {{0, 0, 0}, {1, 1, 1}, {2, 2, 0}, {1, 0, 0}, {-3, 1, 2}, {0, 0, 6}};
    Crystal_Struct *c = Crystal_GetCrystal(name, NULL, NULL);
    int i, m;

    ROW(Crystal_UnitCellVolume(c, &error), "volume\t%s", name);
    for (m = 0; m < COUNT(hkl); m++) {
        int h = hkl[m][0], k = hkl[m][1], l = hkl[m][2];
        ROW(Crystal_dSpacing(c, h, k, l, &error), "dSpacing\t%s\t%d\t%d\t%d", name, h, k, l);
        for (i = 0; i < COUNT(Efixed); i++) {
            double E = Efixed[i];
            ROW(Bragg_angle(c, E, h, k, l, &error),
                "Bragg_angle\t%s\t%.17g\t%d\t%d\t%d", name, E, h, k, l);
            ROW(Crystal_F_H_StructureFactor(c, E, h, k, l, 0.9, 1.0, &error).re,
                "F_H_re\t%s\t%.17g\t%d\t%d\t%d", name, E, h, k, l);
            ROW(Crystal_F_H_StructureFactor(c, E, h, k, l, 0.9, 1.0, &error).im,
                "F_H_im\t%s\t%.17g\t%d\t%d\t%d", name, E, h, k, l);
            ROW(Crystal_F_H_StructureFactor_Partial(c, E, h, k, l, 0.9, 1.0, 1, 0, 0, &error).re,
                "F_H_geometric\t%s\t%.17g\t%d\t%d\t%d", name, E, h, k, l);
        }
    }
    Crystal_Free(c);
}

int main(int argc, char **argv) {
    static const char *formulas[] = {"H2O", "FeS2", "Ca5(PO4)3F", "UO2", "Fe0.9Mg0.1O",
        "((H2O)2Fe)0.5H", "K0.5(NH4)1.5SO4", "fe2", "Ca(OH", "Xx2", "Fe 2", ""};
    char **names;
    uint32_t n = argc > 1 ? (uint32_t)atoi(argv[1]) : 1;
    int Z, i, t;

    /* These are few, so all are kept. */
    for (Z = 0; Z <= 121; Z++) {
        ROW(AtomicWeight(Z, &error), "AtomicWeight\t%d", Z);
        ROW(ElementDensity(Z, &error), "ElementDensity\t%d", Z);
    }
    for (i = 0; i < COUNT(Efixed); i++) {
        double E = Efixed[i];
        ROW(CS_KN(E, &error), "CS_KN\t%.17g", E);
        for (t = 0; t < COUNT(theta); t++) {
            ROW(DCS_Thoms(theta[t], &error), "DCS_Thoms\t%.17g", theta[t]);
            ROW(DCSP_Thoms(theta[t], 0.7, &error), "DCSP_Thoms\t%.17g\t0.7", theta[t]);
            ROW(DCS_KN(E, theta[t], &error), "DCS_KN\t%.17g\t%.17g", E, theta[t]);
            ROW(DCSP_KN(E, theta[t], 0.7, &error), "DCSP_KN\t%.17g\t%.17g\t0.7", E, theta[t]);
            ROW(MomentTransf(E, theta[t], &error), "MomentTransf\t%.17g\t%.17g", E, theta[t]);
            ROW(ComptonEnergy(E, theta[t], &error), "ComptonEnergy\t%.17g\t%.17g", E, theta[t]);
        }
    }
    keep_one_in = n;
    for (Z = 0; Z <= 121; Z++) element(Z);
    keep_one_in = (n + 9) / 10;
    for (i = 0; i < COUNT(formulas); i++) compound(formulas[i]);
    names = GetCompoundDataNISTList(NULL, NULL);
    for (i = 0; names[i]; i++) compound(names[i]);
    names = Crystal_GetCrystalsList(NULL, NULL, NULL);
    for (i = 0; names[i]; i++) crystal(names[i]);
    names = GetRadioNuclideDataList(NULL, NULL);
    for (i = 0; names[i]; i++) {
        struct radioNuclideData *n = GetRadioNuclideDataByIndex(i, NULL);
        for (t = 0; t < n->nXrays; t++)
            ROW(n->XrayIntensities[t], "xray\t%s\t%d\t%d", n->name, n->Z_xray, n->XrayLines[t]);
        for (t = 0; t < n->nGammas; t++)
            ROW(n->GammaIntensities[t], "gamma\t%s\t%.17g", n->name, n->GammaEnergies[t]);
    }
    return 0;
}
