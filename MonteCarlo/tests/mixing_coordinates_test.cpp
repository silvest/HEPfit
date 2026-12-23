// Run from the repository root. Read only the central values of the Winter27 inputs.
#include "AmpDB2.h"
#include "CMFV.h"
#include "DmBd.h"
#include "DmBs.h"
#include "EpsilonK.h"
#include "FlavourWilsonCoefficient_DF2.h"
#include "NPDF2.h"
#include "SUSYMassInsertion.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using Inputs = std::map<std::string, double>;

void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

void equal(double actual, double expected, const std::string& name)
{
    std::ostringstream error;
    error.precision(17);
    error << name << " = " << actual << ", expected " << expected;
    require(std::isfinite(actual) && std::abs(actual - expected) < 1.e-12 + 1.e-10 * std::abs(expected),
            error.str());
}

Inputs inputs()
{
    Inputs p;
    const std::string dir = "Configurations/Temporary/UTFit/Winter27/Current/";
    for (const auto file : {"SM_parameters.conf", "Flavour.conf", "UTfit.conf"}) {
        std::ifstream config(dir + file);
        require(config.good(), "Cannot read " + dir + file);
        std::string line, kind, name;
        double value;
        while (std::getline(config, line)) {
            std::istringstream fields(line);
            if (fields >> kind >> name >> value && kind == "ModelParameter") p[name] = value;
        }
    }
    return p;
}

enum Coordinate { Bs = 1, Bd = 2, K = 4 };

void init(StandardModel& m, const Inputs& p, int flags = 0, const std::string& prefix = "")
{
    require(m.InitializeModel(), "InitializeModel failed");
    for (auto flag : {"FlagCsi", "Wolfenstein"}) require(m.setFlag(flag, false), flag);
    for (auto flag : {"FlagMtPole", "UseVud", "FixMuwMut"}) require(m.setFlag(flag, true), flag);
    if (flags & Bs) require(m.setFlag(prefix + "DMsParametrization", true), "DMs flag");
    if (flags & Bd) require(m.setFlag(prefix + "DMdParametrization", true), "DMd flag");
    if (flags & K) require(m.setFlag("EpsilonKParametrization", true), "epsilon flag");
    DmBs ms(m);
    DmBd md(m);
    EpsilonK eps(m);
    m.addParameters(eps.getParametersForObservable());
    require(m.Init(p), "Model initialization failed");
}

// With only Q1, all three Jacobian factors follow from the classic predictions.
// Use deliberately different fixed inputs to detect stale parameter references.
template<class Model>
void roundTrip(Inputs p, int flags, const std::string& prefix = "")
{
    Model classic, converted;
    init(classic, p);
    const double ms = DmBs(classic).computeThValue();
    const double md = DmBd(classic).computeThValue();
    const double eps = EpsilonK(classic).computeThValue();
    equal(classic.getLogPriorCorrection(), 0., "classic Jacobian");
    double jacobian = 1.;
    if (flags & Bs) {
        jacobian *= p.at("BBs1") / ms;
        p[prefix + "DMsTh"] = ms;
        p["BBs1"] = .9;
    }
    if (flags & Bd) {
        jacobian *= p.at("BBsoBBd") / md;
        p[prefix + "DMdTh"] = md;
        p["BBsoBBd"] = .98;
    }
    if (flags & K) {
        jacobian *= std::abs(p.at("BK1") / eps);
        p["EpsilonKTh"] = eps;
        p["BK1"] = .56;
    }
    init(converted, p, flags, prefix);
    for (auto bag : {"BBs1", "BBsoBBd", "BK1"})
        equal(converted.getModelParam(bag), classic.getModelParam(bag),
              std::string(bag) + " (mask " + std::to_string(flags) + ")");
    equal(DmBs(converted).computeThValue(), ms, "Delta Ms");
    equal(DmBd(converted).computeThValue(), md, "Delta Md");
    equal(EpsilonK(converted).computeThValue(), eps, "epsilon K");
    equal(converted.getLogPriorCorrection(), std::log(jacobian), "log Jacobian");
}

void interference(Inputs p)
{
    using Model = FlavourWilsonCoefficient_DF2;
    for (const auto& name : Model::FlavourWilsonCoefficient_DF2vars)
        p[name] = name.find("WCscale") == 0 ? 1000. : 0.;
    Model classic, converted;
    init(classic, p);
    AmpDB2 amplitude(classic, 1);
    const double centre = p.at("BBs1"), bk = p.at("BK1");
    const auto sm = amplitude.getM21(FULLNLO);
    const auto a = sm / centre;
    const double k = EpsilonK(classic).computeThValue() / bk;

    // Calibrate the Q4 response independently using the ordinary amplitude.
    // Choose b/a = -centre + 0.1 i so that two positive bags have the same |M21|.
    p["reC4_bs"] = 1.e-10;
    require(classic.Update(p), "Q4 response");
    const auto response = (amplitude.getM21(FULLNLO) - sm) / p["reC4_bs"];
    const auto c4 = a * gslpp::complex(-centre, .1) / response;
    p["reC4_bs"] = c4.real();
    p["imC4_bs"] = c4.imag();
    p["imC4_s"] = 1.e-17;
    require(classic.Update(p), "complex matching");
    const double eps = EpsilonK(classic).computeThValue();
    require(std::abs(eps - k * bk) > 1.e-12, "missing kaon offset");
    p["EpsilonKTh"] = eps;
    p["BK1"] = .51;
    p["DMsTh"] = 0.;
    init(converted, p, Bs | K);
    for (double delta : {-.03, .03, 0.}) {
        p["DMsTh"] = 2. * a.abs() * delta;
        require(converted.Update(p), "signed projection update");
        equal(converted.getModelParam("BBs1"), centre + delta, "signed branch");
        equal(converted.getModelParam("BK1"), bk, "affine kaon inversion");
        equal(DmBs(converted).computeThValue(), 2. * a.abs() * std::hypot(delta, .1), "interfering mass");
        equal(EpsilonK(converted).computeThValue(), eps, "interfering epsilon K");
        equal(converted.getLogPriorCorrection(), -std::log(2. * a.abs() * std::abs(k)), "signed log Jacobian");
    }

    // Both inversions must use the matching coefficients of the new point.
    p["reC4_bs"] = p["imC4_bs"] = p["imC4_s"] = 0.;
    p["DMsTh"] = 2. * sm.abs();
    p["EpsilonKTh"] = k * bk;
    require(converted.Update(p), "switch off Q4");
    equal(converted.getModelParam("BBs1"), centre, "BBs1 after matching update");
    equal(converted.getModelParam("BK1"), bk, "BK1 after matching update");
    p["EpsilonKTh"] = -k * bk;
    require(!converted.Update(p), "negative BK1 accepted");
}
}

int main()
{
    try {
        const auto p = inputs();
        for (int mask = 1; mask <= 7; ++mask) roundTrip<StandardModel>(p, mask);
        auto np = p;
        np.insert({{"CBs", 1.2}, {"CBd", .87}, {"CepsK", 1.15}, {"CDMK", 1.}, {"PhiBd", 0.}, {"PhiBs", 0.}});
        roundTrip<NPDF2>(np, Bs | Bd | K);
        np["CepsK"] = -1.;
        roundTrip<NPDF2>(np, K);
        auto susy = p;
        for (const auto& name : SUSYMassInsertion::SusyMIvars) susy[name] = 0.;
        susy["Msq"] = 1500.;
        susy["m3"] = 1200.;
        susy["MuM"] = 1000.;
        roundTrip<SUSYMassInsertion>(susy, Bs | Bd | K);
        auto cmfv = p;
        for (const auto& name : CMFV::CMFVvars) cmfv[name] = 0.;
        cmfv["Ftt"] = .3;
        cmfv["CMFV_muNP"] = 4.8;
        roundTrip<CMFV>(cmfv, Bs | Bd, "CMFV_");
        interference(p);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
