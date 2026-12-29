// Run from the repository root. Read only the central values of the Winter27 inputs.
#include "AmpDB2.h"
#include "CMFV.h"
#include "DmBd.h"
#include "DmBs.h"
#include "EpsilonK.h"
#include "FlavourWilsonCoefficient_DF2.h"
#include "GeneralTHDMZ2.h"
#include "Kmunu_o_Pmunu.h"
#include "NPDF2.h"
#include "Pmunu.h"
#include "SUSYMassInsertion.h"
#ifndef HEPFIT_NOMCMC
#include "MonteCarloEngine.h"
#include "ParamObs.h"
#include <boost/io/ios_state.hpp>
#ifdef _MPI
#include <mpi.h>
#endif
#endif
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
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

enum Coordinate { Bs = 1, Bd = 2, K = 4, Pion = 8 };

void init(StandardModel& m, const Inputs& p, int flags = 0, const std::string& prefix = "")
{
    require(m.InitializeModel(), "InitializeModel failed");
    for (auto flag : {"FlagCsi", "Wolfenstein"}) require(m.setFlag(flag, false), flag);
    for (auto flag : {"FlagMtPole", "UseVud", "FixMuwMut"}) require(m.setFlag(flag, true), flag);
    if (flags & Bs) require(m.setFlag(prefix + "DMsParametrization", true), "DMs flag");
    if (flags & Bd) require(m.setFlag(prefix + "DMdParametrization", true), "DMd flag");
    if (flags & K) require(m.setFlag("EpsilonKParametrization", true), "epsilon flag");
    if (flags & Pion) require(m.setFlag("PmunuParametrization", true), "pion flag");
    else if (p.count("fK")) m.addParameters(Pmunu(m).getParametersForObservable());
    if (p.count("delKl2Pl2em")) m.addParameters(Kmunu_o_Pmunu(m).getParametersForObservable());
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

Inputs pionInputs(Inputs p)
{
    p["MPp"] = .13957039;
    p["tPp"] = 2.6033e4;
    p["FPp"] = .1302;
    p["fK"] = .15611;
    p["fKofP"] = 1.1966;
    p["delPl2em"] = .0153;
    p["delKl2Pl2em"] = -.0126;
    return p;
}

template<class Model>
void pionRoundTrip(Inputs p, int flags)
{
    p = pionInputs(p);
    Model classic, converted;
    init(classic, p);
    if (flags & Bs) p["DMsTh"] = DmBs(classic).computeThValue();
    if (flags & Bd) p["DMdTh"] = DmBd(classic).computeThValue();
    if (flags & K) p["EpsilonKTh"] = EpsilonK(classic).computeThValue();
    const double width = Pmunu(classic).computeThValue();
    const double original = p.at("fK");
    p["PmunuTh"] = width;
    p["fK"] = .17; // deliberately different placeholder
    init(converted, p, flags | Pion);
    Model reference;
    p["fK"] = original;
    init(reference, p, flags);
    const double otherJacobian = reference.getLogPriorCorrection();
    const double& fK = converted.getModelParam("fK");
    equal(fK, original, "derived fK");
    equal(Pmunu(converted).computeThValue() / width, 1., "pion width");
    equal(Kmunu_o_Pmunu(converted).computeThValue(), Kmunu_o_Pmunu(classic).computeThValue(), "unchanged K/pi");
    equal(converted.getModelParam("FK"), p.at("FK"), "separate FK input");
    equal(converted.getModelParam("FPp"), p.at("FPp"), "separate FPp input");
    equal(converted.getLogPriorCorrection(), otherJacobian + std::log(original / (2. * width)), "combined Jacobian");

    // Vary only the sampled inputs, as BAT does. Test the inverse derivative
    // independently and check that ParamObs still sees the same map entry.
    const double h = width * 1.e-5;
    require(converted.Update({{"PmunuTh", width - h}}), "pion lower point");
    const double low = fK;
    require(converted.Update({{"PmunuTh", width + h}}), "pion upper point");
    equal((fK - low) / (2. * h), original / (2. * width), "pion inverse derivative");
    const Inputs changed{{"fKofP", 1.198}, {"delPl2em", .016}, {"V_ud", .9741}};
    require(classic.Update(changed), "classic pion update");
    require(converted.Update(changed), "new pion inputs");
    const double expected = Pmunu(classic).computeThValue();
    require(converted.Update({{"PmunuTh", expected}}), "new pion width");
    equal(fK, original, "updated fK");
    equal(Pmunu(converted).computeThValue() / expected, 1., "updated width");
    equal(Kmunu_o_Pmunu(converted).computeThValue(), Kmunu_o_Pmunu(classic).computeThValue(), "updated K/pi");
    for (double bad : {0., -width, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
        require(!converted.Update({{"PmunuTh", bad}}), "invalid pion width accepted");
    require(!converted.Update({{"PmunuTh", width}, {"fKofP", 0.}}), "zero ratio accepted");
    require(!converted.Update({{"fKofP", 1.1966}, {"delPl2em", -1.}}), "zero prefactor accepted");
    require(converted.Update({{"PmunuTh", expected}, {"fKofP", 1.198}, {"delPl2em", .016}}), "pion recovery");
    equal(fK, original, "fK after recovery");
}

void pionChecks(const Inputs& inputs)
{
    auto p = pionInputs(inputs);
    StandardModel classic;
    init(classic, p);
    const double width = Pmunu(classic).computeThValue();
    StandardModel missing;
    bool caught = false;
    try {
        init(missing, p, Pion);
    } catch (const std::runtime_error& e) {
        caught = std::string(e.what()).find("PmunuTh") != std::string::npos;
    }
    require(caught, "missing PmunuTh went undetected");
#ifndef HEPFIT_NOMCMC
    StandardModel converted;
    p["PmunuTh"] = width;
    init(converted, p, Pion);
    const double center = p.at("fK"), sigma = .00021;
    const auto evaluate = [&](StandardModel& model, bool varyFK, double pull) {
        std::vector<ModelParameter> pars;
        pars.emplace_back("PmunuTh", width, 0., width * .02);
        pars.emplace_back("fK", center, varyFK ? sigma : 0., 0.);
        Pmunu pion(model);
        ParamObs lattice(model, "fK");
        boost::ptr_vector<Observable> obs;
        obs.push_back(new Observable("Pmunu", "Pmunu", "width", true, 1., -1., &pion));
        obs.push_back(new Observable("fK", "fK", "decay constant", true, 1., -1., &lattice));
        for (auto& o : obs) {
            o.setDistr("weight");
            o.setAve(o.getThname() == "fK" ? center : width);
            o.setErrg(o.getThname() == "fK" ? sigma : width * .001);
        }
        std::vector<Observable2D> obs2;
        std::vector<CorrelatedGaussianObservables> cgo;
        std::vector<CorrelatedGaussianParameters> cgp;
        MonteCarloEngine engine(pars, obs, obs2, cgo, cgp);
        engine.Initialize(&model);
        const double fk = center + pull * sigma;
        const double x = width * std::pow(fk / center, 2);
        const double result = engine.LogLikelihood({x});
        if (std::abs(pull) <= 5.) {
            const double expected = obs[0].computeWeight(x) + obs[1].computeWeight(fk) + std::log(fk / (2. * x));
            equal(result, expected, "pion likelihood with lattice weight and Jacobian");
        }
        return result;
    };
    evaluate(converted, false, 1.5);
    for (double pull : {-5.1, 5.1})
        require(evaluate(converted, false, pull) == -std::numeric_limits<double>::infinity(), "lost fK bounds");
    for (bool varyFK : {false, true}) {
        caught = false;
        try {
            evaluate(varyFK ? converted : classic, varyFK, 0.);
        } catch (const std::runtime_error& e) {
            caught = std::string(e.what()).find("PmunuTh") != std::string::npos;
        }
        require(caught, "invalid pion parameter selection accepted");
    }
#else
    (void)width;
#endif
}

// A model with its own Update() that does not derive the bags has to be refused, not fitted with the placeholders.
struct ForgetfulModel : StandardModel {
    bool deriveBags = false;
    bool Update(const Inputs& p) override
    {
        if (!PreUpdate()) return false;
        for (const auto& x : p) setParameter(x.first, x.second);
        return PostUpdate() && (!deriveBags || updateMixingParameters());
    }
};

void missingUpdate(Inputs p)
{
    p = pionInputs(p);
    p["PmunuTh"] = 3.8408e-5;
    p["DMsTh"] = 17.;
    p["DMdTh"] = .5;
    p["EpsilonKTh"] = 2.2e-3;
    const auto refused = [](const auto& call) {
        try {
            call();
        } catch (const std::logic_error& e) {
            return std::string(e.what()).find("updateMixingParameters") != std::string::npos;
        }
        return false;
    };
    ForgetfulModel unused;
    init(unused, p); // no flag, nothing to derive
    equal(unused.getLogPriorCorrection(), 0., "Jacobian without flags");
    for (int flag : {Bs, Bd, K, Pion}) {
        ForgetfulModel model;
        require(refused([&] { init(model, p, flag); }), "missing mixing update not detected at Init");
    }
    // Also when only a later update misses the call.
    ForgetfulModel model;
    model.deriveBags = true;
    init(model, p, Bs | Bd | K);
    require(std::isfinite(model.getLogPriorCorrection()), "Jacobian after a complete update");
    model.deriveBags = false;
    require(model.Update(p), "incomplete update");
    require(refused([&] { model.getLogPriorCorrection(); }), "stale Jacobian returned");
}

// The Z2 Yukawas must be current when inverting the interfering Q1 and Q2 amplitudes.
void twoHiggsDoublets(Inputs p)
{
    struct Model : GeneralTHDMZ2 {
        Model()
        {
            require(setFlag("CPconservation", true), "CPconservation");
            require(setFlag("ATHDMflag", true), "ATHDMflag");
            require(setFlagStr("modelType", "type2"), "modelType");
            require(setFlagStr("RGEorder", "LO"), "RGEorder");
        }
    };
    setenv("HEPFITTABS", ".", 0); // THDM/tabs of the repository
    for (const auto& name : GeneralTHDM::GeneralTHDMvars) p[name] = 0.;
    p["mHp2"] = p["mH2sq"] = p["mH3sq"] = 600. * 600.;
    p["Q_GTHDM"] = 3.;
    p["bma"] = M_PI / 2.;
    p["m12_2"] = 1.5e5;
    p["logtb"] = 1.;
    Model classic, converted;
    init(classic, p);
    const auto coordinates = [&] {
        double jacobian = 1.;
        for (auto meson : {QCD::B_S, QCD::B_D}) {
            const auto terms = AmpDB2::mixingTerms(classic, meson);
            const auto& a = terms.first;
            const bool strange = meson == QCD::B_S;
            const double bag = (strange ? classic.getBBs() : classic.getBBd()).getBpars()(0);
            const double u = 2. * (a.conjugate() * (a * bag + terms.second)).real() / a.abs();
            jacobian *= (strange ? 1. : p.at("BBsoBBd") / bag) / (2. * a.abs());
            p[strange ? "DMsTh" : "DMdTh"] = u;
        }
        return jacobian;
    };
    coordinates();
    init(converted, p, Bs | Bd);
    const auto checkMatching = [&] {
        // Matching caches Mw during PostUpdate, before the mixing inversion.
        const auto& top = converted.getQuarks(QCD::TOP);
        const double mt = converted.Mrun(converted.getMut(), top.getMass_scale(), top.getMass(), QCD::TOP, FULLNNLO);
        equal(converted.getMatching().x_t(converted.getMut()), std::pow(mt / converted.Mw(), 2), "THDM matching x_t");
    };
    checkMatching();
    for (double logtb : {-.2, 1.3}) {
        p["logtb"] = logtb;
        require(classic.Update(p), "classic THDM update");
        const double jacobian = coordinates();
        // The fit does not resend fixed inputs such as m12_2 and bma.
        const Inputs varied{{"logtb", logtb}, {"DMsTh", p.at("DMsTh")}, {"DMdTh", p.at("DMdTh")}};
        require(converted.Update(varied), "THDM update");
        equal(converted.getNu_11().real(), 1. / std::pow(10., logtb), "THDM up Yukawa");
        equal(converted.getNd_11().real(), -std::pow(10., logtb), "THDM down Yukawa");
        equal(converted.getlambda1_Z2(), classic.getlambda1_Z2(), "THDM lambda1");
        equal(converted.getlambda3_Z2(), classic.getlambda3_Z2(), "THDM lambda3");
        require(converted.hasDMsInterference(), "Q2 of the THDM not reported");
        for (auto bag : {"BBs1", "BBsoBBd"})
            equal(converted.getModelParam(bag), classic.getModelParam(bag), std::string("THDM ") + bag);
        equal(DmBs(converted).computeThValue(), DmBs(classic).computeThValue(), "THDM Delta Ms");
        equal(DmBd(converted).computeThValue(), DmBd(classic).computeThValue(), "THDM Delta Md");
        equal(converted.getLogPriorCorrection(), std::log(jacobian), "THDM log Jacobian");
    }
    require(converted.Update({{"m12_2", 1.4e5}}), "varied m12_2 update");
    equal(converted.getm12sq_Z2(), 1.4e5, "varied m12_2");
    const Inputs angles{{"bma", 1.3}, {"mHl", 125.5}};
    require(converted.Update(angles), "THDM mixing angle update");
    checkMatching();
    const double bs = converted.getModelParam("BBs1");
    require(converted.Update(angles), "repeated THDM mixing angle update");
    equal(converted.getModelParam("BBs1"), bs, "THDM BBs1 on repeated update");

    // In the decoupling limit m12_2 is derived at every point, even at initialization.
    Model decoupled;
    require(decoupled.setFlag("Decoupling", true), "Decoupling");
    p.erase("m12_2");
    init(decoupled, p, Bs | Bd);
    require(decoupled.Update({{"logtb", 0.}}), "decoupling update");
    equal(decoupled.getm12sq_Z2(), p.at("mH2sq") / 2., "decoupling m12_2 at tan(beta) = 1");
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
#ifndef HEPFIT_NOMCMC
    // Both signs are physical here. Check the warning at evaluation time, including
    // asymmetric ranges and a zero endpoint that still excludes one branch.
    const auto warns = [&](double lo, double hi) {
        const double u = hi <= 0. ? -.6 : .6;
        std::vector<ModelParameter> pars;
        pars.emplace_back("DMsTh", u, ModelParameter::Intervals{{lo, hi}});
        boost::ptr_vector<Observable> obs;
        std::vector<Observable2D> obs2;
        std::vector<CorrelatedGaussianObservables> cgo;
        std::vector<CorrelatedGaussianParameters> cgp;
        std::ostringstream log;
        boost::io::ios_rdbuf_saver redirect(std::cout, log.rdbuf());
        MonteCarloEngine engine(pars, obs, obs2, cgo, cgp);
        engine.Initialize(&converted);
        require(std::isfinite(engine.LogLikelihood({u})), "signed range evaluation");
        return log.str().find("DMsTh is a signed projection") != std::string::npos;
    };
    require(warns(-.8, -.4) && warns(.4, .8), "missing one-sided range warning");
    require(warns(-.8, 0.) && warns(0., .8), "missing zero-endpoint warning");
    require(!warns(-19., 20.) && !warns(-20., 19.), "spurious two-sided range warning");
#endif
    for (double delta : {-.03, .03, 0.}) {
        p["DMsTh"] = 2. * a.abs() * delta;
        require(converted.Update(p), "signed projection update");
        require(converted.hasDMsInterference(), "interference not reported");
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
    require(!converted.hasDMsInterference(), "interference reported with Q1 alone");
    equal(converted.getModelParam("BBs1"), centre, "BBs1 after matching update");
    equal(converted.getModelParam("BK1"), bk, "BK1 after matching update");
    p["EpsilonKTh"] = -k * bk;
    require(!converted.Update(p), "negative BK1 accepted");
}
}

int main(int argc, char** argv)
{
#if defined(_MPI) && !defined(HEPFIT_NOMCMC)
    MPI_Init(&argc, &argv);
#endif
    int status = 0;
    try {
        const auto p = inputs();
        pionRoundTrip<StandardModel>(p, 0);
        pionRoundTrip<StandardModel>(p, Bs | Bd | K);
        pionChecks(p);
        for (int mask = 1; mask <= 7; ++mask) roundTrip<StandardModel>(p, mask);
        auto np = p;
        np.insert({{"CBs", 1.2}, {"CBd", .87}, {"CepsK", 1.15}, {"CDMK", 1.}, {"PhiBd", 0.}, {"PhiBs", 0.}});
        roundTrip<NPDF2>(np, Bs | Bd | K);
        pionRoundTrip<NPDF2>(np, Bs | Bd | K);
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
        missingUpdate(p);
        twoHiggsDoublets(p);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        status = 1;
    }
#if defined(_MPI) && !defined(HEPFIT_NOMCMC)
    MPI_Finalize();
#endif
    return status;
}
