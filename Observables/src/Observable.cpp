/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include "Observable.h"
#include "ConfigNumber.h"
#include "StandardModel.h"
#include <TNamed.h>
#include <TFile.h>
#include <TROOT.h>
#include <TMath.h>
#include <TH1D.h>
#include <limits>
#include <cmath>
#include <gsl/gsl_sf_erf.h>


namespace {
double logGaussianFlat(double residual, double sigma, double halfWidth)
{
    const double center = std::abs(residual) / (std::sqrt(2.) * sigma);
    const double width = halfWidth / (std::sqrt(2.) * sigma);
    const double low = center - width, high = center + width;
    if (low <= 0.) return std::log(std::erf(high) - std::erf(low));
    // erf(high)-erf(low) = erfc(low)-erfc(high); retain tiny tail probabilities.
    const double left = gsl_sf_log_erfc(low), right = gsl_sf_log_erfc(high);
    if (left == right)
        return std::log(4. / std::sqrt(M_PI)) + std::log(width) - center * center;
    return left + std::log(-std::expm1(right - left));
}
}

Observable::Observable (const std::string name_i,
                        const std::string thname_i,
                        const std::string label_i,
                        const bool tMCMC_i,
                        const double min_i,
                        const double max_i,
                        ThObservable * tho_i)
{
    name = name_i;
    thname = thname_i;
    label = label_i;
    min = min_i;
    max = max_i;
    tMCMC = tMCMC_i;
    tho = tho_i;
    distr = "";
    filename = "";
    histoname = "";
    ave = 0.;
    errg = 0.;
    errf = 0.;
    errgl = 0.;
    errgr = 0.;
    obsType = "";
    bin_min = 0.;
    bin_max = 0.;
    iterationNo = std::numeric_limits<int>::max();
    thValue = 0.;
    logHistoNorm = 0.;
    writeChain = false;
    hasInverseCovariance = false;
}

Observable::Observable(const Observable& orig) 
{
    name = orig.name;
    thname = orig.thname;
    label = orig.label;
    min = orig.min;
    max = orig.max;
    tMCMC = orig.tMCMC;
    tho = orig.tho;
    distr = orig.distr; 
    filename = orig.filename; 
    histoname = orig.histoname;
    ave = orig.ave; 
    errg = orig.errg; 
    errf = orig.errf;
    errgl = orig.errgl;
    errgr = orig.errgr;
    obsType = orig.obsType;
    bin_min = orig.bin_min;
    bin_max = orig.bin_max;
    iterationNo = orig.iterationNo;
    thValue = orig.thValue;
    inhisto = orig.inhisto;
    logHistoNorm = orig.logHistoNorm;
    writeChain = orig.writeChain;
    hasInverseCovariance = orig.hasInverseCovariance;
}

Observable::Observable() 
{
    name = "";
    thname = "";
    label = "";
    min = 0.;
    max = 0.;
    tMCMC = false;
    tho = NULL;
    distr = ""; 
    filename = ""; 
    histoname = "";
    ave = 0.; 
    errg = 0.; 
    errf = 0.;
    errgl = 0.;
    errgr = 0.;
    obsType = "";
    bin_min = 0.;
    bin_max = 0.;
    iterationNo = std::numeric_limits<int>::max();
    thValue = 0.;
    logHistoNorm = 0.;
    writeChain = false;
    hasInverseCovariance = false;
}

Observable::~Observable() {}

std::ostream& operator<<(std::ostream& output, const Observable& o)
{
    output << "Observable name, tMCMC, min, max, distribution, distribution parameters" << std::endl;
    output << o.name << " " << o.tMCMC << " " << o.min << " " << o.max << " " 
           << o.distr << " " << o.filename << " " << o.histoname << " " << o.ave 
           << " " << o.errg << " " << o.errf << std::endl;
    return output;
}

void Observable::setLikelihoodFromHisto(std::string filename, std::string histoname)
    {
        this->filename = filename;
        this->histoname = histoname;
        TFile *lik = new TFile((filename + ".root").c_str(), "read");
        TH1D *htmp = (TH1D*) (lik->Get(histoname.c_str()));
        if (htmp == NULL)
            throw std::runtime_error("ERROR: nonexistent histogram called "
                    + histoname + " in "
                    + filename + ".root");
        inhisto = (TH1D *) htmp->Clone((filename + "/" + histoname).c_str());
        inhisto->SetDirectory(gROOT);
        setMin(inhisto->GetXaxis()->GetXmin());
        setMax(inhisto->GetXaxis()->GetXmax());
        // normalise the likelihood to a probability density over the histogram range (see computeWeight())
        const double norm = inhisto->Integral("width");
        logHistoNorm = (norm > 0. ? log(norm) : 0.);
        lik->Close();
        delete lik;
    }


double Observable::computeTheoryValue()
{
    if (tho->getModel().getIterationNo() == iterationNo) {
        return thValue;
    } else {
        iterationNo = tho->getModel().getIterationNo();
        thValue = tho->computeThValue();
        return thValue;
    }   
}

double Observable::LogSplitGaussian(double x, double ave, double errl, double errr)
{
    double sigma = (x > ave ? errr : errl);
    // two-piece normal density, normalised to 1: 2 / (sqrt(2 pi) (|errl| + |errr|)) exp(-(x-ave)^2 / (2 sigma^2))
    return -0.5 * (x-ave) * (x-ave) / sigma / sigma + 0.5 * log(2. / M_PI) - log(std::fabs(errl) + std::fabs(errr));
}

double Observable::LogGaussian(double x, double ave, double sigma)
{
    return -0.5 * (x-ave) * (x-ave) / sigma / sigma - log(std::sqrt(2. * M_PI) * std::fabs(sigma));
}

double Observable::computeWeight(double th)
{
    double logprob;
    if (distr.compare("weight") == 0) {
        if (getObsType().compare("AsyGausObservable") == 0) logprob = LogSplitGaussian(th, ave, errgl, errgr);
        else {
            if (errf == 0.)
                logprob = LogGaussian(th, ave, errg);
            else if (errg == 0.) {
                if (th < ave + errf && th > ave - errf)
                    logprob = -log(2. * errf);
                else
                    logprob = log(0.);
            } else
                logprob = logGaussianFlat(th - ave, errg, errf) - log(4. * errf);
        }
    } else if (distr.compare("file") == 0) {
        int i = inhisto->FindBin(th);
        if (inhisto->IsBinOverflow(i) || inhisto->IsBinUnderflow(i))
            logprob = log(0.);
        else
            logprob = log(inhisto->GetBinContent(i)) - logHistoNorm;
        //logprob = log(h->GetBinContent(h->FindBin(th)));
    } else
        throw std::runtime_error("ERROR: MonteCarloEngine::Weight() called without weight for "
            + name);
    return (logprob);
}

double Observable::computeWeight(double th, double ave_i, double errg_i, double errf_i)
{
    double logprob;
    if (distr.compare("weight") == 0) {
        if (errf_i == 0.)
            logprob = LogGaussian(th, ave_i, errg_i);
        else if (errg_i == 0.) {
            if (th < ave_i + errf_i && th > ave_i - errf_i)
                logprob = -log(2. * errf_i);
            else
                logprob = log(0.);
        } else
            logprob = logGaussianFlat(th - ave_i, errg_i, errf_i) - log(4. * errf_i);
    } else
        throw std::runtime_error("ERROR: MonteCarloEngine::Weight() called without weight for "
            + name);
    return (logprob);
}

boost::tokenizer<boost::char_separator<char> >::iterator & Observable::ParseObservable(std::string& type, 
                                                                                       boost::tokenizer<boost::char_separator<char> >* tok, 
                                                                                       boost::tokenizer<boost::char_separator<char> >::iterator & beg, 
                                                                                       std::string& filepath,
                                                                                       std::string& infilename,
                                                                                       int rank) 
{
    // Every type needs at least the keyword, name, thname, label, min, max, the MCMC flag and one more token (the
    // distribution, or the type name for a CustomObservable); the distribution-specific numbers are checked below.
    if (std::distance(tok->begin(), tok->end()) < 8) {
        if(rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename);
        else sleep (2);
    } else if (type.compare("BinnedObservable") == 0 && std::distance(tok->begin(), tok->end()) < 12) {
        if(rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename);
        else sleep (2);
    } else if (type.compare("FunctionObservable") == 0 && std::distance(tok->begin(), tok->end()) < 11) {
        if(rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename);
        else sleep (2);
    } else {
        if (type.compare("CustomObservable") != 0) obsType = type; // a CustomObservable keeps its custom type name
        name = *beg;
        ++beg;
        thname = *beg;
        ++beg;
        label = *beg;
        size_t pos = 0;
        while ((pos = label.find("~", pos)) != std::string::npos)
            label.replace(pos++, 1, " ");
        ++beg;
        min = parseConfigNumber(*beg, "the minimum of " + name, infilename);
        ++beg;
        max = parseConfigNumber(*beg, "the maximum of " + name, infilename);
        ++beg;
        std::string toMCMC = *beg;
        if (toMCMC.compare("MCMC") == 0)
            tMCMC = true;
        else if (toMCMC.compare("noMCMC") == 0)
            tMCMC = false;
        else {
            if (rank == 0) throw std::runtime_error("ERROR: wrong MCMC flag in " + name + ".\n");
            else sleep (2);
        }

        if (type.compare("CustomObservable") == 0) {
            distr = (tMCMC ? "weight" : "noweight");
            beg = ParseUserInput(tok, beg, filepath, infilename, rank);
        } else if (obsType.compare("Observable") == 0 || obsType.compare("BinnedObservable") == 0 || obsType.compare("FunctionObservable") == 0 || type.compare("AsyGausObservable") == 0) {
            // tokens after the distribution information: bin_min and bin_max (BinnedObservable) or x_value (FunctionObservable)
            const int nBinTokens = (obsType.compare("BinnedObservable") == 0 ? 2 : (obsType.compare("FunctionObservable") == 0 ? 1 : 0));
            ++beg;
            distr = *beg;
            if (distr.compare("file") == 0) {
                if (std::distance(tok->begin(), tok->end()) < 10 + nBinTokens) {
                    if (rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename + ".\n");
                    else sleep(2);
                } else if (type.compare("AsyGausObservable") == 0) {
                    if (rank == 0) throw std::runtime_error("ERROR: AsyGausObservable cannot be specified with a input histogram, use Observable keyword instead.\n");
                    else sleep(2);
                } else {
                    filename = filepath + *(++beg);
                    histoname = *(++beg);
                    setLikelihoodFromHisto(filename, histoname);
                    if (rank == 0) std::cout << "added input histogram " << filename << "/" << histoname << std::endl;
                }
            } else if (distr.compare("weight") == 0) {
                if (std::distance(tok->begin(), tok->end()) < 11 + nBinTokens) {
                    if(rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename + ".\n");
                    else sleep (2);
                }
                ++beg;
                ave = parseConfigNumber(*beg, "the central value of " + name, infilename);
                ++beg;
                if (type.compare("AsyGausObservable") == 0) errgl = parseConfigNumber(*beg, "the left error of " + name, infilename);
                else errg = parseConfigNumber(*beg, "the Gaussian error of " + name, infilename);
                ++beg;
                if (type.compare("AsyGausObservable") == 0) errgr = parseConfigNumber(*beg, "the right error of " + name, infilename);
                else errf = parseConfigNumber(*beg, "the flat error of " + name, infilename);
                if (type.compare("AsyGausObservable") != 0 && errf == 0. && errg == 0. && !hasInverseCovariance) {
                    if (rank == 0) throw std::runtime_error("ERROR: The Gaussian and flat error in weight for " + name + " cannot both be 0. in the " + infilename + " .\n");
                    else sleep(2);
                }
                if (type.compare("AsyGausObservable") == 0 && errgl == 0. && errgr == 0. && !hasInverseCovariance) {
                    if (rank == 0) throw std::runtime_error("ERROR: The left Gaussian and right Gaussian error in weight for " + name + " cannot both be 0. in the " + infilename + " .\n");
                    else sleep(2);
                }
            } else if (distr.compare("noweight") == 0 || distr.compare("writeChain") == 0) {
                if (!tMCMC) writeChain = (distr.compare("writeChain") == 0);
                else {
                    if (rank == 0) throw std::runtime_error("ERROR: writeChains cannot be requested since " + name + " is set to MCMC in " + infilename + " .\n");
                    else sleep(2);
                }
                if (obsType.compare("BinnedObservable") == 0 || obsType.compare("FunctionObservable") == 0) {
                    if (std::distance(tok->begin(), tok->end()) < 11 + nBinTokens) {
                        if (rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename + ".\n");
                        else sleep(2);
                    }
                    ++beg;
                    ++beg;
                    ++beg;
                }
            } else {
                if (rank == 0) throw std::runtime_error("ERROR: wrong distribution flag in " + name + " in file " + infilename + ": can be only weight, noweight or writeChain.\n");
                else sleep(2);
            }
            ++beg;
            if (obsType.compare("BinnedObservable") == 0) {
                bin_min = parseConfigNumber(*beg, "the lower bin limit of " + name, infilename);
                ++beg;
                bin_max = parseConfigNumber(*beg, "the upper bin limit of " + name, infilename);
                ++beg;
            } else if (obsType.compare("FunctionObservable") == 0) {
                bin_min = parseConfigNumber(*beg, "the x value of " + name, infilename);
                ++beg;
            }
            if (beg != tok->end() && rank == 0) std::cout << "WARNING: unread information in observable " << name << std::endl;
        }
    }
    return beg;
}
