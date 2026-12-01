/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include "Observable2D.h"
#include "ConfigNumber.h"
#include "StandardModel.h"
#include <TFile.h>
#include <fstream>
#include <TROOT.h>
#include <limits>

Observable2D::Observable2D(const std::string name_i,
        const std::string thname_i,
        const std::string thname2_i,
        const std::string label_i,
        const std::string label2_i,
        const bool tMCMC_i,
        const double min_i,
        const double max_i,
        const double min2_i,
        const double max2_i,
        ThObservable * tho_i,
        ThObservable * tho2_i)
: Observable(name_i, thname_i, label_i, tMCMC_i, min_i, max_i, tho_i), 
  bin_min(2, 0.),
  bin_max(2, 0.)
{
    thname2 = thname2_i;
    label2 = label2_i;
    min2 = min2_i;
    max2 = max2_i;
    tho2 = tho2_i;
    obsType2 = "";
    filepath = "";
    iterationNo2 = std::numeric_limits<int>::max();
    IsEOF = false;
}

Observable2D::Observable2D(const Observable& o1d)
: Observable(o1d),
  bin_min(2, 0.),
  bin_max(2, 0.)
{
    thname2 = "";
    label2 = "";
    min2 = 0.;
    max2 = 0.;
    tho2 = NULL;
    obsType2 = "";
    filepath = "";
    iterationNo2 = std::numeric_limits<int>::max();
    IsEOF = false;
}

Observable2D::Observable2D()
: Observable(),
  bin_min(2, 0.),
  bin_max(2, 0.)
{
    thname2 = "";
    label2 = "";
    min2 = 0.;
    max2 = 0.;
    tho2 = NULL;
    obsType2 = "";
    filepath = "";
    iterationNo2 = std::numeric_limits<int>::max();
    IsEOF = false;
}

Observable2D::Observable2D(const Observable2D& orig)
: Observable(orig.name, orig.thname, orig.label, orig.tMCMC, orig.min, orig.max, orig.tho),
  bin_min(orig.bin_min),
  bin_max(orig.bin_max)
{

    distr = orig.distr;
    filename = orig.filename;
    histoname = orig.histoname;
    ave = orig.ave;
    ave2 = orig.ave2;
    errg = orig.errg;
    errg2 = orig.errg2;
    errf = orig.errf;
    errf2 = orig.errf2;
    errgl = orig.errgl;
    errgl2 = orig.errgl2;
    errgr = orig.errgr;
    errgr2 = orig.errgr2;
    obsType = orig.obsType;
    obsType2 = orig.obsType2;

    thname2 = orig.thname2;
    label2 = orig.label2;
    min2 = orig.min2;
    max2 = orig.max2;
    tho2 = orig.tho2;
    filepath = orig.filepath;
    iterationNo2 = std::numeric_limits<int>::max();
    IsEOF = orig.IsEOF;
    inhisto2d = orig.inhisto2d;
    logHistoNorm2D = orig.logHistoNorm2D;
}

Observable2D::~Observable2D()
{}

double Observable2D::computeTheoryValue2()
{
   if (tho2->getModel().getIterationNo() == iterationNo2) {
        return thValue2;
    } else {
       iterationNo2 = tho2->getModel().getIterationNo();
        thValue2 = tho2->computeThValue();
        return thValue2;
    }
}

void Observable2D::setLikelihoodFromHisto(std::string filename, std::string histoname)
{
    this->filename = filename;
    this->histoname = histoname;
    TFile *lik2 = new TFile((filename + ".root").c_str(), "read");
    TH2D *htmp2 = (TH2D*) (lik2->Get(histoname.c_str()));
    if (htmp2 == NULL)
        throw std::runtime_error("ERROR: nonexistent histogram called "
            + histoname
            + " in " + filename + ".root");
    inhisto2d = (TH2D *) htmp2->Clone((filename + "/" + histoname).c_str());
    inhisto2d->SetDirectory(gROOT);
    std::cout << "added 2D input histogram " << name << std::endl;
    setMin(inhisto2d->GetXaxis()->GetXmin());
    setMax(inhisto2d->GetXaxis()->GetXmax());
    setMin2(inhisto2d->GetYaxis()->GetXmin());
    setMax2(inhisto2d->GetYaxis()->GetXmax());
    // normalise the likelihood to a probability density over the histogram range (see Observable::computeWeight())
    const double norm = inhisto2d->Integral("width");
    logHistoNorm2D = (norm > 0. ? log(norm) : 0.);
    lik2->Close();
    delete lik2;
}

double Observable2D::computeWeight(double th1, double th2)
{
    double logprob;
    if (distr.compare("file") == 0) {
        int i = inhisto2d->FindBin(th1, th2);
        if (inhisto2d->IsBinOverflow(i) || inhisto2d->IsBinUnderflow(i))
            logprob = log(0.);
        else
            logprob = log(inhisto2d->GetBinContent(i)) - logHistoNorm2D;
        //logprob = log(h->GetBinContent(h->GetXaxis()->FindBin(th1),h->GetYaxis()->FindBin(th2)));
    } else if (distr.compare("weight") == 0) {
        double wt2;
        if (obsType2.compare("AsyGausObservable") == 0) wt2 = Observable::LogSplitGaussian(th2, ave2, errgl2, errgr2);
        else wt2 = Observable::computeWeight(th2, ave2, errg2, errf2);
        logprob = Observable::computeWeight(th1) + wt2;
    } else
        throw std::runtime_error("ERROR: 2D MonteCarloEngine::Weight() called without file for "
            + name);
    return (logprob);
}

int Observable2D::ParseObservable2D(std::string& type, 
                                     boost::tokenizer<boost::char_separator<char> >* tok, 
                                     boost::tokenizer<boost::char_separator<char> >::iterator& beg, 
                                     std::string& infilename, 
                                     std::ifstream& ifile,
                                     int lineNo,
                                     int rank)
{
    if (infilename.find("\\/") == std::string::npos) filepath = infilename.substr(0, infilename.find_last_of("\\/") + 1);
    if (std::distance(tok->begin(), tok->end()) < 12) {
        setName(*beg);
        ++beg;
        if (std::distance(tok->begin(), tok->end()) < 4) {
            if(rank == 0) throw std::runtime_error("ERROR: lack of information on " + name + " in " + infilename + " at line number" + boost::lexical_cast<std::string>(lineNo));
            else sleep (2);
        }
        std::string toMCMC = *beg;
        if (toMCMC.compare("MCMC") == 0)
            setTMCMC(true);
        else if (toMCMC.compare("noMCMC") == 0)
            setTMCMC(false);
        else {
            if (rank == 0) throw std::runtime_error("ERROR: wrong MCMC flag in Observable2D" + name + " at line number:" + boost::lexical_cast<std::string>(lineNo) + " of file " + infilename + ".\n");
            else sleep(2);
        }
        
        ++beg;
        setDistr(*beg);
        if (distr.compare("file") == 0) {
            if (std::distance(tok->begin(), tok->end()) < 6) {
                if(rank == 0) throw std::runtime_error("ERROR: lack of information on "+ *beg + " in " + infilename);
                else sleep (2);
            }
            setFilename(filepath + *(++beg));
            setHistoname(*(++beg));
        }

        std::vector<double> min(2, 0.);
        std::vector<double> max(2, 0.);
        std::vector<double> ave(2, 0.);
        std::vector<double> errg(2, 0.);
        std::vector<double> errf(2, 0.);
        std::vector<double> errgl(2, 0.);
        std::vector<double> errgr(2, 0.);
        std::vector<std::string> thname(2, "");
        std::vector<std::string> label(2, "");
        std::vector<std::string> type2D(2, "");
        std::string line;
        boost::char_separator<char> sep(" \t");
        for (int i = 0; i < 2; i++) {
            IsEOF = getline(ifile, line).eof();
            if (line.empty() || line.at(0) == '#') {
                if (rank == 0) throw std::runtime_error("ERROR: no comments or empty lines in Observable2D please! In file " + infilename + " at line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n");
                else sleep(2);
            }
            lineNo++;
            boost::tokenizer<boost::char_separator<char> > mytok(line, sep);
            beg = mytok.begin();
            type2D[i] = *beg;
            if (type2D[i].compare("Observable") != 0 && type2D[i].compare("BinnedObservable") != 0 && type2D[i].compare("FunctionObservable") != 0 && type2D[i].compare("AsyGausObservable") != 0) {
                if (rank == 0) throw std::runtime_error("ERROR: in line no." + boost::lexical_cast<std::string>(lineNo) + " of file " + infilename + ", expecting an Observable or BinnedObservable or FunctionObservable type here...\n");
                else sleep(2);
            }
            ++beg;
            thname[i] = *beg;
            ++beg;
            label[i] = *beg;
            size_t pos = 0;
            while ((pos = label[i].find("~", pos)) != std::string::npos)
                label[i].replace(pos++, 1, " ");
            ++beg;
            min[i] = parseConfigNumber(*beg, "the minimum of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
            ++beg;
            max[i] = parseConfigNumber(*beg, "the maximum of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
            if (distr.compare("weight") == 0) {
                const bool asymmetric = type2D[i] == "AsyGausObservable";
                ++beg;
                ave[i] = parseConfigNumber(*beg, "the central value of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                ++beg;
                if (asymmetric) errgl[i] = parseConfigNumber(*beg, "the left error of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                else errg[i] = parseConfigNumber(*beg, "the Gaussian error of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                ++beg;
                if (asymmetric) errgr[i] = parseConfigNumber(*beg, "the right error of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                else errf[i] = parseConfigNumber(*beg, "the flat error of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                if (!asymmetric && errg[i] == 0. && errf[i] == 0.) {
                    if (rank == 0) throw std::runtime_error("ERROR: The Gaussian and flat error in weight for " + name + " cannot both be 0. in the " + infilename + " file, line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n");
                    else sleep(2);
                }
                if (asymmetric && errgl[i] == 0. && errgr[i] == 0.) {
                    if (rank == 0) throw std::runtime_error("ERROR: The left Gaussian and right Gaussian error in weight for " + name + " cannot both be 0. in the " + infilename + " file, line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n");
                    else sleep(2);
                }
            } else if (distr.compare("noweight") == 0 || distr.compare("file") == 0) {
                if (type2D[i].compare("BinnedObservable") == 0 || type2D[i].compare("FunctionObservable") == 0) {
                    ++beg;
                    ++beg;
                    ++beg;
                }
            } else {
                if (rank == 0) throw std::runtime_error("ERROR: wrong distribution flag in " + name + " in file " + infilename + ".\n");
                else sleep(2);
            }
            if (type2D[i].compare("BinnedObservable") == 0) {
                ++beg;
                bin_min[i] = parseConfigNumber(*beg, "the lower bin limit of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                ++beg;
                bin_max[i] = parseConfigNumber(*beg, "the upper bin limit of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
            } else if (type2D[i].compare("FunctionObservable") == 0) {
                ++beg;
                bin_min[i] = parseConfigNumber(*beg, "the x value of " + thname[i] + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                ++beg;
            }
        }
        setObsType(type2D[0]);
        obsType2 = type2D[1];
        setThname(thname[0]);
        thname2 = thname[1];
        setLabel(label[0]);
        label2 = label[1];
        setMin(min[0]);
        min2 = min[1];
        setMax(max[0]);
        max2= max[1];
        setAve(ave[0]);
        ave2 = ave[1];
        setErrg(errg[0]);
        errg2 = errg[1];
        setErrf(errf[0]);
        errf2 = errf[1];
        setErrgl(errgl[0]);
        errgl2 = errgl[1];
        setErrgr(errgr[0]);
        errgr2 = errgr[1];
        if (distr.compare("file") == 0) {
            setLikelihoodFromHisto(filename, histoname);
            if (rank == 0) std::cout << "added input histogram " << filename << "/" << histoname << std::endl;
        }
        return lineNo;
    } else {
        beg = ParseObservable(type, tok, beg, filepath, filename, rank);
        ++beg;
        std::string distr = *beg;
        if (distr.compare("file") == 0) {
            if (std::distance(tok->begin(), tok->end()) < 14) {
                if (rank == 0) throw std::runtime_error("ERROR: lack of information on " + *beg + " in " + infilename + ".\n");
                else sleep(2);
            }
            setFilename(filepath + *(++beg));
            setHistoname(*(++beg));
            setLikelihoodFromHisto(filename, histoname);
            if (rank == 0) std::cout << "added input histogram " << filename << "/" << histoname << std::endl;
        } else if (distr.compare("noweight") == 0) {
        } else { 
            if (rank == 0) throw std::runtime_error("ERROR: wrong distribution flag in " + name);
            else sleep(2);
        }
        setDistr(distr);
        ++beg;
        thname2 = *beg;
        ++beg;
        std::string label = *beg;
        size_t pos = 0;
        while ((pos = label.find("~", pos)) != std::string::npos)
            label.replace(pos, 1, " ");
        label2 = label;
        ++beg;
        min2 = parseConfigNumber(*beg, "the minimum of " + thname2 + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
        ++beg;
        max2 = parseConfigNumber(*beg, "the maximum of " + thname2 + " in " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
        ++beg;
        if (beg != tok->end())
            if (rank == 0) std::cout << "WARNING: unread information in observable2D " << name << std::endl;
        return lineNo;
    }
}
