/* 
 * Copyright (C) 2013 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include <stdexcept>
#include "CorrelatedGaussianObservables.h"
#include "ConfigNumber.h"
#include "ThObsFactory.h"
#include <fstream>
#include <TMatrixD.h>
#include <TVectorD.h>
#include <TDecompChol.h>
#include <algorithm>
#include <cmath>
#include <sstream>

CorrelatedGaussianObservables::CorrelatedGaussianObservables(std::string name_i) {
    name = name_i;
    IsPrediction = false;
    IsEOF = false;
    covarianceFromConfig = false;
}

CorrelatedGaussianObservables::CorrelatedGaussianObservables() {
    name = "";
    IsPrediction = false;
    IsEOF = false;
    covarianceFromConfig = false;
}

CorrelatedGaussianObservables::CorrelatedGaussianObservables(const CorrelatedGaussianObservables& orig) : InvCov(orig.InvCov), x(orig.x), logNorm(orig.logNorm) {
    Obs = orig.Obs;
    name = orig.name;
    IsPrediction = orig.IsPrediction;
    IsEOF = orig.IsEOF;
    covarianceFromConfig = false;
}

CorrelatedGaussianObservables::~CorrelatedGaussianObservables() {
}

void CorrelatedGaussianObservables::AddObs(Observable& Obs_i) {
    Obs.push_back(Obs_i);
}

void CorrelatedGaussianObservables::ComputeCov(const TMatrixDSym& Corr) {
    unsigned int size = Obs.size();
    if (Corr.GetNrows() != size)
        throw std::runtime_error("The size of the correlated observables in " + name + " does not match the size of the correlation matrix!");
    InvCov.ResizeTo(size, size);
    x.ResizeTo(size);
    if (covarianceFromConfig) {
        for (unsigned int i = 0; i < size; i++) {
            for (unsigned int j = 0; j < size; j++)
                InvCov(i, j) = Corr(i, j);
        }

        // Check inverse-covariance is positive semi-definite   
        TMatrixDSymEigen icovES(InvCov);
        TVectorD egval(icovES.GetEigenValues());
        unsigned int EVbad = 0;
        for (unsigned int i = 0; i < size; i++) {
            if (egval(i) < 0.) {
                EVbad++;
            }
        }
        if (EVbad > 0) {
            std::cout << "WARNING: Inverse-covariance matrix of the correlated observables in "<< name <<" is not a positive semi-definite matrix!" << std::endl;
            std::cout << "("<< EVbad <<" non positive eigenvalue(s).)" << std::endl;
            sleep(2);
        }
        // normalisation -1/2 ln det(2 pi C) = -n/2 ln(2 pi) + 1/2 ln det(C^-1); left at 0 if C^-1 is singular
        logNorm = 0.;
        double logDet = 0.;
        bool positive = true;
        for (unsigned int i = 0; i < size; i++) {
            if (egval(i) > 0.) logDet += log(egval(i));
            else positive = false;
        }
        if (positive) logNorm = -0.5 * size * log(2. * M_PI) + 0.5 * logDet;
        
    } else {
        TVectorD err(size);
        for (unsigned int i = 0; i < size; i++) {
            err(i) = Obs.at(i).getErrg();
            if (!(err(i) > 0.))
                throw std::runtime_error("The correlated observable " + Obs.at(i).getName() + " in " + name + " has a non-positive Gaussian error!");
        }

        /* C = D R D with D = diag(err), so C^-1 = D^-1 R^-1 D^-1 and ln det C = ln det R + 2 sum ln err.
           Only the correlation matrix R, whose entries are of order 1, is decomposed: ROOT declares an LU
           pivot of the covariance below DBL_EPSILON singular (an absolute threshold) and then leaves the
           matrix unchanged, which silently dropped sets with small errors from the likelihood.
           The Cholesky decomposition R = U^T U exists only if R is positive definite. */
        TDecompChol chol(Corr);
        if (!chol.Decompose()) {
            TMatrixDSymEigen corrES(Corr);
            const TVectorD egval(corrES.GetEigenValues());
            double minEigenvalue = egval(0);
            for (unsigned int i = 1; i < size; i++)
                minEigenvalue = std::min(minEigenvalue, egval(i));
            std::ostringstream out;
            out << "The correlation matrix of the correlated observables in " << name
                << " is not positive definite (smallest eigenvalue " << minEigenvalue
                << "): check its entries, e.g. correlations rounded inconsistently.";
            throw std::runtime_error(out.str());
        }
        const TMatrixD& U = chol.GetU();
        double logDet = 0.;
        for (unsigned int i = 0; i < size; i++)
            logDet += 2. * log(U(i, i)) + 2. * log(err(i));
        logNorm = -0.5 * size * log(2. * M_PI) - 0.5 * logDet;

        TMatrixDSym CorrInv(size);
        if (!chol.Invert(CorrInv))
            throw std::runtime_error("Inversion of the correlation matrix of the correlated observables in " + name + " failed!");

        // symmetrised: the inverse is computed column by column
        for (unsigned int i = 0; i < size; i++) {
            for (unsigned int j = 0; j < size; j++)
                InvCov(i, j) = 0.5 * (CorrInv(i, j) + CorrInv(j, i)) / (err(i) * err(j));
        }
    }
}

double CorrelatedGaussianObservables::computeWeight() {
        
    for (unsigned int i = 0; i < Obs.size(); i++)
        x(i) = Obs.at(i).computeTheoryValue() - Obs.at(i).getAve();

    return (-0.5 * x * (InvCov * x) + logNorm);
}

std::vector<double> CorrelatedGaussianObservables::computeLeaveOneOutWeights() {
    std::vector<double> predictions;
    predictions.reserve(Obs.size());
    for (Observable& observable : Obs)
        predictions.push_back(observable.computeTheoryValue());
    return computeLeaveOneOutWeights(predictions);
}

std::vector<double> CorrelatedGaussianObservables::computeLeaveOneOutWeights(
        const std::vector<double>& predictions) const {
    if (predictions.size() != Obs.size())
        throw std::invalid_argument("Wrong number of predictions for correlated observables in " + name);

    TVectorD residuals(Obs.size());
    for (unsigned int i = 0; i < Obs.size(); i++)
        residuals(i) = predictions[i] - Obs[i].getAve();
    const TVectorD precisionResiduals = InvCov * residuals;

    std::vector<double> weights;
    weights.reserve(Obs.size() + 1);
    weights.push_back(-0.5 * (residuals * precisionResiduals) + logNorm);
    for (unsigned int i = 0; i < Obs.size(); i++) {
        // Marginalizing over i uses the Schur complement of its precision entry. The normalisations differ by
        // 1/2 ln(InvCov(i,i) / (2 pi)), since det C = det C_{-i} / InvCov(i,i) (C_{-i}: C without row/column i).
        const double diagonal = InvCov(i, i);
        const double projected = precisionResiduals(i);
        weights.push_back(diagonal == 0.0 ? 0.0 : -0.5 * projected * (projected / diagonal)
                + (diagonal > 0. ? 0.5 * log(diagonal / (2. * M_PI)) : 0.));
    }
    return weights;
}

int CorrelatedGaussianObservables::ParseCGO(boost::ptr_vector<Observable>& Observables,
        std::ifstream& ifile,
        boost::tokenizer<boost::char_separator<char> >::iterator& beg,
        std::string& infilename,
        ThObsFactory& myObsFactory,
        StandardModel * myModel,
        int lineNo,
        int rank) {
    if (infilename.find("\\/") == std::string::npos) filepath = infilename.substr(0, infilename.find_last_of("\\/") + 1);
    boost::char_separator<char> sep(" \t");
    name = *beg;
    ++beg;
    int size = atoi((*beg).c_str());

    int nlines = 0;
    std::vector<bool> lines;
    std::string line;
    for (int i = 0; i < size; i++) {
        IsEOF = getline(ifile, line).eof();
        if (line.empty() || line.at(0) == '#') {
            if (rank == 0) throw std::runtime_error("ERROR: no comments or empty lines in CorrelatedGaussianObservables please! In file " + infilename + " at line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n");
            else sleep(2);
        }
        lineNo++;
        boost::tokenizer<boost::char_separator<char> > tok(line, sep);
        beg = tok.begin();
        std::string type = *beg;
        ++beg;
        if (type.compare("Observable") != 0 && type.compare("BinnedObservable") != 0 && type.compare("FunctionObservable") != 0) {
            if (rank == 0) throw std::runtime_error("ERROR: in line no." + boost::lexical_cast<std::string>(lineNo) + " of file " + infilename + ", expecting an Observable or BinnedObservable or FunctionObservable type here...\n");
            else sleep(2);
        }
        Observable * tmpObs = new Observable();
        tmpObs->setHasInverseCovariance(covarianceFromConfig);
        beg = tmpObs->ParseObservable(type, &tok, beg, filepath, infilename, rank);
        tmpObs->setTho(myObsFactory.CreateThMethod(tmpObs->getThname(), *myModel));
        if (!IsPrediction) {
            if (tmpObs->isTMCMC()) {
                AddObs(*tmpObs);
                lines.push_back(true);
                nlines++;
            } else {
                Observables.push_back(tmpObs);
                lines.push_back(false);
            }
        } else {
            if (tmpObs->isTMCMC()) {
                if (rank == 0) throw std::runtime_error("ERROR: in line no." + boost::lexical_cast<std::string>(lineNo) + " of file " + infilename + ", Observable/BinnedObservable cannot be set to MCMC in CorrelatedObservable. Use CorrelatedGaussianObservable instead.\n");
                else sleep(2);
            } else {
                AddObs(*tmpObs);
                nlines++;
            }
            if (tmpObs->getDistr().compare("weight") == 0 || tmpObs->getDistr().compare("file") == 0) {
                if (rank == 0) throw std::runtime_error("ERROR: in line no." + boost::lexical_cast<std::string>(lineNo) + " of file " + infilename + ", Observable/BinnedObservable cannot be set to weight or file in CorrelatedObservable. Use CorrelatedGaussianObservable instead.\n");
                else sleep(2);
            }
        }
    }

    if (nlines > 1) {
        if (!IsPrediction) {
            TMatrixD myCorr(nlines, nlines);
            int ni = 0;
            for (int i = 0; i < size; i++) {
                IsEOF = getline(ifile, line).eof();
                if (line.empty() || line.at(0) == '#') {
                    if (rank == 0) throw std::runtime_error("ERROR: no comments or empty lines in CorrelatedGaussianObservables please! In file " + infilename + " at line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n");
                    else sleep(2);
                }
                lineNo++;
                if (lines.at(i)) {
                    boost::tokenizer<boost::char_separator<char> > mytok(line, sep);
                    beg = mytok.begin();
                    int nj = 0;
                    for (int j = 0; j < size; j++) {
                        if ((*beg).compare(0, 1, "0") == 0
                                || (*beg).compare(0, 1, "1") == 0
                                || (*beg).compare(0, 1, "-") == 0 || (covarianceFromConfig == true)) {
                            if (std::distance(mytok.begin(), mytok.end()) < size) {
                                if (rank == 0) throw std::runtime_error(("ERROR: Correlation matrix is of wrong size in Correlated Gaussian Observables: " + name + +" at line number:" + boost::lexical_cast<std::string>(lineNo) + ".\n").c_str());
                                else sleep(2);
                            }
                            if (lines.at(j)) {
                                myCorr(ni, nj) = parseConfigNumber(*beg, "a correlation matrix element of " + name, infilename + ", line " + boost::lexical_cast<std::string>(lineNo));
                                nj++;
                            }
                            beg++;
                        } else {
                            if (rank == 0) throw std::runtime_error("ERROR: invalid correlation matrix for " + name + ". Check element (" + boost::lexical_cast<std::string>(ni + 1) + "," + boost::lexical_cast<std::string>(nj + 1) + ") in line number " + boost::lexical_cast<std::string>(lineNo) + " in file " + infilename + ".\n");
                            else sleep(2);
                        }
                    }
                    ni++;
                }
            }
            if (!myCorr.IsSymmetric()) {
                if (rank == 0) throw std::runtime_error("ERROR: invalid correlation matrix for " + name + ". Correlation matrix is not symmetric.\n");
                else sleep(2);
            } else {
                TMatrixDSym mySCorr(nlines);
                for (int i = 0; i < nlines; i++) {
                    for (int j = 0; j <= i; j++) {
                        mySCorr(i, j) = myCorr(i, j);
                        mySCorr(j, i) = mySCorr(i, j); // Make sure TMatrixDsym element (j,i) is stored symmetrically
                    }
                }
                ComputeCov(mySCorr);
            }
        } else {
            InvCov.ResizeTo(size, size);
        }
    } else {
        if (rank == 0) std::cout << "\nWARNING: Correlated (Gaussian) Observable " << name.c_str() << " defined with less than two observables" << " in file " << infilename << ". The set is being marked as normal Observables." << std::endl;
        if (getObs().size() == 1) Observables.push_back(new Observable(getObs(0)));
        if (!IsPrediction) // skip the correlation matrix; a set of predictions (CorrelatedObservables) has none
            for (int i = 0; i < size; i++) {
                IsEOF = getline(ifile, line).eof();
                lineNo++;
            }
    }
    return lineNo;
}
