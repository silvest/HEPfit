/* 
 * Copyright (C) 2013 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#ifndef CORRELATEDGAUSSIANOBSERVABLES_H
#define	CORRELATEDGAUSSIANOBSERVABLES_H

#include "Observable.h"
#include "gslpp.h"
#include <boost/ptr_container/ptr_vector.hpp>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>

class ThObsFactory;

/**
 * @addtogroup Observable
 * @brief A module for model parameters and observables.
 * @{
 */

/**
 * @class CorrelatedGaussianObservables
 * @ingroup Observable
 * @brief A class for correlated Gaussian observables. 
 * @author HEPfit Collaboration
 * @copyright GNU General Public License
 * @details This class builds the correlated Gaussian observables that
 * are specified in the SomeModel.conf file or specified by the user.
 */
class CorrelatedGaussianObservables {
public:
    
    /**
     * @brief Constructor.
     * @param[in] name_i a given name for the set of correlated Gaussian observables
     */
    CorrelatedGaussianObservables(std::string name_i);
    
    /**
     * @brief The default Constructor.
     */
    CorrelatedGaussianObservables();
    
    /**
     * @brief The copy constructor.
     */
    CorrelatedGaussianObservables(const CorrelatedGaussianObservables& orig);
    
    /**
     * @brief The default destructor.
     */
    virtual ~CorrelatedGaussianObservables();

    /**
     * @brief Computes the inverse covariance matrix and the normalisation for the correlated Gaussian observables set.
     * @details From the Cholesky decomposition of the correlation matrix and the Gaussian errors. Throws if a
     * Gaussian error is not positive or the correlation matrix is not positive definite. With an inverse
     * covariance given in the configuration file (ObservablesWithCovarianceInverse), that matrix is used as it is.
     * @param Corr the correlation matrix (or the inverse covariance matrix) for the correlated Gaussian observables set
     */
    void ComputeCov(const TMatrixDSym& Corr);

    /**
     * @brief A method to compute the weight associated with the observable.
     * @details The log of the multivariate Gaussian density normalised to 1,
     * @f$-\frac12 r^T C^{-1} r - \frac12\ln\det(2\pi C)@f$ (see Observable::computeWeight(double)); the
     * normalisation is omitted (0) if an inverse covariance matrix given in the configuration file is not positive definite.
     */
    virtual double computeWeight();

    /**
     * @brief Returns the full log weight followed by its difference from each leave-one-out log weight.
     * @details Normalised as computeWeight(): the difference for observable i is the normalised conditional log
     * density of observable i given the others, @f$-\frac12 (C^{-1}r)_i^2/(C^{-1})_{ii} + \frac12\ln[(C^{-1})_{ii}/(2\pi)]@f$.
     */
    std::vector<double> computeLeaveOneOutWeights();

    /** @brief Computes the same weights from predictions supplied in observable order. */
    std::vector<double> computeLeaveOneOutWeights(const std::vector<double>& predictions) const;

    /**
     * @brief A method to add observables to the list of correlated Gaussian observables.
     * @param Obs_i reference to an object of type Observable
     */
    void AddObs(Observable& Obs_i);

    /**
     * @brief A get method to access the vector of observables that are defined in
     * one correlated Gaussian observables set.
     * @return a vector of type Observable()
     */
    std::vector<Observable> getObs() const
    {
        return Obs;
    }
    
    /**
     * @brief A get method to access an element of the vector of observables that are defined in
     * one correlated Gaussian observables set.
     * @return an element of the vector of type Observable()
     */
    Observable getObs(int i) const
    {
        return (Obs.at(i));
    }

    /**
     * @brief A get method to access the name of the correlated Gaussian observables set.
     * @return the name
     */
    std::string getName() const
    {
        return name;
    }

    /**
     * @brief A get method to access the covariance matrix of the correlated Gaussian observables.
     */
    const TMatrixDSym& getCov() const
    {
        return InvCov;
    }
    
    /**
     * @brief The parser for CorrelatedGaussianObservables.
     * @param[in] Observables the pointer vector containing the Observables
     * @param[in] ifile the stream containing the config file to be parsed
     * @param[in] beg the iterator that parses a line in the config file
     * @param[in] infilename the name of the config file being parsed
     * @param[in] myModel a pointer to the model
     * @param[in] lineNo the current line number at which the file is being parsed
     * @param[in] rank the rank of the process that is using the parser
     * @return the line number (integer) after the parsing is done
     */
    int ParseCGO(boost::ptr_vector<Observable>& Observables, 
                 std::ifstream& ifile, 
                 boost::tokenizer<boost::char_separator<char> >::iterator& beg, 
                 std::string& infilename, 
                 ThObsFactory& myObsFactory,
                 StandardModel * myModel,
                 int lineNo,
                 int rank);
    /**
     * @brief A method to check if the end of file has been reached.
     * @return a boolean which is true if the end of file has been reached
     */
    bool isEOF()
    {
        return IsEOF;
    }
    
    /**
     * @brief A method to set a set of CGO to be predicted.
     * @param[in] IsPrediction_i a boolean which is true if the set of CGO is set for prediction
     */
    void setIsPrediction(bool IsPrediction_i)
    {
        IsPrediction = IsPrediction_i;
    }
    
    /**
     * @brief A method to check if the Correlated Observables are set for prediction.
     * @return a boolean which is true if the set of CGO are to be predicted
     */
    bool isPrediction()
    {
        return IsPrediction;
    }
    
    /**
     * @brief A method to set a set of CGO to be predicted.
     * @param[in] IsPrediction_i a boolean which is true if the set of CGO is set for prediction
     */
    void setName(std::string name_i)
    {
        name = name_i;
    }
    
    /**
     * @brief A method to specify whether the inverse covariance is being set from the config file.
     * @param[in] setInvCov a boolean which is true if the inverse covariance matrix is set from file
     */
    void setCovarianceFromConfig (bool setInvCov)
    {
        covarianceFromConfig = setInvCov;
    }
    
private:
    std::vector<Observable> Obs;///< A vector of observables whose correlation will be calculated.
    TMatrixDSym InvCov;///< The inverse covariance matrix.
    TVectorD x;///< The vector of the differences between the theory and average values of the observables in the set.
    std::string name;///< The name of the correlated Gaussian Observables set.
    std::string filepath;///< The path to the config file being parsed
    bool IsEOF;///< A boolean which is true if the end of file is reached.
    bool IsPrediction;///< Flag to define a set of Correlated Observables to be predicted.
    bool covarianceFromConfig;
    double logNorm = 0.;///< The normalisation -1/2 ln det(2 pi C) of the log-likelihood (0 if not computable).
};

/** 
 * @}
 */

#endif	/* CORRELATEDGAUSSIANOBSERVABLES_H */

