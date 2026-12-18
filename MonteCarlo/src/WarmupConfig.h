#ifndef HEPFIT_WARMUP_CONFIG_H
#define HEPFIT_WARMUP_CONFIG_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

/// Order-independent warmup options, independent of the installed BAT API.
struct HEPfitWarmupConfig {
    bool staged = false;
    bool smooth = false;
    unsigned settlingSweeps = 1000;
    bool hasSettlingSweeps = false;
    unsigned convergenceWindow = 0, essPerChain = 100, lag = 1;
    // 0 lets BAT cap settling at 100 * essPerChain draws per cold chain.
    // Production always uses all draws retained at the configured lag.
    unsigned maxDrawsPerChain = 0;
    bool hasESS = false;
    // Prerun-only reseeding of whole chains (PT: cold slots) stuck far below the others.
    bool chainReseed = false, hasChainReseedOptions = false;
    double chainReseedThreshold = 2.;
    unsigned chainReseedPatience = 3, chainReseedMaxPerChain = 1;

    bool ParseLine(std::string line)
    {
        line = line.substr(0, line.find('#'));
        std::istringstream input(line);
        std::string key, value, extra;
        input >> key;
        if (key != "PreRunPolicy" && key != "SettlingSweeps" && key != "SmoothAdaptation" &&
            key != "ChainReseed" && key != "ChainReseedThreshold" && key != "ChainReseedPatience" &&
            key != "ChainReseedMaxPerChain" && key != "ConvergenceWindow" &&
            key != "ConvergenceESSPerChain" && key != "ConvergenceMaxDrawsPerChain" && key != "MCMCLag")
            return false;
        if (!(input >> value) || (input >> extra))
            throw std::runtime_error(key + " requires exactly one value.");
        if (key == "PreRunPolicy") {
            if (value != "legacy" && value != "staged")
                throw std::runtime_error("PreRunPolicy must be legacy or staged.");
            staged = value == "staged";
        } else if (key == "ChainReseed") {
            if (value != "true" && value != "false")
                throw std::runtime_error("ChainReseed must be true or false.");
            chainReseed = value == "true";
        } else if (key == "ChainReseedThreshold") {
            std::size_t used = 0;
            double threshold;
            try { threshold = std::stod(value, &used); }
            catch (const std::exception&) { throw std::runtime_error("Invalid ChainReseedThreshold."); }
            if (used != value.size() || !std::isfinite(threshold) || threshold <= 0.)
                throw std::runtime_error("ChainReseedThreshold must be finite and positive.");
            chainReseedThreshold = threshold;
            hasChainReseedOptions = true;
        } else if (key == "ChainReseedPatience" || key == "ChainReseedMaxPerChain" ||
                   key == "ConvergenceWindow" || key == "ConvergenceESSPerChain" ||
                   key == "ConvergenceMaxDrawsPerChain" || key == "MCMCLag") {
            unsigned long count = 0;
            if (value.find_first_not_of("0123456789") == std::string::npos) {
                try { count = std::stoul(value); } catch (const std::exception&) { count = 0; }
            }
            if (!count || count > static_cast<unsigned long>(std::numeric_limits<int>::max()))
                throw std::runtime_error("Invalid " + key + ": it must be a positive integer.");
            if (key == "ConvergenceWindow") convergenceWindow = static_cast<unsigned>(count);
            else if (key == "MCMCLag") lag = static_cast<unsigned>(count);
            else if (key == "ConvergenceMaxDrawsPerChain") maxDrawsPerChain = static_cast<unsigned>(count);
            else if (key == "ConvergenceESSPerChain") {
                essPerChain = static_cast<unsigned>(count);
                hasESS = true;
            } else {
                (key == "ChainReseedPatience" ? chainReseedPatience : chainReseedMaxPerChain) = static_cast<unsigned>(count);
                hasChainReseedOptions = true;
            }
        } else if (key == "SmoothAdaptation") {
            if (value != "true" && value != "false")
                throw std::runtime_error("SmoothAdaptation must be true or false.");
            smooth = value == "true";
        } else {
            if (value.find_first_not_of("0123456789") != std::string::npos)
                throw std::runtime_error("SettlingSweeps must be a non-negative integer no larger than INT_MAX.");
            unsigned long count;
            try { count = std::stoul(value); }
            catch (const std::exception&) { throw std::runtime_error("Invalid SettlingSweeps."); }
            if (count > static_cast<unsigned long>(std::numeric_limits<int>::max()))
                throw std::runtime_error("SettlingSweeps must be no larger than INT_MAX.");
            settlingSweeps = static_cast<unsigned>(count);
            hasSettlingSweeps = true;
        }
        return true;
    }

    bool Enabled() const { return staged || smooth; }

    void Validate() const
    {
        if (hasESS && !convergenceWindow)
            throw std::runtime_error("ConvergenceESSPerChain requires a positive ConvergenceWindow.");
        if (maxDrawsPerChain && !convergenceWindow)
            throw std::runtime_error("ConvergenceMaxDrawsPerChain requires a positive ConvergenceWindow.");
        // The settling stride ceil(retained/cap) keeps at least cap/2 draws when capped.
        if (maxDrawsPerChain && maxDrawsPerChain < std::max<unsigned long long>(16, 2ull * essPerChain))
            throw std::runtime_error("ConvergenceMaxDrawsPerChain must be at least 16 and at least twice ConvergenceESSPerChain.");
        if (hasSettlingSweeps && !staged)
            throw std::runtime_error("SettlingSweeps requires PreRunPolicy staged.");
        if (hasChainReseedOptions && !chainReseed)
            throw std::runtime_error("ChainReseedThreshold/ChainReseedPatience/ChainReseedMaxPerChain require ChainReseed true.");
        // Copied chains start correlated with their source: legacy R-hat stopping would be optimistic.
        if (chainReseed && !staged)
            throw std::runtime_error("ChainReseed requires PreRunPolicy staged.");
        if (chainReseed && !settlingSweeps)
            throw std::runtime_error("ChainReseed requires positive SettlingSweeps, so that copied chains decorrelate before production.");
    }

    void ValidateConvergence(unsigned chains, unsigned iterations, bool fixedProposal,
                             unsigned proposalWarmup, bool restoreOrOptimizer) const
    {
        if ((convergenceWindow || lag != 1) && restoreOrOptimizer)
            throw std::runtime_error("ConvergenceWindow and MCMCLag require a fresh MCMC run.");
        if (lag > 1 && lag > iterations)
            throw std::runtime_error("MCMCLag exceeds Iterations.");
        if (!convergenceWindow) return;
        if (chains < 2)
            throw std::runtime_error("ConvergenceWindow requires at least two cold chains.");
        if (!fixedProposal && !staged)
            throw std::runtime_error("ConvergenceWindow requires PreRunPolicy staged or a fixed LoadProposal.");
        if (convergenceWindow > (fixedProposal ? proposalWarmup : settlingSweeps))
            throw std::runtime_error("ConvergenceWindow must fit within SettlingSweeps or fixed ProposalWarmup.");
        if (convergenceWindow / lag < 8 || iterations / lag < 8 ||
            iterations > static_cast<unsigned>(std::numeric_limits<int>::max()))
            throw std::runtime_error("ConvergenceWindow and Iterations each need at least eight draws per chain after MCMCLag and must fit in INT_MAX.");
    }

    /// Reseeding acts only in an adaptive prerun, which a fixed loaded proposal skips.
    void ValidateReseed(unsigned chains, bool fixedProposal) const
    {
        if (!chainReseed) return;
        if (chains < 2)
            throw std::runtime_error("ChainReseed requires NChains >= 2.");
        if (fixedProposal)
            throw std::runtime_error("ChainReseed acts only during an adaptive prerun; with LoadProposal set ResumeProposalAdaptation true or remove ChainReseed.");
    }

    void ValidateRun(unsigned adaptationSweeps, unsigned factorizedSweeps,
                     bool multivariate, bool restoreRun, bool readPreRunData,
                     bool optimizerOnly) const
    {
        Validate();
        if (!Enabled()) return;
        if (restoreRun || readPreRunData)
            throw std::runtime_error("PreRunPolicy staged/SmoothAdaptation true cannot be combined with --loadRun or ReadPreRunData.");
        if (optimizerOnly)
            throw std::runtime_error("PreRunPolicy staged/SmoothAdaptation true require MCMC, not RunMinuitOnly or ComputeHessianOnly.");
        const unsigned limit = static_cast<unsigned>(std::numeric_limits<int>::max());
        if (!adaptationSweeps || adaptationSweeps > limit)
            throw std::runtime_error("Warmup requires a positive PrerunMaxIter no larger than INT_MAX.");
        if (staged && settlingSweeps > limit - adaptationSweeps)
            throw std::runtime_error("Staged adaptation plus settling must fit in INT_MAX sweeps.");
        if (multivariate && factorizedSweeps >= adaptationSweeps)
            throw std::runtime_error("Multivariate warmup requires NIterationsPreRunFactorized < PrerunMaxIter.");
    }
};
#endif
